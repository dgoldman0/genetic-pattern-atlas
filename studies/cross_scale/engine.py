"""Copy-resolved ibd_clade_v2 and cis cross-scale integration with 0.5 cM short_ld_v1 haplotypes."""
from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
import math
import multiprocessing as mp
from typing import Any

import numpy as np

from baselines import (
    auc_score,
    build_pc_strata,
    clustered_bootstrap_gain_ci,
    expected_binary_brier,
    fit_logistic_ridge,
    permute_within_strata,
    tech_design_matrix,
)
from cs_io import (
    N_PERMUTATIONS,
    PILOT_CHROMS,
    SEED_CS_EM,
    SEED_CS_MASK,
    SEED_CS_PERM,
    unpack_dosage,
)
from ibd_clade import (
    MAX_FIT_CONTRIB,
    MIN_CORE_FIT,
    MIN_CORE_MARKERS,
    MIN_OBS_CORE,
    TWO_COPY_DELTA_LL,
    _check_two_copy_split,
    _discover_fit_cores,
    _extract_window_markers,
    _fit_haplotype_em,
    _score_against_fit,
    _trace_flank,
)
from model import BLOCK_CLIP, ERROR, MARKER_CAP, TEMPER, block_reduce, pair_llr_matrix
from partition import fit as partition_fit, integrate as partition_integrate, scores as partition_scores, weights as partition_weights
from schema import EvidenceBlock, PatternEdge, PatternVertex, PersonPatternIncidence, content_id
from short_ld import (
    MAX_REF_FREQ,
    MIN_OBS_WINDOW,
    MIN_REF_COVER,
    MIN_REF_FREQ,
    MIN_WINDOW_MARKERS,
    WINDOW_CM,
    _calls,
    _evidence_probs,
    _fit_local_templates,
    _project_templates,
)

FLANK_SEARCH_CM = 6.0
INTERIOR_MIN_MEAN = 0.20
INTERIOR_MIN_ENRICH = 0.10
FLANK_MIN_MEAN = 0.25
FLANK_MIN_ENRICH = 0.12
COPY_BRANCH_MIN_DIFF = 0.15
MAX_B1_LINKS = 60
MAX_B1_PER_CORE = 2
COPY_CONF_LLR = 2.0

_B1_PERM_FN = None


def _b1_perm_worker(rep: int) -> float:
    return _B1_PERM_FN(rep)


def _sigmoid_scalar(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-max(-35.0, min(35.0, x))))


def _fit_two_copy_core(
    c_dos: np.ndarray,
    e_block: np.ndarray,
    n_blocks: int,
    mu: np.ndarray,
    var: np.ndarray,
    is_rare: np.ndarray,
) -> dict[str, Any]:
    """Fit exact unordered two-copy partition model (copies/partition.py) on up to 8 fit contributors."""
    k = len(c_dos)
    if k > 8:
        cov = ((c_dos == 0) | (c_dos == 2)).sum(axis=1)
        idx = np.argsort(-cov, kind="mergesort")[:8]
        sub = c_dos[idx]
    else:
        idx = np.arange(k, dtype=np.int64)
        sub = c_dos
    ev, bg, shared = partition_integrate(sub, mu, var)
    ll = block_reduce(ev, e_block, n_blocks, is_rare=is_rare).sum(axis=-1)
    w_splits = partition_weights(ll)
    log_one = np.log(np.clip(shared, 1e-12, 1.0 - 1e-12) / np.clip(bg[:, None, :], 1e-12, 1.0 - 1e-12))
    log_zero = np.log(np.clip(1.0 - shared, 1e-12, 1.0 - 1e-12) / np.clip(1.0 - bg[:, None, :], 1e-12, 1.0 - 1e-12))
    for arr in (log_one, log_zero):
        arr[:, :, is_rare] = np.clip(arr[:, :, is_rare], -MARKER_CAP, MARKER_CAP)
    return {
        "sub_idx": idx,
        "sub_dos": sub,
        "w_splits": w_splits,
        "log_zero": log_zero,
        "log_one": log_one,
        "shared": shared,  # (S, 2, M) predictive P(draw=1 | split s, copy j, marker m)
        "bg": bg,          # (S, M)
        "fitted_tuple": (w_splits, log_zero, log_one),
    }


def _score_two_copy_blocks(
    two_copy: dict[str, Any],
    t_dos: np.ndarray,
    e_block: np.ndarray,
    n_blocks: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (integrated_llr (N,), per_block_path (N, B, S, 2)) for carrier scoring & LOO alleles."""
    w = two_copy["w_splits"]
    log_zero = two_copy["log_zero"]
    log_one = two_copy["log_one"]
    n_t = len(t_dos)
    n_s = len(w)
    block_paths = np.zeros((n_t, n_blocks, n_s, 2), dtype=np.float64)
    for b in range(n_blocks):
        mask_b = e_block == b
        if not np.any(mask_b):
            continue
        draws = t_dos[:, mask_b]
        lz = log_zero[:, :, mask_b].reshape(n_s * 2, -1).T
        lo = log_one[:, :, mask_b].reshape(n_s * 2, -1).T
        raw = (draws == 0).astype(np.float64) @ lz + (draws == 2).astype(np.float64) @ lo
        block_paths[:, b] = np.clip(raw.reshape(n_t, n_s, 2) * TEMPER, -BLOCK_CLIP, BLOCK_CLIP)
    tot_path = block_paths.sum(axis=1)  # (N, S, 2)
    # Log-sum-exp for numerical stability
    log_prior = np.log(np.clip(w, 1e-300, 1.0))[:, None] - math.log(2.0)
    log_terms = tot_path + log_prior[None, :, :]
    mmax = log_terms.max(axis=(1, 2), keepdims=True)
    lse = mmax[:, 0, 0] + np.log(np.exp(log_terms - mmax).sum(axis=(1, 2)))
    return lse, block_paths


def _loo_allele_predictions(
    core: dict[str, Any],
    t_pos: np.ndarray,
    p_sld_core: np.ndarray,
    p_pc_mat: np.ndarray,
) -> dict[str, np.ndarray]:
    """Strict leave-one-1cM-block-out allele probability predictions for all comparators.

    When predicting observed markers in 1 cM block b of a held-out carrier:
      - max_pair selects the best single fit donor using ONLY blocks b' != b.
      - ibd_v2_copy weights (split s, copy j) using ONLY blocks b' != b.
      - ibd_v1_consensus uses the fit-only single consensus haplotype (zero target markers).
      - sld_core uses the fit-only core contains_scale short-LD posterior (zero target markers).
    """
    n_t, m_len = t_pos.shape
    n_blocks = core["n_blocks"]
    e_block = core["e_block"]
    p_ref = np.clip(core["mu"], 1e-6, 1.0 - 1e-6)
    p_v1 = np.clip(core["fitted_v1"]["p2_h1"], 1e-6, 1.0 - 1e-6)

    # Precompute pairwise contributor block LLRs (K, N, B)
    ct_m = pair_llr_matrix(core["c_dos"], t_pos, core["mu"], core["var"], ERROR)
    ct_b = block_reduce(ct_m, e_block, n_blocks, is_rare=core["is_rare"])
    ct_tot = ct_b.sum(axis=-1)  # (K, N)
    s1 = 1.0 - 2.0 * ERROR
    p_c2 = np.clip(ERROR + s1 * (0.25 + 0.75 * p_ref), 1e-6, 1.0 - 1e-6)
    p_c0 = np.clip(ERROR + s1 * (0.75 * p_ref), 1e-6, 1.0 - 1e-6)

    # Precompute two-copy per-block path contributions (N, B, S, 2)
    two_copy = core["two_copy"]
    _, block_paths = _score_two_copy_blocks(two_copy, t_pos, e_block, n_blocks)
    tot_paths = block_paths.sum(axis=1)  # (N, S, 2)
    log_prior = np.log(np.clip(two_copy["w_splits"], 1e-300, 1.0))[:, None] - math.log(2.0)
    shared = two_copy["shared"]  # (S, 2, M)

    p_mp_loo = np.repeat(p_ref[None, :], n_t, axis=0)
    p_v2_loo = np.repeat(p_ref[None, :], n_t, axis=0)

    for b in range(n_blocks):
        mask_b = e_block == b
        if not np.any(mask_b):
            continue
        # LOO max_pair donor selection excluding block b
        loo_pair = ct_tot - ct_b[:, :, b]
        best_c = np.argmax(loo_pair, axis=0)
        for ti in range(n_t):
            cd = core["c_dos"][best_c[ti], mask_b]
            p_mp_loo[ti, mask_b] = np.where(cd == 2, p_c2[mask_b], np.where(cd == 0, p_c0[mask_b], p_ref[mask_b]))

        # LOO two-copy posterior excluding block b
        loo_path = tot_paths - block_paths[:, b] + log_prior[None, :, :]  # (N, S, 2)
        mmax = loo_path.max(axis=(1, 2), keepdims=True)
        w_post = np.exp(loo_path - mmax)
        w_post /= np.maximum(w_post.sum(axis=(1, 2), keepdims=True), 1e-300)
        # Predictive allele probability in block b: sum_{s,j} w_post[n, s, j] * shared[s, j, m]
        sh_b = shared[:, :, mask_b]  # (S, 2, M_b)
        p_v2_loo[:, mask_b] = np.clip(np.einsum("nsj,sjm->nm", w_post, sh_b), 1e-6, 1.0 - 1e-6)

    return {
        "ref": np.repeat(p_ref[None, :], n_t, axis=0),
        "pc": p_pc_mat,
        "max_pair_loo": p_mp_loo,
        "ibd_v1": np.repeat(p_v1[None, :], n_t, axis=0),
        "ibd_v2_loo": p_v2_loo,
        "sld_core": np.repeat(np.clip(p_sld_core, 1e-6, 1.0 - 1e-6)[None, :], n_t, axis=0),
    }


def _fit_pc_marker_probs(
    packed: np.ndarray,
    disc_rows: np.ndarray,
    target_rows: np.ndarray,
    e_cols: np.ndarray,
    cov_disc: np.ndarray,
    cov_target: np.ndarray,
    p_ref: np.ndarray,
) -> np.ndarray:
    """Fit PC+tech per-marker allele-1 probabilities strictly on discovery."""
    disc_dos = unpack_dosage(packed, disc_rows, e_cols)
    Xd1 = np.column_stack([np.ones(len(cov_disc)), cov_disc])
    Xt1 = np.column_stack([np.ones(len(cov_target)), cov_target])
    p_pc = np.repeat(np.clip(p_ref, 0.01, 0.99)[None, :], len(target_rows), axis=0)
    obs_d = (disc_dos == 0) | (disc_dos == 2)
    y_d = (disc_dos == 2).astype(np.float64)
    pen = np.diag(np.r_[1e-6, np.full(cov_disc.shape[1], 10.0)])
    for m in range(len(e_cols)):
        om = obs_d[:, m]
        if int(om.sum()) >= 30:
            Xm = Xd1[om]
            beta = np.linalg.solve(Xm.T @ Xm + pen, Xm.T @ y_d[om, m])
            p_pc[:, m] = np.clip(Xt1 @ beta, 0.01, 0.99)
    return p_pc


def run_cross_scale_pilot(
    store,
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    plan: dict[str, Any],
    pca_bundle: dict[str, Any],
    include_evaluation: bool = False,
    frozen_state: dict[str, Any] | None = None,
    n_permutations: int = N_PERMUTATIONS,
    workers: int = 1,
) -> dict[str, Any]:
    """Run unified leak-free short_ld + copy-resolved ibd_clade_v2 + cis cross-scale integration."""
    source_release = plan["release"]
    source_panel = "merged_45panel"
    roles_raw = plan["roles"]

    # Register every biological person + nuclear-family unit once globally in CrossScaleStore
    role_data: dict[str, dict[str, Any]] = {}
    row_to_meta: dict[int, dict[str, Any]] = {}
    for role in ("reference", "catalog", "fit", "discovery", "evaluation"):
        entries = roles_raw[role]
        rows_arr = np.array([e[0] for e in entries], dtype=np.int64)
        site_arr = np.array([e[1] for e in entries], dtype=np.int64)
        net_arr = np.array([e[2] for e in entries], dtype=np.int64)
        assay_arr = np.array([e[3] for e in entries], dtype=np.int64)
        masters = [str(e[5]) for e in entries]
        gids = [str(e[6]) for e in entries]
        units = [str(e[8]) for e in entries]
        role_data[role] = {
            "rows": rows_arr,
            "site": site_arr,
            "net": net_arr,
            "assay": assay_arr,
            "masters": masters,
            "gids": gids,
            "units": units,
        }
        fit_v = "non_ibd_catalog" if role == "catalog" else ("ibd_clusters" if role == "fit" else None)
        for idx_i, e in enumerate(entries):
            row_to_meta[int(e[0])] = {
                "role": role,
                "pos": idx_i,
                "site": int(e[1]),
                "net": int(e[2]),
                "master_id": str(e[5]),
                "genetic_id": str(e[6]),
                "unit": str(e[8]),
            }
            if include_evaluation or role != "evaluation":
                store.register_person(str(e[5]), role, family_unit=str(e[8]), fit_view=fit_v)

    ref_rows = role_data["reference"]["rows"]
    cat_rows = role_data["catalog"]["rows"]
    fit_rows_all = role_data["fit"]["rows"]
    disc_rows = role_data["discovery"]["rows"]
    eval_rows = role_data["evaluation"]["rows"]
    fit_row_set = set(fit_rows_all.tolist())

    active_proj_roles = ("reference", "fit", "discovery", "evaluation") if include_evaluation else ("reference", "fit", "discovery")
    cov_X = {
        r: tech_design_matrix(pca_bundle[r]["pcs"], role_data[r]["assay"], pca_bundle[r]["cov"])
        for r in ("fit", "discovery", "evaluation")
        if r in pca_bundle
    }

    # --- STEP 1: Learn frozen 0.5 cM short_ld_v1 catalog strictly on non-IBD catalog ---
    sld_windows: list[dict[str, Any]] = []
    sld_vertices: list[dict[str, Any]] = []
    sld_resp: dict[str, list[np.ndarray]] = {r: [] for r in active_proj_roles}
    sld_obs: dict[str, list[np.ndarray]] = {r: [] for r in active_proj_roles}

    win_counter = 0
    for c in PILOT_CHROMS:
        cm_arr, col_arr = tv_map[c]
        max_cm = float(cm_arr.max())
        start = 0.0
        while start + WINDOW_CM <= max_cm + 1e-9:
            end = round(start + WINDOW_CM, 4)
            lo = int(np.searchsorted(cm_arr, start, side="left"))
            hi = int(np.searchsorted(cm_arr, end, side="left"))
            w_cols = col_arr[lo:hi]
            if len(w_cols) >= MIN_WINDOW_MARKERS:
                ref_calls = _calls(unpack_dosage(packed, ref_rows, w_cols))
                n_ref = (ref_calls >= 0).sum(axis=0)
                cover = n_ref / max(1, len(ref_rows))
                p_ref = ((ref_calls == 1).sum(axis=0) + 0.5) / (n_ref + 1.0)
                elig = (cover >= MIN_REF_COVER) & (p_ref >= MIN_REF_FREQ) & (p_ref <= MAX_REF_FREQ)
                if int(elig.sum()) >= MIN_WINDOW_MARKERS:
                    e_cols = w_cols[elig]
                    e_p = p_ref[elig]
                    cat_calls = _calls(unpack_dosage(packed, cat_rows, e_cols))
                    model = _fit_local_templates(cat_calls, e_p, SEED_CS_EM + win_counter * 17)
                    if model is not None:
                        md = sha256(e_cols.astype("<i8").tobytes()).hexdigest()
                        cat_blk = content_id("blk", ["non_ibd_catalog", "short_ld_v1", "catalog", c, start, end, md])
                        store.add_block(EvidenceBlock(
                            block_id=cat_blk,
                            build="GRCh37",
                            map_id="grch37_1240k_std",
                            chrom=c,
                            start_cm=start,
                            end_cm=end,
                            n_markers=int(len(e_cols)),
                            marker_digest=md,
                            source_release=source_release,
                            source_panel=source_panel,
                            view_name="non_ibd_catalog",
                            split_role="catalog",
                            provenance={"k_templates": model["k"], "bic_gain": round(model["obj"], 4)},
                        ))
                        cset_id = content_id("cset", ["non_ibd_catalog", "short_ld_v1", c, start, end, md])
                        bg_m, lo_m, hi_m = _evidence_probs(e_p)
                        q_tpl = np.clip(lo_m[None, :] + (hi_m - lo_m)[None, :] * model["seq"], 1e-6, 1.0 - 1e-6)
                        col_to_pos = {int(col): i for i, col in enumerate(e_cols.tolist())}
                        w_vidx = []
                        w_vids = []
                        for t_i in range(model["k"]):
                            seq_i = model["seq"][t_i]
                            pd = sha256(np.round(seq_i, 10).astype("<f8").tobytes()).hexdigest()
                            store.set_profile(pd, {"cols": e_cols, "seq": seq_i, "p_ref": e_p})
                            vid = content_id("vtx", ["non_ibd_catalog", "short_ld_v1", c, start, end, t_i, pd])
                            store.add_vertex(PatternVertex(
                                vertex_id=vid,
                                version=1,
                                builder="short_ld_v1",
                                kind="local_haplotype",
                                view_name="non_ibd_catalog",
                                chrom=c,
                                chroms=(c,),
                                start_cm=start,
                                end_cm=end,
                                left_boundary_ci=(start, start),
                                right_boundary_ci=(end, end),
                                evidence_block_ids=(cat_blk,),
                                competing_set_id=cset_id,
                                copy_resolution="unresolved_pseudohaploid",
                                profile_digest=pd,
                                n_fit_carriers=int(round(float(model["mass"][t_i]))),
                                eff_mass_fit=round(float(model["mass"][t_i]), 6),
                                ll_gain=round(float(model["obj"]), 6),
                                metadata={"template_rank": t_i, "k_in_window": model["k"], "prior": round(float(model["prior"][t_i + 1]), 6)},
                            ))
                            w_vidx.append(len(sld_vertices))
                            w_vids.append(vid)
                            sld_vertices.append({
                                "vertex_id": vid,
                                "window_idx": len(sld_windows),
                                "template_rank": t_i,
                                "chrom": c,
                                "start_cm": start,
                                "end_cm": end,
                                "comp_set_id": cset_id,
                                "q_tpl": q_tpl[t_i],
                                "bg_prob": bg_m,
                                "e_cols": e_cols,
                                "col_to_pos": col_to_pos,
                            })

                        proj_blocks: dict[str, str] = {}
                        for role in active_proj_roles:
                            r_calls = _calls(unpack_dosage(packed, role_data[role]["rows"], e_cols))
                            resp, valid_r, n_obs_r = _project_templates(r_calls, e_p, model["seq"], model["prior"])
                            blk_r = content_id("blk", ["unified_ibd", "short_ld_v1", role, c, start, end, md])
                            store.add_block(EvidenceBlock(
                                block_id=blk_r,
                                build="GRCh37",
                                map_id="grch37_1240k_std",
                                chrom=c,
                                start_cm=start,
                                end_cm=end,
                                n_markers=int(len(e_cols)),
                                marker_digest=md,
                                source_release=source_release,
                                source_panel=source_panel,
                                view_name="unified_ibd",
                                split_role=role,
                                provenance={"window_type": "short_ld_proj", "supported_people": int(valid_r.sum())},
                            ))
                            proj_blocks[role] = blk_r
                            for t_i in range(model["k"]):
                                sld_resp[role].append(resp[t_i])
                                sld_obs[role].append(n_obs_r)

                        sld_windows.append({
                            "window_idx": len(sld_windows),
                            "chrom": c,
                            "start_cm": start,
                            "end_cm": end,
                            "e_cols": e_cols,
                            "col_to_pos": col_to_pos,
                            "e_p": e_p,
                            "bg_prob": bg_m,
                            "q_tpl": q_tpl,
                            "model": model,
                            "vidx": w_vidx,
                            "vids": w_vids,
                            "cset_id": cset_id,
                            "cat_blk": cat_blk,
                            "proj_blocks": proj_blocks,
                        })
            win_counter += 1
            start = round(start + WINDOW_CM, 4)

    n_sld = len(sld_vertices)
    S_mat = {r: np.column_stack(sld_resp[r]) if n_sld else np.zeros((len(role_data[r]["rows"]), 0)) for r in active_proj_roles}
    S_obs = {r: np.column_stack(sld_obs[r]) if n_sld else np.zeros((len(role_data[r]["rows"]), 0), dtype=np.int64) for r in active_proj_roles}
    sld_ref_mean = np.nanmean(S_mat["reference"], axis=0) if n_sld else np.zeros(0)
    sld_ref_mean = np.nan_to_num(sld_ref_mean, nan=0.05)

    # Index short-LD windows by chromosome for fast interior & flanking lookups
    sld_wins_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for w in sld_windows:
        sld_wins_by_chrom[w["chrom"]].append(w)

    # --- STEP 2: Discover IBD cores on fit, fit copy-resolved ibd_clade_v2 + cross-scale interior & flank edges ---
    pilot_intervals = plan["pilot_intervals"]
    fit_iv_by_chrom: dict[int, list[tuple[int, int, float, float]]] = defaultdict(list)
    all_iv_by_chrom: dict[int, list[tuple[int, int, float, float]]] = defaultdict(list)
    for ra, rb, c, s, e in pilot_intervals:
        all_iv_by_chrom[c].append((ra, rb, s, e))
        if ra in fit_row_set and rb in fit_row_set:
            fit_iv_by_chrom[c].append((ra, rb, s, e))

    raw_cores = _discover_fit_cores(pilot_intervals, fit_row_set)
    chrom_max = {c: float(tv_map[c][0].max()) for c in PILOT_CHROMS}

    cores: list[dict[str, Any]] = []
    two_copy_cores_count = 0
    total_contains_edges = 0
    total_flank_edges = 0
    total_copy_branch_edges = 0
    single_scale_flank_branches: list[dict[str, Any]] = []

    for core_idx, cand in enumerate(raw_cores):
        c = int(cand["chrom"])
        s_cm, e_cm = float(cand["start_cm"]), float(cand["end_cm"])
        e_cols, e_block, mu, var, is_rare, n_blocks = _extract_window_markers(packed, tv_map, ref_rows, c, s_cm, e_cm)
        if len(e_cols) < MIN_CORE_MARKERS:
            continue

        all_fit_rows = np.array(cand["fit_rows"], dtype=np.int64)
        raw_fit = unpack_dosage(packed, all_fit_rows, e_cols)
        cov_fit = ((raw_fit == 0) | (raw_fit == 2)).sum(axis=1)
        order = np.argsort(-cov_fit, kind="mergesort")
        use_idx = order[:MAX_FIT_CONTRIB]
        use_fit_rows = all_fit_rows[use_idx]
        c_dos = raw_fit[use_idx]
        if int((cov_fit[use_idx] >= MIN_OBS_CORE).sum()) < MIN_CORE_FIT:
            continue

        fitted_v1 = _fit_haplotype_em(c_dos, e_block, n_blocks, mu, var, is_rare)
        two_copy = _fit_two_copy_core(c_dos, e_block, n_blocks, mu, var, is_rare)
        delta_2copy, split_2copy = _check_two_copy_split(c_dos, e_block, n_blocks, mu, var, is_rare)
        left_info = _trace_flank("left", s_cm, e_cm, c, chrom_max[c], cand["fit_rows"], fit_iv_by_chrom[c], packed, tv_map, ref_rows)
        right_info = _trace_flank("right", s_cm, e_cm, c, chrom_max[c], cand["fit_rows"], fit_iv_by_chrom[c], packed, tv_map, ref_rows)

        md = sha256(e_cols.astype("<i8").tobytes()).hexdigest()
        fit_blk_id = content_id("blk", ["ibd_clusters", "ibd_clade_v2", "fit", c, s_cm, e_cm, md])
        store.add_block(EvidenceBlock(
            block_id=fit_blk_id,
            build="GRCh37",
            map_id="grch37_1240k_std",
            chrom=c,
            start_cm=s_cm,
            end_cm=e_cm,
            n_markers=int(len(e_cols)),
            marker_digest=md,
            source_release=source_release,
            source_panel=source_panel,
            view_name="ibd_clusters",
            split_role="fit",
            provenance={"window_type": "ibd_core"},
        ))

        pd = sha256(np.round(fitted_v1["p2_h1"], 10).astype("<f8").tobytes()).hexdigest()
        store.set_profile(pd, {"cols": e_cols, "p2_h1": fitted_v1["p2_h1"], "p2_h0": fitted_v1["p2_h0"], "mu": mu})
        comp_set_id = content_id("cset", ["ibd_clusters", "ibd_clade_v2", c, s_cm, e_cm, core_idx])
        core_vid = content_id("vtx", ["ibd_clusters", "ibd_clade_v2", "core", c, s_cm, e_cm, core_idx, pd])
        store.add_vertex(PatternVertex(
            vertex_id=core_vid,
            version=2,
            builder="ibd_clade_v2",
            kind="core_segment",
            view_name="ibd_clusters",
            chrom=c,
            chroms=(c,),
            start_cm=s_cm,
            end_cm=e_cm,
            left_boundary_ci=left_info["boundary_ci"],
            right_boundary_ci=right_info["boundary_ci"],
            evidence_block_ids=(fit_blk_id,),
            competing_set_id=comp_set_id,
            copy_resolution="two_copy_mixture",
            profile_digest=pd,
            n_fit_carriers=int(len(use_fit_rows)),
            eff_mass_fit=round(fitted_v1["eff_mass"], 6),
            ll_gain=round(fitted_v1["ll_gain"], 6),
            metadata={"core_index": core_idx, "two_copy_delta_ll": round(delta_2copy, 6), "has_two_copy_split": split_2copy is not None},
        ))

        # Fit contributor positions inside role_data['fit']
        fit_pos_arr = np.array([row_to_meta[int(r)]["pos"] for r in use_fit_rows.tolist()], dtype=np.int64)
        for fi, r_idx in enumerate(use_fit_rows.tolist()):
            meta = row_to_meta[r_idx]
            n_obs = int(((c_dos[fi] == 0) | (c_dos[fi] == 2)).sum())
            sup = n_obs >= MIN_OBS_CORE
            store.add_incidence(
                PersonPatternIncidence(
                    person_id=meta["master_id"],
                    genetic_id=meta["genetic_id"],
                    vertex_id=core_vid,
                    block_id=fit_blk_id,
                    view_name="ibd_clusters",
                    split_role="fit",
                    posterior_any=round(float(fitted_v1["contrib_w"][fi].mean()), 6) if sup else None,
                    posterior_copy0=None,
                    posterior_copy1=None,
                    posterior_both=None,
                    posterior_neither=None,
                    llr=round(float(fitted_v1["ll_gain"]), 6) if sup else 0.0,
                    n_obs_markers=n_obs,
                    supported=sup,
                    competing_set_id=comp_set_id,
                    relation_class="fit_contributor",
                ),
                family_unit=meta["unit"],
            )

        # Competing two-copy vertices (when delta_2copy >= TWO_COPY_DELTA_LL)
        copy_models: dict[str, Any] | None = None
        if split_2copy is not None:
            two_copy_cores_count += 1
            s_idx, s_vec = split_2copy
            copy_vids = []
            copy_fits = []
            copy_fit_pos = []
            for copy_label in (0, 1):
                sub_rows = use_fit_rows[s_idx[s_vec == copy_label]]
                sub_dos = c_dos[s_idx[s_vec == copy_label]]
                sub_fit = _fit_haplotype_em(sub_dos, e_block, n_blocks, mu, var, is_rare)
                sub_pd = sha256(np.round(sub_fit["p2_h1"], 10).astype("<f8").tobytes()).hexdigest()
                store.set_profile(sub_pd, {"cols": e_cols, "p2_h1": sub_fit["p2_h1"], "p2_h0": sub_fit["p2_h0"]})
                cvid = content_id("vtx", ["ibd_clusters", "ibd_clade_v2", "copy", copy_label, core_vid, sub_pd])
                store.add_vertex(PatternVertex(
                    vertex_id=cvid,
                    version=2,
                    builder="ibd_clade_v2",
                    kind="core_segment",
                    view_name="ibd_clusters",
                    chrom=c,
                    chroms=(c,),
                    start_cm=s_cm,
                    end_cm=e_cm,
                    left_boundary_ci=left_info["boundary_ci"],
                    right_boundary_ci=right_info["boundary_ci"],
                    evidence_block_ids=(fit_blk_id,),
                    competing_set_id=comp_set_id,
                    copy_resolution="two_copy_mixture",
                    profile_digest=sub_pd,
                    n_fit_carriers=int(len(sub_rows)),
                    eff_mass_fit=round(sub_fit["eff_mass"], 6),
                    ll_gain=round(sub_fit["ll_gain"], 6),
                    parent_versions=(core_vid,),
                    metadata={"copy_slot": copy_label, "parent_core": core_vid, "two_copy_delta_ll": round(delta_2copy, 6)},
                ))
                copy_vids.append(cvid)
                copy_fits.append({"fitted": sub_fit, "c_dos": sub_dos, "rows": sub_rows})
                copy_fit_pos.append(np.array([row_to_meta[int(r)]["pos"] for r in sub_rows.tolist()], dtype=np.int64))
            store.add_edge(PatternEdge(
                edge_id=content_id("edg", [core_vid, copy_vids[0], copy_vids[1], "competing_copy"]),
                src_vertex_id=copy_vids[0],
                dst_vertex_id=copy_vids[1],
                relation="competing_copy",
                builder="ibd_clade_v2",
                view_name="ibd_clusters",
                split_role="fit",
                evidence_block_ids=(fit_blk_id,),
                n_shared=int(len(use_fit_rows)),
                eff_mass_joint=round(fitted_v1["eff_mass"], 6),
                effect_size=round(delta_2copy, 6),
                competing_alternatives=({"alt_id": core_vid, "relation": "single_copy_consensus"},),
            ))
            copy_models = {"vids": copy_vids, "fits": copy_fits, "fit_pos": copy_fit_pos, "delta_ll": delta_2copy}

        # Track single-scale IBD flanking branches (for direct coverage comparison in Test B1)
        for side_name, s_info in (("left", left_info), ("right", right_info)):
            for bspec in s_info["branches"]:
                bs, be = float(bspec["start_cm"]), float(bspec["end_cm"])
                b_cols, b_blk, b_mu, b_var, b_rare, b_nb = _extract_window_markers(packed, tv_map, ref_rows, c, bs, be)
                if len(b_cols) >= 15:
                    b_rows = np.array(bspec["fit_rows"][:MAX_FIT_CONTRIB], dtype=np.int64)
                    b_dos = unpack_dosage(packed, b_rows, b_cols)
                    b_fit = _fit_haplotype_em(b_dos, b_blk, b_nb, b_mu, b_var, b_rare)
                    single_scale_flank_branches.append({
                        "core_idx": core_idx,
                        "core_vid": core_vid,
                        "chrom": c,
                        "side": side_name,
                        "start_cm": bs,
                        "end_cm": be,
                        "e_cols": b_cols,
                        "e_block": b_blk,
                        "mu": b_mu,
                        "var": b_var,
                        "is_rare": b_rare,
                        "n_blocks": b_nb,
                        "c_dos": b_dos,
                        "fitted": b_fit,
                    })

        # --- CROSS-SCALE INTERIOR COMPOSITION (contains_scale edges + interior short-LD allele profile) ---
        p_sld_core = mu.copy()  # fallback to reference allele freq where no short-LD window overlaps
        interior_edges_meta: list[dict[str, Any]] = []
        core_col_to_idx = {int(col): i for i, col in enumerate(e_cols.tolist())}

        for w in sld_wins_by_chrom[c]:
            # Interior overlap check: window falls inside [s_cm, e_cm)
            if w["start_cm"] >= s_cm - 1e-6 and w["end_cm"] <= e_cm + 1e-6:
                sub_r = S_mat["fit"][np.ix_(fit_pos_arr, w["vidx"])]  # (K_fit, K_tpl)
                valid_w = np.isfinite(sub_r[:, 0])
                if int(valid_w.sum()) < 2:
                    continue
                means_w = np.nanmean(sub_r, axis=0)
                bg_w = max(0.0, 1.0 - float(means_w.sum()))
                # Core's short-LD predictive allele probability across this 0.5 cM window
                p_win = means_w @ w["q_tpl"] + bg_w * w["bg_prob"]
                for wi_col, wi_pos in w["col_to_pos"].items():
                    ci_pos = core_col_to_idx.get(wi_col)
                    if ci_pos is not None:
                        p_sld_core[ci_pos] = float(p_win[wi_pos])
                # Emit native cross-scale contains_scale edges for enriched templates
                for loc_j, vi in enumerate(w["vidx"]):
                    fm = float(means_w[loc_j])
                    rm = float(sld_ref_mean[vi])
                    enr = fm - rm
                    if fm >= INTERIOR_MIN_MEAN and enr >= INTERIOR_MIN_ENRICH:
                        total_contains_edges += 1
                        alts = [{"alt_id": ovid, "relation": "competing_short_ld"} for ovid in w["vids"] if ovid != w["vids"][loc_j]]
                        alts.append({"alt_id": "background", "weight": round(bg_w, 6)})
                        store.add_edge(PatternEdge(
                            edge_id=content_id("edg", [core_vid, w["vids"][loc_j], "contains_scale"]),
                            src_vertex_id=core_vid,
                            dst_vertex_id=w["vids"][loc_j],
                            relation="contains_scale",
                            builder="cross_scale_v1",
                            view_name="unified_ibd",
                            split_role="fit",
                            evidence_block_ids=(fit_blk_id, w["proj_blocks"]["fit"]),
                            n_shared=int(valid_w.sum()),
                            eff_mass_joint=round(fm * float(valid_w.sum()), 6),
                            effect_size=round(enr, 6),
                            competing_alternatives=tuple(alts),
                            metrics={"fit_mean": round(fm, 6), "ref_mean": round(rm, 6)},
                        ))
                        interior_edges_meta.append({"vi": vi, "vid": w["vids"][loc_j], "fit_mean": fm, "ref_mean": rm, "enrich": enr})

        # --- CROSS-SCALE FLANKING EDGES (flank_short_ld_left / flank_short_ld_right + copy cross_scale_branch) ---
        flank_edges_meta: list[dict[str, Any]] = []
        copy_flank_contrasts: list[dict[str, Any]] = []
        for w in sld_wins_by_chrom[c]:
            side = None
            if s_cm - FLANK_SEARCH_CM - 1e-6 <= w["start_cm"] and w["end_cm"] <= s_cm + 1e-6:
                side = "left"
            elif e_cm - 1e-6 <= w["start_cm"] and w["end_cm"] <= e_cm + FLANK_SEARCH_CM + 1e-6:
                side = "right"
            if side is None:
                continue
            sub_r = S_mat["fit"][np.ix_(fit_pos_arr, w["vidx"])]
            valid_w = np.isfinite(sub_r[:, 0])
            if int(valid_w.sum()) < 2:
                continue
            means_w = np.nanmean(sub_r, axis=0)
            rel_name = "flank_short_ld_left" if side == "left" else "flank_short_ld_right"
            for loc_j, vi in enumerate(w["vidx"]):
                fm = float(means_w[loc_j])
                rm = float(sld_ref_mean[vi])
                enr = fm - rm
                if fm >= FLANK_MIN_MEAN and enr >= FLANK_MIN_ENRICH:
                    total_flank_edges += 1
                    alts = [{"alt_id": ovid, "relation": "competing_flank_short_ld"} for ovid in w["vids"] if ovid != w["vids"][loc_j]]
                    alts.append({"alt_id": "unextended", "relation": "no_continuation"})
                    store.add_edge(PatternEdge(
                        edge_id=content_id("edg", [core_vid, w["vids"][loc_j], rel_name]),
                        src_vertex_id=core_vid,
                        dst_vertex_id=w["vids"][loc_j],
                        relation=rel_name,
                        builder="cross_scale_v1",
                        view_name="unified_ibd",
                        split_role="fit",
                        evidence_block_ids=(fit_blk_id, w["proj_blocks"]["fit"]),
                        n_shared=int(valid_w.sum()),
                        eff_mass_joint=round(fm * float(valid_w.sum()), 6),
                        effect_size=round(enr, 6),
                        competing_alternatives=tuple(alts),
                        metrics={"side": side, "fit_mean": round(fm, 6), "ref_mean": round(rm, 6)},
                    ))
                    flank_edges_meta.append({
                        "vi": vi,
                        "vid": w["vids"][loc_j],
                        "window_idx": w["window_idx"],
                        "side": side,
                        "start_cm": w["start_cm"],
                        "end_cm": w["end_cm"],
                        "fit_mean": fm,
                        "ref_mean": rm,
                        "enrich": enr,
                    })

            # If core has a two-copy split, check flanking short-LD divergence between Copy A and Copy B
            if copy_models is not None:
                ra_sub = S_mat["fit"][np.ix_(copy_models["fit_pos"][0], w["vidx"])]
                rb_sub = S_mat["fit"][np.ix_(copy_models["fit_pos"][1], w["vidx"])]
                va = np.isfinite(ra_sub[:, 0])
                vb = np.isfinite(rb_sub[:, 0])
                if int(va.sum()) >= 1 and int(vb.sum()) >= 1:
                    ma = np.nanmean(ra_sub, axis=0)
                    mb = np.nanmean(rb_sub, axis=0)
                    for loc_j, vi in enumerate(w["vidx"]):
                        diff = float(ma[loc_j] - mb[loc_j])
                        if abs(diff) >= COPY_BRANCH_MIN_DIFF:
                            total_copy_branch_edges += 1
                            target_copy_vid = copy_models["vids"][0] if diff > 0 else copy_models["vids"][1]
                            store.add_edge(PatternEdge(
                                edge_id=content_id("edg", [target_copy_vid, w["vids"][loc_j], "cross_scale_branch"]),
                                src_vertex_id=target_copy_vid,
                                dst_vertex_id=w["vids"][loc_j],
                                relation="cross_scale_branch",
                                builder="cross_scale_v1",
                                view_name="unified_ibd",
                                split_role="fit",
                                evidence_block_ids=(fit_blk_id, w["proj_blocks"]["fit"]),
                                n_shared=int(va.sum() + vb.sum()),
                                eff_mass_joint=round(float(max(ma[loc_j], mb[loc_j])), 6),
                                effect_size=round(diff, 6),
                                competing_alternatives=({"alt_id": copy_models["vids"][1 if diff > 0 else 0]},),
                                metrics={"side": side, "mean_copy0": round(float(ma[loc_j]), 6), "mean_copy1": round(float(mb[loc_j]), 6)},
                            ))
                            copy_flank_contrasts.append({"vi": vi, "side": side, "diff": diff})

        # True held-out IBD cluster members in discovery and evaluation
        fit_set_core = set(cand["fit_rows"])
        true_heldout: dict[str, set[int]] = {"discovery": set(), "evaluation": set()}
        for ra, rb, ivs, ive in all_iv_by_chrom[c]:
            ov = max(0.0, min(ive, e_cm) - max(ivs, s_cm))
            if ov < 0.5 * (e_cm - s_cm):
                continue
            if ra in fit_set_core and rb not in fit_set_core:
                rb_role = row_to_meta[rb]["role"]
                if rb_role in true_heldout:
                    true_heldout[rb_role].add(rb)
            elif rb in fit_set_core and ra not in fit_set_core:
                ra_role = row_to_meta[ra]["role"]
                if ra_role in true_heldout:
                    true_heldout[ra_role].add(ra)

        fit_sites = {row_to_meta[int(r)]["site"] for r in cand["fit_rows"]}
        fit_nets = {row_to_meta[int(r)]["net"] for r in cand["fit_rows"]}
        cores.append({
            "core_index": core_idx,
            "vertex_id": core_vid,
            "comp_set_id": comp_set_id,
            "chrom": c,
            "start_cm": s_cm,
            "end_cm": e_cm,
            "e_cols": e_cols,
            "e_block": e_block,
            "mu": mu,
            "var": var,
            "is_rare": is_rare,
            "n_blocks": n_blocks,
            "use_fit_rows": use_fit_rows,
            "c_dos": c_dos,
            "fitted_v1": fitted_v1,
            "two_copy": two_copy,
            "copy_models": copy_models,
            "p_sld_core": p_sld_core,
            "interior_edges": interior_edges_meta,
            "flank_edges": flank_edges_meta,
            "copy_flank_contrasts": copy_flank_contrasts,
            "true_heldout": true_heldout,
            "fit_sites": fit_sites,
            "fit_nets": fit_nets,
        })

    # --- STEP 3: Score discovery (and evaluation if unlocked) across all cores & cross-scale signatures ---
    n_cores = len(cores)
    eval_roles = ("discovery", "evaluation") if include_evaluation else ("discovery",)
    core_scores: dict[str, dict[str, np.ndarray]] = {}
    for role in eval_roles:
        n_p = len(role_data[role]["rows"])
        core_scores[role] = {
            "v1_hmm": np.zeros((n_p, n_cores), dtype=np.float64),
            "v1_sum": np.zeros((n_p, n_cores), dtype=np.float64),
            "max_pair": np.zeros((n_p, n_cores), dtype=np.float64),
            "v2_copy": np.zeros((n_p, n_cores), dtype=np.float64),
            "v2_sparse": np.zeros((n_p, n_cores), dtype=np.float64),
            "int_sld": np.zeros((n_p, n_cores), dtype=np.float64),
            "flank_sld": np.zeros((n_p, n_cores), dtype=np.float64),
            "flank_left_sld": np.zeros((n_p, n_cores), dtype=np.float64),
            "flank_right_sld": np.zeros((n_p, n_cores), dtype=np.float64),
            "n_obs": np.zeros((n_p, n_cores), dtype=np.int64),
            "true_ibd": np.zeros((n_p, n_cores), dtype=np.int8),
        }

    for ci, core in enumerate(cores):
        c = core["chrom"]
        # Deterministic 50% marker mask inside the core for Endpoint B2
        keep_50 = np.array(
            [(int(sha256(f"{SEED_CS_MASK}|{core['core_index']}|{m}".encode()).hexdigest(), 16) % 2) == 0 for m in range(len(core["e_cols"]))],
            dtype=bool,
        )
        for role in eval_roles:
            rows_r = role_data[role]["rows"]
            t_dos = unpack_dosage(packed, rows_r, core["e_cols"])
            p_sum, p_hmm, m_pair, n_obs = _score_against_fit(
                core["fitted_v1"], core["c_dos"], t_dos, core["e_block"], core["n_blocks"],
                core["mu"], core["var"], core["is_rare"]
            )
            v2_llr, _ = _score_two_copy_blocks(core["two_copy"], t_dos, core["e_block"], core["n_blocks"])
            # Sparse 50%-masked core score
            t_sparse = t_dos.copy()
            t_sparse[:, ~keep_50] = 3
            v2_sp, _ = _score_two_copy_blocks(core["two_copy"], t_sparse, core["e_block"], core["n_blocks"])

            # Interior and flanking short-LD match scores (from frozen non-IBD catalog projections)
            int_sc = np.zeros(len(rows_r), dtype=np.float64)
            for ie in core["interior_edges"]:
                r_col = S_mat[role][:, ie["vi"]]
                val = np.isfinite(r_col)
                int_sc[val] += ie["enrich"] * np.log((r_col[val] + 0.05) / (ie["ref_mean"] + 0.05))
            fl_l = np.zeros(len(rows_r), dtype=np.float64)
            fl_r = np.zeros(len(rows_r), dtype=np.float64)
            for fe in core["flank_edges"]:
                r_col = S_mat[role][:, fe["vi"]]
                val = np.isfinite(r_col)
                contrib = fe["enrich"] * (r_col[val] - fe["ref_mean"])
                if fe["side"] == "left":
                    fl_l[val] += contrib
                else:
                    fl_r[val] += contrib

            core_scores[role]["v1_sum"][:, ci] = p_sum
            core_scores[role]["v1_hmm"][:, ci] = p_hmm
            core_scores[role]["max_pair"][:, ci] = m_pair
            core_scores[role]["v2_copy"][:, ci] = v2_llr
            core_scores[role]["v2_sparse"][:, ci] = v2_sp
            core_scores[role]["int_sld"][:, ci] = int_sc
            core_scores[role]["flank_left_sld"][:, ci] = fl_l
            core_scores[role]["flank_right_sld"][:, ci] = fl_r
            core_scores[role]["flank_sld"][:, ci] = fl_l + fl_r
            core_scores[role]["n_obs"][:, ci] = n_obs
            true_set = core["true_heldout"][role]
            if true_set:
                core_scores[role]["true_ibd"][:, ci] = np.array([1 if int(r) in true_set else 0 for r in rows_r], dtype=np.int8)

            # Register projection block & incidences into CrossScaleStore
            md = sha256(core["e_cols"].astype("<i8").tobytes()).hexdigest()
            blk_r = content_id("blk", ["unified_ibd", "ibd_clade_v2", role, c, core["start_cm"], core["end_cm"], md])
            store.add_block(EvidenceBlock(
                block_id=blk_r,
                build="GRCh37",
                map_id="grch37_1240k_std",
                chrom=c,
                start_cm=core["start_cm"],
                end_cm=core["end_cm"],
                n_markers=int(len(core["e_cols"])),
                marker_digest=md,
                source_release=source_release,
                source_panel=source_panel,
                view_name="unified_ibd",
                split_role=role,
                provenance={"window_type": "ibd_core_proj"},
            ))
            masters = role_data[role]["masters"]
            gids = role_data[role]["gids"]
            units = role_data[role]["units"]
            sites = role_data[role]["site"]
            for pi in range(len(rows_r)):
                is_true = int(core_scores[role]["true_ibd"][pi, ci]) == 1
                obs_k = int(n_obs[pi])
                sup = obs_k >= MIN_OBS_CORE
                if not is_true and (not sup or v2_llr[pi] < 1.0):
                    continue
                rel_cls = (
                    ("same_site_non_close" if int(sites[pi]) in core["fit_sites"] else "cross_site_non_close")
                    if is_true else "outside_control"
                )
                store.add_incidence(
                    PersonPatternIncidence(
                        person_id=masters[pi],
                        genetic_id=gids[pi],
                        vertex_id=core["vertex_id"],
                        block_id=blk_r,
                        view_name="unified_ibd",
                        split_role=role,
                        posterior_any=round(_sigmoid_scalar(float(v2_llr[pi])), 6) if sup else None,
                        posterior_copy0=None,
                        posterior_copy1=None,
                        posterior_both=None,
                        posterior_neither=None,
                        llr=round(float(v2_llr[pi]), 6) if sup else 0.0,
                        n_obs_markers=obs_k,
                        supported=sup,
                        competing_set_id=core["comp_set_id"],
                        relation_class=rel_cls,
                    ),
                    family_unit=units[pi],
                )

    # --- STEP 4 (Discovery calibration & nomination locking before touching evaluation) ---
    # 4a. Calibrate allele blending weight alpha in {0.0, 0.05, ..., 0.50} on discovery held-out carriers
    alpha_grid = [round(0.05 * k, 2) for k in range(11)]
    disc_alpha_losses = np.zeros(len(alpha_grid), dtype=np.float64)
    disc_alpha_calls = 0
    for ci, core in enumerate(cores):
        pos_d = (core_scores["discovery"]["n_obs"][:, ci] >= MIN_OBS_CORE) & (core_scores["discovery"]["true_ibd"][:, ci] == 1)
        if int(pos_d.sum()) == 0:
            continue
        t_pos = unpack_dosage(packed, disc_rows[pos_d], core["e_cols"])
        obs_t = (t_pos == 0) | (t_pos == 2)
        if int(obs_t.sum()) == 0:
            continue
        yt = (t_pos == 2).astype(np.float64)
        p_pc_dummy = np.repeat(core["mu"][None, :], len(t_pos), axis=0)
        preds_d = _loo_allele_predictions(core, t_pos, core["p_sld_core"], p_pc_dummy)
        for ai, a_val in enumerate(alpha_grid):
            p_blend = (1.0 - a_val) * preds_d["ibd_v2_loo"] + a_val * preds_d["sld_core"]
            disc_alpha_losses[ai] += float(((yt - p_blend) ** 2)[obs_t].sum())
        disc_alpha_calls += int(obs_t.sum())
    best_alpha = float(alpha_grid[int(np.argmin(disc_alpha_losses))]) if disc_alpha_calls > 0 else 0.15

    # 4b. Calibrate global carrier combination weights on discovery (interior & sparse+flank)
    def _calibrate_pair_weight(s1_mat: np.ndarray, s2_mat: np.ndarray) -> tuple[float, float]:
        xs1, xs2, ys = [], [], []
        for ci in range(n_cores):
            sup = core_scores["discovery"]["n_obs"][:, ci] >= MIN_OBS_CORE
            y = core_scores["discovery"]["true_ibd"][sup, ci].astype(np.float64)
            if y.sum() < 1:
                continue
            a = s1_mat[sup, ci]
            b = s2_mat[sup, ci]
            # Standardize per core on discovery
            a = (a - a.mean()) / max(float(a.std()), 1e-6)
            b = (b - b.mean()) / max(float(b.std()), 1e-6)
            xs1.append(a)
            xs2.append(b)
            ys.append(y)
        if not ys:
            return 1.0, 0.25
        X_cal = np.column_stack([np.concatenate(xs1), np.concatenate(xs2)])
        y_cal = np.concatenate(ys)
        m = fit_logistic_ridge(X_cal, y_cal, lam=5.0)
        w1 = max(0.05, float(m.beta[1]))
        w2 = max(0.0, float(m.beta[2]))
        return round(w1, 6), round(w2, 6)

    w_int_ibd, w_int_sld = _calibrate_pair_weight(core_scores["discovery"]["v2_copy"], core_scores["discovery"]["int_sld"])
    w_sp_ibd, w_sp_flank = _calibrate_pair_weight(core_scores["discovery"]["v2_sparse"], core_scores["discovery"]["flank_sld"])

    # 4c. Screen Endpoint B1 (core ibd_v2_copy -> flanking short_ld template) on discovery
    # Precompute pc_tech residuals per unique flanking short-LD template for fast exact pre-screening
    unique_flank_vis = sorted({fe["vi"] for core in cores for fe in core["flank_edges"]})
    flank_resid_disc: dict[int, np.ndarray] = {}
    for vi in unique_flank_vis:
        yv = S_mat["discovery"][:, vi]
        val = np.isfinite(yv)
        r_vec = np.zeros(len(yv), dtype=np.float64)
        if int(val.sum()) >= 80 and yv[val].sum() >= 15.0 and (val.sum() - yv[val].sum()) >= 15.0:
            m0_g = fit_logistic_ridge(cov_X["discovery"][val], yv[val], lam=1.0)
            r_vec[val] = yv[val] - m0_g.predict(cov_X["discovery"][val])
        flank_resid_disc[vi] = r_vec

    def _screen_b1(disc_v2: np.ndarray, disc_obs: np.ndarray, perm_idx: np.ndarray | None = None) -> list[dict[str, Any]]:
        v2_use = disc_v2[perm_idx] if perm_idx is not None else disc_v2
        obs_use = disc_obs[perm_idx] if perm_idx is not None else disc_obs
        pre: list[tuple[float, int, dict[str, Any]]] = []
        for ci, core in enumerate(cores):
            if not core["flank_edges"]:
                continue
            sup_c = obs_use[:, ci] >= MIN_OBS_CORE
            x_core = np.clip(v2_use[:, ci], -10.0, 30.0)
            for fe in core["flank_edges"]:
                vi = fe["vi"]
                y_fl = S_mat["discovery"][:, vi]
                both = sup_c & np.isfinite(y_fl)
                n_b = int(both.sum())
                if n_b < 80:
                    continue
                rv = flank_resid_disc[vi][both]
                denom_r = float((rv ** 2).sum())
                if denom_r <= 1e-12:
                    continue
                xc = x_core[both] - float(x_core[both].mean())
                denom_x = float((xc ** 2).sum())
                if denom_x <= 1e-12:
                    continue
                z_est = float((xc * rv).sum() / math.sqrt(denom_x * denom_r)) * math.sqrt(n_b)
                if z_est > 1.0:
                    pre.append((z_est, ci, fe))

        pre.sort(key=lambda t: (-t[0], t[1], t[2]["vi"]))
        # Refine top 160 candidates with exact logistic deviance gain over pc_tech
        by_core: dict[int, list[dict[str, Any]]] = defaultdict(list)
        for _, ci, fe in pre[:160]:
            core = cores[ci]
            vi = fe["vi"]
            y_fl = S_mat["discovery"][:, vi]
            both = (obs_use[:, ci] >= MIN_OBS_CORE) & np.isfinite(y_fl)
            yb = y_fl[both]
            if len(yb) < 80 or yb.sum() < 15.0 or (len(yb) - yb.sum()) < 15.0:
                continue
            x_core = np.clip(v2_use[both, ci], -10.0, 30.0)[:, None]
            Xb = cov_X["discovery"][both]
            m0 = fit_logistic_ridge(Xb, yb, lam=1.0)
            m1 = fit_logistic_ridge(np.hstack([Xb, x_core]), yb, lam=1.0)
            dg = float(m0.deviance - m1.deviance)
            if dg > 0.0 and float(m1.beta[-1]) > 0.0:
                by_core[ci].append({
                    "core_idx": ci,
                    "core_vid": core["vertex_id"],
                    "chrom": core["chrom"],
                    "core_start": core["start_cm"],
                    "core_end": core["end_cm"],
                    "flank_vi": vi,
                    "flank_vid": fe["vid"],
                    "side": fe["side"],
                    "flank_start": fe["start_cm"],
                    "flank_end": fe["end_cm"],
                    "fit_enrich": round(fe["enrich"], 6),
                    "disc_n": int(both.sum()),
                    "disc_dev_gain": round(dg, 6),
                    "disc_beta": round(float(m1.beta[-1]), 6),
                })

        cands: list[dict[str, Any]] = []
        for ci in sorted(by_core):
            links = sorted(by_core[ci], key=lambda r: (-r["disc_dev_gain"], r["flank_vi"]))
            cands.extend(links[:MAX_B1_PER_CORE])
        cands.sort(key=lambda r: (-r["disc_dev_gain"], r["core_idx"], r["flank_vi"]))
        return cands[:MAX_B1_LINKS]

    b1_proposals = _screen_b1(core_scores["discovery"]["v2_copy"], core_scores["discovery"]["n_obs"])

    # Record discovery B1 cross-scale edges and nominated short-LD evaluation incidences
    nominated_sld_vi = {p["flank_vi"] for p in b1_proposals}
    for ci, core in enumerate(cores):
        for fe in core["flank_edges"]:
            nominated_sld_vi.add(fe["vi"])
    for vi in sorted(nominated_sld_vi):
        vmeta = sld_vertices[vi]
        w = sld_windows[vmeta["window_idx"]]
        for role in eval_roles:
            blk_r = w["proj_blocks"][role]
            resp_col = S_mat[role][:, vi]
            obs_col = S_obs[role][:, vi]
            masters = role_data[role]["masters"]
            gids = role_data[role]["gids"]
            units = role_data[role]["units"]
            for pi in range(len(masters)):
                obs_k = int(obs_col[pi])
                sup = obs_k >= MIN_OBS_WINDOW and bool(np.isfinite(resp_col[pi]))
                p_val = float(resp_col[pi]) if sup else None
                if not sup or (p_val is not None and p_val < 0.25):
                    continue
                llr_val = math.log(max(p_val, 1e-6) / max(1.0 - p_val, 1e-6))
                store.add_incidence(
                    PersonPatternIncidence(
                        person_id=masters[pi],
                        genetic_id=gids[pi],
                        vertex_id=vmeta["vertex_id"],
                        block_id=blk_r,
                        view_name="unified_ibd",
                        split_role=role,
                        posterior_any=round(p_val, 6),
                        posterior_copy0=None,
                        posterior_copy1=None,
                        posterior_both=None,
                        posterior_neither=None,
                        llr=round(llr_val, 6),
                        n_obs_markers=obs_k,
                        supported=True,
                        competing_set_id=vmeta["comp_set_id"],
                        relation_class=f"cross_scale_proj_{role}",
                    ),
                    family_unit=units[pi],
                )

    calibration_params = {
        "best_alpha_allele": best_alpha,
        "disc_alpha_calls": disc_alpha_calls,
        "w_int_ibd": w_int_ibd,
        "w_int_sld": w_int_sld,
        "w_sp_ibd": w_sp_ibd,
        "w_sp_flank": w_sp_flank,
    }

    lock_result: dict[str, Any] = {
        "calibration": calibration_params,
        "b1_proposals": b1_proposals,
        "census_extra": {
            "sld_windows": len(sld_windows),
            "sld_vertices": n_sld,
            "ibd_cores": n_cores,
            "ibd_two_copy_cores": two_copy_cores_count,
            "single_scale_flanks": len(single_scale_flank_branches),
            "contains_scale_edges": total_contains_edges,
            "flank_short_ld_edges": total_flank_edges,
            "copy_branch_edges": total_copy_branch_edges,
            "cores_with_interior_sld": sum(bool(c["interior_edges"]) for c in cores),
            "cores_with_flank_sld": sum(bool(c["flank_edges"]) for c in cores),
            "b1_nominated": len(b1_proposals),
        },
    }
    if not include_evaluation:
        return lock_result

    # --- STEP 5: Evaluation Stage (Tests A1, A2, B1, B2, C1, C2) ---
    use_cal = frozen_state["calibration"] if frozen_state is not None else calibration_params
    use_b1 = frozen_state["b1_proposals"] if frozen_state is not None else b1_proposals
    alpha_star = float(use_cal["best_alpha_allele"])
    wi_a, wi_b = float(use_cal["w_int_ibd"]), float(use_cal["w_int_sld"])
    ws_a, ws_b = float(use_cal["w_sp_ibd"]), float(use_cal["w_sp_flank"])

    eval_nets = role_data["evaluation"]["net"]
    eval_sites = role_data["evaluation"]["site"]
    eval_units = np.array(role_data["evaluation"]["units"])

    # --- Test A1, A2, and B2 on evaluated cores ---
    eval_a1_rows: list[dict[str, Any]] = []
    eval_a2_rows: list[dict[str, Any]] = []
    eval_b2_rows: list[dict[str, Any]] = []

    for ci, core in enumerate(cores):
        sup_e = core_scores["evaluation"]["n_obs"][:, ci] >= MIN_OBS_CORE
        y_e = core_scores["evaluation"]["true_ibd"][:, ci].astype(bool)
        pos_e = sup_e & y_e
        if int(pos_e.sum()) == 0:
            continue
        neg_all = sup_e & (~y_e)
        net_mask = np.isin(eval_nets, list(core["fit_nets"]))
        neg_net = neg_all & net_mask
        use_all = pos_e | neg_all
        use_net = pos_e | neg_net

        # PC baseline score
        sup_d = core_scores["discovery"]["n_obs"][:, ci] >= MIN_OBS_CORE
        y_d = core_scores["discovery"]["true_ibd"][:, ci].astype(np.float64)
        if int((y_d[sup_d] > 0.5).sum()) >= 2:
            m_pc = fit_logistic_ridge(cov_X["discovery"][sup_d], y_d[sup_d], lam=1.0)
            s_pc_all = m_pc.predict(cov_X["evaluation"][use_all])
            s_pc_net = m_pc.predict(cov_X["evaluation"][use_net])
        else:
            fit_pos = [row_to_meta[int(r)]["pos"] for r in core["use_fit_rows"]]
            centroid = pca_bundle["fit"]["pcs"][fit_pos].mean(axis=0)
            s_pc_all = -np.linalg.norm(pca_bundle["evaluation"]["pcs"][use_all] - centroid[None, :], axis=1)
            s_pc_net = -np.linalg.norm(pca_bundle["evaluation"]["pcs"][use_net] - centroid[None, :], axis=1)

        # Standardize interior/flank combination using discovery mean/std (no evaluation leakage)
        def _comb(m1_d, m2_d, m1_e, m2_e, w1, w2):
            sd1 = max(float(m1_d.std()), 1e-6)
            sd2 = max(float(m2_d.std()), 1e-6)
            z1 = (m1_e - float(m1_d.mean())) / sd1
            z2 = (m2_e - float(m2_d.mean())) / sd2
            return w1 * z1 + w2 * z2

        s_cs_int_e = _comb(
            core_scores["discovery"]["v2_copy"][sup_d, ci],
            core_scores["discovery"]["int_sld"][sup_d, ci],
            core_scores["evaluation"]["v2_copy"][:, ci],
            core_scores["evaluation"]["int_sld"][:, ci],
            wi_a, wi_b,
        )
        s_cs_sp_e = _comb(
            core_scores["discovery"]["v2_sparse"][sup_d, ci],
            core_scores["discovery"]["flank_sld"][sup_d, ci],
            core_scores["evaluation"]["v2_sparse"][:, ci],
            core_scores["evaluation"]["flank_sld"][:, ci],
            ws_a, ws_b,
        )
        s_cs_full_fl_e = _comb(
            core_scores["discovery"]["v2_copy"][sup_d, ci],
            core_scores["discovery"]["flank_sld"][sup_d, ci],
            core_scores["evaluation"]["v2_copy"][:, ci],
            core_scores["evaluation"]["flank_sld"][:, ci],
            ws_a, ws_b,
        )

        y_all = y_e[use_all]
        y_net = y_e[use_net]
        has_net = int(neg_net.sum()) >= 10
        n_cross_site = int(sum(1 for idx_i in np.flatnonzero(pos_e) if int(eval_sites[idx_i]) not in core["fit_sites"]))

        eval_a1_rows.append({
            "core_index": core["core_index"],
            "vertex_id": core["vertex_id"],
            "chrom": core["chrom"],
            "start_cm": core["start_cm"],
            "end_cm": core["end_cm"],
            "has_two_copy": int(core["copy_models"] is not None),
            "n_eval_pos": int(pos_e.sum()),
            "n_eval_cross_site": n_cross_site,
            "n_eval_neg_net": int(neg_net.sum()),
            "auc_pc_all": round(auc_score(y_all, s_pc_all), 6),
            "auc_v1_all": round(auc_score(y_all, core_scores["evaluation"]["v1_hmm"][use_all, ci]), 6),
            "auc_mp_all": round(auc_score(y_all, core_scores["evaluation"]["max_pair"][use_all, ci]), 6),
            "auc_v2_all": round(auc_score(y_all, core_scores["evaluation"]["v2_copy"][use_all, ci]), 6),
            "auc_cs_int_all": round(auc_score(y_all, s_cs_int_e[use_all]), 6),
            "auc_pc_net": round(auc_score(y_net, s_pc_net), 6) if has_net else ".",
            "auc_v1_net": round(auc_score(y_net, core_scores["evaluation"]["v1_hmm"][use_net, ci]), 6) if has_net else ".",
            "auc_mp_net": round(auc_score(y_net, core_scores["evaluation"]["max_pair"][use_net, ci]), 6) if has_net else ".",
            "auc_v2_net": round(auc_score(y_net, core_scores["evaluation"]["v2_copy"][use_net, ci]), 6) if has_net else ".",
            "auc_cs_int_net": round(auc_score(y_net, s_cs_int_e[use_net]), 6) if has_net else ".",
        })

        # Endpoint B2: 50%-masked sparse core + flanking short-LD (on cores with >= 1 flank_short_ld edge)
        if core["flank_edges"] and has_net:
            eval_b2_rows.append({
                "core_index": core["core_index"],
                "vertex_id": core["vertex_id"],
                "chrom": core["chrom"],
                "n_flank_edges": len(core["flank_edges"]),
                "n_eval_pos": int(pos_e.sum()),
                "auc_pc_net": round(auc_score(y_net, s_pc_net), 6),
                "auc_flank_sld_only_net": round(auc_score(y_net, core_scores["evaluation"]["flank_sld"][use_net, ci]), 6),
                "auc_sparse_v2_net": round(auc_score(y_net, core_scores["evaluation"]["v2_sparse"][use_net, ci]), 6),
                "auc_sparse_v2_plus_flank_net": round(auc_score(y_net, s_cs_sp_e[use_net]), 6),
                "auc_full_v2_net": round(auc_score(y_net, core_scores["evaluation"]["v2_copy"][use_net, ci]), 6),
                "auc_full_v2_plus_flank_net": round(auc_score(y_net, s_cs_full_fl_e[use_net]), 6),
            })

        # Endpoint A2: Strict leave-one-1cM-block-out allele prediction
        pos_rows = eval_rows[pos_e]
        t_pos = unpack_dosage(packed, pos_rows, core["e_cols"])
        obs_t = (t_pos == 0) | (t_pos == 2)
        n_calls = int(obs_t.sum())
        if n_calls > 0:
            yt = (t_pos == 2).astype(np.float64)
            p_pc_mat = _fit_pc_marker_probs(
                packed, disc_rows, pos_rows, core["e_cols"],
                cov_X["discovery"], cov_X["evaluation"][pos_e], core["mu"]
            )
            preds = _loo_allele_predictions(core, t_pos, core["p_sld_core"], p_pc_mat)
            p_cs = (1.0 - alpha_star) * preds["ibd_v2_loo"] + alpha_star * preds["sld_core"]
            b_ref = float(((yt - preds["ref"]) ** 2)[obs_t].mean())
            b_pc = float(((yt - preds["pc"]) ** 2)[obs_t].mean())
            b_mp = float(((yt - preds["max_pair_loo"]) ** 2)[obs_t].mean())
            b_v1 = float(((yt - preds["ibd_v1"]) ** 2)[obs_t].mean())
            b_v2 = float(((yt - preds["ibd_v2_loo"]) ** 2)[obs_t].mean())
            b_sld = float(((yt - preds["sld_core"]) ** 2)[obs_t].mean())
            b_cs = float(((yt - p_cs) ** 2)[obs_t].mean())
            eval_a2_rows.append({
                "core_index": core["core_index"],
                "vertex_id": core["vertex_id"],
                "n_eval_pos": int(pos_e.sum()),
                "n_marker_calls": n_calls,
                "brier_ref": round(b_ref, 6),
                "brier_pc": round(b_pc, 6),
                "brier_max_pair_loo": round(b_mp, 6),
                "brier_ibd_v1": round(b_v1, 6),
                "brier_ibd_v2_loo": round(b_v2, 6),
                "brier_sld_core": round(b_sld, 6),
                "brier_cross_scale": round(b_cs, 6),
                "gain_cs_vs_pc": round(b_pc - b_cs, 6),
                "gain_cs_vs_v1": round(b_v1 - b_cs, 6),
                "gain_cs_vs_v2": round(b_v2 - b_cs, 6),
                "gain_cs_vs_mp_loo": round(b_mp - b_cs, 6),
                "gain_v2_vs_mp_loo": round(b_mp - b_v2, 6),
            })

    # --- Test B1: Core ibd_v2_copy -> Flanking short_ld template prediction + 199 PC-stratified permutations ---
    def _eval_b1(
        props: list[dict[str, Any]],
        disc_v2: np.ndarray,
        disc_obs: np.ndarray,
        eval_v2: np.ndarray,
        eval_obs: np.ndarray,
        compute_ci: bool = True,
        d_perm: np.ndarray | None = None,
        e_perm: np.ndarray | None = None,
    ) -> list[dict[str, Any]]:
        rows_out = []
        dv2 = disc_v2[d_perm] if d_perm is not None else disc_v2
        dobs = disc_obs[d_perm] if d_perm is not None else disc_obs
        ev2 = eval_v2[e_perm] if e_perm is not None else eval_v2
        eobs = eval_obs[e_perm] if e_perm is not None else eval_obs
        for prop in props:
            ci = int(prop["core_idx"])
            vi = int(prop["flank_vi"])
            yd = S_mat["discovery"][:, vi]
            ye = S_mat["evaluation"][:, vi]
            sup_d = (dobs[:, ci] >= MIN_OBS_CORE) & np.isfinite(yd)
            sup_e = (eobs[:, ci] >= MIN_OBS_CORE) & np.isfinite(ye)
            if int(sup_d.sum()) < 40 or int(sup_e.sum()) < 40:
                continue
            xd = np.clip(dv2[sup_d, ci], -10.0, 30.0)[:, None]
            xe = np.clip(ev2[sup_e, ci], -10.0, 30.0)[:, None]
            yds, yes = yd[sup_d], ye[sup_e]
            m_pool = fit_logistic_ridge(np.zeros((len(yds), 0)), yds, lam=1.0)
            m_pc = fit_logistic_ridge(cov_X["discovery"][sup_d], yds, lam=1.0)
            m_full = fit_logistic_ridge(np.hstack([cov_X["discovery"][sup_d], xd]), yds, lam=1.0)
            p_pool = m_pool.predict(np.zeros((len(yes), 0)))
            p_pc = m_pc.predict(cov_X["evaluation"][sup_e])
            p_full = m_full.predict(np.hstack([cov_X["evaluation"][sup_e], xe]))
            b_pool = expected_binary_brier(yes, p_pool)
            b_pc = expected_binary_brier(yes, p_pc)
            b_full = expected_binary_brier(yes, p_full)
            gain_pc = b_pc - b_full
            loss_diff = (yes * (1.0 - p_pc) ** 2 + (1.0 - yes) * p_pc ** 2) - (yes * (1.0 - p_full) ** 2 + (1.0 - yes) * p_full ** 2)
            se = float(loss_diff.std() / math.sqrt(max(1, len(loss_diff))))
            z_pc = float(loss_diff.mean() / se) if se > 1e-12 else 0.0
            stat = max(0.0, z_pc) if gain_pc > 0 else 0.0
            ci_lo = ci_hi = float("nan")
            if compute_ci:
                _, ci_lo, ci_hi = clustered_bootstrap_gain_ci(yes, p_pc, p_full, eval_units[sup_e], n_boot=300, seed=95007 + ci * 13 + vi)
            rows_out.append({
                "core_idx": ci,
                "core_vid": prop["core_vid"],
                "flank_vid": prop["flank_vid"],
                "chrom": prop["chrom"],
                "side": prop["side"],
                "core_start": prop["core_start"],
                "flank_start": prop["flank_start"],
                "eval_n": int(sup_e.sum()),
                "disc_dev_gain": prop["disc_dev_gain"],
                "brier_pooled": round(b_pool, 6),
                "brier_pc": round(b_pc, 6),
                "brier_pc_core": round(b_full, 6),
                "gain_vs_pooled": round(b_pool - b_full, 6),
                "gain_vs_pc": round(gain_pc, 6),
                "gain_vs_pc_ci_lo": round(ci_lo, 6) if math.isfinite(ci_lo) else ".",
                "gain_vs_pc_ci_hi": round(ci_hi, 6) if math.isfinite(ci_hi) else ".",
                "eval_z_pc": round(z_pc, 6),
                "stat": round(stat, 6),
            })
        return rows_out

    eval_b1_rows = _eval_b1(
        use_b1,
        core_scores["discovery"]["v2_copy"],
        core_scores["discovery"]["n_obs"],
        core_scores["evaluation"]["v2_copy"],
        core_scores["evaluation"]["n_obs"],
        compute_ci=True,
    )

    # 199 PC-stratified permutations for Endpoint B1 (shuffling core scores within PC strata)
    disc_strata, disc_exch = build_pc_strata(pca_bundle["discovery"]["pcs"], role_data["discovery"]["assay"], pca_bundle["discovery"]["cov"])
    eval_strata, eval_exch = build_pc_strata(pca_bundle["evaluation"]["pcs"], role_data["evaluation"]["assay"], pca_bundle["evaluation"]["cov"])
    perm_b1_max = np.zeros(n_permutations, dtype=np.float64)
    if n_permutations > 0 and n_cores > 0:
        def _run_b1_perm(rep: int) -> float:
            rng = np.random.default_rng([SEED_CS_PERM, 1, rep])
            dp = permute_within_strata(rng, disc_strata)
            ep = permute_within_strata(rng, eval_strata)
            p_props = _screen_b1(core_scores["discovery"]["v2_copy"], core_scores["discovery"]["n_obs"], perm_idx=dp)
            if not p_props:
                return 0.0
            p_ev = _eval_b1(
                p_props,
                core_scores["discovery"]["v2_copy"],
                core_scores["discovery"]["n_obs"],
                core_scores["evaluation"]["v2_copy"],
                core_scores["evaluation"]["n_obs"],
                compute_ci=False,
                d_perm=dp,
                e_perm=ep,
            )
            return max((float(r["stat"]) for r in p_ev), default=0.0)

        if workers > 1:
            global _B1_PERM_FN
            _B1_PERM_FN = _run_b1_perm
            with mp.get_context("fork").Pool(workers) as pool:
                perm_b1_max[:] = pool.map(_b1_perm_worker, range(n_permutations))
        else:
            for rep in range(n_permutations):
                perm_b1_max[rep] = _run_b1_perm(rep)

    for row in eval_b1_rows:
        obs_s = float(row["stat"])
        p_max = float((1 + int((perm_b1_max >= obs_s).sum())) / (1 + n_permutations)) if n_permutations > 0 else 1.0
        row["p_max_pc_perm"] = round(p_max, 6)
        row["pass_b1"] = int(row["gain_vs_pc"] > 0.0 and p_max <= 0.05)

    # Also count evaluable single-scale IBD flanking branches for direct coverage comparison
    single_scale_flank_eval = 0
    core_vid_to_idx = {c["vertex_id"]: i for i, c in enumerate(cores)}
    for fb in single_scale_flank_branches:
        ci = core_vid_to_idx[fb["core_vid"]]
        d_dos = unpack_dosage(packed, disc_rows, fb["e_cols"])
        e_dos = unpack_dosage(packed, eval_rows, fb["e_cols"])
        d_sum, _, _, d_obs = _score_against_fit(fb["fitted"], fb["c_dos"], d_dos, fb["e_block"], fb["n_blocks"], fb["mu"], fb["var"], fb["is_rare"])
        e_sum, _, _, e_obs = _score_against_fit(fb["fitted"], fb["c_dos"], e_dos, fb["e_block"], fb["n_blocks"], fb["mu"], fb["var"], fb["is_rare"])
        sup_d = (core_scores["discovery"]["n_obs"][:, ci] >= MIN_OBS_CORE) & (d_obs >= 10)
        sup_e = (core_scores["evaluation"]["n_obs"][:, ci] >= MIN_OBS_CORE) & (e_obs >= 10)
        if int((d_sum[sup_d] >= 1.5).sum()) >= 5 and int((e_sum[sup_e] >= 1.5).sum()) >= 3:
            single_scale_flank_eval += 1

    # --- Test C1: Flanking short_ld alone -> Copy A vs Copy B differentiation on two-copy cores ---
    eval_c1_rows: list[dict[str, Any]] = []
    for ci, core in enumerate(cores):
        cm = core["copy_models"]
        if cm is None or not core["copy_flank_contrasts"]:
            continue
        # Score discovery and evaluation individuals on Copy 0 vs Copy 1 using core markers
        c_scores: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        for role in ("discovery", "evaluation"):
            rows_r = role_data[role]["rows"]
            t_dos = unpack_dosage(packed, rows_r, core["e_cols"])
            l0, _, _, obs0 = _score_against_fit(cm["fits"][0]["fitted"], cm["fits"][0]["c_dos"], t_dos, core["e_block"], core["n_blocks"], core["mu"], core["var"], core["is_rare"])
            l1, _, _, _ = _score_against_fit(cm["fits"][1]["fitted"], cm["fits"][1]["c_dos"], t_dos, core["e_block"], core["n_blocks"], core["mu"], core["var"], core["is_rare"])
            c_scores[role] = (l0, l1, obs0)

        l0_e, l1_e, obs_e = c_scores["evaluation"]
        conf_e = (obs_e >= MIN_OBS_CORE) & (np.maximum(l0_e, l1_e) >= COPY_CONF_LLR) & (np.abs(l0_e - l1_e) >= COPY_CONF_LLR)
        y_copy_e = (l0_e[conf_e] > l1_e[conf_e]).astype(np.float64)
        if int(y_copy_e.sum()) < 2 or int((1.0 - y_copy_e).sum()) < 2:
            continue

        # Flanking short-LD contrast score (ZERO core markers!)
        fl_sc_e = np.zeros(int(conf_e.sum()), dtype=np.float64)
        fl_sc_d = np.zeros(len(disc_rows), dtype=np.float64)
        idx_e = np.flatnonzero(conf_e)
        for cf in core["copy_flank_contrasts"]:
            vi, diff = cf["vi"], cf["diff"]
            re = S_mat["evaluation"][idx_e, vi]
            rd = S_mat["discovery"][:, vi]
            fl_sc_e += np.where(np.isfinite(re), diff * (re - sld_ref_mean[vi]), 0.0)
            fl_sc_d += np.where(np.isfinite(rd), diff * (rd - sld_ref_mean[vi]), 0.0)

        # PC baseline trained on discovery confident copy carriers (or fit copy PC centroid difference)
        l0_d, l1_d, obs_d = c_scores["discovery"]
        conf_d = (obs_d >= MIN_OBS_CORE) & (np.maximum(l0_d, l1_d) >= COPY_CONF_LLR) & (np.abs(l0_d - l1_d) >= COPY_CONF_LLR)
        y_copy_d = (l0_d[conf_d] > l1_d[conf_d]).astype(np.float64)
        if int(y_copy_d.sum()) >= 2 and int((1.0 - y_copy_d).sum()) >= 2:
            m_pc = fit_logistic_ridge(cov_X["discovery"][conf_d], y_copy_d, lam=1.0)
            m_fl = fit_logistic_ridge(fl_sc_d[conf_d][:, None], y_copy_d, lam=1.0)
            m_both = fit_logistic_ridge(np.hstack([cov_X["discovery"][conf_d], fl_sc_d[conf_d][:, None]]), y_copy_d, lam=1.0)
            p_pc = m_pc.predict(cov_X["evaluation"][conf_e])
            p_fl = m_fl.predict(fl_sc_e[:, None])
            p_both = m_both.predict(np.hstack([cov_X["evaluation"][conf_e], fl_sc_e[:, None]]))
            auc_pc = auc_score(y_copy_e > 0.5, p_pc)
            auc_fl = auc_score(y_copy_e > 0.5, fl_sc_e)
            auc_both = auc_score(y_copy_e > 0.5, p_both)
            b_pc = expected_binary_brier(y_copy_e, p_pc)
            b_both = expected_binary_brier(y_copy_e, p_both)
            b_gain = b_pc - b_both
        else:
            c0 = pca_bundle["fit"]["pcs"][cm["fit_pos"][0]].mean(axis=0)
            c1 = pca_bundle["fit"]["pcs"][cm["fit_pos"][1]].mean(axis=0)
            s_pc = -np.linalg.norm(pca_bundle["evaluation"]["pcs"][conf_e] - c0[None, :], axis=1) + np.linalg.norm(pca_bundle["evaluation"]["pcs"][conf_e] - c1[None, :], axis=1)
            auc_pc = auc_score(y_copy_e > 0.5, s_pc)
            auc_fl = auc_score(y_copy_e > 0.5, fl_sc_e)
            auc_both = auc_fl
            b_pc = float("nan")
            b_both = float("nan")
            b_gain = float("nan")

        eval_c1_rows.append({
            "core_index": core["core_index"],
            "vertex_id": core["vertex_id"],
            "chrom": core["chrom"],
            "n_copy_branch_edges": len(core["copy_flank_contrasts"]),
            "n_eval_copy0": int(y_copy_e.sum()),
            "n_eval_copy1": int((1.0 - y_copy_e).sum()),
            "auc_pc": round(auc_pc, 6),
            "auc_flank_sld": round(auc_fl, 6),
            "auc_pc_plus_flank_sld": round(auc_both, 6),
            "brier_pc": round(b_pc, 6) if math.isfinite(b_pc) else ".",
            "brier_pc_plus_flank": round(b_both, 6) if math.isfinite(b_both) else ".",
            "gain_brier_vs_pc": round(b_gain, 6) if math.isfinite(b_gain) else ".",
        })

    # --- Test C2: Left-flank short_ld -> Right-flank short_ld coupling among core carriers ---
    eval_c2_rows: list[dict[str, Any]] = []
    for ci, core in enumerate(cores):
        has_l = any(fe["side"] == "left" for fe in core["flank_edges"])
        has_r = any(fe["side"] == "right" for fe in core["flank_edges"])
        if not (has_l and has_r):
            continue
        carr_d = (core_scores["discovery"]["n_obs"][:, ci] >= MIN_OBS_CORE) & (core_scores["discovery"]["v2_copy"][:, ci] >= 2.0)
        carr_e = (core_scores["evaluation"]["n_obs"][:, ci] >= MIN_OBS_CORE) & (core_scores["evaluation"]["v2_copy"][:, ci] >= 2.0)
        if int(carr_d.sum()) < 10 or int(carr_e.sum()) < 10:
            continue
        # Predict whether right-flank short-LD score exceeds discovery median from left-flank short-LD + pc_tech
        med_r = float(np.median(core_scores["discovery"]["flank_right_sld"][carr_d, ci]))
        yd = (core_scores["discovery"]["flank_right_sld"][carr_d, ci] > med_r).astype(np.float64)
        ye = (core_scores["evaluation"]["flank_right_sld"][carr_e, ci] > med_r).astype(np.float64)
        if yd.sum() < 3 or (len(yd) - yd.sum()) < 3 or ye.sum() < 2 or (len(ye) - ye.sum()) < 2:
            continue
        xl_d = core_scores["discovery"]["flank_left_sld"][carr_d, ci][:, None]
        xl_e = core_scores["evaluation"]["flank_left_sld"][carr_e, ci][:, None]
        m_pc = fit_logistic_ridge(cov_X["discovery"][carr_d], yd, lam=1.0)
        m_lr = fit_logistic_ridge(np.hstack([cov_X["discovery"][carr_d], xl_d]), yd, lam=1.0)
        b_pc = expected_binary_brier(ye, m_pc.predict(cov_X["evaluation"][carr_e]))
        b_lr = expected_binary_brier(ye, m_lr.predict(np.hstack([cov_X["evaluation"][carr_e], xl_e])))
        eval_c2_rows.append({
            "core_index": core["core_index"],
            "vertex_id": core["vertex_id"],
            "chrom": core["chrom"],
            "n_eval_carriers": int(carr_e.sum()),
            "brier_pc": round(b_pc, 6),
            "brier_pc_left_flank": round(b_lr, 6),
            "gain_vs_pc": round(b_pc - b_lr, 6),
        })

    lock_result.update({
        "eval_a1": eval_a1_rows,
        "eval_a2": eval_a2_rows,
        "eval_b1": eval_b1_rows,
        "eval_b2": eval_b2_rows,
        "eval_c1": eval_c1_rows,
        "eval_c2": eval_c2_rows,
        "single_scale_flank_eval": single_scale_flank_eval,
        "perm_b1": {
            "test": "B1_core_to_flank_short_ld",
            "permutations": n_permutations,
            "disc_n": len(disc_strata),
            "disc_exchangeable": disc_exch,
            "eval_n": len(eval_strata),
            "eval_exchangeable": eval_exch,
            "perm_max_median": round(float(np.median(perm_b1_max)), 6) if len(perm_b1_max) else 0.0,
            "perm_max_p95": round(float(np.quantile(perm_b1_max, 0.95)), 6) if len(perm_b1_max) else 0.0,
        },
    })
    return lock_result
