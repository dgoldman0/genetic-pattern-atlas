"""Builder 2 (short_ld_v1): 0.5 cM multi-marker local haplotypes, 1.5 cM compound branches,
within-window LD coherence, and unrestricted cross-chromosome discovery with PCA controls.
"""
from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
import math
import multiprocessing as mp
from typing import Any

import numpy as np

from baselines import (
    build_pc_strata,
    clustered_bootstrap_gain_ci,
    expected_binary_brier,
    fit_logistic_ridge,
    permute_within_strata,
    tech_design_matrix,
)
from records_io import N_PERMUTATIONS, PILOT_CHROMS, SEED_EM, SEED_PERM, unpack_dosage
from schema import EvidenceBlock, PatternEdge, PatternVertex, PersonPatternIncidence, content_id

WINDOW_CM = 0.5
MIN_WINDOW_MARKERS = 12
MIN_REF_COVER = 0.30
MIN_REF_FREQ = 0.03
MAX_REF_FREQ = 0.97
MIN_OBS_WINDOW = 6
MIN_TEMPLATE_MASS = 10.0
MIN_BIC_GAIN = 10.0
MIN_TEMPLATE_DIFF = 0.08
MAX_TEMPLATES = 4
MIN_BRANCH_MASS = 15.0
MIN_CROSS_MASS = 20.0
MAX_PROPOSALS_PER_PAIR = 15
ERROR_RATE = 0.005

_SLD_PERM_FN = None


def _sld_perm_worker(rep: int) -> tuple[float, float, float]:
    return _SLD_PERM_FN(rep)


def _calls(raw: np.ndarray) -> np.ndarray:
    """Unambiguous single draws: 0 -> 0, 2 -> 1, het(1)/missing(3) -> -1."""
    return np.array([0, -1, 1, -1], dtype=np.int8)[raw]


def _evidence_probs(p: np.ndarray, e: float = ERROR_RATE) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    s = 1.0 - 2.0 * e
    bg = e + s * p
    lo = e + s * 0.5 * p
    hi = e + s * 0.5 * (1.0 + p)
    return np.clip(bg, 1e-6, 1.0 - 1e-6), np.clip(lo, 1e-6, 1.0 - 1e-6), np.clip(hi, 1e-6, 1.0 - 1e-6)


def _project_templates(
    data: np.ndarray,
    p: np.ndarray,
    templates: np.ndarray,
    prior: np.ndarray,
    min_obs: int = MIN_OBS_WINDOW,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Project observations onto K templates + background. Returns (resp (K, N), valid (N,), n_obs (N,))."""
    zeros = (data == 0).astype(np.float64)
    ones = (data == 1).astype(np.float64)
    n_obs = (data >= 0).sum(axis=1)
    valid = n_obs >= min_obs
    bg, lo, hi = _evidence_probs(p)
    q = np.clip(lo[None, :] + (hi - lo)[None, :] * templates, 1e-6, 1.0 - 1e-6)
    ll = zeros @ np.log((1.0 - q) / (1.0 - bg[None, :])).T + ones @ np.log(q / bg[None, :]).T
    log_w = np.column_stack([np.zeros(len(data), dtype=np.float64), ll]) + np.log(np.clip(prior, 1e-12, 1.0))[None, :]
    log_w -= log_w.max(axis=1, keepdims=True)
    w = np.exp(log_w)
    w /= w.sum(axis=1, keepdims=True)
    resp = w[:, 1:].T
    resp[:, ~valid] = np.nan
    return resp, valid, n_obs


def _kmeans_init(emb: np.ndarray, k: int, seed: int) -> np.ndarray:
    """Deterministic farthest-point + Lloyd clustering in spectral embedding space."""
    n = len(emb)
    # Deterministic first center: farthest from origin
    norms = (emb ** 2).sum(axis=1)
    centers = [emb[int(np.argmax(norms))].copy()]
    for _ in range(1, k):
        d2 = np.min([((emb - c[None, :]) ** 2).sum(axis=1) for c in centers], axis=0)
        centers.append(emb[int(np.argmax(d2))].copy())
    C = np.stack(centers, axis=0)
    labels = np.zeros(n, dtype=np.int64)
    for _ in range(10):
        d2 = ((emb[:, None, :] - C[None, :, :]) ** 2).sum(axis=2)
        new_labels = np.argmin(d2, axis=1)
        if np.array_equal(new_labels, labels):
            break
        labels = new_labels
        for j in range(k):
            mask = labels == j
            if np.any(mask):
                C[j] = emb[mask].mean(axis=0)
    return labels


def _fit_local_templates(data: np.ndarray, p: np.ndarray, window_seed: int) -> dict[str, Any] | None:
    """Fit K in {1..4} multi-marker local haplotypes + background via integrated-evidence EM."""
    n_obs = (data >= 0).sum(axis=1)
    valid = n_obs >= MIN_OBS_WINDOW
    n_valid = int(valid.sum())
    if n_valid < 25 or len(p) < MIN_WINDOW_MARKERS:
        return None
    zeros = (data == 0).astype(np.float64)
    ones = (data == 1).astype(np.float64)
    bg, lo, hi = _evidence_probs(p)
    zero_ll = zeros * np.log((1.0 - lo) / (1.0 - bg)) + ones * np.log(lo / bg)
    one_ll = zeros * np.log((1.0 - hi) / (1.0 - bg)) + ones * np.log(hi / bg)

    # Spectral kernel on valid catalog rows
    v_idx = np.flatnonzero(valid)
    g_std = (ones[v_idx] - (zeros[v_idx] + ones[v_idx]) * bg[None, :]) / np.sqrt(bg * (1.0 - bg))[None, :]
    kernel = g_std @ g_std.T
    np.fill_diagonal(kernel, 0.0)
    degree = kernel.sum(axis=1)
    centered = kernel - kernel.mean(axis=1, keepdims=True)
    centered -= centered.mean(axis=0, keepdims=True)
    eigvals, eigvecs = np.linalg.eigh(centered)
    top_d = min(4, eigvecs.shape[1])
    emb = eigvecs[:, -top_d:][:, ::-1]

    best_obj = MIN_BIC_GAIN
    best_model: dict[str, Any] | None = None

    for k in range(1, MAX_TEMPLATES + 1):
        weights = np.zeros((k, len(data)), dtype=np.float64)
        if k == 1:
            med = float(np.median(degree))
            weights[0, v_idx] = np.where(degree >= med, 0.92, 0.25)
        else:
            labs = _kmeans_init(emb[:, : min(k, top_d)], k, window_seed + k)
            for j in range(k):
                weights[j, v_idx[labs == j]] = 0.90
        for step in range(10):
            mass = weights.sum(axis=1)
            bg_mass = max(0.0, float(n_valid) - float(mass.sum()))
            pi = np.r_[bg_mass, mass] + 1.0
            pi /= pi.sum()
            z0 = np.log(np.clip(1.0 - p, 1e-12, 1.0))[None, :] + weights @ zero_ll
            z1 = np.log(np.clip(p, 1e-12, 1.0))[None, :] + weights @ one_ll
            norm = np.logaddexp(z0, z1)
            seq = np.exp(z1 - norm)
            if step < 9:
                resp, _, _ = _project_templates(data, p, seq, pi, min_obs=MIN_OBS_WINDOW)
                weights = np.nan_to_num(resp, nan=0.0)
        mass = weights.sum(axis=1)
        if float(mass.min()) < MIN_TEMPLATE_MASS:
            continue
        # Ensure templates are genuinely distinct in sequence probability space
        distinct = True
        for a in range(k):
            for b in range(a + 1, k):
                if float(np.abs(seq[a] - seq[b]).mean()) < MIN_TEMPLATE_DIFF:
                    distinct = False
                    break
            if not distinct:
                break
        if not distinct:
            continue
        alloc = np.vstack([np.maximum(0.0, 1.0 - weights.sum(axis=0)), weights])[:, valid]
        penalty = float((alloc * np.log(np.maximum(alloc, 1e-30) / pi[:, None])).sum())
        obj = float(norm.sum()) - penalty - 0.5 * k * math.log(n_valid)
        if obj > best_obj:
            best_obj = obj
            order = np.argsort(-mass, kind="mergesort")
            pi_ord = np.r_[pi[0], pi[1:][order]]
            best_model = {
                "seq": seq[order],
                "prior": pi_ord,
                "mass": mass[order],
                "obj": obj,
                "k": k,
            }
    return best_model


def _vectorized_cross_screen(
    X_mat: np.ndarray,
    chroms: np.ndarray,
    cov_X: np.ndarray,
    mode: str,
    chrom_perms: dict[int, np.ndarray] | None = None,
    max_candidates_per_pair: int = 45,
) -> dict[tuple[int, int], list[tuple[float, int, int]]]:
    """Fast vectorized screening across all cross-chromosome vertex pairs (raw or PC-residualized)."""
    n_p, n_v = X_mat.shape
    work = X_mat.copy()
    if chrom_perms is not None:
        for c in PILOT_CHROMS:
            idx = np.flatnonzero(chroms == c)
            if len(idx):
                work[:, idx] = X_mat[np.ix_(chrom_perms[c], idx)]

    valid = np.isfinite(work)
    mass_pos = np.nansum(work, axis=0)
    n_sup = valid.sum(axis=0)
    mass_neg = n_sup - mass_pos
    elig = (mass_pos >= MIN_CROSS_MASS) & (mass_neg >= MIN_CROSS_MASS)
    if int(elig.sum()) < 2:
        return {}

    # Prepare residualized or centered matrix Z (N x V) with 0 at missing entries
    Z = np.zeros_like(work)
    if mode == "raw":
        means = np.divide(mass_pos, np.maximum(n_sup, 1))
        Z = np.where(valid, work - means[None, :], 0.0)
    else:
        # OLS residualization against [1, PC1..PC10, assay, coverage] using QR on full sample
        # (for missingness, zero-fill standardized residuals per column on supported rows)
        Xd = np.column_stack([np.ones(n_p, dtype=np.float64), cov_X])
        XtX_base = Xd.T @ Xd + np.diag(np.r_[1e-6, np.full(cov_X.shape[1], 1.0)])
        # Fast vectorized projection for columns with high support (>70%); exact per-col for others
        Q = np.linalg.solve(XtX_base, Xd.T)
        filled = np.where(valid, work, np.divide(mass_pos, np.maximum(n_sup, 1))[None, :])
        betas = Q @ filled
        resid = filled - Xd @ betas
        Z = np.where(valid, resid, 0.0)

    # Normalize Z columns by L2 norm over valid observations
    norms = np.sqrt((Z ** 2).sum(axis=0))
    elig = elig & (norms > 1e-8)
    Zn = np.zeros_like(Z)
    Zn[:, elig] = Z[:, elig] / norms[None, elig]
    V_f = valid.astype(np.float64)

    by_pair: dict[tuple[int, int], list[tuple[float, int, int]]] = {}
    for c1 in PILOT_CHROMS:
        i1 = np.flatnonzero(elig & (chroms == c1))
        if len(i1) == 0:
            continue
        for c2 in PILOT_CHROMS:
            if c1 >= c2:
                continue
            i2 = np.flatnonzero(elig & (chroms == c2))
            if len(i2) == 0:
                continue
            corr = Zn[:, i1].T @ Zn[:, i2]
            n_joint = V_f[:, i1].T @ V_f[:, i2]
            score = np.where(n_joint >= 80.0, np.abs(corr) * np.sqrt(np.maximum(n_joint - 15.0, 1.0)), 0.0)
            flat_k = min(max_candidates_per_pair, score.size)
            if flat_k == 0:
                continue
            top_flat = np.argpartition(-score.ravel(), flat_k - 1)[:flat_k]
            top_flat = top_flat[np.argsort(-score.ravel()[top_flat], kind="mergesort")]
            rows_p = []
            for fi in top_flat:
                a, b = divmod(int(fi), len(i2))
                s_val = float(score[a, b])
                if s_val > 1.5:
                    rows_p.append((s_val, int(i1[a]), int(i2[b])))
            if rows_p:
                by_pair[(c1, c2)] = rows_p
    return by_pair


def run_short_ld_builder(
    store,
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    plan: dict[str, Any],
    pca_bundle: dict[str, Any],
    include_evaluation: bool = False,
    frozen_tracks: dict[str, list[dict[str, Any]]] | None = None,
    n_permutations: int = N_PERMUTATIONS,
    workers: int = 1,
) -> dict[str, Any]:
    """Populate short_ld_v1 0.5 cM haplotypes and 1.5 cM branches and run Endpoints 2A, 2B, 2C."""
    view_name = "unrelated_sites"
    builder_name = "short_ld_v1"
    v1 = plan["view1_unrelated_sites"]
    source_release = plan["release"]
    source_panel = "merged_45panel"

    role_data: dict[str, dict[str, Any]] = {}
    for role in ("reference", "catalog", "discovery", "evaluation"):
        entries = v1[role]
        role_data[role] = {
            "rows": np.array([e[0] for e in entries], dtype=np.int64),
            "site": np.array([e[1] for e in entries], dtype=np.int64),
            "net": np.array([e[2] for e in entries], dtype=np.int64),
            "assay": np.array([e[3] for e in entries], dtype=np.int64),
            "masters": [str(e[5]) for e in entries],
            "gids": [str(e[6]) for e in entries],
        }

    ref_rows = role_data["reference"]["rows"]
    cat_rows = role_data["catalog"]["rows"]
    disc_rows = role_data["discovery"]["rows"]
    eval_rows = role_data["evaluation"]["rows"]
    roles_proj = ("discovery", "evaluation") if include_evaluation else ("discovery",)

    cov_X = {
        r: tech_design_matrix(pca_bundle[r]["pcs"], role_data[r]["assay"], pca_bundle[r]["cov"])
        for r in roles_proj
    }

    # --- Step 1: Fit 0.5 cM local haplotype templates on catalog ---
    windows: list[dict[str, Any]] = []
    vertices_meta: list[dict[str, Any]] = []
    proj_mats: dict[str, list[np.ndarray]] = {r: [] for r in roles_proj}
    obs_mats: dict[str, list[np.ndarray]] = {r: [] for r in roles_proj}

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
                    model = _fit_local_templates(cat_calls, e_p, SEED_EM + win_counter * 17)
                    if model is not None:
                        md = sha256(e_cols.astype("<i8").tobytes()).hexdigest()
                        cat_blk = content_id("blk", [view_name, builder_name, "catalog", c, start, end, md])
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
                            view_name=view_name,
                            split_role="catalog",
                            provenance={"k_templates": model["k"], "bic_gain": round(model["obj"], 4)},
                        ))
                        cset_id = content_id("cset", [view_name, builder_name, c, start, end, md])
                        w_vids = []
                        w_vidx = []
                        for t_i in range(model["k"]):
                            seq_i = model["seq"][t_i]
                            pd = sha256(np.round(seq_i, 10).astype("<f8").tobytes()).hexdigest()
                            store.set_profile(pd, {"cols": e_cols, "seq": seq_i, "p_ref": e_p})
                            vid = content_id("vtx", [view_name, builder_name, c, start, end, t_i, pd])
                            store.add_vertex(PatternVertex(
                                vertex_id=vid,
                                version=1,
                                builder=builder_name,
                                kind="local_haplotype",
                                view_name=view_name,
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
                            w_vids.append(vid)
                            w_vidx.append(len(vertices_meta))
                            vertices_meta.append({
                                "vertex_id": vid,
                                "window_idx": len(windows),
                                "template_rank": t_i,
                                "chrom": c,
                                "start_cm": start,
                                "end_cm": end,
                                "comp_set_id": cset_id,
                                "e_cols": e_cols,
                                "marker_digest": md,
                            })

                        # Project onto discovery (and evaluation if unlocked)
                        proj_blocks = {}
                        for role in roles_proj:
                            r_calls = _calls(unpack_dosage(packed, role_data[role]["rows"], e_cols))
                            resp, valid_r, n_obs_r = _project_templates(r_calls, e_p, model["seq"], model["prior"])
                            blk_r = content_id("blk", [view_name, builder_name, role, c, start, end, md])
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
                                view_name=view_name,
                                split_role=role,
                                provenance={"supported_people": int(valid_r.sum())},
                            ))
                            proj_blocks[role] = blk_r
                            for t_i in range(model["k"]):
                                proj_mats[role].append(resp[t_i])
                                obs_mats[role].append(n_obs_r)

                        windows.append({
                            "window_idx": len(windows),
                            "chrom": c,
                            "start_cm": start,
                            "end_cm": end,
                            "e_cols": e_cols,
                            "e_p": e_p,
                            "model": model,
                            "vids": w_vids,
                            "vidx": w_vidx,
                            "cset_id": cset_id,
                            "cat_blk": cat_blk,
                            "proj_blocks": proj_blocks,
                        })
            win_counter += 1
            start = round(start + WINDOW_CM, 4)

    n_vtx = len(vertices_meta)
    P_mat = {r: np.column_stack(proj_mats[r]) if n_vtx else np.zeros((len(role_data[r]["rows"]), 0)) for r in roles_proj}
    O_mat = {r: np.column_stack(obs_mats[r]) if n_vtx else np.zeros((len(role_data[r]["rows"]), 0), dtype=np.int64) for r in roles_proj}
    v_chroms = np.array([v["chrom"] for v in vertices_meta], dtype=np.int64)

    # --- Step 2 (Endpoint 2B): 1.5 cM compound branches across consecutive 0.5 cM windows ---
    win_lookup = {(w["chrom"], round(w["start_cm"], 2)): w for w in windows}
    branches: list[dict[str, Any]] = []
    branch_proj: dict[str, list[np.ndarray]] = {r: [] for r in roles_proj}
    total_1_5cm_candidates = 0
    for w in windows:
        c = w["chrom"]
        w_left = win_lookup.get((c, round(w["start_cm"] - WINDOW_CM, 2)))
        w_right = win_lookup.get((c, round(w["start_cm"] + WINDOW_CM, 2)))
        if w_left is None or w_right is None:
            continue
        # Connect up to top 2 templates in each flanking window around the leading core template
        core_vi = w["vidx"][0]
        core_vid = w["vids"][0]
        for li in w_left["vidx"][:2]:
            for ri in w_right["vidx"][:2]:
                total_1_5cm_candidates += 1
                prod_d = P_mat["discovery"][:, li] * P_mat["discovery"][:, core_vi] * P_mat["discovery"][:, ri]
                eff_d = float(np.nansum(prod_d))
                if eff_d < MIN_BRANCH_MASS:
                    continue
                b_vid = content_id("vtx", [view_name, builder_name, "compound_branch", vertices_meta[li]["vertex_id"], core_vid, vertices_meta[ri]["vertex_id"]])
                b_cset = content_id("cset", [view_name, builder_name, "compound_branch", core_vid])
                b_blks = (w_left["cat_blk"], w["cat_blk"], w_right["cat_blk"])
                store.add_vertex(PatternVertex(
                    vertex_id=b_vid,
                    version=1,
                    builder=builder_name,
                    kind="compound_branch",
                    view_name=view_name,
                    chrom=c,
                    chroms=(c,),
                    start_cm=w_left["start_cm"],
                    end_cm=w_right["end_cm"],
                    left_boundary_ci=(w_left["start_cm"], w_left["start_cm"]),
                    right_boundary_ci=(w_right["end_cm"], w_right["end_cm"]),
                    evidence_block_ids=b_blks,
                    competing_set_id=b_cset,
                    copy_resolution="unresolved_pseudohaploid",
                    profile_digest=sha256(f"{li}|{core_vi}|{ri}".encode()).hexdigest(),
                    n_fit_carriers=int(round(eff_d)),
                    eff_mass_fit=round(eff_d, 6),
                    ll_gain=0.0,
                    parent_versions=(vertices_meta[li]["vertex_id"], core_vid, vertices_meta[ri]["vertex_id"]),
                    metadata={"left_vid": vertices_meta[li]["vertex_id"], "core_vid": core_vid, "right_vid": vertices_meta[ri]["vertex_id"]},
                ))
                # Record pairwise left_branch and right_branch edges from core (idempotent across pairs)
                eff_left = float(np.nansum(P_mat["discovery"][:, li] * P_mat["discovery"][:, core_vi]))
                eff_right = float(np.nansum(P_mat["discovery"][:, core_vi] * P_mat["discovery"][:, ri]))
                core_mass = max(float(np.nansum(P_mat["discovery"][:, core_vi])), 1.0)
                store.add_edge(PatternEdge(
                    edge_id=content_id("edg", [core_vid, vertices_meta[li]["vertex_id"], "left_branch"]),
                    src_vertex_id=core_vid,
                    dst_vertex_id=vertices_meta[li]["vertex_id"],
                    relation="left_branch",
                    builder=builder_name,
                    view_name=view_name,
                    split_role="discovery",
                    evidence_block_ids=(w["proj_blocks"]["discovery"], w_left["proj_blocks"]["discovery"]),
                    n_shared=int(round(eff_left)),
                    eff_mass_joint=round(eff_left, 6),
                    effect_size=round(eff_left / core_mass, 6),
                    competing_alternatives=({"alt_id": "no_connection"},),
                ))
                store.add_edge(PatternEdge(
                    edge_id=content_id("edg", [core_vid, vertices_meta[ri]["vertex_id"], "right_branch"]),
                    src_vertex_id=core_vid,
                    dst_vertex_id=vertices_meta[ri]["vertex_id"],
                    relation="right_branch",
                    builder=builder_name,
                    view_name=view_name,
                    split_role="discovery",
                    evidence_block_ids=(w["proj_blocks"]["discovery"], w_right["proj_blocks"]["discovery"]),
                    n_shared=int(round(eff_right)),
                    eff_mass_joint=round(eff_right, 6),
                    effect_size=round(eff_right / core_mass, 6),
                    competing_alternatives=({"alt_id": "no_connection"},),
                ))
                store.add_edge(PatternEdge(
                    edge_id=content_id("edg", [b_vid, core_vid, "contains"]),
                    src_vertex_id=b_vid,
                    dst_vertex_id=core_vid,
                    relation="contains",
                    builder=builder_name,
                    view_name=view_name,
                    split_role="discovery",
                    evidence_block_ids=(w_left["proj_blocks"]["discovery"], w["proj_blocks"]["discovery"], w_right["proj_blocks"]["discovery"]),
                    n_shared=int(round(eff_d)),
                    eff_mass_joint=round(eff_d, 6),
                    effect_size=round(eff_d / core_mass, 6),
                    competing_alternatives=({"alt_id": "no_connection"},),
                ))
                branches.append({
                    "branch_idx": len(branches),
                    "vertex_id": b_vid,
                    "chrom": c,
                    "start_cm": w_left["start_cm"],
                    "end_cm": w_right["end_cm"],
                    "left_vi": li,
                    "core_vi": core_vi,
                    "right_vi": ri,
                    "eff_disc": eff_d,
                    "e_cols": np.concatenate([w_left["e_cols"], w["e_cols"], w_right["e_cols"]]),
                })
                for r in roles_proj:
                    branch_proj[r].append(P_mat[r][:, li] * P_mat[r][:, core_vi] * P_mat[r][:, ri])

    B_mat = {r: np.column_stack(branch_proj[r]) if branches else np.zeros((len(role_data[r]["rows"]), 0)) for r in roles_proj}
    b_chroms = np.array([b["chrom"] for b in branches], dtype=np.int64)

    # --- Step 3 (Endpoint 2C Discovery): Track R (Raw), Track A (PC-adjusted), Track B (1.5 cM branches) ---
    def _discover_tracks(
        disc_P: np.ndarray,
        disc_B: np.ndarray,
        disc_cov: np.ndarray,
        chrom_perms: dict[int, np.ndarray] | None = None,
    ) -> dict[str, list[dict[str, Any]]]:
        tracks: dict[str, list[dict[str, Any]]] = {"raw": [], "pc_adj": [], "branch": []}

        def get_col(mat: np.ndarray, chrom: int, idx: int) -> np.ndarray:
            if chrom_perms is None:
                return mat[:, idx]
            return mat[chrom_perms[chrom], idx]

        # Track R & Track A on local_haplotype pairs
        for mode, tname in (("raw", "raw"), ("pc_adj", "pc_adj")):
            by_pair = _vectorized_cross_screen(disc_P, v_chroms, disc_cov, mode=mode, chrom_perms=chrom_perms)
            for pair_key in sorted(by_pair):
                refined = []
                for _, i, j in by_pair[pair_key]:
                    ci_chr, cj_chr = int(v_chroms[i]), int(v_chroms[j])
                    x_u = get_col(disc_P, ci_chr, i)
                    y_v = get_col(disc_P, cj_chr, j)
                    both = np.isfinite(x_u) & np.isfinite(y_v)
                    if int(both.sum()) < 80:
                        continue
                    xb, yb = x_u[both][:, None], y_v[both]
                    if mode == "raw":
                        m0 = fit_logistic_ridge(np.zeros((len(yb), 0)), yb, lam=1.0)
                        m1 = fit_logistic_ridge(xb, yb, lam=1.0)
                    else:
                        m0 = fit_logistic_ridge(disc_cov[both], yb, lam=1.0)
                        m1 = fit_logistic_ridge(np.hstack([disc_cov[both], xb]), yb, lam=1.0)
                    dev_gain = float(m0.deviance - m1.deviance)
                    if dev_gain > 0.0:
                        refined.append({
                            "track": tname,
                            "src_idx": i,
                            "dst_idx": j,
                            "src_vid": vertices_meta[i]["vertex_id"],
                            "dst_vid": vertices_meta[j]["vertex_id"],
                            "src_chrom": ci_chr,
                            "dst_chrom": cj_chr,
                            "src_start": vertices_meta[i]["start_cm"],
                            "dst_start": vertices_meta[j]["start_cm"],
                            "disc_n": int(both.sum()),
                            "disc_dev_gain": round(dev_gain, 6),
                            "disc_beta": round(float(m1.beta[-1]), 6),
                        })
                refined.sort(key=lambda r: (-r["disc_dev_gain"], r["src_idx"], r["dst_idx"]))
                tracks[tname].extend(refined[:MAX_PROPOSALS_PER_PAIR])

        # Track B: 1.5 cM compound branch predicting cross-chrom local_haplotype above pc_tech + core
        if len(branches) > 0 and n_vtx > 0:
            # Vectorized residualized screen of branches against cross-chrom local haplotypes
            b_work = disc_B.copy()
            p_work = disc_P.copy()
            if chrom_perms is not None:
                for c in PILOT_CHROMS:
                    bi = np.flatnonzero(b_chroms == c)
                    if len(bi):
                        b_work[:, bi] = disc_B[np.ix_(chrom_perms[c], bi)]
                    pi = np.flatnonzero(v_chroms == c)
                    if len(pi):
                        p_work[:, pi] = disc_P[np.ix_(chrom_perms[c], pi)]
            n_d = len(disc_cov)
            Xd = np.column_stack([np.ones(n_d, dtype=np.float64), disc_cov])
            Q = np.linalg.solve(Xd.T @ Xd + np.diag(np.r_[1e-6, np.full(disc_cov.shape[1], 1.0)]), Xd.T)

            def resid_norm(M: np.ndarray, min_mass: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
                val = np.isfinite(M)
                mp = np.nansum(M, axis=0)
                ns = val.sum(axis=0)
                el = (mp >= min_mass) & ((ns - mp) >= min_mass)
                filled = np.where(val, M, np.divide(mp, np.maximum(ns, 1))[None, :])
                res = np.where(val, filled - Xd @ (Q @ filled), 0.0)
                nrm = np.sqrt((res ** 2).sum(axis=0))
                el = el & (nrm > 1e-8)
                out = np.zeros_like(res)
                out[:, el] = res[:, el] / nrm[None, el]
                return out, val.astype(np.float64), el

            Zb, Vb, eb = resid_norm(b_work, MIN_BRANCH_MASS)
            Zp, Vp, ep = resid_norm(p_work, MIN_CROSS_MASS)
            for c1 in PILOT_CHROMS:
                i1 = np.flatnonzero(eb & (b_chroms == c1))
                if len(i1) == 0:
                    continue
                for c2 in PILOT_CHROMS:
                    if c1 == c2:
                        continue
                    i2 = np.flatnonzero(ep & (v_chroms == c2))
                    if len(i2) == 0:
                        continue
                    sc = np.where((Vb[:, i1].T @ Vp[:, i2]) >= 80.0, np.abs(Zb[:, i1].T @ Zp[:, i2]) * math.sqrt(n_d), 0.0)
                    fk = min(30, sc.size)
                    if fk == 0:
                        continue
                    tf = np.argpartition(-sc.ravel(), fk - 1)[:fk]
                    tf = tf[np.argsort(-sc.ravel()[tf], kind="mergesort")]
                    refined = []
                    for fi in tf:
                        a, b = divmod(int(fi), len(i2))
                        bi_idx, vj_idx = int(i1[a]), int(i2[b])
                        core_vi = branches[bi_idx]["core_vi"]
                        xb = b_work[:, bi_idx]
                        xc = p_work[:, core_vi]
                        yv = p_work[:, vj_idx]
                        both = np.isfinite(xb) & np.isfinite(xc) & np.isfinite(yv)
                        if int(both.sum()) < 80:
                            continue
                        X_base = np.hstack([disc_cov[both], xc[both][:, None]])
                        m0 = fit_logistic_ridge(X_base, yv[both], lam=1.0)
                        m1 = fit_logistic_ridge(np.hstack([X_base, xb[both][:, None]]), yv[both], lam=1.0)
                        dg = float(m0.deviance - m1.deviance)
                        if dg > 0.0:
                            refined.append({
                                "track": "branch",
                                "src_idx": bi_idx,
                                "core_idx": core_vi,
                                "dst_idx": vj_idx,
                                "src_vid": branches[bi_idx]["vertex_id"],
                                "dst_vid": vertices_meta[vj_idx]["vertex_id"],
                                "src_chrom": c1,
                                "dst_chrom": c2,
                                "src_start": branches[bi_idx]["start_cm"],
                                "dst_start": vertices_meta[vj_idx]["start_cm"],
                                "disc_n": int(both.sum()),
                                "disc_dev_gain": round(dg, 6),
                                "disc_beta": round(float(m1.beta[-1]), 6),
                            })
                    refined.sort(key=lambda r: (-r["disc_dev_gain"], r["src_idx"], r["dst_idx"]))
                    tracks["branch"].extend(refined[: min(10, MAX_PROPOSALS_PER_PAIR)])
        return tracks

    disc_tracks = _discover_tracks(P_mat["discovery"], B_mat["discovery"], cov_X["discovery"])

    # Attach best single SNP inside source window on discovery (strictly before touching evaluation)
    def _best_single_snp(src_cols: np.ndarray, y_disc: np.ndarray, valid_mask: np.ndarray) -> int:
        s_calls = _calls(unpack_dosage(packed, disc_rows, src_cols))
        best_col = int(src_cols[0])
        best_score = -1.0
        Xd = cov_X["discovery"]
        # Fast residualized correlation per SNP inside window
        yb = y_disc[valid_mask]
        m0 = fit_logistic_ridge(Xd[valid_mask], yb, lam=1.0)
        resid = yb - m0.predict(Xd[valid_mask])
        for m_i, col in enumerate(src_cols):
            g = s_calls[valid_mask, m_i]
            om = g >= 0
            if int(om.sum()) < 40:
                continue
            gf = g[om].astype(np.float64)
            gm = gf - gf.mean()
            denom = math.sqrt(float((gm ** 2).sum()) * float((resid[om] ** 2).sum()))
            if denom <= 1e-12:
                continue
            sc = abs(float((gm * resid[om]).sum() / denom)) * math.sqrt(float(om.sum()))
            if sc > best_score:
                best_score = sc
                best_col = int(col)
        return best_col

    for tname, plist in disc_tracks.items():
        for prop in plist:
            src_cols = branches[prop["src_idx"]]["e_cols"] if tname == "branch" else vertices_meta[prop["src_idx"]]["e_cols"]
            xu = B_mat["discovery"][:, prop["src_idx"]] if tname == "branch" else P_mat["discovery"][:, prop["src_idx"]]
            yv = P_mat["discovery"][:, prop["dst_idx"]]
            both = np.isfinite(xu) & np.isfinite(yv)
            prop["best_snp_col"] = _best_single_snp(src_cols, yv, both)

    # Populate incidences in AtlasStore:
    # - 100% complete incidences (including unsupported & non-carriers) for all nominated vertices
    # - All carriers (posterior >= 0.10) for all remaining local_haplotype vertices
    nominated_vids = {
        p[k] for plist in disc_tracks.values() for p in plist for k in ("src_vid", "dst_vid")
    }
    for vi, vmeta in enumerate(vertices_meta):
        vid = vmeta["vertex_id"]
        w = windows[vmeta["window_idx"]]
        full_record = vid in nominated_vids
        for role in roles_proj:
            blk_r = w["proj_blocks"][role]
            masters = role_data[role]["masters"]
            gids = role_data[role]["gids"]
            resp_col = P_mat[role][:, vi]
            obs_col = O_mat[role][:, vi]
            rel_cls = f"unrelated_site_{role}"
            for pi in range(len(masters)):
                obs_k = int(obs_col[pi])
                sup = obs_k >= MIN_OBS_WINDOW and bool(np.isfinite(resp_col[pi]))
                p_val = float(resp_col[pi]) if sup else None
                if not full_record and (not sup or (p_val is not None and p_val < 0.10)):
                    continue
                llr_val = math.log(max(p_val, 1e-6) / max(1.0 - p_val, 1e-6)) if (sup and p_val is not None) else 0.0
                store.add_incidence(PersonPatternIncidence(
                    person_id=masters[pi],
                    genetic_id=gids[pi],
                    vertex_id=vid,
                    block_id=blk_r,
                    view_name=view_name,
                    split_role=role,
                    posterior_any=round(p_val, 6) if (sup and p_val is not None) else None,
                    posterior_copy0=None,
                    posterior_copy1=None,
                    posterior_both=None,
                    posterior_neither=None,
                    llr=round(llr_val, 6) if sup else 0.0,
                    n_obs_markers=obs_k,
                    supported=sup,
                    competing_set_id=vmeta["comp_set_id"],
                    relation_class=rel_cls,
                ))

    # Record discovery cross-chrom edges in AtlasStore
    for tname, plist in disc_tracks.items():
        for prop in plist:
            if tname == "branch":
                b_rec = branches[prop["src_idx"]]
                b_src = windows[vertices_meta[b_rec["core_vi"]]["window_idx"]]["proj_blocks"]["discovery"]
            else:
                b_src = windows[vertices_meta[prop["src_idx"]]["window_idx"]]["proj_blocks"]["discovery"]
            b_dst = windows[vertices_meta[prop["dst_idx"]]["window_idx"]]["proj_blocks"]["discovery"]
            store.add_edge(PatternEdge(
                edge_id=content_id("edg", [prop["src_vid"], prop["dst_vid"], "cross_chrom_cooccurrence", tname, "discovery"]),
                src_vertex_id=prop["src_vid"],
                dst_vertex_id=prop["dst_vid"],
                relation="cross_chrom_cooccurrence",
                builder=builder_name,
                view_name=view_name,
                split_role="discovery",
                evidence_block_ids=(b_src, b_dst),
                n_shared=prop["disc_n"],
                eff_mass_joint=float(prop["disc_n"]),
                effect_size=prop["disc_dev_gain"],
                competing_alternatives=({"alt_id": "no_connection", "track": tname},),
                metrics={"track": tname, "disc_beta": prop["disc_beta"], "best_snp_col": prop["best_snp_col"]},
            ))

    result: dict[str, Any] = {
        "n_windows": len(windows),
        "n_local_vertices": n_vtx,
        "total_1_5cm_candidates": total_1_5cm_candidates,
        "supported_1_5cm_branches": len(branches),
        "disc_tracks": disc_tracks,
    }
    if not include_evaluation:
        return result

    # --- Endpoint 2A: Within-window masked-marker local LD coherence on evaluation ---
    ld_rows: list[dict[str, Any]] = []
    Xd_1 = np.column_stack([np.ones(len(disc_rows)), cov_X["discovery"]])
    Xe_1 = np.column_stack([np.ones(len(eval_rows)), cov_X["evaluation"]])
    pen_m = np.diag(np.r_[1e-6, np.full(cov_X["discovery"].shape[1], 10.0)])

    for w in windows:
        e_cols = w["e_cols"]
        m_len = len(e_cols)
        mask_idx = np.arange(0, m_len, 4)  # Hold out every 4th marker (25%)
        keep_idx = np.array([i for i in range(m_len) if i % 4 != 0], dtype=np.int64)
        if len(mask_idx) < 3 or len(keep_idx) < 8:
            continue
        eval_calls = _calls(unpack_dosage(packed, eval_rows, e_cols))
        disc_calls = _calls(unpack_dosage(packed, disc_rows, e_cols))

        # Project evaluation rows using ONLY unmasked 75% markers
        resp_e, valid_e, _ = _project_templates(
            eval_calls[:, keep_idx],
            w["e_p"][keep_idx],
            w["model"]["seq"][:, keep_idx],
            w["model"]["prior"],
            min_obs=MIN_OBS_WINDOW,
        )
        if int(valid_e.sum()) < 20:
            continue

        # Predict masked 25% markers from local template posterior vs reference vs chr1-19 PCs
        bg_m, lo_m, hi_m = _evidence_probs(w["e_p"][mask_idx])
        q_m = lo_m[None, :] + (hi_m - lo_m)[None, :] * w["model"]["seq"][:, mask_idx]  # (K, M_mask)
        r_valid = resp_e[:, valid_e]  # (K, N_v)
        r_bg = np.maximum(0.0, 1.0 - r_valid.sum(axis=0))
        p_tpl = np.clip(r_valid.T @ q_m + r_bg[:, None] * bg_m[None, :], 1e-6, 1.0 - 1e-6)
        p_ref = np.repeat(bg_m[None, :], int(valid_e.sum()), axis=0)

        # PC+tech per-marker prediction fitted on discovery
        p_pc = p_ref.copy()
        for mi_pos, mi in enumerate(mask_idx):
            dc = disc_calls[:, mi]
            om = dc >= 0
            if int(om.sum()) >= 30:
                Xm = Xd_1[om]
                beta = np.linalg.solve(Xm.T @ Xm + pen_m, Xm.T @ (dc[om] == 1).astype(np.float64))
                p_pc[:, mi_pos] = np.clip(Xe_1[valid_e] @ beta, 0.01, 0.99)

        y_mask = eval_calls[np.ix_(valid_e, mask_idx)]
        obs_m = y_mask >= 0
        n_calls = int(obs_m.sum())
        if n_calls < 30:
            continue
        yt = (y_mask == 1).astype(np.float64)
        b_ref = float(((yt - p_ref) ** 2)[obs_m].mean())
        b_pc = float(((yt - p_pc) ** 2)[obs_m].mean())
        b_tpl = float(((yt - p_tpl) ** 2)[obs_m].mean())
        ld_rows.append({
            "chrom": w["chrom"],
            "start_cm": w["start_cm"],
            "end_cm": w["end_cm"],
            "k_templates": w["model"]["k"],
            "n_masked_markers": int(len(mask_idx)),
            "n_eval_people": int(valid_e.sum()),
            "n_calls": n_calls,
            "brier_ref": round(b_ref, 6),
            "brier_pc": round(b_pc, 6),
            "brier_short_ld": round(b_tpl, 6),
            "gain_vs_ref": round(b_ref - b_tpl, 6),
            "gain_vs_pc": round(b_pc - b_tpl, 6),
        })

    # --- Endpoint 2C Evaluation + 199 PC-stratified permutations ---
    use_tracks = frozen_tracks if frozen_tracks is not None else disc_tracks
    eval_sites = role_data["evaluation"]["site"]

    def _eval_tracks(
        tracks_in: dict[str, list[dict[str, Any]]],
        disc_P: np.ndarray,
        disc_B: np.ndarray,
        eval_P: np.ndarray,
        eval_B: np.ndarray,
        include_snp: bool = True,
        disc_perms: dict[int, np.ndarray] | None = None,
        eval_perms: dict[int, np.ndarray] | None = None,
    ) -> dict[str, list[dict[str, Any]]]:
        out: dict[str, list[dict[str, Any]]] = {"raw": [], "pc_adj": [], "branch": []}
        for tname, plist in tracks_in.items():
            for prop in plist:
                c1, c2 = int(prop["src_chrom"]), int(prop["dst_chrom"])
                i, j = int(prop["src_idx"]), int(prop["dst_idx"])
                if tname == "branch":
                    xd = disc_B[disc_perms[c1], i] if disc_perms else disc_B[:, i]
                    xe = eval_B[eval_perms[c1], i] if eval_perms else eval_B[:, i]
                    cvi = int(prop["core_idx"])
                    cd_core = disc_P[disc_perms[c1], cvi] if disc_perms else disc_P[:, cvi]
                    ce_core = eval_P[eval_perms[c1], cvi] if eval_perms else eval_P[:, cvi]
                else:
                    xd = disc_P[disc_perms[c1], i] if disc_perms else disc_P[:, i]
                    xe = eval_P[eval_perms[c1], i] if eval_perms else eval_P[:, i]
                    cd_core = ce_core = None
                yd = disc_P[disc_perms[c2], j] if disc_perms else disc_P[:, j]
                ye = eval_P[eval_perms[c2], j] if eval_perms else eval_P[:, j]

                sup_d = np.isfinite(xd) & np.isfinite(yd) & (np.isfinite(cd_core) if cd_core is not None else True)
                sup_e = np.isfinite(xe) & np.isfinite(ye) & (np.isfinite(ce_core) if ce_core is not None else True)
                if int(sup_d.sum()) < 40 or int(sup_e.sum()) < 40:
                    continue
                yd_s, ye_s = yd[sup_d], ye[sup_e]
                xd_s, xe_s = xd[sup_d][:, None], xe[sup_e][:, None]
                X_base_d = np.hstack([cov_X["discovery"][sup_d], cd_core[sup_d][:, None]]) if cd_core is not None else cov_X["discovery"][sup_d]
                X_base_e = np.hstack([cov_X["evaluation"][sup_e], ce_core[sup_e][:, None]]) if ce_core is not None else cov_X["evaluation"][sup_e]

                m_pool = fit_logistic_ridge(np.zeros((len(yd_s), 0)), yd_s, lam=1.0)
                m_raw = fit_logistic_ridge(xd_s, yd_s, lam=1.0)
                m_base = fit_logistic_ridge(X_base_d, yd_s, lam=1.0)
                m_pat = fit_logistic_ridge(np.hstack([X_base_d, xd_s]), yd_s, lam=1.0)

                p_pool = m_pool.predict(np.zeros((len(ye_s), 0)))
                p_raw = m_raw.predict(xe_s)
                p_base = m_base.predict(X_base_e)
                p_pat = m_pat.predict(np.hstack([X_base_e, xe_s]))

                b_pool = expected_binary_brier(ye_s, p_pool)
                b_raw = expected_binary_brier(ye_s, p_raw)
                b_base = expected_binary_brier(ye_s, p_base)
                b_pat = expected_binary_brier(ye_s, p_pat)

                # Compare against best single SNP in source window (only in real evaluation)
                b_snp = float("nan")
                gain_vs_snp = float("nan")
                if include_snp and "best_snp_col" in prop:
                    col_arr = np.array([int(prop["best_snp_col"])], dtype=np.int64)
                    sd_raw = _calls(unpack_dosage(packed, disc_rows, col_arr))[:, 0]
                    se_raw = _calls(unpack_dosage(packed, eval_rows, col_arr))[:, 0]
                    # Mean-impute missing single-SNP calls using discovery mean so sample N matches exactly
                    s_mean = float(sd_raw[sup_d & (sd_raw >= 0)].mean()) if np.any(sup_d & (sd_raw >= 0)) else 0.5
                    sd_f = np.where(sd_raw[sup_d] >= 0, sd_raw[sup_d].astype(np.float64), s_mean)[:, None]
                    se_f = np.where(se_raw[sup_e] >= 0, se_raw[sup_e].astype(np.float64), s_mean)[:, None]
                    m_snp = fit_logistic_ridge(np.hstack([X_base_d, sd_f]), yd_s, lam=1.0)
                    p_snp = m_snp.predict(np.hstack([X_base_e, se_f]))
                    b_snp = expected_binary_brier(ye_s, p_snp)
                    gain_vs_snp = b_snp - b_pat

                # Standardized evaluation Brier gain over PC baseline (for Track R also track raw gain)
                gain_pc = b_base - b_pat
                loss_diff = (ye_s * (1.0 - p_base) ** 2 + (1.0 - ye_s) * p_base ** 2) - (ye_s * (1.0 - p_pat) ** 2 + (1.0 - ye_s) * p_pat ** 2)
                se = float(loss_diff.std() / math.sqrt(max(1, len(loss_diff))))
                z_pc = float(loss_diff.mean() / se) if se > 1e-12 else 0.0
                stat_pc = max(0.0, z_pc) if gain_pc > 0 else 0.0

                ci_lo = ci_hi = float("nan")
                if include_snp:
                    _, ci_lo, ci_hi = clustered_bootstrap_gain_ci(ye_s, p_base, p_pat, eval_sites[sup_e], n_boot=300, seed=94007 + i * 19 + j)

                out[tname].append({
                    "track": tname,
                    "src_vid": prop["src_vid"],
                    "dst_vid": prop["dst_vid"],
                    "src_chrom": c1,
                    "dst_chrom": c2,
                    "src_start": prop["src_start"],
                    "dst_start": prop["dst_start"],
                    "eval_n": int(sup_e.sum()),
                    "disc_dev_gain": prop["disc_dev_gain"],
                    "brier_pooled": round(b_pool, 6),
                    "brier_raw_vertex": round(b_raw, 6),
                    "brier_pc_base": round(b_base, 6),
                    "brier_pc_snp": round(b_snp, 6) if math.isfinite(b_snp) else ".",
                    "brier_pc_pat": round(b_pat, 6),
                    "gain_raw_vs_pooled": round(b_pool - b_raw, 6),
                    "gain_pc_vs_pooled": round(b_pool - b_base, 6),
                    "gain_pat_vs_pc": round(gain_pc, 6),
                    "gain_pat_vs_pc_ci_lo": round(ci_lo, 6) if math.isfinite(ci_lo) else ".",
                    "gain_pat_vs_pc_ci_hi": round(ci_hi, 6) if math.isfinite(ci_hi) else ".",
                    "gain_pat_vs_snp": round(gain_vs_snp, 6) if math.isfinite(gain_vs_snp) else ".",
                    "eval_z_pc": round(z_pc, 6),
                    "stat_pc": round(stat_pc, 6),
                })
        return out

    eval_tracks = _eval_tracks(use_tracks, P_mat["discovery"], B_mat["discovery"], P_mat["evaluation"], B_mat["evaluation"], include_snp=True)

    # 199 PC-stratified permutations
    disc_strata, disc_exch = build_pc_strata(pca_bundle["discovery"]["pcs"], role_data["discovery"]["assay"], pca_bundle["discovery"]["cov"])
    eval_strata, eval_exch = build_pc_strata(pca_bundle["evaluation"]["pcs"], role_data["evaluation"]["assay"], pca_bundle["evaluation"]["cov"])
    perm_max = {t: np.zeros(n_permutations, dtype=np.float64) for t in ("raw", "pc_adj", "branch")}

    if n_vtx >= 2 and n_permutations > 0:
        def _run_perm_rep(rep: int) -> tuple[float, float, float]:
            rng = np.random.default_rng([SEED_PERM, 2, rep])
            d_perms = {c: permute_within_strata(rng, disc_strata) for c in PILOT_CHROMS}
            e_perms = {c: permute_within_strata(rng, eval_strata) for c in PILOT_CHROMS}
            p_tracks = _discover_tracks(P_mat["discovery"], B_mat["discovery"], cov_X["discovery"], chrom_perms=d_perms)
            p_eval = _eval_tracks(p_tracks, P_mat["discovery"], B_mat["discovery"], P_mat["evaluation"], B_mat["evaluation"], include_snp=False, disc_perms=d_perms, eval_perms=e_perms)
            return tuple(
                max((float(r["stat_pc"]) for r in p_eval[t]), default=0.0)
                for t in ("raw", "pc_adj", "branch")
            )

        if workers > 1:
            global _SLD_PERM_FN
            _SLD_PERM_FN = _run_perm_rep
            with mp.get_context("fork").Pool(workers) as pool:
                vals = pool.map(_sld_perm_worker, range(n_permutations))
            for rep, (vr, va, vb) in enumerate(vals):
                perm_max["raw"][rep] = vr
                perm_max["pc_adj"][rep] = va
                perm_max["branch"][rep] = vb
        else:
            for rep in range(n_permutations):
                vr, va, vb = _run_perm_rep(rep)
                perm_max["raw"][rep] = vr
                perm_max["pc_adj"][rep] = va
                perm_max["branch"][rep] = vb

    # Assign max-adjusted permutation p-values and record evaluation edges in AtlasStore
    vtx_vid_to_idx = {v["vertex_id"]: idx for idx, v in enumerate(vertices_meta)}
    br_vid_to_idx = {b["vertex_id"]: idx for idx, b in enumerate(branches)}
    eval_cross_all: list[dict[str, Any]] = []
    for tname in ("raw", "pc_adj", "branch"):
        p_arr = perm_max[tname]
        for row in eval_tracks[tname]:
            obs_s = float(row["stat_pc"])
            p_max = float((1 + int((p_arr >= obs_s).sum())) / (1 + n_permutations)) if n_permutations > 0 else 1.0
            row["p_max_pc_perm"] = round(p_max, 6)
            snp_ok = row["gain_pat_vs_snp"] != "." and float(row["gain_pat_vs_snp"]) > 0.0
            row["pass_2c"] = int(tname in ("pc_adj", "branch") and row["gain_pat_vs_pc"] > 0.0 and snp_ok and p_max <= 0.05)
            eval_cross_all.append(row)

            if tname == "branch":
                b_rec = branches[br_vid_to_idx[row["src_vid"]]]
                b_src = windows[vertices_meta[b_rec["core_vi"]]["window_idx"]]["proj_blocks"]["evaluation"]
            else:
                b_src = windows[vertices_meta[vtx_vid_to_idx[row["src_vid"]]]["window_idx"]]["proj_blocks"]["evaluation"]
            b_dst = windows[vertices_meta[vtx_vid_to_idx[row["dst_vid"]]]["window_idx"]]["proj_blocks"]["evaluation"]
            store.add_edge(PatternEdge(
                edge_id=content_id("edg", [row["src_vid"], row["dst_vid"], "cross_chrom_cooccurrence", tname, "evaluation"]),
                src_vertex_id=row["src_vid"],
                dst_vertex_id=row["dst_vid"],
                relation="cross_chrom_cooccurrence",
                builder=builder_name,
                view_name=view_name,
                split_role="evaluation",
                evidence_block_ids=(b_src, b_dst),
                n_shared=row["eval_n"],
                eff_mass_joint=float(row["eval_n"]),
                effect_size=row["gain_pat_vs_pc"],
                competing_alternatives=({"alt_id": "no_connection", "p_max_pc_perm": row["p_max_pc_perm"]},),
                metrics={
                    "track": tname,
                    "gain_raw_vs_pooled": row["gain_raw_vs_pooled"],
                    "gain_pc_vs_pooled": row["gain_pc_vs_pooled"],
                    "gain_pat_vs_pc": row["gain_pat_vs_pc"],
                    "gain_pat_vs_snp": row["gain_pat_vs_snp"],
                    "p_max_pc_perm": row["p_max_pc_perm"],
                },
            ))

    result.update({
        "eval_ld": ld_rows,
        "eval_cross": eval_cross_all,
        "perm_summary": [
            {
                "builder": f"{builder_name}:{t}",
                "permutations": n_permutations,
                "disc_n": len(disc_strata),
                "disc_exchangeable": disc_exch,
                "eval_n": len(eval_strata),
                "eval_exchangeable": eval_exch,
                "perm_max_median": round(float(np.median(perm_max[t])), 6) if len(perm_max[t]) else 0.0,
                "perm_max_p95": round(float(np.quantile(perm_max[t], 0.95)), 6) if len(perm_max[t]) else 0.0,
            }
            for t in ("raw", "pc_adj", "branch")
        ],
    })
    return result
