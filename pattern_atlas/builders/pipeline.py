"""Production multi-scale builder pipeline (C-copy IBD cores + per-copy gated flanking short-LD)."""
from __future__ import annotations

from collections import Counter, defaultdict
from hashlib import sha256
import math
from typing import Any

import numpy as np

from ..adapters.discovery import estimate_reference_frequencies, unpack_dosage
from ..format import REVIEW_RANK, EvidenceBlock, PatternEdge, PatternVertex, PersonPatternIncidence, content_id
from ..models.baselines import auc_score, fit_logistic_ridge
from ..models.haplotype import (
    fit_multicopy_cluster,
    loo_multicopy_alleles,
    score_multicopy_cluster,
)
from ..models.short_ld import (
    MAX_REF_FREQ,
    MIN_OBS_WINDOW,
    MIN_REF_COVER,
    MIN_REF_FREQ,
    MIN_WINDOW_MARKERS,
    WINDOW_CM,
    evidence_probs,
    fit_local_templates,
    project_templates,
    single_draws,
)
from ..store import AtlasStore

MIN_CORE_CM = 6.0
TARGET_CORE_CM = 10.0
MAX_CORE_CM = 12.0
MIN_CORE_FIT = 3
MAX_FIT_CONTRIB = 24
MIN_CORE_MARKERS = 25
MIN_OBS_CORE = 20
FLANK_SEARCH_CM = 6.0
INTERIOR_MIN_MEAN = 0.20
INTERIOR_MIN_ENRICH = 0.10
FLANK_MIN_MEAN = 0.25
FLANK_MIN_ENRICH = 0.12
SPARSE_MASK_SEED = 96006
PAIR_CORE_ALLOWED_SUPPORTS: frozenset[str] = frozenset({
    "measured_link",
    "selected_window",
    "recurrent_window",
    "exploratory_8cm",
})


def _sigmoid_scalar(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-max(-35.0, min(35.0, x))))


def discover_fit_cores(
    intervals: list[list[Any]],
    fit_row_set: set[int],
    chroms: tuple[int, ...],
) -> list[dict[str, Any]]:
    """Discover deduplicated >= 6 cM multi-contributor IBD cores strictly among fit individuals."""
    by_bin: dict[tuple[int, int], dict[int, set[int]]] = defaultdict(lambda: defaultdict(set))
    for ra, rb, c, s, e in intervals:
        if ra in fit_row_set and rb in fit_row_set:
            b0 = int(math.floor(s / 2.0)) * 2
            b1 = int(math.floor(e / 2.0)) * 2
            for b in range(b0, b1, 2):
                by_bin[(c, b)][ra].add(rb)
                by_bin[(c, b)][rb].add(ra)

    bin_comps: dict[tuple[int, int], list[frozenset[int]]] = defaultdict(list)
    for (c, b), adj in sorted(by_bin.items()):
        seen: set[int] = set()
        for u in sorted(adj):
            if u in seen:
                continue
            comp, stack = [], [u]
            seen.add(u)
            while stack:
                x = stack.pop()
                comp.append(x)
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y)
                        stack.append(y)
            if len(comp) >= MIN_CORE_FIT:
                bin_comps[(c, b)].append(frozenset(comp))

    candidates: list[dict[str, Any]] = []
    for c in chroms:
        bins = sorted(b for (ch, b) in bin_comps if ch == c)
        active: list[dict[str, Any]] = []
        finished: list[dict[str, Any]] = []
        for b in bins:
            comps = bin_comps[(c, b)]
            used = set()
            nxt = []
            for chain in active:
                if chain["last_bin"] != b - 2:
                    finished.append(chain)
                    continue
                prev = chain["bin_sets"][-1]
                best_j, best_i = 0.0, -1
                for i, cs in enumerate(comps):
                    if i in used:
                        continue
                    jac = len(prev & cs) / len(prev | cs)
                    if jac >= 0.50 and jac > best_j:
                        best_j, best_i = jac, i
                if best_i >= 0:
                    used.add(best_i)
                    chain["last_bin"] = b
                    chain["bins"].append(b)
                    chain["bin_sets"].append(comps[best_i])
                    nxt.append(chain)
                else:
                    finished.append(chain)
            for i, cs in enumerate(comps):
                if i not in used:
                    nxt.append({"chrom": c, "last_bin": b, "bins": [b], "bin_sets": [cs]})
            active = nxt
        finished.extend(active)

        for chain in finished:
            span = 2.0 * len(chain["bins"])
            if span < MIN_CORE_CM:
                continue
            if span <= MAX_CORE_CM:
                sub_bins, sub_sets = chain["bins"], chain["bin_sets"]
            else:
                k_bins = int(TARGET_CORE_CM // 2)
                best_sc, best_lo = -1, 0
                for lo in range(0, len(chain["bins"]) - k_bins + 1):
                    cnt = defaultdict(int)
                    for ss in chain["bin_sets"][lo : lo + k_bins]:
                        for m in ss:
                            cnt[m] += 1
                    core_m = [m for m, v in cnt.items() if v >= math.ceil(0.6 * k_bins)]
                    sc = len(core_m) * 1000 + sum(cnt[m] for m in core_m)
                    if sc > best_sc:
                        best_sc, best_lo = sc, lo
                sub_bins = chain["bins"][best_lo : best_lo + k_bins]
                sub_sets = chain["bin_sets"][best_lo : best_lo + k_bins]
            cnt = defaultdict(int)
            for ss in sub_sets:
                for m in ss:
                    cnt[m] += 1
            thresh = max(2, math.ceil(0.6 * len(sub_bins)))
            members = sorted(m for m, v in cnt.items() if v >= thresh)
            if len(members) >= MIN_CORE_FIT:
                candidates.append({"chrom": c, "start_cm": float(sub_bins[0]), "end_cm": float(sub_bins[-1] + 2), "fit_rows": members})

    candidates.sort(key=lambda x: (-len(x["fit_rows"]), -(x["end_cm"] - x["start_cm"]), x["chrom"], x["start_cm"]))
    kept: list[dict[str, Any]] = []
    for cand in candidates:
        cset = set(cand["fit_rows"])
        dup = False
        for prev in kept:
            if prev["chrom"] != cand["chrom"]:
                continue
            pset = set(prev["fit_rows"])
            ov_m = len(cset & pset) / min(len(cset), len(pset))
            ov_cm = max(0.0, min(cand["end_cm"], prev["end_cm"]) - max(cand["start_cm"], prev["start_cm"]))
            min_len = min(cand["end_cm"] - cand["start_cm"], prev["end_cm"] - prev["start_cm"])
            if ov_m >= 0.70 and (ov_cm / max(min_len, 1e-6)) >= 0.50:
                dup = True
                break
        if not dup:
            kept.append(cand)
    kept.sort(key=lambda x: (x["chrom"], x["start_cm"], x["end_cm"]))
    return kept


def discover_pair_cores(
    intervals: list[list[Any]],
    fit_row_set: set[int],
    chroms: tuple[int, ...],
    multi_cores: list[dict[str, Any]],
    interval_meta: list[dict[str, Any]] | None = None,
    allowed_supports: frozenset[str] = PAIR_CORE_ALLOWED_SUPPORTS,
) -> list[dict[str, Any]]:
    """Non-interfering Pass 2: discover 2-person >= 6 cM measured/selected segments uncovered by Pass-1 cores."""
    multi_by_chrom: dict[int, list[tuple[float, float, frozenset[int]]]] = defaultdict(list)
    for mc in multi_cores:
        multi_by_chrom[int(mc["chrom"])].append(
            (float(mc["start_cm"]), float(mc["end_cm"]), frozenset(int(u) for u in mc["fit_rows"]))
        )

    chrom_set = set(chroms)
    pair_bins: dict[tuple[int, int, int], set[int]] = defaultdict(set)
    for idx_iv, (ra, rb, c, s, e) in enumerate(intervals):
        if interval_meta is not None and interval_meta[idx_iv].get("support") not in allowed_supports:
            continue
        if c not in chrom_set or ra not in fit_row_set or rb not in fit_row_set or ra == rb:
            continue
        u, v = (ra, rb) if ra < rb else (rb, ra)
        b0 = int(math.floor(s / 2.0)) * 2
        b1 = int(math.floor(e / 2.0)) * 2
        for b in range(b0, b1, 2):
            pair_bins[(c, u, v)].add(b)

    candidates: list[dict[str, Any]] = []
    k_bins = int(TARGET_CORE_CM // 2)
    for (c, u, v), bset in sorted(pair_bins.items()):
        bins = sorted(bset)
        runs: list[list[int]] = []
        for b in bins:
            if not runs or b != runs[-1][-1] + 2:
                runs.append([b])
            else:
                runs[-1].append(b)
        for run in runs:
            span = 2.0 * len(run)
            if span < MIN_CORE_CM:
                continue
            if span <= MAX_CORE_CM:
                sub = run
            else:
                lo = (len(run) - k_bins) // 2
                sub = run[lo : lo + k_bins]
            s_cm, e_cm = float(sub[0]), float(sub[-1] + 2)
            # Never duplicate or interfere with Pass-1 multi-contributor cores covering this pair
            covered_by_multi = False
            for ms, me, mset in multi_by_chrom[c]:
                if u in mset and v in mset:
                    ov = max(0.0, min(e_cm, me) - max(s_cm, ms))
                    if ov >= 0.5 * (e_cm - s_cm):
                        covered_by_multi = True
                        break
            if not covered_by_multi:
                candidates.append({
                    "chrom": c,
                    "start_cm": s_cm,
                    "end_cm": e_cm,
                    "fit_rows": [u, v],
                    "core_tier": "pair_2",
                })

    candidates.sort(key=lambda x: (-(x["end_cm"] - x["start_cm"]), x["chrom"], x["start_cm"], x["fit_rows"]))
    kept: list[dict[str, Any]] = []
    for cand in candidates:
        pair_key = tuple(cand["fit_rows"])
        dup = False
        for prev in kept:
            if prev["chrom"] != cand["chrom"] or tuple(prev["fit_rows"]) != pair_key:
                continue
            ov_cm = max(0.0, min(cand["end_cm"], prev["end_cm"]) - max(cand["start_cm"], prev["start_cm"]))
            min_len = min(cand["end_cm"] - cand["start_cm"], prev["end_cm"] - prev["start_cm"])
            if (ov_cm / max(min_len, 1e-6)) >= 0.50:
                dup = True
                break
        if not dup:
            kept.append(cand)
    kept.sort(key=lambda x: (x["chrom"], x["start_cm"], x["end_cm"], x["fit_rows"]))
    return kept


def _catalog_core_provenance(
    chrom: int,
    start_cm: float,
    end_cm: float,
    core_tier: str,
    fit_rows_cand: list[int],
    use_fit_rows: np.ndarray,
    iv_meta_by_chrom: dict[int, list[tuple[int, int, float, float, dict[str, Any]]]],
    person_review: dict[int, str],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Summarize contributor review strictness and interval/map provenance for a catalog core."""
    rev_counts = Counter(person_review.get(int(r), "none") for r in use_fit_rows.tolist())
    max_rev = max(rev_counts, key=lambda k: REVIEW_RANK.get(k, 99)) if rev_counts else "none"
    strict_clean_only = all(k in ("none", "pass") for k in rev_counts)

    cand_set = {int(r) for r in fit_rows_cand}
    span_len = max(end_cm - start_cm, 1e-6)
    matched: list[dict[str, Any]] = []
    partial: list[dict[str, Any]] = []
    for ra, rb, ivs, ive, meta in iv_meta_by_chrom.get(chrom, ()):
        if ra not in cand_set or rb not in cand_set:
            continue
        if core_tier == "pair_2" and meta.get("support") not in PAIR_CORE_ALLOWED_SUPPORTS:
            continue
        ov = max(0.0, min(ive, end_cm) - max(ivs, start_cm))
        if ov >= 0.5 * span_len:
            matched.append(meta)
        elif ov > 0.0:
            partial.append(meta)
    chosen = matched if matched else partial

    source_maps = sorted({str(m["source_map"]) for m in chosen}) or ["grch37_1240k_std"]
    source_layers = sorted({str(m["source_layer"]) for m in chosen}) or ["regional_candidate"]
    pair_statuses = sorted({str(m["pair_status"]) for m in chosen})
    supports = sorted({str(m["support"]) for m in chosen})
    bp_starts = [int(m["orig_start_bp"]) for m in chosen if m.get("orig_start_bp") is not None]
    bp_ends = [int(m["orig_end_bp"]) for m in chosen if m.get("orig_end_bp") is not None]
    target_digests = sorted({str(m["target_marker_digest"]) for m in chosen if m.get("target_marker_digest")})

    has_alt_map = any(mp != "grch37_1240k_std" for mp in source_maps)
    has_exploratory = "jewish_exploratory_bp" in source_layers
    has_unassessed = "unassessed" in pair_statuses

    vertex_meta = {
        "core_tier": core_tier,
        "review_counts": dict(sorted(rev_counts.items())),
        "max_review_tier": max_rev,
        "strict_clean_only": strict_clean_only,
        "has_provisional": "provisional_pass" in rev_counts,
        "has_unknown_annotation": any(k in ("lineage_unknown", "damage_unknown") for k in rev_counts),
        "source_maps": source_maps,
        "source_layers": source_layers,
        "pair_statuses": pair_statuses,
        "has_alt_map": has_alt_map,
        "has_exploratory": has_exploratory,
        "has_unassessed": has_unassessed,
    }
    if "damage_recorded" in rev_counts:
        vertex_meta["has_damage_recorded"] = True
    block_prov: dict[str, Any] = {
        "window_type": "ibd_core",
        "core_tier": core_tier,
        "max_review_tier": max_rev,
        "review_counts": dict(sorted(rev_counts.items())),
        "source_maps": source_maps,
        "source_layers": source_layers,
        "supports": supports,
    }
    if bp_starts and bp_ends:
        block_prov["orig_bp_span"] = [min(bp_starts), max(bp_ends)]
    if target_digests:
        block_prov["bp_projected_marker_digests"] = target_digests[:16]
    return vertex_meta, block_prov


def _extract_core_markers(
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    ref_rows: np.ndarray,
    chrom: int,
    start_cm: float,
    end_cm: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, int]:
    cm_arr, col_arr = tv_map[chrom]
    lo = int(np.searchsorted(cm_arr, start_cm, side="left"))
    hi = int(np.searchsorted(cm_arr, end_cm, side="left"))
    w_cm, w_cols = cm_arr[lo:hi], col_arr[lo:hi]
    n_blocks = max(1, int(round(end_cm - start_cm)))
    if len(w_cols) == 0:
        ei = np.zeros(0, dtype=np.int64)
        ef = np.zeros(0, dtype=np.float64)
        return ei, ei, ef, ef, np.zeros(0, dtype=bool), n_blocks
    ref_dos = unpack_dosage(packed, ref_rows, w_cols)
    elig, mu, var, is_rare = estimate_reference_frequencies(ref_dos)
    e_cols = w_cols[elig]
    e_block = np.clip(np.floor(w_cm[elig] - start_cm).astype(np.int64), 0, n_blocks - 1)
    return e_cols, e_block, mu[elig], var[elig], is_rare[elig], n_blocks


def build_and_evaluate(
    store: AtlasStore,
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    plan: dict[str, Any],
    pca_by_chrom: dict[int, dict[str, dict[str, np.ndarray]]],
    include_evaluation: bool = False,
    include_pair_cores: bool = False,
) -> dict[str, Any]:
    """Populate a schema: 1 AtlasStore with short-LD + C-copy IBD + per-copy cross-scale edges."""
    is_catalog = plan.get("mode") == "catalog"
    chroms = tuple(int(c) for c in plan["chroms"])
    source_release = plan["release"]
    source_panel = str(plan.get("source_panel") or "merged_45panel")
    roles_raw = plan["roles"]
    person_review: dict[int, str] = {int(k): str(v) for k, v in plan.get("person_review", {}).items()}
    catalog_reviews = plan.get("policy", {}).get("reviews", ["none"])
    catalog_max_rev = max(catalog_reviews, key=lambda r: REVIEW_RANK.get(r, 99)) if catalog_reviews else "none"

    role_data: dict[str, dict[str, Any]] = {}
    row_to_meta: dict[int, dict[str, Any]] = {}
    for role in ("reference", "catalog", "fit", "discovery", "evaluation"):
        entries = roles_raw[role]
        role_data[role] = {
            "rows": np.array([e[0] for e in entries], dtype=np.int64),
            "site": np.array([e[1] for e in entries], dtype=np.int64),
            "net": np.array([e[2] for e in entries], dtype=np.int64),
            "assay": np.array([e[3] for e in entries], dtype=np.int64),
            "masters": [str(e[5]) for e in entries],
            "gids": [str(e[6]) for e in entries],
            "units": [str(e[8]) for e in entries],
        }
        fit_v = "non_ibd_catalog" if role == "catalog" else ("ibd_clusters" if role == "fit" else None)
        for idx_i, e in enumerate(entries):
            row_to_meta[int(e[0])] = {
                "role": role, "pos": idx_i, "site": int(e[1]), "net": int(e[2]),
                "master_id": str(e[5]), "genetic_id": str(e[6]), "unit": str(e[8]),
            }
            if include_evaluation or role != "evaluation":
                store.register_person(str(e[5]), role, family_unit=str(e[8]), fit_view=fit_v)

    ref_rows = role_data["reference"]["rows"]
    cat_rows = role_data["catalog"]["rows"]
    fit_rows_all = role_data["fit"]["rows"]
    disc_rows = role_data["discovery"]["rows"]
    eval_rows = role_data["evaluation"]["rows"]
    fit_row_set = set(fit_rows_all.tolist())
    if is_catalog:
        active_roles: tuple[str, ...] = ("reference", "fit")
    else:
        active_roles = ("reference", "fit", "discovery", "evaluation") if include_evaluation else ("reference", "fit", "discovery")

    # 1. Fit frozen 0.5 cM short-LD haplotype library strictly on non-IBD catalog
    sld_init_method = "svd" if is_catalog else "gram"
    sld_windows: list[dict[str, Any]] = []
    sld_vertices: list[dict[str, Any]] = []
    sld_resp: dict[str, list[np.ndarray]] = {r: [] for r in active_roles}

    for c in chroms:
        cm_arr, col_arr = tv_map[c]
        max_cm = float(cm_arr.max())
        start = 0.0
        while start + WINDOW_CM <= max_cm + 1e-9:
            end = round(start + WINDOW_CM, 4)
            lo = int(np.searchsorted(cm_arr, start, side="left"))
            hi = int(np.searchsorted(cm_arr, end, side="left"))
            w_cols = col_arr[lo:hi]
            if len(w_cols) >= MIN_WINDOW_MARKERS:
                ref_calls = single_draws(unpack_dosage(packed, ref_rows, w_cols))
                n_ref = (ref_calls >= 0).sum(axis=0)
                cover = n_ref / max(1, len(ref_rows))
                p_ref = ((ref_calls == 1).sum(axis=0) + 0.5) / (n_ref + 1.0)
                elig = (cover >= MIN_REF_COVER) & (p_ref >= MIN_REF_FREQ) & (p_ref <= MAX_REF_FREQ)
                if int(elig.sum()) >= MIN_WINDOW_MARKERS:
                    e_cols, e_p = w_cols[elig], p_ref[elig]
                    model = fit_local_templates(
                        single_draws(unpack_dosage(packed, cat_rows, e_cols)),
                        e_p,
                        init_method=sld_init_method,
                    )
                    if model is not None:
                        md = sha256(e_cols.astype("<i8").tobytes()).hexdigest()
                        cat_blk = content_id("blk", ["non_ibd_catalog", "short_ld", "catalog", c, start, end, md])
                        cat_prov: dict[str, Any] = {"k_templates": model["k"]}
                        if is_catalog:
                            cat_prov["max_review_tier"] = catalog_max_rev
                        store.add_block(EvidenceBlock(
                            block_id=cat_blk, build="GRCh37", map_id="grch37_1240k_std",
                            chrom=c, start_cm=start, end_cm=end, n_markers=int(len(e_cols)),
                            marker_digest=md, source_release=source_release, source_panel=source_panel,
                            view_name="non_ibd_catalog", split_role="catalog",
                            provenance=cat_prov,
                        ))
                        cset_id = content_id("cset", ["non_ibd_catalog", "short_ld", c, start, end, md])
                        bg_m, lo_m, hi_m = evidence_probs(e_p)
                        q_tpl = np.clip(lo_m[None, :] + (hi_m - lo_m)[None, :] * model["seq"], 1e-6, 1.0 - 1e-6)
                        w_vidx, w_vids = [], []
                        for t_i in range(model["k"]):
                            seq_i = model["seq"][t_i]
                            pd = sha256(np.round(seq_i, 10).astype("<f8").tobytes()).hexdigest()
                            store.set_profile(pd, {"cols": e_cols, "seq": seq_i, "p_ref": e_p})
                            vid = content_id("vtx", ["non_ibd_catalog", "short_ld", c, start, end, t_i, pd])
                            sld_meta: dict[str, Any] = {"template_rank": t_i, "k_in_window": model["k"]}
                            if is_catalog:
                                sld_meta["max_review_tier"] = catalog_max_rev
                                sld_meta["source_maps"] = ["grch37_1240k_std"]
                            store.add_vertex(PatternVertex(
                                vertex_id=vid, version=1, builder="short_ld", kind="local_haplotype",
                                fit_view="non_ibd_catalog", chrom=c, chroms=(c,),
                                start_cm=start, end_cm=end, left_boundary_ci=(start, start),
                                right_boundary_ci=(end, end), evidence_block_ids=(cat_blk,),
                                competing_set_id=cset_id, copy_resolution="unresolved_pseudohaploid",
                                profile_digest=pd, n_fit_carriers=int(round(float(model["mass"][t_i]))),
                                eff_mass_fit=round(float(model["mass"][t_i]), 6),
                                ll_gain=round(float(model["obj"]), 6),
                                metadata=sld_meta,
                            ))
                            w_vidx.append(len(sld_vertices))
                            w_vids.append(vid)
                            sld_vertices.append({"vertex_id": vid, "window_idx": len(sld_windows), "chrom": c, "start_cm": start, "end_cm": end})

                        proj_blocks: dict[str, str] = {}
                        for role in active_roles:
                            r_calls = single_draws(unpack_dosage(packed, role_data[role]["rows"], e_cols))
                            resp, valid_r, _ = project_templates(r_calls, e_p, model["seq"], model["prior"])
                            blk_r = content_id("blk", ["unified", "short_ld", role, c, start, end, md])
                            store.add_block(EvidenceBlock(
                                block_id=blk_r, build="GRCh37", map_id="grch37_1240k_std",
                                chrom=c, start_cm=start, end_cm=end, n_markers=int(len(e_cols)),
                                marker_digest=md, source_release=source_release, source_panel=source_panel,
                                view_name="unified", split_role=role,
                                provenance={"supported_people": int(valid_r.sum())},
                            ))
                            proj_blocks[role] = blk_r
                            for t_i in range(model["k"]):
                                sld_resp[role].append(resp[t_i])

                        sld_windows.append({
                            "chrom": c, "start_cm": start, "end_cm": end, "vidx": w_vidx, "vids": w_vids,
                            "q_tpl": q_tpl, "bg_prob": bg_m, "proj_blocks": proj_blocks,
                            "col_to_pos": {int(col): i for i, col in enumerate(e_cols.tolist())},
                        })
            start = round(start + WINDOW_CM, 4)

    n_sld = len(sld_vertices)
    S_mat = {r: np.column_stack(sld_resp[r]) if n_sld else np.zeros((len(role_data[r]["rows"]), 0)) for r in active_roles}
    sld_ref_mean = np.nan_to_num(np.nanmean(S_mat["reference"], axis=0), nan=0.05) if n_sld else np.zeros(0)
    sld_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for w in sld_windows:
        sld_by_chrom[w["chrom"]].append(w)

    # 2. Discover multi-cM IBD cores on fit, fit C-copy models (up to 24 contributors), attach per-copy flanks
    all_iv_by_chrom: dict[int, list[tuple[int, int, float, float]]] = defaultdict(list)
    iv_meta_by_chrom: dict[int, list[tuple[int, int, float, float, dict[str, Any]]]] = defaultdict(list)
    interval_meta_list = plan.get("interval_meta")
    for iv_i, (ra, rb, c, s, e) in enumerate(plan["intervals"]):
        all_iv_by_chrom[c].append((ra, rb, s, e))
        if interval_meta_list is not None:
            iv_meta_by_chrom[c].append((ra, rb, s, e, interval_meta_list[iv_i]))

    raw_multi = discover_fit_cores(plan["intervals"], fit_row_set, chroms)
    if is_catalog:
        for mc in raw_multi:
            mc["core_tier"] = "multi_ge3"
        raw_pairs = (
            discover_pair_cores(
                plan["intervals"], fit_row_set, chroms, raw_multi, interval_meta=interval_meta_list
            )
            if include_pair_cores
            else []
        )
        raw_cores = raw_multi + raw_pairs
    else:
        raw_cores = raw_multi

    cores: list[dict[str, Any]] = []
    copy_hist: dict[int, int] = defaultdict(int)
    cat_tier_counts: Counter[str] = Counter()
    cat_max_rev_counts: Counter[str] = Counter()
    cat_map_counts: Counter[str] = Counter()
    cat_layer_counts: Counter[str] = Counter()
    cat_strict_standard = 0

    for core_idx, cand in enumerate(raw_cores):
        c = int(cand["chrom"])
        s_cm, e_cm = float(cand["start_cm"]), float(cand["end_cm"])
        core_tier = str(cand.get("core_tier", "multi_ge3"))
        e_cols, e_block, mu, var, is_rare, n_blocks = _extract_core_markers(packed, tv_map, ref_rows, c, s_cm, e_cm)
        if len(e_cols) < MIN_CORE_MARKERS:
            continue
        all_fit_rows = np.array(cand["fit_rows"], dtype=np.int64)
        raw_fit = unpack_dosage(packed, all_fit_rows, e_cols)
        cov_fit = ((raw_fit == 0) | (raw_fit == 2)).sum(axis=1)
        order = np.argsort(-cov_fit, kind="mergesort")
        use_idx = order[:MAX_FIT_CONTRIB]
        use_fit_rows = all_fit_rows[use_idx]
        c_dos = raw_fit[use_idx]
        min_req = 2 if (is_catalog and core_tier == "pair_2") else MIN_CORE_FIT
        if int((cov_fit[use_idx] >= MIN_OBS_CORE).sum()) < min_req:
            continue

        cluster = fit_multicopy_cluster(c_dos, e_block, n_blocks, mu, var, is_rare)
        n_copies = len(cluster.copies)
        copy_hist[n_copies] += 1

        md = sha256(e_cols.astype("<i8").tobytes()).hexdigest()
        if is_catalog:
            v_extra_meta, blk_prov = _catalog_core_provenance(
                c, s_cm, e_cm, core_tier, cand["fit_rows"], use_fit_rows, iv_meta_by_chrom, person_review
            )
            fit_blk_id = content_id("blk", ["ibd_clusters", "ibd_clade", "fit", c, s_cm, e_cm, md, core_idx])
            cat_tier_counts[core_tier] += 1
            cat_max_rev_counts[v_extra_meta["max_review_tier"]] += 1
            for mp in v_extra_meta["source_maps"]:
                cat_map_counts[mp] += 1
            for ly in v_extra_meta["source_layers"]:
                cat_layer_counts[ly] += 1
            if (core_tier == "multi_ge3" and v_extra_meta["strict_clean_only"]
                    and not v_extra_meta["has_alt_map"] and not v_extra_meta["has_exploratory"]):
                cat_strict_standard += 1
        else:
            v_extra_meta = {}
            blk_prov = {"window_type": "ibd_core"}
            fit_blk_id = content_id("blk", ["ibd_clusters", "ibd_clade", "fit", c, s_cm, e_cm, md])

        store.add_block(EvidenceBlock(
            block_id=fit_blk_id, build="GRCh37", map_id="grch37_1240k_std",
            chrom=c, start_cm=s_cm, end_cm=e_cm, n_markers=int(len(e_cols)),
            marker_digest=md, source_release=source_release, source_panel=source_panel,
            view_name="ibd_clusters", split_role="fit", provenance=blk_prov,
        ))

        cset_id = content_id("cset", ["ibd_clusters", "ibd_clade", c, s_cm, e_cm, core_idx])
        copy_vids: list[str] = []
        per_copy_flanks: list[list[dict[str, Any]]] = []
        per_copy_flank_means: list[dict[int, tuple[float, int, str, str, str]]] = []
        per_copy_p_sld: list[np.ndarray] = []
        core_col_to_idx = {int(col): i for i, col in enumerate(e_cols.tolist())}

        for copy_i, cp in enumerate(cluster.copies):
            pd = sha256(np.round(cp.p2_h1, 10).astype("<f8").tobytes()).hexdigest()
            store.set_profile(pd, {"cols": e_cols, "p2_h1": cp.p2_h1, "p2_h0": cp.p2_h0, "mu": mu})
            cvid = content_id("vtx", ["ibd_clusters", "ibd_clade", c, s_cm, e_cm, core_idx, copy_i, pd])
            v_meta = {
                "core_index": core_idx,
                "copy_index": copy_i,
                "n_copies": n_copies,
                "loco_gain": round(cluster.loco_gain, 6),
            }
            if is_catalog:
                v_meta.update(v_extra_meta)
            store.add_vertex(PatternVertex(
                vertex_id=cvid, version=1, builder="ibd_clade", kind="core_segment",
                fit_view="ibd_clusters", chrom=c, chroms=(c,), start_cm=s_cm, end_cm=e_cm,
                left_boundary_ci=None, right_boundary_ci=None, evidence_block_ids=(fit_blk_id,),
                competing_set_id=cset_id,
                copy_resolution="multi_copy_mixture" if n_copies > 1 else "unresolved_pseudohaploid",
                profile_digest=pd, n_fit_carriers=int(len(cp.member_indices)),
                eff_mass_fit=round(cp.eff_mass, 6), ll_gain=round(cp.ll_gain, 6),
                metadata=v_meta,
            ))
            copy_vids.append(cvid)

            # Record fit contributor incidences on their assigned copy vertex
            for loc_m, contrib_idx in enumerate(cp.member_indices.tolist()):
                r_idx = int(use_fit_rows[contrib_idx])
                meta = row_to_meta[r_idx]
                n_obs_c = int(((c_dos[contrib_idx] == 0) | (c_dos[contrib_idx] == 2)).sum())
                sup_c = n_obs_c >= MIN_OBS_CORE
                store.add_incidence(
                    PersonPatternIncidence(
                        person_id=meta["master_id"],
                        genetic_id=meta["genetic_id"],
                        vertex_id=cvid,
                        block_id=fit_blk_id,
                        view_name="ibd_clusters",
                        split_role="fit",
                        posterior_any=round(float(cp.contrib_w[loc_m].mean()), 6) if sup_c else None,
                        posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
                        llr=round(float(cp.ll_gain), 6) if sup_c else 0.0,
                        n_obs_markers=n_obs_c,
                        supported=sup_c,
                        competing_set_id=cset_id,
                        relation_class="fit_contributor",
                    ),
                    family_unit=meta["unit"],
                )

            # Per-copy fit positions
            copy_fit_rows = use_fit_rows[cp.member_indices]
            copy_fit_pos = np.array([row_to_meta[int(r)]["pos"] for r in copy_fit_rows.tolist()], dtype=np.int64)
            # Attach per-copy interior contains_scale, interior short-LD allele profile, and flanking short-LD edges
            p_sld_copy = mu.copy()
            flank_list: list[dict[str, Any]] = []
            flank_map: dict[int, tuple[float, int, str, str, str]] = {}
            for w in sld_by_chrom[c]:
                if w["start_cm"] >= s_cm - 1e-6 and w["end_cm"] <= e_cm + 1e-6:
                    sub_r = S_mat["fit"][np.ix_(copy_fit_pos, w["vidx"])]
                    val = np.isfinite(sub_r[:, 0])
                    if int(val.sum()) >= 2:
                        means_w = np.nanmean(sub_r, axis=0)
                        bg_w = max(0.0, 1.0 - float(means_w.sum()))
                        p_win = means_w @ w["q_tpl"] + bg_w * w["bg_prob"]
                        for wi_col, wi_pos in w["col_to_pos"].items():
                            ci_pos = core_col_to_idx.get(wi_col)
                            if ci_pos is not None:
                                p_sld_copy[ci_pos] = float(p_win[wi_pos])
                        for loc_j, vi in enumerate(w["vidx"]):
                            fm, rm = float(means_w[loc_j]), float(sld_ref_mean[vi])
                            if fm >= INTERIOR_MIN_MEAN and (fm - rm) >= INTERIOR_MIN_ENRICH:
                                store.add_edge(PatternEdge(
                                    edge_id=content_id("edg", [cvid, w["vids"][loc_j], "contains_scale"]),
                                    src_vertex_id=cvid, dst_vertex_id=w["vids"][loc_j],
                                    relation="contains_scale", builder="cross_scale", view_name="unified",
                                    split_role="fit", evidence_block_ids=(fit_blk_id, w["proj_blocks"]["fit"]),
                                    n_shared=int(val.sum()), eff_mass_joint=round(fm * float(val.sum()), 6),
                                    effect_size=round(fm - rm, 6),
                                    competing_alternatives=({"alt_id": "background"},),
                                ))
                    continue
                side = None
                if s_cm - FLANK_SEARCH_CM - 1e-6 <= w["start_cm"] and w["end_cm"] <= s_cm + 1e-6:
                    side = "left"
                elif e_cm - 1e-6 <= w["start_cm"] and w["end_cm"] <= e_cm + FLANK_SEARCH_CM + 1e-6:
                    side = "right"
                if side is None:
                    continue
                sub_r = S_mat["fit"][np.ix_(copy_fit_pos, w["vidx"])]
                val = np.isfinite(sub_r[:, 0])
                if int(val.sum()) < 2:
                    continue
                means_w = np.nanmean(sub_r, axis=0)
                rel_name = "flank_short_ld_left" if side == "left" else "flank_short_ld_right"
                for loc_j, vi in enumerate(w["vidx"]):
                    fm, rm = float(means_w[loc_j]), float(sld_ref_mean[vi])
                    flank_map[vi] = (fm, int(val.sum()), w["vids"][loc_j], w["proj_blocks"]["fit"], side)
                    enr = fm - rm
                    if fm >= FLANK_MIN_MEAN and enr >= FLANK_MIN_ENRICH:
                        store.add_edge(PatternEdge(
                            edge_id=content_id("edg", [cvid, w["vids"][loc_j], rel_name]),
                            src_vertex_id=cvid, dst_vertex_id=w["vids"][loc_j],
                            relation=rel_name, builder="cross_scale", view_name="unified",
                            split_role="fit", evidence_block_ids=(fit_blk_id, w["proj_blocks"]["fit"]),
                            n_shared=int(val.sum()), eff_mass_joint=round(fm * float(val.sum()), 6),
                            effect_size=round(enr, 6),
                            competing_alternatives=({"alt_id": "unextended"},),
                        ))
                        flank_list.append({"vi": vi, "side": side, "ref_mean": rm, "enrich": enr})
            per_copy_flanks.append(flank_list)
            per_copy_flank_means.append(flank_map)
            per_copy_p_sld.append(p_sld_copy)

        # Link competing copies and emit cross_scale_branch edges where flanking short-LD separates copies
        for a in range(n_copies):
            for b in range(a + 1, n_copies):
                store.add_edge(PatternEdge(
                    edge_id=content_id("edg", [copy_vids[a], copy_vids[b], "competing_copy"]),
                    src_vertex_id=copy_vids[a], dst_vertex_id=copy_vids[b],
                    relation="competing_copy", builder="ibd_clade", view_name="ibd_clusters",
                    split_role="fit", evidence_block_ids=(fit_blk_id,),
                    n_shared=int(len(use_fit_rows)), eff_mass_joint=round(cluster.consensus.eff_mass, 6),
                    effect_size=round(cluster.loco_gain, 6),
                    competing_alternatives=({"alt_id": "single_consensus"},),
                ))
        if n_copies >= 2:
            for ci_c in range(n_copies):
                for vi, (fm_i, n_sh, sld_vid, proj_blk, side) in sorted(per_copy_flank_means[ci_c].items()):
                    if fm_i < FLANK_MIN_MEAN:
                        continue
                    others = [per_copy_flank_means[oj][vi][0] for oj in range(n_copies) if oj != ci_c and vi in per_copy_flank_means[oj]]
                    if not others:
                        continue
                    diff = fm_i - max(others)
                    if diff >= 0.15:
                        store.add_edge(PatternEdge(
                            edge_id=content_id("edg", [copy_vids[ci_c], sld_vid, "cross_scale_branch"]),
                            src_vertex_id=copy_vids[ci_c], dst_vertex_id=sld_vid,
                            relation="cross_scale_branch", builder="cross_scale", view_name="unified",
                            split_role="fit", evidence_block_ids=(fit_blk_id, proj_blk),
                            n_shared=n_sh, eff_mass_joint=round(fm_i * n_sh, 6),
                            effect_size=round(diff, 6),
                            competing_alternatives=tuple({"alt_id": copy_vids[oj]} for oj in range(n_copies) if oj != ci_c),
                            metrics={"side": side, "copy_mean": round(fm_i, 6), "max_other_mean": round(max(others), 6)},
                        ))

        fit_set_core = set(cand["fit_rows"])
        # Regional overlaps supply retrieval labels. The source screen
        # can nominate a much wider interval than its measured window.
        nominations: dict[str, set[int]] = {"discovery": set(), "evaluation": set()}
        for ra, rb, ivs, ive in all_iv_by_chrom[c]:
            ov = max(0.0, min(ive, e_cm) - max(ivs, s_cm))
            if ov < 0.5 * (e_cm - s_cm):
                continue
            if ra in fit_set_core and rb not in fit_set_core:
                r_b = row_to_meta[rb]["role"]
                if r_b in nominations:
                    nominations[r_b].add(rb)
            elif rb in fit_set_core and ra not in fit_set_core:
                r_a = row_to_meta[ra]["role"]
                if r_a in nominations:
                    nominations[r_a].add(ra)

        cores.append({
            "core_index": core_idx, "chrom": c, "start_cm": s_cm, "end_cm": e_cm,
            "e_cols": e_cols, "e_block": e_block, "mu": mu, "var": var, "is_rare": is_rare, "n_blocks": n_blocks,
            "use_fit_rows": use_fit_rows, "c_dos": c_dos, "cluster": cluster, "copy_vids": copy_vids,
            "comp_set_id": cset_id, "per_copy_flanks": per_copy_flanks,
            "p_sld_copies": np.stack(per_copy_p_sld, axis=0),
            "nominations": nominations,
            "fit_sites": {row_to_meta[int(r)]["site"] for r in cand["fit_rows"]},
            "fit_nets": {row_to_meta[int(r)]["net"] for r in cand["fit_rows"]},
        })

    if is_catalog:
        return {
            "mode": "catalog",
            "n_sld_windows": len(sld_windows),
            "n_sld_vertices": n_sld,
            "n_cores": len(cores),
            "cores_by_tier": dict(sorted(cat_tier_counts.items())),
            "cores_by_max_review_tier": dict(sorted(cat_max_rev_counts.items())),
            "cores_by_source_map": dict(sorted(cat_map_counts.items())),
            "cores_by_source_layer": dict(sorted(cat_layer_counts.items())),
            "n_cores_strict_standard": int(cat_strict_standard),
            "copy_hist": dict(sorted(copy_hist.items())),
        }

    def _compute_gated_flank(core_obj: dict[str, Any], sc_obj: dict[str, np.ndarray], role_name: str) -> np.ndarray:
        best_cp = np.argmax(sc_obj["copy_sums"], axis=1)
        out_g = np.zeros(len(role_data[role_name]["rows"]), dtype=np.float64)
        for ci_c, fls in enumerate(core_obj["per_copy_flanks"]):
            mask_c = best_cp == ci_c
            if not np.any(mask_c) or not fls:
                continue
            idx_c = np.flatnonzero(mask_c)
            fl_l = np.zeros(len(idx_c), dtype=np.float64)
            fl_r = np.zeros(len(idx_c), dtype=np.float64)
            for fe in fls:
                rc = S_mat[role_name][idx_c, fe["vi"]]
                val = np.isfinite(rc)
                contrib = fe["enrich"] * (rc[val] - fe["ref_mean"])
                if fe["side"] == "left":
                    fl_l[val] += contrib
                else:
                    fl_r[val] += contrib
            # One-sided continuation gating: recombinant flanks never subtract from a core match
            out_g[idx_c] = np.maximum(0.0, fl_l) + np.maximum(0.0, fl_r)
        return out_g

    # 3. Calibrate global gated-flank weights & interior short-LD allele blend alpha strictly on discovery
    disc_sites = role_data["discovery"]["site"]
    disc_z_core, disc_z_fl, disc_y = [], [], []
    alpha_grid = [round(0.05 * k, 2) for k in range(11)]
    disc_alpha_losses = np.zeros(len(alpha_grid), dtype=np.float64)
    disc_alpha_calls = 0
    disc_norm_cache: dict[int, tuple[float, float, float, float, float, float, float, float]] = {}

    for core in cores:
        c = core["chrom"]
        nominated_d = core["nominations"]["discovery"]
        if not nominated_d:
            continue
        t_d = unpack_dosage(packed, disc_rows, core["e_cols"])
        sc_d_full = score_multicopy_cluster(core["cluster"], core["c_dos"], t_d, core["e_block"], core["n_blocks"], core["mu"], core["var"], core["is_rare"])
        sup_d = sc_d_full["n_obs"] >= MIN_OBS_CORE
        y_d = np.array([int(r) in nominated_d for r in disc_rows], dtype=bool)
        pos_d = sup_d & y_d
        if np.any(pos_d):
            md = sha256(core["e_cols"].astype("<i8").tobytes()).hexdigest()
            disc_blk = content_id("blk", ["unified", "ibd_clade", "discovery", c, core["start_cm"], core["end_cm"], md])
            store.add_block(EvidenceBlock(
                block_id=disc_blk, build="GRCh37", map_id="grch37_1240k_std",
                chrom=c, start_cm=core["start_cm"], end_cm=core["end_cm"], n_markers=int(len(core["e_cols"])),
                marker_digest=md, source_release=source_release, source_panel=source_panel,
                view_name="unified", split_role="discovery", provenance={"window_type": "ibd_core_proj"},
            ))
            best_cp_d = np.argmax(sc_d_full["copy_sums"], axis=1)
            for pi in np.flatnonzero(pos_d):
                vid_c = core["copy_vids"][int(best_cp_d[pi])]
                llr_val = float(sc_d_full["mix_sum"][pi])
                rel_cls = "same_site_non_close" if int(disc_sites[pi]) in core["fit_sites"] else "cross_site_non_close"
                store.add_incidence(
                    PersonPatternIncidence(
                        person_id=role_data["discovery"]["masters"][pi],
                        genetic_id=role_data["discovery"]["gids"][pi],
                        vertex_id=vid_c, block_id=disc_blk, view_name="unified", split_role="discovery",
                        posterior_any=round(_sigmoid_scalar(llr_val), 6),
                        posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
                        llr=round(llr_val, 6), n_obs_markers=int(sc_d_full["n_obs"][pi]),
                        supported=True, competing_set_id=core["comp_set_id"], relation_class=rel_cls,
                    ),
                    family_unit=role_data["discovery"]["units"][pi],
                )
            # Calibrate interior short-LD allele blending weight alpha on discovery carriers
            t_pos_d = t_d[pos_d]
            obs_td = (t_pos_d == 0) | (t_pos_d == 2)
            if np.any(obs_td):
                yt_d = (t_pos_d == 2).astype(np.float64)
                al_d = loo_multicopy_alleles(
                    core["cluster"], core["c_dos"], t_pos_d, core["e_block"], core["n_blocks"],
                    core["mu"], core["var"], core["is_rare"], p_sld_copies=core["p_sld_copies"],
                )
                for ai, a_val in enumerate(alpha_grid):
                    p_bl = (1.0 - a_val) * al_d["multicopy_loo"] + a_val * al_d["sld_loo"]
                    disc_alpha_losses[ai] += float(((yt_d - p_bl) ** 2)[obs_td].sum())
                disc_alpha_calls += int(obs_td.sum())

        keep_50 = np.array([(int(sha256(f"{SPARSE_MASK_SEED}|{core['core_index']}|{m}".encode()).hexdigest(), 16) % 2) == 0 for m in range(len(core["e_cols"]))], dtype=bool)
        t_sp = t_d.copy()
        t_sp[:, ~keep_50] = 3
        sc_sp = score_multicopy_cluster(core["cluster"], core["c_dos"], t_sp, core["e_block"], core["n_blocks"], core["mu"], core["var"], core["is_rare"])
        fl_sp_d = _compute_gated_flank(core, sc_sp, "discovery")
        fl_fu_d = _compute_gated_flank(core, sc_d_full, "discovery")
        a = sc_sp["mix_sum"][sup_d]
        b = fl_sp_d[sup_d]
        af = sc_d_full["mix_sum"][sup_d]
        bf = fl_fu_d[sup_d]
        disc_norm_cache[core["core_index"]] = (
            float(a.mean()), max(float(a.std()), 1e-6),
            float(b.mean()), max(float(b.std()), 1e-6),
            float(af.mean()), max(float(af.std()), 1e-6),
            float(bf.mean()), max(float(bf.std()), 1e-6),
        )
        disc_z_core.append((a - a.mean()) / max(float(a.std()), 1e-6))
        disc_z_fl.append((b - b.mean()) / max(float(b.std()), 1e-6))
        disc_y.append(y_d[sup_d].astype(np.float64))

    if disc_y:
        m_cal = fit_logistic_ridge(np.column_stack([np.concatenate(disc_z_core), np.concatenate(disc_z_fl)]), np.concatenate(disc_y), lam=5.0)
        w_core_g = max(0.05, float(m_cal.beta[1]))
        w_flank_g = max(0.0, float(m_cal.beta[2]))
    else:
        w_core_g, w_flank_g = 1.0, 0.35
    alpha_allele = float(alpha_grid[int(np.argmin(disc_alpha_losses))]) if disc_alpha_calls > 0 else 0.15

    weights_dict = {
        "w_core": round(w_core_g, 6),
        "w_flank": round(w_flank_g, 6),
        "alpha_allele": round(alpha_allele, 4),
        "disc_alpha_calls": int(disc_alpha_calls),
    }

    if not include_evaluation:
        return {
            "n_sld_windows": len(sld_windows),
            "n_sld_vertices": n_sld,
            "n_cores": len(cores),
            "copy_hist": dict(sorted(copy_hist.items())),
            "weights": weights_dict,
        }

    # 4. Evaluate upgraded C-copy + per-copy gated flanking rescue + blended interior alleles on evaluation
    eval_rows_list: list[dict[str, Any]] = []
    eval_nets = role_data["evaluation"]["net"]
    eval_sites = role_data["evaluation"]["site"]

    for core in cores:
        c = core["chrom"]
        nominated_e = core["nominations"]["evaluation"]
        if not nominated_e:
            continue
        t_e = unpack_dosage(packed, eval_rows, core["e_cols"])
        sc_full = score_multicopy_cluster(core["cluster"], core["c_dos"], t_e, core["e_block"], core["n_blocks"], core["mu"], core["var"], core["is_rare"])
        sup_e = sc_full["n_obs"] >= MIN_OBS_CORE
        y_e = np.array([int(r) in nominated_e for r in eval_rows], dtype=bool)
        pos_e = sup_e & y_e
        if int(pos_e.sum()) == 0:
            continue
        neg_net = sup_e & (~y_e) & np.isin(eval_nets, list(core["fit_nets"]))
        if int(neg_net.sum()) < 10:
            continue
        use_net = pos_e | neg_net

        # Sparse 50%-masked core + copy-matched one-sided gated flank
        keep_50 = np.array([(int(sha256(f"{SPARSE_MASK_SEED}|{core['core_index']}|{m}".encode()).hexdigest(), 16) % 2) == 0 for m in range(len(core["e_cols"]))], dtype=bool)
        t_sp = t_e.copy()
        t_sp[:, ~keep_50] = 3
        sc_sp = score_multicopy_cluster(core["cluster"], core["c_dos"], t_sp, core["e_block"], core["n_blocks"], core["mu"], core["var"], core["is_rare"])

        fl_sp = _compute_gated_flank(core, sc_sp, "evaluation")
        fl_fu = _compute_gated_flank(core, sc_full, "evaluation")

        # Standardize strictly from discovery moments (zero evaluation covariate leakage)
        norm_stats = disc_norm_cache.get(core["core_index"])
        if norm_stats is None:
            t_d = unpack_dosage(packed, disc_rows, core["e_cols"])
            sc_df = score_multicopy_cluster(core["cluster"], core["c_dos"], t_d, core["e_block"], core["n_blocks"], core["mu"], core["var"], core["is_rare"])
            sup_d = sc_df["n_obs"] >= MIN_OBS_CORE
            t_dsp = t_d.copy()
            t_dsp[:, ~keep_50] = 3
            sc_dsp = score_multicopy_cluster(core["cluster"], core["c_dos"], t_dsp, core["e_block"], core["n_blocks"], core["mu"], core["var"], core["is_rare"])
            fl_dsp = _compute_gated_flank(core, sc_dsp, "discovery")
            fl_dfu = _compute_gated_flank(core, sc_df, "discovery")
            norm_stats = (
                float(sc_dsp["mix_sum"][sup_d].mean()), max(float(sc_dsp["mix_sum"][sup_d].std()), 1e-6),
                float(fl_dsp[sup_d].mean()), max(float(fl_dsp[sup_d].std()), 1e-6),
                float(sc_df["mix_sum"][sup_d].mean()), max(float(sc_df["mix_sum"][sup_d].std()), 1e-6),
                float(fl_dfu[sup_d].mean()), max(float(fl_dfu[sup_d].std()), 1e-6),
            )
            disc_norm_cache[core["core_index"]] = norm_stats

        mu_sp, sd_sp, mu_fsp, sd_fsp, mu_fu, sd_fu, mu_ffu, sd_ffu = norm_stats
        z_sp = (sc_sp["mix_sum"] - mu_sp) / sd_sp
        z_fl_sp = (fl_sp - mu_fsp) / sd_fsp
        comb_sp = w_core_g * z_sp + w_flank_g * np.maximum(0.0, z_fl_sp)

        z_fu = (sc_full["mix_sum"] - mu_fu) / sd_fu
        z_fl_fu = (fl_fu - mu_ffu) / sd_ffu
        comb_fu = w_core_g * z_fu + w_flank_g * np.maximum(0.0, z_fl_fu)

        # LOCO ancestry PC baseline for chrom c
        pca_c = pca_by_chrom[c]
        fit_pos = [row_to_meta[int(r)]["pos"] for r in core["use_fit_rows"]]
        centroid = pca_c["fit"]["pcs"][fit_pos].mean(axis=0)
        s_pc_net = -np.linalg.norm(pca_c["evaluation"]["pcs"][use_net] - centroid[None, :], axis=1)

        # Strict LOO allele Brier on held-out carriers (pure multi-copy and discovery-calibrated interior blend)
        t_pos = unpack_dosage(packed, eval_rows[pos_e], core["e_cols"])
        obs_t = (t_pos == 0) | (t_pos == 2)
        yt = (t_pos == 2).astype(np.float64)
        al_preds = loo_multicopy_alleles(
            core["cluster"], core["c_dos"], t_pos, core["e_block"], core["n_blocks"],
            core["mu"], core["var"], core["is_rare"], p_sld_copies=core["p_sld_copies"],
        )
        p_mc_blend = (1.0 - alpha_allele) * al_preds["multicopy_loo"] + alpha_allele * al_preds["sld_loo"]
        b_ref = float(((yt - al_preds["ref"]) ** 2)[obs_t].mean()) if np.any(obs_t) else float("nan")
        b_cons = float(((yt - al_preds["consensus"]) ** 2)[obs_t].mean()) if np.any(obs_t) else float("nan")
        b_mp = float(((yt - al_preds["max_pair_loo"]) ** 2)[obs_t].mean()) if np.any(obs_t) else float("nan")
        b_mc = float(((yt - al_preds["multicopy_loo"]) ** 2)[obs_t].mean()) if np.any(obs_t) else float("nan")
        b_mc_blend = float(((yt - p_mc_blend) ** 2)[obs_t].mean()) if np.any(obs_t) else float("nan")

        # Record evaluation incidences on best-matching copy vertex for carriers
        md = sha256(core["e_cols"].astype("<i8").tobytes()).hexdigest()
        ev_blk = content_id("blk", ["unified", "ibd_clade", "evaluation", c, core["start_cm"], core["end_cm"], md])
        store.add_block(EvidenceBlock(
            block_id=ev_blk, build="GRCh37", map_id="grch37_1240k_std",
            chrom=c, start_cm=core["start_cm"], end_cm=core["end_cm"], n_markers=int(len(core["e_cols"])),
            marker_digest=md, source_release=source_release, source_panel=source_panel,
            view_name="unified", split_role="evaluation", provenance={"window_type": "ibd_core_proj"},
        ))
        best_cp_e = np.argmax(sc_full["copy_sums"], axis=1)
        for pi in np.flatnonzero(pos_e):
            vid_c = core["copy_vids"][int(best_cp_e[pi])]
            llr_val = float(sc_full["mix_sum"][pi])
            rel_cls = "same_site_non_close" if int(eval_sites[pi]) in core["fit_sites"] else "cross_site_non_close"
            store.add_incidence(
                PersonPatternIncidence(
                    person_id=role_data["evaluation"]["masters"][pi],
                    genetic_id=role_data["evaluation"]["gids"][pi],
                    vertex_id=vid_c, block_id=ev_blk, view_name="unified", split_role="evaluation",
                    posterior_any=round(_sigmoid_scalar(llr_val), 6),
                    posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
                    llr=round(llr_val, 6), n_obs_markers=int(sc_full["n_obs"][pi]),
                    supported=True, competing_set_id=core["comp_set_id"], relation_class=rel_cls,
                ),
                family_unit=role_data["evaluation"]["units"][pi],
            )

        yn = y_e[use_net]
        eval_rows_list.append({
            "core_index": core["core_index"],
            "chrom": c,
            "start_cm": core["start_cm"],
            "end_cm": core["end_cm"],
            "n_fit": int(len(core["use_fit_rows"])),
            "n_copies": len(core["cluster"].copies),
            "n_eval_pos": int(pos_e.sum()),
            "auc_pc_net": round(auc_score(yn, s_pc_net), 6),
            "auc_cons_net": round(auc_score(yn, sc_full["consensus_hmm"][use_net]), 6),
            "auc_mp_net": round(auc_score(yn, sc_full["max_pair"][use_net]), 6),
            "auc_mc_sum_net": round(auc_score(yn, sc_full["mix_sum"][use_net]), 6),
            "auc_mc_hmm_net": round(auc_score(yn, sc_full["mix_hmm"][use_net]), 6),
            "auc_sp_mc_net": round(auc_score(yn, sc_sp["mix_sum"][use_net]), 6),
            "auc_sp_gated_flank_net": round(auc_score(yn, comb_sp[use_net]), 6),
            "auc_fu_gated_flank_net": round(auc_score(yn, comb_fu[use_net]), 6),
            "brier_ref": round(b_ref, 6),
            "brier_cons": round(b_cons, 6),
            "brier_mp_loo": round(b_mp, 6),
            "brier_mc_loo": round(b_mc, 6),
            "brier_mc_blend_loo": round(b_mc_blend, 6),
        })

    return {
        "n_sld_windows": len(sld_windows),
        "n_sld_vertices": n_sld,
        "n_cores": len(cores),
        "copy_hist": dict(sorted(copy_hist.items())),
        "weights": weights_dict,
        "eval_cores": eval_rows_list,
    }
