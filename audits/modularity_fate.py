"""Study 1: Prospective modularity, fragmentation, and partner reuse across cis and trans scales."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import math
import multiprocessing
from pathlib import Path
import time
from typing import Any

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models.correlations import CorrStats, correlation_stats, fisher_difference_z, pool_correlations
from pattern_atlas.models.modularity import (
    adjusted_rand_index,
    auroc_score,
    best_2x2_partition,
    evaluate_pair_transition,
    mann_whitney_permutation,
    paired_bootstrap_asymmetry,
    partial_prediction_summary,
    random_partition_contrast_test,
    spectral_bipartition,
    triangle_support,
    vectorized_pair_matrices,
    weighted_pair_stats,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.research.chronology import N_HORIZONS
from pattern_atlas.research.controls import compute_horizon_residuals
from pattern_atlas.research.dynamics import (
    build_cis_workspace,
    contiguous_cis_blocks,
    continuous_geo_weights,
    load_persistent_trans_patterns,
    permute_horizons_stratified,
    pool_window_pair_matrix,
    residualize_series_by_horizon,
)
from pattern_atlas.research.evolution import EvolutionState, build_evolution_state
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns, mapped_windows

DESIGN_FILE = Path(__file__).with_name("MODULARITY_FATE_DESIGN.md")
EARLY_H = (0, 1)
LATE_H = (2, 3, 4)
PAIR_IDX_4 = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
LANDMARK_NODES = {
    "Global": ("hpat_e7a7b55f1bc9", "hpat_a23560e85d63"),
    "WestEurasia": ("hpat_47457fdc7b69", "hpat_685c92bd9ef3", "hpat_45081b20fea5"),
}


def _pool_series_pair(
    xa: np.ndarray,
    oa: np.ndarray,
    xb: np.ndarray,
    ob: np.ndarray,
    horizon_id: np.ndarray,
    role_scope_mask: np.ndarray,
    horizons: tuple[int, ...],
) -> CorrStats | None:
    per_t: list[CorrStats | None] = []
    for h in horizons:
        m = role_scope_mask & (horizon_id == h) & oa & ob
        per_t.append(correlation_stats(xa, xb, m, min_n=12))
    return pool_correlations(per_t)


def _eval_cis_series_transition(
    xa: np.ndarray,
    oa: np.ndarray,
    xb: np.ndarray,
    ob: np.ndarray,
    horizon_id: np.ndarray,
    role_scope_mask: np.ndarray,
    *,
    min_w: float = 80.0,
    min_carriers: float = 8.0,
    z_thresh: float = 2.5,
) -> dict[str, Any]:
    be = _pool_series_pair(xa, oa, xb, ob, horizon_id, role_scope_mask, EARLY_H)
    bl = _pool_series_pair(xa, oa, xb, ob, horizon_id, role_scope_mask, LATE_H)
    early_pow = bool(be is not None and be.w >= min_w and be.min_block_carriers >= min_carriers)
    late_pow = bool(bl is not None and bl.w >= min_w and bl.min_block_carriers >= min_carriers)
    z_diff = fisher_difference_z(be, bl) if (early_pow and late_pow) else None
    delta_zeta = None if (be is None or bl is None) else float(bl.zeta - be.zeta)
    if not early_pow and not late_pow:
        status = "UNPOWERED_BOTH"
    elif not early_pow:
        status = "UNPOWERED_EARLY"
    elif not late_pow:
        status = "UNPOWERED_LATE"
    else:
        assert be is not None and bl is not None and z_diff is not None
        if z_diff >= z_thresh and bl.zeta > be.zeta and bl.z >= 2.0:
            status = "DE_NOVO_INTERNAL_FUSION" if (be.z <= 1.5 and be.zeta <= 0.35 * bl.zeta) else "INTERNAL_INTENSIFICATION"
        elif z_diff <= -z_thresh and be.zeta > bl.zeta and be.z >= 2.0:
            status = "INTERNAL_DISSOLUTION" if (bl.z <= 1.5 or bl.zeta <= 0.50 * be.zeta) else "INTERNAL_WEAKENING"
        elif be.z >= 2.0 and bl.z >= 2.0:
            status = "COEVAL_STABLE"
        else:
            status = "WEAK_OR_UNCOUPLED"
    return {
        "status": status,
        "early_powered": early_pow,
        "late_powered": late_pow,
        "early_z": None if be is None else round(float(be.z), 3),
        "early_zeta": None if be is None else round(float(be.zeta), 4),
        "late_z": None if bl is None else round(float(bl.z), 3),
        "late_zeta": None if bl is None else round(float(bl.zeta), 4),
        "delta_zeta": None if delta_zeta is None else round(delta_zeta, 4),
        "z_diff": None if z_diff is None else round(float(z_diff), 3),
    }


_M1_CTX: dict[str, Any] | None = None


def _init_m1_worker(ctx: dict[str, Any]) -> None:
    global _M1_CTX
    _M1_CTX = ctx


def _run_cis_chrom(chrom: int, ctx: dict[str, Any] | None = None) -> dict[str, Any]:
    """Compute Module M1 cis edge fate, 4-window fragment alignment, and partner reuse on one chromosome."""
    if ctx is None:
        ctx = _M1_CTX
    assert ctx is not None
    cis_c = ctx["cis_ws"][chrom]
    blocks_c = ctx["cis_blocks"][chrom]
    cov10_c = ctx["cov10_by_chrom"][chrom]
    strata_c = ctx["perm_strata_by_chrom"][chrom]
    horizon_id = ctx["horizon_id"]
    region_id = ctx["region_id"]
    is_cat = ctx["is_cat"]
    is_held_all = ctx["is_held_all"]
    is_fit_only = ctx["is_fit_only"]
    n_perms = int(ctx["n_horizon_perms"])

    fitted = cis_c["fitted_by_vid"]
    leads = cis_c["lead_windows"]
    lc_edges = cis_c["lc_edges"]

    out_by_scope: dict[str, dict[str, Any]] = {}
    for scope in ("WestEurasia", "Global"):
        scope_mask = np.ones(len(horizon_id), dtype=bool) if scope == "Global" else (region_id == 0)
        cat_m = scope_mask & is_cat
        held_m = scope_mask & is_held_all
        fit_m = scope_mask & is_fit_only
        early_cat_m = cat_m & np.isin(horizon_id, EARLY_H)

        # Precompute PC10-adjusted residuals once per vertex on this chromosome
        res_cat: dict[str, np.ndarray] = {}
        res_held: dict[str, np.ndarray] = {}
        res_fit: dict[str, np.ndarray] = {}
        p_early_cat: dict[str, float] = {}
        for vid, rec in fitted.items():
            rd, rh = residualize_series_by_horizon(
                rec["p"], rec["obs"], rec["cf"], cov10_c, horizon_id, cat_m, held_m, adjust_pc10=True,
            )
            _, rf = residualize_series_by_horizon(
                rec["p"], rec["obs"], rec["cf"], cov10_c, horizon_id, cat_m, fit_m, adjust_pc10=True,
            )
            res_cat[vid] = rd
            res_held[vid] = rh
            res_fit[vid] = rf
            em = early_cat_m & rec["obs"]
            p_early_cat[vid] = float(np.nanmean(rec["p"][em])) if int(em.sum()) > 0 else float("nan")

        # Precompute stratified horizon permutations for M1c new-partner null
        perm_h_list = [
            permute_horizons_stratified(
                horizon_id, strata_c, held_m, f"m1c-hperm|{scope}|chr{chrom}|p{pi}",
            )
            for pi in range(n_perms)
        ]

        # M1a-1: local_combination adjacent edges
        lc_rows: list[dict[str, Any]] = []
        # M1c: partner reuse records per constituent part
        partner_rows: list[dict[str, Any]] = []
        lead_by_side: dict[int, list[dict[str, Any]]] = defaultdict(list)
        for lw in leads:
            lead_by_side[int(lw["side"])].append(lw)

        for edge in lc_edges:
            va, vb = edge["part_a"], edge["part_b"]
            ra, rb = fitted[va], fitted[vb]
            cat_tr = _eval_cis_series_transition(res_cat[va], ra["obs"], res_cat[vb], rb["obs"], horizon_id, cat_m)
            held_tr = _eval_cis_series_transition(res_held[va], ra["obs"], res_held[vb], rb["obs"], horizon_id, held_m)
            fit_tr = _eval_cis_series_transition(res_fit[va], ra["obs"], res_fit[vb], rb["obs"], horizon_id, fit_m)
            pa_f, pb_f = p_early_cat[va], p_early_cat[vb]
            lc_rows.append({
                "chrom": chrom,
                "lc_vid": edge["lc_vid"],
                "part_a": va,
                "part_b": vb,
                "gap_cm": edge["gap_cm"],
                "min_p_early": None if not (math.isfinite(pa_f) and math.isfinite(pb_f)) else round(min(pa_f, pb_f), 5),
                "max_p_early": None if not (math.isfinite(pa_f) and math.isfinite(pb_f)) else round(max(pa_f, pb_f), 5),
                "cat": cat_tr,
                "held": held_tr,
                "fit": fit_tr,
            })

            # Classify strictly on catalog for M1c (zero held-out leakage!)
            cat_group: str | None = None
            if cat_tr["early_powered"] and cat_tr["late_powered"] and cat_tr["z_diff"] is not None:
                if cat_tr["z_diff"] <= -2.5 and (cat_tr["early_z"] or 0.0) >= 2.0:
                    cat_group = "dissolving"
                elif abs(cat_tr["z_diff"]) < 1.5 and (cat_tr["early_z"] or 0.0) >= 2.0 and (cat_tr["late_z"] or 0.0) >= 2.0:
                    cat_group = "stable"

            if cat_group is not None and held_tr["early_powered"] and held_tr["late_powered"]:
                excl_set = set(edge["all_parts"])
                for u_vid in (va, vb):
                    ru = fitted[u_vid]
                    cands = [
                        lw for lw in lead_by_side[int(ru["side"])]
                        if lw["vid"] not in excl_set
                        and 0.25 <= abs(lw["mid_cm"] - ru["mid_cm"]) <= 5.0
                    ]
                    z_diffs_h: list[float] = []
                    z_diffs_f: list[float] = []
                    new_partner_h = 0
                    new_partner_f_same_sign = 0
                    perm_new_counts = [0] * n_perms
                    perm_max_z = [-np.inf] * n_perms
                    best_partner: dict[str, Any] | None = None
                    for lw in cands:
                        wv = lw["vid"]
                        tr_h = _eval_cis_series_transition(
                            res_held[u_vid], ru["obs"], res_held[wv], lw["obs"], horizon_id, held_m,
                        )
                        if not (tr_h["early_powered"] and tr_h["late_powered"] and tr_h["z_diff"] is not None):
                            continue
                        zd = float(tr_h["z_diff"])
                        z_diffs_h.append(zd)
                        tr_f = _eval_cis_series_transition(
                            res_fit[u_vid], ru["obs"], res_fit[wv], lw["obs"], horizon_id, fit_m,
                        )
                        if tr_f["z_diff"] is not None:
                            z_diffs_f.append(float(tr_f["z_diff"]))
                        is_new = bool((tr_h["early_z"] or 0.0) < 1.5 and (tr_h["late_z"] or 0.0) >= 2.5 and zd >= 2.5)
                        if is_new:
                            new_partner_h += 1
                            if tr_f["z_diff"] is not None and tr_f["z_diff"] > 0.0:
                                new_partner_f_same_sign += 1
                        if best_partner is None or zd > best_partner["z_diff"]:
                            best_partner = {
                                "partner_vid": wv,
                                "dist_cm": round(abs(lw["mid_cm"] - ru["mid_cm"]), 3),
                                "z_diff": round(zd, 3),
                                "early_z": tr_h["early_z"],
                                "late_z": tr_h["late_z"],
                                "fit_z_diff": tr_f["z_diff"],
                                "is_new": is_new,
                            }
                        for pi, ph in enumerate(perm_h_list):
                            tr_p = _eval_cis_series_transition(
                                res_held[u_vid], ru["obs"], res_held[wv], lw["obs"], ph, held_m,
                            )
                            if tr_p["early_powered"] and tr_p["late_powered"] and tr_p["z_diff"] is not None:
                                zdp = float(tr_p["z_diff"])
                                if zdp > perm_max_z[pi]:
                                    perm_max_z[pi] = zdp
                                if (tr_p["early_z"] or 0.0) < 1.5 and (tr_p["late_z"] or 0.0) >= 2.5 and zdp >= 2.5:
                                    perm_new_counts[pi] += 1
                    if z_diffs_h:
                        top3 = sorted(z_diffs_h, reverse=True)[:3]
                        partner_rows.append({
                            "chrom": chrom,
                            "lc_vid": edge["lc_vid"],
                            "part_vid": u_vid,
                            "cat_group": cat_group,
                            "held_orig_z_diff": held_tr["z_diff"],
                            "orig_gap_cm": edge["gap_cm"],
                            "p_u_early": round(p_early_cat[u_vid], 5) if math.isfinite(p_early_cat[u_vid]) else None,
                            "n_cand_powered": len(z_diffs_h),
                            "max_z_diff": round(max(z_diffs_h), 3),
                            "top3_med_z_diff": round(float(np.median(top3)), 3),
                            "fit_max_z_diff": round(max(z_diffs_f), 3) if z_diffs_f else None,
                            "n_new_partners": new_partner_h,
                            "n_new_partners_fit_pos": new_partner_f_same_sign,
                            "perm_new_counts": perm_new_counts,
                            "perm_max_z": [None if not math.isfinite(v) else round(float(v), 3) for v in perm_max_z],
                            "best_partner": best_partner,
                        })

        # M1a-2 & M1b: 4-window cis blocks
        block_pair_rows: list[dict[str, Any]] = []
        block_align_rows: list[dict[str, Any]] = []
        for blk in blocks_c:
            vids = [w["vids"][0] for w in blk["windows"]]
            if not all(v in fitted for v in vids):
                continue
            z_cat_e = np.full(6, np.nan, dtype=np.float64)
            z_held_e = np.full(6, np.nan, dtype=np.float64)
            z_held_l = np.full(6, np.nan, dtype=np.float64)
            z_fit_l = np.full(6, np.nan, dtype=np.float64)
            pair_trs_h: list[dict[str, Any]] = []
            pair_trs_f: list[dict[str, Any]] = []
            pair_gaps: list[float] = []
            mat_cat_e = np.full((4, 4), np.nan, dtype=np.float64)

            for pi, (ia, ib) in enumerate(PAIR_IDX_4):
                va, vb = vids[ia], vids[ib]
                ra, rb = fitted[va], fitted[vb]
                pair_gaps.append(round(max(0.0, rb["start_cm"] - ra["end_cm"]), 4))
                c_e = _pool_series_pair(res_cat[va], ra["obs"], res_cat[vb], rb["obs"], horizon_id, cat_m, EARLY_H)
                if c_e is not None and c_e.w >= 40.0 and c_e.min_block_carriers >= 6.0:
                    z_cat_e[pi] = c_e.zeta
                    mat_cat_e[ia, ib] = mat_cat_e[ib, ia] = c_e.zeta
                tr_h = _eval_cis_series_transition(res_held[va], ra["obs"], res_held[vb], rb["obs"], horizon_id, held_m)
                tr_f = _eval_cis_series_transition(res_fit[va], ra["obs"], res_fit[vb], rb["obs"], horizon_id, fit_m)
                pair_trs_h.append(tr_h)
                pair_trs_f.append(tr_f)
                if tr_h["early_zeta"] is not None:
                    z_held_e[pi] = tr_h["early_zeta"]
                if tr_h["late_zeta"] is not None:
                    z_held_l[pi] = tr_h["late_zeta"]
                if tr_f["late_zeta"] is not None:
                    z_fit_l[pi] = tr_f["late_zeta"]

            p_cat = best_2x2_partition(z_cat_e)
            tri_e = triangle_support(mat_cat_e)
            early_labels = p_cat["labels"] if p_cat is not None else None
            for pi, (ia, ib) in enumerate(PAIR_IDX_4):
                va, vb = vids[ia], vids[ib]
                pa_f, pb_f = p_early_cat[va], p_early_cat[vb]
                block_pair_rows.append({
                    "block_id": blk["block_id"],
                    "chrom": chrom,
                    "is_adjacent": int(ib - ia == 1),
                    "gap_cm": pair_gaps[pi],
                    "min_p_early": None if not (math.isfinite(pa_f) and math.isfinite(pb_f)) else round(min(pa_f, pb_f), 5),
                    "max_p_early": None if not (math.isfinite(pa_f) and math.isfinite(pb_f)) else round(max(pa_f, pb_f), 5),
                    "zeta_early_cat": None if not math.isfinite(z_cat_e[pi]) else round(float(z_cat_e[pi]), 4),
                    "tri_early_cat": None if not math.isfinite(tri_e[ia, ib]) else round(float(tri_e[ia, ib]), 4),
                    "same_early_subblock": None if early_labels is None else int(early_labels[ia] == early_labels[ib]),
                    "held": pair_trs_h[pi],
                    "fit": pair_trs_f[pi],
                })

            # M1b: fragment alignment on blocks powered across all 6 pairs with late spread >= 0.10
            all_pow_h = all(tr["early_powered"] and tr["late_powered"] for tr in pair_trs_h)
            if all_pow_h and p_cat is not None and np.all(np.isfinite(z_held_l)):
                spread_l = float(np.max(z_held_l) - np.min(z_held_l))
                p_late_h = best_2x2_partition(z_held_l)
                p_late_f = best_2x2_partition(z_fit_l) if np.all(np.isfinite(z_fit_l)) else None
                if p_late_h is not None and spread_l >= 0.10:
                    # Within-minus-cross late zeta under learned early partition vs physical-order partition (01|23)
                    def _contrast_for_code(z6: np.ndarray, code: int) -> float:
                        if code == 0:
                            return float(0.5 * (z6[0] + z6[5]) - 0.25 * (z6[1] + z6[2] + z6[3] + z6[4]))
                        if code == 1:
                            return float(0.5 * (z6[1] + z6[4]) - 0.25 * (z6[0] + z6[2] + z6[3] + z6[5]))
                        return float(0.5 * (z6[2] + z6[3]) - 0.25 * (z6[0] + z6[1] + z6[4] + z6[5]))

                    block_align_rows.append({
                        "block_id": blk["block_id"],
                        "chrom": chrom,
                        "early_code": p_cat["code"],
                        "early_margin": round(p_cat["margin"], 4),
                        "late_code_held": p_late_h["code"],
                        "late_code_fit": None if p_late_f is None else p_late_f["code"],
                        "late_spread": round(spread_l, 4),
                        "learned_matches_held": int(p_cat["code"] == p_late_h["code"]),
                        "phys_matches_held": int(0 == p_late_h["code"]),
                        "learned_matches_fit": None if p_late_f is None else int(p_cat["code"] == p_late_f["code"]),
                        "phys_matches_fit": None if p_late_f is None else int(0 == p_late_f["code"]),
                        "learned_contrast_held": round(_contrast_for_code(z_held_l, p_cat["code"]), 5),
                        "phys_contrast_held": round(_contrast_for_code(z_held_l, 0), 5),
                        "learned_contrast_fit": None if not np.all(np.isfinite(z_fit_l)) else round(_contrast_for_code(z_fit_l, p_cat["code"]), 5),
                        "phys_contrast_fit": None if not np.all(np.isfinite(z_fit_l)) else round(_contrast_for_code(z_fit_l, 0), 5),
                    })

        out_by_scope[scope] = {
            "lc_rows": lc_rows,
            "partner_rows": partner_rows,
            "block_pair_rows": block_pair_rows,
            "block_align_rows": block_align_rows,
        }
    return {"chrom": chrom, "scopes": out_by_scope}


def _summarize_m1_cis(chrom_results: list[dict[str, Any]], n_perms: int) -> dict[str, Any]:
    summary: dict[str, Any] = {}
    for scope in ("WestEurasia", "Global"):
        lc_rows = [r for cr in chrom_results for r in cr["scopes"][scope]["lc_rows"]]
        partner_rows = [r for cr in chrom_results for r in cr["scopes"][scope]["partner_rows"]]
        blk_pairs = [r for cr in chrom_results for r in cr["scopes"][scope]["block_pair_rows"]]
        blk_align = [r for cr in chrom_results for r in cr["scopes"][scope]["block_align_rows"]]

        # M1a-1: local_combination edges
        def _run_lc_pred(role_key: str, y_field: str, seed_tag: str) -> dict[str, Any]:
            xs, ys, covs, cl = [], [], [], []
            for r in lc_rows:
                xv = r["cat"]["early_zeta"]
                yv = r[role_key][y_field]
                if not (r["cat"]["early_powered"] and r[role_key]["early_powered"] and r[role_key]["late_powered"]):
                    continue
                if xv is None or yv is None or r["min_p_early"] is None or r["max_p_early"] is None:
                    continue
                xs.append(xv)
                ys.append(yv)
                covs.append([r["gap_cm"], math.log1p(r["gap_cm"]), r["min_p_early"], r["max_p_early"]])
                cl.append(r["chrom"])
            return partial_prediction_summary(
                np.array(xs), np.array(ys), np.array(covs) if covs else None,
                cluster_ids=np.array(cl) if cl else None, n_perm=999,
                seed=deterministic_seed(f"m1a_lc|{scope}|{role_key}|{y_field}|{seed_tag}"),
            )

        # M1a-2: 4-window cis block pairs
        def _run_blk_pred(x_field: str, role_key: str, y_field: str) -> dict[str, Any]:
            xs, ys, covs, cl = [], [], [], []
            for r in blk_pairs:
                xv = r[x_field]
                yv = r[role_key][y_field]
                if not (r[role_key]["early_powered"] and r[role_key]["late_powered"]):
                    continue
                if xv is None or yv is None or r["min_p_early"] is None or r["max_p_early"] is None:
                    continue
                xs.append(float(xv))
                ys.append(float(yv))
                covs.append([r["gap_cm"], math.log1p(r["gap_cm"]), r["min_p_early"], r["max_p_early"]])
                cl.append(r["block_id"])
            return partial_prediction_summary(
                np.array(xs), np.array(ys), np.array(covs) if covs else None,
                cluster_ids=np.array(cl) if cl else None, n_perm=999,
                seed=deterministic_seed(f"m1a_blk|{scope}|{x_field}|{role_key}|{y_field}"),
            )

        # M1b: 4-window prospective alignment vs physical order
        def _summarize_align(rows: list[dict[str, Any]], tag: str) -> dict[str, Any]:
            n = len(rows)
            if n == 0:
                return {"n_blocks": 0}
            l_match_h = sum(r["learned_matches_held"] for r in rows)
            p_match_h = sum(r["phys_matches_held"] for r in rows)
            fit_rows = [r for r in rows if r["learned_matches_fit"] is not None]
            l_match_f = sum(r["learned_matches_fit"] for r in fit_rows)
            p_match_f = sum(r["phys_matches_fit"] for r in fit_rows)
            contrast_h = paired_bootstrap_asymmetry(
                np.array([r["learned_contrast_held"] for r in rows]),
                np.array([r["phys_contrast_held"] for r in rows]),
                n_boot=1000, n_perm=999, seed=deterministic_seed(f"m1b|{scope}|{tag}|h"),
            )
            contrast_f = paired_bootstrap_asymmetry(
                np.array([r["learned_contrast_fit"] for r in fit_rows]),
                np.array([r["phys_contrast_fit"] for r in fit_rows]),
                n_boot=1000, n_perm=999, seed=deterministic_seed(f"m1b|{scope}|{tag}|f"),
            ) if fit_rows else None
            return {
                "n_blocks": n,
                "learned_match_held": f"{l_match_h}/{n}",
                "learned_rate_held": round(l_match_h / n, 4),
                "phys_match_held": f"{p_match_h}/{n}",
                "phys_rate_held": round(p_match_h / n, 4),
                "learned_match_fit": f"{l_match_f}/{len(fit_rows)}" if fit_rows else None,
                "phys_match_fit": f"{p_match_f}/{len(fit_rows)}" if fit_rows else None,
                "contrast_learned_vs_phys_held": contrast_h,
                "contrast_learned_vs_phys_fit": contrast_f,
            }

        non_adj_align = [r for r in blk_align if r["early_code"] != 0]

        # M1c: post-dissolution cis partner reuse
        diss_parts = [r for r in partner_rows if r["cat_group"] == "dissolving"]
        stab_parts = [r for r in partner_rows if r["cat_group"] == "stable"]
        mw_max = mann_whitney_permutation(
            np.array([r["max_z_diff"] for r in diss_parts]),
            np.array([r["max_z_diff"] for r in stab_parts]),
            strata_a=np.array([r["chrom"] for r in diss_parts]),
            strata_b=np.array([r["chrom"] for r in stab_parts]),
            n_perm=999, seed=deterministic_seed(f"m1c_mw|{scope}|max"),
        )
        mw_top3 = mann_whitney_permutation(
            np.array([r["top3_med_z_diff"] for r in diss_parts]),
            np.array([r["top3_med_z_diff"] for r in stab_parts]),
            strata_a=np.array([r["chrom"] for r in diss_parts]),
            strata_b=np.array([r["chrom"] for r in stab_parts]),
            n_perm=999, seed=deterministic_seed(f"m1c_mw|{scope}|top3"),
        )
        mw_fit = mann_whitney_permutation(
            np.array([r["fit_max_z_diff"] for r in diss_parts if r["fit_max_z_diff"] is not None]),
            np.array([r["fit_max_z_diff"] for r in stab_parts if r["fit_max_z_diff"] is not None]),
            n_perm=999, seed=deterministic_seed(f"m1c_mw|{scope}|fit"),
        )

        # Covariate-adjusted regression of max_z_diff on is_dissolving controlling for n_cand, p_u, orig_gap
        all_p = diss_parts + stab_parts
        px, py, pcov, pcl = [], [], [], []
        for r in all_p:
            if r["p_u_early"] is None:
                continue
            px.append(1.0 if r["cat_group"] == "dissolving" else 0.0)
            py.append(r["max_z_diff"])
            pcov.append([r["n_cand_powered"], r["p_u_early"], r["orig_gap_cm"]])
            pcl.append(r["chrom"])
        reg_reuse = partial_prediction_summary(
            np.array(px), np.array(py), np.array(pcov) if pcov else None,
            cluster_ids=np.array(pcl) if pcl else None, n_perm=999,
            seed=deterministic_seed(f"m1c_reg|{scope}"),
        )

        # Horizon-permutation null for total new-partner hits among dissolving parts
        obs_new_diss = sum(r["n_new_partners"] for r in diss_parts)
        obs_new_diss_parts = sum(1 for r in diss_parts if r["n_new_partners"] > 0)
        obs_new_diss_fit = sum(r["n_new_partners_fit_pos"] for r in diss_parts)
        obs_new_stab = sum(r["n_new_partners"] for r in stab_parts)
        obs_new_stab_parts = sum(1 for r in stab_parts if r["n_new_partners"] > 0)
        perm_diss_totals = [sum(r["perm_new_counts"][pi] for r in diss_parts) for pi in range(n_perms)]
        perm_stab_totals = [sum(r["perm_new_counts"][pi] for r in stab_parts) for pi in range(n_perms)]
        perm_p_diss = round((1 + sum(v >= obs_new_diss for v in perm_diss_totals)) / (n_perms + 1), 4) if n_perms else None

        # Held-out replication of catalog dissolving vs stable labels
        cat_diss_edges = [r for r in lc_rows if r["cat"]["early_powered"] and r["cat"]["late_powered"] and r["cat"]["z_diff"] is not None and r["cat"]["z_diff"] <= -2.5 and (r["cat"]["early_z"] or 0.0) >= 2.0]
        cat_diss_rep_neg = sum(1 for r in cat_diss_edges if r["held"]["z_diff"] is not None and r["held"]["z_diff"] < 0.0)
        cat_diss_rep_25 = sum(1 for r in cat_diss_edges if r["held"]["z_diff"] is not None and r["held"]["z_diff"] <= -2.5)

        summary[scope] = {
            "m1a_lc_edges": {
                "n_total": len(lc_rows),
                "n_both_powered_held": sum(1 for r in lc_rows if r["held"]["early_powered"] and r["held"]["late_powered"]),
                "predict_late_zeta_held": _run_lc_pred("held", "late_zeta", "lz"),
                "predict_late_zeta_fit": _run_lc_pred("fit", "late_zeta", "lz"),
                "predict_z_diff_held": _run_lc_pred("held", "z_diff", "zd"),
                "predict_z_diff_fit": _run_lc_pred("fit", "z_diff", "zd"),
                "predict_delta_zeta_held": _run_lc_pred("held", "delta_zeta", "dz"),
            },
            "m1a_cis4_blocks": {
                "n_total_pairs": len(blk_pairs),
                "n_both_powered_held": sum(1 for r in blk_pairs if r["held"]["early_powered"] and r["held"]["late_powered"]),
                "zeta_early_to_late_zeta_held": _run_blk_pred("zeta_early_cat", "held", "late_zeta"),
                "zeta_early_to_late_zeta_fit": _run_blk_pred("zeta_early_cat", "fit", "late_zeta"),
                "zeta_early_to_z_diff_held": _run_blk_pred("zeta_early_cat", "held", "z_diff"),
                "same_subblock_to_late_zeta_held": _run_blk_pred("same_early_subblock", "held", "late_zeta"),
                "same_subblock_to_late_zeta_fit": _run_blk_pred("same_early_subblock", "fit", "late_zeta"),
                "same_subblock_to_z_diff_held": _run_blk_pred("same_early_subblock", "held", "z_diff"),
                "tri_early_to_late_zeta_held": _run_blk_pred("tri_early_cat", "held", "late_zeta"),
                "tri_early_to_z_diff_held": _run_blk_pred("tri_early_cat", "held", "z_diff"),
            },
            "m1b_fragment_alignment": {
                "all_eligible": _summarize_align(blk_align, "all"),
                "early_differs_from_physical": _summarize_align(non_adj_align, "non_adj"),
            },
            "m1c_partner_reuse": {
                "catalog_dissolving_edges": len(cat_diss_edges),
                "catalog_dissolving_held_same_sign": f"{cat_diss_rep_neg}/{len(cat_diss_edges)}",
                "catalog_dissolving_held_le_m2p5": f"{cat_diss_rep_25}/{len(cat_diss_edges)}",
                "n_dissolving_parts": len(diss_parts),
                "n_stable_parts": len(stab_parts),
                "dissolving_parts_with_new_partner": f"{obs_new_diss_parts}/{len(diss_parts)}",
                "stable_parts_with_new_partner": f"{obs_new_stab_parts}/{len(stab_parts)}",
                "dissolving_total_new_partners": obs_new_diss,
                "dissolving_new_partners_fit_pos": f"{obs_new_diss_fit}/{obs_new_diss}",
                "dissolving_perm_null_med_max": [round(float(np.median(perm_diss_totals)), 1), int(max(perm_diss_totals))] if n_perms else None,
                "dissolving_perm_p": perm_p_diss,
                "stable_total_new_partners": obs_new_stab,
                "stable_perm_null_med_max": [round(float(np.median(perm_stab_totals)), 1), int(max(perm_stab_totals))] if n_perms else None,
                "mw_max_z_diff_held": mw_max,
                "mw_top3_med_z_diff_held": mw_top3,
                "mw_max_z_diff_fit": mw_fit,
                "cov_adjusted_diss_vs_stable_held": reg_reuse,
                "top_dissolving_examples": sorted(
                    [r for r in diss_parts if r["n_new_partners"] > 0],
                    key=lambda x: -x["max_z_diff"],
                )[:8],
            },
        }
    return summary


def _run_m2_trans(
    st: EvolutionState,
    trans_info: dict[str, Any],
    n_perms: int,
) -> dict[str, Any]:
    """Module M2: Cross-chromosome modularity-to-fate, fragment alignment, and partner reuse."""
    pid_to_col = {p.pattern_id: p.idx for p in st.patterns}
    out: dict[str, Any] = {}

    for scope in ("Global", "WestEurasia"):
        nodes = trans_info["by_scope"][scope]
        scope_mask = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
        geo = continuous_geo_weights(st, scope, early_h=EARLY_H, late_h=LATE_H)

        # Collect all unique pattern columns across persistent nodes (+ landmarks)
        used_cols_set: set[int] = set()
        for nd in nodes:
            used_cols_set.update(nd["pat_cols"])
        used_cols = np.array(sorted(used_cols_set), dtype=np.int64)
        col_to_local = {int(c): j for j, c in enumerate(used_cols.tolist())}
        if len(used_cols) == 0:
            out[scope] = {"n_persistent_nodes": 0}
            continue

        # Compute per-horizon residuals for catalog, heldout_all, and fit_only under raw and pc10
        std_cat: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        obs_cat: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        std_held: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        obs_held: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        std_fit: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        obs_fit: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}

        for mode in ("raw", "pc10"):
            for h in range(N_HORIZONS):
                d_rows = np.where(scope_mask & st.is_cat & (st.horizon_id == h))[0]
                h_rows = np.where(scope_mask & st.is_held_all & (st.horizon_id == h))[0]
                f_rows = np.where(scope_mask & st.is_fit_only & (st.horizon_id == h))[0]
                sd, od, sh, oh = compute_horizon_residuals(st, d_rows, h_rows, used_cols, mode=mode)
                _, _, sf, of = compute_horizon_residuals(st, d_rows, f_rows, used_cols, mode=mode)
                std_cat[mode].append(sd)
                obs_cat[mode].append(od)
                std_held[mode].append(sh)
                obs_held[mode].append(oh)
                std_fit[mode].append(sf)
                obs_fit[mode].append(of)

        # Early catalog carrier frequencies and approximate PC10 variance fraction per used column
        early_cat_rows = np.where(scope_mask & st.is_cat & np.isin(st.horizon_id, EARLY_H))[0]
        p_early = np.zeros(len(used_cols), dtype=np.float64)
        pc10_r2 = np.zeros(len(used_cols), dtype=np.float64)
        is_rare = np.zeros(len(used_cols), dtype=np.float64)
        for j, c in enumerate(used_cols.tolist()):
            obs_e = st.o_mat[early_cat_rows, c]
            vals_e = st.p_mat[early_cat_rows[obs_e], c].astype(np.float64) if int(obs_e.sum()) > 0 else np.empty(0)
            p_early[j] = float(vals_e.mean()) if len(vals_e) > 0 else float("nan")
            is_rare[j] = 1.0 if st.patterns[c].tier == "rare_pair" else 0.0
            # Approximate PC10 variance fraction via correlation of raw vs pc10 early residuals
            # Use raw variance vs residual variance on early catalog rows
            raw_v = np.concatenate([std_cat["raw"][t][:, j][obs_cat["raw"][t][:, j]] for t in EARLY_H])
            pc_v = np.concatenate([std_cat["pc10"][t][:, j][obs_cat["pc10"][t][:, j]] for t in EARLY_H])
            if len(raw_v) >= 20 and len(pc_v) == len(raw_v):
                r_rp = correlation_stats(raw_v, pc_v, np.ones(len(raw_v), dtype=bool), min_n=12)
                pc10_r2[j] = round(1.0 - (math.tanh(r_rp.zeta) ** 2), 4) if r_rp is not None else 0.5
            else:
                pc10_r2[j] = 0.5

        # Deduplicated unique cross-chromosome pairs across persistent nodes
        unique_pairs_set: set[tuple[int, int]] = set()
        for nd in nodes:
            lcols = sorted(col_to_local[c] for c in nd["pat_cols"])
            for ia in range(len(lcols)):
                for ib in range(ia + 1, len(lcols)):
                    a, b = lcols[ia], lcols[ib]
                    if st.pat_chroms[used_cols[a]] != st.pat_chroms[used_cols[b]]:
                        unique_pairs_set.add((a, b))
        unique_pairs = sorted(unique_pairs_set)

        # M2a-1: Deduplicated pair-level modularity -> fate across Tier 1, Tier 2, Tier 3
        tier_specs = [
            ("tier1_raw", "raw", None, None, None),
            ("tier2_fixed_geo", "raw", geo["weights_cat"], geo["weights_held_all"], geo["weights_fit_only"]),
            ("tier3_pc10", "pc10", None, None, None),
        ]
        m2a_pairs: dict[str, Any] = {}
        pair_cache: dict[str, dict[tuple[int, int], dict[str, Any]]] = {}
        for tname, mode, w_cat, w_held, w_fit in tier_specs:
            p_map: dict[tuple[int, int], dict[str, Any]] = {}
            xs_lz, ys_lz, cov_lz = [], [], []
            xs_zd, ys_zd, cov_zd = [], [], []
            xs_lzf, ys_lzf, cov_lzf = [], [], []
            xs_zdf, ys_zdf, cov_zdf = [], [], []
            status_cnt: Counter[str] = Counter()
            for a, b in unique_pairs:
                tr_c = evaluate_pair_transition(std_cat[mode], obs_cat[mode], a, b, early_h=EARLY_H, late_h=LATE_H, weights_by_h=w_cat)
                tr_h = evaluate_pair_transition(std_held[mode], obs_held[mode], a, b, early_h=EARLY_H, late_h=LATE_H, weights_by_h=w_held)
                tr_f = evaluate_pair_transition(std_fit[mode], obs_fit[mode], a, b, early_h=EARLY_H, late_h=LATE_H, weights_by_h=w_fit)
                p_map[(a, b)] = {"cat": tr_c, "held": tr_h, "fit": tr_f}
                status_cnt[tr_h["status"]] += 1
                if not (tr_c["early_powered"] and tr_c["early_zeta"] is not None):
                    continue
                if not (math.isfinite(p_early[a]) and math.isfinite(p_early[b])):
                    continue
                cov_row = [min(p_early[a], p_early[b]), max(p_early[a], p_early[b]), 0.5 * (pc10_r2[a] + pc10_r2[b]), max(is_rare[a], is_rare[b])]
                if tr_h["early_powered"] and tr_h["late_powered"] and tr_h["late_zeta"] is not None and tr_h["z_diff"] is not None:
                    xs_lz.append(tr_c["early_zeta"])
                    ys_lz.append(tr_h["late_zeta"])
                    cov_lz.append(cov_row)
                    xs_zd.append(tr_c["early_zeta"])
                    ys_zd.append(tr_h["z_diff"])
                    cov_zd.append(cov_row)
                if tr_f["early_powered"] and tr_f["late_powered"] and tr_f["late_zeta"] is not None and tr_f["z_diff"] is not None:
                    xs_lzf.append(tr_c["early_zeta"])
                    ys_lzf.append(tr_f["late_zeta"])
                    cov_lzf.append(cov_row)
                    xs_zdf.append(tr_c["early_zeta"])
                    ys_zdf.append(tr_f["z_diff"])
                    cov_zdf.append(cov_row)
            pair_cache[tname] = p_map
            m2a_pairs[tname] = {
                "n_unique_pairs": len(unique_pairs),
                "status_counts_held": dict(sorted(status_cnt.items())),
                "predict_late_zeta_held": partial_prediction_summary(
                    np.array(xs_lz), np.array(ys_lz), np.array(cov_lz) if cov_lz else None,
                    n_perm=999, seed=deterministic_seed(f"m2a|{scope}|{tname}|lz_h"),
                ),
                "predict_z_diff_held": partial_prediction_summary(
                    np.array(xs_zd), np.array(ys_zd), np.array(cov_zd) if cov_zd else None,
                    n_perm=999, seed=deterministic_seed(f"m2a|{scope}|{tname}|zd_h"),
                ),
                "predict_late_zeta_fit": partial_prediction_summary(
                    np.array(xs_lzf), np.array(ys_lzf), np.array(cov_lzf) if cov_lzf else None,
                    n_perm=999, seed=deterministic_seed(f"m2a|{scope}|{tname}|lz_f"),
                ),
                "predict_z_diff_fit": partial_prediction_summary(
                    np.array(xs_zdf), np.array(ys_zdf), np.array(cov_zdf) if cov_zdf else None,
                    n_perm=999, seed=deterministic_seed(f"m2a|{scope}|{tname}|zd_f"),
                ),
            }

        # M2a-2 & M2b: Within-parent modularity contrast & prospective fragment alignment (L >= 8)
        m2_parents: dict[str, Any] = {}
        dossiers: dict[str, Any] = {}
        parent_nodes = [nd for nd in nodes if nd["breadth_l"] >= 8]
        for tname, mode, w_cat, w_held, w_fit in tier_specs[1:]:  # Tier 2 fixed_geo and Tier 3 pc10
            # Precompute full (M, M) early/late matrices ONCE via BLAS instead of per-parent loops
            ze_cat_all, we_cat_all, _ = vectorized_pair_matrices(std_cat[mode], obs_cat[mode], EARLY_H, weights_by_h=w_cat)
            zl_held_all, wl_held_all, _ = vectorized_pair_matrices(std_held[mode], obs_held[mode], LATE_H, weights_by_h=w_held)
            zl_fit_all, wl_fit_all, _ = vectorized_pair_matrices(std_fit[mode], obs_fit[mode], LATE_H, weights_by_h=w_fit)
            aris_h: list[float] = []
            aris_f: list[float] = []
            within_l_h: list[float] = []
            cross_l_h: list[float] = []
            within_zd_h: list[float] = []
            cross_zd_h: list[float] = []
            within_l_f: list[float] = []
            cross_l_f: list[float] = []
            n_sig_contrast = 0
            n_evaluated = 0
            for nd in parent_nodes:
                lcols = [col_to_local[c] for c in nd["pat_cols"]]
                ix = np.ix_(lcols, lcols)
                ze_cat, we_cat = ze_cat_all[ix], we_cat_all[ix]
                zl_held, wl_held = zl_held_all[ix], wl_held_all[ix]
                zl_fit, wl_fit = zl_fit_all[ix], wl_fit_all[ix]
                e_lbl = spectral_bipartition(ze_cat, we_cat, min_side=2)
                l_lbl_h = spectral_bipartition(zl_held, wl_held, min_side=2)
                l_lbl_f = spectral_bipartition(zl_fit, wl_fit, min_side=2)
                if e_lbl is None or l_lbl_h is None:
                    continue
                n_evaluated += 1
                ari_h = adjusted_rand_index(e_lbl, l_lbl_h)
                if ari_h is not None:
                    aris_h.append(ari_h)
                if l_lbl_f is not None:
                    ari_f = adjusted_rand_index(e_lbl, l_lbl_f)
                    if ari_f is not None:
                        aris_f.append(ari_f)
                ctest = random_partition_contrast_test(
                    zl_held, e_lbl, w_mat=wl_held, n_perm=999,
                    seed=deterministic_seed(f"m2b|{scope}|{tname}|{nd['node_id']}"),
                )
                if ctest["perm_p_one_sided"] is not None and ctest["perm_p_one_sided"] <= 0.05 and (ctest["contrast"] or 0.0) > 0.0:
                    n_sig_contrast += 1

                # Within vs cross mean late_zeta and z_diff inside this parent
                w_lz, c_lz, w_zd, c_zd, w_lzf, c_lzf = [], [], [], [], [], []
                m = len(lcols)
                for ia in range(m):
                    for ib in range(ia + 1, m):
                        a, b = min(lcols[ia], lcols[ib]), max(lcols[ia], lcols[ib])
                        if (a, b) not in pair_cache[tname]:
                            continue
                        tr_h = pair_cache[tname][(a, b)]["held"]
                        tr_f = pair_cache[tname][(a, b)]["fit"]
                        same = bool(e_lbl[ia] == e_lbl[ib])
                        if tr_h["late_zeta"] is not None and tr_h["late_powered"]:
                            (w_lz if same else c_lz).append(tr_h["late_zeta"])
                        if tr_h["z_diff"] is not None and tr_h["early_powered"] and tr_h["late_powered"]:
                            (w_zd if same else c_zd).append(tr_h["z_diff"])
                        if tr_f["late_zeta"] is not None and tr_f["late_powered"]:
                            (w_lzf if same else c_lzf).append(tr_f["late_zeta"])
                if w_lz and c_lz:
                    within_l_h.append(float(np.mean(w_lz)))
                    cross_l_h.append(float(np.mean(c_lz)))
                if w_zd and c_zd:
                    within_zd_h.append(float(np.mean(w_zd)))
                    cross_zd_h.append(float(np.mean(c_zd)))
                if w_lzf and c_lzf:
                    within_l_f.append(float(np.mean(w_lzf)))
                    cross_l_f.append(float(np.mean(c_lzf)))

                if nd["node_id"] in LANDMARK_NODES[scope]:
                    side0 = [nd["chroms"][i] for i in range(m) if e_lbl[i] == 0]
                    side1 = [nd["chroms"][i] for i in range(m) if e_lbl[i] == 1]
                    lside0 = [nd["chroms"][i] for i in range(m) if l_lbl_h[i] == 0]
                    lside1 = [nd["chroms"][i] for i in range(m) if l_lbl_h[i] == 1]
                    dossiers.setdefault(nd["node_id"], {})[tname] = {
                        "breadth_l": m,
                        "early_cat_split_chroms": [side0, side1],
                        "late_held_split_chroms": [lside0, lside1],
                        "ari_held": None if ari_h is None else round(ari_h, 4),
                        "ari_fit": None if (l_lbl_f is None or adjusted_rand_index(e_lbl, l_lbl_f) is None) else round(float(adjusted_rand_index(e_lbl, l_lbl_f)), 4),
                        "late_contrast_test_held": ctest,
                        "within_vs_cross_z_diff_held": None if not (w_zd and c_zd) else [round(float(np.mean(w_zd)), 3), round(float(np.mean(c_zd)), 3)],
                    }

            m2_parents[tname] = {
                "n_parents_l8": len(parent_nodes),
                "n_evaluated": n_evaluated,
                "ari_held_median": round(float(np.median(aris_h)), 4) if aris_h else None,
                "ari_held_mean": round(float(np.mean(aris_h)), 4) if aris_h else None,
                "ari_fit_median": round(float(np.median(aris_f)), 4) if aris_f else None,
                "parents_sig_late_contrast_p05": f"{n_sig_contrast}/{n_evaluated}",
                "within_vs_cross_late_zeta_held": paired_bootstrap_asymmetry(
                    np.array(within_l_h), np.array(cross_l_h),
                    n_boot=1000, n_perm=999, seed=deterministic_seed(f"m2p_lz|{scope}|{tname}|h"),
                ),
                "within_vs_cross_late_zeta_fit": paired_bootstrap_asymmetry(
                    np.array(within_l_f), np.array(cross_l_f),
                    n_boot=1000, n_perm=999, seed=deterministic_seed(f"m2p_lz|{scope}|{tname}|f"),
                ),
                "within_vs_cross_z_diff_held": paired_bootstrap_asymmetry(
                    np.array(within_zd_h), np.array(cross_zd_h),
                    n_boot=1000, n_perm=999, seed=deterministic_seed(f"m2p_zd|{scope}|{tname}|h"),
                ),
            }

        # M2c: Cross-chromosome post-dissolution partner reuse (Tier 2 fixed_geo and Tier 3 pc10)
        m2c_summary: dict[str, Any] = {}
        for tname, mode, w_cat, w_held, w_fit in tier_specs[1:]:
            p_map = pair_cache[tname]
            # Identify constituents involved in catalog-dissolving edges vs only catalog-stable edges
            diss_dropped: dict[int, set[int]] = defaultdict(set)
            stab_only: set[int] = set()
            for (a, b), rec in p_map.items():
                tc = rec["cat"]
                if not (tc["early_powered"] and tc["late_powered"] and tc["z_diff"] is not None):
                    continue
                if tc["z_diff"] <= -2.5 and (tc["early_z"] or 0.0) >= 2.0:
                    diss_dropped[a].add(b)
                    diss_dropped[b].add(a)
                elif abs(tc["z_diff"]) < 1.5 and (tc["early_z"] or 0.0) >= 2.0 and (tc["late_z"] or 0.0) >= 2.0:
                    stab_only.add(a)
                    stab_only.add(b)
            stab_nodes = sorted(stab_only - set(diss_dropped))
            diss_nodes = sorted(diss_dropped)

            # Candidate new partner universe = all other used_cols on a different chromosome
            # Vectorize full (M, M) heldout early & late matrices ONCE, then run exact carrier checks only on screened candidates
            ze_h_mat, we_h_mat, _ = vectorized_pair_matrices(std_held[mode], obs_held[mode], EARLY_H, weights_by_h=w_held)
            zl_h_mat, wl_h_mat, _ = vectorized_pair_matrices(std_held[mode], obs_held[mode], LATE_H, weights_by_h=w_held)
            ok_hw = (we_h_mat >= 80.0) & (wl_h_mat >= 80.0) & np.isfinite(ze_h_mat) & np.isfinite(zl_h_mat)
            se_hw = np.sqrt(np.where(ok_hw, (1.0 / np.maximum(we_h_mat, 1.0)) + (1.0 / np.maximum(wl_h_mat, 1.0)), 1.0))
            zd_h_mat = np.where(ok_hw, (zl_h_mat - ze_h_mat) / se_hw, np.nan)
            ez_h_mat = np.where(ok_hw, ze_h_mat * np.sqrt(np.maximum(we_h_mat, 0.0)), np.nan)
            lz_h_mat = np.where(ok_hw, zl_h_mat * np.sqrt(np.maximum(wl_h_mat, 0.0)), np.nan)

            extra_cache: dict[tuple[int, int], tuple[dict[str, Any], dict[str, Any]]] = {}

            def _get_pair_hf(x: int, y: int) -> tuple[dict[str, Any], dict[str, Any]]:
                k = (min(x, y), max(x, y))
                if k in p_map:
                    return p_map[k]["held"], p_map[k]["fit"]
                if k not in extra_cache:
                    extra_cache[k] = (
                        evaluate_pair_transition(std_held[mode], obs_held[mode], k[0], k[1], early_h=EARLY_H, late_h=LATE_H, weights_by_h=w_held),
                        evaluate_pair_transition(std_fit[mode], obs_fit[mode], k[0], k[1], early_h=EARLY_H, late_h=LATE_H, weights_by_h=w_fit),
                    )
                return extra_cache[k]

            def _score_nodes_for_reuse(node_list: list[int], dropped_map: dict[int, set[int]]) -> tuple[list[float], int, int, int, list[dict[str, Any]]]:
                max_zds: list[float] = []
                n_with_new = 0
                tot_new = 0
                tot_new_fit = 0
                examples: list[dict[str, Any]] = []
                for u in node_list:
                    cu = int(st.pat_chroms[used_cols[u]])
                    drops = dropped_map.get(u, set())
                    # Fast vectorized candidate ranking for max_zd and exact carrier check on top candidates / new-partner hits
                    cand_ws = [w for w in range(len(used_cols)) if w != u and int(st.pat_chroms[used_cols[w]]) != cu and w not in drops and ok_hw[u, w]]
                    best_zd = -np.inf
                    u_new = 0
                    u_new_f = 0
                    best_ex: dict[str, Any] | None = None
                    # Check top-10 by vectorized zd_h_mat to find exact max_zd with carrier gate
                    cand_ws_sorted = sorted(cand_ws, key=lambda w: -float(zd_h_mat[u, w]))
                    for w in cand_ws_sorted:
                        if best_zd > -np.inf and float(zd_h_mat[u, w]) < min(best_zd, 2.4):
                            break
                        tr_h, tr_f = _get_pair_hf(u, w)
                        if not (tr_h["early_powered"] and tr_h["late_powered"] and tr_h["z_diff"] is not None):
                            continue
                        zd = float(tr_h["z_diff"])
                        if zd > best_zd:
                            best_zd = zd
                        if (tr_h["early_z"] or 0.0) < 1.5 and (tr_h["late_z"] or 0.0) >= 2.5 and zd >= 2.5:
                            zl_uw = float(tr_h["late_zeta"] or 0.0)
                            sep_ok = True
                            for d in drops:
                                if int(st.pat_chroms[used_cols[d]]) == int(st.pat_chroms[used_cols[w]]):
                                    continue
                                if math.isfinite(zl_h_mat[d, w]) and abs(float(zl_h_mat[d, w])) > 0.60 * abs(zl_uw):
                                    sep_ok = False
                                    break
                            if sep_ok:
                                u_new += 1
                                if tr_f["z_diff"] is not None and tr_f["z_diff"] > 0.0:
                                    u_new_f += 1
                                if best_ex is None or zd > best_ex["z_diff"]:
                                    best_ex = {
                                        "part": st.patterns[used_cols[u]].pattern_id,
                                        "part_chrom": cu,
                                        "new_partner": st.patterns[used_cols[w]].pattern_id,
                                        "partner_chrom": int(st.pat_chroms[used_cols[w]]),
                                        "z_diff": round(zd, 3),
                                        "early_z": tr_h["early_z"],
                                        "late_z": tr_h["late_z"],
                                        "fit_z_diff": tr_f["z_diff"],
                                    }
                    if math.isfinite(best_zd):
                        max_zds.append(best_zd)
                    if u_new > 0:
                        n_with_new += 1
                        tot_new += u_new
                        tot_new_fit += u_new_f
                        if best_ex is not None:
                            examples.append(best_ex)
                return max_zds, n_with_new, tot_new, tot_new_fit, sorted(examples, key=lambda x: -x["z_diff"])[:6]

            d_zds, d_parts_new, d_tot_new, d_tot_fit, d_ex = _score_nodes_for_reuse(diss_nodes, diss_dropped)
            s_zds, s_parts_new, s_tot_new, s_tot_fit, _ = _score_nodes_for_reuse(stab_nodes, {})
            mw = mann_whitney_permutation(
                np.array(d_zds), np.array(s_zds), n_perm=999,
                seed=deterministic_seed(f"m2c|{scope}|{tname}"),
            )

            # Stratified 19-permutation horizon null via vectorized BLAS screening + exact carrier confirmation
            h_rows_list = [np.where(scope_mask & st.is_held_all & (st.horizon_id == h))[0] for h in range(N_HORIZONS)]
            flat_std = np.vstack(std_held[mode])
            flat_obs = np.vstack(obs_held[mode])
            flat_h = np.concatenate([np.full(len(r), h, dtype=np.int8) for h, r in enumerate(h_rows_list)])
            flat_w = None if w_held is None else np.concatenate(w_held)
            flat_rows = np.concatenate(h_rows_list)
            flat_strata = st.region_id[flat_rows].astype(np.int64) * 10 + st.assay_cat[flat_rows].astype(np.int64)
            flat_mask = np.ones(len(flat_h), dtype=bool)
            perm_d_totals: list[int] = []
            for pi in range(n_perms):
                ph = permute_horizons_stratified(flat_h, flat_strata, flat_mask, f"m2c-hperm|{scope}|{tname}|p{pi}")
                p_std_h = [flat_std[ph == h] for h in range(N_HORIZONS)]
                p_obs_h = [flat_obs[ph == h] for h in range(N_HORIZONS)]
                p_w_h = None if flat_w is None else [flat_w[ph == h] for h in range(N_HORIZONS)]
                pze, pwe, _ = vectorized_pair_matrices(p_std_h, p_obs_h, EARLY_H, weights_by_h=p_w_h)
                pzl, pwl, _ = vectorized_pair_matrices(p_std_h, p_obs_h, LATE_H, weights_by_h=p_w_h)
                pok = (pwe >= 80.0) & (pwl >= 80.0) & np.isfinite(pze) & np.isfinite(pzl)
                pse = np.sqrt(np.where(pok, (1.0 / np.maximum(pwe, 1.0)) + (1.0 / np.maximum(pwl, 1.0)), 1.0))
                pzd = np.where(pok, (pzl - pze) / pse, -np.inf)
                pez = np.where(pok, pze * np.sqrt(np.maximum(pwe, 0.0)), np.inf)
                plz = np.where(pok, pzl * np.sqrt(np.maximum(pwl, 0.0)), -np.inf)
                p_cnt = 0
                for u in diss_nodes:
                    cu = int(st.pat_chroms[used_cols[u]])
                    drops = diss_dropped.get(u, set())
                    hits = np.where((pzd[u] >= 2.49) & (pez[u] < 1.51) & (plz[u] >= 2.49))[0].tolist()
                    for w in hits:
                        if w == u or int(st.pat_chroms[used_cols[w]]) == cu or w in drops:
                            continue
                        tr_p = evaluate_pair_transition(p_std_h, p_obs_h, u, w, early_h=EARLY_H, late_h=LATE_H, weights_by_h=p_w_h)
                        if (
                            tr_p["early_powered"] and tr_p["late_powered"] and tr_p["z_diff"] is not None
                            and (tr_p["early_z"] or 0.0) < 1.5 and (tr_p["late_z"] or 0.0) >= 2.5
                            and tr_p["z_diff"] >= 2.5
                        ):
                            p_cnt += 1
                perm_d_totals.append(p_cnt)

            # Dedicated landmark fragment reuse dossiers (hpat_47457fdc7b69 halves in WestEurasia; hpat_a23560e85d63 in Global)
            frag_dossiers: dict[str, Any] = {}
            for nd in nodes:
                if nd["node_id"] == "hpat_47457fdc7b69":
                    h1 = [col_to_local[nd["pat_cols"][i]] for i, ch in enumerate(nd["chroms"]) if ch in (7, 8, 13, 14, 15)]
                    h2 = [col_to_local[nd["pat_cols"][i]] for i, ch in enumerate(nd["chroms"]) if ch in (4, 5, 10, 11, 12, 18, 22)]
                    for tag, grp, drop_grp in (("hpat_47457fdc7b69_half5", h1, set(h2)), ("hpat_47457fdc7b69_half7", h2, set(h1))):
                        _, n_p, n_tot, n_fit, exs = _score_nodes_for_reuse(grp, {u: drop_grp for u in grp})
                        frag_dossiers[tag] = {
                            "n_parts": len(grp),
                            "parts_with_new_partner": f"{n_p}/{len(grp)}",
                            "total_new_partners": n_tot,
                            "fit_same_sign": f"{n_fit}/{n_tot}",
                            "top_examples": exs[:4],
                        }
                elif nd["node_id"] == "hpat_e7a7b55f1bc9":
                    sub4 = [col_to_local[nd["pat_cols"][i]] for i, ch in enumerate(nd["chroms"]) if ch in (5, 6, 7, 12)]
                    other12 = set(col_to_local[nd["pat_cols"][i]] for i, ch in enumerate(nd["chroms"]) if ch not in (5, 6, 7, 12))
                    _, n_p, n_tot, n_fit, exs = _score_nodes_for_reuse(sub4, {u: other12 for u in sub4})
                    frag_dossiers["hpat_a23560e85d63_in_e7a7b55f1bc9"] = {
                        "n_parts": len(sub4),
                        "parts_with_new_partner": f"{n_p}/{len(sub4)}",
                        "total_new_partners": n_tot,
                        "fit_same_sign": f"{n_fit}/{n_tot}",
                        "top_examples": exs[:4],
                    }

            m2c_summary[tname] = {
                "n_dissolving_constituents": len(diss_nodes),
                "n_stable_constituents": len(stab_nodes),
                "dissolving_with_branch_separated_new_partner": f"{d_parts_new}/{len(diss_nodes)}",
                "dissolving_total_new_partners": d_tot_new,
                "dissolving_new_partners_fit_pos": f"{d_tot_fit}/{d_tot_new}",
                "dissolving_perm_null_med_max": [round(float(np.median(perm_d_totals)), 1), int(max(perm_d_totals))] if perm_d_totals else None,
                "dissolving_perm_p": round((1 + sum(v >= d_tot_new for v in perm_d_totals)) / (len(perm_d_totals) + 1), 4) if perm_d_totals else None,
                "stable_with_new_partner": f"{s_parts_new}/{len(stab_nodes)}",
                "stable_total_new_partners": s_tot_new,
                "stable_new_partners_fit_pos": f"{s_tot_fit}/{s_tot_new}",
                "mw_max_z_diff_diss_vs_stab": mw,
                "landmark_fragment_dossiers": frag_dossiers,
                "top_examples": d_ex,
            }

        out[scope] = {
            "n_persistent_nodes_l6": len(nodes),
            "n_unique_constituents": len(used_cols),
            "tier2_continuous_units": geo["continuous_units"],
            "m2a_unique_pairs": m2a_pairs,
            "m2ab_within_parent": m2_parents,
            "m2c_partner_reuse": m2c_summary,
            "landmark_dossiers": dossiers,
        }
    return out


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    patterns = index_patterns(data.store)
    st = build_evolution_state(data, patterns, workers=args.workers)
    cis_ws = build_cis_workspace(data, patterns, workers=args.workers, compute_halves=False)
    m_wins = mapped_windows(patterns, data.positions, data.regions)
    cis_blocks = contiguous_cis_blocks(m_wins, block_size=4, max_gap_cm=2.5, max_span_cm=6.0)
    trans_info = load_persistent_trans_patterns(args.hierarchical_json, st, min_breadth=6)

    chrom_list = CHROMS if not args.chroms else tuple(int(x) for x in args.chroms.split(","))
    print(
        f"Loaded catalog & fitted models in {time.monotonic() - started:.1f}s "
        f"(chroms={len(chrom_list)}, cis4_blocks={sum(len(cis_blocks[c]) for c in chrom_list)})",
        flush=True,
    )

    m1_ctx = {
        "cis_ws": cis_ws,
        "cis_blocks": cis_blocks,
        "cov10_by_chrom": st.cov10_by_chrom,
        "perm_strata_by_chrom": st.perm_strata_by_chrom,
        "horizon_id": st.horizon_id,
        "region_id": st.region_id,
        "is_cat": st.is_cat,
        "is_held_all": st.is_held_all,
        "is_fit_only": st.is_fit_only,
        "n_horizon_perms": args.horizon_perms,
    }
    if args.workers <= 1:
        chrom_results = [_run_cis_chrom(c, m1_ctx) for c in chrom_list]
    else:
        mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(
            max_workers=min(args.workers, len(chrom_list)),
            mp_context=mp,
            initializer=_init_m1_worker,
            initargs=(m1_ctx,),
        ) as pool:
            chrom_results = list(pool.map(_run_cis_chrom, chrom_list))
    chrom_results.sort(key=lambda x: x["chrom"])
    m1_summary = _summarize_m1_cis(chrom_results, args.horizon_perms)
    print(f"Completed Module M1 (cis) after {time.monotonic() - started:.1f}s", flush=True)

    m2_summary = _run_m2_trans(st, trans_info, args.horizon_perms) if not args.cis_only else {}
    print(f"Completed Module M2 (trans) after {time.monotonic() - started:.1f}s", flush=True)

    output = {
        "pins": {
            **catalog_pins(),
            "design_sha256": sha256(DESIGN_FILE.read_bytes()).hexdigest(),
            "hierarchical_json_sha256": trans_info["hierarchical_sha256"],
        },
        "versions": data.versions,
        "config": {
            "chroms": list(chrom_list),
            "early_horizons": list(EARLY_H),
            "late_horizons": list(LATE_H),
            "horizon_perms": args.horizon_perms,
        },
        "module_m1_cis": m1_summary,
        "module_m2_trans": m2_summary,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8") as fh:
        fh.write(canonical_json(output) + "\n")
    print(f"Wrote {args.out} in {time.monotonic() - started:.1f}s", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--hierarchical-json", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--horizon-perms", type=int, default=19)
    ap.add_argument("--chroms", type=str, default="", help="Optional comma-separated chromosome subset for pilot")
    ap.add_argument("--cis-only", action="store_true")
    run(ap.parse_args())


if __name__ == "__main__":
    main()
