"""Weighted hypergraph morphology and higher-order (3-way) coupling across cis and trans scales."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import combinations
import json
import math
import multiprocessing
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models.correlations import correlation_stats
from pattern_atlas.models.hypergraph import (
    PHI_3,
    PHI_PAIR,
    STATES_3,
    clustered_sign_flip_test,
    fit_single_locus_marginal_logistic,
    fit_triple_loglinear,
    heldout_triple_score_test,
    posterior_to_llr,
    predict_single_locus_eta,
    score_triple_loglinear,
    weighted_hypergraph_morphology,
)
from pattern_atlas.models.modularity import (
    paired_bootstrap_asymmetry,
    partial_prediction_summary,
    spearman_corr,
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
    residualize_series_by_horizon,
    sample_size_matched_draws,
)
from pattern_atlas.research.evolution import EvolutionState, build_evolution_state
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns, mapped_windows

DESIGN_FILE = Path(__file__).with_name("HYPERGRAPH_DESIGN.md")
DESIGN_SHA256 = "860b35f556821c4a8af06fc1ca939c42017c71f65a816f744ded9233a4018c16"
EARLY_H = (0, 1)
LATE_H = (2, 3, 4)
ALL_H = (0, 1, 2, 3, 4)
TRIPLE_IDX_4 = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
MIN_JOINT_OBS_CAT = 80
MIN_EXP_CARRIERS_CAT = 8.0
MIN_JOINT_OBS_HELD = 40
WELL_COV_CF = 0.50


def _fit_per_horizon_eta(
    llr: np.ndarray,
    obs: np.ndarray,
    cov_mat: np.ndarray | None,
    horizon_id: np.ndarray,
    cat_mask: np.ndarray,
    eval_mask_a: np.ndarray,
    eval_mask_b: np.ndarray,
    *,
    weights_cat: np.ndarray | None = None,
    adjust_cov: bool = True,
    lam: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit 1-locus exact marginal-likelihood prior `eta` per horizon strictly on `cat_mask`."""
    n = len(llr)
    eta_cat = np.zeros(n, dtype=np.float64)
    eta_a = np.zeros(n, dtype=np.float64)
    eta_b = np.zeros(n, dtype=np.float64)

    # Pooled fallback intercept if a horizon has < 25 catalog observations
    pool_m = cat_mask & obs
    if int(pool_m.sum()) >= 5:
        wp = None if weights_cat is None else weights_cat[pool_m]
        fallback_b = fit_single_locus_marginal_logistic(llr[pool_m], None, wp, lam=lam)
        fallback_val = float(fallback_b[0])
    else:
        fallback_val = -3.0

    for h in range(N_HORIZONS):
        hm = horizon_id == h
        dm = cat_mask & hm & obs
        cm_all = cat_mask & hm
        ea_m = eval_mask_a & hm
        eb_m = eval_mask_b & hm
        if int(dm.sum()) < 25:
            eta_cat[cm_all] = fallback_val
            eta_a[ea_m] = fallback_val
            eta_b[eb_m] = fallback_val
            continue
        wd = None if weights_cat is None else weights_cat[dm]
        wp_sum = float(wd.sum()) if wd is not None else float(dm.sum())
        if wp_sum <= 1e-9:
            eta_cat[cm_all] = fallback_val
            eta_a[ea_m] = fallback_val
            eta_b[eb_m] = fallback_val
            continue
        use_cov = adjust_cov and cov_mat is not None
        x_d = cov_mat[dm] if use_cov else None
        beta = fit_single_locus_marginal_logistic(llr[dm], x_d, wd, lam=lam)
        if int(cm_all.sum()) > 0:
            eta_cat[cm_all] = predict_single_locus_eta(beta, cov_mat[cm_all] if use_cov else None, int(cm_all.sum()))
        if int(ea_m.sum()) > 0:
            eta_a[ea_m] = predict_single_locus_eta(beta, cov_mat[ea_m] if use_cov else None, int(ea_m.sum()))
        if int(eb_m.sum()) > 0:
            eta_b[eb_m] = predict_single_locus_eta(beta, cov_mat[eb_m] if use_cov else None, int(eb_m.sum()))
    return eta_cat, eta_a, eta_b


def _scatter_horizon_weights(
    n_all: int,
    horizon_id: np.ndarray,
    scope_mask: np.ndarray,
    role_mask: np.ndarray,
    weights_by_h: list[np.ndarray],
) -> np.ndarray:
    """Place per-horizon weights from `continuous_geo_weights` into a length-`n_all` vector."""
    out = np.zeros(n_all, dtype=np.float64)
    for h in range(N_HORIZONS):
        rows = np.where(scope_mask & role_mask & (horizon_id == h))[0]
        if len(rows) > 0:
            out[rows] = weights_by_h[h]
    return out


def _eval_one_triple_core(
    llrs: tuple[np.ndarray, np.ndarray, np.ndarray],
    obs_s: tuple[np.ndarray, np.ndarray, np.ndarray],
    ps: tuple[np.ndarray, np.ndarray, np.ndarray],
    cfs: tuple[np.ndarray, np.ndarray, np.ndarray],
    etas_cat: tuple[np.ndarray, np.ndarray, np.ndarray],
    etas_held: tuple[np.ndarray, np.ndarray, np.ndarray],
    etas_fit: tuple[np.ndarray, np.ndarray, np.ndarray],
    cat_mask: np.ndarray,
    held_mask: np.ndarray,
    fit_mask: np.ndarray,
    *,
    w_cat_all: np.ndarray | None = None,
    w_held_all: np.ndarray | None = None,
    w_fit_all: np.ndarray | None = None,
    compute_fit_score_test: bool = True,
    return_family_rows: bool = False,
) -> dict[str, Any] | None:
    """Run strict catalog-fit -> held-out/fit-only evaluation for one triple."""
    joint_obs = obs_s[0] & obs_s[1] & obs_s[2]
    cm = cat_mask & joint_obs
    if w_cat_all is not None:
        cm = cm & (w_cat_all > 0.0)
    n_cat = int(cm.sum())
    if n_cat < MIN_JOINT_OBS_CAT:
        return None
    exp_cars = [float(np.nansum(ps[k][cm])) for k in range(3)]
    if min(exp_cars) < MIN_EXP_CARRIERS_CAT:
        return None

    hm = held_mask & joint_obs
    fm = fit_mask & joint_obs
    if w_held_all is not None:
        hm = hm & (w_held_all > 0.0)
    if w_fit_all is not None:
        fm = fm & (w_fit_all > 0.0)
    n_held = int(hm.sum())
    n_fit = int(fm.sum())
    if n_held < MIN_JOINT_OBS_HELD:
        return None

    llr_c = np.column_stack([llrs[0][cm], llrs[1][cm], llrs[2][cm]])
    eta_c = np.column_stack([etas_cat[0][cm], etas_cat[1][cm], etas_cat[2][cm]])
    wc = None if w_cat_all is None else w_cat_all[cm]
    fit = fit_triple_loglinear(llr_c, eta_c, wc, lam=1.0)

    llr_h = np.column_stack([llrs[0][hm], llrs[1][hm], llrs[2][hm]])
    eta_h = np.column_stack([etas_held[0][hm], etas_held[1][hm], etas_held[2][hm]])
    wh = None if w_held_all is None else w_held_all[hm]
    sc_h = score_triple_loglinear(llr_h, eta_h, fit, wh, return_per_row=return_family_rows)
    ht_h = heldout_triple_score_test(llr_h, eta_h, wh, lam=1.0)

    # Well-covered sensitivity subset on heldout_all
    well_cf = (cfs[0] >= WELL_COV_CF) & (cfs[1] >= WELL_COV_CF) & (cfs[2] >= WELL_COV_CF)
    hm_w = hm & well_cf
    if int(hm_w.sum()) >= 20:
        sc_hw = score_triple_loglinear(
            np.column_stack([llrs[0][hm_w], llrs[1][hm_w], llrs[2][hm_w]]),
            np.column_stack([etas_held[0][hm_w], etas_held[1][hm_w], etas_held[2][hm_w]]),
            fit,
            None if w_held_all is None else w_held_all[hm_w],
        )
        dll_tri_hw = float(sc_hw["delta_ll_tri"])
        dll_pair_hw = float(sc_hw["delta_ll_pair"])
    else:
        dll_tri_hw = None
        dll_pair_hw = None

    # Strict fit_only replication
    if n_fit >= 20:
        llr_f = np.column_stack([llrs[0][fm], llrs[1][fm], llrs[2][fm]])
        eta_f = np.column_stack([etas_fit[0][fm], etas_fit[1][fm], etas_fit[2][fm]])
        wf = None if w_fit_all is None else w_fit_all[fm]
        sc_f = score_triple_loglinear(llr_f, eta_f, fit, wf, return_per_row=return_family_rows)
        ht_f = heldout_triple_score_test(llr_f, eta_f, wf, lam=1.0) if compute_fit_score_test else {"z_k": None, "k_held": None, "j_held": [None, None, None]}
        fm_w = fm & well_cf
        if int(fm_w.sum()) >= 15:
            sc_fw = score_triple_loglinear(
                np.column_stack([llrs[0][fm_w], llrs[1][fm_w], llrs[2][fm_w]]),
                np.column_stack([etas_fit[0][fm_w], etas_fit[1][fm_w], etas_fit[2][fm_w]]),
                fit,
                None if w_fit_all is None else w_fit_all[fm_w],
            )
            dll_tri_fw = float(sc_fw["delta_ll_tri"])
        else:
            dll_tri_fw = None
    else:
        sc_f = {"delta_ll_pair": 0.0, "delta_ll_tri": 0.0, "w_sum": 0.0, "per_row_delta_tri": np.empty(0)}
        ht_f = {"z_k": None, "k_held": None, "j_held": [None, None, None]}
        dll_tri_fw = None

    p_means = [float(np.nanmean(ps[k][cm])) for k in range(3)]
    out: dict[str, Any] = {
        "n_cat": n_cat,
        "n_held": n_held,
        "n_fit": n_fit,
        "min_p_cat": min(p_means),
        "max_p_cat": max(p_means),
        "j_cat": [float(v) for v in fit["j_pair"]],
        "k_cat": float(fit["k_tri"]),
        "converged": bool(fit["converged"]),
        "delta_ll_pair_held": float(sc_h["delta_ll_pair"]),
        "delta_ll_tri_held": float(sc_h["delta_ll_tri"]),
        "delta_ll_pair_fit": float(sc_f["delta_ll_pair"]),
        "delta_ll_tri_fit": float(sc_f["delta_ll_tri"]),
        "delta_ll_pair_wellcov_held": dll_pair_hw,
        "delta_ll_tri_wellcov_held": dll_tri_hw,
        "delta_ll_tri_wellcov_fit": dll_tri_fw,
        "k_held": ht_h["k_held"],
        "z_k_held": ht_h["z_k"],
        "j_held": ht_h["j_held"],
        "k_fit": ht_f["k_held"],
        "z_k_fit": ht_f["z_k"],
    }
    if return_family_rows:
        out["held_idx"] = np.where(hm)[0]
        out["held_d"] = sc_h["per_row_delta_tri"] * (1.0 if wh is None else wh)
        out["fit_idx"] = np.where(fm)[0] if n_fit >= 20 else np.empty(0, dtype=np.int64)
        out["fit_d"] = sc_f["per_row_delta_tri"] * (1.0 if (n_fit < 20 or w_fit_all is None) else w_fit_all[fm]) if n_fit >= 20 else np.empty(0, dtype=np.float64)
    return out


# ---------------------------------------------------------------------------
# Module H1: cis linked hypergraphs (worker per chromosome)
# ---------------------------------------------------------------------------

_H1_CTX: dict[str, Any] | None = None


def _init_h1_worker(ctx: dict[str, Any]) -> None:
    global _H1_CTX
    _H1_CTX = ctx


def _block_zeta_matrix(
    res_mat: np.ndarray,
    obs_mat: np.ndarray,
    rows: np.ndarray,
) -> np.ndarray:
    """Compute 4x4 Fisher-z correlation matrix on `rows` for a 4-window cis block."""
    m = res_mat.shape[1]
    zmat = np.full((m, m), np.nan, dtype=np.float64)
    r_sub = res_mat[rows]
    o_sub = obs_mat[rows]
    for i in range(m):
        for j in range(i + 1, m):
            valid = o_sub[:, i] & o_sub[:, j]
            cs = correlation_stats(r_sub[:, i], r_sub[:, j], valid, min_n=12)
            if cs is not None:
                zmat[i, j] = zmat[j, i] = cs.zeta
    return zmat


def _run_h1_chrom(chrom: int, ctx: dict[str, Any] | None = None) -> dict[str, Any]:
    if ctx is None:
        ctx = _H1_CTX
    assert ctx is not None

    cis_c = ctx["cis_ws"][chrom]
    blocks_c = ctx["cis_blocks"][chrom]
    lcs_c = [lc for lc in ctx["lc_by_chrom"][chrom] if len(lc["parts"]) == 3]
    cov10_c = ctx["cov10_by_chrom"][chrom]
    horizon_id = ctx["horizon_id"]
    region_id = ctx["region_id"]
    is_cat = ctx["is_cat"]
    is_held_all = ctx["is_held_all"]
    is_fit_only = ctx["is_fit_only"]
    parity_by_scope = ctx["parity_by_scope"]
    n_hperms = int(ctx["n_hperms"])
    fitted = cis_c["fitted_by_vid"]

    # Collect every vertex needed for 4-window blocks or 3-part local combinations
    needed_vids: set[str] = set()
    for blk in blocks_c:
        for w in blk["windows"]:
            needed_vids.add(w["vids"][0])
    for lc in lcs_c:
        if all(v in fitted for v in lc["parts"]):
            needed_vids.update(lc["parts"])
    needed_sorted = sorted(v for v in needed_vids if v in fitted)

    llrs = {vid: posterior_to_llr(fitted[vid]["p"], fitted[vid]["obs"], fitted[vid]["pi_prior"]) for vid in needed_sorted}
    out_scope: dict[str, Any] = {}

    for scope in ("WestEurasia", "Global"):
        scope_mask = np.ones(len(horizon_id), dtype=bool) if scope == "Global" else (region_id == 0)
        cat_m = scope_mask & is_cat
        held_m = scope_mask & is_held_all
        fit_m = scope_mask & is_fit_only
        early_m = np.isin(horizon_id, EARLY_H)
        late_m = np.isin(horizon_id, LATE_H)

        eta_cat: dict[str, np.ndarray] = {}
        eta_held: dict[str, np.ndarray] = {}
        eta_fit: dict[str, np.ndarray] = {}
        res_held: dict[str, np.ndarray] = {}
        res_fit: dict[str, np.ndarray] = {}

        for vid in needed_sorted:
            rec = fitted[vid]
            ec, eh, ef = _fit_per_horizon_eta(
                llrs[vid], rec["obs"], cov10_c, horizon_id, cat_m, held_m, fit_m, adjust_cov=True, lam=1.0,
            )
            eta_cat[vid], eta_held[vid], eta_fit[vid] = ec, eh, ef
            _, rh = residualize_series_by_horizon(
                rec["p"], rec["obs"], rec["cf"], cov10_c, horizon_id, cat_m, held_m, adjust_pc10=True,
            )
            _, rf = residualize_series_by_horizon(
                rec["p"], rec["obs"], rec["cf"], cov10_c, horizon_id, cat_m, fit_m, adjust_pc10=True,
            )
            res_held[vid], res_fit[vid] = rh, rf

        # Per-family held-out delta_LL_tri accumulators for independent-family tests
        fam_held_d = np.zeros(len(horizon_id), dtype=np.float64)
        fam_fit_d = np.zeros(len(horizon_id), dtype=np.float64)

        # H1a & H1b over 4-window contiguous blocks
        h1a_rows: list[dict[str, Any]] = []
        h1b_rows: list[dict[str, Any]] = []
        n_total_triples = 0
        n_h1a_inelig = 0
        n_h1b_inelig = 0

        for blk in blocks_c:
            vids4 = [w["vids"][0] for w in blk["windows"]]
            if not all(v in eta_cat for v in vids4):
                n_total_triples += 4
                n_h1a_inelig += 4
                n_h1b_inelig += 4
                continue
            for t_idx, (i0, i1, i2) in enumerate(TRIPLE_IDX_4):
                n_total_triples += 1
                tv = (vids4[i0], vids4[i1], vids4[i2])
                recs = (fitted[tv[0]], fitted[tv[1]], fitted[tv[2]])
                span_cm = round(float(recs[2]["end_cm"] - recs[0]["start_cm"]), 4)
                max_gap = round(
                    max(0.0, float(recs[1]["start_cm"] - recs[0]["end_cm"]), float(recs[2]["start_cm"] - recs[1]["end_cm"])),
                    4,
                )
                l3 = (llrs[tv[0]], llrs[tv[1]], llrs[tv[2]])
                o3 = (recs[0]["obs"], recs[1]["obs"], recs[2]["obs"])
                p3 = (recs[0]["p"], recs[1]["p"], recs[2]["p"])
                cf3 = (recs[0]["cf"], recs[1]["cf"], recs[2]["cf"])
                ec3 = (eta_cat[tv[0]], eta_cat[tv[1]], eta_cat[tv[2]])
                eh3 = (eta_held[tv[0]], eta_held[tv[1]], eta_held[tv[2]])
                ef3 = (eta_fit[tv[0]], eta_fit[tv[1]], eta_fit[tv[2]])

                # H1a: pooled H0..H4
                r_all = _eval_one_triple_core(
                    l3, o3, p3, cf3, ec3, eh3, ef3, cat_m, held_m, fit_m,
                    compute_fit_score_test=True, return_family_rows=True,
                )
                if r_all is None:
                    n_h1a_inelig += 1
                else:
                    fam_held_d[r_all.pop("held_idx")] += r_all.pop("held_d")
                    fam_fit_d[r_all.pop("fit_idx")] += r_all.pop("fit_d")
                    r_all.update({
                        "block_id": blk["block_id"],
                        "chrom": chrom,
                        "triple_idx": t_idx,
                        "vids": list(tv),
                        "span_cm": span_cm,
                        "max_gap_cm": max_gap,
                    })
                    h1a_rows.append(r_all)

                # H1b: Early catalog (H0-H1) -> Late heldout (H2-H4)
                r_e2l = _eval_one_triple_core(
                    l3, o3, p3, cf3, ec3, eh3, ef3,
                    cat_m & early_m, held_m & late_m, fit_m & late_m,
                    compute_fit_score_test=True, return_family_rows=False,
                )
                if r_e2l is None:
                    n_h1b_inelig += 1
                else:
                    # Also compute early held-out J for delta_mean_J outcome
                    hm_e = held_m & early_m & o3[0] & o3[1] & o3[2]
                    if int(hm_e.sum()) >= 20:
                        ht_eh = heldout_triple_score_test(
                            np.column_stack([l3[0][hm_e], l3[1][hm_e], l3[2][hm_e]]),
                            np.column_stack([eh3[0][hm_e], eh3[1][hm_e], eh3[2][hm_e]]),
                            lam=1.0,
                        )
                        j_eh = ht_eh["j_held"]
                    else:
                        j_eh = [None, None, None]
                    r_e2l.update({
                        "block_id": blk["block_id"],
                        "chrom": chrom,
                        "triple_idx": t_idx,
                        "span_cm": span_cm,
                        "max_gap_cm": max_gap,
                        "j_early_held": j_eh,
                    })
                    h1b_rows.append(r_e2l)

        # Dedicated census of 3-part local_combination chains on this chrom
        lc3_rows: list[dict[str, Any]] = []
        for lc in lcs_c:
            parts = lc["parts"]
            if not all(v in eta_cat for v in parts):
                continue
            recs = (fitted[parts[0]], fitted[parts[1]], fitted[parts[2]])
            r_lc = _eval_one_triple_core(
                (llrs[parts[0]], llrs[parts[1]], llrs[parts[2]]),
                (recs[0]["obs"], recs[1]["obs"], recs[2]["obs"]),
                (recs[0]["p"], recs[1]["p"], recs[2]["p"]),
                (recs[0]["cf"], recs[1]["cf"], recs[2]["cf"]),
                (eta_cat[parts[0]], eta_cat[parts[1]], eta_cat[parts[2]]),
                (eta_held[parts[0]], eta_held[parts[1]], eta_held[parts[2]]),
                (eta_fit[parts[0]], eta_fit[parts[1]], eta_fit[parts[2]]),
                cat_m, held_m, fit_m, compute_fit_score_test=True, return_family_rows=False,
            )
            if r_lc is not None:
                r_lc.update({
                    "lc_vid": lc["vid"],
                    "chrom": chrom,
                    "parts": list(parts),
                    "span_cm": round(float(recs[2]["end_cm"] - recs[0]["start_cm"]), 4),
                })
                lc3_rows.append(r_lc)

        # H1c: Sample-size & geography matched parity morphology on 4-window blocks
        # Observed: 20 parity draws on heldout_all + 20 on fit_only; 19 horizon permutations on heldout_all
        pinfo = parity_by_scope[scope]
        draws_h = pinfo["draws_held"]
        draws_f = pinfo["draws_fit"]
        perm_draws_h = pinfo["perm_draws_held"]  # list of length n_hperms, each (e_rows, l_rows)

        h1c_block_rows: list[dict[str, Any]] = []
        for blk in blocks_c:
            vids4 = [w["vids"][0] for w in blk["windows"]]
            if not all(v in res_held for v in vids4):
                continue
            rmat_h = np.column_stack([res_held[v] for v in vids4])
            rmat_f = np.column_stack([res_fit[v] for v in vids4])
            omat = np.column_stack([fitted[v]["obs"] for v in vids4])
            lmat = np.column_stack([llrs[v] for v in vids4])
            emat_h = np.column_stack([eta_held[v] for v in vids4])
            emat_f = np.column_stack([eta_fit[v] for v in vids4])

            def _eval_block_parity_pair(
                rm: np.ndarray, em: np.ndarray, pair_draws: list[tuple[np.ndarray, np.ndarray]], k_draws: int,
            ) -> tuple[dict[str, float], dict[str, float]] | None:
                e_m: dict[str, list[float]] = defaultdict(list)
                l_m: dict[str, list[float]] = defaultdict(list)
                for di, (er, lr) in enumerate(pair_draws):
                    ze = _block_zeta_matrix(rm, omat, er)
                    zl = _block_zeta_matrix(rm, omat, lr)
                    if not (np.all(np.isfinite(ze[np.triu_indices(4, 1)])) and np.all(np.isfinite(zl[np.triu_indices(4, 1)]))):
                        continue
                    ke_vals = None
                    kl_vals = None
                    if di < k_draws:
                        ke_list: list[float] = []
                        kl_list: list[float] = []
                        for i0, i1, i2 in TRIPLE_IDX_4:
                            ok_e = er[omat[er, i0] & omat[er, i1] & omat[er, i2]]
                            ok_l = lr[omat[lr, i0] & omat[lr, i1] & omat[lr, i2]]
                            if len(ok_e) >= 40 and len(ok_l) >= 40:
                                te = heldout_triple_score_test(lmat[ok_e][:, [i0, i1, i2]], em[ok_e][:, [i0, i1, i2]], lam=1.0)
                                tl = heldout_triple_score_test(lmat[ok_l][:, [i0, i1, i2]], em[ok_l][:, [i0, i1, i2]], lam=1.0)
                                if te["k_held"] is not None and tl["k_held"] is not None:
                                    ke_list.append(float(te["k_held"]))
                                    kl_list.append(float(tl["k_held"]))
                        if ke_list:
                            ke_vals = np.array(ke_list, dtype=np.float64)
                            kl_vals = np.array(kl_list, dtype=np.float64)
                    me = weighted_hypergraph_morphology(ze, is_zeta=True, k_values=ke_vals)
                    ml = weighted_hypergraph_morphology(zl, is_zeta=True, k_values=kl_vals)
                    for key in ("cohesion", "modularity_q", "centralization", "effective_rank"):
                        e_m[key].append(float(me[key]))
                        l_m[key].append(float(ml[key]))
                    if ke_vals is not None and me["synergy_k_pos"] is not None and ml["synergy_k_pos"] is not None:
                        for key in ("synergy_k_pos", "hollow_k_neg", "abs_k_mean", "mean_k"):
                            e_m[key].append(float(me[key]))
                            l_m[key].append(float(ml[key]))
                if len(e_m["cohesion"]) < max(1, len(pair_draws) // 2):
                    return None
                return (
                    {k: float(np.mean(v)) for k, v in e_m.items()},
                    {k: float(np.mean(v)) for k, v in l_m.items()},
                )

            obs_h = _eval_block_parity_pair(rmat_h, emat_h, draws_h, k_draws=5)
            if obs_h is None:
                continue
            obs_f = _eval_block_parity_pair(rmat_f, emat_f, draws_f, k_draws=3)
            # Horizon permutations (1 parity draw per permutation, exact same geometry)
            perm_deltas: list[dict[str, float]] = []
            for pi in range(n_hperms):
                pr = _eval_block_parity_pair(rmat_h, emat_h, [perm_draws_h[pi]], k_draws=1)
                if pr is None:
                    perm_deltas.append({})
                else:
                    pe, pl = pr
                    perm_deltas.append({k: pl[k] - pe[k] for k in pe if k in pl})
            h1c_block_rows.append({
                "block_id": blk["block_id"],
                "chrom": chrom,
                "early_held": obs_h[0],
                "late_held": obs_h[1],
                "early_fit": None if obs_f is None else obs_f[0],
                "late_fit": None if obs_f is None else obs_f[1],
                "perm_deltas": perm_deltas,
            })

        out_scope[scope] = {
            "n_blocks": len(blocks_c),
            "n_total_triples": n_total_triples,
            "n_h1a_inelig": n_h1a_inelig,
            "n_h1b_inelig": n_h1b_inelig,
            "h1a_rows": h1a_rows,
            "h1b_rows": h1b_rows,
            "lc3_rows": lc3_rows,
            "h1c_block_rows": h1c_block_rows,
            "fam_held_d": fam_held_d,
            "fam_fit_d": fam_fit_d,
        }
    return {"chrom": chrom, "scopes": out_scope}


# ---------------------------------------------------------------------------
# Module H2b: trans unique within-pattern triples (parallel chunk worker)
# ---------------------------------------------------------------------------

_H2B_CTX: dict[str, Any] | None = None


def _init_h2b_worker(ctx: dict[str, Any]) -> None:
    global _H2B_CTX
    _H2B_CTX = ctx


def _run_h2b_chunk(chunk: list[tuple[int, int, int]], ctx: dict[str, Any] | None = None) -> dict[str, Any]:
    if ctx is None:
        ctx = _H2B_CTX
    assert ctx is not None

    llrs = ctx["llrs"]
    obs_m = ctx["obs_m"]
    p_m = ctx["p_m"]
    cf_m = ctx["cf_m"]
    eta_cat = ctx["eta_cat"]
    eta_held = ctx["eta_held"]
    eta_fit = ctx["eta_fit"]
    cat_mask = ctx["cat_mask"]
    held_mask = ctx["held_mask"]
    fit_mask = ctx["fit_mask"]
    w_cat = ctx["w_cat"]
    w_held = ctx["w_held"]
    w_fit = ctx["w_fit"]
    compute_fit_st = bool(ctx["compute_fit_st"])

    n_all = len(cat_mask)
    fam_held_d = np.zeros(n_all, dtype=np.float64)
    fam_fit_d = np.zeros(n_all, dtype=np.float64)
    rows: list[dict[str, Any]] = []
    n_inelig = 0

    for u, v, w in chunk:
        res = _eval_one_triple_core(
            (llrs[u], llrs[v], llrs[w]),
            (obs_m[:, u], obs_m[:, v], obs_m[:, w]),
            (p_m[:, u], p_m[:, v], p_m[:, w]),
            (cf_m[:, u], cf_m[:, v], cf_m[:, w]),
            (eta_cat[u], eta_cat[v], eta_cat[w]),
            (eta_held[u], eta_held[v], eta_held[w]),
            (eta_fit[u], eta_fit[v], eta_fit[w]),
            cat_mask, held_mask, fit_mask,
            w_cat_all=w_cat, w_held_all=w_held, w_fit_all=w_fit,
            compute_fit_score_test=compute_fit_st,
            return_family_rows=True,
        )
        if res is None:
            n_inelig += 1
            continue
        fam_held_d[res.pop("held_idx")] += res.pop("held_d")
        fam_fit_d[res.pop("fit_idx")] += res.pop("fit_d")
        res["triple"] = (u, v, w)
        rows.append(res)

    return {
        "n_inelig": n_inelig,
        "rows": rows,
        "fam_held_d": fam_held_d,
        "fam_fit_d": fam_fit_d,
    }


def _summarize_h1a_or_h2b_triples(
    rows: list[dict[str, Any]],
    fam_held_d: np.ndarray,
    fam_fit_d: np.ndarray,
    held_active_mask: np.ndarray,
    fit_active_mask: np.ndarray,
    *,
    cluster_key: str | None,
    seed_prefix: str,
) -> dict[str, Any]:
    """Aggregate triple-level predictive gains, HO_share, sign concordance, and family/block tests."""
    n_elig = len(rows)
    if n_elig == 0:
        return {"n_eligible": 0}

    dll_p_h = np.array([r["delta_ll_pair_held"] for r in rows], dtype=np.float64)
    dll_t_h = np.array([r["delta_ll_tri_held"] for r in rows], dtype=np.float64)
    dll_p_f = np.array([r["delta_ll_pair_fit"] for r in rows], dtype=np.float64)
    dll_t_f = np.array([r["delta_ll_tri_fit"] for r in rows], dtype=np.float64)
    k_cat = np.array([r["k_cat"] for r in rows], dtype=np.float64)
    k_held = np.array([np.nan if r["k_held"] is None else r["k_held"] for r in rows], dtype=np.float64)
    z_held = np.array([np.nan if r["z_k_held"] is None else r["z_k_held"] for r in rows], dtype=np.float64)
    cl_ids = np.array([r[cluster_key] for r in rows]) if cluster_key is not None else None

    tot_p_h, tot_t_h = float(dll_p_h.sum()), float(dll_t_h.sum())
    tot_p_f, tot_t_f = float(dll_p_f.sum()), float(dll_t_f.sum())
    ho_h = float(tot_t_h / (tot_p_h + tot_t_h)) if (tot_p_h + tot_t_h) > 1e-9 else None
    ho_f = float(tot_t_f / (tot_p_f + tot_t_f)) if (tot_p_f + tot_t_f) > 1e-9 else None

    # Well-covered sensitivity subset
    hw_vals = np.array([r["delta_ll_tri_wellcov_held"] for r in rows if r["delta_ll_tri_wellcov_held"] is not None], dtype=np.float64)
    hw_p_vals = np.array([r["delta_ll_pair_wellcov_held"] for r in rows if r["delta_ll_pair_wellcov_held"] is not None], dtype=np.float64)
    hw_cl = np.array([r[cluster_key] for r in rows if r["delta_ll_tri_wellcov_held"] is not None]) if cluster_key is not None else None
    fw_vals = np.array([r["delta_ll_tri_wellcov_fit"] for r in rows if r["delta_ll_tri_wellcov_fit"] is not None], dtype=np.float64)
    fw_cl = np.array([r[cluster_key] for r in rows if r["delta_ll_tri_wellcov_fit"] is not None]) if cluster_key is not None else None

    # Sign concordance and K_cat vs K_held correlation
    valid_k = np.isfinite(k_cat) & np.isfinite(k_held) & (np.abs(k_cat) > 1e-9) & (np.abs(k_held) > 1e-9)
    n_vk = int(valid_k.sum())
    sign_prod = np.sign(k_cat[valid_k] * k_held[valid_k])
    n_sign_match = int(np.sum(sign_prod > 0))
    sign_test = clustered_sign_flip_test(
        sign_prod,
        cl_ids[valid_k] if cl_ids is not None else None,
        n_perm=999,
        seed_token=f"{seed_prefix}|sign",
    )
    rho_k = spearman_corr(k_cat[valid_k], k_held[valid_k])

    # Decompose by synergistic (K_cat > 0) vs exclusive/hollow-triangle (K_cat < 0)
    by_sign: dict[str, Any] = {}
    for label, mask in (("synergistic_k_pos", k_cat > 0.0), ("hollow_k_neg", k_cat < 0.0)):
        idx = np.where(mask)[0]
        if len(idx) == 0:
            by_sign[label] = {"n": 0}
            continue
        vk = valid_k[idx]
        sm = int(np.sum((k_cat[idx][vk] * k_held[idx][vk]) > 0)) if int(vk.sum()) > 0 else 0
        zh = z_held[idx]
        zh = zh[np.isfinite(zh)]
        by_sign[label] = {
            "n": int(len(idx)),
            "delta_ll_tri_held_total": round(float(dll_t_h[idx].sum()), 3),
            "delta_ll_tri_fit_total": round(float(dll_t_f[idx].sum()), 3),
            "frac_positive_held": round(float(np.mean(dll_t_h[idx] > 0.0)), 4),
            "sign_match": f"{sm}/{int(vk.sum())}",
            "sign_match_rate": round(sm / max(int(vk.sum()), 1), 4),
            "mean_k_cat": round(float(np.mean(k_cat[idx])), 4),
            "mean_k_held": round(float(np.nanmean(k_held[idx])), 4),
            "mean_z_k_held": round(float(np.mean(zh)), 4) if len(zh) > 0 else None,
        }

    # Independent held-out nuclear-family sign-flip test (immune to triple overlap!)
    fam_h_test = clustered_sign_flip_test(
        fam_held_d[held_active_mask], None, n_perm=999, seed_token=f"{seed_prefix}|fam_h",
    )
    fam_f_test = clustered_sign_flip_test(
        fam_fit_d[fit_active_mask], None, n_perm=999, seed_token=f"{seed_prefix}|fam_f",
    )

    # Individual replicated triples count
    n_rep = sum(
        1 for r in rows
        if r["delta_ll_tri_held"] > 0.0
        and r["delta_ll_tri_fit"] > 0.0
        and r["k_held"] is not None
        and r["z_k_held"] is not None
        and (r["k_cat"] * r["k_held"] > 0.0)
        and abs(r["z_k_held"]) >= 2.5
    )
    n_rep_pos = sum(
        1 for r in rows
        if r["delta_ll_tri_held"] > 0.0
        and r["delta_ll_tri_fit"] > 0.0
        and r["k_held"] is not None
        and r["z_k_held"] is not None
        and r["k_cat"] > 0.0
        and r["k_held"] > 0.0
        and r["z_k_held"] >= 2.5
    )
    n_rep_neg = sum(
        1 for r in rows
        if r["delta_ll_tri_held"] > 0.0
        and r["delta_ll_tri_fit"] > 0.0
        and r["k_held"] is not None
        and r["z_k_held"] is not None
        and r["k_cat"] < 0.0
        and r["k_held"] < 0.0
        and r["z_k_held"] <= -2.5
    )

    out: dict[str, Any] = {
        "n_eligible": n_elig,
        "n_converged": int(sum(1 for r in rows if r["converged"])),
        "total_delta_ll_pair_held": round(tot_p_h, 3),
        "total_delta_ll_tri_held": round(tot_t_h, 3),
        "ho_share_held": None if ho_h is None else round(ho_h, 5),
        "total_delta_ll_pair_fit": round(tot_p_f, 3),
        "total_delta_ll_tri_fit": round(tot_t_f, 3),
        "ho_share_fit": None if ho_f is None else round(ho_f, 5),
        "frac_triples_delta_ll_pos_held": round(float(np.mean(dll_t_h > 0.0)), 4),
        "frac_triples_delta_ll_pos_fit": round(float(np.mean(dll_t_f > 0.0)), 4),
        "sign_concordance": f"{n_sign_match}/{n_vk}",
        "sign_concordance_rate": round(n_sign_match / max(n_vk, 1), 4),
        "sign_concordance_p": sign_test["p_one_sided_pos"],
        "spearman_k_cat_vs_held": None if rho_k is None else round(rho_k, 4),
        "replicated_triples_z25": {
            "total": n_rep,
            "synergistic_pos": n_rep_pos,
            "hollow_neg": n_rep_neg,
        },
        "by_sign": by_sign,
        "family_test_held": {
            "n_families": fam_h_test["n_items"],
            "total": round(fam_h_test["total"], 3),
            "p_one_sided_pos": fam_h_test["p_one_sided_pos"],
            "p_two_sided": fam_h_test["p_two_sided"],
            "ci95": [round(fam_h_test["ci95_low"], 3), round(fam_h_test["ci95_high"], 3)],
        },
        "family_test_fit": {
            "n_families": fam_f_test["n_items"],
            "total": round(fam_f_test["total"], 3),
            "p_one_sided_pos": fam_f_test["p_one_sided_pos"],
            "p_two_sided": fam_f_test["p_two_sided"],
            "ci95": [round(fam_f_test["ci95_low"], 3), round(fam_f_test["ci95_high"], 3)],
        },
        "wellcov_sensitivity": {
            "n_held": int(len(hw_vals)),
            "total_delta_ll_pair_held": round(float(hw_p_vals.sum()), 3),
            "total_delta_ll_tri_held": round(float(hw_vals.sum()), 3),
            "ho_share_held": round(float(hw_vals.sum() / (hw_p_vals.sum() + hw_vals.sum())), 5)
            if float(hw_p_vals.sum() + hw_vals.sum()) > 1e-9 else None,
            "n_fit": int(len(fw_vals)),
            "total_delta_ll_tri_fit": round(float(fw_vals.sum()), 3),
        },
    }
    if cluster_key is not None:
        bt_h = clustered_sign_flip_test(dll_t_h, cl_ids, n_perm=999, seed_token=f"{seed_prefix}|blk_h")
        bt_f = clustered_sign_flip_test(dll_t_f, cl_ids, n_perm=999, seed_token=f"{seed_prefix}|blk_f")
        bt_hw = clustered_sign_flip_test(hw_vals, hw_cl, n_perm=999, seed_token=f"{seed_prefix}|blk_hw")
        bt_fw = clustered_sign_flip_test(fw_vals, fw_cl, n_perm=999, seed_token=f"{seed_prefix}|blk_fw")
        out["block_test_held"] = {
            "n_blocks": bt_h["n_clusters"],
            "total": round(bt_h["total"], 3),
            "p_one_sided_pos": bt_h["p_one_sided_pos"],
            "ci95": [round(bt_h["ci95_low"], 3), round(bt_h["ci95_high"], 3)],
        }
        out["block_test_fit"] = {
            "n_blocks": bt_f["n_clusters"],
            "total": round(bt_f["total"], 3),
            "p_one_sided_pos": bt_f["p_one_sided_pos"],
            "ci95": [round(bt_f["ci95_low"], 3), round(bt_f["ci95_high"], 3)],
        }
        out["wellcov_sensitivity"]["block_p_held"] = bt_hw["p_one_sided_pos"]
        out["wellcov_sensitivity"]["block_p_fit"] = bt_fw["p_one_sided_pos"]
    return out


def _summarize_morphology_shift(
    block_rows: list[dict[str, Any]],
    metrics: tuple[str, ...],
    n_hperms: int,
    seed_prefix: str,
) -> dict[str, Any]:
    """Summarize early vs late morphology under parity draws + horizon permutation calibration."""
    out: dict[str, Any] = {"n_units": len(block_rows), "metrics": {}}
    for key in metrics:
        eh = [r["early_held"][key] for r in block_rows if key in r["early_held"] and key in r["late_held"]]
        lh = [r["late_held"][key] for r in block_rows if key in r["early_held"] and key in r["late_held"]]
        ef = [
            r["early_fit"][key] for r in block_rows
            if r["early_fit"] is not None and r["late_fit"] is not None and key in r["early_fit"] and key in r["late_fit"]
        ]
        lf = [
            r["late_fit"][key] for r in block_rows
            if r["early_fit"] is not None and r["late_fit"] is not None and key in r["early_fit"] and key in r["late_fit"]
        ]
        if len(eh) < 5:
            out["metrics"][key] = {"n": len(eh)}
            continue
        eh_a, lh_a = np.array(eh, dtype=np.float64), np.array(lh, dtype=np.float64)
        obs_delta = float(np.mean(lh_a - eh_a))
        paired_h = paired_bootstrap_asymmetry(
            lh_a, eh_a, n_boot=999, n_perm=999, seed=deterministic_seed(f"{seed_prefix}|{key}|h"),
        )
        paired_f = (
            paired_bootstrap_asymmetry(
                np.array(lf, dtype=np.float64), np.array(ef, dtype=np.float64),
                n_boot=999, n_perm=999, seed=deterministic_seed(f"{seed_prefix}|{key}|f"),
            )
            if len(ef) >= 5 else None
        )
        p_deltas = []
        for pi in range(n_hperms):
            vals = [r["perm_deltas"][pi][key] for r in block_rows if pi < len(r["perm_deltas"]) and key in r["perm_deltas"][pi]]
            if vals:
                p_deltas.append(float(np.mean(vals)))
        if p_deltas:
            pa = np.array(p_deltas, dtype=np.float64)
            p_two = float((int(np.sum(np.abs(pa) >= abs(obs_delta) - 1e-12)) + 1) / (len(pa) + 1))
            perm_info = {
                "n_perms": len(p_deltas),
                "null_range": [round(float(pa.min()), 5), round(float(pa.max()), 5)],
                "null_median": round(float(np.median(pa)), 5),
                "hperm_p_two_sided": round(p_two, 4),
            }
        else:
            perm_info = None
        out["metrics"][key] = {
            "n_held": len(eh),
            "early_mean_held": round(float(eh_a.mean()), 5),
            "late_mean_held": round(float(lh_a.mean()), 5),
            "delta_late_minus_early_held": round(obs_delta, 5),
            "paired_test_held": paired_h,
            "n_fit": len(ef),
            "early_mean_fit": round(float(np.mean(ef)), 5) if ef else None,
            "late_mean_fit": round(float(np.mean(lf)), 5) if lf else None,
            "delta_late_minus_early_fit": round(float(np.mean(np.array(lf) - np.array(ef))), 5) if ef else None,
            "paired_test_fit": paired_f,
            "horizon_perm": perm_info,
        }
    return out


def _compute_parity_draws_for_units(
    horizon_id: np.ndarray,
    unit_id: np.ndarray,
    in_cont_mask: np.ndarray,
    role_mask: np.ndarray,
    n_draws: int,
    seed_token: str,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Exact country/panel sample-size parity draws between Early (H0-H1) and Late (H2-H4)."""
    return sample_size_matched_draws(
        horizon_id, unit_id, role_mask & in_cont_mask,
        early_h=EARLY_H, late_h=LATE_H, n_draws=n_draws, seed_token=seed_token,
    )


def _compute_triple_country_excess(
    llr_3: np.ndarray,
    eta_3: np.ndarray,
    fit: dict[str, Any],
    labels: list[str],
    rows_idx: np.ndarray,
    weights: np.ndarray | None = None,
    top_k: int = 6,
) -> list[dict[str, Any]]:
    """Aggregate per-country/panel 3-way joint-carriage excess P(111|M_tri) - P(111|M_pair)."""
    eta_log = eta_3 @ STATES_3.T
    lik_log = llr_3 @ STATES_3.T

    def _p111(phi_sub: np.ndarray, th: np.ndarray) -> np.ndarray:
        u = eta_log + (phi_sub @ th)[None, :] + lik_log
        u -= np.max(u, axis=1, keepdims=True)
        e = np.exp(u)
        return e[:, 7] / np.sum(e, axis=1)

    p111_tri = _p111(PHI_3, fit["theta_tri"])
    p111_pair = _p111(PHI_PAIR, fit["theta_pair"])
    diff = p111_tri - p111_pair
    w = np.ones(len(rows_idx), dtype=np.float64) if weights is None else weights

    by_lbl_excess: dict[str, float] = defaultdict(float)
    by_lbl_p111: dict[str, float] = defaultdict(float)
    by_lbl_n: Counter[str] = Counter()
    for i, ridx in enumerate(rows_idx.tolist()):
        lbl = labels[ridx]
        by_lbl_excess[lbl] += float(w[i] * diff[i])
        by_lbl_p111[lbl] += float(w[i] * p111_tri[i])
        by_lbl_n[lbl] += 1

    ranked = sorted(by_lbl_excess.items(), key=lambda kv: (-abs(kv[1]), kv[0]))[:top_k]
    return [
        {
            "unit": lbl,
            "n": int(by_lbl_n[lbl]),
            "exp_p111_tri": round(float(by_lbl_p111[lbl]), 3),
            "excess_p111": round(float(val), 3),
        }
        for lbl, val in ranked
    ]


def run_module_h2(
    st: EvolutionState,
    trans_nodes: dict[str, list[dict[str, Any]]],
    workers: int,
    n_hperms: int,
) -> dict[str, Any]:
    """Module H2: Regional transect weighted hypergraph morphology and 3-way fine-scale geometry."""
    out_scopes: dict[str, Any] = {}
    pid_by_col = [p.pattern_id for p in st.patterns]
    tier_by_col = [p.tier for p in st.patterns]

    for scope in ("WestEurasia", "Global"):
        t0_s = time.perf_counter()
        nodes = sorted(trans_nodes[scope], key=lambda x: x["node_id"])
        used_cols = sorted({c for nd in nodes for c in nd["pat_cols"]})
        col_to_local = {c: idx for idx, c in enumerate(used_cols)}

        scope_mask = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
        geo = continuous_geo_weights(st, scope, early_h=EARLY_H, late_h=LATE_H)
        cont_units = geo["continuous_units"]
        in_cont = geo["in_continuous_mask"]
        labels_all = st.panel_names if scope == "Global" else st.countries
        unit_to_id = {lbl: idx for idx, lbl in enumerate(cont_units)}
        unit_id = np.array([unit_to_id.get(lbl, -1) for lbl in labels_all], dtype=np.int64)

        cat_m = scope_mask & st.is_cat & in_cont
        held_m = scope_mask & st.is_held_all & in_cont
        fit_m = scope_mask & st.is_fit_only & in_cont

        w_cat_t2 = _scatter_horizon_weights(st.n_all, st.horizon_id, scope_mask, st.is_cat, geo["weights_cat"])
        w_held_t2 = _scatter_horizon_weights(st.n_all, st.horizon_id, scope_mask, st.is_held_all, geo["weights_held_all"])
        w_fit_t2 = _scatter_horizon_weights(st.n_all, st.horizon_id, scope_mask, st.is_fit_only, geo["weights_fit_only"])

        # Precompute per-horizon standardized residuals (raw for Tier 2, PC10 for Tier 3) across used_cols
        pat_cols_arr = np.array(used_cols, dtype=np.int64)
        m_cols = len(used_cols)
        s_held_raw = np.zeros((st.n_all, m_cols), dtype=np.float64)
        o_held_raw = np.zeros((st.n_all, m_cols), dtype=bool)
        s_held_pc10 = np.zeros((st.n_all, m_cols), dtype=np.float64)
        o_held_pc10 = np.zeros((st.n_all, m_cols), dtype=bool)
        s_fit_raw = np.zeros((st.n_all, m_cols), dtype=np.float64)
        o_fit_raw = np.zeros((st.n_all, m_cols), dtype=bool)
        s_fit_pc10 = np.zeros((st.n_all, m_cols), dtype=np.float64)
        o_fit_pc10 = np.zeros((st.n_all, m_cols), dtype=bool)

        for h in range(N_HORIZONS):
            d_rows = np.where(scope_mask & st.is_cat & (st.horizon_id == h))[0]
            h_rows = np.where(scope_mask & st.is_held_all & (st.horizon_id == h))[0]
            f_rows = np.where(scope_mask & st.is_fit_only & (st.horizon_id == h))[0]
            for mode, sh_dst, oh_dst, sf_dst, of_dst in (
                ("raw", s_held_raw, o_held_raw, s_fit_raw, o_fit_raw),
                ("pc10", s_held_pc10, o_held_pc10, s_fit_pc10, o_fit_pc10),
            ):
                if len(h_rows) > 0:
                    _, _, sh, oh = compute_horizon_residuals(st, d_rows, h_rows, pat_cols_arr, mode=mode)
                    sh_dst[h_rows] = sh
                    oh_dst[h_rows] = oh
                if len(f_rows) > 0:
                    _, _, sf, of = compute_horizon_residuals(st, d_rows, f_rows, pat_cols_arr, mode=mode)
                    sf_dst[f_rows] = sf
                    of_dst[f_rows] = of

        # ------------------------------------------------------------------
        # H2a-1: Two-era exact country/panel parity morphology (20 draws + 19 horizon perms)
        # ------------------------------------------------------------------
        draws_h = _compute_parity_draws_for_units(
            st.horizon_id, unit_id, in_cont, scope_mask & st.is_held_all, 20, f"h2a-par|{scope}|h",
        )
        draws_f = _compute_parity_draws_for_units(
            st.horizon_id, unit_id, in_cont, scope_mask & st.is_fit_only, 20, f"h2a-par|{scope}|f",
        )
        perm_draws_h: list[tuple[np.ndarray, np.ndarray]] = []
        for pi in range(n_hperms):
            ph = permute_horizons_stratified(
                st.horizon_id, unit_id, held_m, f"h2a-hperm|{scope}|p{pi}",
            )
            perm_draws_h.append(
                _compute_parity_draws_for_units(
                    ph, unit_id, in_cont, scope_mask & st.is_held_all, 1, f"h2a-par-p{pi}|{scope}",
                )[0]
            )

        def _pattern_zeta_on_rows(
            s_full: np.ndarray,
            o_full: np.ndarray,
            local_cols: list[int],
            rows: np.ndarray,
            weights_row: np.ndarray | None = None,
        ) -> np.ndarray:
            m = len(local_cols)
            zmat = np.full((m, m), np.nan, dtype=np.float64)
            s_sub = s_full[rows][:, local_cols]
            o_sub = o_full[rows][:, local_cols]
            for i in range(m):
                for j in range(i + 1, m):
                    valid = o_sub[:, i] & o_sub[:, j]
                    cs = weighted_pair_stats(s_sub[:, i], s_sub[:, j], valid, weights_row, min_n=12)
                    if cs is not None:
                        zmat[i, j] = zmat[j, i] = cs.zeta
            return zmat

        h2a_parity: dict[str, Any] = {
            "n_continuous_units": len(cont_units),
            "continuous_units": cont_units,
            "parity_n_per_era_held": int(len(draws_h[0][0])) if draws_h else 0,
            "parity_n_per_era_fit": int(len(draws_f[0][0])) if draws_f else 0,
            "tiers": {},
        }
        for tname, sh, oh, sf, of in (
            ("tier2_fixed_geo", s_held_raw, o_held_raw, s_fit_raw, o_fit_raw),
            ("tier3_pc10", s_held_pc10, o_held_pc10, s_fit_pc10, o_fit_pc10),
        ):
            pat_rows: list[dict[str, Any]] = []
            for nd in nodes:
                lcols = [col_to_local[c] for c in nd["pat_cols"]]
                e_h_acc: dict[str, list[float]] = defaultdict(list)
                l_h_acc: dict[str, list[float]] = defaultdict(list)
                for er, lr in draws_h:
                    me = weighted_hypergraph_morphology(_pattern_zeta_on_rows(sh, oh, lcols, er), is_zeta=True)
                    ml = weighted_hypergraph_morphology(_pattern_zeta_on_rows(sh, oh, lcols, lr), is_zeta=True)
                    for k in ("cohesion", "modularity_q", "centralization", "effective_rank"):
                        e_h_acc[k].append(float(me[k]))
                        l_h_acc[k].append(float(ml[k]))
                e_f_acc: dict[str, list[float]] = defaultdict(list)
                l_f_acc: dict[str, list[float]] = defaultdict(list)
                for er, lr in draws_f:
                    if len(er) < 25 or len(lr) < 25:
                        continue
                    me = weighted_hypergraph_morphology(_pattern_zeta_on_rows(sf, of, lcols, er), is_zeta=True)
                    ml = weighted_hypergraph_morphology(_pattern_zeta_on_rows(sf, of, lcols, lr), is_zeta=True)
                    for k in ("cohesion", "modularity_q", "centralization", "effective_rank"):
                        e_f_acc[k].append(float(me[k]))
                        l_f_acc[k].append(float(ml[k]))
                perm_deltas: list[dict[str, float]] = []
                for er, lr in perm_draws_h:
                    me = weighted_hypergraph_morphology(_pattern_zeta_on_rows(sh, oh, lcols, er), is_zeta=True)
                    ml = weighted_hypergraph_morphology(_pattern_zeta_on_rows(sh, oh, lcols, lr), is_zeta=True)
                    perm_deltas.append({
                        k: float(ml[k]) - float(me[k])
                        for k in ("cohesion", "modularity_q", "centralization", "effective_rank")
                    })
                pat_rows.append({
                    "node_id": nd["node_id"],
                    "early_held": {k: float(np.mean(v)) for k, v in e_h_acc.items()},
                    "late_held": {k: float(np.mean(v)) for k, v in l_h_acc.items()},
                    "early_fit": {k: float(np.mean(v)) for k, v in e_f_acc.items()} if e_f_acc["cohesion"] else None,
                    "late_fit": {k: float(np.mean(v)) for k, v in l_f_acc.items()} if l_f_acc["cohesion"] else None,
                    "perm_deltas": perm_deltas,
                })
            h2a_parity["tiers"][tname] = _summarize_morphology_shift(
                pat_rows,
                ("cohesion", "modularity_q", "centralization", "effective_rank"),
                n_hperms,
                f"h2a|{scope}|{tname}",
            )

        # ------------------------------------------------------------------
        # H2a-2: Five-horizon fixed-geography trajectory (H0..H4)
        # ------------------------------------------------------------------
        # Identify units with >= 3 held-out reps in all 5 horizons (common 5-horizon core)
        # plus fixed-composition reweighting across all continuous units present in each horizon.
        h_counts: list[dict[str, int]] = []
        for h in range(N_HORIZONS):
            rows_h = np.where(held_m & (st.horizon_id == h))[0]
            h_counts.append(dict(Counter(labels_all[i] for i in rows_h.tolist())))
        core5_units = sorted(
            u for u in cont_units if all(h_counts[h].get(u, 0) >= 3 for h in range(N_HORIZONS))
        )
        # Target uniform-per-core-unit or min-count proportional weights across horizons
        core5_target = {u: float(min(h_counts[h][u] for h in range(N_HORIZONS))) for u in core5_units}
        h2a_five_horizon: dict[str, Any] = {
            "core5_units": core5_units,
            "core5_min_count_per_unit": {u: int(core5_target[u]) for u in core5_units},
            "horizons": {},
        }
        for mode_label, allowed_units, target_map in (
            ("all_continuous_reweighted", set(cont_units), None),
            ("core5_strict_constant_geo", set(core5_units), core5_target),
        ):
            traj_rows: list[dict[str, Any]] = []
            for h in range(N_HORIZONS):
                rows_h = np.where(held_m & (st.horizon_id == h))[0]
                keep_idx = [i for i in rows_h.tolist() if labels_all[i] in allowed_units]
                if not keep_idx:
                    traj_rows.append({"h": h, "n_held": 0, "n_eff": 0.0})
                    continue
                keep_arr = np.array(keep_idx, dtype=np.int64)
                cnt_h = Counter(labels_all[i] for i in keep_idx)
                if target_map is not None:
                    w_row = np.array([target_map[labels_all[i]] / cnt_h[labels_all[i]] for i in keep_idx], dtype=np.float64)
                else:
                    # Equal weight per present continuous unit so no single country dominates H3
                    w_row = np.array([1.0 / cnt_h[labels_all[i]] for i in keep_idx], dtype=np.float64)
                w_sum = float(w_row.sum())
                n_eff = float((w_sum * w_sum) / max(float(np.sum(w_row * w_row)), 1e-12))
                h_entry: dict[str, Any] = {
                    "h": h,
                    "n_held": len(keep_idx),
                    "n_eff": round(n_eff, 2),
                    "n_units_present": len(cnt_h),
                    "tiers": {},
                }
                for tname, sh, oh in (
                    ("tier2_fixed_geo", s_held_raw, o_held_raw),
                    ("tier3_pc10", s_held_pc10, o_held_pc10),
                ):
                    m_acc: dict[str, list[float]] = defaultdict(list)
                    for nd in nodes:
                        lcols = [col_to_local[c] for c in nd["pat_cols"]]
                        zm = _pattern_zeta_on_rows(sh, oh, lcols, keep_arr, weights_row=w_row)
                        mm = weighted_hypergraph_morphology(zm, is_zeta=True)
                        for k in ("cohesion", "modularity_q", "centralization", "effective_rank"):
                            m_acc[k].append(float(mm[k]))
                    h_entry["tiers"][tname] = {
                        k: {
                            "mean": round(float(np.mean(v)), 5),
                            "median": round(float(np.median(v)), 5),
                        }
                        for k, v in m_acc.items()
                    }
                traj_rows.append(h_entry)
            h2a_five_horizon["horizons"][mode_label] = traj_rows

        # ------------------------------------------------------------------
        # H2b: All unique within-pattern triples (Tier 2 fixed-geo + Tier 3 PC10)
        # ------------------------------------------------------------------
        uniq_triples_set: set[tuple[int, int, int]] = set()
        for nd in nodes:
            lcols = sorted(col_to_local[c] for c in nd["pat_cols"])
            for a, b, c in combinations(lcols, 3):
                uniq_triples_set.add((a, b, c))
        uniq_triples = sorted(uniq_triples_set)

        # Slice matrices to `used_cols` and compute exact LLR + Tier 2/3 per-horizon baselines
        p_m = st.p_mat[:, used_cols]
        obs_m = st.o_mat[:, used_cols]
        cf_m = st.cf_mat[:, used_cols]
        llrs = [
            posterior_to_llr(p_m[:, j], obs_m[:, j], st.patterns[used_cols[j]].pi_global)
            for j in range(len(used_cols))
        ]

        h2b_tiers: dict[str, Any] = {}
        replicated_t3_triples: list[dict[str, Any]] = []
        tier3_fit_cache_info: dict[tuple[int, int, int], dict[str, Any]] = {}

        for tname, adjust_cov, wc_arr, wh_arr, wf_arr in (
            ("tier2_fixed_geo", False, w_cat_t2, w_held_t2, w_fit_t2),
            ("tier3_pc10", True, None, None, None),
        ):
            eta_cat_list: list[np.ndarray] = []
            eta_held_list: list[np.ndarray] = []
            eta_fit_list: list[np.ndarray] = []
            for j, gcol in enumerate(used_cols):
                chrom = int(st.patterns[gcol].chrom)
                cov_m = st.cov10_by_chrom[chrom] if adjust_cov else None
                ec, eh, ef = _fit_per_horizon_eta(
                    llrs[j], obs_m[:, j], cov_m, st.horizon_id,
                    cat_m, held_m, fit_m, weights_cat=wc_arr, adjust_cov=adjust_cov, lam=1.0,
                )
                eta_cat_list.append(ec)
                eta_held_list.append(eh)
                eta_fit_list.append(ef)

            # Split unique triples into deterministic chunks across workers
            n_chunks = max(1, min(workers * 4, len(uniq_triples)))
            chunk_sz = (len(uniq_triples) + n_chunks - 1) // n_chunks
            chunks = [uniq_triples[i:i + chunk_sz] for i in range(0, len(uniq_triples), chunk_sz)]
            h2b_ctx = {
                "llrs": llrs,
                "obs_m": obs_m,
                "p_m": p_m,
                "cf_m": cf_m,
                "eta_cat": eta_cat_list,
                "eta_held": eta_held_list,
                "eta_fit": eta_fit_list,
                "cat_mask": cat_m,
                "held_mask": held_m,
                "fit_mask": fit_m,
                "w_cat": wc_arr,
                "w_held": wh_arr,
                "w_fit": wf_arr,
                "compute_fit_st": scope == "WestEurasia",
            }
            all_rows: list[dict[str, Any]] = []
            tot_inelig = 0
            fam_held_d = np.zeros(st.n_all, dtype=np.float64)
            fam_fit_d = np.zeros(st.n_all, dtype=np.float64)

            if workers <= 1 or len(chunks) == 1:
                for ch in chunks:
                    res = _run_h2b_chunk(ch, h2b_ctx)
                    tot_inelig += res["n_inelig"]
                    all_rows.extend(res["rows"])
                    fam_held_d += res["fam_held_d"]
                    fam_fit_d += res["fam_fit_d"]
            else:
                mp = multiprocessing.get_context("fork")
                with ProcessPoolExecutor(
                    max_workers=min(workers, len(chunks)),
                    mp_context=mp,
                    initializer=_init_h2b_worker,
                    initargs=(h2b_ctx,),
                ) as pool:
                    for res in pool.map(_run_h2b_chunk, chunks):
                        tot_inelig += res["n_inelig"]
                        all_rows.extend(res["rows"])
                        fam_held_d += res["fam_held_d"]
                        fam_fit_d += res["fam_fit_d"]

            # Sort canonically by triple indices before summarizing
            all_rows.sort(key=lambda r: r["triple"])
            held_act = held_m & (wh_arr > 0.0) if wh_arr is not None else held_m
            fit_act = fit_m & (wf_arr > 0.0) if wf_arr is not None else fit_m
            summary = _summarize_h1a_or_h2b_triples(
                all_rows, fam_held_d, fam_fit_d, held_act, fit_act,
                cluster_key=None, seed_prefix=f"h2b|{scope}|{tname}",
            )
            summary["n_total_unique_triples"] = len(uniq_triples)
            summary["n_ineligible_or_abstained"] = tot_inelig
            h2b_tiers[tname] = summary

            if tname == "tier3_pc10":
                for r in all_rows:
                    if (
                        r["delta_ll_tri_held"] > 0.0
                        and r["delta_ll_tri_fit"] > 0.0
                        and r["k_held"] is not None
                        and r["z_k_held"] is not None
                        and (r["k_cat"] * r["k_held"] > 0.0)
                        and abs(r["z_k_held"]) >= 2.5
                    ):
                        replicated_t3_triples.append(r)
                        tier3_fit_cache_info[r["triple"]] = r
                # Keep top 15 replicated Tier-3 triples with country/panel excess dossiers
                top_t3 = sorted(replicated_t3_triples, key=lambda r: (-r["delta_ll_tri_held"], r["triple"]))[:15]
                t3_dossiers = []
                for r in top_t3:
                    u, v, w = r["triple"]
                    cm = cat_m & obs_m[:, u] & obs_m[:, v] & obs_m[:, w]
                    hm = held_m & obs_m[:, u] & obs_m[:, v] & obs_m[:, w]
                    fit_u = fit_triple_loglinear(
                        np.column_stack([llrs[u][cm], llrs[v][cm], llrs[w][cm]]),
                        np.column_stack([eta_cat_list[u][cm], eta_cat_list[v][cm], eta_cat_list[w][cm]]),
                        lam=1.0,
                    )
                    hm_idx = np.where(hm)[0]
                    exc = _compute_triple_country_excess(
                        np.column_stack([llrs[u][hm], llrs[v][hm], llrs[w][hm]]),
                        np.column_stack([eta_held_list[u][hm], eta_held_list[v][hm], eta_held_list[w][hm]]),
                        fit_u, labels_all, hm_idx, top_k=5,
                    )
                    t3_dossiers.append({
                        "pattern_ids": [pid_by_col[used_cols[x]] for x in (u, v, w)],
                        "chroms": [int(st.patterns[used_cols[x]].chrom) for x in (u, v, w)],
                        "tiers": [tier_by_col[used_cols[x]] for x in (u, v, w)],
                        "k_cat": round(r["k_cat"], 4),
                        "k_held": round(float(r["k_held"]), 4),
                        "z_k_held": round(float(r["z_k_held"]), 3),
                        "delta_ll_pair_held": round(r["delta_ll_pair_held"], 3),
                        "delta_ll_tri_held": round(r["delta_ll_tri_held"], 3),
                        "delta_ll_tri_fit": round(r["delta_ll_tri_fit"], 3),
                        "top_unit_excess_held": exc,
                    })
                h2b_tiers[tname]["top_replicated_dossiers"] = t3_dossiers

        # ------------------------------------------------------------------
        # Tier 4 Escalation: LOCO PC1..PC20 + panel/country dummies on replicated Tier-3 triples
        # ------------------------------------------------------------------
        t4_summary: dict[str, Any] = {
            "n_escalated_from_tier3": len(replicated_t3_triples),
            "n_retained_tier4_z20": 0,
            "n_retained_tier4_z25": 0,
            "retention_rate_z20": None,
            "retention_rate_z25": None,
            "total_delta_ll_tri_held": 0.0,
            "total_delta_ll_tri_fit": 0.0,
            "top_surviving_dossiers": [],
        }
        if replicated_t3_triples:
            # Build Tier-4 covariates per chrom: cov20p_by_chrom (+ country dummies in WestEurasia)
            if scope == "WestEurasia":
                c_dummies = np.zeros((st.n_all, max(len(cont_units) - 1, 0)), dtype=np.float64)
                for j_c in range(1, len(cont_units)):
                    c_dummies[unit_id == j_c, j_c - 1] = 1.0
                cov20_t4 = {
                    ch: np.column_stack([st.cov20p_by_chrom[ch], c_dummies])
                    for ch in CHROMS
                }
            else:
                cov20_t4 = st.cov20p_by_chrom

            esc_locals = sorted({x for r in replicated_t3_triples for x in r["triple"]})
            eta4_cat: dict[int, np.ndarray] = {}
            eta4_held: dict[int, np.ndarray] = {}
            eta4_fit: dict[int, np.ndarray] = {}
            for j in esc_locals:
                chrom = int(st.patterns[used_cols[j]].chrom)
                ec, eh, ef = _fit_per_horizon_eta(
                    llrs[j], obs_m[:, j], cov20_t4[chrom], st.horizon_id,
                    cat_m, held_m, fit_m, adjust_cov=True, lam=1.0,
                )
                eta4_cat[j], eta4_held[j], eta4_fit[j] = ec, eh, ef

            t4_rows: list[dict[str, Any]] = []
            fam4_h = np.zeros(st.n_all, dtype=np.float64)
            fam4_f = np.zeros(st.n_all, dtype=np.float64)
            for r3 in sorted(replicated_t3_triples, key=lambda r: r["triple"]):
                u, v, w = r3["triple"]
                r4 = _eval_one_triple_core(
                    (llrs[u], llrs[v], llrs[w]),
                    (obs_m[:, u], obs_m[:, v], obs_m[:, w]),
                    (p_m[:, u], p_m[:, v], p_m[:, w]),
                    (cf_m[:, u], cf_m[:, v], cf_m[:, w]),
                    (eta4_cat[u], eta4_cat[v], eta4_cat[w]),
                    (eta4_held[u], eta4_held[v], eta4_held[w]),
                    (eta4_fit[u], eta4_fit[v], eta4_fit[w]),
                    cat_m, held_m, fit_m,
                    compute_fit_score_test=True, return_family_rows=True,
                )
                if r4 is None:
                    continue
                fam4_h[r4.pop("held_idx")] += r4.pop("held_d")
                fam4_f[r4.pop("fit_idx")] += r4.pop("fit_d")
                r4["triple"] = (u, v, w)
                r4["t3_k_cat"] = r3["k_cat"]
                r4["t3_delta_ll_tri_held"] = r3["delta_ll_tri_held"]
                t4_rows.append(r4)

            ret20 = [
                r for r in t4_rows
                if r["delta_ll_tri_held"] > 0.0
                and r["delta_ll_tri_fit"] > 0.0
                and r["k_held"] is not None
                and r["z_k_held"] is not None
                and (r["k_cat"] * r["k_held"] > 0.0)
                and (r["k_cat"] * r["t3_k_cat"] > 0.0)
                and abs(r["z_k_held"]) >= 2.0
            ]
            ret25 = [r for r in ret20 if abs(float(r["z_k_held"])) >= 2.5]
            f4_h_test = clustered_sign_flip_test(fam4_h[held_m], None, n_perm=999, seed_token=f"t4|{scope}|h")
            f4_f_test = clustered_sign_flip_test(fam4_f[fit_m], None, n_perm=999, seed_token=f"t4|{scope}|f")

            top_t4 = sorted(ret20, key=lambda r: (-r["delta_ll_tri_held"], r["triple"]))[:15]
            t4_dossiers = []
            for r in top_t4:
                u, v, w = r["triple"]
                cm = cat_m & obs_m[:, u] & obs_m[:, v] & obs_m[:, w]
                hm = held_m & obs_m[:, u] & obs_m[:, v] & obs_m[:, w]
                fit_u = fit_triple_loglinear(
                    np.column_stack([llrs[u][cm], llrs[v][cm], llrs[w][cm]]),
                    np.column_stack([eta4_cat[u][cm], eta4_cat[v][cm], eta4_cat[w][cm]]),
                    lam=1.0,
                )
                exc = _compute_triple_country_excess(
                    np.column_stack([llrs[u][hm], llrs[v][hm], llrs[w][hm]]),
                    np.column_stack([eta4_held[u][hm], eta4_held[v][hm], eta4_held[w][hm]]),
                    fit_u, labels_all, np.where(hm)[0], top_k=5,
                )
                t4_dossiers.append({
                    "pattern_ids": [pid_by_col[used_cols[x]] for x in (u, v, w)],
                    "chroms": [int(st.patterns[used_cols[x]].chrom) for x in (u, v, w)],
                    "tiers": [tier_by_col[used_cols[x]] for x in (u, v, w)],
                    "k_cat_t4": round(r["k_cat"], 4),
                    "k_held_t4": round(float(r["k_held"]), 4),
                    "z_k_held_t4": round(float(r["z_k_held"]), 3),
                    "delta_ll_pair_held_t4": round(r["delta_ll_pair_held"], 3),
                    "delta_ll_tri_held_t4": round(r["delta_ll_tri_held"], 3),
                    "delta_ll_tri_fit_t4": round(r["delta_ll_tri_fit"], 3),
                    "delta_ll_tri_held_t3": round(r["t3_delta_ll_tri_held"], 3),
                    "top_unit_excess_held": exc,
                })

            n_esc = len(replicated_t3_triples)
            t4_summary = {
                "n_escalated_from_tier3": n_esc,
                "n_evaluated_tier4": len(t4_rows),
                "n_retained_tier4_z20": len(ret20),
                "n_retained_tier4_z25": len(ret25),
                "retention_rate_z20": round(len(ret20) / max(n_esc, 1), 4),
                "retention_rate_z25": round(len(ret25) / max(n_esc, 1), 4),
                "n_retained_pos_z20": sum(1 for r in ret20 if r["k_cat"] > 0.0),
                "n_retained_neg_z20": sum(1 for r in ret20 if r["k_cat"] < 0.0),
                "total_delta_ll_tri_held": round(sum(r["delta_ll_tri_held"] for r in t4_rows), 3),
                "total_delta_ll_tri_fit": round(sum(r["delta_ll_tri_fit"] for r in t4_rows), 3),
                "family_test_held": {
                    "n_families": f4_h_test["n_items"],
                    "total": round(f4_h_test["total"], 3),
                    "p_one_sided_pos": f4_h_test["p_one_sided_pos"],
                    "ci95": [round(f4_h_test["ci95_low"], 3), round(f4_h_test["ci95_high"], 3)],
                },
                "family_test_fit": {
                    "n_families": f4_f_test["n_items"],
                    "total": round(f4_f_test["total"], 3),
                    "p_one_sided_pos": f4_f_test["p_one_sided_pos"],
                    "ci95": [round(f4_f_test["ci95_low"], 3), round(f4_f_test["ci95_high"], 3)],
                },
                "top_surviving_dossiers": t4_dossiers,
            }

        # Formal H2b decision on Tier 3
        t3s = h2b_tiers["tier3_pc10"]
        h2b_decision = (
            "PASS"
            if (
                t3s.get("n_eligible", 0) > 0
                and t3s["total_delta_ll_tri_held"] > 0.0
                and t3s["family_test_held"]["p_one_sided_pos"] <= 0.01
                and t3s["total_delta_ll_tri_fit"] > 0.0
                and t3s["family_test_fit"]["p_one_sided_pos"] <= 0.01
                and t3s["wellcov_sensitivity"]["total_delta_ll_tri_held"] > 0.0
            )
            else "NOT_MET"
        )

        out_scopes[scope] = {
            "n_persistent_nodes_l6": len(nodes),
            "n_unique_constituents": len(used_cols),
            "n_unique_triples": len(uniq_triples),
            "transect_sample_counts": {
                "catalog": int(cat_m.sum()),
                "heldout_all": int(held_m.sum()),
                "fit_only": int(fit_m.sum()),
            },
            "h2a_parity_morphology": h2a_parity,
            "h2a_five_horizon_trajectory": h2a_five_horizon,
            "h2b_higher_order_triples": h2b_tiers,
            "h2b_tier3_decision": h2b_decision,
            "h2b_tier4_escalation": t4_summary,
        }
        print(f"Module H2 ({scope}) finished in {time.perf_counter() - t0_s:.1f}s", flush=True)
    return out_scopes


def run(args: argparse.Namespace) -> None:
    t0 = time.perf_counter()
    design_bytes = DESIGN_FILE.read_bytes()
    design_sha = sha256(design_bytes).hexdigest()
    if design_sha != DESIGN_SHA256:
        raise ValueError(f"HYPERGRAPH_DESIGN.md SHA-256 mismatch: {design_sha} != {DESIGN_SHA256}")

    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    if data.versions != {"adaptive_kinship": "0.5.0", "genetic_kinship": "0.2.6", "genetic_network": "0.9.0"}:
        raise ValueError(f"Unexpected Discovery toolkit versions: {data.versions}")
    patterns = index_patterns(data.store)
    st = build_evolution_state(data, patterns, workers=args.workers)
    cis_ws = build_cis_workspace(data, patterns, workers=args.workers, compute_halves=False)
    m_wins = mapped_windows(patterns, data.positions, data.regions)
    cis_blocks = contiguous_cis_blocks(m_wins, block_size=4, max_gap_cm=2.5, max_span_cm=6.0)
    trans_loaded = load_persistent_trans_patterns(args.hierarchical_json, st, min_breadth=6)
    print(f"Loaded catalog, evolution state, and cis workspace in {time.perf_counter() - t0:.1f}s", flush=True)

    # Precompute geographic-parity draws & horizon permutations for Module H1c
    n_hperms = 19
    parity_by_scope: dict[str, Any] = {}
    for scope in ("WestEurasia", "Global"):
        scope_mask = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
        geo = continuous_geo_weights(st, scope, early_h=EARLY_H, late_h=LATE_H)
        cont_units = geo["continuous_units"]
        in_cont = geo["in_continuous_mask"]
        labels_all = st.panel_names if scope == "Global" else st.countries
        unit_to_id = {lbl: idx for idx, lbl in enumerate(cont_units)}
        unit_id = np.array([unit_to_id.get(lbl, -1) for lbl in labels_all], dtype=np.int64)
        held_m = scope_mask & st.is_held_all & in_cont
        draws_h = _compute_parity_draws_for_units(
            st.horizon_id, unit_id, in_cont, scope_mask & st.is_held_all, 20, f"h1c-par|{scope}|h",
        )
        draws_f = _compute_parity_draws_for_units(
            st.horizon_id, unit_id, in_cont, scope_mask & st.is_fit_only, 20, f"h1c-par|{scope}|f",
        )
        perm_draws_h = []
        for pi in range(n_hperms):
            ph = permute_horizons_stratified(st.horizon_id, unit_id, held_m, f"h1c-hperm|{scope}|p{pi}")
            perm_draws_h.append(
                _compute_parity_draws_for_units(
                    ph, unit_id, in_cont, scope_mask & st.is_held_all, 1, f"h1c-par-p{pi}|{scope}",
                )[0]
            )
        parity_by_scope[scope] = {
            "continuous_units": cont_units,
            "draws_held": draws_h,
            "draws_fit": draws_f,
            "perm_draws_held": perm_draws_h,
        }

    # ----------------------------------------------------------------------
    # Module H1: cis linked hypergraphs across all 22 autosomes
    # ----------------------------------------------------------------------
    t_h1 = time.perf_counter()
    h1_ctx = {
        "cis_ws": cis_ws,
        "cis_blocks": cis_blocks,
        "lc_by_chrom": patterns.combinations,
        "cov10_by_chrom": st.cov10_by_chrom,
        "horizon_id": st.horizon_id,
        "region_id": st.region_id,
        "is_cat": st.is_cat,
        "is_held_all": st.is_held_all,
        "is_fit_only": st.is_fit_only,
        "parity_by_scope": parity_by_scope,
        "n_hperms": n_hperms,
    }
    chrom_results: dict[int, dict[str, Any]] = {}
    if args.workers <= 1:
        for ch in CHROMS:
            chrom_results[ch] = _run_h1_chrom(ch, h1_ctx)
    else:
        mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(
            max_workers=min(args.workers, len(CHROMS)),
            mp_context=mp,
            initializer=_init_h1_worker,
            initargs=(h1_ctx,),
        ) as pool:
            for res in pool.map(_run_h1_chrom, CHROMS):
                chrom_results[int(res["chrom"])] = res

    module_h1: dict[str, Any] = {}
    for scope in ("WestEurasia", "Global"):
        scope_mask = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
        held_m = scope_mask & st.is_held_all
        fit_m = scope_mask & st.is_fit_only

        h1a_rows: list[dict[str, Any]] = []
        h1b_rows: list[dict[str, Any]] = []
        lc3_rows: list[dict[str, Any]] = []
        h1c_rows: list[dict[str, Any]] = []
        n_blocks = n_tot_t = n_h1a_in = n_h1b_in = 0
        fam_h_d = np.zeros(st.n_all, dtype=np.float64)
        fam_f_d = np.zeros(st.n_all, dtype=np.float64)

        for ch in CHROMS:
            sc = chrom_results[ch]["scopes"][scope]
            n_blocks += sc["n_blocks"]
            n_tot_t += sc["n_total_triples"]
            n_h1a_in += sc["n_h1a_inelig"]
            n_h1b_in += sc["n_h1b_inelig"]
            h1a_rows.extend(sc["h1a_rows"])
            h1b_rows.extend(sc["h1b_rows"])
            lc3_rows.extend(sc["lc3_rows"])
            h1c_rows.extend(sc["h1c_block_rows"])
            fam_h_d += sc["fam_held_d"]
            fam_f_d += sc["fam_fit_d"]

        h1a_rows.sort(key=lambda r: (r["chrom"], r["block_id"], r["triple_idx"]))
        h1b_rows.sort(key=lambda r: (r["chrom"], r["block_id"], r["triple_idx"]))
        lc3_rows.sort(key=lambda r: (r["chrom"], r["lc_vid"]))
        h1c_rows.sort(key=lambda r: (r["chrom"], r["block_id"]))

        h1a_sum = _summarize_h1a_or_h2b_triples(
            h1a_rows, fam_h_d, fam_f_d, held_m, fit_m,
            cluster_key="block_id", seed_prefix=f"h1a|{scope}",
        )
        h1a_sum["n_blocks_total"] = n_blocks
        h1a_sum["n_triples_total"] = n_tot_t
        h1a_sum["n_ineligible_or_abstained"] = n_h1a_in
        h1a_decision = (
            "PASS"
            if (
                h1a_sum.get("n_eligible", 0) > 0
                and h1a_sum["total_delta_ll_tri_held"] > 0.0
                and h1a_sum["block_test_held"]["p_one_sided_pos"] <= 0.01
                and h1a_sum["total_delta_ll_tri_fit"] > 0.0
                and h1a_sum["block_test_fit"]["p_one_sided_pos"] <= 0.01
                and h1a_sum["wellcov_sensitivity"]["total_delta_ll_tri_held"] > 0.0
                and h1a_sum["sign_concordance_rate"] > 0.50
                and h1a_sum["sign_concordance_p"] <= 0.01
            )
            else "NOT_MET"
        )
        h1a_sum["decision"] = h1a_decision

        # Top 12 replicated synergistic and hollow-triangle cis triples
        rep_pos = sorted(
            [r for r in h1a_rows if r["k_cat"] > 0.0 and r["delta_ll_tri_held"] > 0.0 and r["delta_ll_tri_fit"] > 0.0 and (r["z_k_held"] or 0.0) >= 2.5],
            key=lambda r: (-r["delta_ll_tri_held"], r["block_id"], r["triple_idx"]),
        )[:12]
        rep_neg = sorted(
            [r for r in h1a_rows if r["k_cat"] < 0.0 and r["delta_ll_tri_held"] > 0.0 and r["delta_ll_tri_fit"] > 0.0 and (r["z_k_held"] or 0.0) <= -2.5],
            key=lambda r: (-r["delta_ll_tri_held"], r["block_id"], r["triple_idx"]),
        )[:12]
        h1a_sum["top_synergistic_cis"] = [
            {
                "block_id": r["block_id"], "chrom": r["chrom"], "triple_idx": r["triple_idx"],
                "span_cm": r["span_cm"], "max_gap_cm": r["max_gap_cm"],
                "j_cat": [round(v, 3) for v in r["j_cat"]],
                "k_cat": round(r["k_cat"], 4), "k_held": round(float(r["k_held"]), 4),
                "z_k_held": round(float(r["z_k_held"]), 3),
                "delta_ll_pair_held": round(r["delta_ll_pair_held"], 3),
                "delta_ll_tri_held": round(r["delta_ll_tri_held"], 3),
                "delta_ll_tri_fit": round(r["delta_ll_tri_fit"], 3),
            }
            for r in rep_pos
        ]
        h1a_sum["top_hollow_triangle_cis"] = [
            {
                "block_id": r["block_id"], "chrom": r["chrom"], "triple_idx": r["triple_idx"],
                "span_cm": r["span_cm"], "max_gap_cm": r["max_gap_cm"],
                "j_cat": [round(v, 3) for v in r["j_cat"]],
                "k_cat": round(r["k_cat"], 4), "k_held": round(float(r["k_held"]), 4),
                "z_k_held": round(float(r["z_k_held"]), 3),
                "delta_ll_pair_held": round(r["delta_ll_pair_held"], 3),
                "delta_ll_tri_held": round(r["delta_ll_tri_held"], 3),
                "delta_ll_tri_fit": round(r["delta_ll_tri_fit"], 3),
            }
            for r in rep_neg
        ]

        # Dedicated 10 3-part local_combination census
        lc3_summary = {
            "n_eligible": len(lc3_rows),
            "total_delta_ll_pair_held": round(sum(r["delta_ll_pair_held"] for r in lc3_rows), 3),
            "total_delta_ll_tri_held": round(sum(r["delta_ll_tri_held"] for r in lc3_rows), 3),
            "total_delta_ll_tri_fit": round(sum(r["delta_ll_tri_fit"] for r in lc3_rows), 3),
            "items": [
                {
                    "lc_vid": r["lc_vid"], "chrom": r["chrom"], "span_cm": r["span_cm"],
                    "j_cat": [round(v, 3) for v in r["j_cat"]],
                    "k_cat": round(r["k_cat"], 4),
                    "k_held": None if r["k_held"] is None else round(float(r["k_held"]), 4),
                    "z_k_held": None if r["z_k_held"] is None else round(float(r["z_k_held"]), 3),
                    "delta_ll_pair_held": round(r["delta_ll_pair_held"], 3),
                    "delta_ll_tri_held": round(r["delta_ll_tri_held"], 3),
                    "delta_ll_tri_fit": round(r["delta_ll_tri_fit"], 3),
                }
                for r in lc3_rows
            ],
        }

        # H1b: Prospective early -> late prediction
        n_b = len(h1b_rows)
        if n_b > 0:
            b_dll_p_h = np.array([r["delta_ll_pair_held"] for r in h1b_rows], dtype=np.float64)
            b_dll_t_h = np.array([r["delta_ll_tri_held"] for r in h1b_rows], dtype=np.float64)
            b_dll_p_f = np.array([r["delta_ll_pair_fit"] for r in h1b_rows], dtype=np.float64)
            b_dll_t_f = np.array([r["delta_ll_tri_fit"] for r in h1b_rows], dtype=np.float64)
            b_cl = np.array([r["block_id"] for r in h1b_rows])
            bt_e2l_h = clustered_sign_flip_test(b_dll_t_h, b_cl, n_perm=999, seed_token=f"h1b|{scope}|h")
            bt_e2l_f = clustered_sign_flip_test(b_dll_t_f, b_cl, n_perm=999, seed_token=f"h1b|{scope}|f")

            k_e = np.array([r["k_cat"] for r in h1b_rows], dtype=np.float64)
            abs_k_e = np.abs(k_e)
            k_l_h = np.array([np.nan if r["k_held"] is None else r["k_held"] for r in h1b_rows], dtype=np.float64)
            k_l_f = np.array([np.nan if r["k_fit"] is None else r["k_fit"] for r in h1b_rows], dtype=np.float64)
            mean_jl_h = np.array(
                [np.nan if any(v is None for v in r["j_held"]) else float(np.mean(r["j_held"])) for r in h1b_rows],
                dtype=np.float64,
            )
            delta_mj_h = np.array(
                [
                    np.nan if (any(v is None for v in r["j_held"]) or any(v is None for v in r["j_early_held"]))
                    else float(np.mean(r["j_held"]) - np.mean(r["j_early_held"]))
                    for r in h1b_rows
                ],
                dtype=np.float64,
            )
            cov_base = np.column_stack([
                [r["j_cat"][0] for r in h1b_rows],
                [r["j_cat"][1] for r in h1b_rows],
                [r["j_cat"][2] for r in h1b_rows],
                [r["span_cm"] for r in h1b_rows],
                [r["max_gap_cm"] for r in h1b_rows],
                [r["min_p_cat"] for r in h1b_rows],
                [r["max_p_cat"] for r in h1b_rows],
            ])
            tot_e2l_h = float(b_dll_p_h.sum() + b_dll_t_h.sum())
            tot_e2l_f = float(b_dll_p_f.sum() + b_dll_t_f.sum())
            h1b_sum = {
                "n_eligible": n_b,
                "n_ineligible_or_abstained": n_h1b_in,
                "total_delta_ll_pair_held": round(float(b_dll_p_h.sum()), 3),
                "total_delta_ll_tri_held": round(float(b_dll_t_h.sum()), 3),
                "ho_share_held": round(float(b_dll_t_h.sum() / tot_e2l_h), 5) if tot_e2l_h > 1e-9 else None,
                "total_delta_ll_pair_fit": round(float(b_dll_p_f.sum()), 3),
                "total_delta_ll_tri_fit": round(float(b_dll_t_f.sum()), 3),
                "ho_share_fit": round(float(b_dll_t_f.sum() / tot_e2l_f), 5) if tot_e2l_f > 1e-9 else None,
                "block_test_held": {
                    "n_blocks": bt_e2l_h["n_clusters"],
                    "total": round(bt_e2l_h["total"], 3),
                    "p_one_sided_pos": bt_e2l_h["p_one_sided_pos"],
                    "ci95": [round(bt_e2l_h["ci95_low"], 3), round(bt_e2l_h["ci95_high"], 3)],
                },
                "block_test_fit": {
                    "n_blocks": bt_e2l_f["n_clusters"],
                    "total": round(bt_e2l_f["total"], 3),
                    "p_one_sided_pos": bt_e2l_f["p_one_sided_pos"],
                    "ci95": [round(bt_e2l_f["ci95_low"], 3), round(bt_e2l_f["ci95_high"], 3)],
                },
                "k_early_predicts_k_late_held": partial_prediction_summary(
                    k_e, k_l_h, cov_base, cluster_ids=b_cl, n_perm=999,
                    seed=deterministic_seed(f"h1b_kk_h|{scope}"),
                ),
                "k_early_predicts_k_late_fit": partial_prediction_summary(
                    k_e, k_l_f, cov_base, cluster_ids=b_cl, n_perm=999,
                    seed=deterministic_seed(f"h1b_kk_f|{scope}"),
                ),
                "k_early_predicts_mean_j_late_held": partial_prediction_summary(
                    k_e, mean_jl_h, cov_base, cluster_ids=b_cl, n_perm=999,
                    seed=deterministic_seed(f"h1b_kj_h|{scope}"),
                ),
                "abs_k_early_predicts_mean_j_late_held": partial_prediction_summary(
                    abs_k_e, mean_jl_h, cov_base, cluster_ids=b_cl, n_perm=999,
                    seed=deterministic_seed(f"h1b_akj_h|{scope}"),
                ),
                "k_early_predicts_delta_j_held": partial_prediction_summary(
                    k_e, delta_mj_h, cov_base, cluster_ids=b_cl, n_perm=999,
                    seed=deterministic_seed(f"h1b_kdj_h|{scope}"),
                ),
            }
        else:
            h1b_sum = {"n_eligible": 0, "n_ineligible_or_abstained": n_h1b_in}

        # H1c: Temporal transformation of 4-window cis hypergraph morphology under parity
        h1c_sum = _summarize_morphology_shift(
            h1c_rows,
            ("cohesion", "modularity_q", "centralization", "effective_rank", "synergy_k_pos", "hollow_k_neg", "abs_k_mean", "mean_k"),
            n_hperms,
            f"h1c|{scope}",
        )
        h1c_sum["parity_n_per_era_held"] = int(len(parity_by_scope[scope]["draws_held"][0][0]))
        h1c_sum["parity_n_per_era_fit"] = int(len(parity_by_scope[scope]["draws_fit"][0][0]))

        module_h1[scope] = {
            "h1a_cis_higher_order": h1a_sum,
            "h1a_local_combination_3part": lc3_summary,
            "h1b_prospective_early_to_late": h1b_sum,
            "h1c_parity_morphology": h1c_sum,
        }
    print(f"Module H1 (cis) finished in {time.perf_counter() - t_h1:.1f}s", flush=True)

    # ----------------------------------------------------------------------
    # Module H2: trans regional transect morphology & fine-scale 3-way geometry
    # ----------------------------------------------------------------------
    module_h2 = run_module_h2(st, trans_loaded["by_scope"], args.workers, n_hperms)

    result = {
        "pins": {
            **catalog_pins(),
            "hierarchical_json_sha256": trans_loaded["hierarchical_sha256"],
            "design_sha256": design_sha,
        },
        "versions": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "toolkit": data.versions,
        },
        "config": {
            "early_horizons": list(EARLY_H),
            "late_horizons": list(LATE_H),
            "min_joint_obs_cat": MIN_JOINT_OBS_CAT,
            "min_exp_carriers_cat": MIN_EXP_CARRIERS_CAT,
            "min_joint_obs_held": MIN_JOINT_OBS_HELD,
            "well_cov_cf": WELL_COV_CF,
            "ridge_lam": 1.0,
            "n_parity_draws": 20,
            "n_horizon_perms": n_hperms,
        },
        "module_h1_cis": module_h1,
        "module_h2_trans": module_h2,
    }
    payload = (canonical_json(result) + "\n").encode("utf-8")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("xb") as f:
        f.write(payload)
    print(
        f"Wrote {args.out} ({len(payload)} bytes, SHA-256 {sha256(payload).hexdigest()}) "
        f"in {time.perf_counter() - t0:.1f}s",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--hierarchical-json", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    run(parser.parse_args())
