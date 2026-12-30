"""Scale 3 widened blind cross-chromosome search, end-to-end synthetic calibration, and post-scan controls
for `audits/AUTOSOMAL_BRANCHES_DESIGN.md`.

Implements three independent, architecture-compliant modules on top of the shared Atlas library:
1. `--mode scale3`: Widened genome-wide blind cross-chromosome shared-core and extension search
   on `HIERARCHICAL_DESIGN.md` Pool R and Pool M inputs (retaining multiple memberships, `2..22`
   distinct chromosomes, multiple genetically distant `>= 10 cM` loci on the same chromosome
   alongside other chromosomes, independent per-fold 2-core discovery across all 5 folds with
   no arbitrary community cap, plus ALL `hierarchical.json` nodes across TrackB/TrackA and ALL
   `>= 5`-locus multi-parent pairwise intersections). Hides one entire chromosome in turn (all
   participating loci on that chromosome together), evaluates directly observed hidden-chromosome
   markers, excludes ALL tested chromosomes from the ancestry PCA (`M0_excl_all`, flagging
   unavailable when `< 5` outside chromosomes remain, i.e., `> 17` tested chroms), reports
   single-chromosome LOCO (`M0_loco1`) separately, and explicitly includes independent assortment
   within matched populations (`M3_indep_assort`) alongside `M1`, `M2`, `M3_recomb`, and
   `M3_reassembly`. Includes the dedicated directly-observed hidden-allele audit of the 11-member
   Carpathian intersection vs. 6-chromosome core `hpat_45081b20fea5`.
2. `--mode scale3_synth`: End-to-end blind Scale 3 discovery calibration (`200` fresh-seed trials
   across `8` regimes covering `2, 3, 4, 6, 12` chromosomes with multi-locus distant regions and
   `3` matched nulls embedded inside a noisy `380`-distractor multi-chromosome pool).
3. `--mode followups`: Post-scan sensitivity controls for top/passing local and mesoscale
   candidates from a completed `autosomal_branches_scan` JSON (`20`-draw dating resampling and
   `5` matched same-chromosome controls per candidate).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import json
import math
import multiprocessing
from pathlib import Path
import resource
import sys
import time
from typing import Any, Sequence

import numpy as np

from pattern_atlas import __version__, canonical_json
from pattern_atlas.adapters.discovery import file_sha256, unpack_dosage
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models.baselines import PCAModel, fit_loco_pca, fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.branch_models import (
    ALT_MODEL_NAMES,
    SCALE3_SYNTH_REGIMES,
    BranchNomination,
    CalibratedFiveModels,
    align_nomination_pair,
    align_rotations_by_discovery_carriers,
    calibrate_empirical_null_999,
    discover_cross_chrom_communities,
    discover_two_branch_splits,
    fit_early_calibration_models,
    per_family_log_probs,
    predict_window_five_models,
    score_window_branch_gains,
    simulate_scale3_end_to_end,
)
from pattern_atlas.models.branches import (
    LONGER_MAX_SPAN_CM,
    enumerate_1000yr_comparisons,
    enumerate_duration_comparisons,
)
from pattern_atlas.models.dating import N_GRID_WINDOWS, grid_window_index, grid_window_label
from pattern_atlas.models.logistic import fit_ridge_logistic_prior, predict_ridge_logistic, sigmoid
from pattern_atlas.models.markers import (
    LOCAL_HALF_OFFSET_CM,
    LOCAL_INTERVAL_CM,
    TiledInterval,
    in_masked_region,
    partition_three_blocks,
    prescreen_visible_components,
)
from pattern_atlas.models.recognition import (
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.sampling import (
    FoldAssignment,
    build_site_family_folds,
    deterministic_seed,
    kish_effective_count,
    site_equalized_gain,
)
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws
from pattern_atlas.research.branch_inputs import DatedPartition, load_branch_inputs
from pattern_atlas.research.chromosomes import (
    Projection,
    ReferenceMarker,
    chromosome_markers,
    minor_draw_matrix,
    project_chromosomes,
    tile_reference_markers,
)
from pattern_atlas.research.evolution import build_evolution_state, eligible_pattern_cols
from pattern_atlas.research.inputs import CatalogInputs
from pattern_atlas.research.patterns import PatternIndex, index_patterns, mapped_windows

ACTIVE_DURATIONS: tuple[int, ...] = (500, 1000, 2000, 4000)
MIN_OUTSIDE_CHROMS_PCA: int = 5
SCALE3_Z_PAIR_MIN: float = 3.5
SCALE3_MIN_SAME_CHROM_CM: float = 10.0
SCALE3_MAX_LOCI: int = 24
SCALE3_JACCARD_DEDUP: float = 0.85

# Read-only forked worker context (set in parent before ProcessPoolExecutor fork)
_S3_CTX: dict[str, Any] | None = None


def _build_window_index(
    row_to_idx: dict[int, int],
    folds: FoldAssignment,
    test_rep_entries: list[list[Any]],
    region_by_row: dict[int, int],
    window_by_row: dict[int, int],
    scope: str,
    *,
    use_1000yr: bool = False,
) -> dict[str, Any]:
    """Build per-start-window fold index arrays for discovery, calibration, non-test, and test."""
    reg_ok = {0} if scope == "WestEurasia" else {0, 1, 2, 3, 4}
    n_folds = folds.n_folds

    test_f_w: list[dict[int, list[int]]] = [defaultdict(list) for _ in range(n_folds)]
    for r in test_rep_entries:
        prow = int(r[0])
        if region_by_row[prow] not in reg_ok:
            continue
        f = folds.test_family_to_fold[str(r[8])]
        test_f_w[f][window_by_row[prow]].append(row_to_idx[prow])

    disc_f_w: list[dict[int, list[int]]] = [defaultdict(list) for _ in range(n_folds)]
    cal_f_w: list[dict[int, list[int]]] = [defaultdict(list) for _ in range(n_folds)]
    nt_f_w: list[dict[int, list[int]]] = [defaultdict(list) for _ in range(n_folds)]
    for f in range(n_folds):
        for prow in folds.fold_catalog_discovery_rows[f]:
            if region_by_row[prow] in reg_ok:
                idx = row_to_idx[prow]
                w = window_by_row[prow]
                disc_f_w[f][w].append(idx)
                nt_f_w[f][w].append(idx)
        for prow in folds.fold_catalog_calibration_rows[f]:
            if region_by_row[prow] in reg_ok:
                idx = row_to_idx[prow]
                w = window_by_row[prow]
                cal_f_w[f][w].append(idx)
                nt_f_w[f][w].append(idx)

    dur_specs = enumerate_1000yr_comparisons(ACTIVE_DURATIONS) if use_1000yr else enumerate_duration_comparisons(ACTIVE_DURATIONS)

    def _get(tbl: dict[int, list[int]], ws: Sequence[int]) -> np.ndarray:
        out: list[int] = []
        for w in ws:
            out.extend(tbl.get(w, ()))
        return np.array(sorted(out), dtype=np.int64) if out else np.empty(0, dtype=np.int64)

    by_start: dict[int, dict[str, Any]] = {}
    for dur in ACTIVE_DURATIONS:
        for sp in dur_specs[dur]:
            sw_bins = (sp.start_win, sp.start_win + 1) if use_1000yr else (sp.start_win,)
            ew_bins = (sp.end_win, sp.end_win + 1) if use_1000yr else (sp.end_win,)
            n_st = sum(len(_get(test_f_w[f], sw_bins)) for f in range(n_folds))
            n_en = sum(len(_get(test_f_w[f], ew_bins)) for f in range(n_folds))
            ivs = [sum(len(_get(test_f_w[f], grp)) for f in range(n_folds)) for grp in sp.intervening_win_groups]
            if min(n_st, n_en, *ivs) < 16:
                continue
            if sum(1 for f in range(n_folds) if len(_get(disc_f_w[f], sw_bins)) >= 24) < 4:
                continue
            if sum(1 for f in range(n_folds) if len(_get(cal_f_w[f], sw_bins)) >= 16) < 4:
                continue

            if sp.start_win not in by_start:
                by_start[sp.start_win] = {
                    "start_win": sp.start_win,
                    "start_bounds": sp.start_bounds,
                    "start_bins": sw_bins,
                    "fold_disc_start": [_get(disc_f_w[f], sw_bins) for f in range(n_folds)],
                    "fold_cal_start": [_get(cal_f_w[f], sw_bins) for f in range(n_folds)],
                    "comparisons": [],
                }
            start_mid = 0.5 * (sp.start_bounds[0] + sp.start_bounds[1])
            end_mid = 0.5 * (sp.end_bounds[0] + sp.end_bounds[1])
            win_elapsed: dict[str, float] = {"start": 0.0}
            win_bins: dict[str, tuple[int, ...]] = {"start": sw_bins}
            fold_nt_w = [{"start": _get(nt_f_w[f], sw_bins)} for f in range(n_folds)]
            fold_te_w = [{"start": _get(test_f_w[f], sw_bins)} for f in range(n_folds)]
            for bi, (blk_b, grp) in enumerate(zip(sp.intervening_blocks, sp.intervening_win_groups)):
                wk = f"iv_{bi}"
                win_elapsed[wk] = 0.5 * (blk_b[0] + blk_b[1]) - start_mid
                win_bins[wk] = tuple(grp)
                for f in range(n_folds):
                    fold_nt_w[f][wk] = _get(nt_f_w[f], grp)
                    fold_te_w[f][wk] = _get(test_f_w[f], grp)
            win_elapsed["end"] = end_mid - start_mid
            win_bins["end"] = ew_bins
            for f in range(n_folds):
                fold_nt_w[f]["end"] = _get(nt_f_w[f], ew_bins)
                fold_te_w[f]["end"] = _get(test_f_w[f], ew_bins)

            by_start[sp.start_win]["comparisons"].append({
                "spec": sp,
                "duration_yr": dur,
                "comparison_id": sp.comparison_id,
                "win_elapsed_yr": win_elapsed,
                "win_bins": win_bins,
                "fold_nt_by_win": fold_nt_w,
                "fold_test_by_win": fold_te_w,
            })
    return {"by_start": by_start, "n_folds": n_folds}


def _standardize_cov(
    pcs: np.ndarray,
    cov_gw: np.ndarray,
    cat_idx: np.ndarray,
    assay_dummies: np.ndarray,
    geo_dummies: np.ndarray,
    pop_dummies: np.ndarray | None = None,
) -> np.ndarray:
    """Standardize ancestry PCs and coverage strictly on catalog rows and append covariates."""
    c_mean = pcs[cat_idx].mean(axis=0)
    c_sd = np.where(pcs[cat_idx].std(axis=0) > 1e-6, pcs[cat_idx].std(axis=0), 1.0)
    pcs_std = (pcs - c_mean) / c_sd
    cg_sd = float(cov_gw[cat_idx].std())
    cov_gw_std = (cov_gw - float(cov_gw[cat_idx].mean())) / (cg_sd if cg_sd > 1e-6 else 1.0)
    parts = [pcs_std, assay_dummies, cov_gw_std[:, None], geo_dummies]
    if pop_dummies is not None and pop_dummies.shape[1] > 0:
        parts.append(pop_dummies)
    return np.hstack(parts).astype(np.float64)


def _boot_ci_lo_single_diff(
    site_ids: np.ndarray,
    weights: np.ndarray,
    diff: np.ndarray,
    n_boot: int,
    seed_token: str,
) -> float:
    """Site-cluster bootstrap lower 95% bound (5th percentile) for one paired difference vector."""
    if n_boot <= 0 or len(site_ids) == 0:
        return float("nan")
    uniq_s, inv = np.unique(site_ids, return_inverse=True)
    ns = len(uniq_s)
    if ns < 2:
        return float("nan")
    counts = np.bincount(inv, minlength=ns).astype(np.float64)
    w_s = np.bincount(inv, weights=weights, minlength=ns) / counts
    num_s = np.bincount(inv, weights=weights * diff, minlength=ns) / counts
    rng = np.random.default_rng(deterministic_seed(seed_token))
    idx_b = rng.integers(0, ns, size=(n_boot, ns))
    den_b = w_s[idx_b].sum(axis=1)
    num_b = num_s[idx_b].sum(axis=1)
    valid_b = den_b > 1e-12
    if not valid_b.any():
        return float("nan")
    vals = num_b[valid_b] / den_b[valid_b]
    return float(np.quantile(vals, 0.05))


def _concat_hidden_markers(
    hid_loci: Sequence[int],
    get_hidden_draws_fn: Any,
    n_rows: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Concatenate directly observed polarized hidden-marker draws across all hidden loci on one chromosome."""
    mats: list[np.ndarray] = []
    pfs: list[np.ndarray] = []
    for u in hid_loci:
        dm, pf = get_hidden_draws_fn(int(u))
        if dm.shape[1] > 0:
            mats.append(dm)
            pfs.append(pf)
    if not mats:
        return np.empty((n_rows, 0), dtype=np.int8), np.empty(0, dtype=np.float64)
    if len(mats) == 1:
        return mats[0], pfs[0]
    return np.hstack(mats), np.concatenate(pfs)


def _score_aligned_rotation_group(
    comm_id: str,
    source_kind: str,
    alignment_mode: str,
    best_group: list[tuple[int, bool]],
    rot_fold_entries: dict[int, dict[int, tuple[tuple[int, ...], BranchNomination]]],
    rot_fold_swaps: dict[int, dict[int, bool]],
    rot_hid_loci: dict[int, tuple[int, ...]],
    anchor_nom: BranchNomination,
    tested_chroms: tuple[int, ...],
    n_loci_total: int,
    max_loci_per_chrom: int,
    carrier_draws_all: np.ndarray,
    get_hidden_draws_fn: Any,
    get_excl_covs_fn: Any,
    cov_loco1_by_chrom: dict[int, np.ndarray],
    cov_loco1_pop_by_chrom: dict[int, np.ndarray],
    site_ids_all: np.ndarray,
    start_bundle: dict[str, Any],
    pid_by_col: Sequence[str],
    chrom_by_col: Sequence[int],
    *,
    n_boot: int = 400,
    seed_prefix: str = "s3",
) -> dict[str, Any]:
    """Fit early calibration on W_start and score directly observed hidden-chromosome markers.

    Evaluates BOTH `excl_all_tested_chroms` (when `22 - len(tested_chroms) >= 5`, otherwise
    marking `ancestry_excl_all_unavailable = True`) AND `single_chrom_loco`, including
    `M3_indep_assort` (matched population independent assortment) in both modes.
    """
    n_rows = carrier_draws_all.shape[0]
    n_folds = len(start_bundle["fold_disc_start"])
    cov_excl_all, cov_excl_pop = get_excl_covs_fn(tested_chroms)
    hid_by_chid = {
        c_hid: _concat_hidden_markers(rot_hid_loci[c_hid], get_hidden_draws_fn, n_rows)
        for c_hid, _ in best_group
    }

    def _score_with_cov_mode(mode_name: str, use_excl_all: bool) -> list[dict[str, Any]]:
        if use_excl_all and cov_excl_all is None:
            return []

        cal_models: dict[tuple[int, int], CalibratedFiveModels] = {}
        indep_models: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]] = {}
        for c_hid, _ in best_group:
            hid_draws_mat, hid_pref_vec = hid_by_chid[c_hid]
            if hid_draws_mat.shape[1] == 0:
                continue
            cov_use = cov_excl_all if use_excl_all else cov_loco1_by_chrom[c_hid]
            cov_pop_use = cov_excl_pop if use_excl_all else cov_loco1_pop_by_chrom[c_hid]
            assert cov_use is not None
            hid_cms_dummy = np.full(hid_draws_mat.shape[1], 100.0, dtype=np.float64)

            for f, (vis_cols, nm) in rot_fold_entries[c_hid].items():
                c_rows = start_bundle["fold_cal_start"][f]
                cal_models[(c_hid, f)] = fit_early_calibration_models(
                    nm,
                    carrier_draws_all[np.ix_(c_rows, vis_cols)],
                    hid_draws_mat[c_rows],
                    cov_use[c_rows],
                    hid_pref_vec,
                    hid_cms_dummy,
                    cross_chrom=True,
                )
                if cov_pop_use is not None:
                    mh = hid_draws_mat.shape[1]
                    b0_ia = np.zeros(mh, dtype=np.float64)
                    bc_ia = np.zeros((mh, cov_pop_use.shape[1]), dtype=np.float64)
                    for j in range(mh):
                        ok_j = hid_draws_mat[c_rows, j] >= 0
                        b0_ia[j], bc_ia[j] = fit_ridge_logistic_prior(
                            cov_pop_use[c_rows][ok_j],
                            hid_draws_mat[c_rows, j][ok_j].astype(np.float64),
                            float(hid_pref_vec[j]),
                            lam_coef=5.0,
                        )
                    indep_models[(c_hid, f)] = (b0_ia, bc_ia)

        if not cal_models:
            return []

        def _fmt_pat(c_idx: int) -> str:
            return f"chr{chrom_by_col[c_idx]}:{pid_by_col[c_idx]}"

        out_comps: list[dict[str, Any]] = []
        for comp in start_bundle["comparisons"]:
            cid = comp["comparison_id"]
            win_elapsed = comp["win_elapsed_yr"]
            req_wins = list(win_elapsed.keys())
            win_scores: dict[str, Any] = {}
            end_payload = None

            for wname in req_wins:
                elapsed = win_elapsed[wname]
                fam_rows_list = [
                    comp["fold_test_by_win"][f][wname]
                    for f in range(n_folds)
                    if len(comp["fold_test_by_win"][f][wname]) > 0
                ]
                if not fam_rows_list:
                    win_scores[wname] = {"adequate": False, "weaker_gain": None, "n_valid_families": 0}
                    continue
                all_test_rows = np.concatenate(fam_rows_list)
                n_te_tot = len(all_test_rows)
                row_pos = {int(r): i for i, r in enumerate(all_test_rows.tolist())}
                extra_ia = ("M3_indep_assort",) if indep_models else ()
                active_m = tuple(
                    nm_m for nm_m in (*ALT_MODEL_NAMES, *extra_ia, "M_branch")
                    if not (nm_m == "M3_recomb" and elapsed <= 0.0)
                )
                ll_sum = {nm_m: np.zeros(n_te_tot, dtype=np.float64) for nm_m in active_m}
                obs_tot = np.zeros(n_te_tot, dtype=np.int64)
                pa_acc = np.zeros(n_te_tot, dtype=np.float64)
                pb_acc = np.zeros(n_te_tot, dtype=np.float64)
                pc_acc = np.zeros(n_te_tot, dtype=np.float64)
                rot_cnt = np.zeros(n_te_tot, dtype=np.int64)

                is_end = (wname == "end")
                if is_end:
                    rot_offsets: dict[int, tuple[int, int]] = {}
                    off_cur = 0
                    for c_hid_c, _ in best_group:
                        mh_c = hid_by_chid[c_hid_c][0].shape[1]
                        rot_offsets[c_hid_c] = (off_cur, off_cur + mh_c)
                        off_cur += mh_c
                    ep_hid = np.full((n_te_tot, off_cur), -1, dtype=np.int8)
                    ep_preds = {nm_m: np.full((n_te_tot, off_cur), 0.5, dtype=np.float32) for nm_m in active_m}

                for c_hid, rot_swap in best_group:
                    hid_draws_mat, _ = hid_by_chid[c_hid]
                    if hid_draws_mat.shape[1] == 0:
                        continue
                    cov_use = cov_excl_all if use_excl_all else cov_loco1_by_chrom[c_hid]
                    cov_pop_use = cov_excl_pop if use_excl_all else cov_loco1_pop_by_chrom[c_hid]
                    assert cov_use is not None
                    for f, (vis_cols, nm) in rot_fold_entries[c_hid].items():
                        if (c_hid, f) not in cal_models:
                            continue
                        t_rows = comp["fold_test_by_win"][f][wname]
                        if len(t_rows) == 0:
                            continue
                        nt_rows = comp["fold_nt_by_win"][f][wname]
                        preds = predict_window_five_models(
                            nm,
                            cal_models[(c_hid, f)],
                            carrier_draws_all[np.ix_(nt_rows, vis_cols)] if len(nt_rows) > 0 else np.empty((0, len(vis_cols)), dtype=np.int8),
                            carrier_draws_all[np.ix_(t_rows, vis_cols)],
                            cov_use[t_rows],
                            elapsed_yr=elapsed,
                        )
                        if (c_hid, f) in indep_models and cov_pop_use is not None:
                            b0_ia, bc_ia = indep_models[(c_hid, f)]
                            preds["M3_indep_assort"] = np.clip(
                                sigmoid(b0_ia[None, :] + cov_pop_use[t_rows] @ bc_ia.T),
                                ERROR_RATE, 1.0 - ERROR_RATE,
                            )
                        hid_t = hid_draws_mat[t_rows]
                        obs_m = hid_t >= 0
                        n_obs_f = obs_m.sum(axis=1)
                        f_ll: dict[str, np.ndarray] = {}
                        for nm_m in active_m:
                            p_m = np.clip(preds[nm_m], 1e-6, 1.0 - 1e-6)
                            lp = np.where(hid_t == 1, np.log(p_m), np.where(hid_t == 0, np.log(1.0 - p_m), 0.0))
                            f_ll[nm_m] = np.where(n_obs_f > 0, lp.sum(axis=1) / np.maximum(n_obs_f, 1), np.nan)

                        sw = bool(rot_fold_swaps[c_hid][f]) ^ bool(rot_swap)
                        g_idxs = np.array([row_pos[int(r_id)] for r_id in t_rows.tolist()], dtype=np.int64)
                        pa_acc[g_idxs] += preds["p_b_vis"] if sw else preds["p_a_vis"]
                        pb_acc[g_idxs] += preds["p_a_vis"] if sw else preds["p_b_vis"]
                        pc_acc[g_idxs] += preds["p_core_vis"]
                        rot_cnt[g_idxs] += 1
                        pm = n_obs_f > 0
                        if pm.any():
                            gp = g_idxs[pm]
                            obs_tot[gp] += n_obs_f[pm]
                            for nm_m in active_m:
                                ll_sum[nm_m][gp] += f_ll[nm_m][pm] * n_obs_f[pm]
                        if is_end:
                            c0, c1 = rot_offsets[c_hid]
                            ep_hid[g_idxs, c0:c1] = hid_t
                            for nm_m in active_m:
                                ep_preds[nm_m][g_idxs, c0:c1] = preds[nm_m].astype(np.float32)

                fam_ll_p = {nm_m: np.where(obs_tot > 0, ll_sum[nm_m] / np.maximum(obs_tot, 1), np.nan) for nm_m in active_m}
                pa_m = np.where(rot_cnt > 0, pa_acc / np.maximum(rot_cnt, 1), 0.0)
                pb_m = np.where(rot_cnt > 0, pb_acc / np.maximum(rot_cnt, 1), 0.0)
                pc_m = np.where(rot_cnt > 0, pc_acc / np.maximum(rot_cnt, 1), 0.0)

                sc = score_window_branch_gains(
                    site_ids_all[all_test_rows], fam_ll_p, obs_tot, pa_m, pb_m, pc_m,
                    n_boot=n_boot if is_end else 0,
                    boot_seed_token=f"{seed_prefix}|{mode_name}|{comm_id}|{cid}|{wname}",
                )
                if "M3_indep_assort" in fam_ll_p and sc.get("adequate"):
                    valid = obs_tot > 0
                    sids_v = site_ids_all[all_test_rows][valid]
                    d_ia = fam_ll_p["M_branch"][valid] - fam_ll_p["M3_indep_assort"][valid]
                    ga_ia = site_equalized_gain(sids_v, pa_m[valid], d_ia)
                    gb_ia = site_equalized_gain(sids_v, pb_m[valid], d_ia)
                    sc["gain_a_vs_indep_assort"] = round(ga_ia, 6) if math.isfinite(ga_ia) else None
                    sc["gain_b_vs_indep_assort"] = round(gb_ia, 6) if math.isfinite(gb_ia) else None
                    if math.isfinite(ga_ia) and sc["gain_a_best"] is not None and ga_ia < sc["gain_a_best"]:
                        sc["gain_a_best"] = round(ga_ia, 6)
                        sc["best_alt_a"] = "M3_indep_assort"
                    if math.isfinite(gb_ia) and sc["gain_b_best"] is not None and gb_ia < sc["gain_b_best"]:
                        sc["gain_b_best"] = round(gb_ia, 6)
                        sc["best_alt_b"] = "M3_indep_assort"
                    if sc["gain_a_best"] is not None and sc["gain_b_best"] is not None:
                        sc["weaker_gain"] = round(min(sc["gain_a_best"], sc["gain_b_best"]), 6)
                    if is_end and n_boot > 0:
                        lo_ia_a = _boot_ci_lo_single_diff(
                            sids_v, pa_m[valid], d_ia, n_boot,
                            f"{seed_prefix}|{mode_name}|{comm_id}|{cid}|ia_a",
                        )
                        lo_ia_b = _boot_ci_lo_single_diff(
                            sids_v, pb_m[valid], d_ia, n_boot,
                            f"{seed_prefix}|{mode_name}|{comm_id}|{cid}|ia_b",
                        )
                        if math.isfinite(lo_ia_a) and (sc.get("ci_lo_95_a") is None or lo_ia_a < sc["ci_lo_95_a"]):
                            sc["ci_lo_95_a"] = round(lo_ia_a, 6)
                        if math.isfinite(lo_ia_b) and (sc.get("ci_lo_95_b") is None or lo_ia_b < sc["ci_lo_95_b"]):
                            sc["ci_lo_95_b"] = round(lo_ia_b, 6)

                win_scores[wname] = sc
                if is_end:
                    end_payload = {
                        "end_rows": all_test_rows,
                        "site_ids": site_ids_all[all_test_rows],
                        "hid_draws": ep_hid,
                        "preds": ep_preds,
                        "p_a_vis": pa_m,
                        "p_b_vis": pb_m,
                        "p_core_vis": pc_m,
                    }

            all_adeq = all(bool(win_scores[w].get("adequate", False)) for w in req_wins)
            end_s = win_scores["end"]
            wg_last = float(end_s["weaker_gain"]) if (all_adeq and end_s.get("weaker_gain") is not None) else None
            all_pos = all_adeq and all(
                (win_scores[w].get("core_gain") or -1.0) > 0.0
                and (win_scores[w].get("weaker_gain") or -1.0) > 0.0
                for w in req_wins
            )
            boot_pos = all_adeq and (end_s.get("ci_lo_95_a") or -1.0) > 0.0 and (end_s.get("ci_lo_95_b") or -1.0) > 0.0
            out_comps.append({
                "community_id": comm_id,
                "source_kind": source_kind,
                "alignment_mode": alignment_mode,
                "ancestry_mode": mode_name,
                "tested_chroms": list(tested_chroms),
                "n_tested_chroms": len(tested_chroms),
                "n_loci_total": n_loci_total,
                "max_loci_per_chrom": max_loci_per_chrom,
                "duration_yr": comp["duration_yr"],
                "comparison_id": cid,
                "start_bounds": list(comp["spec"].start_bounds),
                "end_bounds": list(comp["spec"].end_bounds),
                "n_rotations_aligned": len(best_group),
                "core_patterns": [_fmt_pat(c) for c in anchor_nom.core_cols],
                "ext_a_patterns": [_fmt_pat(c) for c in anchor_nom.ext_a_cols],
                "ext_b_patterns": [_fmt_pat(c) for c in anchor_nom.ext_b_cols],
                "all_adequate": all_adeq,
                "all_windows_positive": all_pos,
                "boot_positive": boot_pos,
                "weaker_gain_last": wg_last,
                "windows": win_scores,
                "end_payload": end_payload if all_adeq else None,
            })
        return out_comps

    comps_excl = _score_with_cov_mode("excl_all_tested_chroms", use_excl_all=True)
    comps_loco1 = _score_with_cov_mode("single_chrom_loco", use_excl_all=False)
    return {
        "nominated": True,
        "unalignable": False,
        "alignment_mode": alignment_mode,
        "ancestry_excl_all_unavailable": cov_excl_all is None,
        "comparisons_excl_all": comps_excl,
        "comparisons_single_chrom_loco": comps_loco1,
    }


def _evaluate_fixed_community(
    comm_id: str,
    source_kind: str,
    member_cols: tuple[int, ...],
    pat_chroms: np.ndarray,
    pat_mid_cms: np.ndarray,
    pat_priors: np.ndarray,
    pid_by_col: Sequence[str],
    carrier_draws_all: np.ndarray,
    get_hidden_draws_fn: Any,
    get_excl_covs_fn: Any,
    cov_loco1_by_chrom: dict[int, np.ndarray],
    cov_loco1_pop_by_chrom: dict[int, np.ndarray],
    site_ids_all: np.ndarray,
    start_bundle: dict[str, Any],
    *,
    min_aligned_folds: int = 4,
    n_boot: int = 400,
    seed_prefix: str = "s3",
) -> dict[str, Any]:
    """Evaluate a fixed cross-chromosome pattern set (2..22 chroms, multi-locus per chrom allowed)."""
    uniq_chroms = tuple(sorted({int(pat_chroms[c]) for c in member_cols}))
    excl_unavail = (22 - len(uniq_chroms)) < MIN_OUTSIDE_CHROMS_PCA
    if len(member_cols) < 5 or len(uniq_chroms) < 2:
        return {
            "nominated": False,
            "ancestry_excl_all_unavailable": excl_unavail,
            "comparisons_excl_all": [],
            "comparisons_single_chrom_loco": [],
        }

    n_folds = len(start_bundle["fold_disc_start"])
    max_misses = n_folds - min_aligned_folds

    # Fast fold-level K=2 pre-gate on full `member_cols` strictly inside W_start discovery folds
    # (same pre-gate verified at 100% recall / byte-identical across 1,600 end-to-end synth trials).
    full_cms = [float(pat_mid_cms[c]) for c in member_cols]
    full_pref = [float(pat_priors[c]) for c in member_cols]
    pre_misses = 0
    for f in range(n_folds):
        d_rows = start_bundle["fold_disc_start"][f]
        if len(d_rows) < 16:
            pre_misses += 1
            if pre_misses > max_misses:
                return {
                    "nominated": False,
                    "ancestry_excl_all_unavailable": excl_unavail,
                    "comparisons_excl_all": [],
                    "comparisons_single_chrom_loco": [],
                }
            continue
        full_d = carrier_draws_all[np.ix_(d_rows, member_cols)]
        full_cmps = prescreen_visible_components(full_d, z_pair_min=2.5)
        if not full_cmps or not discover_two_branch_splits(
            full_d,
            list(member_cols),
            full_cms,
            full_pref,
            z_pair_min=2.5,
            min_bic_gain=0.0,
            min_branch_chroms=4.0,
            precomputed_comps=full_cmps,
        ):
            pre_misses += 1
            if pre_misses > max_misses:
                return {
                    "nominated": False,
                    "ancestry_excl_all_unavailable": excl_unavail,
                    "comparisons_excl_all": [],
                    "comparisons_single_chrom_loco": [],
                }

    # Rotate hidden chromosome: hide ALL loci on `c_hid` together!
    rot_fold_entries: dict[int, dict[int, tuple[tuple[int, ...], BranchNomination]]] = {}
    rot_canonical_nom: dict[int, BranchNomination] = {}
    rot_fold_swaps: dict[int, dict[int, bool]] = {}
    rot_hid_loci: dict[int, tuple[int, ...]] = {}

    for c_hid in uniq_chroms:
        hid_cols = tuple(c for c in member_cols if int(pat_chroms[c]) == c_hid)
        vis_cols = tuple(c for c in member_cols if int(pat_chroms[c]) != c_hid)
        if len(vis_cols) < 4 or not hid_cols:
            continue
        vis_cms = [float(pat_mid_cms[c]) for c in vis_cols]
        vis_pref = [float(pat_priors[c]) for c in vis_cols]

        fold_best: dict[int, BranchNomination] = {}
        misses = 0
        for f in range(n_folds):
            d_rows = start_bundle["fold_disc_start"][f]
            if len(d_rows) < 16:
                misses += 1
                if misses > max_misses:
                    break
                continue
            vis_d = carrier_draws_all[np.ix_(d_rows, vis_cols)]
            comps = prescreen_visible_components(vis_d, z_pair_min=2.5)
            if not comps:
                misses += 1
                if misses > max_misses:
                    break
                continue
            noms = discover_two_branch_splits(
                vis_d, list(vis_cols), vis_cms, vis_pref,
                z_pair_min=2.5, min_bic_gain=0.0, min_branch_chroms=4.0,
                precomputed_comps=comps,
            )
            if noms:
                fold_best[f] = max(noms, key=lambda x: (x.bic_gain, len(x.comp_cols)))
            else:
                misses += 1
                if misses > max_misses:
                    break
        if len(fold_best) < min_aligned_folds:
            continue
        # Anchor on highest-BIC fold (deterministic tie-break by fold index)
        ref_f = max(fold_best, key=lambda f_k: (round(fold_best[f_k].bic_gain, 6), -f_k))
        ref_n = fold_best[ref_f]
        aligned: dict[int, tuple[tuple[int, ...], BranchNomination]] = {ref_f: (vis_cols, ref_n)}
        swaps = {ref_f: False}
        for f, nm in sorted(fold_best.items()):
            if f == ref_f:
                continue
            ok, sw = align_nomination_pair(ref_n, nm, require_common_ext=True)
            if ok:
                aligned[f] = (vis_cols, nm)
                swaps[f] = sw
        if len(aligned) >= min_aligned_folds:
            rot_fold_entries[c_hid] = aligned
            rot_canonical_nom[c_hid] = ref_n
            rot_fold_swaps[c_hid] = swaps
            rot_hid_loci[c_hid] = hid_cols

    if len(rot_canonical_nom) < 2:
        return {
            "nominated": False,
            "ancestry_excl_all_unavailable": excl_unavail,
            "comparisons_excl_all": [],
            "comparisons_single_chrom_loco": [],
        }

    # Cross-rotation alignment: shared markers (>= 3 chroms) or W_start discovery-carrier overlap (2 chroms)
    rots = sorted(rot_canonical_nom)
    best_group: list[tuple[int, bool]] = []
    alignment_mode = "shared_markers"
    for r_anc in rots:
        grp = [(r_anc, False)]
        for r_oth in rots:
            if r_oth == r_anc:
                continue
            ok, sw = align_nomination_pair(rot_canonical_nom[r_anc], rot_canonical_nom[r_oth], require_common_ext=True)
            if ok:
                grp.append((r_oth, sw))
        if len(grp) > len(best_group):
            best_group = grp

    if len(best_group) < 2:
        for i_a, c_anc in enumerate(rots):
            grp = [(c_anc, False)]
            for c_oth in rots[i_a + 1 :]:
                common_fs = sorted(set(rot_fold_entries[c_anc]) & set(rot_fold_entries[c_oth]))
                if len(common_fs) < min_aligned_folds:
                    continue
                votes: list[bool] = []
                for fv in common_fs:
                    vc_a, nm_a = rot_fold_entries[c_anc][fv]
                    vc_b, nm_b = rot_fold_entries[c_oth][fv]
                    ok_c, sw_c = align_rotations_by_discovery_carriers(
                        carrier_draws_all[start_bundle["fold_disc_start"][fv]], vc_a, nm_a, vc_b, nm_b,
                    )
                    if ok_c:
                        votes.append(sw_c ^ bool(rot_fold_swaps[c_anc][fv]) ^ bool(rot_fold_swaps[c_oth][fv]))
                if len(votes) >= min_aligned_folds and (sum(votes) == 0 or sum(votes) == len(votes)):
                    grp.append((c_oth, bool(votes[0])))
            if len(grp) > len(best_group):
                best_group = grp
                alignment_mode = "discovery_carrier_overlap_2chr"

    if len(best_group) < 2:
        return {
            "nominated": True,
            "unalignable": True,
            "ancestry_excl_all_unavailable": excl_unavail,
            "comparisons_excl_all": [],
            "comparisons_single_chrom_loco": [],
        }

    chr_cnts = Counter(int(pat_chroms[c]) for c in member_cols)
    return _score_aligned_rotation_group(
        comm_id=comm_id,
        source_kind=source_kind,
        alignment_mode=alignment_mode,
        best_group=best_group,
        rot_fold_entries=rot_fold_entries,
        rot_fold_swaps=rot_fold_swaps,
        rot_hid_loci=rot_hid_loci,
        anchor_nom=rot_canonical_nom[best_group[0][0]],
        tested_chroms=uniq_chroms,
        n_loci_total=len(member_cols),
        max_loci_per_chrom=max(chr_cnts.values()),
        carrier_draws_all=carrier_draws_all,
        get_hidden_draws_fn=get_hidden_draws_fn,
        get_excl_covs_fn=get_excl_covs_fn,
        cov_loco1_by_chrom=cov_loco1_by_chrom,
        cov_loco1_pop_by_chrom=cov_loco1_pop_by_chrom,
        site_ids_all=site_ids_all,
        start_bundle=start_bundle,
        pid_by_col=pid_by_col,
        chrom_by_col=pat_chroms.tolist(),
        n_boot=n_boot,
        seed_prefix=seed_prefix,
    )


def _s3_phase1_discover_fold(task: tuple[str, int, int]) -> dict[str, Any]:
    """Phase 1 worker: run 2-core cross-chrom community discovery for one (cell_name, sw, fold)."""
    assert _S3_CTX is not None
    ctx = _S3_CTX
    cell_name, sw, f = task
    cell = ctx["cells"][cell_name]
    d_rows = cell["by_start"][sw]["fold_disc_start"][f]
    if len(d_rows) < 16:
        return {"cell_name": cell_name, "sw": sw, "f": f, "counts": {}, "comms_g": []}
    elig_cols = cell["elig_cols"]
    comms_local = discover_cross_chrom_communities(
        ctx["carrier_draws_all"][np.ix_(d_rows, elig_cols)],
        cell["elig_chroms"],
        cell["elig_mid_cms"],
        z_pair_min=SCALE3_Z_PAIR_MIN,
        min_chroms=2,
        min_loci=5,
        max_loci=SCALE3_MAX_LOCI,
        min_same_chrom_cm=SCALE3_MIN_SAME_CHROM_CM,
        min_within_deg=2,
        jaccard_dedup=SCALE3_JACCARD_DEDUP,
        max_communities=None,
    )
    pat_chroms = ctx["pat_chroms"]
    counts: Counter[str] = Counter()
    comms_g: list[tuple[int, ...]] = []
    counts["blind_communities_proposed_5fold_sum"] += len(comms_local)
    for comm_l in comms_local:
        comm_g = tuple(sorted(int(elig_cols[i]) for i in comm_l))
        comms_g.append(comm_g)
        chr_cnts = Counter(int(pat_chroms[u]) for u in comm_g)
        n_ch = len(chr_cnts)
        if 2 <= n_ch <= 4:
            counts["blind_comms_2to4_chroms"] += 1
        elif 5 <= n_ch <= 12:
            counts["blind_comms_5to12_chroms"] += 1
        else:
            counts["blind_comms_13plus_chroms"] += 1
        if max(chr_cnts.values()) >= 2:
            counts["blind_comms_multi_locus_same_chrom"] += 1
    return {"cell_name": cell_name, "sw": sw, "f": f, "counts": dict(counts), "comms_g": comms_g}


def _s3_phase2_screen_shard(task: tuple[str, int, int, list[tuple[int, ...]]]) -> dict[str, Any]:
    """Phase 2 worker: full-comm K=2 pre-gate + per-hidden-chrom branch discovery on a community shard."""
    assert _S3_CTX is not None
    ctx = _S3_CTX
    cell_name, sw, f, comm_shard = task
    cell = ctx["cells"][cell_name]
    d_rows = cell["by_start"][sw]["fold_disc_start"][f]
    carrier_draws_all = ctx["carrier_draws_all"]
    pat_chroms = ctx["pat_chroms"]
    pat_mid_cms = ctx["pat_mid_cms"]
    pat_priors = ctx["pat_priors"]

    vis_nom_cache: dict[tuple[int, ...], BranchNomination | None] = {}
    n_full_splits = 0
    n_rot_fits = 0
    noms_out: list[tuple[int, int, tuple[int, ...], tuple[int, ...], BranchNomination]] = []

    for comm_g in comm_shard:
        # Full-community K=2 pre-gate strictly on W_start discovery fold f
        full_d = carrier_draws_all[np.ix_(d_rows, comm_g)]
        full_cmps = prescreen_visible_components(full_d, z_pair_min=2.5)
        if not full_cmps:
            continue
        full_noms = discover_two_branch_splits(
            full_d,
            list(comm_g),
            [float(pat_mid_cms[u]) for u in comm_g],
            [float(pat_priors[u]) for u in comm_g],
            z_pair_min=2.5,
            min_bic_gain=0.0,
            min_branch_chroms=4.0,
            precomputed_comps=full_cmps,
        )
        if not full_noms:
            continue
        n_full_splits += 1

        comm_chroms = sorted({int(pat_chroms[u]) for u in comm_g})
        for c_hid in comm_chroms:
            vis_cols = tuple(u for u in comm_g if int(pat_chroms[u]) != c_hid)
            if len(vis_cols) < 4:
                continue
            if vis_cols not in vis_nom_cache:
                n_rot_fits += 1
                vis_d = carrier_draws_all[np.ix_(d_rows, vis_cols)]
                comps = prescreen_visible_components(vis_d, z_pair_min=2.5)
                if not comps:
                    vis_nom_cache[vis_cols] = None
                else:
                    noms = discover_two_branch_splits(
                        vis_d,
                        list(vis_cols),
                        [float(pat_mid_cms[u]) for u in vis_cols],
                        [float(pat_priors[u]) for u in vis_cols],
                        z_pair_min=2.5,
                        min_bic_gain=0.0,
                        min_branch_chroms=4.0,
                        precomputed_comps=comps,
                    )
                    vis_nom_cache[vis_cols] = max(noms, key=lambda x: (x.bic_gain, len(x.comp_cols))) if noms else None
            best_n = vis_nom_cache[vis_cols]
            if best_n is not None:
                noms_out.append((c_hid, f, comm_g, vis_cols, best_n))

    return {
        "cell_name": cell_name,
        "sw": sw,
        "n_full_splits": n_full_splits,
        "n_rot_fits": n_rot_fits,
        "noms_out": noms_out,
    }


def _align_and_score_blind_noms(
    cell_name: str,
    sw: int,
    fold_noms_by_chid: dict[int, list[tuple[int, tuple[int, ...], tuple[int, ...], BranchNomination]]],
    pat_chroms: np.ndarray,
    pid_by_col: Sequence[str],
    carrier_draws_all: np.ndarray,
    get_hidden_draws_fn: Any,
    get_excl_covs_fn: Any,
    cov_loco1_by_chrom: dict[int, np.ndarray],
    cov_loco1_pop_by_chrom: dict[int, np.ndarray],
    site_ids_all: np.ndarray,
    start_bundle: dict[str, Any],
    *,
    min_aligned_folds: int = 4,
    n_boot: int = 400,
) -> tuple[Counter[str], list[dict[str, Any]], list[dict[str, Any]]]:
    """Align per-fold blind nominations across >= 4/5 folds & >= 2 hidden chroms, then score."""
    counts: Counter[str] = Counter()
    excl_hits: list[dict[str, Any]] = []
    loco1_hits: list[dict[str, Any]] = []

    # Cluster per-hidden-chrom fold nominations into ALL maximal >= 4/5-fold-aligned rotations
    aligned_rots: list[dict[str, Any]] = []
    for c_hid in sorted(fold_noms_by_chid):
        # Deduplicate identical splits inside the same fold keeping largest community context
        dedup_map: dict[tuple[int, tuple[int, ...], tuple[int, ...], tuple[int, ...]], tuple[int, tuple[int, ...], tuple[int, ...], BranchNomination]] = {}
        for f, comm_g, vis_cols, nm in fold_noms_by_chid[c_hid]:
            sig = (f, nm.core_cols, nm.ext_a_cols, nm.ext_b_cols)
            prev = dedup_map.get(sig)
            if prev is None or (len(comm_g), round(nm.bic_gain, 6)) > (len(prev[1]), round(prev[3].bic_gain, 6)):
                dedup_map[sig] = (f, comm_g, vis_cols, nm)
        entries = sorted(
            dedup_map.values(),
            key=lambda x: (-round(x[3].bic_gain, 6), -len(x[3].comp_cols), x[0], x[1]),
        )
        used = [False] * len(entries)
        for i_anc, (f0, comm0, vc0, nm0) in enumerate(entries):
            if used[i_anc]:
                continue
            chosen_idx: dict[int, int] = {f0: i_anc}
            chosen_sw: dict[int, bool] = {f0: False}
            for i_oth, (f1, comm1, vc1, nm1) in enumerate(entries):
                if used[i_oth] or f1 in chosen_idx:
                    continue
                ok, sw_b = align_nomination_pair(nm0, nm1, require_common_ext=True)
                if ok:
                    chosen_idx[f1] = i_oth
                    chosen_sw[f1] = sw_b
            if len(chosen_idx) < min_aligned_folds:
                continue
            for idx_u in chosen_idx.values():
                used[idx_u] = True
            fold_entries_r = {f_k: (entries[idx_u][2], entries[idx_u][3]) for f_k, idx_u in chosen_idx.items()}
            hid_sets = [
                {u for u in entries[idx_u][1] if int(pat_chroms[u]) == c_hid}
                for idx_u in chosen_idx.values()
            ]
            inter_h = set.intersection(*hid_sets)
            if inter_h:
                hid_loci = tuple(sorted(inter_h))
            else:
                cnt_h = Counter(u for hs in hid_sets for u in hs)
                hid_loci = tuple(sorted(u for u, cnt in cnt_h.items() if cnt >= max(len(chosen_idx) - 1, 2)))
            if not hid_loci:
                continue
            vis_union = set(nm0.comp_cols)
            all_loci = frozenset(vis_union | set(hid_loci))
            all_chroms = tuple(sorted({int(pat_chroms[u]) for u in all_loci}))
            mean_bic = float(np.mean([entries[idx_u][3].bic_gain for idx_u in chosen_idx.values()]))
            aligned_rots.append({
                "c_hid": c_hid,
                "canonical_nom": nm0,
                "fold_entries": fold_entries_r,
                "fold_swaps": chosen_sw,
                "hid_loci": hid_loci,
                "all_loci": all_loci,
                "all_chroms": all_chroms,
                "mean_bic": mean_bic,
            })

    if not aligned_rots:
        return counts, excl_hits, loco1_hits

    counts["blind_aligned_single_rotations"] += len(aligned_rots)
    aligned_rots.sort(key=lambda r: (-round(r["mean_bic"], 6), r["c_hid"], r["hid_loci"]))
    rot_used = [False] * len(aligned_rots)
    emitted_groups: list[tuple[str, list[tuple[int, bool]]]] = []

    # Pass 1: shared-marker cross-rotation alignment (>= 3 chroms)
    for i_anc, r_anc in enumerate(aligned_rots):
        if rot_used[i_anc]:
            continue
        grp_idx: list[tuple[int, bool]] = [(i_anc, False)]
        seen_c = {r_anc["c_hid"]}
        for i_oth, r_oth in enumerate(aligned_rots):
            if rot_used[i_oth] or r_oth["c_hid"] in seen_c:
                continue
            if r_anc["c_hid"] not in r_oth["all_chroms"] and r_oth["c_hid"] not in r_anc["all_chroms"]:
                continue
            ok, sw_b = align_nomination_pair(r_anc["canonical_nom"], r_oth["canonical_nom"], require_common_ext=True)
            if ok:
                grp_idx.append((i_oth, sw_b))
                seen_c.add(r_oth["c_hid"])
        if len(grp_idx) >= 2:
            for idx_r, _ in grp_idx:
                rot_used[idx_r] = True
            emitted_groups.append(("shared_markers", grp_idx))

    # Pass 2: 2-chromosome W_start discovery-carrier alignment fallback
    for i_anc, r_anc in enumerate(aligned_rots):
        if rot_used[i_anc] or len(r_anc["all_chroms"]) != 2:
            continue
        grp_idx = [(i_anc, False)]
        seen_c = {r_anc["c_hid"]}
        for i_oth, r_oth in enumerate(aligned_rots):
            if rot_used[i_oth] or r_oth["c_hid"] in seen_c or r_oth["all_chroms"] != r_anc["all_chroms"]:
                continue
            common_fs = sorted(set(r_anc["fold_entries"]) & set(r_oth["fold_entries"]))
            if len(common_fs) < min_aligned_folds:
                continue
            votes: list[bool] = []
            for fv in common_fs:
                vc_a, nm_a = r_anc["fold_entries"][fv]
                vc_b, nm_b = r_oth["fold_entries"][fv]
                ok_c, sw_c = align_rotations_by_discovery_carriers(
                    carrier_draws_all[start_bundle["fold_disc_start"][fv]], vc_a, nm_a, vc_b, nm_b,
                )
                if ok_c:
                    votes.append(sw_c ^ bool(r_anc["fold_swaps"][fv]) ^ bool(r_oth["fold_swaps"][fv]))
            if len(votes) >= min_aligned_folds and (sum(votes) == 0 or sum(votes) == len(votes)):
                grp_idx.append((i_oth, bool(votes[0])))
                seen_c.add(r_oth["c_hid"])
        if len(grp_idx) >= 2:
            for idx_r, _ in grp_idx:
                rot_used[idx_r] = True
            emitted_groups.append(("discovery_carrier_overlap_2chr", grp_idx))

    counts["blind_unpaired_rotations"] += sum(1 for u in rot_used if not u)

    for gi, (amode, grp_idx) in enumerate(emitted_groups):
        counts["blind_nominated_groups"] += 1
        counts["nominated"] += 1
        best_group = [(aligned_rots[idx_r]["c_hid"], sw_b) for idx_r, sw_b in grp_idx]
        rot_fold_entries = {aligned_rots[idx_r]["c_hid"]: aligned_rots[idx_r]["fold_entries"] for idx_r, _ in grp_idx}
        rot_fold_swaps = {aligned_rots[idx_r]["c_hid"]: aligned_rots[idx_r]["fold_swaps"] for idx_r, _ in grp_idx}
        rot_hid_loci = {aligned_rots[idx_r]["c_hid"]: aligned_rots[idx_r]["hid_loci"] for idx_r, _ in grp_idx}
        all_loci_g = sorted(set().union(*(aligned_rots[idx_r]["all_loci"] for idx_r, _ in grp_idx)))
        tested_chroms = tuple(sorted({int(pat_chroms[u]) for u in all_loci_g}))
        chr_cnts_g = Counter(int(pat_chroms[u]) for u in all_loci_g)
        res = _score_aligned_rotation_group(
            comm_id=f"blind_sw{sw}_g{gi:02d}",
            source_kind="blind_per_fold",
            alignment_mode=amode,
            best_group=best_group,
            rot_fold_entries=rot_fold_entries,
            rot_fold_swaps=rot_fold_swaps,
            rot_hid_loci=rot_hid_loci,
            anchor_nom=aligned_rots[grp_idx[0][0]]["canonical_nom"],
            tested_chroms=tested_chroms,
            n_loci_total=len(all_loci_g),
            max_loci_per_chrom=max(chr_cnts_g.values()),
            carrier_draws_all=carrier_draws_all,
            get_hidden_draws_fn=get_hidden_draws_fn,
            get_excl_covs_fn=get_excl_covs_fn,
            cov_loco1_by_chrom=cov_loco1_by_chrom,
            cov_loco1_pop_by_chrom=cov_loco1_pop_by_chrom,
            site_ids_all=site_ids_all,
            start_bundle=start_bundle,
            pid_by_col=pid_by_col,
            chrom_by_col=pat_chroms.tolist(),
            n_boot=n_boot,
            seed_prefix=f"{cell_name}|sw{sw}",
        )
        if res.get("ancestry_excl_all_unavailable"):
            counts["ancestry_excl_all_unavailable"] += 1
        for cr in res.get("comparisons_excl_all", []):
            counts[f"excl_eval_D{cr['duration_yr']}"] += 1
            if cr["all_adequate"]:
                counts[f"excl_adeq_D{cr['duration_yr']}"] += 1
                excl_hits.append(cr)
        for cr in res.get("comparisons_single_chrom_loco", []):
            counts[f"loco1_eval_D{cr['duration_yr']}"] += 1
            if cr["all_adequate"]:
                counts[f"loco1_adeq_D{cr['duration_yr']}"] += 1
                loco1_hits.append(cr)

    return counts, excl_hits, loco1_hits


def _s3_phase3_score_cell_sw(
    task: tuple[str, int, dict[int, list[tuple[int, tuple[int, ...], tuple[int, ...], BranchNomination]]]],
) -> dict[str, Any]:
    """Phase 3 worker: align/score blind nominations + evaluate ALL hierarchy nodes/intersections for (cell, sw)."""
    assert _S3_CTX is not None
    ctx = _S3_CTX
    cell_name, sw, fold_noms_by_chid = task
    cell = ctx["cells"][cell_name]
    sb = cell["by_start"][sw]

    carrier_draws_all: np.ndarray = ctx["carrier_draws_all"]
    pat_chroms: np.ndarray = ctx["pat_chroms"]
    pat_mid_cms: np.ndarray = ctx["pat_mid_cms"]
    pat_priors: np.ndarray = ctx["pat_priors"]
    pid_by_col: list[str] = ctx["pid_by_col"]
    cov_loco1_by_chrom: dict[int, np.ndarray] = ctx["cov_loco1_by_chrom"]
    cov_loco1_pop_by_chrom: dict[int, np.ndarray] = ctx["cov_loco1_pop_by_chrom"]
    site_ids_all: np.ndarray = ctx["site_ids_all"]

    excl_pca_cache: dict[tuple[int, ...], tuple[np.ndarray, np.ndarray] | None] = {}
    hidden_draws_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    def _get_excl_covs(tested_chroms: Sequence[int]) -> tuple[np.ndarray | None, np.ndarray | None]:
        key = tuple(sorted(set(int(c) for c in tested_chroms)))
        if key not in excl_pca_cache:
            rem = [c for c in CHROMS if c not in set(key)]
            if len(rem) < MIN_OUTSIDE_CHROMS_PCA:
                excl_pca_cache[key] = None
            else:
                pca_m = fit_loco_pca(ctx["packed"], ctx["tv"], ctx["ref_rows"], exclude_chroms=key, n_components=10)
                pcs_e, cov_e = project_pca_ridge(ctx["packed"], ctx["all_panel_rows"], pca_m)
                c_base = _standardize_cov(pcs_e, cov_e, ctx["cat_idx"], ctx["assay_dummies"], ctx["geo_dummies"])
                c_pop = _standardize_cov(pcs_e, cov_e, ctx["cat_idx"], ctx["assay_dummies"], ctx["geo_dummies"], ctx["pop_dummies"])
                excl_pca_cache[key] = (c_base, c_pop)
        res = excl_pca_cache[key]
        return (None, None) if res is None else res

    def _get_hidden_draws(pat_col_idx: int) -> tuple[np.ndarray, np.ndarray]:
        if pat_col_idx in hidden_draws_cache:
            return hidden_draws_cache[pat_col_idx]
        pid = pid_by_col[pat_col_idx]
        spec = ctx["two_copy_specs"].get(pid)
        if spec is not None and spec.get("kind") == "two_copy":
            d_raw = spec["draws"][ctx["perm"]].astype(np.int8, copy=False)
            p_bg = np.clip(spec["model"].theta[0], 1e-4, 1.0 - 1e-4).astype(np.float64)
            hidden_draws_cache[pat_col_idx] = (d_raw, p_bg)
            return hidden_draws_cache[pat_col_idx]
        if pid.startswith("lc:"):
            vid = pid.split(":", 1)[1]
            v_parts = ctx["lc_parts_by_vid"].get(vid, ())
            p_cols: list[int] = []
            p_prefs: list[float] = []
            seen_c: set[int] = set()
            for pv in v_parts:
                if pv in ctx["sld_by_vid"]:
                    cw, pw = ctx["sld_by_vid"][pv]
                    for col_v, pf_v in zip(cw, pw.tolist()):
                        if col_v not in seen_c:
                            seen_c.add(col_v)
                            p_cols.append(col_v)
                            p_prefs.append(float(pf_v))
            if p_cols:
                raw_d = single_draws(unpack_dosage(ctx["packed"], ctx["all_panel_rows"], np.array(p_cols, dtype=np.int64)))
                md = np.array([1 if pf < 0.5 else 0 for pf in p_prefs], dtype=np.int8)
                pol_d = polarize_minor_draws(raw_d, md)
                pref_m = np.clip(np.minimum(p_prefs, 1.0 - np.array(p_prefs)), 1e-4, 0.49)
                hidden_draws_cache[pat_col_idx] = (pol_d, pref_m)
                return hidden_draws_cache[pat_col_idx]
        hidden_draws_cache[pat_col_idx] = (
            np.empty((len(ctx["all_panel_rows"]), 0), dtype=np.int8),
            np.empty(0, dtype=np.float64),
        )
        return hidden_draws_cache[pat_col_idx]

    # 1. Align and score blind nominations from Phase 2
    counts, excl_hits, loco1_hits = _align_and_score_blind_noms(
        cell_name=cell_name,
        sw=sw,
        fold_noms_by_chid=fold_noms_by_chid,
        pat_chroms=pat_chroms,
        pid_by_col=pid_by_col,
        carrier_draws_all=carrier_draws_all,
        get_hidden_draws_fn=_get_hidden_draws,
        get_excl_covs_fn=_get_excl_covs,
        cov_loco1_by_chrom=cov_loco1_by_chrom,
        cov_loco1_pop_by_chrom=cov_loco1_pop_by_chrom,
        site_ids_all=site_ids_all,
        start_bundle=sb,
        n_boot=400,
    )

    # 2. ALL hierarchical.json nodes (TrackB + TrackA, 2..22 chroms) + ALL >= 5-locus pairwise intersections
    for cid_g, src_kind, gk in cell["named_sets"]:
        counts["named_sets_tested"] += 1
        res = _evaluate_fixed_community(
            comm_id=cid_g,
            source_kind=src_kind,
            member_cols=gk,
            pat_chroms=pat_chroms,
            pat_mid_cms=pat_mid_cms,
            pat_priors=pat_priors,
            pid_by_col=pid_by_col,
            carrier_draws_all=carrier_draws_all,
            get_hidden_draws_fn=_get_hidden_draws,
            get_excl_covs_fn=_get_excl_covs,
            cov_loco1_by_chrom=cov_loco1_by_chrom,
            cov_loco1_pop_by_chrom=cov_loco1_pop_by_chrom,
            site_ids_all=site_ids_all,
            start_bundle=sb,
            n_boot=400,
            seed_prefix=f"{cell_name}|sw{sw}",
        )
        if res.get("ancestry_excl_all_unavailable"):
            counts["ancestry_excl_all_unavailable"] += 1
        if res.get("nominated"):
            counts["named_nominated"] += 1
            counts["nominated"] += 1
        if res.get("unalignable"):
            counts["unalignable"] += 1
        for cr in res.get("comparisons_excl_all", []):
            counts[f"excl_eval_D{cr['duration_yr']}"] += 1
            if cr["all_adequate"]:
                counts[f"excl_adeq_D{cr['duration_yr']}"] += 1
                excl_hits.append(cr)
        for cr in res.get("comparisons_single_chrom_loco", []):
            counts[f"loco1_eval_D{cr['duration_yr']}"] += 1
            if cr["all_adequate"]:
                counts[f"loco1_adeq_D{cr['duration_yr']}"] += 1
                loco1_hits.append(cr)

    return {
        "cell_name": cell_name,
        "sw": sw,
        "counts": dict(counts),
        "excl_hits": excl_hits,
        "loco1_hits": loco1_hits,
    }


def _collect_hierarchy_sets(
    hier: dict[str, Any],
    hier_base: str,
    pid_to_col: dict[str, int],
    pat_chroms: np.ndarray,
) -> tuple[list[tuple[str, str, tuple[int, ...]]], dict[str, int]]:
    """Collect ALL unique >= 5-locus nodes across TrackB & TrackA (2..22 chroms) + ALL pairwise intersections."""
    dags = hier["module_h1_self_nesting_dags"]
    seen: dict[tuple[int, ...], tuple[str, str]] = {}
    node_col_sets: list[set[int]] = []
    n_nodes = 0
    for trk in ("TrackB", "TrackA"):
        key = f"{hier_base}_{trk}"
        if key not in dags:
            continue
        for nd in dags[key]["nodes"]:
            cols_nd = sorted({pid_to_col[p] for p in nd["pattern_ids"] if p in pid_to_col})
            if len(cols_nd) < 5:
                continue
            if len({int(pat_chroms[c]) for c in cols_nd}) < 2:
                continue
            gk = tuple(cols_nd)
            if gk not in seen:
                seen[gk] = (f"hier_{nd['node_id']}", f"hierarchy_{trk}")
                node_col_sets.append(set(cols_nd))
                n_nodes += 1

    # Add ALL unique >= 5-locus multi-parent pairwise intersections across distinct nodes
    inter_keys: set[tuple[int, ...]] = set()
    for s_a, s_b in combinations(node_col_sets, 2):
        ab = s_a & s_b
        if len(ab) < 5 or ab == s_a or ab == s_b:
            continue
        if len({int(pat_chroms[c]) for c in ab}) < 2:
            continue
        gk = tuple(sorted(ab))
        if gk not in seen:
            inter_keys.add(gk)

    for idx_i, gk in enumerate(sorted(inter_keys)):
        seen[gk] = (f"inter_{hier_base}_{idx_i:04d}", "hierarchy_intersection")

    ordered = [(seen[gk][0], seen[gk][1], gk) for gk in sorted(seen)]
    stats = {
        "n_unique_hierarchy_nodes_ge5": n_nodes,
        "n_unique_pairwise_intersections_ge5": len(inter_keys),
        "n_total_named_sets": len(ordered),
        "n_named_sets_gt17_chroms": sum(1 for _, _, gk in ordered if len({int(pat_chroms[c]) for c in gk}) > 17),
    }
    return ordered, stats


def run_scale3_blind_search(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
    biographies_json: Path,
    hierarchical_json: Path,
    *,
    workers: int = 12,
    n_perms_null: int = 999,
    pilot_sws: Sequence[int] | None = None,
) -> dict[str, Any]:
    """Run widened genome-wide blind Scale 3 cross-chromosome search + directly-observed Carpathian audit."""
    global _S3_CTX
    t0 = time.perf_counter()
    data, meta, digests = load_branch_inputs(
        store_dir, panel_dir, release_dir,
        biographies_json=biographies_json,
        hierarchical_json=hierarchical_json,
    )
    patterns = index_patterns(data.store)
    st = build_evolution_state(data, patterns, workers=workers)

    # Align EvolutionState (cohort.members order) cleanly to DatedPartition (panel_row order)
    perm = data.cohort.panel_rows.argsort()
    if not np.array_equal(data.cohort.panel_rows[perm], meta.panel_rows):
        raise ValueError("Panel-row alignment mismatch between EvolutionState and DatedPartition")
    p_mat_po = st.p_mat[perm]
    o_mat_po = st.o_mat[perm]

    all_entries = meta.all_entries
    row_to_idx = meta.row_to_idx
    all_panel_rows = meta.panel_rows
    cat_idx = np.array([row_to_idx[int(r[0])] for r in meta.cat_all], dtype=np.int64)
    ref_rows = np.array([int(r[0]) for r in meta.ref_all], dtype=np.int64)
    site_ids_all = np.array([meta.site_by_row[int(r[0])] for r in all_entries], dtype=np.int64)
    assay_all = np.array([meta.assay_by_row[int(r[0])] for r in all_entries], dtype=np.int8)
    region_all = np.array([meta.region_by_row[int(r[0])] for r in all_entries], dtype=np.int8)
    assay_dummies = np.column_stack([(assay_all == k).astype(np.float64) for k in (1, 2, 3)])
    geo_dummies = np.column_stack([(region_all == k).astype(np.float64) for k in (1, 2, 3, 4)])

    # Top-20 country dummies (strictly from catalog counts) for matched-population independent assortment
    cat_countries = Counter(meta.country_by_row[int(r[0])] for r in meta.cat_all)
    top_countries = [c for c, cnt in cat_countries.most_common(20) if c != "Unknown" and cnt >= 20]
    cty_list = [meta.country_by_row[int(r[0])] for r in all_entries]
    pop_dummies = np.column_stack([np.array([1.0 if x == tc else 0.0 for x in cty_list], dtype=np.float64) for tc in top_countries])

    folds_fit = meta.folds
    folds_held = build_site_family_folds(
        fit_all_entries=meta.fit_all + meta.ref_all,
        fit_rep_entries=meta.held_reps,
        catalog_entries=meta.cat_all,
        region_by_row=meta.region_by_row,
        assay_by_row=meta.assay_by_row,
        window_by_row=meta.window_by_row,
        n_folds=5,
        seed_tag="branches-held-folds-v1",
    )

    bundles = {
        "WE|fit|500": _build_window_index(row_to_idx, folds_fit, meta.fit_reps, meta.region_by_row, meta.window_by_row, "WestEurasia"),
        "WE|held|500": _build_window_index(row_to_idx, folds_held, meta.held_reps, meta.region_by_row, meta.window_by_row, "WestEurasia"),
        "GL|fit|500": _build_window_index(row_to_idx, folds_fit, meta.fit_reps, meta.region_by_row, meta.window_by_row, "Global"),
    }

    # Precompute single-chrom LOCO projections once across all 22 autosomes
    loco_suite = fit_loco_pca_suite(data.packed, data.tv, ref_rows, CHROMS, n_components=10)
    projections = project_chromosomes(data.packed, all_panel_rows, loco_suite, workers=workers)
    cov_loco1_by_chrom = {
        c: _standardize_cov(projections[c][0], projections[c][1], cat_idx, assay_dummies, geo_dummies)
        for c in CHROMS
    }
    cov_loco1_pop_by_chrom = {
        c: _standardize_cov(projections[c][0], projections[c][1], cat_idx, assay_dummies, geo_dummies, pop_dummies)
        for c in CHROMS
    }
    q_edges = np.quantile(cov_loco1_by_chrom[1][cat_idx, 0], [0.25, 0.50, 0.75])
    coarse_strata = (region_all.astype(np.int64) * 4 + np.digitize(cov_loco1_by_chrom[1][:, 0], q_edges)).astype(np.int64)

    # Pattern lookup structures for hidden markers (shared read-only across forked workers)
    sld_by_vid: dict[str, tuple[list[int], np.ndarray]] = {}
    for chrom, wins in patterns.windows.items():
        for w in wins:
            cols_w = [int(x) for x in w["cols"]]
            pref_w = np.asarray(w["p_ref"], dtype=np.float64)
            for vid in w["vids"]:
                sld_by_vid[vid] = (cols_w, pref_w)
    lc_parts_by_vid: dict[str, tuple[str, ...]] = {}
    for pm in st.patterns:
        if pm.pattern_id.startswith("lc:"):
            vid = pm.pattern_id.split(":", 1)[1]
            v = data.store.vertices.get(vid)
            if v is not None:
                lc_parts_by_vid[vid] = tuple(v.metadata.get("parts", ()))

    carrier_draws_all = np.where(o_mat_po, (p_mat_po >= 0.50).astype(np.int8), np.int8(-1))
    pat_chroms = np.asarray(st.pat_chroms, dtype=np.int64)
    pat_mid_cms = np.array([0.5 * (m.start_cm + m.end_cm) for m in st.patterns], dtype=np.float64)
    pat_priors = np.array([float(m.pi_global) for m in st.patterns], dtype=np.float64)
    pid_by_col = [m.pattern_id for m in st.patterns]
    pid_to_col = {m.pattern_id: m.idx for m in st.patterns}
    hier = json.loads(hierarchical_json.read_text(encoding="utf-8"))

    search_cells = (
        ("scale3_PoolR_WE_fit_500yr", "WestEurasia", "R", "WE|fit|500", "WestEurasia_PoolR"),
        ("scale3_PoolM_WE_fit_500yr", "WestEurasia", "M", "WE|fit|500", "WestEurasia_PoolM"),
        ("scale3_PoolM_WE_held_500yr", "WestEurasia", "M", "WE|held|500", "WestEurasia_PoolM"),
        ("scale3_PoolM_GL_fit_500yr", "Global", "M", "GL|fit|500", "Global_PoolM"),
    )

    pilot_filter = set(int(x) for x in pilot_sws) if pilot_sws else None
    cell_cfg: dict[str, dict[str, Any]] = {}
    cell_meta_stats: dict[str, dict[str, Any]] = {}
    tasks: list[tuple[str, int]] = []

    for cell_name, scope, pool, bkey, hier_base in search_cells:
        elig_cols = np.asarray(eligible_pattern_cols(st, scope, pool), dtype=np.int64)
        named_sets, named_stats = _collect_hierarchy_sets(hier, hier_base, pid_to_col, pat_chroms)
        by_start = bundles[bkey]["by_start"]
        active_sws = sorted(sw for sw in by_start if pilot_filter is None or sw in pilot_filter)
        cell_cfg[cell_name] = {
            "elig_cols": elig_cols,
            "elig_chroms": pat_chroms[elig_cols],
            "elig_mid_cms": pat_mid_cms[elig_cols],
            "named_sets": named_sets,
            "by_start": by_start,
        }
        cell_meta_stats[cell_name] = {
            "n_eligible_patterns": int(len(elig_cols)),
            "n_start_windows_evaluated": len(active_sws),
            "start_windows": active_sws,
            **named_stats,
        }
        for sw in active_sws:
            tasks.append((cell_name, sw))

    # Schedule heavier cells first for balanced parallel wall-clock time; aggregate deterministically!
    tasks.sort(key=lambda t: (-len(cell_cfg[t[0]]["named_sets"]), -len(cell_cfg[t[0]]["elig_cols"]), t[0], t[1]))

    cell_counts: dict[str, Counter[str]] = {c[0]: Counter() for c in search_cells}
    cell_excl_hits: dict[str, list[dict[str, Any]]] = {c[0]: [] for c in search_cells}
    cell_loco1_hits: dict[str, list[dict[str, Any]]] = {c[0]: [] for c in search_cells}

    p1_tasks: list[tuple[str, int, int]] = [
        (cn, sw, f)
        for cn, sw in sorted(tasks)
        for f in range(len(cell_cfg[cn]["by_start"][sw]["fold_disc_start"]))
    ]
    # Schedule heavier Global/PoolM folds first for tight parallel tail
    p1_tasks.sort(key=lambda t: (-len(cell_cfg[t[0]]["elig_cols"]), -len(cell_cfg[t[0]]["by_start"][t[1]]["fold_disc_start"][t[2]]), t))

    _S3_CTX = {
        "packed": data.packed,
        "tv": data.tv,
        "ref_rows": ref_rows,
        "all_panel_rows": all_panel_rows,
        "cat_idx": cat_idx,
        "assay_dummies": assay_dummies,
        "geo_dummies": geo_dummies,
        "pop_dummies": pop_dummies,
        "carrier_draws_all": carrier_draws_all,
        "pat_chroms": pat_chroms,
        "pat_mid_cms": pat_mid_cms,
        "pat_priors": pat_priors,
        "pid_by_col": pid_by_col,
        "cov_loco1_by_chrom": cov_loco1_by_chrom,
        "cov_loco1_pop_by_chrom": cov_loco1_pop_by_chrom,
        "site_ids_all": site_ids_all,
        "two_copy_specs": st.two_copy_specs,
        "perm": perm,
        "sld_by_vid": sld_by_vid,
        "lc_parts_by_vid": lc_parts_by_vid,
        "cells": cell_cfg,
    }
    try:
        mp_ctx = multiprocessing.get_context("fork")

        # Phase 1: Per-fold 2-core community discovery across all (cell, sw, fold)
        if workers <= 1 or len(p1_tasks) <= 1:
            p1_res = [_s3_phase1_discover_fold(t) for t in p1_tasks]
        else:
            with ProcessPoolExecutor(max_workers=min(workers, len(p1_tasks)), mp_context=mp_ctx) as ex:
                p1_res = list(ex.map(_s3_phase1_discover_fold, p1_tasks))

        # Build balanced Phase 2 shards (<= 120 communities/shard) so dense windows fan out across all cores!
        p2_shards: list[tuple[str, int, int, list[tuple[int, ...]]]] = []
        p1_res.sort(key=lambda r: (r["cell_name"], r["sw"], r["f"]))
        for r1 in p1_res:
            cn = r1["cell_name"]
            cell_counts[cn].update(r1["counts"])
            cg = r1["comms_g"]
            for i0 in range(0, len(cg), 120):
                p2_shards.append((cn, r1["sw"], r1["f"], cg[i0 : i0 + 120]))

        # Phase 2: Full-comm K=2 pre-gate + per-hidden-chrom branch discovery across balanced shards
        if workers <= 1 or len(p2_shards) <= 1:
            p2_res = [_s3_phase2_screen_shard(s) for s in p2_shards]
        else:
            with ProcessPoolExecutor(max_workers=min(workers, len(p2_shards)), mp_context=mp_ctx) as ex:
                p2_res = list(ex.map(_s3_phase2_screen_shard, p2_shards))

        noms_by_cell_sw: dict[tuple[str, int], dict[int, list[tuple[int, tuple[int, ...], tuple[int, ...], BranchNomination]]]] = {
            (cn, sw): defaultdict(list) for cn, sw in tasks
        }
        for r2 in p2_res:
            cn, sw = r2["cell_name"], r2["sw"]
            cell_counts[cn]["blind_full_comm_k2_splits"] += r2["n_full_splits"]
            cell_counts[cn]["blind_rotation_em_fits"] += r2["n_rot_fits"]
            tgt = noms_by_cell_sw[(cn, sw)]
            for c_hid, f, comm_g, vis_cols, best_n in r2["noms_out"]:
                tgt[c_hid].append((f, comm_g, vis_cols, best_n))

        # Phase 3: Cross-fold/rotation alignment, scoring, and ALL hierarchy nodes/intersections per (cell, sw)
        p3_tasks = [
            (cn, sw, dict(noms_by_cell_sw[(cn, sw)]))
            for cn, sw in tasks
        ]
        if workers <= 1 or len(p3_tasks) <= 1:
            raw_results = [_s3_phase3_score_cell_sw(t) for t in p3_tasks]
        else:
            with ProcessPoolExecutor(max_workers=min(workers, len(p3_tasks)), mp_context=mp_ctx) as ex:
                raw_results = list(ex.map(_s3_phase3_score_cell_sw, p3_tasks))
    finally:
        _S3_CTX = None

    # Deterministically aggregate Phase 3 worker outputs sorted by (cell_name, sw)
    raw_results.sort(key=lambda r: (r["cell_name"], r["sw"]))
    for res in raw_results:
        cn = res["cell_name"]
        cell_counts[cn].update(res["counts"])
        cell_excl_hits[cn].extend(res["excl_hits"])
        cell_loco1_hits[cn].extend(res["loco1_hits"])

    cell_summaries: dict[str, Any] = {}
    for cell_name, _, _, _, _ in search_cells:
        def _summarize_hits(hits_list: list[dict[str, Any]], tag: str) -> dict[str, Any]:
            by_d = {}
            for dur in ACTIVE_DURATIONS:
                dh = [h for h in hits_list if h["duration_yr"] == dur]
                dedup = []
                seen_s = set()
                for h in sorted(dh, key=lambda x: (-(x["weaker_gain_last"] or -999.0), x["community_id"], x["comparison_id"])):
                    sig = (
                        h["comparison_id"],
                        tuple(sorted(h["core_patterns"])),
                        frozenset((tuple(sorted(h["ext_a_patterns"])), tuple(sorted(h["ext_b_patterns"])))),
                    )
                    if sig in seen_s:
                        continue
                    seen_s.add(sig)
                    dedup.append(h)
                payloads = [h["end_payload"] for h in dedup if h.get("end_payload") is not None]
                emp = calibrate_empirical_null_999(payloads, coarse_strata, n_perms=n_perms_null, seed_token=f"s3|{cell_name}|{tag}|D{dur}")
                null_mx = [x for x in emp["maxima"] if x is not None]
                cleaned = []
                n_ap, n_bp, n_fw = 0, 0, 0
                for h in dedup:
                    wg = h["weaker_gain_last"]
                    p_emp = (1 + sum(1 for mx in null_mx if mx >= wg)) / (emp["n_perms"] + 1) if (wg is not None and emp["n_perms"] > 0) else 1.0
                    ok_all = bool(h["all_windows_positive"] and h["boot_positive"] and p_emp <= 0.05)
                    n_ap += int(h["all_windows_positive"])
                    n_bp += int(h["all_windows_positive"] and h["boot_positive"])
                    n_fw += int(ok_all)
                    hc = {k: v for k, v in h.items() if k != "end_payload"}
                    hc["p_fwer_emp999"] = round(p_emp, 4)
                    hc["passes_persistent_differentiation"] = ok_all
                    cleaned.append(hc)
                by_d[str(dur)] = {
                    "n_adequate_dedup": len(dedup),
                    "n_all_windows_positive": n_ap,
                    "n_boot_positive": n_bp,
                    "n_pass_fwer_0p05": n_fw,
                    "emp_null_999_summary": emp["maxima_summary"],
                    "top_candidates": cleaned[:10],
                }
            return by_d

        cell_summaries[cell_name] = {
            **cell_meta_stats[cell_name],
            "counts": dict(sorted(cell_counts[cell_name].items())),
            "excl_all_tested_chroms": _summarize_hits(cell_excl_hits[cell_name], "excl"),
            "single_chrom_loco": _summarize_hits(cell_loco1_hits[cell_name], "loco1"),
        }

    # Parent helper for dedicated Carpathian 11-member directly-observed hidden-allele audit
    def _get_excl_covs_parent(tested_chroms: Sequence[int]) -> tuple[np.ndarray | None, np.ndarray | None]:
        key = tuple(sorted(set(int(c) for c in tested_chroms)))
        rem = [c for c in CHROMS if c not in set(key)]
        if len(rem) < MIN_OUTSIDE_CHROMS_PCA:
            return None, None
        pca_m = fit_loco_pca(data.packed, data.tv, ref_rows, exclude_chroms=key, n_components=10)
        pcs_e, cov_e = project_pca_ridge(data.packed, all_panel_rows, pca_m)
        c_base = _standardize_cov(pcs_e, cov_e, cat_idx, assay_dummies, geo_dummies)
        c_pop = _standardize_cov(pcs_e, cov_e, cat_idx, assay_dummies, geo_dummies, pop_dummies)
        return c_base, c_pop

    hidden_draws_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    def _get_hidden_marker_draws_parent(pat_col_idx: int) -> tuple[np.ndarray, np.ndarray]:
        if pat_col_idx in hidden_draws_cache:
            return hidden_draws_cache[pat_col_idx]
        pid = pid_by_col[pat_col_idx]
        spec = st.two_copy_specs.get(pid)
        if spec is not None and spec.get("kind") == "two_copy":
            d_raw = spec["draws"][perm].astype(np.int8, copy=False)
            p_bg = np.clip(spec["model"].theta[0], 1e-4, 1.0 - 1e-4).astype(np.float64)
            hidden_draws_cache[pat_col_idx] = (d_raw, p_bg)
            return hidden_draws_cache[pat_col_idx]
        if pid.startswith("lc:"):
            vid = pid.split(":", 1)[1]
            p_cols, p_prefs = [], []
            seen_c: set[int] = set()
            for pv in lc_parts_by_vid.get(vid, ()):
                if pv in sld_by_vid:
                    cw, pw = sld_by_vid[pv]
                    for col_v, pf_v in zip(cw, pw.tolist()):
                        if col_v not in seen_c:
                            seen_c.add(col_v)
                            p_cols.append(col_v)
                            p_prefs.append(float(pf_v))
            if p_cols:
                raw_d = single_draws(unpack_dosage(data.packed, all_panel_rows, np.array(p_cols, dtype=np.int64)))
                md = np.array([1 if pf < 0.5 else 0 for pf in p_prefs], dtype=np.int8)
                pol_d = polarize_minor_draws(raw_d, md)
                pref_m = np.clip(np.minimum(p_prefs, 1.0 - np.array(p_prefs)), 1e-4, 0.49)
                hidden_draws_cache[pat_col_idx] = (pol_d, pref_m)
                return hidden_draws_cache[pat_col_idx]
        hidden_draws_cache[pat_col_idx] = (np.empty((len(all_panel_rows), 0), dtype=np.int8), np.empty(0, dtype=np.float64))
        return hidden_draws_cache[pat_col_idx]

    # Dedicated directly-observed hidden-allele Carpathian 11-member intersection & extension audit
    we_m_nodes = {n["node_id"]: n for n in hier["module_h1_self_nesting_dags"]["WestEurasia_PoolM_TrackB"]["nodes"]}
    target_ids = ("hpat_18ca330f7eb4", "hpat_289ae9d20de2", "hpat_ceda9937d8db")
    core6_id = "hpat_45081b20fea5"
    sets_3 = {nid: set(zip(we_m_nodes[nid]["chroms"], we_m_nodes[nid]["pattern_ids"])) for nid in target_ids}
    inter_11 = sorted(set.intersection(*sets_3.values()))
    inter_11_cols = [pid_to_col[p] for _, p in inter_11 if p in pid_to_col]
    inter_11_chroms = [c for c, p in inter_11 if p in pid_to_col]
    cov_ex11, cov_pop11 = _get_excl_covs_parent(inter_11_chroms)
    for col_i in inter_11_cols:
        _get_hidden_marker_draws_parent(col_i)

    win_all = np.array([meta.window_by_row[int(r[0])] for r in all_entries], dtype=np.int8)
    fit_mask = np.zeros(len(all_entries), dtype=bool)
    for r in meta.fit_reps:
        fit_mask[row_to_idx[int(r[0])]] = True
    we_mask = (region_all == 0)

    carpathian_direct_marker_scores: dict[str, Any] = {}
    if cov_ex11 is not None and cov_pop11 is not None:
        for w_idx, w_lbl in ((16, "[0,500)"), (17, "[500,1000)"), (18, "[1000,1500)")):
            wm = we_mask & (win_all == w_idx)
            cat_w = np.array([i for i in cat_idx.tolist() if wm[i]], dtype=np.int64)
            fit_w = np.where(wm & fit_mask)[0]
            if len(cat_w) < 30 or len(fit_w) < 16:
                continue
            gains_vs_ex11, gains_vs_pop, gains_vs_loco1 = [], [], []
            n_obs_total = 0
            for idx_k, (c_hid, pat_col) in enumerate(zip(inter_11_chroms, inter_11_cols)):
                hid_d, hid_pf = hidden_draws_cache[pat_col]
                if hid_d.shape[1] == 0:
                    continue
                other_cols = [c for j, c in enumerate(inter_11_cols) if j != idx_k]
                sub_o = p_mat_po[:, other_cols]
                fin_o = np.isfinite(sub_o)
                cnt_o = fin_o.sum(axis=1)
                x_other = np.where(cnt_o > 0, np.where(fin_o, sub_o, 0.0).sum(axis=1) / np.maximum(cnt_o, 1), 0.0)
                Z_l1 = cov_loco1_by_chrom[c_hid]
                ll_d_ex, ll_d_pop, ll_d_l1 = [], [], []
                for j in range(hid_d.shape[1]):
                    ok_c = hid_d[cat_w, j] >= 0
                    ok_t = hid_d[fit_w, j] >= 0
                    if int(ok_c.sum()) < 20 or int(ok_t.sum()) < 10:
                        continue
                    yc = hid_d[cat_w, j][ok_c].astype(np.float64)
                    yt = hid_d[fit_w, j][ok_t].astype(np.float64)
                    pf = float(hid_pf[j])
                    # M0_excl11 vs +core
                    b0, bc = fit_ridge_logistic_prior(cov_ex11[cat_w][ok_c], yc, pf, lam_coef=5.0)
                    p0 = predict_ridge_logistic(cov_ex11[fit_w][ok_t], b0, bc)
                    Z_ex_p = np.column_stack([cov_ex11, x_other])
                    b1, bc1 = fit_ridge_logistic_prior(Z_ex_p[cat_w][ok_c], yc, pf, lam_coef=5.0)
                    p1 = predict_ridge_logistic(Z_ex_p[fit_w][ok_t], b1, bc1)
                    # M3_indep_assort (matched population)
                    bp0, bpc = fit_ridge_logistic_prior(cov_pop11[cat_w][ok_c], yc, pf, lam_coef=5.0)
                    pp0 = predict_ridge_logistic(cov_pop11[fit_w][ok_t], bp0, bpc)
                    Z_pop_p = np.column_stack([cov_pop11, x_other])
                    bp1, bpc1 = fit_ridge_logistic_prior(Z_pop_p[cat_w][ok_c], yc, pf, lam_coef=5.0)
                    pp1 = predict_ridge_logistic(Z_pop_p[fit_w][ok_t], bp1, bpc1)
                    # Single-chrom LOCO
                    bl0, blc = fit_ridge_logistic_prior(Z_l1[cat_w][ok_c], yc, pf, lam_coef=5.0)
                    pl0 = predict_ridge_logistic(Z_l1[fit_w][ok_t], bl0, blc)
                    Z_l1_p = np.column_stack([Z_l1, x_other])
                    bl1, blc1 = fit_ridge_logistic_prior(Z_l1_p[cat_w][ok_c], yc, pf, lam_coef=5.0)
                    pl1 = predict_ridge_logistic(Z_l1_p[fit_w][ok_t], bl1, blc1)

                    def _ll(p_arr: np.ndarray) -> np.ndarray:
                        return np.where(yt == 1.0, np.log(p_arr), np.log(1.0 - p_arr))

                    ll_d_ex.append(float((_ll(p1) - _ll(p0)).mean()))
                    ll_d_pop.append(float((_ll(pp1) - _ll(pp0)).mean()))
                    ll_d_l1.append(float((_ll(pl1) - _ll(pl0)).mean()))
                    n_obs_total += int(ok_t.sum())
                if ll_d_ex:
                    gains_vs_ex11.append(float(np.mean(ll_d_ex)))
                    gains_vs_pop.append(float(np.mean(ll_d_pop)))
                    gains_vs_loco1.append(float(np.mean(ll_d_l1)))
            carpathian_direct_marker_scores[w_lbl] = {
                "n_fit_families": int(len(fit_w)),
                "n_direct_hidden_calls_scored": int(n_obs_total),
                "mean_ll_gain_vs_excl_all11_pca": round(float(np.mean(gains_vs_ex11)), 6) if gains_vs_ex11 else None,
                "mean_ll_gain_vs_matched_pop_indep_assort": round(float(np.mean(gains_vs_pop)), 6) if gains_vs_pop else None,
                "mean_ll_gain_vs_single_chrom_loco": round(float(np.mean(gains_vs_loco1)), 6) if gains_vs_loco1 else None,
                "n_chroms_positive_vs_excl_all11": int(sum(g > 0 for g in gains_vs_ex11)),
                "n_chroms_positive_vs_matched_pop": int(sum(g > 0 for g in gains_vs_pop)),
            }

    elapsed = time.perf_counter() - t0
    peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    return {
        "schema": "autosomal_branches_scale3_widened_v2",
        "search_specification": {
            "min_chroms": 2,
            "max_chroms": 22,
            "min_loci": 5,
            "max_loci": SCALE3_MAX_LOCI,
            "min_same_chrom_cm": SCALE3_MIN_SAME_CHROM_CM,
            "z_pair_min": SCALE3_Z_PAIR_MIN,
            "min_within_deg": 2,
            "jaccard_dedup": SCALE3_JACCARD_DEDUP,
            "max_communities_per_fold": None,
            "per_fold_independent_discovery": True,
            "all_hierarchy_nodes_and_pairwise_intersections": True,
            "pilot_start_windows": sorted(pilot_filter) if pilot_filter else None,
        },
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": __version__,
            "toolkit": data.versions,
        },
        "input_digests": digests,
        "fold_digests": {
            "fit_only": folds_fit.assignment_digest,
            "heldout_all": folds_held.assignment_digest,
        },
        "scale3_blind_search": cell_summaries,
        "carpathian_11_direct_marker_audit": {
            "core_6_id": core6_id,
            "source_nodes": list(target_ids),
            "n_intersection_chroms": len(inter_11_chroms),
            "n_outside_chroms_pca": 22 - len(set(inter_11_chroms)),
            "direct_hidden_allele_scores_WE_fit": carpathian_direct_marker_scores,
        },
        "diagnostics": {
            "elapsed_sec": round(elapsed, 2),
            "peak_rss_mib": round(peak_mib, 1),
            "workers": workers,
        },
    }


def _scale3_synth_worker(task: tuple[str, int, int, int]) -> dict[str, Any]:
    regime, seed, n_distractors, n_boot = task
    return simulate_scale3_end_to_end(
        regime,
        seed=seed,
        n_distractors=n_distractors,
        n_boot=n_boot,
    )


def run_scale3_synth_benchmark(
    *,
    n_sims: int = 200,
    seed_offset: int = 600000,
    n_distractors: int = 380,
    n_boot: int = 100,
    workers: int = 12,
) -> dict[str, Any]:
    """Run end-to-end blind Scale 3 discovery calibration across 8 multi-chrom regimes."""
    t0 = time.perf_counter()
    tasks: list[tuple[str, int, int, int]] = []
    for r_idx, regime in enumerate(SCALE3_SYNTH_REGIMES):
        for i in range(n_sims):
            seed = seed_offset + r_idx * 10000 + i
            tasks.append((regime, seed, n_distractors, n_boot))

    if workers <= 1 or len(tasks) <= 1:
        raw = [_scale3_synth_worker(t) for t in tasks]
    else:
        mp_ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=min(workers, len(tasks)), mp_context=mp_ctx) as ex:
            raw = list(ex.map(_scale3_synth_worker, tasks))

    by_reg: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in raw:
        by_reg[row["regime"]].append(row)

    regimes_out: dict[str, Any] = {}
    for regime in SCALE3_SYNTH_REGIMES:
        rows = sorted(by_reg[regime], key=lambda x: x["seed"])
        n = len(rows)
        wgs = [float(r["weaker_gain_last"]) for r in rows if r.get("weaker_gain_last") is not None]
        amodes = Counter(r.get("alignment_mode") for r in rows if r.get("nominated_aligned"))
        regimes_out[regime] = {
            "n_sims": n,
            "mean_communities_proposed_5folds": round(float(np.mean([r["n_communities_proposed_5folds"] for r in rows])), 3),
            "n_planted_in_any_community": sum(int(bool(r["planted_in_any_community"])) for r in rows),
            "planted_in_any_community_rate": round(sum(int(bool(r["planted_in_any_community"])) for r in rows) / max(n, 1), 4),
            "n_nominated_aligned": sum(int(bool(r["nominated_aligned"])) for r in rows),
            "nominated_aligned_rate": round(sum(int(bool(r["nominated_aligned"])) for r in rows) / max(n, 1), 4),
            "n_planted_recovered": sum(int(bool(r["planted_recovered"])) for r in rows),
            "planted_recovered_rate": round(sum(int(bool(r["planted_recovered"])) for r in rows) / max(n, 1), 4),
            "n_all_adequate": sum(int(bool(r["all_adequate"])) for r in rows),
            "all_adequate_rate": round(sum(int(bool(r["all_adequate"])) for r in rows) / max(n, 1), 4),
            "n_all_windows_positive": sum(int(bool(r["all_windows_positive"])) for r in rows),
            "all_windows_positive_rate": round(sum(int(bool(r["all_windows_positive"])) for r in rows) / max(n, 1), 4),
            "n_boot_positive": sum(int(bool(r["boot_positive"])) for r in rows),
            "boot_positive_rate": round(sum(int(bool(r["boot_positive"])) for r in rows) / max(n, 1), 4),
            "alignment_modes": dict(sorted(amodes.items())),
            "weaker_gain_last_summary": {
                "n_valid": len(wgs),
                "median": round(float(np.median(wgs)), 6) if wgs else None,
                "q25": round(float(np.quantile(wgs, 0.25)), 6) if wgs else None,
                "q75": round(float(np.quantile(wgs, 0.75)), 6) if wgs else None,
                "max": round(float(max(wgs)), 6) if wgs else None,
            },
        }

    elapsed = time.perf_counter() - t0
    peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    return {
        "schema": "autosomal_branches_scale3_synth_v1",
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": __version__,
        },
        "specification": {
            "n_sims_per_regime": n_sims,
            "n_regimes": len(SCALE3_SYNTH_REGIMES),
            "total_trials": len(tasks),
            "seed_offset": seed_offset,
            "n_distractors": n_distractors,
            "n_boot": n_boot,
            "discovery_z_pair_min": SCALE3_Z_PAIR_MIN,
            "min_same_chrom_cm": SCALE3_MIN_SAME_CHROM_CM,
            "min_within_deg": 2,
        },
        "regimes": regimes_out,
        "diagnostics": {
            "elapsed_sec": round(elapsed, 2),
            "peak_rss_mib": round(peak_mib, 1),
            "workers": workers,
        },
    }


def run_candidate_followups(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
    scan_json: Path,
    *,
    n_date_draws: int = 20,
    n_matched_controls: int = 5,
    max_candidates: int = 12,
    workers: int = 8,
) -> dict[str, Any]:
    """Run 20-draw dating resampling and matched same-chrom controls on top/passing scan candidates."""
    t0 = time.perf_counter()
    data, meta, digests = load_branch_inputs(store_dir, panel_dir, release_dir)
    scan = json.loads(scan_json.read_text(encoding="utf-8"))

    # Select all passing candidates + top adequate candidates across tiers
    selected: list[tuple[str, str, dict[str, Any]]] = []
    for tn, tv in sorted(scan.get("tiers", {}).items()):
        for dur_s, dv in sorted(tv.get("by_duration", {}).items()):
            for c in dv.get("top_candidates", []):
                if c.get("passes_persistent_differentiation") or c.get("all_windows_positive") or (
                    (c.get("weaker_gain_last") or -1.0) > 0.002 and c.get("all_adequate")
                ):
                    selected.append((tn, dur_s, c))
    selected.sort(key=lambda x: (not x[2].get("passes_persistent_differentiation", False), not x[2].get("all_windows_positive", False), -(x[2].get("weaker_gain_last") or -999.0), x[0], x[2]["unit_id"]))
    selected = selected[:max_candidates]

    if not selected:
        elapsed = time.perf_counter() - t0
        return {
            "schema": "autosomal_branches_followups_v1",
            "scan_json_sha256": file_sha256(scan_json),
            "n_candidates_selected": 0,
            "candidates": [],
            "diagnostics": {"elapsed_sec": round(elapsed, 2), "workers": workers},
        }

    all_entries = meta.all_entries
    row_to_idx = meta.row_to_idx
    all_panel_rows = meta.panel_rows
    cat_idx = np.array([row_to_idx[int(r[0])] for r in meta.cat_all], dtype=np.int64)
    ref_rows = np.array([int(r[0]) for r in meta.ref_all], dtype=np.int64)
    site_ids_all = np.array([meta.site_by_row[int(r[0])] for r in all_entries], dtype=np.int64)
    assay_all = np.array([meta.assay_by_row[int(r[0])] for r in all_entries], dtype=np.int8)
    region_all = np.array([meta.region_by_row[int(r[0])] for r in all_entries], dtype=np.int8)
    assay_dummies = np.column_stack([(assay_all == k).astype(np.float64) for k in (1, 2, 3)])
    geo_dummies = np.column_stack([(region_all == k).astype(np.float64) for k in (1, 2, 3, 4)])

    folds_fit = meta.folds
    folds_held = build_site_family_folds(
        fit_all_entries=meta.fit_all + meta.ref_all,
        fit_rep_entries=meta.held_reps,
        catalog_entries=meta.cat_all,
        region_by_row=meta.region_by_row,
        assay_by_row=meta.assay_by_row,
        window_by_row=meta.window_by_row,
        n_folds=5,
        seed_tag="branches-held-folds-v1",
    )

    needed_chroms = sorted({int(c["chrom"]) for _, _, c in selected})
    loco_suite = fit_loco_pca_suite(data.packed, data.tv, ref_rows, needed_chroms, n_components=10)
    projections = project_chromosomes(data.packed, all_panel_rows, loco_suite, workers=workers)
    markers_by_c = chromosome_markers(
        data.packed, ref_rows, {c: data.tv[c] for c in needed_chroms}, data.positions, data.regions, workers=workers,
    )
    patterns_fu = index_patterns(data.store)
    sld_mapped_fu = mapped_windows(patterns_fu, data.positions, data.regions)
    cov_by_c = {
        c: _standardize_cov(projections[c][0], projections[c][1], cat_idx, assay_dummies, geo_dummies)
        for c in needed_chroms
    }

    # Pre-draw `n_date_draws` calendar window assignments across all 13,152 individuals!
    rng_dates = np.random.default_rng(deterministic_seed("branches-dating-draws-20-v1"))
    drawn_win_maps: list[dict[int, int]] = []
    for _ in range(n_date_draws):
        wmap = {}
        for r in all_entries:
            prow = int(r[0])
            yr = meta.dating_by_row[prow].sample(rng_dates)
            wmap[prow] = grid_window_index(yr)
        drawn_win_maps.append(wmap)

    def _tier_params(tn: str) -> tuple[str, bool, bool, float]:
        scope = "Global" if "_GL_" in tn else "WestEurasia"
        is_held = "_held_" in tn
        use_1k = "_1000yr" in tn
        maf_cap = 0.25 if ("scale1b" in tn or "scale2" in tn) else 0.03
        return scope, is_held, use_1k, maf_cap

    def _eval_interval_on_comp(
        iv: TiledInterval,
        draws_iv: np.ndarray,
        cov_c: np.ndarray,
        bundle: dict[str, Any],
        target_cid: str,
        seed_tag: str,
    ) -> dict[str, Any]:
        for sw, sb in bundle["by_start"].items():
            matched = [cp for cp in sb["comparisons"] if cp["comparison_id"] == target_cid]
            if not matched:
                continue
            comp = matched[0]
            m = iv.n_markers
            n_folds = 5
            rot_fold_noms: dict[int, dict[int, BranchNomination]] = {}
            rot_canonical: dict[int, BranchNomination] = {}
            rot_swaps: dict[int, dict[int, bool]] = {}
            for rot in range(3):
                hid_idx = iv.blocks[rot]
                vis_idx = tuple(i for i in range(m) if i not in hid_idx)
                if len(vis_idx) < 4 or len(hid_idx) < 1:
                    continue
                v_cols = [iv.cols[i] for i in vis_idx]
                v_cms = [iv.cms[i] for i in vis_idx]
                v_pf = [iv.p_ref_minor[i] for i in vis_idx]
                fb: dict[int, BranchNomination] = {}
                misses = 0
                for f in range(n_folds):
                    dr = sb["fold_disc_start"][f]
                    if len(dr) < 16:
                        misses += 1
                        if misses > 1:
                            break
                        continue
                    vd = draws_iv[np.ix_(dr, vis_idx)]
                    cmps = prescreen_visible_components(vd, z_pair_min=2.5)
                    if not cmps:
                        misses += 1
                        if misses > 1:
                            break
                        continue
                    noms = discover_two_branch_splits(
                        vd, v_cols, v_cms, v_pf, z_pair_min=2.5, min_bic_gain=0.0,
                        min_branch_chroms=4.0, precomputed_comps=cmps,
                    )
                    if noms:
                        fb[f] = max(noms, key=lambda x: (x.bic_gain, len(x.comp_cols)))
                    else:
                        misses += 1
                        if misses > 1:
                            break
                if len(fb) < 4:
                    continue
                rf = min(fb)
                rn = fb[rf]
                al = {rf: rn}
                sws = {rf: False}
                for f, nm in fb.items():
                    if f == rf:
                        continue
                    ok, sw_b = align_nomination_pair(rn, nm, require_common_ext=True)
                    if ok:
                        al[f] = nm
                        sws[f] = sw_b
                if len(al) >= 4:
                    rot_fold_noms[rot] = al
                    rot_canonical[rot] = rn
                    rot_swaps[rot] = sws
            if len(rot_canonical) < 2:
                return {"nominated": False, "all_adequate": False, "all_windows_positive": False, "weaker_gain_last": None}
            rots = sorted(rot_canonical)
            best_g: list[tuple[int, bool]] = []
            for ra in rots:
                g = [(ra, False)]
                for ro in rots:
                    if ro != ra:
                        ok, sw_b = align_nomination_pair(rot_canonical[ra], rot_canonical[ro], require_common_ext=True)
                        if ok:
                            g.append((ro, sw_b))
                if len(g) > len(best_g):
                    best_g = g
            if len(best_g) < 2:
                return {"nominated": True, "all_adequate": False, "all_windows_positive": False, "weaker_gain_last": None}

            p_arr = np.asarray(iv.p_ref_minor, dtype=np.float64)
            c_arr = np.asarray(iv.cms, dtype=np.float64)
            cals = {}
            for rot, _ in best_g:
                hi = iv.blocks[rot]
                vi = tuple(i for i in range(m) if i not in hi)
                for f, nm in rot_fold_noms[rot].items():
                    cr = sb["fold_cal_start"][f]
                    cals[(rot, f)] = fit_early_calibration_models(
                        nm, draws_iv[np.ix_(cr, vi)], draws_iv[np.ix_(cr, hi)],
                        cov_c[cr], p_arr[list(hi)], c_arr[list(hi)],
                    )
            w_scores = {}
            for wn, el in comp["win_elapsed_yr"].items():
                frl = [comp["fold_test_by_win"][f][wn] for f in range(n_folds) if len(comp["fold_test_by_win"][f][wn]) > 0]
                if not frl:
                    w_scores[wn] = {"adequate": False, "weaker_gain": None}
                    continue
                atr = np.concatenate(frl)
                rp = {int(r): i for i, r in enumerate(atr.tolist())}
                act_m = tuple(nm_m for nm_m in (*ALT_MODEL_NAMES, "M_branch") if not (nm_m == "M3_recomb" and el <= 0.0))
                lls = {nm_m: np.zeros(len(atr), dtype=np.float64) for nm_m in act_m}
                ob = np.zeros(len(atr), dtype=np.int64)
                pa = np.zeros(len(atr), dtype=np.float64)
                pb = np.zeros(len(atr), dtype=np.float64)
                pc = np.zeros(len(atr), dtype=np.float64)
                rc = np.zeros(len(atr), dtype=np.int64)
                for rot, rsw in best_g:
                    hi = iv.blocks[rot]
                    vi = tuple(i for i in range(m) if i not in hi)
                    for f, nm in rot_fold_noms[rot].items():
                        tr = comp["fold_test_by_win"][f][wn]
                        if len(tr) == 0:
                            continue
                        ntr = comp["fold_nt_by_win"][f][wn]
                        pr = predict_window_five_models(
                            nm, cals[(rot, f)],
                            draws_iv[np.ix_(ntr, vi)] if len(ntr) > 0 else np.empty((0, len(vi)), dtype=np.int8),
                            draws_iv[np.ix_(tr, vi)], cov_c[tr], elapsed_yr=el,
                        )
                        fll, fno = per_family_log_probs(draws_iv[np.ix_(tr, hi)], pr)
                        sw_f = bool(rot_swaps[rot][f]) ^ bool(rsw)
                        gi = np.array([rp[int(x)] for x in tr.tolist()], dtype=np.int64)
                        pa[gi] += pr["p_b_vis"] if sw_f else pr["p_a_vis"]
                        pb[gi] += pr["p_a_vis"] if sw_f else pr["p_b_vis"]
                        pc[gi] += pr["p_core_vis"]
                        rc[gi] += 1
                        pm = fno > 0
                        if pm.any():
                            ob[gi[pm]] += fno[pm]
                            for nm_m in act_m:
                                lls[nm_m][gi[pm]] += fll[nm_m][pm] * fno[pm]
                flp = {nm_m: np.where(ob > 0, lls[nm_m] / np.maximum(ob, 1), np.nan) for nm_m in act_m}
                w_scores[wn] = score_window_branch_gains(
                    site_ids_all[atr], flp, ob,
                    np.where(rc > 0, pa / np.maximum(rc, 1), 0.0),
                    np.where(rc > 0, pb / np.maximum(rc, 1), 0.0),
                    np.where(rc > 0, pc / np.maximum(rc, 1), 0.0),
                    n_boot=0, boot_seed_token=seed_tag,
                )
            all_ad = all(bool(w_scores[w].get("adequate")) for w in comp["win_elapsed_yr"])
            all_pos = all_ad and all(
                (w_scores[w].get("core_gain") or -1.0) > 0.0 and (w_scores[w].get("weaker_gain") or -1.0) > 0.0
                for w in comp["win_elapsed_yr"]
            )
            wg = w_scores["end"].get("weaker_gain") if all_ad else None
            return {"nominated": True, "all_adequate": all_ad, "all_windows_positive": all_pos, "weaker_gain_last": wg}
        return {"nominated": False, "all_adequate": False, "all_windows_positive": False, "weaker_gain_last": None}

    cand_reports = []
    for tn, dur_s, c in selected:
        chrom = int(c["chrom"])
        scope, is_held, use_1k, maf_cap = _tier_params(tn)
        folds_use = folds_held if is_held else folds_fit
        reps_use = meta.held_reps if is_held else meta.fit_reps

        # Reconstruct exact tiled interval, archived cluster, or Scale 2 span on this chromosome
        m_list = [mk for mk in markers_by_c[chrom] if mk.maf < maf_cap]
        mk_by_col = {mk.col: mk for mk in markers_by_c[chrom]}
        ivs = [
            iv for iv in tile_reference_markers(chrom, m_list, width_cm=LOCAL_INTERVAL_CM, offset_cm=LOCAL_HALF_OFFSET_CM)
            if iv.n_rotations_with_min_visible(4, 1) >= 2
        ]
        iv_map = {iv.interval_id: iv for iv in ivs}
        target_iv = iv_map.get(c["unit_id"])
        if target_iv is None and c["unit_id"].startswith("rcl_"):
            for cl in patterns_fu.clusters[chrom]:
                if cl.cluster_id == c["unit_id"]:
                    target_iv = TiledInterval(
                        interval_id=cl.cluster_id, chrom=chrom, grid=0, bin_index=0, region_side=0,
                        start_cm=cl.start_cm, end_cm=cl.end_cm,
                        cols=tuple(int(x) for x in cl.cols.tolist()),
                        bps=tuple(int(x) for x in cl.bps.tolist()),
                        cms=tuple(float(x) for x in cl.cms.tolist()),
                        p_ref_minor=tuple(float(x) for x in cl.p_ref_minor.tolist()),
                        minor_draws=tuple(int(x) for x in cl.minor_draws.tolist()),
                        blocks=partition_three_blocks(cl.n_markers),
                    )
                    break
        if target_iv is None and c["unit_id"].startswith("s2_"):
            sld_unm = [w for w in sld_mapped_fu[chrom] if not in_masked_region(chrom, w["start_bp"], w["end_bp"])]
            for i_w, ws in enumerate(sld_unm):
                grp = [i_w]
                for j_w in range(i_w + 1, len(sld_unm)):
                    we = sld_unm[j_w]
                    if we["side"] != ws["side"] or we["end_cm"] - ws["start_cm"] > LONGER_MAX_SPAN_CM + 1e-9:
                        break
                    grp.append(j_w)
                if len(grp) >= 3 and f"s2_c{chrom:02d}_w{i_w:04d}_n{len(grp)}" == c["unit_id"]:
                    w_blks = partition_three_blocks(len(grp))
                    s_cols, s_bps, s_cms, s_pref, s_md = [], [], [], [], []
                    m_blks = []
                    cur_o = 0
                    for wb in w_blks:
                        bi = []
                        for wi_l in wb:
                            w = sld_unm[grp[wi_l]]
                            all_p = np.vstack([w["p_ref"][None, :], w["seq"]])
                            contrast = all_p.max(axis=0) - all_p.min(axis=0)
                            cj = [j for j in range(len(w["cols"])) if int(w["cols"][j]) in mk_by_col and float(contrast[j]) >= 0.25]
                            cj.sort(key=lambda j: (-float(contrast[j]), int(w["cols"][j])))
                            for j in sorted(cj[:8]):
                                mk = mk_by_col[int(w["cols"][j])]
                                s_cols.append(mk.col)
                                s_bps.append(mk.bp)
                                s_cms.append(mk.cm)
                                s_pref.append(mk.maf)
                                s_md.append(mk.minor_draw)
                                bi.append(cur_o)
                                cur_o += 1
                        m_blks.append(tuple(bi))
                    if cur_o >= 6 and all(len(b) > 0 for b in m_blks):
                        target_iv = TiledInterval(
                            interval_id=c["unit_id"], chrom=chrom, grid=0, bin_index=i_w, region_side=ws["side"],
                            start_cm=ws["start_cm"], end_cm=sld_unm[grp[-1]]["end_cm"],
                            cols=tuple(s_cols), bps=tuple(s_bps), cms=tuple(s_cms),
                            p_ref_minor=tuple(s_pref), minor_draws=tuple(s_md),
                            blocks=(m_blks[0], m_blks[1], m_blks[2]),
                        )
                    break
        if target_iv is None:
            cand_reports.append({
                "tier": tn, "duration_yr": int(dur_s), "unit_id": c["unit_id"],
                "comparison_id": c["comparison_id"], "status": "unit_not_found",
            })
            continue

        # Unpack candidate interval draws
        _, draws_cand = minor_draw_matrix(data.packed, all_panel_rows, [mk_by_col[col] for col in target_iv.cols])
        cand_cr = float((draws_cand >= 0).mean())
        cand_maf = float(np.mean(target_iv.p_ref_minor))
        cand_span = float(target_iv.end_cm - target_iv.start_cm)

        # 1. 20-draw dating-distribution resampling sensitivity
        draw_res = []
        for di, wmap in enumerate(drawn_win_maps):
            b_draw = _build_window_index(row_to_idx, folds_use, reps_use, meta.region_by_row, wmap, scope, use_1000yr=use_1k)
            dr = _eval_interval_on_comp(target_iv, draws_cand, cov_by_c[chrom], b_draw, c["comparison_id"], f"dd|{di}")
            draw_res.append(dr)
        wgs = [x["weaker_gain_last"] for x in draw_res if x["weaker_gain_last"] is not None]

        # 2. Matched same-chromosome control intervals (>= 2 cM away, matched on length, M, MAF, call rate)
        cand_pool = [
            iv for iv in ivs
            if iv.interval_id != target_iv.interval_id
            and (iv.end_cm < target_iv.start_cm - 2.0 or iv.start_cm > target_iv.end_cm + 2.0)
        ]
        cand_pool.sort(
            key=lambda iv: (
                abs(iv.n_markers - target_iv.n_markers) / max(target_iv.n_markers, 1)
                + abs(float(np.mean(iv.p_ref_minor)) - cand_maf) / max(cand_maf, 0.01)
                + abs((iv.end_cm - iv.start_cm) - cand_span) / max(cand_span, 0.1),
                iv.interval_id,
            )
        )
        # Pick non-overlapping controls with closest call rate among top 15 map/MAF matches
        shortlist = cand_pool[:15]
        scored_ctrl_cands = []
        for iv_c in shortlist:
            _, d_c = minor_draw_matrix(data.packed, all_panel_rows, [mk_by_col[col] for col in iv_c.cols])
            cr_c = float((d_c >= 0).mean())
            dist = (
                abs(iv_c.n_markers - target_iv.n_markers) / max(target_iv.n_markers, 1)
                + abs(float(np.mean(iv_c.p_ref_minor)) - cand_maf) / max(cand_maf, 0.01)
                + abs(cr_c - cand_cr) / max(cand_cr, 0.05)
            )
            scored_ctrl_cands.append((dist, iv_c, d_c, cr_c))
        scored_ctrl_cands.sort(key=lambda x: (x[0], x[1].interval_id))
        b_orig = _build_window_index(row_to_idx, folds_use, reps_use, meta.region_by_row, meta.window_by_row, scope, use_1000yr=use_1k)
        ctrl_out = []
        for dist, iv_c, d_c, cr_c in scored_ctrl_cands[:n_matched_controls]:
            cr_res = _eval_interval_on_comp(iv_c, d_c, cov_by_c[chrom], b_orig, c["comparison_id"], f"ctrl|{iv_c.interval_id}")
            ctrl_out.append({
                "control_id": iv_c.interval_id,
                "n_markers": iv_c.n_markers,
                "mean_maf": round(float(np.mean(iv_c.p_ref_minor)), 4),
                "mean_call_rate": round(cr_c, 4),
                "match_distance": round(dist, 4),
                **cr_res,
            })

        cand_reports.append({
            "tier": tn,
            "duration_yr": int(dur_s),
            "unit_id": c["unit_id"],
            "chrom": chrom,
            "comparison_id": c["comparison_id"],
            "point_weaker_gain_last": c.get("weaker_gain_last"),
            "point_all_windows_positive": c.get("all_windows_positive"),
            "dating_20_draws": {
                "n_draws": n_date_draws,
                "n_nominated": sum(int(x["nominated"]) for x in draw_res),
                "n_adequate": sum(int(x["all_adequate"]) for x in draw_res),
                "n_all_windows_positive": sum(int(x["all_windows_positive"]) for x in draw_res),
                "n_positive_end_gain": sum(1 for x in wgs if x > 0.0),
                "median_weaker_gain": round(float(np.median(wgs)), 6) if wgs else None,
                "min_weaker_gain": round(float(min(wgs)), 6) if wgs else None,
                "max_weaker_gain": round(float(max(wgs)), 6) if wgs else None,
            },
            "matched_same_chrom_controls": ctrl_out,
        })

    elapsed = time.perf_counter() - t0
    peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    return {
        "schema": "autosomal_branches_followups_v1",
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": __version__,
            "toolkit": data.versions,
        },
        "input_digests": digests,
        "scan_json_sha256": file_sha256(scan_json),
        "n_candidates_selected": len(cand_reports),
        "candidates": cand_reports,
        "diagnostics": {
            "elapsed_sec": round(elapsed, 2),
            "peak_rss_mib": round(peak_mib, 1),
            "workers": workers,
        },
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Scale 3 widened blind cross-chromosome search, synthetic calibration, and post-scan controls.")
    ap.add_argument("--mode", choices=("scale3", "scale3_synth", "followups"), required=True)
    ap.add_argument("--store", type=Path, default=None)
    ap.add_argument("--panel-dir", type=Path, default=None)
    ap.add_argument("--release-dir", type=Path, default=None)
    ap.add_argument("--biographies-json", type=Path, default=None)
    ap.add_argument("--hierarchical-json", type=Path, default=None)
    ap.add_argument("--scan-json", type=Path, default=None)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--n-perms-null", type=int, default=999)
    ap.add_argument("--n-date-draws", type=int, default=20)
    ap.add_argument("--n-sims", type=int, default=200)
    ap.add_argument("--seed-offset", type=int, default=600000)
    ap.add_argument("--n-distractors", type=int, default=380)
    ap.add_argument("--pilot-sw", type=str, default=None, help="Optional comma-separated start_win indices for a fast real-data pilot.")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)

    if args.mode == "scale3":
        if any(x is None for x in (args.store, args.panel_dir, args.release_dir, args.biographies_json, args.hierarchical_json)):
            raise SystemExit("--store, --panel-dir, --release-dir, --biographies-json, and --hierarchical-json are required for --mode scale3")
        pilot_sws = [int(x.strip()) for x in args.pilot_sw.split(",") if x.strip()] if args.pilot_sw else None
        report = run_scale3_blind_search(
            store_dir=args.store,
            panel_dir=args.panel_dir,
            release_dir=args.release_dir,
            biographies_json=args.biographies_json,
            hierarchical_json=args.hierarchical_json,
            workers=args.workers,
            n_perms_null=args.n_perms_null,
            pilot_sws=pilot_sws,
        )
    elif args.mode == "scale3_synth":
        report = run_scale3_synth_benchmark(
            n_sims=args.n_sims,
            seed_offset=args.seed_offset,
            n_distractors=args.n_distractors,
            workers=args.workers,
        )
    else:
        if any(x is None for x in (args.store, args.panel_dir, args.release_dir, args.scan_json)):
            raise SystemExit("--store, --panel-dir, --release-dir, and --scan-json are required for --mode followups")
        report = run_candidate_followups(
            store_dir=args.store,
            panel_dir=args.panel_dir,
            release_dir=args.release_dir,
            scan_json=args.scan_json,
            n_date_draws=args.n_date_draws,
            workers=args.workers,
        )

    diag = report["diagnostics"]
    canonical = {k: v for k, v in report.items() if k != "diagnostics"}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(canonical) + "\n", encoding="utf-8")
    print(
        f"[{args.mode}] wrote {args.out} ({args.out.stat().st_size} bytes, "
        f"sha256={file_sha256(args.out)}, elapsed={diag['elapsed_sec']}s, "
        f"peak_rss={diag['peak_rss_mib']} MiB)",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
