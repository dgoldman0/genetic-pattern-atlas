"""Full multi-scale empirical scan, FWER null calibration, and robustness controls
for `audits/AUTOSOMAL_BRANCHES_DESIGN.md` (including frozen Option A & Option C tiers).

Evaluates five frozen tracks read-only on `atlas-catalog` (`91f503e7...`):
- Scale 1a (primary verbatim): Dual-grid 0.9 cM <3% MAF transversions, 500-yr WestEurasia fit_only
  (plus heldout_all & Global sensitivity, and separate archived 3,131-cluster / 73 K=2 / chr10 audit)
- Scale 1b (Option A companion): Dual-grid 0.9 cM <25% MAF transversions, 500-yr WestEurasia fit_only
  (plus heldout_all & Global)
- Scale 1c (Option C sensitivity): Dual-grid 0.9 cM <3% MAF transversions, 1,000-yr endpoint windows
  (WestEurasia fit_only, WestEurasia heldout_all, Global heldout_all)
- Scale 2 (longer linked <= 2.5 cM): Multi-window short_ld + local_combination spans up to 2.5 cM
  on 500-yr WestEurasia fit_only (plus heldout_all & Global)
- Scale 3 (across chromosomes): HIERARCHICAL_DESIGN.md Pool R & Pool M shared-core + extension
  search hiding entire chromosomes in turn with strict leave-all-tested-chromosomes-out LOCO PCA,
  plus dedicated audit of the 11-member Carpathian intersection vs. 6-chromosome core `hpat_45081b20fea5`.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import math
import multiprocessing
from pathlib import Path
import resource
import sys
import time
from typing import Any, Sequence

import numpy as np

from pattern_atlas import AtlasStore, __version__, canonical_json
from pattern_atlas.adapters.discovery import (
    estimate_reference_frequencies,
    file_sha256,
    load_packed_panel,
    physical_regions,
    reference_counts,
    unpack_dosage,
)
from pattern_atlas.builders.populate import CHROMS, COLLECTION, representative_rows
from pattern_atlas.models.baselines import build_pc_strata, fit_loco_pca, fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.branches import (
    DURATIONS_YR,
    LOCAL_HALF_OFFSET_CM,
    LOCAL_INTERVAL_CM,
    LONGER_MAX_SPAN_CM,
    MIN_BRANCH_EFF_FAMILIES,
    MIN_BRANCH_SITES,
    N_GRID_WINDOWS,
    DatingDistribution,
    DurationComparisonSpec,
    FoldAssignment,
    TiledInterval,
    binomial_tail_ge_k,
    build_site_family_folds,
    deterministic_seed,
    enumerate_1000yr_comparisons,
    enumerate_duration_comparisons,
    grid_window_bounds,
    grid_window_index,
    grid_window_label,
    partition_three_blocks,
    tile_intervals_dual_grid,
)
from pattern_atlas.models.branch_models import (
    ALT_MODEL_NAMES,
    BranchNomination,
    CalibratedFiveModels,
    align_nomination_pair,
    audit_incompatible_combinations,
    calibrate_empirical_null_999,
    check_sub_branching,
    discover_two_branch_splits,
    fit_early_calibration_models,
    per_family_log_probs,
    predict_window_five_models,
    prescreen_visible_components,
    score_window_branch_gains,
    _site_equalized_branch_gain,
)
from pattern_atlas.models.recognition import (
    extract_rare_clusters,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.short_ld import single_draws

from audits.autosomal_branches import (
    BIOGRAPHIES_JSON_PIN,
    HIERARCHICAL_JSON_PIN,
    _in_masked_bp,
    _load_metadata_and_partition,
    verify_pinned_inputs,
)
from audits.biographies import MACRO_REGIONS, TOOLKIT_PIN

ACTIVE_DURATIONS: tuple[int, ...] = (500, 1000, 2000, 4000)  # D=8000 stopped after census (0 intervals)

# Fork-shared read-only scan state
_SCAN_CTX: dict[str, Any] | None = None


def _build_fold_window_index(
    all_entries: list[list[Any]],
    row_to_idx: dict[int, int],
    folds: FoldAssignment,
    test_rep_entries: list[list[Any]],
    region_by_row: dict[int, int],
    window_by_row: dict[int, int],
    scope: str,
    *,
    clear_only_mask: dict[int, bool] | None = None,
    use_1000yr: bool = False,
) -> dict[str, Any]:
    """Precompute per-fold discovery, calibration, non-test, and test row arrays by calendar bin."""
    reg_ok = {0} if scope == "WestEurasia" else {0, 1, 2, 3, 4}
    n_folds = folds.n_folds

    def _keep_test(prow: int) -> bool:
        if region_by_row[prow] not in reg_ok:
            return False
        if clear_only_mask is not None and not clear_only_mask[prow]:
            return False
        return True

    def _keep_cat(prow: int) -> bool:
        if region_by_row[prow] not in reg_ok:
            return False
        if clear_only_mask is not None and not clear_only_mask[prow]:
            return False
        return True

    # Partition test reps into folds x 20 grid windows
    test_f_w: list[dict[int, list[int]]] = [defaultdict(list) for _ in range(n_folds)]
    for r in test_rep_entries:
        prow = int(r[0])
        if not _keep_test(prow):
            continue
        f = folds.test_family_to_fold[str(r[8])]
        w = window_by_row[prow]
        test_f_w[f][w].append(row_to_idx[prow])

    # Partition catalog into folds x (disc, cal, nt=disc+cal) x 20 grid windows
    disc_f_w: list[dict[int, list[int]]] = [defaultdict(list) for _ in range(n_folds)]
    cal_f_w: list[dict[int, list[int]]] = [defaultdict(list) for _ in range(n_folds)]
    nt_f_w: list[dict[int, list[int]]] = [defaultdict(list) for _ in range(n_folds)]
    for f in range(n_folds):
        for prow in folds.fold_catalog_discovery_rows[f]:
            if _keep_cat(prow):
                w = window_by_row[prow]
                idx = row_to_idx[prow]
                disc_f_w[f][w].append(idx)
                nt_f_w[f][w].append(idx)
        for prow in folds.fold_catalog_calibration_rows[f]:
            if _keep_cat(prow):
                w = window_by_row[prow]
                idx = row_to_idx[prow]
                cal_f_w[f][w].append(idx)
                nt_f_w[f][w].append(idx)

    # Convert to sorted numpy arrays and assemble duration comparison index bundles
    dur_specs = enumerate_1000yr_comparisons(ACTIVE_DURATIONS) if use_1000yr else enumerate_duration_comparisons(ACTIVE_DURATIONS)

    def _arr(xs: list[int]) -> np.ndarray:
        return np.array(sorted(xs), dtype=np.int64) if xs else np.empty(0, dtype=np.int64)

    def _get_group(tbl: dict[int, list[int]], ws: Sequence[int]) -> np.ndarray:
        out = []
        for w in ws:
            out.extend(tbl.get(w, ()))
        return _arr(out)

    # Group valid comparisons by start_win so W_start discovery & calibration run ONCE per start_win!
    by_start: dict[int, dict[str, Any]] = {}
    for dur in ACTIVE_DURATIONS:
        for sp in dur_specs[dur]:
            sw_bins = (sp.start_win, sp.start_win + 1) if use_1000yr else (sp.start_win,)
            ew_bins = (sp.end_win, sp.end_win + 1) if use_1000yr else (sp.end_win,)
            # Quick demographic filter: require >= 16 test families in start, end, and each intervening block
            n_start_t = sum(len(_get_group(test_f_w[f], sw_bins)) for f in range(n_folds))
            n_end_t = sum(len(_get_group(test_f_w[f], ew_bins)) for f in range(n_folds))
            iv_counts = [
                sum(len(_get_group(test_f_w[f], grp)) for f in range(n_folds))
                for grp in sp.intervening_win_groups
            ]
            if min(n_start_t, n_end_t, *iv_counts) < 16:
                continue
            # Require >= 24 discovery & >= 16 calibration in W_start across at least 4 folds
            n_disc_ok = sum(1 for f in range(n_folds) if len(_get_group(disc_f_w[f], sw_bins)) >= 24)
            n_cal_ok = sum(1 for f in range(n_folds) if len(_get_group(cal_f_w[f], sw_bins)) >= 16)
            if n_disc_ok < 4 or n_cal_ok < 4:
                continue

            if sp.start_win not in by_start:
                by_start[sp.start_win] = {
                    "start_win": sp.start_win,
                    "start_bounds": sp.start_bounds,
                    "start_bins": sw_bins,
                    "fold_disc_start": [_get_group(disc_f_w[f], sw_bins) for f in range(n_folds)],
                    "fold_cal_start": [_get_group(cal_f_w[f], sw_bins) for f in range(n_folds)],
                    "earlier_bins": tuple(range(-1, sp.start_win)),
                    "fold_test_earlier": [_get_group(test_f_w[f], range(-1, sp.start_win)) for f in range(n_folds)],
                    "fold_nt_earlier": [_get_group(nt_f_w[f], range(-1, sp.start_win)) for f in range(n_folds)],
                    "comparisons": [],
                }

            start_mid = 0.5 * (sp.start_bounds[0] + sp.start_bounds[1])
            end_mid = 0.5 * (sp.end_bounds[0] + sp.end_bounds[1])
            win_elapsed: dict[str, float] = {"start": 0.0}
            win_bins: dict[str, tuple[int, ...]] = {"start": sw_bins}
            fold_nt_w = [{"start": _get_group(nt_f_w[f], sw_bins)} for f in range(n_folds)]
            fold_te_w = [{"start": _get_group(test_f_w[f], sw_bins)} for f in range(n_folds)]
            for bi, (blk_b, grp) in enumerate(zip(sp.intervening_blocks, sp.intervening_win_groups)):
                wk = f"iv_{bi}"
                win_elapsed[wk] = 0.5 * (blk_b[0] + blk_b[1]) - start_mid
                win_bins[wk] = tuple(grp)
                for f in range(n_folds):
                    fold_nt_w[f][wk] = _get_group(nt_f_w[f], grp)
                    fold_te_w[f][wk] = _get_group(test_f_w[f], grp)
            win_elapsed["end"] = end_mid - start_mid
            win_bins["end"] = ew_bins
            for f in range(n_folds):
                fold_nt_w[f]["end"] = _get_group(nt_f_w[f], ew_bins)
                fold_te_w[f]["end"] = _get_group(test_f_w[f], ew_bins)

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


def _discover_and_transfer_unit(
    unit_id: str,
    chrom: int,
    draws_all: np.ndarray,
    cols: Sequence[int],
    cms: Sequence[float],
    p_ref_minor: Sequence[float],
    blocks: tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]],
    cov_all: np.ndarray,
    site_ids_all: np.ndarray,
    assay_all: np.ndarray,
    country_ids_all: np.ndarray,
    clear_mask_all: np.ndarray,
    start_bundle: dict[str, Any],
    *,
    cross_chrom: bool = False,
    min_aligned_folds: int = 4,
    n_boot: int = 400,
    seed_prefix: str = "real",
    skip_prescreen: bool = False,
) -> dict[str, Any]:
    """Run W_start discovery ONCE and transfer aligned frozen splits to all comparisons sharing start_win."""
    m = len(cols)
    n_folds = len(start_bundle["fold_disc_start"])
    fold_disc_start = start_bundle["fold_disc_start"]
    fold_cal_start = start_bundle["fold_cal_start"]

    # Step 1: Discover and align across 5 folds for each of the 3 rotations (exact early-exit)
    rot_fold_noms: dict[int, dict[int, BranchNomination]] = {}
    rot_canonical_nom: dict[int, BranchNomination] = {}
    rot_fold_swaps: dict[int, dict[int, bool]] = {}
    prescreen_any = False
    incompat_folds = 0
    max_misses = n_folds - min_aligned_folds

    for rot in range(3):
        if (3 - rot) + len(rot_canonical_nom) < 2:
            break
        hid_idx = blocks[rot]
        vis_idx = tuple(i for i in range(m) if i not in hid_idx)
        if len(vis_idx) < 4 or len(hid_idx) < 1:
            continue
        vis_cols = [int(cols[i]) for i in vis_idx]
        vis_cms = [float(cms[i]) for i in vis_idx]
        vis_pref = [float(p_ref_minor[i]) for i in vis_idx]

        fold_best: dict[int, BranchNomination] = {}
        misses = 0
        for f in range(n_folds):
            d_rows = fold_disc_start[f]
            if len(d_rows) < 16:
                misses += 1
                if misses > max_misses:
                    break
                continue
            vis_d = draws_all[np.ix_(d_rows, vis_idx)]
            if not skip_prescreen:
                comps = prescreen_visible_components(vis_d, z_pair_min=2.5)
                if not comps:
                    misses += 1
                    if misses > max_misses:
                        break
                    continue
                prescreen_any = True
            else:
                comps = None
                prescreen_any = True
            noms = discover_two_branch_splits(
                vis_d, vis_cols, vis_cms, vis_pref,
                z_pair_min=2.5, min_bic_gain=0.0, min_branch_chroms=4.0,
                skip_prescreen=skip_prescreen,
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
        ref_f = min(fold_best)
        ref_n = fold_best[ref_f]
        aligned = {ref_f: ref_n}
        swaps = {ref_f: False}
        for f, nm in fold_best.items():
            if f == ref_f:
                continue
            ok, sw = align_nomination_pair(ref_n, nm, require_common_ext=True)
            if ok:
                aligned[f] = nm
                swaps[f] = sw
            else:
                incompat_folds += 1
        if len(aligned) >= min_aligned_folds:
            rot_fold_noms[rot] = aligned
            rot_canonical_nom[rot] = ref_n
            rot_fold_swaps[rot] = swaps

    if len(rot_canonical_nom) < 2:
        return {
            "prescreen_hit": prescreen_any,
            "nominated": False,
            "unalignable": False,
            "incompat_folds": incompat_folds,
            "comparisons": [],
        }

    # Step 2: Cross-rotation alignment requiring >= 2 compatible rotations with common diagnostic markers
    rots = sorted(rot_canonical_nom)
    best_group: list[tuple[int, bool]] = []
    for r_anchor in rots:
        grp = [(r_anchor, False)]
        for r_other in rots:
            if r_other == r_anchor:
                continue
            ok, sw = align_nomination_pair(rot_canonical_nom[r_anchor], rot_canonical_nom[r_other], require_common_ext=True)
            if ok:
                grp.append((r_other, sw))
        if len(grp) > len(best_group):
            best_group = grp

    if len(best_group) < 2:
        return {
            "prescreen_hit": True,
            "nominated": True,
            "unalignable": True,
            "incompat_folds": incompat_folds,
            "comparisons": [],
        }

    # Step 3: Fit W_start early calibration models ONCE per (rot, fold)
    p_ref_arr = np.asarray(p_ref_minor, dtype=np.float64)
    cms_arr = np.asarray(cms, dtype=np.float64)
    cal_models: dict[tuple[int, int], CalibratedFiveModels] = {}
    for rot, _ in best_group:
        hid_idx = blocks[rot]
        vis_idx = tuple(i for i in range(m) if i not in hid_idx)
        for f, nm in rot_fold_noms[rot].items():
            c_rows = fold_cal_start[f]
            cal_models[(rot, f)] = fit_early_calibration_models(
                nm,
                draws_all[np.ix_(c_rows, vis_idx)],
                draws_all[np.ix_(c_rows, hid_idx)],
                cov_all[c_rows],
                p_ref_arr[list(hid_idx)],
                cms_arr[list(hid_idx)],
                cross_chrom=cross_chrom,
            )

    anchor_rot = best_group[0][0]
    anchor_nom = rot_canonical_nom[anchor_rot]
    col_to_m = {int(c): idx for idx, c in enumerate(cols)}
    ea_loc = [col_to_m[c] for c in anchor_nom.ext_a_cols if c in col_to_m]
    eb_loc = [col_to_m[c] for c in anchor_nom.ext_b_cols if c in col_to_m]

    # Step 4: Score every comparison sharing this start_win (caching identical (rot, f, bin_tuple, elapsed))!
    pred_cache: dict[tuple[int, int, tuple[int, ...], float], tuple[dict[str, np.ndarray], dict[str, np.ndarray], np.ndarray]] = {}
    comp_results: list[dict[str, Any]] = []
    for comp in start_bundle["comparisons"]:
        cid = comp["comparison_id"]
        win_elapsed = comp["win_elapsed_yr"]
        win_bins = comp["win_bins"]
        fold_nt_by_win = comp["fold_nt_by_win"]
        fold_test_by_win = comp["fold_test_by_win"]
        req_wins = list(win_elapsed.keys())

        win_scores: dict[str, Any] = {}
        end_payload: dict[str, Any] | None = None
        incompat_end: dict[str, Any] | None = None
        end_robustness: dict[str, Any] | None = None

        for wname in req_wins:
            elapsed = win_elapsed[wname]
            wb_key = win_bins[wname]
            fam_rows_list = [fold_test_by_win[f][wname] for f in range(n_folds) if len(fold_test_by_win[f][wname]) > 0]
            if not fam_rows_list:
                win_scores[wname] = {"adequate": False, "weaker_gain": None, "n_valid_families": 0}
                continue
            all_test_rows = np.concatenate(fam_rows_list)
            n_te_tot = len(all_test_rows)
            row_pos = {int(r): i for i, r in enumerate(all_test_rows.tolist())}

            active_models_w = tuple(
                nm_m for nm_m in (*ALT_MODEL_NAMES, "M_branch") if not (nm_m == "M3_recomb" and elapsed <= 0.0)
            )
            ll_sum = {nm_m: np.zeros(n_te_tot, dtype=np.float64) for nm_m in active_models_w}
            obs_tot = np.zeros(n_te_tot, dtype=np.int64)
            pa_acc = np.zeros(n_te_tot, dtype=np.float64)
            pb_acc = np.zeros(n_te_tot, dtype=np.float64)
            pc_acc = np.zeros(n_te_tot, dtype=np.float64)
            popp_acc = np.zeros(n_te_tot, dtype=np.float64)
            rot_cnt = np.zeros(n_te_tot, dtype=np.int64)

            is_end = (wname == "end")
            if is_end:
                rot_offsets: dict[int, tuple[int, int]] = {}
                off_cur = 0
                for rot_c, _ in best_group:
                    blen = len(blocks[rot_c])
                    rot_offsets[rot_c] = (off_cur, off_cur + blen)
                    off_cur += blen
                ep_hid = np.full((n_te_tot, off_cur), -1, dtype=np.int8)
                ep_preds = {nm_m: np.full((n_te_tot, off_cur), 0.5, dtype=np.float32) for nm_m in active_models_w}

            for rot, rot_swap in best_group:
                hid_idx = blocks[rot]
                vis_idx = tuple(i for i in range(m) if i not in hid_idx)
                for f, nm in rot_fold_noms[rot].items():
                    t_rows = fold_test_by_win[f][wname]
                    if len(t_rows) == 0:
                        continue
                    ck = (rot, f, wb_key, elapsed)
                    cached = pred_cache.get(ck)
                    hid_t = draws_all[np.ix_(t_rows, hid_idx)]
                    if cached is None:
                        nt_rows = fold_nt_by_win[f][wname]
                        preds = predict_window_five_models(
                            nm,
                            cal_models[(rot, f)],
                            draws_all[np.ix_(nt_rows, vis_idx)] if len(nt_rows) > 0 else np.empty((0, len(vis_idx)), dtype=np.int8),
                            draws_all[np.ix_(t_rows, vis_idx)],
                            cov_all[t_rows],
                            elapsed_yr=elapsed,
                        )
                        f_ll, f_nobs = per_family_log_probs(hid_t, preds)
                        pred_cache[ck] = (preds, f_ll, f_nobs)
                    else:
                        preds, f_ll, f_nobs = cached
                    sw = bool(rot_fold_swaps[rot][f]) ^ bool(rot_swap)
                    pa_f = preds["p_b_vis"] if sw else preds["p_a_vis"]
                    pb_f = preds["p_a_vis"] if sw else preds["p_b_vis"]
                    pc_f = preds["p_core_vis"]
                    popp_f = preds["p_opp_copy"]

                    g_idxs = np.array([row_pos[int(r_id)] for r_id in t_rows.tolist()], dtype=np.int64)
                    pa_acc[g_idxs] += pa_f
                    pb_acc[g_idxs] += pb_f
                    pc_acc[g_idxs] += pc_f
                    popp_acc[g_idxs] += popp_f
                    rot_cnt[g_idxs] += 1
                    pos_m = f_nobs > 0
                    if pos_m.any():
                        gp = g_idxs[pos_m]
                        obs_tot[gp] += f_nobs[pos_m]
                        for nm_m in ll_sum:
                            ll_sum[nm_m][gp] += f_ll[nm_m][pos_m] * f_nobs[pos_m]
                    if is_end:
                        c0, c1 = rot_offsets[rot]
                        ep_hid[g_idxs, c0:c1] = hid_t
                        for nm_m in active_models_w:
                            ep_preds[nm_m][g_idxs, c0:c1] = preds[nm_m].astype(np.float32)

            fam_ll_pooled = {
                nm_m: np.where(obs_tot > 0, ll_sum[nm_m] / np.maximum(obs_tot, 1), np.nan)
                for nm_m in ll_sum
            }
            pa_mean = np.where(rot_cnt > 0, pa_acc / np.maximum(rot_cnt, 1), 0.0)
            pb_mean = np.where(rot_cnt > 0, pb_acc / np.maximum(rot_cnt, 1), 0.0)
            pc_mean = np.where(rot_cnt > 0, pc_acc / np.maximum(rot_cnt, 1), 0.0)
            popp_mean = np.where(rot_cnt > 0, popp_acc / np.maximum(rot_cnt, 1), 0.0)

            win_scores[wname] = score_window_branch_gains(
                site_ids_all[all_test_rows],
                fam_ll_pooled,
                obs_tot,
                pa_mean,
                pb_mean,
                pc_mean,
                n_boot=n_boot if is_end else 0,
                boot_seed_token=f"{seed_prefix}|{unit_id}|{cid}|{wname}",
            )
            if is_end:
                incompat_end = audit_incompatible_combinations(
                    draws_all[all_test_rows], ea_loc, eb_loc, popp_mean, pa_mean, pb_mean,
                )
                end_payload = {
                    "end_rows": all_test_rows,
                    "site_ids": site_ids_all[all_test_rows],
                    "hid_draws": ep_hid,
                    "preds": ep_preds,
                    "p_a_vis": pa_mean,
                    "p_b_vis": pb_mean,
                    "p_core_vis": pc_mean,
                    "fam_ll": fam_ll_pooled,
                    "n_obs_hid": obs_tot,
                }

        all_adequate = all(bool(win_scores[w].get("adequate", False)) for w in req_wins)
        end_s = win_scores["end"]
        weaker_last = float(end_s["weaker_gain"]) if (all_adequate and end_s.get("weaker_gain") is not None) else float("-inf")
        all_windows_positive = all_adequate and all(
            (win_scores[w].get("core_gain") or -1.0) > 0.0
            and (win_scores[w].get("weaker_gain") or -1.0) > 0.0
            for w in req_wins
        )
        boot_positive = (
            all_adequate
            and (end_s.get("ci_lo_95_a") or -1.0) > 0.0
            and (end_s.get("ci_lo_95_b") or -1.0) > 0.0
        )

        # Intervening support profile & gap audit
        iv_keys = [w for w in req_wins if w.startswith("iv_")]
        iv_a_sup = [bool((win_scores[w].get("gain_a_best") or -1.0) > 0.0 and win_scores[w].get("adequate")) for w in iv_keys]
        iv_b_sup = [bool((win_scores[w].get("gain_b_best") or -1.0) > 0.0 and win_scores[w].get("adequate")) for w in iv_keys]
        iv_both_sup = [a and b for a, b in zip(iv_a_sup, iv_b_sup)]
        # Longest consecutive unsupported gap (in years)
        cur_gap, max_gap = 0, 0
        for ok_b, blk_b in zip(iv_both_sup, comp["spec"].intervening_blocks):
            if not ok_b:
                cur_gap += (blk_b[1] - blk_b[0])
                max_gap = max(max_gap, cur_gap)
            else:
                cur_gap = 0

        # Robustness & secondary checks ONLY on adequate candidates (cheap & comprehensive!)
        late_exch = None
        sub_br_a = None
        sub_br_b = None
        earlier_core = None
        if all_adequate and end_payload is not None:
            er = end_payload["end_rows"]
            fl = end_payload["fam_ll"]
            no = end_payload["n_obs_hid"]
            pa = end_payload["p_a_vis"]
            pb = end_payload["p_b_vis"]
            pc = end_payload["p_core_vis"]
            sids = end_payload["site_ids"]

            def _subset_weaker(mask_b: np.ndarray) -> float | None:
                if int(mask_b.sum()) < 8:
                    return None
                sc_sub = score_window_branch_gains(
                    sids[mask_b], {k: v[mask_b] for k, v in fl.items()}, no[mask_b],
                    pa[mask_b], pb[mask_b], pc[mask_b], n_boot=0,
                )
                return sc_sub["weaker_gain"]

            # 1. Boundary-uncertain omitted
            clr_m = clear_mask_all[er]
            wg_clear = _subset_weaker(clr_m)

            # 2. Leave-one-major-site-out (top 3 contributing sites by sum(pa + pb))
            uniq_s, inv = np.unique(sids, return_inverse=True)
            s_mass = np.bincount(inv, weights=pa + pb, minlength=len(uniq_s))
            top3_sites = [int(uniq_s[i]) for i in np.argsort(-s_mass)[:3]]
            loso = {}
            for ts in top3_sites:
                loso[str(ts)] = _subset_weaker(sids != ts)

            # 3. Leave-one-assay-class-out
            asy_e = assay_all[er]
            loao = {}
            for a_code, a_name in ((0, "drop_1240k"), (1, "drop_Shotgun"), (2, "drop_Twist")):
                if (asy_e == a_code).any():
                    loao[a_name] = _subset_weaker(asy_e != a_code)

            # 4. Country-balanced sensitivity (reweight families inversely to country count in end window)
            cids_e = country_ids_all[er]
            wg_country_eq = _subset_weaker(np.ones(len(er), dtype=bool))
            if len(np.unique(cids_e)) >= 2:
                sc_cty = score_window_branch_gains(
                    cids_e, fl, no, pa, pb, pc, n_boot=0,
                )
                wg_country_eq = sc_cty["weaker_gain"]

            end_robustness = {
                "boundary_clear_weaker_gain": wg_clear,
                "boundary_clear_n": int(clr_m.sum()),
                "leave_one_major_site_out": loso,
                "leave_one_assay_out": loao,
                "country_equalized_weaker_gain": wg_country_eq,
            }

            # 5. Late-window matched-N partner-exchange diagnostic on promising candidates (all_windows_positive or top)
            if all_windows_positive or (math.isfinite(weaker_last) and weaker_last > 0.0):
                # Sub-branching check in W_start discovery fold 0
                r0 = best_group[0][0]
                h0 = blocks[r0]
                v0 = tuple(i for i in range(m) if i not in h0)
                f0 = min(rot_fold_noms[r0])
                nm0 = rot_fold_noms[r0][f0]
                d0_rows = fold_disc_start[f0]
                pr_d0 = predict_window_five_models(
                    nm0, cal_models[(r0, f0)], draws_all[np.ix_(d0_rows, v0)],
                    draws_all[np.ix_(d0_rows, v0)], cov_all[d0_rows], elapsed_yr=0.0,
                )
                v0_cols = [int(cols[i]) for i in v0]
                v0_cms = [float(cms[i]) for i in v0]
                v0_pref = [float(p_ref_minor[i]) for i in v0]
                sub_br_a = check_sub_branching(draws_all[np.ix_(d0_rows, v0)], v0_cols, v0_cms, v0_pref, pr_d0["p_a_vis"])
                sub_br_b = check_sub_branching(draws_all[np.ix_(d0_rows, v0)], v0_cols, v0_cms, v0_pref, pr_d0["p_b_vis"])

                # Earlier core-alone search (< start_win) + branch detection power at W_start frequencies
                ear_test_list = [x for x in start_bundle["fold_test_earlier"] if len(x) > 0]
                if ear_test_list:
                    ear_rows = np.concatenate(ear_test_list)
                    n_ear = len(ear_rows)
                    # Estimate core gain M1 - M0 in earlier samples & detection power for branches
                    r_a_st = min(0.95, float(win_scores["start"]["sum_p_a"]) / max(win_scores["start"]["n_valid_families"], 1))
                    r_b_st = min(0.95, float(win_scores["start"]["sum_p_b"]) / max(win_scores["start"]["n_valid_families"], 1))
                    p_det_a = binomial_tail_ge_k(n_ear, r_a_st, int(MIN_BRANCH_EFF_FAMILIES))
                    p_det_b = binomial_tail_ge_k(n_ear, r_b_st, int(MIN_BRANCH_EFF_FAMILIES))
                    # Score M1 vs M0 on earlier test rows using anchor rotation
                    ear_pos = {int(r): i for i, r in enumerate(ear_rows.tolist())}
                    ll_m0_e = np.zeros(n_ear, dtype=np.float64)
                    ll_m1_e = np.zeros(n_ear, dtype=np.float64)
                    obs_e = np.zeros(n_ear, dtype=np.int64)
                    pc_e = np.zeros(n_ear, dtype=np.float64)
                    rc_e = np.zeros(n_ear, dtype=np.int64)
                    for rot, _ in best_group:
                        hi = blocks[rot]
                        vi = tuple(i for i in range(m) if i not in hi)
                        for f, nm in rot_fold_noms[rot].items():
                            tr_e = start_bundle["fold_test_earlier"][f]
                            nt_e = start_bundle["fold_nt_earlier"][f]
                            if len(tr_e) == 0:
                                continue
                            pr_e = predict_window_five_models(
                                nm, cal_models[(rot, f)],
                                draws_all[np.ix_(nt_e, vi)] if len(nt_e) > 0 else np.empty((0, len(vi)), dtype=np.int8),
                                draws_all[np.ix_(tr_e, vi)], cov_all[tr_e], elapsed_yr=0.0,
                            )
                            f_ll_e, f_no_e = per_family_log_probs(draws_all[np.ix_(tr_e, hi)], pr_e)
                            gi = np.array([ear_pos[int(x)] for x in tr_e.tolist()], dtype=np.int64)
                            pc_e[gi] += pr_e["p_core_vis"]
                            rc_e[gi] += 1
                            pm = f_no_e > 0
                            if pm.any():
                                obs_e[gi[pm]] += f_no_e[pm]
                                ll_m0_e[gi[pm]] += f_ll_e["M0"][pm] * f_no_e[pm]
                                ll_m1_e[gi[pm]] += f_ll_e["M1"][pm] * f_no_e[pm]
                    ve = obs_e > 0
                    cg_ear = (
                        _site_equalized_branch_gain(
                            site_ids_all[ear_rows][ve],
                            (pc_e / np.maximum(rc_e, 1))[ve],
                            ((ll_m1_e - ll_m0_e) / np.maximum(obs_e, 1))[ve],
                        )
                        if ve.any() else float("nan")
                    )
                    earlier_core = {
                        "n_earlier_test_families": int(n_ear),
                        "n_earlier_valid": int(ve.sum()),
                        "earlier_core_gain_m1_vs_m0": round(cg_ear, 6) if math.isfinite(cg_ear) else None,
                        "power_detect_a_at_start_freq": round(p_det_a, 4),
                        "power_detect_b_at_start_freq": round(p_det_b, 4),
                        "chronologically_resolved_power_ge80": bool(p_det_a >= 0.80 and p_det_b >= 0.80),
                    }

                # Late-window matched-N partner-exchange diagnostic
                rng_diag = np.random.default_rng(deterministic_seed(f"{seed_prefix}|{unit_id}|{cid}|late_exch"))
                ll_fix_s = np.zeros(len(er), dtype=np.float64)
                ll_lat_s = np.zeros(len(er), dtype=np.float64)
                obs_ex = np.zeros(len(er), dtype=np.int64)
                e_pos = {int(r): i for i, r in enumerate(er.tolist())}
                for rot, _ in best_group:
                    hi = blocks[rot]
                    vi = tuple(i for i in range(m) if i not in hi)
                    for f, nm in rot_fold_noms[rot].items():
                        tr_w = fold_test_by_win[f]["end"]
                        nt_w = fold_nt_by_win[f]["end"]
                        n_m = min(len(nt_w), len(fold_cal_start[f]))
                        if len(tr_w) == 0 or n_m < 16:
                            continue
                        sub_lc = np.sort(rng_diag.choice(nt_w, size=n_m, replace=False)) if len(nt_w) > n_m else nt_w
                        cal_lat = fit_early_calibration_models(
                            nm, draws_all[np.ix_(sub_lc, vi)], draws_all[np.ix_(sub_lc, hi)],
                            cov_all[sub_lc], p_ref_arr[list(hi)], cms_arr[list(hi)], cross_chrom=cross_chrom,
                        )
                        pr_f = predict_window_five_models(nm, cal_models[(rot, f)], draws_all[np.ix_(nt_w, vi)], draws_all[np.ix_(tr_w, vi)], cov_all[tr_w], elapsed_yr=win_elapsed["end"])
                        pr_l = predict_window_five_models(nm, cal_lat, draws_all[np.ix_(nt_w, vi)], draws_all[np.ix_(tr_w, vi)], cov_all[tr_w], elapsed_yr=0.0)
                        ff, no_x = per_family_log_probs(draws_all[np.ix_(tr_w, hi)], pr_f)
                        fl_x, _ = per_family_log_probs(draws_all[np.ix_(tr_w, hi)], pr_l)
                        gi = np.array([e_pos[int(x)] for x in tr_w.tolist()], dtype=np.int64)
                        pm = no_x > 0
                        if pm.any():
                            obs_ex[gi[pm]] += no_x[pm]
                            ll_fix_s[gi[pm]] += ff["M_branch"][pm] * no_x[pm]
                            ll_lat_s[gi[pm]] += fl_x["M_branch"][pm] * no_x[pm]
                vx = obs_ex > 0
                if vx.any():
                    d_fl = np.where(vx, (ll_fix_s - ll_lat_s) / np.maximum(obs_ex, 1), np.nan)
                    ga_fl = _site_equalized_branch_gain(sids[vx], pa[vx], d_fl[vx])
                    gb_fl = _site_equalized_branch_gain(sids[vx], pb[vx], d_fl[vx])
                    late_exch = {
                        "fixed_minus_late_refit_a": round(ga_fl, 6) if math.isfinite(ga_fl) else None,
                        "fixed_minus_late_refit_b": round(gb_fl, 6) if math.isfinite(gb_fl) else None,
                        "partner_change_favored": bool((math.isfinite(ga_fl) and ga_fl < -0.005) or (math.isfinite(gb_fl) and gb_fl < -0.005)),
                    }

        comp_results.append({
            "unit_id": unit_id,
            "chrom": chrom,
            "duration_yr": comp["duration_yr"],
            "comparison_id": cid,
            "start_bounds": list(comp["spec"].start_bounds),
            "end_bounds": list(comp["spec"].end_bounds),
            "n_rotations_aligned": len(best_group),
            "aligned_rotations": [r for r, _ in best_group],
            "incompat_folds": incompat_folds,
            "core_cols": list(anchor_nom.core_cols),
            "ext_a_cols": list(anchor_nom.ext_a_cols),
            "ext_b_cols": list(anchor_nom.ext_b_cols),
            "n_comp_cols": len(anchor_nom.comp_cols),
            "bic_gain_anchor": round(anchor_nom.bic_gain, 3),
            "all_adequate": all_adequate,
            "all_windows_positive": all_windows_positive,
            "boot_positive": boot_positive,
            "weaker_gain_last": weaker_last if math.isfinite(weaker_last) else None,
            "intervening_both_supported": iv_both_sup,
            "longest_unsupported_gap_yr": max_gap,
            "recurrence_across_gap_only": bool(
                all_adequate and (win_scores["start"].get("weaker_gain") or -1.0) > 0.0
                and (end_s.get("weaker_gain") or -1.0) > 0.0 and iv_both_sup and not all(iv_both_sup)
            ),
            "windows": win_scores,
            "incompat_audit_end": incompat_end,
            "robustness_end": end_robustness,
            "late_exchange_diag": late_exch,
            "sub_branching_a": sub_br_a,
            "sub_branching_b": sub_br_b,
            "earlier_core_check": earlier_core,
            "end_payload": end_payload if all_adequate else None,
        })

    return {
        "prescreen_hit": True,
        "nominated": True,
        "unalignable": False,
        "incompat_folds": incompat_folds,
        "comparisons": comp_results,
    }


def _scan_chrom_worker(task: tuple[int, int, int]) -> dict[str, Any]:
    """Scan one chromosome shard across Scales 1a, 1b (Option A), 1c (Option C), archived clusters, and Scale 2."""
    chrom, shard_idx, n_shards = task
    t0 = time.perf_counter()
    ctx = _SCAN_CTX
    assert ctx is not None
    packed = ctx["packed"]
    ref_rows = ctx["ref_rows"]
    all_panel_rows = ctx["all_panel_rows"]
    cat_idx = ctx["cat_idx"]
    cm_arr, tv_cols = ctx["tv_map"][chrom]
    positions = ctx["positions"]
    regions = ctx["regions"]
    site_ids_all = ctx["site_ids_all"]
    assay_all = ctx["assay_all"]
    country_ids_all = ctx["country_ids_all"]
    clear_mask_all = ctx["clear_mask_all"]
    assay_dummies = ctx["assay_dummies"]
    geo_dummies = ctx["geo_dummies"]

    # 1. Project LOCO PC1..PC10 (fitted strictly on reference, standardized strictly on catalog!)
    pcs10, cov_gw = project_pca_ridge(packed, all_panel_rows, ctx["loco_suite"][chrom])
    c_mean = pcs10[cat_idx].mean(axis=0)
    c_sd = np.where(pcs10[cat_idx].std(axis=0) > 1e-6, pcs10[cat_idx].std(axis=0), 1.0)
    pcs10_std = (pcs10 - c_mean) / c_sd
    cg_sd = float(cov_gw[cat_idx].std())
    cov_gw_std = (cov_gw - float(cov_gw[cat_idx].mean())) / (cg_sd if cg_sd > 1e-6 else 1.0)
    # Full covariate matrix: [10 LOCO PCs, 3 assay dummies, cov_gw_std, geo_dummies]
    cov_c = np.column_stack([pcs10_std, assay_dummies, cov_gw_std, geo_dummies]).astype(np.float64)
    # Coarse ancestry-region strata (region x PC1 quartile) for well-populated 999-null permutation cells
    q_edges = np.quantile(pcs10_std[cat_idx, 0], [0.25, 0.50, 0.75])
    pc1_q = np.digitize(pcs10_std[:, 0], q_edges).astype(np.int64)
    coarse_strata_c = (ctx["region_all"].astype(np.int64) * 4 + pc1_q).astype(np.int64)

    # 2. Identify reference-eligible <3% MAF and <25% MAF transversions on this chromosome
    maf25_cols, maf25_bps, maf25_cms, maf25_pref, maf25_md, maf25_sides = [], [], [], [], [], []
    rare3_cols, rare3_bps, rare3_cms, rare3_pref, rare3_md, rare3_sides = [], [], [], [], [], []
    col_pref_map: dict[int, tuple[float, int, float]] = {}

    for begin in range(0, len(tv_cols), 512):
        batch = tv_cols[begin : begin + 512]
        raw_ref = unpack_dosage(packed, ref_rows, batch)
        eligible, _, _, _ = estimate_reference_frequencies(raw_ref)
        freq = reference_counts(raw_ref).smoothed
        maf = np.minimum(freq, 1.0 - freq)
        for j in range(len(batch)):
            col = int(batch[j])
            if col not in positions or not bool(eligible[j]):
                continue
            mv = float(maf[j])
            md = int(freq[j] < 0.5)
            cmv = float(cm_arr[begin + j])
            col_pref_map[col] = (mv, md, cmv)
            if mv < 0.25:
                maf25_cols.append(col)
                maf25_bps.append(int(positions[col]))
                maf25_cms.append(cmv)
                maf25_pref.append(mv)
                maf25_md.append(md)
                maf25_sides.append(int(regions.get(col, 0)))
            if mv < 0.03:
                rare3_cols.append(col)
                rare3_bps.append(int(positions[col]))
                rare3_cms.append(cmv)
                rare3_pref.append(mv)
                rare3_md.append(md)
                rare3_sides.append(int(regions.get(col, 0)))

    # Unpack & polarize all <25% MAF transversions ONCE on this chromosome (superset of <3% MAF!)
    col_to_m25 = {c: i for i, c in enumerate(maf25_cols)}
    if maf25_cols:
        m25_arr = np.array(maf25_cols, dtype=np.int64)
        md25_arr = np.array(maf25_md, dtype=np.int8)
        draws_m25 = np.empty((len(all_panel_rows), len(maf25_cols)), dtype=np.int8)
        for begin in range(0, len(maf25_cols), 512):
            sub_c = m25_arr[begin : begin + 512]
            raw_d = single_draws(unpack_dosage(packed, all_panel_rows, sub_c))
            draws_m25[:, begin : begin + 512] = polarize_minor_draws(raw_d, md25_arr[begin : begin + 512])
    else:
        draws_m25 = np.empty((len(all_panel_rows), 0), dtype=np.int8)

    # Tile Scale 1a/1c (<3% MAF) and Scale 1b (<25% MAF), slicing cleanly to this worker's shard
    ivs_rare3_all = [
        iv for iv in tile_intervals_dual_grid(chrom, rare3_cols, rare3_bps, rare3_cms, rare3_pref, rare3_md, rare3_sides)
        if iv.n_rotations_with_min_visible(4, 1) >= 2
    ]
    ivs_maf25_all = [
        iv for iv in tile_intervals_dual_grid(chrom, maf25_cols, maf25_bps, maf25_cms, maf25_pref, maf25_md, maf25_sides)
        if iv.n_rotations_with_min_visible(4, 1) >= 2
    ]
    ivs_rare3 = ivs_rare3_all[shard_idx::n_shards]
    ivs_maf25 = ivs_maf25_all[shard_idx::n_shards]

    def _run_tier_on_intervals(
        tier_name: str,
        intervals_list: list[TiledInterval],
        index_bundle: dict[str, Any],
        *,
        skip_prescreen: bool = False,
    ) -> dict[str, Any]:
        counts = Counter()
        hits: list[dict[str, Any]] = []
        counts["n_intervals_eligible"] = len(intervals_list)
        for iv in intervals_list:
            c_idxs = [col_to_m25[c] for c in iv.cols]
            d_iv = draws_m25[:, c_idxs]
            for sw, sb in sorted(index_bundle["by_start"].items()):
                counts["unit_starts_tested"] += 1
                res = _discover_and_transfer_unit(
                    iv.interval_id, chrom, d_iv, iv.cols, iv.cms, iv.p_ref_minor, iv.blocks,
                    cov_c, site_ids_all, assay_all, country_ids_all, clear_mask_all, sb,
                    seed_prefix=f"{tier_name}|c{chrom}|sw{sw}",
                    skip_prescreen=skip_prescreen,
                )
                counts["prescreen_hits"] += int(res["prescreen_hit"])
                counts["nominated"] += int(res["nominated"])
                counts["unalignable_rotations"] += int(res["unalignable"])
                counts["incompat_folds_total"] += int(res["incompat_folds"])
                for cr in res["comparisons"]:
                    counts[f"comp_evaluated_D{cr['duration_yr']}"] += 1
                    if cr["all_adequate"]:
                        counts[f"comp_adequate_D{cr['duration_yr']}"] += 1
                    if cr["all_windows_positive"]:
                        counts[f"comp_allpos_D{cr['duration_yr']}"] += 1
                    if cr["all_windows_positive"] and cr["boot_positive"]:
                        counts[f"comp_bootpos_D{cr['duration_yr']}"] += 1
                    if cr["all_adequate"]:
                        cr["interval_start_cm"] = iv.start_cm
                        cr["interval_end_cm"] = iv.end_cm
                        cr["interval_grid"] = iv.grid
                        cr["interval_n_markers"] = iv.n_markers
                        hits.append(cr)
        return {"counts": dict(counts), "adequate_hits": hits}

    tier_results: dict[str, Any] = {}
    bundles = ctx["bundles"]

    # Scale 1a: <3% MAF, 500-yr WestEurasia fit_only (primary) + heldout_all + Global fit_only
    tier_results["scale1a_WE_fit_500yr"] = _run_tier_on_intervals("s1a_we_fit", ivs_rare3, bundles["WE|fit|500"])
    tier_results["scale1a_WE_held_500yr"] = _run_tier_on_intervals("s1a_we_held", ivs_rare3, bundles["WE|held|500"])
    tier_results["scale1a_GL_fit_500yr"] = _run_tier_on_intervals("s1a_gl_fit", ivs_rare3, bundles["GL|fit|500"])

    # Scale 1b (Option A): <25% MAF, 500-yr WestEurasia fit_only + heldout_all + Global fit_only
    tier_results["scale1b_optA_WE_fit_500yr"] = _run_tier_on_intervals("s1b_we_fit", ivs_maf25, bundles["WE|fit|500"])
    tier_results["scale1b_optA_WE_held_500yr"] = _run_tier_on_intervals("s1b_we_held", ivs_maf25, bundles["WE|held|500"])
    tier_results["scale1b_optA_GL_fit_500yr"] = _run_tier_on_intervals("s1b_gl_fit", ivs_maf25, bundles["GL|fit|500"])

    # Scale 1c (Option C): <3% MAF, 1,000-yr endpoint windows (WestEurasia fit_only, WestEurasia heldout_all, Global heldout_all)
    tier_results["scale1c_optC_WE_fit_1000yr"] = _run_tier_on_intervals("s1c_we_fit", ivs_rare3, bundles["WE|fit|1000"])
    tier_results["scale1c_optC_WE_held_1000yr"] = _run_tier_on_intervals("s1c_we_held", ivs_rare3, bundles["WE|held|1000"])
    tier_results["scale1c_optC_GL_held_1000yr"] = _run_tier_on_intervals("s1c_gl_held", ivs_rare3, bundles["GL|held|1000"])

    # Archived 3,131 rare clusters comparison (run on shard 0 of each chromosome so zero duplication)
    arch_ivs: list[TiledInterval] = []
    arch_meta: dict[str, dict[str, Any]] = {}
    if shard_idx == 0:
      for cl in ctx["clusters_by_chrom"][chrom]:
        if _in_masked_bp(chrom, int(cl.bps[0]), int(cl.bps[-1])):
            continue
        if cl.n_markers < 6:
            continue
        if not all(int(c) in col_to_m25 for c in cl.cols.tolist()):
            continue
        blks = partition_three_blocks(cl.n_markers)
        # Check archived catalog K=2 status purely as a descriptive label
        c_idxs = [col_to_m25[int(c)] for c in cl.cols.tolist()]
        mod_cat = fit_rare_cluster(draws_m25[np.ix_(cat_idx, c_idxs)], cl.p_ref_minor, max_k=2)
        arch_meta[cl.cluster_id] = {
            "n_markers": cl.n_markers,
            "span_cm": round(cl.span_cm, 5),
            "catalog_k": mod_cat.n_states - 1,
            "is_chr10_motivating": (cl.cluster_id == "rcl_c0320066f77f841e"),
        }
        arch_ivs.append(TiledInterval(
            interval_id=cl.cluster_id, chrom=chrom, grid=0, bin_index=0, region_side=0,
            start_cm=cl.start_cm, end_cm=cl.end_cm,
            cols=tuple(int(c) for c in cl.cols.tolist()),
            bps=tuple(int(b) for b in cl.bps.tolist()),
            cms=tuple(float(x) for x in cl.cms.tolist()),
            p_ref_minor=tuple(float(x) for x in cl.p_ref_minor.tolist()),
            minor_draws=tuple(int(x) for x in cl.minor_draws.tolist()),
            blocks=blks,
        ))
    tier_results["archived_rare_clusters_WE_fit_500yr"] = _run_tier_on_intervals(
        "arch_we_fit", arch_ivs, bundles["WE|fit|500"], skip_prescreen=True,
    )
    tier_results["archived_rare_clusters_WE_held_1000yr"] = _run_tier_on_intervals(
        "arch_we_held1k", arch_ivs, bundles["WE|held|1000"], skip_prescreen=True,
    )

    # Scale 2: Longer linked combinations <= 2.5 cM (adjacent short_ld windows + 935 local_combinations)
    # For each unmasked short_ld window, pick up to 8 template-diagnostic SNPs (max(seq)-min(seq) >= 0.30, polarized to minor)
    sld_wins = ctx["sld_by_chrom"][chrom]
    sld_unmasked = [w for w in sld_wins if not _in_masked_bp(chrom, w["start_bp"], w["end_bp"])]
    sld_diag_cols: list[list[int]] = []
    sld_diag_cms: list[list[float]] = []
    sld_diag_pref: list[list[float]] = []
    sld_diag_draws: list[np.ndarray] = []

    for w in sld_unmasked:
        cols_w = w["cols"]
        seq_w = w["seq"]       # (K, M_w)
        pref_w = w["p_ref"]    # (M_w,)
        # Rank SNPs by template contrast (max diff across templates + background)
        all_p = np.vstack([pref_w[None, :], seq_w])
        contrast = all_p.max(axis=0) - all_p.min(axis=0)
        cand_j = [j for j in range(len(cols_w)) if int(cols_w[j]) in col_pref_map and float(contrast[j]) >= 0.25]
        cand_j.sort(key=lambda j: (-float(contrast[j]), int(cols_w[j])))
        picked = sorted(cand_j[:8])
        if not picked:
            sld_diag_cols.append([])
            sld_diag_cms.append([])
            sld_diag_pref.append([])
            sld_diag_draws.append(np.empty((len(all_panel_rows), 0), dtype=np.int8))
            continue
        p_cols = [int(cols_w[j]) for j in picked]
        p_cms = [col_pref_map[c][2] for c in p_cols]
        p_pref = [col_pref_map[c][0] for c in p_cols]
        p_md = np.array([col_pref_map[c][1] for c in p_cols], dtype=np.int8)
        raw_d = single_draws(unpack_dosage(packed, all_panel_rows, np.array(p_cols, dtype=np.int64)))
        pol_d = polarize_minor_draws(raw_d, p_md)
        sld_diag_cols.append(p_cols)
        sld_diag_cms.append(p_cms)
        sld_diag_pref.append(p_pref)
        sld_diag_draws.append(pol_d)

    # Construct <= 2.5 cM multi-window spans, slicing cleanly to this worker's shard
    s2_spans_all: list[tuple[str, list[int], float, float]] = []
    seen_s2: set[tuple[int, ...]] = set()
    for i, ws in enumerate(sld_unmasked):
        grp = [i]
        for j in range(i + 1, len(sld_unmasked)):
            we = sld_unmasked[j]
            if we["side"] != ws["side"]:
                break
            if we["end_cm"] - ws["start_cm"] <= LONGER_MAX_SPAN_CM + 1e-9:
                grp.append(j)
            else:
                break
        if len(grp) >= 3:
            key_g = tuple(grp)
            if key_g not in seen_s2:
                seen_s2.add(key_g)
                s2_spans_all.append((f"s2_c{chrom:02d}_w{i:04d}_n{len(grp)}", grp, ws["start_cm"], sld_unmasked[grp[-1]]["end_cm"]))
    s2_spans = s2_spans_all[shard_idx::n_shards]

    def _run_scale2(tier_name: str, index_bundle: dict[str, Any]) -> dict[str, Any]:
        counts = Counter()
        hits: list[dict[str, Any]] = []
        counts["n_spans_eligible"] = len(s2_spans)
        for sid, grp, s_cm, e_cm in s2_spans:
            # Partition the L >= 3 windows into 3 contiguous window blocks!
            w_blks = partition_three_blocks(len(grp))
            span_cols, span_cms, span_pref, span_draws_parts = [], [], [], []
            m_blks: list[tuple[int, ...]] = []
            cur_off = 0
            for wb in w_blks:
                b_idxs = []
                for wi_loc in wb:
                    wi = grp[wi_loc]
                    n_k = len(sld_diag_cols[wi])
                    if n_k > 0:
                        span_cols.extend(sld_diag_cols[wi])
                        span_cms.extend(sld_diag_cms[wi])
                        span_pref.extend(sld_diag_pref[wi])
                        span_draws_parts.append(sld_diag_draws[wi])
                        b_idxs.extend(range(cur_off, cur_off + n_k))
                        cur_off += n_k
                m_blks.append(tuple(b_idxs))
            if any(len(b) == 0 for b in m_blks) or cur_off < 6:
                continue
            d_span = np.hstack(span_draws_parts)
            blks_3 = (m_blks[0], m_blks[1], m_blks[2])
            for sw, sb in sorted(index_bundle["by_start"].items()):
                counts["unit_starts_tested"] += 1
                res = _discover_and_transfer_unit(
                    sid, chrom, d_span, span_cols, span_cms, span_pref, blks_3,
                    cov_c, site_ids_all, assay_all, country_ids_all, clear_mask_all, sb,
                    seed_prefix=f"{tier_name}|c{chrom}|sw{sw}",
                )
                counts["prescreen_hits"] += int(res["prescreen_hit"])
                counts["nominated"] += int(res["nominated"])
                counts["unalignable_rotations"] += int(res["unalignable"])
                counts["incompat_folds_total"] += int(res["incompat_folds"])
                for cr in res["comparisons"]:
                    counts[f"comp_evaluated_D{cr['duration_yr']}"] += 1
                    if cr["all_adequate"]:
                        counts[f"comp_adequate_D{cr['duration_yr']}"] += 1
                    if cr["all_windows_positive"]:
                        counts[f"comp_allpos_D{cr['duration_yr']}"] += 1
                    if cr["all_windows_positive"] and cr["boot_positive"]:
                        counts[f"comp_bootpos_D{cr['duration_yr']}"] += 1
                    if cr["all_adequate"]:
                        cr["interval_start_cm"] = round(s_cm, 5)
                        cr["interval_end_cm"] = round(e_cm, 5)
                        cr["span_cm"] = round(e_cm - s_cm, 5)
                        cr["n_windows_in_span"] = len(grp)
                        cr["interval_n_markers"] = cur_off
                        hits.append(cr)
        return {"counts": dict(counts), "adequate_hits": hits}

    tier_results["scale2_2p5cm_WE_fit_500yr"] = _run_scale2("s2_we_fit", bundles["WE|fit|500"])
    tier_results["scale2_2p5cm_WE_held_500yr"] = _run_scale2("s2_we_held", bundles["WE|held|500"])
    tier_results["scale2_2p5cm_GL_fit_500yr"] = _run_scale2("s2_gl_fit", bundles["GL|fit|500"])

    return {
        "chrom": chrom,
        "shard_idx": shard_idx,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "coarse_strata": coarse_strata_c if shard_idx == 0 else None,
        "arch_meta": arch_meta,
        "tiers": tier_results,
    }


def _deduplicate_and_calibrate_tier(
    tier_name: str,
    chrom_results: list[dict[str, Any]],
    pc_strata_by_chrom: dict[int, np.ndarray],
    *,
    n_perms_null: int = 999,
) -> dict[str, Any]:
    """Merge duplicate allele sets, group overlapping cores, and run 999-perm empirical FWER calibration."""
    tot_counts: Counter[str] = Counter()
    all_hits: list[dict[str, Any]] = []
    for cr in chrom_results:
        tr = cr["tiers"][tier_name]
        tot_counts.update(tr["counts"])
        all_hits.extend(tr["adequate_hits"])

    # Deduplicate identical allele sets per duration: (chrom, comparison_id, frozenset(core), frozenset({frozenset(A), frozenset(B)}))
    dedup_hits: list[dict[str, Any]] = []
    seen_sig: set[Any] = set()
    for h in sorted(all_hits, key=lambda x: (x["chrom"], x["duration_yr"], x["comparison_id"], -(x["weaker_gain_last"] or -999.0), x["unit_id"])):
        ext_pair = frozenset((frozenset(h["ext_a_cols"]), frozenset(h["ext_b_cols"])))
        sig = (h["chrom"], h["comparison_id"], frozenset(h["core_cols"]), ext_pair)
        if sig in seen_sig:
            continue
        seen_sig.add(sig)
        dedup_hits.append(h)

    # Group overlapping splits by shared constituent marker (within same chrom) -> distinct cores
    by_dur_summary: dict[str, Any] = {}
    for dur in ACTIVE_DURATIONS:
        d_hits = [h for h in dedup_hits if h["duration_yr"] == dur]
        # Distinct cores (connected components of splits sharing >= 1 core marker on same chrom)
        parent: dict[int, int] = {i: i for i in range(len(d_hits))}
        def _find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        col_owner: dict[tuple[int, int], int] = {}
        for i, h in enumerate(d_hits):
            for col in h["core_cols"]:
                k = (h["chrom"], col)
                if k in col_owner:
                    ra, rb = _find(i), _find(col_owner[k])
                    if ra != rb:
                        parent[max(ra, rb)] = min(ra, rb)
                else:
                    col_owner[k] = i
        distinct_cores = len({_find(i) for i in range(len(d_hits))})

        # 999-permutation real-genome empirical FWER null across ALL adequate hits in this (tier, duration)!
        # Use chrom-specific pc_strata via a unified per-hit stratum lookup (average / chrom 1 fallback)
        payloads = []
        for h in d_hits:
            ep = h.get("end_payload")
            if ep is not None:
                payloads.append(ep)
        # Use chrom-1 PC strata (global macro-ancestry + assay + coverage) for shared cross-chrom permutation
        ref_strata = pc_strata_by_chrom[min(pc_strata_by_chrom)]
        emp_null = calibrate_empirical_null_999(
            payloads, ref_strata, n_perms=n_perms_null, seed_token=f"emp999|{tier_name}|D{dur}",
        )
        null_maxima = [x for x in emp_null["maxima"] if x is not None]

        # Compute FWER p-value for each candidate and count survivors
        n_allpos = 0
        n_bootpos = 0
        n_fwer_pass = 0
        clean_hits = []
        for h in d_hits:
            wg = h["weaker_gain_last"]
            if wg is not None and emp_null["n_perms"] > 0:
                n_ge = sum(1 for mx in null_maxima if mx >= wg)
                p_emp = (1 + n_ge) / (emp_null["n_perms"] + 1)
            else:
                p_emp = 1.0
            passes_all = bool(h["all_windows_positive"] and h["boot_positive"] and p_emp <= 0.05)
            n_allpos += int(h["all_windows_positive"])
            n_bootpos += int(h["all_windows_positive"] and h["boot_positive"])
            n_fwer_pass += int(passes_all)
            hc = {k: v for k, v in h.items() if k != "end_payload"}
            hc["p_fwer_emp999"] = round(p_emp, 4)
            hc["passes_persistent_differentiation"] = passes_all
            clean_hits.append(hc)

        clean_hits.sort(key=lambda x: (not x["passes_persistent_differentiation"], -(x["weaker_gain_last"] or -999.0), x["chrom"], x["unit_id"]))
        by_dur_summary[str(dur)] = {
            "n_adequate_dedup_splits": len(d_hits),
            "n_distinct_cores": distinct_cores,
            "n_all_windows_positive": n_allpos,
            "n_boot_positive": n_bootpos,
            "n_pass_fwer_0p05": n_fwer_pass,
            "emp_null_999_summary": {
                **emp_null["maxima_summary"],
                "mean_shuffled_fraction": emp_null["mean_shuffled_fraction"],
            },
            "top_candidates": clean_hits[:25],
        }

    return {
        "raw_counts": dict(sorted(tot_counts.items())),
        "by_duration": by_dur_summary,
    }


def run_carpathian_and_scale3_audit(
    meta: dict[str, Any],
    packed: Any,
    tv_map: dict[int, Any],
    positions: dict[int, int],
    regions: dict[int, int],
    hierarchical_json: Path,
    loco_suite: dict[int, Any],
    bundles: dict[str, Any],
    *,
    n_perms_null: int = 999,
) -> dict[str, Any]:
    """Scale 3: Dedicated Carpathian 11-member intersection vs 6-chrom core + cross-chromosome scan."""
    store: AtlasStore = meta["store"]
    all_panel_rows = meta["panel_rows"]
    cat_idx = np.array([meta["row_to_idx"][int(r[0])] for r in meta["cat_all"]], dtype=np.int64)
    ref_rows = np.array([int(r[0]) for r in meta["ref_all"]], dtype=np.int64)
    site_ids_all = np.array([meta["site_by_row"][int(r[0])] for r in meta["all_entries"]], dtype=np.int64)
    assay_all = np.array([meta["assay_by_row"][int(r[0])] for r in meta["all_entries"]], dtype=np.int8)
    region_all = np.array([meta["region_by_row"][int(r[0])] for r in meta["all_entries"]], dtype=np.int8)
    win_all = np.array([meta["window_by_row"][int(r[0])] for r in meta["all_entries"]], dtype=np.int8)

    hier = json.loads(hierarchical_json.read_text(encoding="utf-8"))
    we_m = hier["module_h1_self_nesting_dags"]["WestEurasia_PoolM_TrackB"]
    nodes_by_id = {n["node_id"]: n for n in we_m["nodes"]} if isinstance(we_m["nodes"], list) else we_m["nodes"]

    target_ids = ("hpat_18ca330f7eb4", "hpat_289ae9d20de2", "hpat_ceda9937d8db")
    core6_id = "hpat_45081b20fea5"

    def _constituent_set(nid: str) -> set[tuple[int, str]]:
        nd = nodes_by_id[nid]
        chroms_l = nd["chroms"]
        pids_l = nd["pattern_ids"]
        return set(zip(chroms_l, pids_l))

    sets_3 = {nid: _constituent_set(nid) for nid in target_ids}
    inter_11 = set.intersection(*sets_3.values())
    core_6 = _constituent_set(core6_id)
    exts = {nid: sorted(sets_3[nid] - inter_11) for nid in target_ids}

    # Build marker-level carrier table for every constituent in union(sets_3) across all 13,152 individuals
    union_const = sorted(set.union(*sets_3.values()))
    # Lookup short_ld windows & local_combination vertices from store
    sld_by_vid: dict[str, tuple[int, list[int], np.ndarray, np.ndarray]] = {}
    sld_groups = defaultdict(lambda: defaultdict(list))
    for v in store.vertices.values():
        if v.builder == "short_ld":
            sld_groups[v.chrom][(v.start_cm, v.end_cm)].append(v)
    for c, gmap in sld_groups.items():
        for _, grp in gmap.items():
            ordered = sorted(grp, key=lambda v: v.metadata["template_rank"])
            payload = store.profiles[ordered[0].profile_digest]
            cols = [int(x) for x in payload["cols"].tolist()]
            pref = np.asarray(payload["p_ref"], dtype=np.float64)
            seq = np.stack([store.profiles[v.profile_digest]["seq"] for v in ordered])
            for rnk, v in enumerate(ordered):
                sld_by_vid[v.vertex_id] = (c, cols, seq, pref)

    clusters_by_id = {cl.cluster_id: cl for cl in extract_rare_clusters(store)}

    # For each constituent (chrom, pat_id), compute catalog-fit two-copy carrier posterior P(Z>=1)
    # and collect its constituent raw marker columns for leave-one-chromosome-out hidden-allele scoring!
    const_post: dict[tuple[int, str], np.ndarray] = {}
    const_cols: dict[tuple[int, str], list[int]] = {}
    for c, pid in union_const:
        if pid.startswith("lc:"):
            vid = pid.split(":", 1)[1]
            v = store.vertices[vid]
            p_vids = v.metadata["parts"]
            p_cols_all = []
            part_ps = []
            for pv in p_vids:
                if pv in sld_by_vid:
                    _, cols_w, seq_w, pref_w = sld_by_vid[pv]
                    p_cols_all.extend(cols_w)
                    d_w = single_draws(unpack_dosage(packed, all_panel_rows, np.array(cols_w, dtype=np.int64)))
                    mod_w = fit_short_ld_two_copy(d_w[cat_idx], seq_w, pref_w)
                    rnk = store.vertices[pv].metadata["template_rank"]
                    part_ps.append(two_copy_carrier_posterior(d_w, mod_w)[:, rnk])
            const_cols[(c, pid)] = sorted(set(p_cols_all))
            if part_ps:
                stack = np.vstack([np.nan_to_num(x, nan=0.0) for x in part_ps])
                const_post[(c, pid)] = np.prod(stack, axis=0)
            else:
                const_post[(c, pid)] = np.zeros(len(all_panel_rows), dtype=np.float64)
        elif pid.startswith("rcl_"):
            cid_s, h_s = pid.split(":")
            cl = clusters_by_id[cid_s]
            k_i = int(h_s[1:]) - 1
            d_c = polarize_minor_draws(single_draws(unpack_dosage(packed, all_panel_rows, cl.cols)), cl.minor_draws)
            mod_c = fit_rare_cluster(d_c[cat_idx], cl.p_ref_minor, max_k=2)
            p_c = two_copy_carrier_posterior(d_c, mod_c)[:, min(k_i, mod_c.n_states - 2)]
            const_cols[(c, pid)] = cl.cols.tolist()
            const_post[(c, pid)] = np.nan_to_num(p_c, nan=0.0)
        elif pid.startswith("sld:"):
            _, vid, s_tag = pid.split(":")
            s_i = int(s_tag[1:]) - 1
            _, cols_w, seq_w, pref_w = sld_by_vid[vid]
            d_w = single_draws(unpack_dosage(packed, all_panel_rows, np.array(cols_w, dtype=np.int64)))
            mod_w = fit_short_ld_two_copy(d_w[cat_idx], seq_w, pref_w)
            p_w = two_copy_carrier_posterior(d_w, mod_w)[:, min(s_i, mod_w.n_states - 2)]
            const_cols[(c, pid)] = list(cols_w)
            const_post[(c, pid)] = np.nan_to_num(p_w, nan=0.0)
        else:
            raise ValueError(f"Unrecognized hierarchy pattern_id format: {pid!r}")

    # Check exact carrier counts of the 11-member intersection & its 3 extensions across all 20 500-yr WestEurasia windows!
    # Define direct multi-chrom carrier count: >= 3 constituent chroms with P >= 0.50 (strictly on WestEurasia fit_only & heldout_all)
    fit_mask = np.zeros(len(all_panel_rows), dtype=bool)
    for r in meta["fit_reps"]:
        fit_mask[meta["row_to_idx"][int(r[0])]] = True
    held_mask = np.zeros(len(all_panel_rows), dtype=bool)
    for r in meta["held_reps"]:
        held_mask[meta["row_to_idx"][int(r[0])]] = True
    we_mask = (region_all == 0)

    def _pattern_window_census(cset: set[tuple[int, str]]) -> dict[str, Any]:
        mat = np.column_stack([const_post[k] for k in sorted(cset)])  # (N_all, L)
        ge05 = (mat >= 0.50).sum(axis=1)
        mean_p = mat.mean(axis=1)
        by_w = {}
        for w in range(N_GRID_WINDOWS):
            wm = we_mask & (win_all == w)
            fm = wm & fit_mask
            hm = wm & held_mask
            n_f_ge3 = int((ge05[fm] >= 3).sum())
            n_h_ge3 = int((ge05[hm] >= 3).sum())
            if n_f_ge3 > 0 or n_h_ge3 > 0 or w >= 14:
                by_w[grid_window_label(w)] = {
                    "fit_n": int(fm.sum()),
                    "fit_ge3_chroms": n_f_ge3,
                    "fit_mean_p": round(float(mean_p[fm].mean()), 4) if fm.any() else 0.0,
                    "held_n": int(hm.sum()),
                    "held_ge3_chroms": n_h_ge3,
                    "held_mean_p": round(float(mean_p[hm].mean()), 4) if hm.any() else 0.0,
                }
        return {
            "n_constituents": len(cset),
            "chroms": sorted({c for c, _ in cset}),
            "by_window_WE": by_w,
        }

    # Strict leave-all-tested-chromosomes-out PCA check for the 11-member intersection (11 chroms excluded -> 11 left!)
    inter_chroms = sorted({c for c, _ in inter_11})
    remaining_chroms = [c for c in CHROMS if c not in set(inter_chroms)]
    pca_excl_all_available = len(remaining_chroms) >= 5
    inter_11_held_score = None
    if pca_excl_all_available:
        # Fit strict out-of-pattern PCA excluding all 11 tested chromosomes strictly on reference!
        pca_out = fit_loco_pca(packed, tv_map, ref_rows, exclude_chroms=inter_chroms, n_components=10)
        pcs_out, cov_out = project_pca_ridge(packed, all_panel_rows, pca_out)
        # Also evaluate single-chrom LOCO separately in [500, 1000) (the ONLY window with >= 8 carriers!)
        # Score leave-one-chromosome-out prediction of each of the 11 chromosomes from the other 10
        # vs M0 (out-of-pattern PC1..10 + assay + cov) on WestEurasia fit_only in [500, 1000) and [1000, 1500)!
        cm = (pcs_out[cat_idx]).mean(axis=0)
        cs = np.where(pcs_out[cat_idx].std(axis=0) > 1e-6, pcs_out[cat_idx].std(axis=0), 1.0)
        pcs_std = (pcs_out - cm) / cs
        cgs = float(cov_out[cat_idx].std())
        cov_std = (cov_out - float(cov_out[cat_idx].mean())) / (cgs if cgs > 1e-6 else 1.0)
        asy_d = np.column_stack([(assay_all == k).astype(np.float64) for k in (1, 2, 3)])
        Z_excl = np.column_stack([pcs_std, asy_d, cov_std])

        # Compute leave-one-chrom-out core-over-background log-prob gain in [500, 1000) vs [1000, 1500)
        from pattern_atlas.models.branch_models import fit_ridge_logistic_prior, predict_ridge_logistic
        inter_scores_by_w = {}
        for w_idx, w_lbl in ((16, "[0,500)"), (17, "[500,1000)"), (18, "[1000,1500)")):
            cal_m = we_mask & (win_all == w_idx)
            cat_w = np.array([i for i in cat_idx.tolist() if cal_m[i]], dtype=np.int64)
            fit_w = np.where(cal_m & fit_mask)[0]
            if len(cat_w) < 30 or len(fit_w) < 16:
                continue
            gains_excl, gains_loco1 = [], []
            for c_hid, pid_hid in sorted(inter_11):
                others = [k for k in sorted(inter_11) if k != (c_hid, pid_hid)]
                x_other = np.column_stack([const_post[k] for k in others]).mean(axis=1)
                y_bin = (const_post[(c_hid, pid_hid)] >= 0.50).astype(np.float64)
                p0_w = float(np.clip(y_bin[cat_w].mean(), 0.01, 0.99))
                # Exclude-all-11-chroms ancestry baseline vs +other-10-chroms core
                b0_m0, bc_m0 = fit_ridge_logistic_prior(Z_excl[cat_w], y_bin[cat_w], p0_w, lam_coef=5.0)
                p_m0 = predict_ridge_logistic(Z_excl[fit_w], b0_m0, bc_m0)
                Z_plus = np.column_stack([Z_excl, x_other])
                b0_m1, bc_m1 = fit_ridge_logistic_prior(Z_plus[cat_w], y_bin[cat_w], p0_w, lam_coef=5.0)
                p_m1 = predict_ridge_logistic(Z_plus[fit_w], b0_m1, bc_m1)
                yt = y_bin[fit_w]
                ll0 = np.where(yt == 1.0, np.log(p_m0), np.log(1.0 - p_m0)).mean()
                ll1 = np.where(yt == 1.0, np.log(p_m1), np.log(1.0 - p_m1)).mean()
                gains_excl.append(float(ll1 - ll0))

                # Original single-chrom LOCO baseline for comparison
                pcs1, cg1 = project_pca_ridge(packed, all_panel_rows, loco_suite[c_hid])
                p1s = (pcs1 - pcs1[cat_idx].mean(axis=0)) / np.where(pcs1[cat_idx].std(axis=0) > 1e-6, pcs1[cat_idx].std(axis=0), 1.0)
                Z_loc1 = np.column_stack([p1s, asy_d, cov_std])
                b0_l0, bc_l0 = fit_ridge_logistic_prior(Z_loc1[cat_w], y_bin[cat_w], p0_w, lam_coef=5.0)
                pl0 = predict_ridge_logistic(Z_loc1[fit_w], b0_l0, bc_l0)
                Z_loc1p = np.column_stack([Z_loc1, x_other])
                b0_l1, bc_l1 = fit_ridge_logistic_prior(Z_loc1p[cat_w], y_bin[cat_w], p0_w, lam_coef=5.0)
                pl1 = predict_ridge_logistic(Z_loc1p[fit_w], b0_l1, bc_l1)
                gains_loco1.append(float(
                    np.where(yt == 1.0, np.log(pl1), np.log(1.0 - pl1)).mean()
                    - np.where(yt == 1.0, np.log(pl0), np.log(1.0 - pl0)).mean()
                ))
            inter_scores_by_w[w_lbl] = {
                "n_fit_families": int(len(fit_w)),
                "n_cat_families": int(len(cat_w)),
                "mean_loco_all11_excluded_ll_gain": round(float(np.mean(gains_excl)), 6),
                "mean_loco_single_chrom_ll_gain": round(float(np.mean(gains_loco1)), 6),
                "n_chroms_positive_all11_excluded": int(sum(g > 0 for g in gains_excl)),
            }
        inter_11_held_score = {
            "n_chroms_in_intersection": len(inter_chroms),
            "n_chroms_remaining_for_pca": len(remaining_chroms),
            "scores_by_window_WE_fit": inter_scores_by_w,
        }

    # Also summarize Scale 3 genome-wide multi-chromosome persistent DAG nodes from hierarchical.json
    # Check whether ANY WestEurasia Track A or Track B hierarchical node has >= 2 powered branches across >= 1000 yr!
    we_b_nodes = list(nodes_by_id.values())
    we_multi_ep = [
        {
            "node_id": n["node_id"],
            "kind": n["kind"],
            "breadth_l": n.get("breadth_l"),
            "temporal_span": n.get("temporal_span"),
            "existence_state": n.get("existence_state"),
            "history_call": n.get("history_call"),
        }
        for n in we_b_nodes
        if n.get("temporal_span") in ("multi_epoch", "all_epochs")
        and n.get("existence_state") == "STRONG_EVIDENCE"
    ]

    return {
        "carpathian_intersection_audit": {
            "source_nodes": list(target_ids),
            "core_6_id": core6_id,
            "n_intersection_11": len(inter_11),
            "core_6_subset_of_inter_11": core_6.issubset(inter_11),
            "intersection_11_constituents": [[c, p] for c, p in sorted(inter_11)],
            "extensions_beyond_11": {nid: [[c, p] for c, p in ex] for nid, ex in exts.items()},
            "core_6_window_census": _pattern_window_census(core_6),
            "intersection_11_window_census": _pattern_window_census(inter_11),
            "full_nodes_window_census": {nid: _pattern_window_census(sets_3[nid]) for nid in target_ids},
            "intersection_11_loco_prediction": inter_11_held_score,
        },
        "hierarchy_west_eurasia_multi_epoch_nodes": {
            "n_nodes_total_WE_PoolM_TrackB": len(we_b_nodes),
            "n_strong_multi_or_all_epoch": len(we_multi_ep),
            "nodes": we_multi_ep[:15],
        },
    }


def run_full_scan(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
    biographies_json: Path,
    hierarchical_json: Path,
    *,
    chroms: Sequence[int] = CHROMS,
    workers: int = 12,
    n_perms_null: int = 999,
    scale3_only: bool = False,
) -> dict[str, Any]:
    """Run the full frozen multi-scale scan across all five tracks + 999-perm empirical FWER calibration."""
    t0 = time.perf_counter()
    digests = verify_pinned_inputs(
        store_dir, panel_dir, release_dir,
        biographies_json=biographies_json,
        hierarchical_json=hierarchical_json,
    )
    meta = _load_metadata_and_partition(store_dir, panel_dir, release_dir)
    store: AtlasStore = meta["store"]
    folds_fit: FoldAssignment = meta["folds"]
    all_entries = meta["all_entries"]
    row_to_idx = meta["row_to_idx"]
    all_panel_rows = meta["panel_rows"]

    # Build matching 5-fold site-family split for the sensitivity cohort `heldout_all` (fit + reference, 3,915 families)
    folds_held = build_site_family_folds(
        fit_all_entries=meta["fit_all"] + meta["ref_all"],
        fit_rep_entries=meta["held_reps"],
        catalog_entries=meta["cat_all"],
        region_by_row=meta["region_by_row"],
        assay_by_row=meta["assay_by_row"],
        window_by_row=meta["window_by_row"],
        n_folds=5,
        seed_tag="branches-held-folds-v1",
    )

    # Precompute aligned per-individual metadata arrays (length N_all = 13,152)
    site_ids_all = np.array([meta["site_by_row"][int(r[0])] for r in all_entries], dtype=np.int64)
    assay_all = np.array([meta["assay_by_row"][int(r[0])] for r in all_entries], dtype=np.int8)
    region_all = np.array([meta["region_by_row"][int(r[0])] for r in all_entries], dtype=np.int8)
    clear_mask_all = np.array([not meta["dating_by_row"][int(r[0])].is_boundary_uncertain for r in all_entries], dtype=bool)
    cat_idx = np.array([row_to_idx[int(r[0])] for r in meta["cat_all"]], dtype=np.int64)
    ref_rows = np.array([int(r[0]) for r in meta["ref_all"]], dtype=np.int64)

    # Country IDs (from panel.tsv) for country-equalized robustness check
    import csv
    tsv_country: dict[str, str] = {}
    with (panel_dir / "panel.tsv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tsv_country[row["genetic_id"]] = row.get("country") or "Unknown"
    countries_str = [tsv_country.get(str(r[6]), "Unknown") for r in all_entries]
    uniq_cty = sorted(set(countries_str))
    cty_map = {c: i for i, c in enumerate(uniq_cty)}
    country_ids_all = np.array([cty_map[c] for c in countries_str], dtype=np.int64)

    # Assay dummies (Shotgun, Twist, Other; 1240k = reference) and macro-region dummies
    assay_dummies = np.column_stack([(assay_all == k).astype(np.float64) for k in (1, 2, 3)])
    geo_dummies = np.column_stack([(region_all == k).astype(np.float64) for k in (1, 2, 3, 4)])

    # Build fold-window index bundles for all 500-yr and 1,000-yr scopes
    bundles = {
        "WE|fit|500": _build_fold_window_index(all_entries, row_to_idx, folds_fit, meta["fit_reps"], meta["region_by_row"], meta["window_by_row"], "WestEurasia", use_1000yr=False),
        "WE|held|500": _build_fold_window_index(all_entries, row_to_idx, folds_held, meta["held_reps"], meta["region_by_row"], meta["window_by_row"], "WestEurasia", use_1000yr=False),
        "GL|fit|500": _build_fold_window_index(all_entries, row_to_idx, folds_fit, meta["fit_reps"], meta["region_by_row"], meta["window_by_row"], "Global", use_1000yr=False),
        "WE|fit|1000": _build_fold_window_index(all_entries, row_to_idx, folds_fit, meta["fit_reps"], meta["region_by_row"], meta["window_by_row"], "WestEurasia", use_1000yr=True),
        "WE|held|1000": _build_fold_window_index(all_entries, row_to_idx, folds_held, meta["held_reps"], meta["region_by_row"], meta["window_by_row"], "WestEurasia", use_1000yr=True),
        "GL|held|1000": _build_fold_window_index(all_entries, row_to_idx, folds_held, meta["held_reps"], meta["region_by_row"], meta["window_by_row"], "Global", use_1000yr=True),
    }

    # Load packed panel, marker maps, and fit LOCO PC1..PC10 strictly on reference!
    packed, roster, tv_map = load_packed_panel(panel_dir)
    if any(roster[int(r[0])]["genetic_id"] != r[6] or roster[int(r[0])]["master_id"] != r[5] for r in all_entries):
        raise ValueError("Panel identity mismatch")
    positions, regions = physical_regions(panel_dir / "markers.snp")
    target_chroms = tuple(sorted(int(c) for c in chroms))
    loco_suite = fit_loco_pca_suite(packed, tv_map, ref_rows, target_chroms, n_components=10)

    clusters_by_chrom: dict[int, list[Any]] = defaultdict(list)
    for cl in extract_rare_clusters(store):
        clusters_by_chrom[cl.chrom].append(cl)

    sld_groups = defaultdict(lambda: defaultdict(list))
    for v in store.vertices.values():
        if v.builder == "short_ld":
            sld_groups[v.chrom][(v.start_cm, v.end_cm)].append(v)
    sld_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for c in CHROMS:
        for (s_cm, e_cm), grp in sorted(sld_groups[c].items()):
            ordered = sorted(grp, key=lambda v: v.metadata["template_rank"])
            payload = store.profiles[ordered[0].profile_digest]
            cols = [int(x) for x in payload["cols"].tolist()]
            bps = [int(positions[x]) for x in cols if x in positions]
            if not bps:
                continue
            sides = {int(regions.get(x, 0)) for x in cols if x in positions}
            side = next(iter(sides)) if len(sides) == 1 else -1
            if side < 0:
                continue
            seq = np.stack([store.profiles[v.profile_digest]["seq"] for v in ordered])
            sld_by_chrom[c].append({
                "start_cm": float(s_cm),
                "end_cm": float(e_cm),
                "start_bp": min(bps),
                "end_bp": max(bps),
                "cols": cols,
                "seq": seq,
                "p_ref": np.asarray(payload["p_ref"], dtype=np.float64),
                "side": side,
            })

    global _SCAN_CTX
    _SCAN_CTX = {
        "packed": packed,
        "ref_rows": ref_rows,
        "all_panel_rows": all_panel_rows,
        "cat_idx": cat_idx,
        "tv_map": tv_map,
        "positions": positions,
        "regions": regions,
        "loco_suite": loco_suite,
        "site_ids_all": site_ids_all,
        "assay_all": assay_all,
        "region_all": region_all,
        "country_ids_all": country_ids_all,
        "clear_mask_all": clear_mask_all,
        "assay_dummies": assay_dummies,
        "geo_dummies": geo_dummies,
        "bundles": bundles,
        "clusters_by_chrom": clusters_by_chrom,
        "sld_by_chrom": sld_by_chrom,
    }

    if scale3_only:
        scale3_out = run_carpathian_and_scale3_audit(
            meta, packed, tv_map, positions, regions, hierarchical_json, loco_suite, bundles,
            n_perms_null=n_perms_null,
        )
        elapsed = time.perf_counter() - t0
        peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        return {
            "schema": "autosomal_branches_scale3_v1",
            "chroms": list(target_chroms),
            "environment": {
                "python": sys.version.split()[0],
                "numpy": np.__version__,
                "pattern_atlas": __version__,
                "toolkit": TOOLKIT_PIN,
            },
            "input_digests": digests,
            "fold_digests": {
                "fit_only": folds_fit.assignment_digest,
                "heldout_all": folds_held.assignment_digest,
            },
            "scale3_cross_chrom": scale3_out,
            "diagnostics": {
                "elapsed_sec": round(elapsed, 2),
                "peak_rss_mib": round(peak_mib, 1),
                "per_shard_sec": {},
                "workers": workers,
            },
        }

    # Build balanced ~50 cM shard tasks sorted largest-first (eliminating single-worker tail stragglers;
    # results are strictly sorted & deduplicated downstream so output is byte-identical across worker counts!)
    shard_tasks: list[tuple[int, int, int]] = []
    for c in target_chroms:
        cm_span = float(tv_map[c][0][-1] - tv_map[c][0][0]) if len(tv_map[c][0]) > 1 else 50.0
        ns = max(1, int(round(cm_span / 50.0))) if len(target_chroms) >= 6 else 1
        for si in range(ns):
            shard_tasks.append((c, si, ns))

    if workers > 1 and len(shard_tasks) > 1:
        ctx_mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=min(workers, len(shard_tasks)), mp_context=ctx_mp) as ex:
            chrom_results = list(ex.map(_scan_chrom_worker, shard_tasks))
    else:
        chrom_results = [_scan_chrom_worker(t) for t in shard_tasks]
    _SCAN_CTX = None

    coarse_strata_by_chrom = {r["chrom"]: r["coarse_strata"] for r in chrom_results if r["coarse_strata"] is not None}
    arch_meta_all = {}
    for r in chrom_results:
        arch_meta_all.update(r["arch_meta"])

    tier_names = (
        "scale1a_WE_fit_500yr",
        "scale1a_WE_held_500yr",
        "scale1a_GL_fit_500yr",
        "scale1b_optA_WE_fit_500yr",
        "scale1b_optA_WE_held_500yr",
        "scale1b_optA_GL_fit_500yr",
        "scale1c_optC_WE_fit_1000yr",
        "scale1c_optC_WE_held_1000yr",
        "scale1c_optC_GL_held_1000yr",
        "archived_rare_clusters_WE_fit_500yr",
        "archived_rare_clusters_WE_held_1000yr",
        "scale2_2p5cm_WE_fit_500yr",
        "scale2_2p5cm_WE_held_500yr",
        "scale2_2p5cm_GL_fit_500yr",
    )
    tiers_out: dict[str, Any] = {}
    for tn in tier_names:
        tiers_out[tn] = _deduplicate_and_calibrate_tier(tn, chrom_results, coarse_strata_by_chrom, n_perms_null=n_perms_null)

    # Scale 3 (cross-chromosome + Carpathian 11-member intersection) when full autosomes requested
    scale3_out = None
    if len(target_chroms) == 22:
        scale3_out = run_carpathian_and_scale3_audit(
            meta, packed, tv_map, positions, regions, hierarchical_json, loco_suite, bundles,
            n_perms_null=n_perms_null,
        )

    elapsed = time.perf_counter() - t0
    peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    return {
        "schema": "autosomal_branches_scan_v1",
        "chroms": list(target_chroms),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": __version__,
            "toolkit": TOOLKIT_PIN,
        },
        "input_digests": digests,
        "fold_digests": {
            "fit_only": folds_fit.assignment_digest,
            "heldout_all": folds_held.assignment_digest,
        },
        "archived_m_ge6_summary": {
            "n_clusters": len(arch_meta_all),
            "n_catalog_k2": sum(1 for v in arch_meta_all.values() if v["catalog_k"] == 2),
            "chr10_motivating_meta": arch_meta_all.get("rcl_c0320066f77f841e"),
        },
        "tiers": tiers_out,
        "scale3_cross_chrom": scale3_out,
        "diagnostics": {
            "elapsed_sec": round(elapsed, 2),
            "peak_rss_mib": round(peak_mib, 1),
            "per_shard_sec": {f"{r['chrom']}.{r['shard_idx']}": r["elapsed_sec"] for r in chrom_results},
            "workers": workers,
        },
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Multi-scale autosomal branch longevity scan.")
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--biographies-json", type=Path, required=True)
    ap.add_argument("--hierarchical-json", type=Path, required=True)
    ap.add_argument("--chroms", type=str, default="1-22")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--n-perms-null", type=int, default=999)
    ap.add_argument("--scale3-only", action="store_true")
    args = ap.parse_args(argv)

    chrom_list: list[int] = []
    for part in args.chroms.split(","):
        if "-" in part:
            a, b = part.split("-", 1)
            chrom_list.extend(range(int(a), int(b) + 1))
        else:
            chrom_list.append(int(part))

    report = run_full_scan(
        store_dir=args.store,
        panel_dir=args.panel_dir,
        release_dir=args.release_dir,
        biographies_json=args.biographies_json,
        hierarchical_json=args.hierarchical_json,
        chroms=chrom_list,
        workers=args.workers,
        n_perms_null=args.n_perms_null,
        scale3_only=args.scale3_only,
    )
    diag = report["diagnostics"]
    canonical = {k: v for k, v in report.items() if k != "diagnostics"}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(canonical) + "\n", encoding="utf-8")
    print(
        f"[scan] wrote {args.out} ({args.out.stat().st_size} bytes, "
        f"sha256={file_sha256(args.out)}, elapsed={diag['elapsed_sec']}s, "
        f"peak_rss={diag['peak_rss_mib']} MiB, max_shard_sec={max(diag['per_shard_sec'].values(), default=0.0)})",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
