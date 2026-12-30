"""Autosomal branch longevity study (`audits/AUTOSOMAL_BRANCHES_DESIGN.md`).

Stage 1 (`--mode census`): Strictly hidden-allele-blind coverage and capacity census.
Verifies all pinned input SHA-256 digests and toolkit versions, reproduces the exact
`atlas-catalog` family/site partition and 5-fold anti-leakage site-family split, parses
100% of dating distributions, and evaluates callable markers, independent sites, families,
and perfect-recognition capacity across all three scales (Local 0.9 cM dual-grid rare
clusters + archived clusters; Longer linked <= 2.5 cM combinations; Across chromosomes)
and all five durations (500, 1000, 2000, 4000, 8000 yr) without reading any allele state
(`0`/`1`) on discovery, calibration, or test genotypes (`reference` MAF eligibility and
binary callability `dosage >= 0` only).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import math
import multiprocessing
from pathlib import Path
import resource
import sys
import time
from typing import Any

import numpy as np

from pattern_atlas import __version__, canonical_json
from pattern_atlas.adapters.discovery import file_sha256, unpack_dosage
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models.branches import (
    DURATIONS_YR, LONGER_MAX_SPAN_CM, MIN_BRANCH_EFF_FAMILIES, MIN_BRANCH_SITES,
    DurationComparisonSpec, enumerate_1000yr_comparisons, enumerate_duration_comparisons,
)
from pattern_atlas.models.dating import (
    N_GRID_WINDOWS, DatingDistribution, grid_window_label,
)
from pattern_atlas.models.markers import (
    LOCAL_HALF_OFFSET_CM, LOCAL_INTERVAL_CM, TiledInterval, in_masked_region,
    prescreen_visible_components,
)
from pattern_atlas.models.sampling import FoldAssignment, binomial_tail_ge_k
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.models.branch_models import (
    SYNTHETIC_SCENARIOS,
    evaluate_interval_comparison,
    simulate_complete_null_search,
    simulate_synthetic_interval,
)
from pattern_atlas.research.branch_inputs import load_branch_inputs
from pattern_atlas.research.chromosomes import reference_markers, tile_reference_markers
from pattern_atlas.research.patterns import index_patterns, mapped_windows

PREVALENCE_GRID: tuple[float, ...] = (0.02, 0.05, 0.10, 0.15, 0.20, 0.30)

# Fork-shared read-only census state
_CENSUS_CTX: dict[str, Any] | None = None


def _census_chrom_worker(chrom: int) -> dict[str, Any]:
    """Per-chromosome strictly hidden-allele-blind census (reference MAF + callability >=0 ONLY)."""
    ctx = _CENSUS_CTX
    assert ctx is not None
    packed = ctx["packed"]
    ref_rows = ctx["ref_rows"]
    all_panel_rows = ctx["all_panel_rows"]
    axis = ctx["tv_map"][chrom]
    markers = reference_markers(packed, ref_rows, axis, ctx["positions"], ctx["regions"])
    rare3 = [m for m in markers if m.maf < 0.03]
    maf25 = [m for m in markers if m.maf < 0.25]
    rare3_cols = [m.col for m in rare3]
    maf25_cols = [m.col for m in maf25]
    n_elig_all = len(markers)
    n_elig_rare5 = sum(m.maf < 0.05 for m in markers)
    intervals = tile_reference_markers(
        chrom, rare3, width_cm=LOCAL_INTERVAL_CM, offset_cm=LOCAL_HALF_OFFSET_CM,
    )
    intervals_maf25 = tile_reference_markers(
        chrom, maf25, width_cm=LOCAL_INTERVAL_CM, offset_cm=LOCAL_HALF_OFFSET_CM,
    )

    # Read ONLY binary callability (`single_draws >= 0`) on all 13,152 individuals for maf25 (superset of rare3)!
    col_to_m25 = {c: i for i, c in enumerate(maf25_cols)}
    if maf25_cols:
        m25_col_arr = np.array(maf25_cols, dtype=np.int64)
        called_m25 = np.empty((len(all_panel_rows), len(maf25_cols)), dtype=bool)
        for begin in range(0, len(maf25_cols), 512):
            sub_cols = m25_col_arr[begin : begin + 512]
            called_m25[:, begin : begin + 512] = single_draws(unpack_dosage(packed, all_panel_rows, sub_cols)) >= 0
    else:
        called_m25 = np.zeros((len(all_panel_rows), 0), dtype=bool)

    r3_in_m25 = [col_to_m25[c] for c in rare3_cols]
    called_r3 = called_m25[:, r3_in_m25] if r3_in_m25 else np.zeros((len(all_panel_rows), 0), dtype=bool)
    col_to_r3 = {c: i for i, c in enumerate(rare3_cols)}

    # Cohort / window index lookup (precomputed in main process)
    # Evaluate for scopes x cohorts x 20 grid windows
    # Each entry in `cohort_win_rows[(scope, cohort, w)]` is (idx_arr, site_arr)
    cohort_win_rows: dict[tuple[str, str, int], tuple[np.ndarray, np.ndarray]] = ctx["cohort_win_rows"]
    cohort_iv_rows: dict[tuple[str, str, tuple[int, ...]], tuple[np.ndarray, np.ndarray]] = ctx["cohort_iv_rows"]
    dur_specs: dict[int, list[DurationComparisonSpec]] = ctx["dur_specs"]

    def _window_callable_counts(
        col_idxs: list[int],
        blocks: tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]],
        idx_arr: np.ndarray,
        site_arr: np.ndarray,
        min_vis: int = 4,
        min_hid: int = 1,
    ) -> tuple[int, int, float, int, int]:
        """For one interval & window, compute median-across-3-rotations callable families/sites.

        Returns (n_fam_strict, n_site_strict, mean_call_rate, n_fam_any, n_site_any)
        where strict requires >= min_vis visible & >= min_hid hidden calls in >= 2 rotations
        (evaluated via the 2nd-highest count across the 3 rotations), and any requires
        >= 1 visible & >= 1 hidden call in >= 2 rotations.
        """
        if len(idx_arr) == 0 or not col_idxs:
            return 0, 0, 0.0, 0, 0
        sub = called_r3[np.ix_(idx_arr, col_idxs)]  # (N_w, M) bool
        mean_cr = float(sub.mean())
        tot_obs = sub.sum(axis=1)
        strict_fams = []
        strict_sites = []
        any_fams = []
        any_sites = []
        for b in blocks:
            hid_obs = sub[:, list(b)].sum(axis=1)
            vis_obs = tot_obs - hid_obs
            ok_s = (vis_obs >= min_vis) & (hid_obs >= min_hid)
            ok_a = (vis_obs >= 1) & (hid_obs >= 1)
            strict_fams.append(int(ok_s.sum()))
            strict_sites.append(int(len(np.unique(site_arr[ok_s]))) if ok_s.any() else 0)
            any_fams.append(int(ok_a.sum()))
            any_sites.append(int(len(np.unique(site_arr[ok_a]))) if ok_a.any() else 0)
        # 2nd-highest across 3 rotations = exact threshold for ">= 2 rotations qualify"
        strict_fams.sort()
        strict_sites.sort()
        any_fams.sort()
        any_sites.sort()
        return strict_fams[1], strict_sites[1], mean_cr, any_fams[1], any_sites[1]

    # Tally local 0.9 cM interval marker counts and capacity across all (scope, cohort, duration)
    iv_marker_hist = Counter()
    iv_ge6_by_grid = [0, 0]
    iv_ge6_list: list[TiledInterval] = []
    for iv in intervals:
        m = iv.n_markers
        if m >= 20:
            iv_marker_hist["ge20"] += 1
        elif m >= 10:
            iv_marker_hist["10_19"] += 1
        elif m >= 6:
            iv_marker_hist["6_9"] += 1
        elif m >= 4:
            iv_marker_hist["4_5"] += 1
        else:
            iv_marker_hist["1_3"] += 1
        if iv.n_rotations_with_min_visible(4, 1) >= 2:
            iv_ge6_by_grid[iv.grid] += 1
            iv_ge6_list.append(iv)

    # Evaluate local M>=6 intervals across scopes, cohorts, and durations
    # Track per (scope, cohort, duration):
    # - number of intervals passing demographic_hard_ok in >= 1 comparison (any start window)
    # - number of intervals passing expected_ok at reference-MAF bound (p4 / 2) and at each r in PREVALENCE_GRID
    # - also per-comparison counts!
    scopes_cohorts = [
        ("WestEurasia", "fit_only"),
        ("WestEurasia", "fit_only_clear"),
        ("WestEurasia", "heldout_all"),
        ("Global", "fit_only"),
        ("Global", "heldout_all"),
    ]

    local_cap: dict[str, Any] = {}
    for sc, coh in scopes_cohorts:
        key = f"{sc}|{coh}"
        # Per-duration aggregate over intervals on this chromosome
        by_dur: dict[str, dict[str, Any]] = {}
        for dur in DURATIONS_YR:
            by_dur[str(dur)] = {
                "n_iv_ge6": len(iv_ge6_list),
                "iv_pass_demog_any_start_strict": 0,
                "iv_pass_demog_any_start_anyobs": 0,
                "iv_pass_refmaf_exp_strict": 0,
                "iv_pass_refmaf_p50_strict": 0,
                "iv_pass_refmaf_p10_strict": 0,
                "iv_pass_prev_exp_strict": {str(r): 0 for r in PREVALENCE_GRID},
                "iv_pass_prev_exp_anyobs": {str(r): 0 for r in PREVALENCE_GRID},
                "comp_iv_pass_demog_strict": defaultdict(int),
                "comp_iv_pass_prev_strict": {str(r): defaultdict(int) for r in PREVALENCE_GRID},
            }

        for iv in iv_ge6_list:
            c_idxs = [col_to_r3[c] for c in iv.cols]
            # 4th-highest reference MAF in interval (generous upper bound for 2 core + 1 A + 1 B)
            sorted_maf = sorted(iv.p_ref_minor, reverse=True)
            p4 = sorted_maf[3] if len(sorted_maf) >= 4 else sorted_maf[-1]
            # Upper bound per-branch diploid carrier probability if core <= p4 and split equally:
            pi_b_ref = 0.5 * p4
            r_ref = 1.0 - (1.0 - pi_b_ref) ** 2

            # Precompute window callable counts for all 20 grid windows & intervening groups
            w_strict: dict[int, tuple[int, int]] = {}
            w_any: dict[int, tuple[int, int]] = {}
            for w in range(N_GRID_WINDOWS):
                i_arr, s_arr = cohort_win_rows[(sc, coh, w)]
                nf_s, ns_s, _, nf_a, ns_a = _window_callable_counts(c_idxs, iv.blocks, i_arr, s_arr)
                w_strict[w] = (nf_s, ns_s)
                w_any[w] = (nf_a, ns_a)

            iv_grp_strict: dict[tuple[int, ...], tuple[int, int]] = {}
            iv_grp_any: dict[tuple[int, ...], tuple[int, int]] = {}
            for grp, (i_arr, s_arr) in cohort_iv_rows.items():
                if grp[0] != sc or grp[1] != coh:
                    continue
                wgrp = grp[2]
                nf_s, ns_s, _, nf_a, ns_a = _window_callable_counts(c_idxs, iv.blocks, i_arr, s_arr)
                iv_grp_strict[wgrp] = (nf_s, ns_s)
                iv_grp_any[wgrp] = (nf_a, ns_a)

            for dur in DURATIONS_YR:
                rec = by_dur[str(dur)]
                ok_demog_s = False
                ok_demog_a = False
                ok_ref_exp = False
                ok_ref_p50 = False
                ok_ref_p10 = False
                ok_prev_s = {r: False for r in PREVALENCE_GRID}
                ok_prev_a = {r: False for r in PREVALENCE_GRID}

                for spec in dur_specs[dur]:
                    # Required windows: start_win, each intervening_win_group, end_win
                    req_s = [w_strict[spec.start_win], w_strict[spec.end_win]] + [
                        iv_grp_strict[g] for g in spec.intervening_win_groups
                    ]
                    req_a = [w_any[spec.start_win], w_any[spec.end_win]] + [
                        iv_grp_any[g] for g in spec.intervening_win_groups
                    ]
                    min_nf_s = min(x[0] for x in req_s)
                    min_ns_s = min(x[1] for x in req_s)
                    min_nf_a = min(x[0] for x in req_a)
                    min_ns_a = min(x[1] for x in req_a)

                    if min_nf_s >= 16 and min_ns_s >= MIN_BRANCH_SITES:
                        ok_demog_s = True
                        rec["comp_iv_pass_demog_strict"][spec.comparison_id] += 1
                    if min_nf_a >= 16 and min_ns_a >= MIN_BRANCH_SITES:
                        ok_demog_a = True

                    # Ref-MAF ceiling across ALL required windows
                    if min_nf_s >= 16 and min_ns_s >= MIN_BRANCH_SITES:
                        if min_nf_s * r_ref >= MIN_BRANCH_EFF_FAMILIES:
                            ok_ref_exp = True
                        p_joint = 1.0
                        for nf_w, _ in req_s:
                            p1 = binomial_tail_ge_k(nf_w, r_ref, int(MIN_BRANCH_EFF_FAMILIES))
                            p_joint *= (p1 * p1)
                        if p_joint >= 0.50:
                            ok_ref_p50 = True
                        if p_joint >= 0.10:
                            ok_ref_p10 = True

                    for r_val in PREVALENCE_GRID:
                        if min_nf_s >= 16 and min_ns_s >= MIN_BRANCH_SITES and min_nf_s * r_val >= MIN_BRANCH_EFF_FAMILIES:
                            ok_prev_s[r_val] = True
                            rec["comp_iv_pass_prev_strict"][str(r_val)][spec.comparison_id] += 1
                        if min_nf_a >= 16 and min_ns_a >= MIN_BRANCH_SITES and min_nf_a * r_val >= MIN_BRANCH_EFF_FAMILIES:
                            ok_prev_a[r_val] = True

                rec["iv_pass_demog_any_start_strict"] += int(ok_demog_s)
                rec["iv_pass_demog_any_start_anyobs"] += int(ok_demog_a)
                rec["iv_pass_refmaf_exp_strict"] += int(ok_ref_exp)
                rec["iv_pass_refmaf_p50_strict"] += int(ok_ref_p50)
                rec["iv_pass_refmaf_p10_strict"] += int(ok_ref_p10)
                for r_val in PREVALENCE_GRID:
                    rec["iv_pass_prev_exp_strict"][str(r_val)] += int(ok_prev_s[r_val])
                    rec["iv_pass_prev_exp_anyobs"][str(r_val)] += int(ok_prev_a[r_val])

        # Convert defaultdicts to plain dicts for JSON/IPC
        for dur in DURATIONS_YR:
            rec = by_dur[str(dur)]
            rec["comp_iv_pass_demog_strict"] = dict(rec["comp_iv_pass_demog_strict"])
            rec["comp_iv_pass_prev_strict"] = {k: dict(v) for k, v in rec["comp_iv_pass_prev_strict"].items()}
        local_cap[key] = by_dur

    # 2b. Scale 1b (Option A: <25% MAF 0.9 cM intervals) and Scale 1c (Option C: 1,000-yr <3% MAF) capacity
    iv_m25_ge6 = [iv for iv in intervals_maf25 if iv.n_rotations_with_min_visible(4, 1) >= 2]
    iv_m25_ge18 = [iv for iv in iv_m25_ge6 if iv.n_markers >= 18]
    iv_m25_ge24 = [iv for iv in iv_m25_ge6 if iv.n_markers >= 24]

    def _window_callable_generic(
        call_mat: np.ndarray,
        col_idxs: list[int],
        blocks: tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]],
        idx_arr: np.ndarray,
        site_arr: np.ndarray,
    ) -> tuple[int, int]:
        if len(idx_arr) == 0 or not col_idxs:
            return 0, 0
        sub = call_mat[np.ix_(idx_arr, col_idxs)]
        tot_obs = sub.sum(axis=1)
        fams_r, sites_r = [], []
        for b in blocks:
            hid_obs = sub[:, list(b)].sum(axis=1)
            ok = ((tot_obs - hid_obs) >= 4) & (hid_obs >= 1)
            fams_r.append(int(ok.sum()))
            sites_r.append(int(len(np.unique(site_arr[ok]))) if ok.any() else 0)
        fams_r.sort()
        sites_r.sort()
        return fams_r[1], sites_r[1]

    scale1b_cap: dict[str, Any] = {}
    for sc, coh in (("WestEurasia", "fit_only"), ("WestEurasia", "heldout_all")):
        key = f"{sc}|{coh}"
        by_dur_1b = {
            str(dur): {
                "n_iv_ge6": len(iv_m25_ge6),
                "n_iv_ge18": len(iv_m25_ge18),
                "n_iv_ge24": len(iv_m25_ge24),
                "iv_pass_demog_any_start": 0,
                "iv_pass_refmaf_exp": 0,
                "iv_pass_prev_exp": {str(r): 0 for r in PREVALENCE_GRID},
            }
            for dur in DURATIONS_YR
        }
        for iv in iv_m25_ge6:
            c_idxs = [col_to_m25[c] for c in iv.cols]
            sorted_maf = sorted(iv.p_ref_minor, reverse=True)
            p4 = sorted_maf[3] if len(sorted_maf) >= 4 else sorted_maf[-1]
            r_ref = 1.0 - (1.0 - 0.5 * p4) ** 2
            w_s = {w: _window_callable_generic(called_m25, c_idxs, iv.blocks, *cohort_win_rows[(sc, coh, w)]) for w in range(N_GRID_WINDOWS)}
            g_s = {
                gk[2]: _window_callable_generic(called_m25, c_idxs, iv.blocks, *pair)
                for gk, pair in cohort_iv_rows.items()
                if gk[0] == sc and gk[1] == coh
            }
            for dur in DURATIONS_YR:
                rec = by_dur_1b[str(dur)]
                ok_d = False
                ok_ref = False
                ok_p = {r: False for r in PREVALENCE_GRID}
                for sp in dur_specs[dur]:
                    reqs = [w_s[sp.start_win], w_s[sp.end_win]] + [g_s[g] for g in sp.intervening_win_groups]
                    min_nf = min(x[0] for x in reqs)
                    min_ns = min(x[1] for x in reqs)
                    if min_nf >= 16 and min_ns >= MIN_BRANCH_SITES:
                        ok_d = True
                        if min_nf * r_ref >= MIN_BRANCH_EFF_FAMILIES:
                            ok_ref = True
                        for rv in PREVALENCE_GRID:
                            if min_nf * rv >= MIN_BRANCH_EFF_FAMILIES:
                                ok_p[rv] = True
                rec["iv_pass_demog_any_start"] += int(ok_d)
                rec["iv_pass_refmaf_exp"] += int(ok_ref)
                for rv in PREVALENCE_GRID:
                    rec["iv_pass_prev_exp"][str(rv)] += int(ok_p[rv])
        scale1b_cap[key] = by_dur_1b

    # Option C (Scale 1c): 1,000-yr endpoint windows on <3% MAF 0.9 cM intervals
    dur_specs_1k: dict[int, list[DurationComparisonSpec]] = ctx["dur_specs_1k"]
    cohort_1k_rows: dict[tuple[str, str, tuple[int, int]], tuple[np.ndarray, np.ndarray]] = ctx["cohort_1k_rows"]
    scale1c_cap: dict[str, Any] = {}
    for sc, coh in (("WestEurasia", "fit_only"), ("WestEurasia", "heldout_all"), ("Global", "heldout_all")):
        key = f"{sc}|{coh}"
        by_dur_1c = {
            str(dur): {
                "n_iv_ge6": len(iv_ge6_list),
                "iv_pass_demog_any_start": 0,
                "iv_pass_refmaf_exp": 0,
                "iv_pass_prev_exp": {str(r): 0 for r in PREVALENCE_GRID},
            }
            for dur in DURATIONS_YR
        }
        for iv in iv_ge6_list:
            c_idxs = [col_to_r3[c] for c in iv.cols]
            sorted_maf = sorted(iv.p_ref_minor, reverse=True)
            p4 = sorted_maf[3] if len(sorted_maf) >= 4 else sorted_maf[-1]
            r_ref = 1.0 - (1.0 - 0.5 * p4) ** 2
            w1k_s = {
                gk[2]: _window_callable_generic(called_r3, c_idxs, iv.blocks, *pair)
                for gk, pair in cohort_1k_rows.items()
                if gk[0] == sc and gk[1] == coh
            }
            g_s = {
                gk[2]: _window_callable_generic(called_r3, c_idxs, iv.blocks, *pair)
                for gk, pair in cohort_iv_rows.items()
                if gk[0] == sc and gk[1] == coh
            }
            for dur in DURATIONS_YR:
                rec = by_dur_1c[str(dur)]
                ok_d = False
                ok_ref = False
                ok_p = {r: False for r in PREVALENCE_GRID}
                for sp in dur_specs_1k[dur]:
                    reqs = [w1k_s[(sp.start_win, sp.start_win + 1)], w1k_s[(sp.end_win, sp.end_win + 1)]] + [
                        g_s[g] for g in sp.intervening_win_groups
                    ]
                    min_nf = min(x[0] for x in reqs)
                    min_ns = min(x[1] for x in reqs)
                    if min_nf >= 16 and min_ns >= MIN_BRANCH_SITES:
                        ok_d = True
                        if min_nf * r_ref >= MIN_BRANCH_EFF_FAMILIES:
                            ok_ref = True
                        for rv in PREVALENCE_GRID:
                            if min_nf * rv >= MIN_BRANCH_EFF_FAMILIES:
                                ok_p[rv] = True
                rec["iv_pass_demog_any_start"] += int(ok_d)
                rec["iv_pass_refmaf_exp"] += int(ok_ref)
                for rv in PREVALENCE_GRID:
                    rec["iv_pass_prev_exp"][str(rv)] += int(ok_p[rv])
        scale1c_cap[key] = by_dur_1c

    # 3. Archived rare clusters census on this chromosome (store metadata only; zero catalog/fit alleles)
    arch_clusters = ctx["clusters_by_chrom"][chrom]
    arch_summary = {
        "total_unmasked": 0,
        "ge4_markers": 0,
        "ge6_markers": 0,
        "ge8_markers": 0,
        "ge10_markers": 0,
    }
    for cl in arch_clusters:
        if in_masked_region(chrom, int(cl.bps[0]), int(cl.bps[-1])):
            continue
        arch_summary["total_unmasked"] += 1
        m = cl.n_markers
        if m >= 4:
            arch_summary["ge4_markers"] += 1
        if m >= 6:
            arch_summary["ge6_markers"] += 1
        if m >= 8:
            arch_summary["ge8_markers"] += 1
        if m >= 10:
            arch_summary["ge10_markers"] += 1

    # 4. Scale 2 (Longer linked <= 2.5 cM via short_ld windows & local_combinations) callability census
    sld_windows = ctx["sld_by_chrom"][chrom]
    sld_unmasked = [w for w in sld_windows if not in_masked_region(chrom, w["start_bp"], w["end_bp"])]
    # Build <= 2.5 cM multi-window spans: for each short_ld window as left anchor, take all
    # unmasked short_ld windows on same region_side within 2.5 cM total span that have >= 3 windows
    # (so 1 window can serve as rotatable hidden block while >= 2 remain visible for core + flanks).
    sld_call_by_win: list[np.ndarray] = []
    for w in sld_unmasked:
        cols = np.array(w["cols"], dtype=np.int64)
        # Binary callability ONLY (>= 1 single_draws marker called in window; never reads allele state)
        sld_call_by_win.append((single_draws(unpack_dosage(packed, all_panel_rows, cols)) >= 0).any(axis=1))

    spans_25cm: list[list[int]] = []
    for i, w_start in enumerate(sld_unmasked):
        grp = [i]
        for j in range(i + 1, len(sld_unmasked)):
            w_end = sld_unmasked[j]
            if w_end["side"] != w_start["side"]:
                break
            if w_end["end_cm"] - w_start["start_cm"] <= LONGER_MAX_SPAN_CM + 1e-9:
                grp.append(j)
            else:
                break
        if len(grp) >= 3:
            spans_25cm.append(grp)

    # Evaluate WestEurasia fit_only & heldout_all callability for Scale 2 spans (require >= 2 of 3 blocks called)
    scale2_cap: dict[str, dict[str, Any]] = {}
    for sc, coh in (("WestEurasia", "fit_only"), ("WestEurasia", "heldout_all"), ("Global", "fit_only")):
        key = f"{sc}|{coh}"
        by_dur_s2 = {
            str(dur): {
                "n_spans_ge3win": len(spans_25cm),
                "span_pass_demog_any_start": 0,
                "span_pass_prev_exp": {str(r): 0 for r in PREVALENCE_GRID},
            }
            for dur in DURATIONS_YR
        }
        for grp in spans_25cm:
            # Partition windows in span into 3 contiguous blocks
            q, rem = divmod(len(grp), 3)
            bs = [q + (1 if b < rem else 0) for b in range(3)]
            w_blocks = [grp[0:bs[0]], grp[bs[0]:bs[0]+bs[1]], grp[bs[0]+bs[1]:]]
            # Block callable matrix (N_all, 3): True if >= 1 window in block has >= 1 called marker
            b_cal = np.column_stack([
                np.logical_or.reduce([sld_call_by_win[wi] for wi in blk]) for blk in w_blocks
            ])

            def _s2_counts(i_arr: np.ndarray, s_arr: np.ndarray) -> tuple[int, int]:
                if len(i_arr) == 0:
                    return 0, 0
                sub = b_cal[i_arr]
                # Rotations: hide b, need both other blocks callable + hidden callable -> all 3 callable!
                # Wait: with 3 blocks, >= 2 rotations needing >= 1 visible block + hidden block means >= 2 blocks called,
                # or requiring core+flanks visible (2 blocks) + hidden (1 block) -> all 3 blocks called.
                # Let's check exact rotation rule: visible = both non-hidden blocks called, hidden = hidden block called -> all 3!
                ok = sub.all(axis=1)
                return int(ok.sum()), (int(len(np.unique(s_arr[ok]))) if ok.any() else 0)

            w_cnt = {w: _s2_counts(*cohort_win_rows[(sc, coh, w)]) for w in range(N_GRID_WINDOWS)}
            g_cnt = {
                grp_k[2]: _s2_counts(*pair)
                for grp_k, pair in cohort_iv_rows.items()
                if grp_k[0] == sc and grp_k[1] == coh
            }
            for dur in DURATIONS_YR:
                rec = by_dur_s2[str(dur)]
                ok_d = False
                ok_r = {r: False for r in PREVALENCE_GRID}
                for spec in dur_specs[dur]:
                    reqs = [w_cnt[spec.start_win], w_cnt[spec.end_win]] + [g_cnt[g] for g in spec.intervening_win_groups]
                    min_nf = min(x[0] for x in reqs)
                    min_ns = min(x[1] for x in reqs)
                    if min_nf >= 16 and min_ns >= MIN_BRANCH_SITES:
                        ok_d = True
                        for r_val in PREVALENCE_GRID:
                            if min_nf * r_val >= MIN_BRANCH_EFF_FAMILIES:
                                ok_r[r_val] = True
                rec["span_pass_demog_any_start"] += int(ok_d)
                for r_val in PREVALENCE_GRID:
                    rec["span_pass_prev_exp"][str(r_val)] += int(ok_r[r_val])
        scale2_cap[key] = by_dur_s2

    # 5. Scale 3 chromosome-level callability vector (True if >= 1 unmasked short_ld or rare3 marker called)
    if sld_call_by_win:
        chrom_called_sld = np.logical_or.reduce(sld_call_by_win)
    else:
        chrom_called_sld = np.zeros(len(all_panel_rows), dtype=bool)
    chrom_called_r3 = called_r3.any(axis=1) if called_r3.shape[1] > 0 else np.zeros(len(all_panel_rows), dtype=bool)
    chrom_called_any = chrom_called_sld | chrom_called_r3

    # Mean rare3 call rate per window on WestEurasia fit_only & catalog
    we_fit_r3_cr: dict[str, float] = {}
    for w in range(N_GRID_WINDOWS):
        i_arr, _ = cohort_win_rows[("WestEurasia", "fit_only", w)]
        if len(i_arr) > 0 and called_r3.shape[1] > 0:
            we_fit_r3_cr[grid_window_label(w)] = round(float(called_r3[i_arr].mean()), 4)
        else:
            we_fit_r3_cr[grid_window_label(w)] = 0.0

    return {
        "chrom": chrom,
        "n_tv_all": int(len(axis[1])),
        "n_elig_all_tv": n_elig_all,
        "n_elig_rare5": n_elig_rare5,
        "n_elig_rare3": len(rare3_cols),
        "n_elig_maf25": len(maf25_cols),
        "n_intervals_total": len(intervals),
        "iv_marker_hist": dict(iv_marker_hist),
        "iv_ge6_by_grid": iv_ge6_by_grid,
        "local_cap": local_cap,
        "scale1b_cap": scale1b_cap,
        "scale1c_cap": scale1c_cap,
        "arch_summary": arch_summary,
        "n_sld_unmasked": len(sld_unmasked),
        "n_lc_unmasked": int(ctx["lc_unmasked_by_chrom"][chrom]),
        "n_spans_25cm_ge3win": len(spans_25cm),
        "scale2_cap": scale2_cap,
        "chrom_called_any": chrom_called_any,
        "we_fit_r3_cr": we_fit_r3_cr,
    }


def run_blind_census(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
    *,
    biographies_json: Path | None = None,
    hierarchical_json: Path | None = None,
    workers: int = 8,
) -> dict[str, Any]:
    """Execute Stage 1 strictly hidden-allele-blind coverage and capacity census."""
    t0 = time.perf_counter()
    data, meta, digests = load_branch_inputs(
        store_dir, panel_dir, release_dir,
        biographies_json=biographies_json,
        hierarchical_json=hierarchical_json,
    )
    folds: FoldAssignment = meta.folds
    row_to_idx: dict[int, int] = meta.row_to_idx
    all_panel_rows: np.ndarray = meta.panel_rows
    region_by_row: dict[int, int] = meta.region_by_row
    assay_by_row: dict[int, int] = meta.assay_by_row
    window_by_row: dict[int, int] = meta.window_by_row
    dating_by_row: dict[int, DatingDistribution] = meta.dating_by_row
    site_by_row: dict[int, int] = meta.site_by_row

    # Load biographies.json metadata ONLY to identify the descriptive strata (73 K=2 clusters & 1,092 persistent)
    k2_cluster_ids: set[str] = set()
    rep_persistent_ids: set[str] = set()
    if biographies_json is not None and biographies_json.exists():
        bio = json.loads(biographies_json.read_text(encoding="utf-8"))
        # Check archived K=2 clusters & replicated deep_persistent if listed; otherwise derive K=2 count from biographies
        # Note: biographies.json records top examples + archetype counts, not all 3,131 cluster IDs;
        # we check keys cleanly without assuming schema.
        b2 = bio.get("module_b2_trajectories") or bio.get("b2") or {}
        we_arch = b2.get("archetypes_WestEurasia") or {}
        dp = we_arch.get("deep_persistent") or {}
        for ex in dp.get("top_replicated_examples", []):
            cid = ex.get("cluster_id")
            if cid:
                rep_persistent_ids.add(str(cid))

    # Build cohort membership row lists (indices into all_panel_rows)
    fit_rep_prows = [int(r[0]) for r in meta.fit_reps]
    held_rep_prows = [int(r[0]) for r in meta.held_reps]
    cat_prows = [int(r[0]) for r in meta.cat_all]
    ref_prows = np.array([int(r[0]) for r in meta.ref_all], dtype=np.int64)

    def _cohort_prows(scope: str, cohort: str) -> list[int]:
        reg_ok = {0} if scope == "WestEurasia" else {0, 1, 2, 3, 4}
        if cohort == "fit_only":
            base = fit_rep_prows
        elif cohort == "fit_only_clear":
            base = [p for p in fit_rep_prows if not dating_by_row[p].is_boundary_uncertain]
        elif cohort == "heldout_all":
            base = held_rep_prows
        elif cohort == "heldout_all_clear":
            base = [p for p in held_rep_prows if not dating_by_row[p].is_boundary_uncertain]
        elif cohort == "catalog":
            base = cat_prows
        elif cohort == "catalog_clear":
            base = [p for p in cat_prows if not dating_by_row[p].is_boundary_uncertain]
        else:
            raise ValueError(cohort)
        return [p for p in base if region_by_row[p] in reg_ok]

    dur_specs = enumerate_duration_comparisons(DURATIONS_YR)
    dur_specs_1k = enumerate_1000yr_comparisons(DURATIONS_YR)

    # Precompute window & intervening-block (idx_arr, site_arr) lookups
    cohort_win_rows: dict[tuple[str, str, int], tuple[np.ndarray, np.ndarray]] = {}
    cohort_1k_rows: dict[tuple[str, str, tuple[int, int]], tuple[np.ndarray, np.ndarray]] = {}
    cohort_iv_rows: dict[tuple[str, str, tuple[int, ...]], tuple[np.ndarray, np.ndarray]] = {}
    unique_iv_groups: set[tuple[int, ...]] = set()
    for ds in (dur_specs, dur_specs_1k):
        for dur, specs in ds.items():
            for sp in specs:
                for g in sp.intervening_win_groups:
                    unique_iv_groups.add(g)

    for sc in ("WestEurasia", "Global"):
        for coh in ("fit_only", "fit_only_clear", "heldout_all", "heldout_all_clear", "catalog", "catalog_clear"):
            prows = _cohort_prows(sc, coh)
            by_w: dict[int, list[int]] = defaultdict(list)
            for p in prows:
                by_w[window_by_row[p]].append(p)
            for w in range(N_GRID_WINDOWS):
                ps = by_w.get(w, [])
                cohort_win_rows[(sc, coh, w)] = (
                    np.array([row_to_idx[p] for p in ps], dtype=np.int64),
                    np.array([site_by_row[p] for p in ps], dtype=np.int64),
                )
            for w in range(N_GRID_WINDOWS - 1):
                ps = by_w.get(w, []) + by_w.get(w + 1, [])
                cohort_1k_rows[(sc, coh, (w, w + 1))] = (
                    np.array([row_to_idx[p] for p in ps], dtype=np.int64),
                    np.array([site_by_row[p] for p in ps], dtype=np.int64),
                )
            for g in sorted(unique_iv_groups):
                ps = [p for w in g for p in by_w.get(w, [])]
                cohort_iv_rows[(sc, coh, g)] = (
                    np.array([row_to_idx[p] for p in ps], dtype=np.int64),
                    np.array([site_by_row[p] for p in ps], dtype=np.int64),
                )

    # 1. Window-by-window demographic & fold balance census (100% metadata)
    window_census: dict[str, list[dict[str, Any]]] = {}
    for sc in ("WestEurasia", "Global"):
        reg_ok = {0} if sc == "WestEurasia" else {0, 1, 2, 3, 4}
        rows_out: list[dict[str, Any]] = []
        for w in range(-1, N_GRID_WINDOWS):
            def _stats(plist: list[int]) -> dict[str, Any]:
                sub = [p for p in plist if region_by_row[p] in reg_ok and window_by_row[p] == w]
                clr = [p for p in sub if not dating_by_row[p].is_boundary_uncertain]
                return {
                    "families": len(sub),
                    "sites": len({site_by_row[p] for p in sub}),
                    "clear_families": len(clr),
                    "clear_sites": len({site_by_row[p] for p in clr}),
                }

            # Per-fold discovery & calibration counts in this window
            f_disc = [
                sum(1 for p in folds.fold_catalog_discovery_rows[f] if region_by_row[p] in reg_ok and window_by_row[p] == w)
                for f in range(folds.n_folds)
            ]
            f_cal = [
                sum(1 for p in folds.fold_catalog_calibration_rows[f] if region_by_row[p] in reg_ok and window_by_row[p] == w)
                for f in range(folds.n_folds)
            ]
            fit_sub = [p for p in fit_rep_prows if region_by_row[p] in reg_ok and window_by_row[p] == w]
            assay_cnt = Counter(assay_by_row[p] for p in fit_sub)
            rows_out.append({
                "window_idx": w,
                "label": grid_window_label(w),
                "fit_only": _stats(fit_rep_prows),
                "heldout_all": _stats(held_rep_prows),
                "catalog": _stats(cat_prows),
                "fold_catalog_discovery_mean": round(float(np.mean(f_disc)), 1),
                "fold_catalog_discovery_min": int(min(f_disc)),
                "fold_catalog_calibration_mean": round(float(np.mean(f_cal)), 1),
                "fold_catalog_calibration_min": int(min(f_cal)),
                "fit_assay_counts": {
                    "1240k": assay_cnt.get(0, 0),
                    "Shotgun": assay_cnt.get(1, 0),
                    "Twist": assay_cnt.get(2, 0),
                    "Other": assay_cnt.get(3, 0),
                },
            })
        window_census[sc] = rows_out

    # Fold balance & leakage summary
    fold_summary = []
    for f in range(folds.n_folds):
        f_fit = [r for r in meta.fit_reps if folds.test_family_to_fold[str(r[8])] == f]
        f_we = [r for r in f_fit if region_by_row[int(r[0])] == 0]
        disc = folds.fold_catalog_discovery_rows[f]
        cal = folds.fold_catalog_calibration_rows[f]
        excl = folds.fold_catalog_excluded_rows[f]
        fold_summary.append({
            "fold": f,
            "test_fit_families_global": len(f_fit),
            "test_fit_families_we": len(f_we),
            "test_excluded_sites": len(folds.fold_excluded_sites[f]),
            "catalog_excluded": len(excl),
            "catalog_discovery": len(disc),
            "catalog_calibration": len(cal),
            "catalog_disc_to_cal_ratio": round(len(disc) / max(len(cal), 1), 4),
            "catalog_discovery_we": sum(1 for p in disc if region_by_row[p] == 0),
            "catalog_calibration_we": sum(1 for p in cal if region_by_row[p] == 0),
        })

    # Demographic-only comparison ceiling across durations (pure metadata — upper bound even at 100% call rate!)
    demographic_duration_summary: dict[str, Any] = {}
    for sc in ("WestEurasia", "Global"):
        for coh in ("fit_only", "fit_only_clear", "heldout_all"):
            key = f"{sc}|{coh}"
            by_dur: dict[str, Any] = {}
            for dur in DURATIONS_YR:
                comp_rows = []
                n_demog_ok = 0
                n_prev_ok = {str(r): 0 for r in PREVALENCE_GRID}
                for sp in dur_specs[dur]:
                    sw_n, sw_s = len(cohort_win_rows[(sc, coh, sp.start_win)][0]), len(set(cohort_win_rows[(sc, coh, sp.start_win)][1].tolist()))
                    ew_n, ew_s = len(cohort_win_rows[(sc, coh, sp.end_win)][0]), len(set(cohort_win_rows[(sc, coh, sp.end_win)][1].tolist()))
                    ivs = []
                    for blk_bounds, grp in zip(sp.intervening_blocks, sp.intervening_win_groups):
                        arr_i, arr_s = cohort_iv_rows[(sc, coh, grp)]
                        ivs.append({"bounds": list(blk_bounds), "families": int(len(arr_i)), "sites": int(len(set(arr_s.tolist())))})
                    all_fams = [sw_n, ew_n] + [x["families"] for x in ivs]
                    all_sites = [sw_s, ew_s] + [x["sites"] for x in ivs]
                    min_f = min(all_fams)
                    min_s = min(all_sites)
                    # Also check minimum catalog discovery/calibration in start window across folds
                    reg_ok = {0} if sc == "WestEurasia" else {0, 1, 2, 3, 4}
                    cat_disc_min = min(
                        sum(1 for p in folds.fold_catalog_discovery_rows[f] if region_by_row[p] in reg_ok and window_by_row[p] == sp.start_win)
                        for f in range(folds.n_folds)
                    )
                    cat_cal_min = min(
                        sum(1 for p in folds.fold_catalog_calibration_rows[f] if region_by_row[p] in reg_ok and window_by_row[p] == sp.start_win)
                        for f in range(folds.n_folds)
                    )
                    demog_ok = (min_f >= 16) and (min_s >= MIN_BRANCH_SITES)
                    n_demog_ok += int(demog_ok)
                    prev_flags = {}
                    for r_val in PREVALENCE_GRID:
                        ok_r = demog_ok and (min_f * r_val >= MIN_BRANCH_EFF_FAMILIES)
                        prev_flags[str(r_val)] = ok_r
                        n_prev_ok[str(r_val)] += int(ok_r)
                    comp_rows.append({
                        "comparison_id": sp.comparison_id,
                        "start": list(sp.start_bounds),
                        "end": list(sp.end_bounds),
                        "start_fams": sw_n,
                        "start_sites": sw_s,
                        "end_fams": ew_n,
                        "end_sites": ew_s,
                        "intervening": ivs,
                        "min_req_fams": min_f,
                        "min_req_sites": min_s,
                        "start_fold_cat_disc_min": cat_disc_min,
                        "start_fold_cat_cal_min": cat_cal_min,
                        "demographic_hard_ok": demog_ok,
                        "max_branch_prevalence_needed": round(MIN_BRANCH_EFF_FAMILIES / min_f, 4) if min_f > 0 else None,
                    })
                by_dur[str(dur)] = {
                    "n_grid_pairs": len(dur_specs[dur]),
                    "n_demographic_hard_ok": n_demog_ok,
                    "n_expected_ok_by_branch_prevalence": n_prev_ok,
                    "max_bottleneck_families": max((x["min_req_fams"] for x in comp_rows), default=0),
                    "best_pair": max(comp_rows, key=lambda x: (x["min_req_fams"], x["min_req_sites"])) if comp_rows else None,
                    "pairs": comp_rows,
                }
            demographic_duration_summary[key] = by_dur

    patterns = index_patterns(data.store)
    sld_by_chrom = mapped_windows(patterns, data.positions, data.regions)

    global _CENSUS_CTX
    _CENSUS_CTX = {
        "packed": data.packed,
        "ref_rows": ref_prows,
        "all_panel_rows": all_panel_rows,
        "tv_map": data.tv,
        "positions": data.positions,
        "regions": data.regions,
        "cohort_win_rows": cohort_win_rows,
        "cohort_1k_rows": cohort_1k_rows,
        "cohort_iv_rows": cohort_iv_rows,
        "dur_specs": dur_specs,
        "dur_specs_1k": dur_specs_1k,
        "clusters_by_chrom": patterns.clusters,
        "k2_cluster_ids": k2_cluster_ids,
        "replicated_persistent_cluster_ids": rep_persistent_ids,
        "sld_by_chrom": sld_by_chrom,
        "lc_unmasked_by_chrom": {c: len(items) for c, items in patterns.combinations.items()},
    }

    if workers > 1:
        ctx_mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=min(workers, len(CHROMS)), mp_context=ctx_mp) as ex:
            chrom_results = list(ex.map(_census_chrom_worker, CHROMS))
    else:
        chrom_results = [_census_chrom_worker(c) for c in CHROMS]
    _CENSUS_CTX = None

    # Aggregate across all 22 autosomes
    totals = {
        "n_tv_all": sum(r["n_tv_all"] for r in chrom_results),
        "n_elig_all_tv": sum(r["n_elig_all_tv"] for r in chrom_results),
        "n_elig_rare5": sum(r["n_elig_rare5"] for r in chrom_results),
        "n_elig_rare3": sum(r["n_elig_rare3"] for r in chrom_results),
        "n_elig_maf25": sum(r["n_elig_maf25"] for r in chrom_results),
        "n_intervals_0p9cm_total": sum(r["n_intervals_total"] for r in chrom_results),
        "n_intervals_0p9cm_ge6_grid0": sum(r["iv_ge6_by_grid"][0] for r in chrom_results),
        "n_intervals_0p9cm_ge6_grid1": sum(r["iv_ge6_by_grid"][1] for r in chrom_results),
        "n_intervals_0p9cm_ge6_total": sum(sum(r["iv_ge6_by_grid"]) for r in chrom_results),
        "n_sld_unmasked": sum(r["n_sld_unmasked"] for r in chrom_results),
        "n_lc_total": sum(r["n_lc_unmasked"] for r in chrom_results),
        "n_spans_25cm_ge3win": sum(r["n_spans_25cm_ge3win"] for r in chrom_results),
    }
    iv_hist_tot: Counter[str] = Counter()
    arch_tot: Counter[str] = Counter()
    for r in chrom_results:
        iv_hist_tot.update(r["iv_marker_hist"])
        arch_tot.update(r["arch_summary"])

    # Aggregate Scale 1 local capacity
    scale1_agg: dict[str, Any] = {}
    for sc, coh in (
        ("WestEurasia", "fit_only"),
        ("WestEurasia", "fit_only_clear"),
        ("WestEurasia", "heldout_all"),
        ("Global", "fit_only"),
        ("Global", "heldout_all"),
    ):
        key = f"{sc}|{coh}"
        by_dur_out: dict[str, Any] = {}
        for dur in DURATIONS_YR:
            dk = str(dur)
            comp_demog: Counter[str] = Counter()
            comp_prev: dict[str, Counter[str]] = {str(rv): Counter() for rv in PREVALENCE_GRID}
            for r in chrom_results:
                cd = r["local_cap"][key][dk]
                comp_demog.update(cd["comp_iv_pass_demog_strict"])
                for rv_s, d_map in cd["comp_iv_pass_prev_strict"].items():
                    comp_prev[rv_s].update(d_map)
            by_dur_out[dk] = {
                "n_iv_ge6_total": sum(r["local_cap"][key][dk]["n_iv_ge6"] for r in chrom_results),
                "iv_pass_demog_any_start_strict": sum(r["local_cap"][key][dk]["iv_pass_demog_any_start_strict"] for r in chrom_results),
                "iv_pass_demog_any_start_anyobs": sum(r["local_cap"][key][dk]["iv_pass_demog_any_start_anyobs"] for r in chrom_results),
                "iv_pass_refmaf_exp_strict": sum(r["local_cap"][key][dk]["iv_pass_refmaf_exp_strict"] for r in chrom_results),
                "iv_pass_refmaf_p50_strict": sum(r["local_cap"][key][dk]["iv_pass_refmaf_p50_strict"] for r in chrom_results),
                "iv_pass_refmaf_p10_strict": sum(r["local_cap"][key][dk]["iv_pass_refmaf_p10_strict"] for r in chrom_results),
                "iv_pass_prev_exp_strict": {
                    str(rv): sum(r["local_cap"][key][dk]["iv_pass_prev_exp_strict"][str(rv)] for r in chrom_results)
                    for rv in PREVALENCE_GRID
                },
                "iv_pass_prev_exp_anyobs": {
                    str(rv): sum(r["local_cap"][key][dk]["iv_pass_prev_exp_anyobs"][str(rv)] for r in chrom_results)
                    for rv in PREVALENCE_GRID
                },
                "per_comparison_iv_demog_strict": dict(sorted(comp_demog.items())),
                "per_comparison_iv_prev_0p10_strict": dict(sorted(comp_prev["0.1"].items())),
                "per_comparison_iv_prev_0p20_strict": dict(sorted(comp_prev["0.2"].items())),
            }
        scale1_agg[key] = by_dur_out

    # Aggregate Scale 1b (Option A: <25% MAF 0.9 cM) and Scale 1c (Option C: 1000-yr <3% MAF)
    scale1b_agg: dict[str, Any] = {}
    for key in ("WestEurasia|fit_only", "WestEurasia|heldout_all"):
        scale1b_agg[key] = {
            str(dur): {
                "n_iv_ge6": sum(r["scale1b_cap"][key][str(dur)]["n_iv_ge6"] for r in chrom_results),
                "n_iv_ge18": sum(r["scale1b_cap"][key][str(dur)]["n_iv_ge18"] for r in chrom_results),
                "n_iv_ge24": sum(r["scale1b_cap"][key][str(dur)]["n_iv_ge24"] for r in chrom_results),
                "iv_pass_demog_any_start": sum(r["scale1b_cap"][key][str(dur)]["iv_pass_demog_any_start"] for r in chrom_results),
                "iv_pass_refmaf_exp": sum(r["scale1b_cap"][key][str(dur)]["iv_pass_refmaf_exp"] for r in chrom_results),
                "iv_pass_prev_exp": {
                    str(rv): sum(r["scale1b_cap"][key][str(dur)]["iv_pass_prev_exp"][str(rv)] for r in chrom_results)
                    for rv in PREVALENCE_GRID
                },
            }
            for dur in DURATIONS_YR
        }
    scale1c_agg: dict[str, Any] = {}
    for key in ("WestEurasia|fit_only", "WestEurasia|heldout_all", "Global|heldout_all"):
        scale1c_agg[key] = {
            str(dur): {
                "n_iv_ge6": sum(r["scale1c_cap"][key][str(dur)]["n_iv_ge6"] for r in chrom_results),
                "iv_pass_demog_any_start": sum(r["scale1c_cap"][key][str(dur)]["iv_pass_demog_any_start"] for r in chrom_results),
                "iv_pass_refmaf_exp": sum(r["scale1c_cap"][key][str(dur)]["iv_pass_refmaf_exp"] for r in chrom_results),
                "iv_pass_prev_exp": {
                    str(rv): sum(r["scale1c_cap"][key][str(dur)]["iv_pass_prev_exp"][str(rv)] for r in chrom_results)
                    for rv in PREVALENCE_GRID
                },
            }
            for dur in DURATIONS_YR
        }

    # Aggregate Scale 2 longer linked <= 2.5 cM capacity
    scale2_agg: dict[str, Any] = {}
    for key in ("WestEurasia|fit_only", "WestEurasia|heldout_all", "Global|fit_only"):
        by_dur_out = {}
        for dur in DURATIONS_YR:
            dk = str(dur)
            by_dur_out[dk] = {
                "n_spans_ge3win_total": sum(r["scale2_cap"][key][dk]["n_spans_ge3win"] for r in chrom_results),
                "span_pass_demog_any_start": sum(r["scale2_cap"][key][dk]["span_pass_demog_any_start"] for r in chrom_results),
                "span_pass_prev_exp": {
                    str(rv): sum(r["scale2_cap"][key][dk]["span_pass_prev_exp"][str(rv)] for r in chrom_results)
                    for rv in PREVALENCE_GRID
                },
            }
        scale2_agg[key] = by_dur_out

    # Aggregate Scale 3 cross-chromosome callability (individual callable across >= 5 chromosomes)
    chrom_call_mat = np.column_stack([r["chrom_called_any"] for r in chrom_results])  # (N_all, 22)
    n_chroms_called = chrom_call_mat.sum(axis=1)
    scale3_summary: dict[str, Any] = {
        "n_people_all_22_chroms_callable": int((n_chroms_called == 22).sum()),
        "n_people_ge18_chroms_callable": int((n_chroms_called >= 18).sum()),
        "n_people_ge5_chroms_callable": int((n_chroms_called >= 5).sum()),
        "min_chroms_callable": int(n_chroms_called.min()),
        "median_chroms_callable": float(np.median(n_chroms_called)),
        "pool_r_unmasked_patterns": int(arch_tot["total_unmasked"] + totals["n_lc_total"]),
        "pool_m_sld_windows_unmasked": int(totals["n_sld_unmasked"]),
    }

    # Mean rare3 call rate per window in WestEurasia fit_only across autosomes
    we_fit_mean_r3_cr = {
        grid_window_label(w): round(
            float(np.mean([r["we_fit_r3_cr"][grid_window_label(w)] for r in chrom_results])), 4
        )
        for w in range(N_GRID_WINDOWS)
    }

    elapsed = time.perf_counter() - t0
    peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0

    return {
        "schema": "autosomal_branches_census_v1",
        "hidden_alleles_examined": False,
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": __version__,
            "toolkit": data.versions,
        },
        "input_digests": digests,
        "partition_census": data.census,
        "dating_parse_sources": meta.parse_sources,
        "fold_assignment_digest": folds.assignment_digest,
        "fold_summary": fold_summary,
        "marker_and_interval_totals": totals,
        "interval_0p9cm_marker_hist": dict(sorted(iv_hist_tot.items())),
        "archived_rare_clusters": dict(sorted(arch_tot.items())),
        "we_fit_mean_rare3_call_rate_by_window": we_fit_mean_r3_cr,
        "window_demographics": window_census,
        "demographic_duration_ceilings": demographic_duration_summary,
        "scale1_local_0p9cm_capacity": scale1_agg,
        "scale1b_optA_maf25_capacity": scale1b_agg,
        "scale1c_optC_1000yr_rare3_capacity": scale1c_agg,
        "scale2_longer_2p5cm_capacity": scale2_agg,
        "scale3_cross_chrom_summary": scale3_summary,
        "diagnostics": {
            "elapsed_sec": round(elapsed, 2),
            "peak_rss_mib": round(peak_mib, 1),
        },
    }


def _pilot_task_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Run one synthetic development simulation batch for timing & power calibration."""
    t0 = time.perf_counter()
    scenario: str = task["scenario"]
    seeds: list[int] = task["seeds"]
    sim_kwargs: dict[str, Any] = task["sim_kwargs"]
    n_boot: int = task["n_boot"]
    eval_kwargs: dict[str, Any] = task.get("eval_kwargs", {})

    n_prescreen_hit = 0
    n_nom = 0
    n_adequate = 0
    n_all_pos = 0
    n_boot_pos = 0
    n_full_pass = 0
    weaker_gains: list[float] = []

    for sd in seeds:
        sim = simulate_synthetic_interval(scenario, seed=sd, **sim_kwargs)
        # Check quick prescreen pass rate on fold 0 rot 0
        hid0 = sim["blocks"][0]
        vis0 = tuple(i for i in range(len(sim["cols"])) if i not in hid0)
        if prescreen_visible_components(sim["draws_all"][np.ix_(sim["fold_disc_start"][0], vis0)]):
            n_prescreen_hit += 1
        res = evaluate_interval_comparison(
            sim["draws_all"], sim["cols"], sim["cms"], sim["p_ref_minor"],
            sim["blocks"], sim["cov_all"], sim["site_ids_all"],
            sim["fold_disc_start"], sim["fold_cal_start"],
            sim["fold_nt_by_win"], sim["fold_test_by_win"],
            sim["win_elapsed_yr"],
            n_boot=n_boot,
            seed_prefix=f"pilot|{task['tag']}|{sd}",
            **eval_kwargs,
        )
        if res["status"] in ("scored", "underpowered_branches"):
            n_nom += 1
        if res.get("all_adequate"):
            n_adequate += 1
        if res.get("all_windows_positive"):
            n_all_pos += 1
        if res.get("boot_positive"):
            n_boot_pos += 1
        if res.get("all_windows_positive") and res.get("boot_positive"):
            n_full_pass += 1
        wg = res.get("weaker_gain_last", float("-inf"))
        if math.isfinite(wg):
            weaker_gains.append(float(wg))

    elapsed = time.perf_counter() - t0
    return {
        "tag": task["tag"],
        "scenario": scenario,
        "n_trials": len(seeds),
        "n_prescreen_hit": n_prescreen_hit,
        "n_nominated": n_nom,
        "n_adequate": n_adequate,
        "n_all_windows_positive": n_all_pos,
        "n_boot_positive": n_boot_pos,
        "n_full_pass": n_full_pass,
        "max_weaker_gain": round(max(weaker_gains), 6) if weaker_gains else None,
        "med_weaker_gain": round(float(np.median(weaker_gains)), 6) if weaker_gains else None,
        "elapsed_sec": round(elapsed, 4),
        "ms_per_interval": round(1000.0 * elapsed / max(len(seeds), 1), 2),
    }


def run_synthetic_pilot(*, workers: int = 16, n_trials: int = 40, seed_offset: int = 10000) -> dict[str, Any]:
    """Run a < 30 s synthetic development pilot covering positive strata & all 6 null scenarios."""
    t0 = time.perf_counter()
    # Empirical window geometries from verified blind census (work/branches-census.json):
    g_500_fit_d1000 = dict(
        n_test_by_win={"start": 86, "iv_0": 535, "end": 162},
        n_disc_start=310, n_cal_start=162,
        n_nt_by_win={"start": 472, "iv_0": 1500, "end": 700},
        n_sites_by_win={"start": 33, "iv_0": 94, "end": 35},
        call_rate_by_win={"start": 0.48, "iv_0": 0.48, "end": 0.37},
        elapsed_by_win={"start": 0.0, "iv_0": 750.0, "end": 1500.0},
    )
    g_500_fit_d4000 = dict(
        n_test_by_win={"start": 79, "iv_0": 59, "iv_1": 43, "iv_2": 150, "iv_3": 83, "end": 56},
        n_disc_start=138, n_cal_start=63,
        n_nt_by_win={"start": 201, "iv_0": 160, "iv_1": 160, "iv_2": 380, "iv_3": 360, "end": 350},
        n_sites_by_win={"start": 20, "iv_0": 20, "iv_1": 20, "iv_2": 58, "iv_3": 33, "end": 21},
        call_rate_by_win={"start": 0.59, "iv_0": 0.60, "iv_1": 0.55, "iv_2": 0.53, "iv_3": 0.49, "end": 0.62},
        elapsed_by_win={"start": 0.0, "iv_0": 750.0, "iv_1": 1750.0, "iv_2": 2750.0, "iv_3": 3750.0, "end": 4500.0},
    )
    g_1000_held_d1000 = dict(
        n_test_by_win={"start": 370, "iv_0": 1039, "end": 443},
        n_disc_start=556, n_cal_start=268,
        n_nt_by_win={"start": 824, "iv_0": 1800, "end": 950},
        n_sites_by_win={"start": 160, "iv_0": 280, "end": 110},
        call_rate_by_win={"start": 0.55, "iv_0": 0.48, "end": 0.40},
        elapsed_by_win={"start": 0.0, "iv_0": 1000.0, "end": 2000.0},
    )
    g_1000_fit_d1000 = dict(
        n_test_by_win={"start": 142, "iv_0": 535, "end": 184},
        n_disc_start=556, n_cal_start=268,
        n_nt_by_win={"start": 824, "iv_0": 1800, "end": 950},
        n_sites_by_win={"start": 50, "iv_0": 94, "end": 40},
        call_rate_by_win={"start": 0.55, "iv_0": 0.48, "end": 0.40},
        elapsed_by_win={"start": 0.0, "iv_0": 1000.0, "end": 2000.0},
    )

    specs: list[tuple[str, str, dict[str, Any]]] = [
        # Positive strata across 1a (rare 500yr), 1b (Option A intermediate 500yr), 1c (Option C 1000yr)
        ("POS_1a_rare_pi015_M18", "POS_PERSISTENT", {**g_500_fit_d1000, "pi_a": 0.015, "pi_b": 0.015, "bg_maf": 0.005, "m_markers": 18}),
        ("POS_1b_optA_pi08_M21", "POS_PERSISTENT", {**g_500_fit_d1000, "pi_a": 0.08, "pi_b": 0.08, "bg_maf": 0.02, "m_markers": 21}),
        ("POS_1b_optA_pi12_M21", "POS_PERSISTENT", {**g_500_fit_d1000, "pi_a": 0.12, "pi_b": 0.12, "bg_maf": 0.02, "m_markers": 21}),
        ("POS_1b_optA_pi15_M21", "POS_PERSISTENT", {**g_500_fit_d1000, "pi_a": 0.15, "pi_b": 0.15, "bg_maf": 0.02, "m_markers": 21}),
        ("POS_1b_optA_pi15_M27", "POS_PERSISTENT", {**g_500_fit_d1000, "pi_a": 0.15, "pi_b": 0.15, "bg_maf": 0.02, "m_markers": 27}),
        ("POS_1b_optA_D4000_pi16_M24", "POS_PERSISTENT", {**g_500_fit_d4000, "pi_a": 0.16, "pi_b": 0.16, "bg_maf": 0.02, "m_markers": 24}),
        ("POS_1c_fit1000_pi04_M21", "POS_PERSISTENT", {**g_1000_fit_d1000, "pi_a": 0.04, "pi_b": 0.04, "bg_maf": 0.005, "m_markers": 21}),
        ("POS_1c_held1000_pi025_M21", "POS_PERSISTENT", {**g_1000_held_d1000, "pi_a": 0.025, "pi_b": 0.025, "bg_maf": 0.005, "m_markers": 21}),
        ("POS_1c_held1000_pi04_M21", "POS_PERSISTENT", {**g_1000_held_d1000, "pi_a": 0.04, "pi_b": 0.04, "bg_maf": 0.005, "m_markers": 21}),
        # Scale 2 (<= 2.5 cM longer linked span, d_cm=2.2) and Scale 3 (cross-chromosome, cross_chrom=True)
        ("POS_scale2_2p5cm_pi15_M24", "POS_PERSISTENT", {**g_500_fit_d1000, "pi_a": 0.15, "pi_b": 0.15, "bg_maf": 0.02, "m_markers": 24, "span_cm": 2.2}),
        ("POS_scale3_xchrom_pi15_M24", "POS_PERSISTENT", {**g_500_fit_d1000, "pi_a": 0.15, "pi_b": 0.15, "bg_maf": 0.02, "m_markers": 24, "span_cm": 50.0}),
        # All 6 null scenarios at Option A high-carrier regime (pi=0.12, M=21 — stress-testing false calls!)
        ("NULL_stable_core", "NULL_STABLE_CORE", {**g_500_fit_d1000, "pi_a": 0.12, "pi_b": 0.12, "bg_maf": 0.02, "m_markers": 21}),
        ("NULL_recomb_exchange", "NULL_RECOMB_EXCHANGE", {**g_500_fit_d1000, "pi_a": 0.12, "pi_b": 0.12, "bg_maf": 0.02, "m_markers": 21}),
        ("NULL_indep_assembly", "NULL_INDEP_ASSEMBLY", {**g_500_fit_d1000, "pi_a": 0.12, "pi_b": 0.12, "bg_maf": 0.02, "m_markers": 21}),
        ("NULL_ancestry_shift", "NULL_ANCESTRY_SHIFT", {**g_500_fit_d1000, "pi_a": 0.12, "pi_b": 0.12, "bg_maf": 0.02, "m_markers": 21}),
        ("NULL_site_assay_turnover", "NULL_SITE_ASSAY_TURNOVER", {**g_500_fit_d1000, "pi_a": 0.12, "pi_b": 0.12, "bg_maf": 0.02, "m_markers": 21}),
        ("NULL_opposite_copy", "NULL_OPPOSITE_COPY", {**g_500_fit_d1000, "pi_a": 0.12, "pi_b": 0.12, "bg_maf": 0.02, "m_markers": 21}),
    ]

    # Shard each spec across chunks of 25 seeds so 24 workers stay fully utilized (still deterministic!)
    chunk_tasks = []
    for idx, (tag, sc, kw) in enumerate(specs):
        base = seed_offset + idx * 10000
        is_xc = "xchrom" in tag
        is_null = sc.startswith("NULL_")
        all_seeds = [base + k for k in range(n_trials)]
        step = max(1, min(25, n_trials))
        for ci in range(0, n_trials, step):
            chunk_tasks.append({
                "spec_idx": idx,
                "tag": tag,
                "scenario": sc,
                "seeds": all_seeds[ci : ci + step],
                "sim_kwargs": kw,
                "n_boot": 200 if not is_null else 100,
                "eval_kwargs": {"cross_chrom": is_xc, "run_late_exchange_diag": False},
            })

    if workers > 1:
        ctx_mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=min(workers, len(chunk_tasks)), mp_context=ctx_mp) as ex:
            chunk_res = list(ex.map(_pilot_task_worker, chunk_tasks))
    else:
        chunk_res = [_pilot_task_worker(t) for t in chunk_tasks]

    # Merge chunks back per spec deterministically
    by_tag: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in chunk_res:
        by_tag[r["tag"]].append(r)

    results = []
    timings_by_tag: dict[str, float] = {}
    for tag, sc, _ in specs:
        parts = by_tag[tag]
        nt = sum(x["n_trials"] for x in parts)
        el = sum(x["elapsed_sec"] for x in parts)
        timings_by_tag[tag] = round(1000.0 * el / max(nt, 1), 2)
        mx_vals = [x["max_weaker_gain"] for x in parts if x["max_weaker_gain"] is not None]
        md_vals = [x["med_weaker_gain"] for x in parts if x["med_weaker_gain"] is not None]
        n_nom_t = sum(x["n_nominated"] for x in parts)
        n_adeq_t = sum(x["n_adequate"] for x in parts)
        n_allp_t = sum(x["n_all_windows_positive"] for x in parts)
        n_bp_t = sum(x["n_boot_positive"] for x in parts)
        n_fp_t = sum(x["n_full_pass"] for x in parts)
        results.append({
            "tag": tag,
            "scenario": sc,
            "n_trials": nt,
            "n_prescreen_hit": sum(x["n_prescreen_hit"] for x in parts),
            "n_nominated": n_nom_t,
            "n_adequate": n_adeq_t,
            "n_all_windows_positive": n_allp_t,
            "n_boot_positive": n_bp_t,
            "n_full_pass": n_fp_t,
            "recovery_rate": round(n_adeq_t / max(nt, 1), 4),
            "meets_80pct_recovery": bool(n_adeq_t / max(nt, 1) >= 0.80),
            "full_pass_rate": round(n_fp_t / max(nt, 1), 4),
            "max_weaker_gain": max(mx_vals) if mx_vals else None,
            "med_weaker_gain_chunks": round(float(np.median(md_vals)), 6) if md_vals else None,
        })

    elapsed = time.perf_counter() - t0
    peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    return {
        "schema": "autosomal_branches_synth_v1",
        "hidden_alleles_examined": False,
        "seed_offset": seed_offset,
        "n_trials_per_spec": n_trials,
        "results": results,
        "diagnostics": {
            "elapsed_sec": round(elapsed, 2),
            "peak_rss_mib": round(peak_mib, 1),
            "workers": workers,
            "ms_per_interval_by_tag": timings_by_tag,
        },
    }


def _null999_chunk_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Run a deterministic chunk of independent complete synthetic null searches."""
    sc = task["scenario"]
    rows = []
    for seed in task["seeds"]:
        res = simulate_complete_null_search(
            sc,
            seed,
            n_loci=task["n_loci"],
            n_bg_loci=task["n_bg_loci"],
            start_window_specs=task["start_window_specs"],
            m_markers=task["m_markers"],
            pi_a=task["pi_a"],
            pi_b=task["pi_b"],
            bg_maf=task["bg_maf"],
            n_boot_if_allpos=task["n_boot_if_allpos"],
        )
        rows.append(res)
    return {"scenario": sc, "rows": rows}


def run_null999_complete_searches(
    *,
    workers: int = 12,
    n_searches: int = 999,
    n_loci_core: int = 40,
    n_loci_recomb: int = 10,
    n_loci_bg: int = 200,
    n_loci_fast: int = 500,
    m_markers: int = 24,
    pi_a: float = 0.15,
    pi_b: float = 0.15,
    bg_maf: float = 0.02,
    seed_offset: int = 9000000,
    observed_stats: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Run `n_searches` (999) independent complete searches per simulated null scenario.

    Follows `AUTOSOMAL_BRANCHES_DESIGN.md` (`Error budget`):
    - Covers all six simulated null histories (`NULL_STABLE_CORE`, `NULL_RECOMB_EXCHANGE`,
      `NULL_INDEP_ASSEMBLY`, `NULL_ANCESTRY_SHIFT`, `NULL_SITE_ASSAY_TURNOVER`,
      `NULL_OPPOSITE_COPY`).
    - Each complete search evaluates `n_loci` scenario-bearing loci plus `n_bg_loci`
      background loci across the full discovery, 3-rotation, 5-fold alignment, early
      calibration, and multi-window transfer pipeline, retaining the maximum statistic
      across all eligible cores, branch choices, and start dates (`-inf` if none qualify).
    - Computes scenario-specific FWER p-values `(1 + #{max >= T_obs}) / (n_searches + 1)`
      and the conservative worst-case FWER `max_s p_s`.
    """
    t0 = time.perf_counter()
    # Two primary WestEurasia fit_only D=1000 start windows matching empirical calendar coverage
    start_specs = (
        {
            "name": "D1000_-500_to_1000",
            "n_disc": 310,
            "n_cal": 162,
            "n_test_by_win": {"start": 86, "iv_0": 535, "end": 162},
            "n_nt_by_win": {"start": 472, "iv_0": 1500, "end": 700},
            "n_sites_by_win": {"start": 33, "iv_0": 94, "end": 35},
            "call_rate_by_win": {"start": 0.50, "iv_0": 0.48, "end": 0.42},
            "elapsed_by_win": {"start": 0.0, "iv_0": 750.0, "end": 1500.0},
        },
        {
            "name": "D1000_-1500_to_0",
            "n_disc": 320,
            "n_cal": 165,
            "n_test_by_win": {"start": 100, "iv_0": 142, "end": 99},
            "n_nt_by_win": {"start": 485, "iv_0": 700, "end": 500},
            "n_sites_by_win": {"start": 30, "iv_0": 50, "end": 32},
            "call_rate_by_win": {"start": 0.48, "iv_0": 0.48, "end": 0.48},
            "elapsed_by_win": {"start": 0.0, "iv_0": 750.0, "end": 1500.0},
        },
    )

    null_scenarios = [sc for sc in SYNTHETIC_SCENARIOS if sc.startswith("NULL_")]
    scenario_cfg = {}
    for sc in null_scenarios:
        if sc in ("NULL_INDEP_ASSEMBLY", "NULL_ANCESTRY_SHIFT"):
            scenario_cfg[sc] = (n_loci_fast, 0)
        elif sc == "NULL_RECOMB_EXCHANGE":
            scenario_cfg[sc] = (n_loci_recomb, n_loci_bg)
        else:
            scenario_cfg[sc] = (n_loci_core, n_loci_bg)

    chunk_tasks: list[dict[str, Any]] = []
    for si, sc in enumerate(null_scenarios):
        nl, nbg = scenario_cfg[sc]
        base = seed_offset + si * 100000
        all_seeds = [base + k for k in range(n_searches)]
        step = max(1, min(15, n_searches))
        for ci in range(0, n_searches, step):
            chunk_tasks.append({
                "scenario": sc,
                "seeds": all_seeds[ci : ci + step],
                "n_loci": nl,
                "n_bg_loci": nbg,
                "start_window_specs": start_specs,
                "m_markers": m_markers,
                "pi_a": pi_a,
                "pi_b": pi_b,
                "bg_maf": bg_maf,
                "n_boot_if_allpos": 200,
            })

    if workers > 1 and len(chunk_tasks) > 1:
        ctx_mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=min(workers, len(chunk_tasks)), mp_context=ctx_mp) as ex:
            chunk_res = list(ex.map(_null999_chunk_worker, chunk_tasks))
    else:
        chunk_res = [_null999_chunk_worker(t) for t in chunk_tasks]

    by_sc: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for cr in chunk_res:
        by_sc[cr["scenario"]].extend(cr["rows"])

    def _summarize_maxima(vals: list[float | None]) -> dict[str, Any]:
        fin = sorted(float(v) for v in vals if v is not None)
        return {
            "n_searches": len(vals),
            "n_finite": len(fin),
            "n_positive": sum(1 for v in fin if v > 0.0),
            "median_finite": round(float(np.median(fin)), 6) if fin else None,
            "q95_all": round(float(np.quantile([v if v is not None else -1e9 for v in vals], 0.95)), 6) if any(v is not None for v in vals) and len(fin) >= max(1, int(0.05 * len(vals))) else None,
            "max_all": round(max(fin), 6) if fin else None,
        }

    scenarios_out: dict[str, Any] = {}
    for sc in null_scenarios:
        rows = sorted(by_sc[sc], key=lambda x: x["search_seed"])
        if len(rows) != n_searches:
            raise RuntimeError(f"Expected {n_searches} completed searches for {sc}, got {len(rows)}")
        nl, nbg = scenario_cfg[sc]
        mx_adeq = [r["max_weaker_gain_adequate"] for r in rows]
        mx_allpos = [r["max_weaker_gain_allpos"] for r in rows]
        mx_full = [r["max_weaker_gain_full"] for r in rows]
        entry: dict[str, Any] = {
            "n_searches_completed": len(rows),
            "n_scenario_loci_per_search": nl,
            "n_bg_loci_per_search": nbg,
            "n_start_dates_per_search": len(start_specs),
            "total_unit_starts_evaluated": sum(r["n_loci_evaluated"] * r["n_start_dates"] for r in rows),
            "total_prescreen_hits": sum(r["n_prescreen_hits"] for r in rows),
            "total_nominated": sum(r["n_nominated"] for r in rows),
            "total_adequate": sum(r["n_adequate"] for r in rows),
            "total_all_windows_positive": sum(r["n_all_windows_positive"] for r in rows),
            "total_boot_positive": sum(r["n_boot_positive"] for r in rows),
            "fwer_false_call_rate_allpos": round(sum(1 for x in mx_allpos if x is not None and x > 0.0) / n_searches, 4),
            "fwer_false_call_rate_full": round(sum(1 for x in mx_full if x is not None and x > 0.0) / n_searches, 4),
            "maxima_adequate_summary": _summarize_maxima(mx_adeq),
            "maxima_allpos_summary": _summarize_maxima(mx_allpos),
            "maxima_full_summary": _summarize_maxima(mx_full),
            "maxima_adequate": mx_adeq,
            "maxima_allpos": mx_allpos,
            "maxima_full": mx_full,
        }
        if observed_stats:
            pvals = {}
            for label, t_obs in sorted(observed_stats.items()):
                n_ge_ad = sum(1 for x in mx_adeq if x is not None and x >= t_obs)
                n_ge_ap = sum(1 for x in mx_allpos if x is not None and x >= t_obs)
                n_ge_fu = sum(1 for x in mx_full if x is not None and x >= t_obs)
                pvals[label] = {
                    "t_obs": t_obs,
                    "p_fwer_vs_adequate_max": round((1 + n_ge_ad) / (n_searches + 1), 4),
                    "p_fwer_vs_allpos_max": round((1 + n_ge_ap) / (n_searches + 1), 4),
                    "p_fwer_vs_full_max": round((1 + n_ge_fu) / (n_searches + 1), 4),
                }
            entry["fwer_pvalues"] = pvals
        scenarios_out[sc] = entry

    worst_case: dict[str, Any] = {}
    if observed_stats:
        for label in sorted(observed_stats):
            worst_case[label] = {
                "max_p_fwer_vs_adequate_max": max(scenarios_out[sc]["fwer_pvalues"][label]["p_fwer_vs_adequate_max"] for sc in null_scenarios),
                "max_p_fwer_vs_allpos_max": max(scenarios_out[sc]["fwer_pvalues"][label]["p_fwer_vs_allpos_max"] for sc in null_scenarios),
                "max_p_fwer_vs_full_max": max(scenarios_out[sc]["fwer_pvalues"][label]["p_fwer_vs_full_max"] for sc in null_scenarios),
            }

    elapsed = time.perf_counter() - t0
    peak_mib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    return {
        "schema": "autosomal_branches_null999_v1",
        "hidden_alleles_examined": False,
        "seed_offset": seed_offset,
        "n_searches_per_scenario": n_searches,
        "params": {
            "n_loci_core": n_loci_core,
            "n_loci_recomb": n_loci_recomb,
            "n_loci_bg": n_loci_bg,
            "n_loci_fast": n_loci_fast,
            "m_markers": m_markers,
            "pi_a": pi_a,
            "pi_b": pi_b,
            "bg_maf": bg_maf,
        },
        "scenarios": scenarios_out,
        "worst_case_fwer": worst_case,
        "diagnostics": {
            "elapsed_sec": round(elapsed, 2),
            "peak_rss_mib": round(peak_mib, 1),
            "workers": workers,
        },
    }


def _strip_nondeterministic(report: dict[str, Any]) -> dict[str, Any]:
    """Return canonical report without wall-clock timing/RSS for byte-identical verification."""
    out = dict(report)
    out.pop("diagnostics", None)
    return out


def bundle_canonical_report(
    *,
    census_json: Path,
    synth_json: Path,
    scale3_synth_json: Path,
    scan_json: Path,
    scale3_widened_json: Path,
    followups_json: Path,
    null999_json: Path,
    stage_verification: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Assemble the single canonical `audits/autosomal_branches.json` from verified stage outputs.

    Verifies that frozen input digests match across every empirical stage, cross-references
    the 999-independent-complete-search simulated-null maxima against the top observed empirical
    candidates, and strips redundant large per-search raw arrays while preserving all exact
    summaries, quantiles, counts, and SHA-256 stage digests.
    """
    census = json.loads(census_json.read_text(encoding="utf-8"))
    synth = json.loads(synth_json.read_text(encoding="utf-8"))
    s3_synth = json.loads(scale3_synth_json.read_text(encoding="utf-8"))
    scan = json.loads(scan_json.read_text(encoding="utf-8"))
    s3_wide = json.loads(scale3_widened_json.read_text(encoding="utf-8"))
    followups = json.loads(followups_json.read_text(encoding="utf-8"))
    null999 = json.loads(null999_json.read_text(encoding="utf-8"))

    # Verify frozen core input pins match identically across every empirical stage
    base_pins = census["input_digests"]
    for stage_name, obj in (("scan", scan), ("scale3_widened", s3_wide), ("followups", followups)):
        for pin_k in ("catalog_manifest", "collection", "merge_manifest.tsv", "panel.npz", "panel.tsv", "markers.snp"):
            if obj["input_digests"].get(pin_k) != base_pins.get(pin_k):
                raise ValueError(
                    f"Input digest mismatch on {pin_k} between census ({base_pins.get(pin_k)}) "
                    f"and {stage_name} ({obj['input_digests'].get(pin_k)})"
                )
    if scan["fold_digests"]["fit_only"] != census["fold_assignment_digest"]:
        raise ValueError("Fold assignment digest mismatch between census and scan")
    if s3_wide["fold_digests"] != scan["fold_digests"]:
        raise ValueError("Fold assignment digest mismatch between scan and scale3_widened")
    if followups["scan_json_sha256"] != file_sha256(scan_json):
        raise ValueError("Followups scan_json_sha256 does not match scan JSON digest")

    # Cross-reference 999-complete-search simulated null against top empirical candidates
    null_scenarios = sorted(null999["scenarios"].keys())
    n_searches = int(null999["n_searches_per_scenario"])

    def _fwer_eval(t_obs: float) -> dict[str, Any]:
        by_sc = {}
        max_ad, max_ap, max_fu = 0.0, 0.0, 0.0
        for sc_k in null_scenarios:
            sv = null999["scenarios"][sc_k]
            p_ad = round((1 + sum(1 for x in sv["maxima_adequate"] if x is not None and x >= t_obs)) / (n_searches + 1), 4)
            p_ap = round((1 + sum(1 for x in sv["maxima_allpos"] if x is not None and x >= t_obs)) / (n_searches + 1), 4)
            p_fu = round((1 + sum(1 for x in sv["maxima_full"] if x is not None and x >= t_obs)) / (n_searches + 1), 4)
            by_sc[sc_k] = {
                "p_fwer_vs_adequate_max": p_ad,
                "p_fwer_vs_allpos_max": p_ap,
                "p_fwer_vs_full_max": p_fu,
            }
            max_ad = max(max_ad, p_ad)
            max_ap = max(max_ap, p_ap)
            max_fu = max(max_fu, p_fu)
        return {
            "t_obs": round(float(t_obs), 6),
            "max_p_fwer_vs_adequate_max": max_ad,
            "max_p_fwer_vs_allpos_max": max_ap,
            "max_p_fwer_vs_full_max": max_fu,
            "by_scenario": by_sc,
        }

    # Collect all all_windows_positive empirical candidates + top WE_fit D1000 & Scale 3 D500 candidates
    cross_ref: dict[str, Any] = {}
    for tn, tv in sorted(scan["tiers"].items()):
        for dur_s in ("500", "1000", "2000", "4000"):
            for cand in tv["by_duration"][dur_s]["top_candidates"]:
                if cand.get("all_windows_positive") and cand.get("weaker_gain_last") is not None:
                    k_lbl = f"{tn}|D{dur_s}|{cand['unit_id']}|{cand['comparison_id']}"
                    cross_ref[k_lbl] = _fwer_eval(float(cand["weaker_gain_last"]))
    # Include top WE_fit D1000 adequate candidate and top widened Scale 3 candidate
    we_fit_d1k = scan["tiers"]["scale1b_optA_WE_fit_500yr"]["by_duration"]["1000"]["top_candidates"]
    if we_fit_d1k and we_fit_d1k[0].get("weaker_gain_last") is not None:
        c0 = we_fit_d1k[0]
        cross_ref[f"scale1b_optA_WE_fit_500yr|D1000|{c0['unit_id']}|{c0['comparison_id']}"] = _fwer_eval(float(c0["weaker_gain_last"]))
    s3_top = s3_wide["scale3_blind_search"]["scale3_PoolM_GL_fit_500yr"]["excl_all_tested_chroms"]["500"]["top_candidates"]
    if s3_top and s3_top[0].get("weaker_gain_last") is not None:
        c0 = s3_top[0]
        cross_ref[f"scale3_PoolM_GL_fit_500yr|D500|{c0['community_id']}|{c0['comparison_id']}"] = _fwer_eval(float(c0["weaker_gain_last"]))

    # Compact null999 representation (all exact summaries + cross-referenced p-values; omit 6x999 raw arrays)
    null999_compact = {
        "schema": null999["schema"],
        "seed_offset": null999["seed_offset"],
        "n_searches_per_scenario": null999["n_searches_per_scenario"],
        "params": null999["params"],
        "scenarios": {
            sc_k: {k: v for k, v in sv.items() if k not in ("maxima_adequate", "maxima_allpos", "maxima_full")}
            for sc_k, sv in sorted(null999["scenarios"].items())
        },
        "empirical_candidate_fwer_pvalues": cross_ref,
    }

    stage_digests = {
        "census": {"bytes": census_json.stat().st_size, "sha256": file_sha256(census_json)},
        "synth_local_mesoscale": {"bytes": synth_json.stat().st_size, "sha256": file_sha256(synth_json)},
        "synth_scale3_end_to_end": {"bytes": scale3_synth_json.stat().st_size, "sha256": file_sha256(scale3_synth_json)},
        "scan_22_autosomes": {"bytes": scan_json.stat().st_size, "sha256": file_sha256(scan_json)},
        "scale3_widened": {"bytes": scale3_widened_json.stat().st_size, "sha256": file_sha256(scale3_widened_json)},
        "followups_dating_and_controls": {"bytes": followups_json.stat().st_size, "sha256": file_sha256(followups_json)},
        "null999_complete_searches": {"bytes": null999_json.stat().st_size, "sha256": file_sha256(null999_json)},
    }

    return {
        "schema": "autosomal_branches_v1",
        "environment": scan["environment"],
        "pins": base_pins,
        "fold_digests": scan["fold_digests"],
        "stage_digests": stage_digests,
        "stage_verification": stage_verification or {},
        "stage1_blind_census": {
            "partition_census": census["partition_census"],
            "marker_and_interval_totals": census["marker_and_interval_totals"],
            "archived_rare_clusters": census["archived_rare_clusters"],
            "dating_parse_sources": census["dating_parse_sources"],
            "interval_0p9cm_marker_hist": census["interval_0p9cm_marker_hist"],
            "we_fit_mean_rare3_call_rate_by_window": census["we_fit_mean_rare3_call_rate_by_window"],
            "window_demographics": census["window_demographics"],
            "scale1_local_0p9cm_capacity": census["scale1_local_0p9cm_capacity"],
            "scale1b_optA_maf25_capacity": census["scale1b_optA_maf25_capacity"],
            "scale1c_optC_1000yr_rare3_capacity": census["scale1c_optC_1000yr_rare3_capacity"],
            "scale2_longer_2p5cm_capacity": census["scale2_longer_2p5cm_capacity"],
            "scale3_cross_chrom_summary": census["scale3_cross_chrom_summary"],
        },
        "stage2_synthetic_calibration": {
            "local_and_mesoscale_3400": synth,
            "scale3_end_to_end_1600": s3_synth,
        },
        "stage3_empirical_scan_local_mesoscale": {
            "chroms": scan["chroms"],
            "archived_m_ge6_summary": scan["archived_m_ge6_summary"],
            "tiers": scan["tiers"],
            "carpathian_window_census": scan["scale3_cross_chrom"],
        },
        "stage4_scale3_widened_and_carpathian_direct": {
            "search_specification": s3_wide["search_specification"],
            "scale3_blind_search": s3_wide["scale3_blind_search"],
            "carpathian_11_direct_marker_audit": s3_wide["carpathian_11_direct_marker_audit"],
        },
        "stage5_post_scan_followups": {
            "n_candidates_selected": followups["n_candidates_selected"],
            "candidates": followups["candidates"],
        },
        "stage6_null999_complete_search_fwer": null999_compact,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Autosomal branch longevity study.")
    ap.add_argument("--mode", choices=("census", "pilot", "synth_benchmark", "null999", "bundle"), default="census")
    ap.add_argument("--store", type=Path, default=None)
    ap.add_argument("--panel-dir", type=Path, default=None)
    ap.add_argument("--release-dir", type=Path, default=None)
    ap.add_argument("--biographies-json", type=Path, default=None)
    ap.add_argument("--hierarchical-json", type=Path, default=None)
    ap.add_argument("--census-json", type=Path, default=None)
    ap.add_argument("--synth-json", type=Path, default=None)
    ap.add_argument("--scale3-synth-json", type=Path, default=None)
    ap.add_argument("--scan-json", type=Path, default=None)
    ap.add_argument("--scale3-widened-json", type=Path, default=None)
    ap.add_argument("--followups-json", type=Path, default=None)
    ap.add_argument("--null999-json", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--pilot-trials", type=int, default=40)
    ap.add_argument("--n-searches", type=int, default=999)
    ap.add_argument("--n-loci-core", type=int, default=40)
    ap.add_argument("--n-loci-recomb", type=int, default=10)
    ap.add_argument("--n-loci-bg", type=int, default=200)
    ap.add_argument("--n-loci-fast", type=int, default=500)
    args = ap.parse_args(argv)

    if args.mode == "census":
        if args.store is None or args.panel_dir is None or args.release_dir is None:
            raise SystemExit("--store, --panel-dir, and --release-dir are required for --mode census")
        report = run_blind_census(
            store_dir=args.store,
            panel_dir=args.panel_dir,
            release_dir=args.release_dir,
            biographies_json=args.biographies_json,
            hierarchical_json=args.hierarchical_json,
            workers=args.workers,
        )
        diag = report["diagnostics"]
        canonical = _strip_nondeterministic(report)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(canonical_json(canonical) + "\n", encoding="utf-8")
        print(
            f"[census] wrote {args.out} ({args.out.stat().st_size} bytes, "
            f"sha256={file_sha256(args.out)}, elapsed={diag['elapsed_sec']}s, "
            f"peak_rss={diag['peak_rss_mib']} MiB)",
            file=sys.stderr,
        )
        return 0
    if args.mode in ("pilot", "synth_benchmark"):
        # Fresh evaluation seeds (500000+) for synth_benchmark strictly disjoint from dev pilot (10000+)
        n_tr = 200 if args.mode == "synth_benchmark" else args.pilot_trials
        seed_off = 500000 if args.mode == "synth_benchmark" else 10000
        report = run_synthetic_pilot(workers=args.workers, n_trials=n_tr, seed_offset=seed_off)
        diag = report["diagnostics"]
        canonical = _strip_nondeterministic(report)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(canonical_json(canonical) + "\n", encoding="utf-8")
        print(
            f"[{args.mode}] wrote {args.out} (sha256={file_sha256(args.out)}, "
            f"elapsed={diag['elapsed_sec']}s, peak_rss={diag['peak_rss_mib']} MiB)",
            file=sys.stderr,
        )
        return 0
    if args.mode == "null999":
        report = run_null999_complete_searches(
            workers=args.workers,
            n_searches=args.n_searches,
            n_loci_core=args.n_loci_core,
            n_loci_recomb=args.n_loci_recomb,
            n_loci_bg=args.n_loci_bg,
            n_loci_fast=args.n_loci_fast,
        )
        diag = report["diagnostics"]
        canonical = _strip_nondeterministic(report)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(canonical_json(canonical) + "\n", encoding="utf-8")
        print(
            f"[null999] wrote {args.out} ({args.out.stat().st_size} bytes, "
            f"sha256={file_sha256(args.out)}, elapsed={diag['elapsed_sec']}s, "
            f"peak_rss={diag['peak_rss_mib']} MiB)",
            file=sys.stderr,
        )
        return 0
    if args.mode == "bundle":
        req = (
            args.census_json, args.synth_json, args.scale3_synth_json,
            args.scan_json, args.scale3_widened_json, args.followups_json, args.null999_json,
        )
        if any(x is None for x in req):
            raise SystemExit("All 7 stage JSON arguments are required for --mode bundle")
        canonical = bundle_canonical_report(
            census_json=args.census_json,
            synth_json=args.synth_json,
            scale3_synth_json=args.scale3_synth_json,
            scan_json=args.scan_json,
            scale3_widened_json=args.scale3_widened_json,
            followups_json=args.followups_json,
            null999_json=args.null999_json,
        )
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(canonical_json(canonical) + "\n", encoding="utf-8")
        print(
            f"[bundle] wrote {args.out} ({args.out.stat().st_size} bytes, sha256={file_sha256(args.out)})",
            file=sys.stderr,
        )
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
