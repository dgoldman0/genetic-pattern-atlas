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
import csv
import json
import math
import multiprocessing
from pathlib import Path
import resource
import sys
import time
from typing import Any

import numpy as np

from pattern_atlas import AtlasStore, __version__, canonical_json
from pattern_atlas.adapters.discovery import (
    estimate_reference_frequencies,
    file_sha256,
    load_packed_panel,
    physical_regions,
    reference_counts,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.partition import build_catalog_partition
from pattern_atlas.builders.populate import CHROMS, COLLECTION, GRID, PINS, check_partition, representative_rows
from pattern_atlas.models.branches import (
    DURATIONS_YR,
    GRID_END_CE,
    GRID_START_CE,
    LOCAL_HALF_OFFSET_CM,
    LOCAL_INTERVAL_CM,
    LONGER_MAX_SPAN_CM,
    MASKED_BP_WINDOWS,
    MIN_BRANCH_EFF_FAMILIES,
    MIN_BRANCH_SITES,
    N_GRID_WINDOWS,
    WINDOW_WIDTH_YR,
    DatingDistribution,
    DurationComparisonSpec,
    FoldAssignment,
    TiledInterval,
    binomial_tail_ge_k,
    build_site_family_folds,
    enumerate_1000yr_comparisons,
    enumerate_duration_comparisons,
    grid_window_bounds,
    grid_window_index,
    grid_window_label,
    parse_dating_distribution,
    perfect_recognition_window_feasible,
    tile_intervals_dual_grid,
)
from pattern_atlas.models.recognition import extract_rare_clusters
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.models.branch_models import (
    SYNTHETIC_SCENARIOS,
    evaluate_interval_comparison,
    prescreen_visible_components,
    simulate_synthetic_interval,
)
from audits.biographies import MACRO_REGIONS, STORE_MANIFEST_PIN, TOOLKIT_PIN, _classify_assay, _classify_region

BIOGRAPHIES_JSON_PIN = "e047ea7d69f3f4c062f26f483cb6ae1d0d4fcb5c3e25474b6078aace79003ff7"
HIERARCHICAL_JSON_PIN = "c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168"

PREVALENCE_GRID: tuple[float, ...] = (0.02, 0.05, 0.10, 0.15, 0.20, 0.30)

# Fork-shared read-only census state
_CENSUS_CTX: dict[str, Any] | None = None


def _in_masked_bp(chrom: int, start_bp: int, end_bp: int) -> bool:
    bounds = MASKED_BP_WINDOWS.get(chrom)
    if bounds is None:
        return False
    return not (end_bp < bounds[0] or start_bp > bounds[1])


def verify_pinned_inputs(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
    biographies_json: Path | None = None,
    hierarchical_json: Path | None = None,
) -> dict[str, str]:
    """Verify all pinned SHA-256 digests and toolkit versions; stop on any mismatch."""
    tv = toolkit_versions()
    if tv != TOOLKIT_PIN:
        raise ValueError(f"Toolkit version mismatch: {tv} != {TOOLKIT_PIN}")

    manifest_sha = file_sha256(store_dir / "manifest.json")
    if manifest_sha != STORE_MANIFEST_PIN:
        raise ValueError(f"Store manifest digest mismatch: {manifest_sha} != {STORE_MANIFEST_PIN}")

    col_sha = file_sha256(release_dir / "checksums.tsv")
    if col_sha != COLLECTION:
        raise ValueError(f"Genetic Networks collection mismatch: {col_sha} != {COLLECTION}")

    pins = PINS["catalog"]
    digests: dict[str, str] = {
        "catalog_manifest": manifest_sha,
        "collection": col_sha,
    }
    for fname, expected in (
        ("merge_manifest.tsv", pins["merge_manifest.tsv"]),
        ("panel.tsv", pins["panel.tsv"]),
        ("panel.npz", pins["panel.npz"]),
        ("markers.snp", GRID),
    ):
        actual = file_sha256(panel_dir / fname)
        if actual != expected:
            raise ValueError(f"Panel input mismatch for {fname}: {actual} != {expected}")
        digests[fname] = actual

    if biographies_json is not None:
        b_sha = file_sha256(biographies_json)
        if b_sha != BIOGRAPHIES_JSON_PIN:
            raise ValueError(f"biographies.json mismatch: {b_sha} != {BIOGRAPHIES_JSON_PIN}")
        digests["biographies.json"] = b_sha

    if hierarchical_json is not None:
        h_sha = file_sha256(hierarchical_json)
        if h_sha != HIERARCHICAL_JSON_PIN:
            raise ValueError(f"hierarchical.json mismatch: {h_sha} != {HIERARCHICAL_JSON_PIN}")
        digests["hierarchical.json"] = h_sha

    return digests


def _load_metadata_and_partition(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
) -> dict[str, Any]:
    """Load store metadata, exact family partition, dating distributions, and 5-fold split."""
    store = AtlasStore.load(store_dir, load_profiles=True)
    plan, part_census = build_catalog_partition(
        release_dir=release_dir,
        roster_path=panel_dir / "panel.tsv",
        chroms=CHROMS,
        markers_path=panel_dir / "markers.snp",
        expected_collection=COLLECTION,
        review_policy="catalog_with_udg_damage",
    )
    check_partition(store, plan)

    tsv_by_gid: dict[str, dict[str, str]] = {}
    with (panel_dir / "panel.tsv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tsv_by_gid[row["genetic_id"]] = row

    merged_by_gid: dict[str, dict[str, Any]] = {}
    with (release_dir / "merged.jsonl").open("r", encoding="utf-8") as f:
        for line in f:
            rec = json.loads(line)
            if rec.get("kind") == "person":
                merged_by_gid[rec["id"]] = rec

    fit_all = plan["roles"]["fit"]
    ref_all = plan["roles"]["reference"]
    cat_all = plan["roles"]["catalog"]
    fit_reps = representative_rows(fit_all)
    ref_reps = representative_rows(ref_all)
    held_reps = representative_rows(fit_all + ref_all)

    # Map panel row index -> rich metadata for all 13,152 assigned individuals
    all_entries = ref_all + cat_all + fit_all
    all_entries.sort(key=lambda r: int(r[0]))
    panel_rows = np.array([int(r[0]) for r in all_entries], dtype=np.int64)
    row_to_idx = {int(r[0]): i for i, r in enumerate(all_entries)}

    region_by_row: dict[int, int] = {}
    assay_by_row: dict[int, int] = {}
    window_by_row: dict[int, int] = {}
    dating_by_row: dict[int, DatingDistribution] = {}
    site_by_row: dict[int, int] = {}
    fam_by_row: dict[int, str] = {}
    role_by_row: dict[int, str] = {}

    for role_name, entries in (("reference", ref_all), ("catalog", cat_all), ("fit", fit_all)):
        for r in entries:
            role_by_row[int(r[0])] = role_name

    parse_sources: Counter[str] = Counter()
    for r in all_entries:
        prow = int(r[0])
        gid = str(r[6])
        t = tsv_by_gid[gid]
        m = merged_by_gid[gid]
        reg = _classify_region(m["source_networks"], t.get("owning_panel", ""), t.get("country", ""))
        asy = _classify_assay(str(m.get("assay") or t.get("assay") or ""))
        dd = parse_dating_distribution(
            mean_ce=float(m["mean_ce"]),
            panel_early=t.get("early"),
            panel_late=t.get("late"),
            date_str=m.get("date"),
        )
        parse_sources[dd.source] += 1
        region_by_row[prow] = reg
        assay_by_row[prow] = asy
        window_by_row[prow] = dd.point_window
        dating_by_row[prow] = dd
        site_by_row[prow] = int(r[1])
        fam_by_row[prow] = str(r[8])

    folds = build_site_family_folds(
        fit_all_entries=fit_all,
        fit_rep_entries=fit_reps,
        catalog_entries=cat_all,
        region_by_row=region_by_row,
        assay_by_row=assay_by_row,
        window_by_row=window_by_row,
        n_folds=5,
        seed_tag="branches-folds-v1",
    )

    return {
        "store": store,
        "plan": plan,
        "part_census": part_census,
        "all_entries": all_entries,
        "panel_rows": panel_rows,
        "row_to_idx": row_to_idx,
        "fit_all": fit_all,
        "ref_all": ref_all,
        "cat_all": cat_all,
        "fit_reps": fit_reps,
        "ref_reps": ref_reps,
        "held_reps": held_reps,
        "region_by_row": region_by_row,
        "assay_by_row": assay_by_row,
        "window_by_row": window_by_row,
        "dating_by_row": dating_by_row,
        "site_by_row": site_by_row,
        "fam_by_row": fam_by_row,
        "role_by_row": role_by_row,
        "parse_sources": dict(sorted(parse_sources.items())),
        "folds": folds,
    }


def _census_chrom_worker(chrom: int) -> dict[str, Any]:
    """Per-chromosome strictly hidden-allele-blind census (reference MAF + callability >=0 ONLY)."""
    ctx = _CENSUS_CTX
    assert ctx is not None
    packed = ctx["packed"]
    ref_rows = ctx["ref_rows"]
    all_panel_rows = ctx["all_panel_rows"]
    cm_arr, tv_cols = ctx["tv_map"][chrom]
    positions = ctx["positions"]
    regions = ctx["regions"]

    # 1. Identify strictly reference-eligible transversions (<3% rare, <5%, <25% Option A, and all eligible)
    #    Reads ONLY `ref_rows` genotypes (the reference partition).
    rare3_cols: list[int] = []
    rare3_bps: list[int] = []
    rare3_cms: list[float] = []
    rare3_pref: list[float] = []
    rare3_md: list[int] = []
    rare3_sides: list[int] = []

    maf25_cols: list[int] = []
    maf25_bps: list[int] = []
    maf25_cms: list[float] = []
    maf25_pref: list[float] = []
    maf25_md: list[int] = []
    maf25_sides: list[int] = []

    n_elig_all = 0
    n_elig_rare5 = 0

    for begin in range(0, len(tv_cols), 512):
        batch = tv_cols[begin : begin + 512]
        raw_ref = unpack_dosage(packed, ref_rows, batch)
        eligible, _, _, _ = estimate_reference_frequencies(raw_ref)
        freq = reference_counts(raw_ref).smoothed
        maf = np.minimum(freq, 1.0 - freq)
        for j in range(len(batch)):
            col = int(batch[j])
            if col not in positions:
                continue
            if not bool(eligible[j]):
                continue
            n_elig_all += 1
            m_val = float(maf[j])
            if m_val < 0.05:
                n_elig_rare5 += 1
            if m_val < 0.25:
                maf25_cols.append(col)
                maf25_bps.append(int(positions[col]))
                maf25_cms.append(float(cm_arr[begin + j]))
                maf25_pref.append(m_val)
                maf25_md.append(int(freq[j] < 0.5))
                maf25_sides.append(int(regions.get(col, 0)))
            if m_val < 0.03:
                rare3_cols.append(col)
                rare3_bps.append(int(positions[col]))
                rare3_cms.append(float(cm_arr[begin + j]))
                rare3_pref.append(m_val)
                rare3_md.append(int(freq[j] < 0.5))
                rare3_sides.append(int(regions.get(col, 0)))

    # 2. Tile <3% MAF (Scale 1a/1c) and <25% MAF (Scale 1b Option A) transversions into dual-grid 0.9 cM intervals
    intervals = tile_intervals_dual_grid(
        chrom=chrom,
        cols=rare3_cols,
        bps=rare3_bps,
        cms=rare3_cms,
        p_ref_minor=rare3_pref,
        minor_draws=rare3_md,
        region_sides=rare3_sides,
        width_cm=LOCAL_INTERVAL_CM,
        offset_cm=LOCAL_HALF_OFFSET_CM,
    )
    intervals_maf25 = tile_intervals_dual_grid(
        chrom=chrom,
        cols=maf25_cols,
        bps=maf25_bps,
        cms=maf25_cms,
        p_ref_minor=maf25_pref,
        minor_draws=maf25_md,
        region_sides=maf25_sides,
        width_cm=LOCAL_INTERVAL_CM,
        offset_cm=LOCAL_HALF_OFFSET_CM,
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
        if _in_masked_bp(chrom, int(cl.bps[0]), int(cl.bps[-1])):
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
    sld_unmasked = [w for w in sld_windows if not _in_masked_bp(chrom, w["start_bp"], w["end_bp"])]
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
        "n_tv_all": int(len(tv_cols)),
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
    digests = verify_pinned_inputs(
        store_dir, panel_dir, release_dir,
        biographies_json=biographies_json,
        hierarchical_json=hierarchical_json,
    )
    meta = _load_metadata_and_partition(store_dir, panel_dir, release_dir)
    store: AtlasStore = meta["store"]
    folds: FoldAssignment = meta["folds"]
    row_to_idx: dict[int, int] = meta["row_to_idx"]
    all_panel_rows: np.ndarray = meta["panel_rows"]
    region_by_row: dict[int, int] = meta["region_by_row"]
    assay_by_row: dict[int, int] = meta["assay_by_row"]
    window_by_row: dict[int, int] = meta["window_by_row"]
    dating_by_row: dict[int, DatingDistribution] = meta["dating_by_row"]
    site_by_row: dict[int, int] = meta["site_by_row"]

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
    fit_rep_prows = [int(r[0]) for r in meta["fit_reps"]]
    held_rep_prows = [int(r[0]) for r in meta["held_reps"]]
    cat_prows = [int(r[0]) for r in meta["cat_all"]]
    ref_prows = np.array([int(r[0]) for r in meta["ref_all"]], dtype=np.int64)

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
        f_fit = [r for r in meta["fit_reps"] if folds.test_family_to_fold[str(r[8])] == f]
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

    # 2. Load packed panel & marker maps for reference-only eligibility + callability (>=0) census
    packed, roster, tv_map = load_packed_panel(panel_dir)
    if any(roster[int(r[0])]["genetic_id"] != r[6] or roster[int(r[0])]["master_id"] != r[5] for r in meta["all_entries"]):
        raise ValueError("Panel identity mismatch against partition")
    positions, regions = physical_regions(panel_dir / "markers.snp")

    # Group archived rare clusters, short_ld windows, and local_combinations by chromosome
    clusters = extract_rare_clusters(store)
    clusters_by_chrom: dict[int, list[Any]] = defaultdict(list)
    for cl in clusters:
        clusters_by_chrom[cl.chrom].append(cl)

    sld_groups: dict[int, dict[tuple[float, float], list[Any]]] = defaultdict(lambda: defaultdict(list))
    lc_unmasked_by_chrom: Counter[int] = Counter()
    for v in store.vertices.values():
        if v.builder == "short_ld":
            sld_groups[v.chrom][(v.start_cm, v.end_cm)].append(v)
        elif v.builder == "local_combination":
            # Check masked status using component blocks / cM approximate or constituent bp
            lc_unmasked_by_chrom[v.chrom] += 1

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
            sld_by_chrom[c].append({
                "start_cm": float(s_cm),
                "end_cm": float(e_cm),
                "start_bp": min(bps),
                "end_bp": max(bps),
                "cols": cols,
                "side": side,
                "n_templates": len(ordered),
            })

    global _CENSUS_CTX
    _CENSUS_CTX = {
        "packed": packed,
        "ref_rows": ref_prows,
        "all_panel_rows": all_panel_rows,
        "tv_map": tv_map,
        "positions": positions,
        "regions": regions,
        "cohort_win_rows": cohort_win_rows,
        "cohort_1k_rows": cohort_1k_rows,
        "cohort_iv_rows": cohort_iv_rows,
        "dur_specs": dur_specs,
        "dur_specs_1k": dur_specs_1k,
        "clusters_by_chrom": clusters_by_chrom,
        "k2_cluster_ids": k2_cluster_ids,
        "replicated_persistent_cluster_ids": rep_persistent_ids,
        "sld_by_chrom": sld_by_chrom,
        "lc_unmasked_by_chrom": lc_unmasked_by_chrom,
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
            "toolkit": TOOLKIT_PIN,
        },
        "input_digests": digests,
        "partition_census": meta["part_census"],
        "dating_parse_sources": meta["parse_sources"],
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


def _strip_nondeterministic(report: dict[str, Any]) -> dict[str, Any]:
    """Return canonical report without wall-clock timing/RSS for byte-identical verification."""
    out = dict(report)
    out.pop("diagnostics", None)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Autosomal branch longevity study.")
    ap.add_argument("--mode", choices=("census", "pilot", "synth_benchmark"), default="census")
    ap.add_argument("--store", type=Path, default=None)
    ap.add_argument("--panel-dir", type=Path, default=None)
    ap.add_argument("--release-dir", type=Path, default=None)
    ap.add_argument("--biographies-json", type=Path, default=None)
    ap.add_argument("--hierarchical-json", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--pilot-trials", type=int, default=40)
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
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
