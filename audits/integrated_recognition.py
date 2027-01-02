"""Step 3: Combined Pattern Densification and Family Integration Benchmark for Sparse Ancient Recognition.

See INTEGRATED_RECOGNITION_DESIGN.md. Evaluates:
- Experiment 3A/3B: 2 x 2 benchmark of Original Defining vs. Stage D Densified markers x
  Measured Individual vs. Ungated Kin vs. Copy-Gated Kin vs. Unrelated Control vs. Naive Family Union
  across 100%, 25%, 10%, 5% downsampled focal coverage and natural < 2x sparse captures.
- Experiment 3C: Multi-chromosome parental pattern recovery across reconciled non-reserve
  multi-child families (46 parents / 27 components), comparing single-child vs. sibship
  integrated family profiles on original vs. densified markers against unrelated k-groups.

Zero Akbari reserve groups are accessed (`reserve_spent = 0`).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
import json
import math
import multiprocessing
import os
from pathlib import Path
import platform
import time
from typing import Any

import numpy as np
import scipy

from pattern_atlas.adapters.discovery import file_sha256, read_tsv, toolkit_versions
from pattern_atlas.builders.inputs import CHROMS, VERSIONS
from pattern_atlas.models.integrated_recognition import (
    binary_roc_auc,
    branch_posterior_from_ll,
    calibrate_ld_temperature,
    fit_branch_marker_probs,
    kin_assisted_branch_posterior,
    multiclass_brier_and_logloss,
    raw_branch_logliks,
    recall_at_max_fpr,
)
from pattern_atlas.models.kin_repair import component_cluster_bootstrap_diff, flank_opposite_copy_check
from pattern_atlas.models.pedigree_phasing import resolve_nuclear_pedigrees
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research import akbari as ak_lib
from pattern_atlas.research.akbari import canonical, check, verify
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "c73e964051dbe74318917497c2625b7e20dab775cbfa513c1aeb808b2367a693"
MYF_LEDGER_PIN = "a7e31e7707f12b4b11b9153b8db02acb01e3d314cf613bbb4039148d9b2fba7e"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
STAGE_C_PAIRS_PIN = "c95208f06dd813dd31375d23dc4e5c574fadb54f2ec41a985eee526fb5e2b300"

COV_SLICES = ("100pct", "25pct", "10pct", "5pct", "nat_lt2x")
KEEP_FRACS = {"100pct": 1.0, "25pct": 0.25, "10pct": 0.10, "5pct": 0.05, "nat_lt2x": 1.0}
METHODS = (
    "orig_measured",
    "orig_kin_gated",
    "dens_tv_measured",
    "dens_all_measured",
    "dens_all_kin_ungated",
    "dens_all_kin_gated",
    "dens_all_unrel_ctrl",
    "comb_measured",
    "comb_kin_gated",
    "family_union_max",
)

STATE: dict[str, Any] = {}


def _native_rows(path: Path, rows: list[int], cols: list[int], total_ind: int) -> np.ndarray:
    """Read (len(cols), len(rows)) single draws {-1, 0, 1} from packed TGENO."""
    width = 308254
    check(path.stat().st_size == 48 + total_ind * width, "Unexpected TGENO.geno dimensions")
    mat = np.memmap(path, mode="r", dtype=np.uint8, offset=48, shape=(total_ind, width))
    ix = np.asarray(cols, dtype=np.int64)
    y = (mat[np.ix_(rows, ix >> 2)] >> (6 - 2 * (ix & 3)).astype(np.uint8)) & 3
    check(not (y == 1).any(), "Heterozygous call in capture TGENO")
    return single_draws(y).T  # (M, N)


def _downsample_draws(draws: np.ndarray, frac: float, rng: np.random.Generator) -> np.ndarray:
    if frac >= 1.0:
        return draws
    mask = rng.random(draws.shape) < frac
    return np.where(mask, draws, -1).astype(np.int8)


def _score_chrom(chrom: int) -> dict[str, Any]:
    """Run Experiments 3A/3B and collect Experiment 3C multi-child posteriors on one chromosome."""
    s = STATE
    loci = s["loci_by_chrom"].get(chrom, [])
    if not loci:
        return {"chrom": chrom, "loci_tested": 0, "slice_comp": {}, "slice_scores": {}, "locus_stats": [], "mc_records": []}

    # Collect all native columns needed on this chromosome (defining + densified + flanking shared TVs)
    flank_tv_list = s["flank_tv_by_chrom"][chrom]  # list of (native_col, bp, cm, p_first)
    flank_bps = np.array([x[1] for x in flank_tv_list], dtype=np.int64)
    flank_cms = np.array([x[2] for x in flank_tv_list], dtype=np.float64)
    flank_nat_cols = [x[0] for x in flank_tv_list]
    flank_p1 = np.array([x[3] for x in flank_tv_list], dtype=np.float64)

    need_cols: set[int] = set()
    loc_flank_ix: dict[str, np.ndarray] = {}
    for loc in loci:
        for nc in loc["def_native_cols"]:
            need_cols.add(nc)
        for mk in loc["dens_markers"]:
            need_cols.add(mk["native_col"])
        # Select ±1.5 cM flanking TVs strictly outside [start_bp, end_bp]
        in_span = (flank_bps >= loc["start_bp"]) & (flank_bps <= loc["end_bp"])
        if in_span.any():
            cm_lo = float(flank_cms[in_span].min())
            cm_hi = float(flank_cms[in_span].max())
        else:
            # Interpolate by nearest flank bp
            j0 = int(np.searchsorted(flank_bps, loc["start_bp"]))
            j1 = int(np.searchsorted(flank_bps, loc["end_bp"]))
            cm_lo = float(flank_cms[min(j0, len(flank_cms) - 1)])
            cm_hi = float(flank_cms[min(j1, len(flank_cms) - 1)])
        flk_m = (~in_span) & (flank_cms >= cm_lo - 1.5) & (flank_cms <= cm_hi + 1.5)
        f_ix = np.flatnonzero(flk_m)
        loc_flank_ix[loc["locus_id"]] = f_ix
        for fi in f_ix:
            need_cols.add(flank_nat_cols[int(fi)])

    sorted_cols = sorted(need_cols)
    col_to_row = {c: i for i, c in enumerate(sorted_cols)}
    # Active individuals: train_ids + cal_ids + eval_kin_ids + unrel_ids (in fixed index layout)
    all_mat = _native_rows(s["native_geno"], s["all_ind_src_rows"], sorted_cols, s["native_total_ind"])

    tr_ix = s["train_idx"]
    ca_ix = s["cal_idx"]
    eval_kin_list = s["eval_kin_specs"]  # list of {idx, comp_id, cov, rels: [(rel_idx, rtype)], unrel: [u_idx]}
    mc_parents = s["mc_parent_specs"]    # list of {p_idx, comp_id, ch_idxs, unrel_idxs}

    # Accumulators for Experiment 3A/3B
    # comp_acc[(slice, method, comp_id)] = [brier_sum, ll_sum, count]
    comp_acc: dict[tuple[str, str, int], list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0])
    # Also accumulate raw scores for exact ROC AUC, <=5% FPR recall, and opposite-branch error rate
    # To keep JSON compact & deterministic, store compact trial arrays per (slice, method)
    score_acc: dict[tuple[str, str], list[tuple[int, float, float, int]]] = defaultdict(list)
    # Also track gating stats
    flank_stats = {"po_total": 0, "po_compat": 0, "fs_total": 0, "fs_compat": 0, "fs_incompat": 0, "fs_insuff": 0}
    locus_stats: list[dict[str, Any]] = []
    mc_records: list[dict[str, Any]] = []
    loci_tested = 0

    for loc in loci:
        lid = loc["locus_id"]
        def_rows = [col_to_row[c] for c in loc["def_native_cols"]]
        def_first = np.array(loc["def_first_states"], dtype=np.int8)  # (M_def,)
        mc_s, ma_s, mb_s = loc["def_counts"]
        b_start = mc_s + ma_s

        # Orient defining markers across all individuals: 1 = matches target branch/core allele
        d_def_raw = all_mat[def_rows]  # (M_def, N_all)
        d_def_ori = np.where(d_def_raw < 0, -1, (d_def_raw == def_first[:, None]).astype(np.int8))

        # Ground-truth labels from COMPLETE directly measured original defining markers (0=A, 1=B, 2=Neither, -1=incomplete)
        def_complete = (d_def_ori >= 0).all(axis=0)
        core_all = (d_def_ori[:mc_s] == 1).all(axis=0)
        a_all = (d_def_ori[mc_s:b_start] == 1).all(axis=0)
        a_zero = (d_def_ori[mc_s:b_start] == 0).all(axis=0)
        b_all = (d_def_ori[b_start:] == 1).all(axis=0)
        b_zero = (d_def_ori[b_start:] == 0).all(axis=0)
        gt_y = np.full(all_mat.shape[1], -1, dtype=np.int8)
        gt_y[def_complete] = 2
        gt_y[def_complete & core_all & a_all & b_zero] = 0
        gt_y[def_complete & core_all & b_all & a_zero] = 1

        # Training Role 0 & Calibration Role 1 (strictly disjoint from all eval kin components!)
        tr_y = gt_y[tr_ix]
        ca_y = gt_y[ca_ix]
        tr_a = tr_ix[tr_y == 0]
        tr_b = tr_ix[tr_y == 1]
        tr_n = tr_ix[tr_y == 2]
        ca_ok = ca_ix[ca_y >= 0]
        ca_y_ok = ca_y[ca_y >= 0]

        if len(tr_a) < 5 or len(tr_b) < 5 or len(tr_n) < 10 or int((ca_y_ok == 0).sum()) < 3 or int((ca_y_ok == 1).sum()) < 3:
            continue

        # Prepare densified marker matrices (oriented so 1 = Stage D Branch A-favored allele)
        dmks = loc["dens_markers"]
        if len(dmks) < 3:
            continue
        dens_rows = [col_to_row[m["native_col"]] for m in dmks]
        dens_sign = np.array([m["eff_sign"] for m in dmks], dtype=np.int8)
        dens_is_tv = np.array([m["is_tv"] for m in dmks], dtype=bool)
        d_dens_raw = all_mat[dens_rows]
        d_dens_ori = np.where(d_dens_raw < 0, -1, np.where(dens_sign[:, None] > 0, d_dens_raw, 1 - d_dens_raw)).astype(np.int8)
        tv_sub = np.flatnonzero(dens_is_tv)
        has_tv = len(tv_sub) >= 1

        # Fit strictly on Role 0 train_ids; calibrate LD temperature tau strictly on Role 1 cal_ids
        fit_orig = fit_branch_marker_probs(d_def_ori[:, tr_a], d_def_ori[:, tr_b], d_def_ori[:, tr_n])
        tau_orig = calibrate_ld_temperature(
            raw_branch_logliks(d_def_ori[:, ca_ok], fit_orig["p_a"], fit_orig["p_b"], fit_orig["p_n"]),
            ca_y_ok, fit_orig["priors"],
        )

        fit_all = fit_branch_marker_probs(d_dens_ori[:, tr_a], d_dens_ori[:, tr_b], d_dens_ori[:, tr_n])
        tau_all = calibrate_ld_temperature(
            raw_branch_logliks(d_dens_ori[:, ca_ok], fit_all["p_a"], fit_all["p_b"], fit_all["p_n"]),
            ca_y_ok, fit_all["priors"],
        )

        if has_tv:
            fit_tv = fit_branch_marker_probs(d_dens_ori[tv_sub][:, tr_a], d_dens_ori[tv_sub][:, tr_b], d_dens_ori[tv_sub][:, tr_n])
            tau_tv = calibrate_ld_temperature(
                raw_branch_logliks(d_dens_ori[tv_sub][:, ca_ok], fit_tv["p_a"], fit_tv["p_b"], fit_tv["p_n"]),
                ca_y_ok, fit_tv["priors"],
            )
        else:
            fit_tv = None
            tau_tv = 0.5

        # Combined (original defining + densified TV + partial-UDG transitions) model for additive 2x2 benchmark
        d_comb_ori = np.concatenate([d_def_ori, d_dens_ori], axis=0)
        fit_comb = fit_branch_marker_probs(d_comb_ori[:, tr_a], d_comb_ori[:, tr_b], d_comb_ori[:, tr_n])
        tau_comb = calibrate_ld_temperature(
            raw_branch_logliks(d_comb_ori[:, ca_ok], fit_comb["p_a"], fit_comb["p_b"], fit_comb["p_n"]),
            ca_y_ok, fit_comb["priors"],
        )

        # Fit Role-1 calibrated <= 5% FPR thresholds per coverage slice for Experiment 3C (strictly out-of-sample)
        def _cal_fpr5_thr(mat_c: np.ndarray, fit_m: dict[str, np.ndarray], tau_m: float, frac_c: float, tag: str) -> tuple[float, float]:
            rng_c = np.random.default_rng(deterministic_seed(f"step3-cal-thr|{lid}|{tag}|{frac_c}"))
            sub_c = _downsample_draws(mat_c[:, ca_ok], frac_c, rng_c) if frac_c < 1.0 else mat_c[:, ca_ok]
            p_c = branch_posterior_from_ll(
                raw_branch_logliks(sub_c, fit_m["p_a"], fit_m["p_b"], fit_m["p_n"]),
                fit_m["priors"], tau_m,
            )
            def _thr_side(scores_s: np.ndarray, neg_m: np.ndarray) -> float:
                neg_sc = np.sort(scores_s[neg_m])
                if len(neg_sc) == 0:
                    return 0.80
                # Lowest score such that fraction of negatives >= thr is <= 0.05 (strictly above 95th percentile)
                idx_95 = int(math.ceil(0.95 * len(neg_sc)))
                return float(neg_sc[min(idx_95, len(neg_sc) - 1)]) + 1e-6
            return _thr_side(p_c[0], ca_y_ok != 0), _thr_side(p_c[1], ca_y_ok != 1)

        cal_thr_mc: dict[str, dict[str, tuple[float, float]]] = {}
        for mc_sl, mc_f in (("100pct", 1.0), ("25pct", 0.25), ("10pct", 0.10)):
            cal_thr_mc[mc_sl] = {
                "orig": _cal_fpr5_thr(d_def_ori, fit_orig, tau_orig, mc_f, "orig"),
                "dens": _cal_fpr5_thr(d_dens_ori, fit_all, tau_all, mc_f, "dens"),
                "comb": _cal_fpr5_thr(d_comb_ori, fit_comb, tau_comb, mc_f, "comb"),
            }

        loci_tested += 1

        # Precompute full native log-likelihoods for all individuals (used for relatives, comparators, and 100pct)
        ll_orig_full = raw_branch_logliks(d_def_ori, fit_orig["p_a"], fit_orig["p_b"], fit_orig["p_n"])
        ll_all_full = raw_branch_logliks(d_dens_ori, fit_all["p_a"], fit_all["p_b"], fit_all["p_n"])
        ll_comb_full = raw_branch_logliks(d_comb_ori, fit_comb["p_a"], fit_comb["p_b"], fit_comb["p_n"])
        ll_tv_full = raw_branch_logliks(d_dens_ori[tv_sub], fit_tv["p_a"], fit_tv["p_b"], fit_tv["p_n"]) if has_tv else np.zeros((3, all_mat.shape[1]))
        post_all_full = branch_posterior_from_ll(ll_all_full, fit_all["priors"], tau_all)

        # Flanking transversion matrix for copy-compatibility checks (strictly outside [start_bp, end_bp])
        f_ix = loc_flank_ix[lid]
        f_rows = [col_to_row[flank_nat_cols[int(fi)]] for fi in f_ix]
        f_mat = all_mat[f_rows] if len(f_rows) else np.zeros((0, all_mat.shape[1]), dtype=np.int8)
        f_pf = flank_p1[f_ix] if len(f_ix) else np.zeros(0, dtype=np.float64)

        # Precompute flanking compatibility for each focal-relative pair at this locus
        compat_cache: dict[tuple[int, int], tuple[bool, str]] = {}
        for spec in eval_kin_list:
            fi = spec["idx"]
            if gt_y[fi] < 0:
                continue
            for ri, rtype in spec["rels"]:
                key = (fi, ri)
                if key in compat_cache:
                    continue
                if len(f_pf) >= 10:
                    chk = flank_opposite_copy_check(f_mat[:, fi], f_mat[:, ri], f_pf, min_shared=10, max_mismatch_ratio=0.75)
                    if rtype == "PO":
                        flank_stats["po_total"] += 1
                        if chk["tested"]:
                            ratio = chk["obs_mismatch"] / max(chk["exp_unrel_mismatch"], 0.05)
                            ok = ratio <= 0.85
                        else:
                            ok = True
                        if ok:
                            flank_stats["po_compat"] += 1
                        compat_cache[key] = (ok, "po_ok" if ok else "po_anom")
                    else:
                        flank_stats["fs_total"] += 1
                        if not chk["tested"]:
                            flank_stats["fs_insuff"] += 1
                            compat_cache[key] = (False, "fs_insuff")
                        elif chk["compatible"]:
                            flank_stats["fs_compat"] += 1
                            compat_cache[key] = (True, "fs_compat")
                        else:
                            flank_stats["fs_incompat"] += 1
                            compat_cache[key] = (False, "fs_conflict")
                else:
                    if rtype == "PO":
                        flank_stats["po_total"] += 1
                        flank_stats["po_compat"] += 1
                        compat_cache[key] = (True, "po_default")
                    else:
                        flank_stats["fs_total"] += 1
                        flank_stats["fs_insuff"] += 1
                        compat_cache[key] = (False, "fs_no_flank")

        # Evaluate Experiment 3A/3B across all 5 coverage slices
        loc_slice_brier: dict[str, dict[str, list[float]]] = {sl: defaultdict(list) for sl in ("100pct", "10pct", "5pct")}
        loc_n_eval = 0

        for sl in COV_SLICES:
            frac = KEEP_FRACS[sl]
            rng = np.random.default_rng(deterministic_seed(f"step3|{lid}|{sl}"))
            d_def_sl = _downsample_draws(d_def_ori, frac, rng) if frac < 1.0 else d_def_ori
            d_dens_sl = _downsample_draws(d_dens_ori, frac, rng) if frac < 1.0 else d_dens_ori
            d_comb_sl = np.concatenate([d_def_sl, d_dens_sl], axis=0) if frac < 1.0 else d_comb_ori
            ll_orig_sl = raw_branch_logliks(d_def_sl, fit_orig["p_a"], fit_orig["p_b"], fit_orig["p_n"]) if frac < 1.0 else ll_orig_full
            ll_all_sl = raw_branch_logliks(d_dens_sl, fit_all["p_a"], fit_all["p_b"], fit_all["p_n"]) if frac < 1.0 else ll_all_full
            ll_comb_sl = raw_branch_logliks(d_comb_sl, fit_comb["p_a"], fit_comb["p_b"], fit_comb["p_n"]) if frac < 1.0 else ll_comb_full
            ll_tv_sl = (
                raw_branch_logliks(d_dens_sl[tv_sub], fit_tv["p_a"], fit_tv["p_b"], fit_tv["p_n"])
                if (has_tv and frac < 1.0) else ll_tv_full
            )

            for spec in eval_kin_list:
                fi = spec["idx"]
                y_i = int(gt_y[fi])
                if y_i < 0:
                    continue
                if sl == "nat_lt2x" and spec["cov"] >= 2.0:
                    continue
                if sl == "100pct":
                    loc_n_eval += 1
                cid = spec["comp_id"]
                rel_idxs = [ri for ri, _ in spec["rels"]]
                rel_rhos_ung = [0.5] * len(rel_idxs)
                rel_rhos_gat = [0.5 if compat_cache[(fi, ri)][0] else 0.0 for ri in rel_idxs]
                unrel_idxs = spec["unrel"]

                # Compute calibrated 3-class posteriors for all 8 methods
                p_orig_m = branch_posterior_from_ll(ll_orig_sl[:, fi:fi + 1], fit_orig["priors"], tau_orig)[:, 0]
                p_orig_kg = kin_assisted_branch_posterior(
                    ll_orig_sl[:, fi], [ll_orig_full[:, ri] for ri in rel_idxs], rel_rhos_gat, fit_orig["priors"], tau_orig,
                )
                p_tv_m = (
                    branch_posterior_from_ll(ll_tv_sl[:, fi:fi + 1], fit_tv["priors"], tau_tv)[:, 0]
                    if has_tv else fit_all["priors"].copy()
                )
                p_all_m = branch_posterior_from_ll(ll_all_sl[:, fi:fi + 1], fit_all["priors"], tau_all)[:, 0]
                p_all_ku = kin_assisted_branch_posterior(
                    ll_all_sl[:, fi], [ll_all_full[:, ri] for ri in rel_idxs], rel_rhos_ung, fit_all["priors"], tau_all,
                )
                p_all_kg = kin_assisted_branch_posterior(
                    ll_all_sl[:, fi], [ll_all_full[:, ri] for ri in rel_idxs], rel_rhos_gat, fit_all["priors"], tau_all,
                )
                p_all_un = kin_assisted_branch_posterior(
                    ll_all_sl[:, fi], [ll_all_full[:, ui] for ui in unrel_idxs], [0.5] * len(unrel_idxs), fit_all["priors"], tau_all,
                )
                p_comb_m = branch_posterior_from_ll(ll_comb_sl[:, fi:fi + 1], fit_comb["priors"], tau_comb)[:, 0]
                p_comb_kg = kin_assisted_branch_posterior(
                    ll_comb_sl[:, fi], [ll_comb_full[:, ri] for ri in rel_idxs], rel_rhos_gat, fit_comb["priors"], tau_comb,
                )
                # Layer 3 naive family union: max(focal, relatives) for A and B, renormalized
                rel_ps = [post_all_full[:, ri] for ri in rel_idxs]
                u_a = max([float(p_all_m[0])] + [float(rp[0]) for rp in rel_ps])
                u_b = max([float(p_all_m[1])] + [float(rp[1]) for rp in rel_ps])
                u_n = max(1e-6, 1.0 - max(u_a, u_b))
                s_u = u_a + u_b + u_n
                p_fam_u = np.array([u_a / s_u, u_b / s_u, u_n / s_u], dtype=np.float64)

                preds = {
                    "orig_measured": p_orig_m,
                    "orig_kin_gated": p_orig_kg,
                    "dens_tv_measured": p_tv_m,
                    "dens_all_measured": p_all_m,
                    "dens_all_kin_ungated": p_all_ku,
                    "dens_all_kin_gated": p_all_kg,
                    "dens_all_unrel_ctrl": p_all_un,
                    "comb_measured": p_comb_m,
                    "comb_kin_gated": p_comb_kg,
                    "family_union_max": p_fam_u,
                }
                for mname, pv in preds.items():
                    oh = np.zeros(3, dtype=np.float64)
                    oh[y_i] = 1.0
                    br = float(((pv - oh) ** 2).sum())
                    ll = float(-math.log(max(float(pv[y_i]), 1e-6)))
                    acc = comp_acc[(sl, mname, cid)]
                    acc[0] += br
                    acc[1] += ll
                    acc[2] += 1.0
                    score_acc[(sl, mname)].append((y_i, round(float(pv[0]), 5), round(float(pv[1]), 5), cid))
                    if sl in loc_slice_brier and mname in ("orig_measured", "dens_all_measured", "dens_all_kin_gated", "dens_all_kin_ungated"):
                        loc_slice_brier[sl][mname].append(br)

        # Summary row for this locus
        def _mn(sl_k: str, mk_k: str) -> float | None:
            v = loc_slice_brier[sl_k].get(mk_k)
            return round(float(np.mean(v)), 5) if v else None

        locus_stats.append({
            "locus_id": lid,
            "chrom": chrom,
            "n_def": len(def_rows),
            "n_dens_all": len(dmks),
            "n_dens_tv": int(dens_is_tv.sum()),
            "tau_orig": tau_orig,
            "tau_all": tau_all,
            "n_eval": loc_n_eval,
            "brier_100_orig": _mn("100pct", "orig_measured"),
            "brier_100_dens": _mn("100pct", "dens_all_measured"),
            "brier_10_orig": _mn("10pct", "orig_measured"),
            "brier_10_dens": _mn("10pct", "dens_all_measured"),
            "brier_10_kin_gat": _mn("10pct", "dens_all_kin_gated"),
            "brier_5_orig": _mn("5pct", "orig_measured"),
            "brier_5_dens": _mn("5pct", "dens_all_measured"),
            "brier_5_kin_gat": _mn("5pct", "dens_all_kin_gated"),
            "brier_5_kin_ung": _mn("5pct", "dens_all_kin_ungated"),
        })

        # Experiment 3C: Record multi-child parent ground truth & child/unrelated posteriors at 100%, 25%, 10%
        for mp in mc_parents:
            pi = mp["p_idx"]
            py = int(gt_y[pi])
            if py < 0:
                continue
            ch_ixs = mp["ch_idxs"]
            un_ixs = mp["unrel_idxs"]
            per_cov: dict[str, Any] = {}
            for mc_sl, mc_f in (("100pct", 1.0), ("25pct", 0.25), ("10pct", 0.10)):
                rng_mc = np.random.default_rng(deterministic_seed(f"step3-mc|{lid}|{mp['p_idx']}|{mc_sl}"))
                # Score children and unrelated comparators on original, densified, and combined using Role-1 <=5% FPR thresholds
                c_orig_d = _downsample_draws(d_def_ori[:, ch_ixs], mc_f, rng_mc)
                c_dens_d = _downsample_draws(d_dens_ori[:, ch_ixs], mc_f, rng_mc)
                c_comb_d = np.concatenate([c_orig_d, c_dens_d], axis=0)
                u_orig_d = _downsample_draws(d_def_ori[:, un_ixs], mc_f, rng_mc)
                u_dens_d = _downsample_draws(d_dens_ori[:, un_ixs], mc_f, rng_mc)
                u_comb_d = np.concatenate([u_orig_d, u_dens_d], axis=0)

                p_co = branch_posterior_from_ll(
                    raw_branch_logliks(c_orig_d, fit_orig["p_a"], fit_orig["p_b"], fit_orig["p_n"]),
                    fit_orig["priors"], tau_orig,
                )
                p_cd = branch_posterior_from_ll(
                    raw_branch_logliks(c_dens_d, fit_all["p_a"], fit_all["p_b"], fit_all["p_n"]),
                    fit_all["priors"], tau_all,
                )
                p_cc = branch_posterior_from_ll(
                    raw_branch_logliks(c_comb_d, fit_comb["p_a"], fit_comb["p_b"], fit_comb["p_n"]),
                    fit_comb["priors"], tau_comb,
                )
                p_ud = branch_posterior_from_ll(
                    raw_branch_logliks(u_dens_d, fit_all["p_a"], fit_all["p_b"], fit_all["p_n"]),
                    fit_all["priors"], tau_all,
                )
                p_uc = branch_posterior_from_ll(
                    raw_branch_logliks(u_comb_d, fit_comb["p_a"], fit_comb["p_b"], fit_comb["p_n"]),
                    fit_comb["priors"], tau_comb,
                )
                to_a, to_b = cal_thr_mc[mc_sl]["orig"]
                td_a, td_b = cal_thr_mc[mc_sl]["dens"]
                tc_a, tc_b = cal_thr_mc[mc_sl]["comb"]
                per_cov[mc_sl] = {
                    "ch_orig_a": [int(x >= to_a) for x in p_co[0]],
                    "ch_orig_b": [int(x >= to_b) for x in p_co[1]],
                    "ch_dens_a": [int(x >= td_a) for x in p_cd[0]],
                    "ch_dens_b": [int(x >= td_b) for x in p_cd[1]],
                    "ch_comb_a": [int(x >= tc_a) for x in p_cc[0]],
                    "ch_comb_b": [int(x >= tc_b) for x in p_cc[1]],
                    "un_dens_a": [int(x >= td_a) for x in p_ud[0]],
                    "un_dens_b": [int(x >= td_b) for x in p_ud[1]],
                    "un_comb_a": [int(x >= tc_a) for x in p_uc[0]],
                    "un_comb_b": [int(x >= tc_b) for x in p_uc[1]],
                }
            mc_records.append({
                "p_idx": pi,
                "comp_id": mp["comp_id"],
                "chrom": chrom,
                "locus_id": lid,
                "parent_y": py,
                "per_cov": per_cov,
            })

    return {
        "chrom": chrom,
        "loci_tested": loci_tested,
        "flank_stats": flank_stats,
        "slice_comp": {f"{sl}|{m}|{c}": v for (sl, m, c), v in sorted(comp_acc.items())},
        "slice_scores": {f"{sl}|{m}": v for (sl, m), v in sorted(score_acc.items())},
        "locus_stats": locus_stats,
        "mc_records": mc_records,
    }


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(toolkit_versions() == VERSIONS, "Toolkit version mismatch")
    verify(HERE / "INTEGRATED_RECOGNITION_DESIGN.md", DESIGN_PIN)
    verify(args.myf_ledger, MYF_LEDGER_PIN)
    verify(args.partition, PARTITION_PIN)
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    verify(args.akbari_release_dir / "context/akbari/people.tsv", AKBARI_PEOPLE_PIN)
    verify(args.stage_c_pairs, STAGE_C_PAIRS_PIN)

    # 1. Load Akbari people, partition, native TGENO row map, and reconciled Stage C PO/FS pairs (0 reserve!)
    part_map = {r["assay"]: (r["component"], r["role"]) for r in read_tsv(args.partition)}
    ak_people = {r["genetic_id"]: r for r in read_tsv(args.akbari_release_dir / "context/akbari/people.tsv")}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs/capture.tsv")}
    native_ind_ids = [line.split()[0] for line in (args.native_map.with_suffix(".ind")).read_text(encoding="utf-8").splitlines()]
    native_total_ind = len(native_ind_ids)
    native_ind_row = {k: int(r["source_row"]) - 1 for k, r in capture.items()}
    check(all(native_ind_ids[row] == capture[k]["genetic_id"] for k, row in native_ind_row.items()), "Native TGENO row order mismatch")

    def _is_partial_udg(gid: str) -> bool:
        r = ak_people.get(gid)
        return r is not None and r["udg"] == "partial" and r["tv_only_guard"] == "0"

    # Load reconciled Stage C PO and FS pairs (strictly non-reserve verified!)
    po_pairs: list[tuple[str, str]] = []
    fs_pairs: list[tuple[str, str]] = []
    with gzip.open(args.stage_c_pairs, "rt", encoding="utf-8") as gz:
        for r in csv.DictReader(gz, delimiter="\t"):
            a, b, cls = r["a"], r["b"], r["class"]
            check(part_map[a][1] != "reserve" and part_map[b][1] != "reserve", "Reserve individual found in Stage C pairs")
            if cls == "PO":
                po_pairs.append((a, b))
            elif cls == "FS":
                fs_pairs.append((a, b))

    # Build kin neighbor map among partial-UDG non-reserve individuals
    rel_adj: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for a, b in po_pairs:
        if _is_partial_udg(a) and _is_partial_udg(b) and a in native_ind_row and b in native_ind_row:
            rel_adj[a].append((b, "PO"))
            rel_adj[b].append((a, "PO"))
    for a, b in fs_pairs:
        if _is_partial_udg(a) and _is_partial_udg(b) and a in native_ind_row and b in native_ind_row:
            rel_adj[a].append((b, "FS"))
            rel_adj[b].append((a, "FS"))

    eval_kin_ids = sorted(rel_adj)
    eval_comps = {part_map[g][0] for g in eval_kin_ids}

    # Resolve multi-child parents from reconciled Stage C PO/FS topology (strictly matching Stage C!)
    ak_shared = set()
    with (args.akbari_release_dir / "context/akbari/shared.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ak_shared.add(tuple(sorted((r["a"], r["b"]))))
    sex_by_id = {g: ak_people[g]["sex"] for g in ak_people}
    ped = resolve_nuclear_pedigrees(po_pairs, fs_pairs, sex_by_id, ak_shared)
    # Keep multi-child parents where parent and >= 2 children are partial-UDG and in native TGENO
    mc_parents_raw: list[tuple[str, list[str]]] = []
    for pid, chs in sorted(ped["multi_child_parents"].items()):
        if not (_is_partial_udg(pid) and pid in native_ind_row):
            continue
        p_chs = [c for c in chs if _is_partial_udg(c) and c in native_ind_row]
        if len(p_chs) >= 2:
            mc_parents_raw.append((pid, p_chs))
            eval_comps.add(part_map[pid][0])
            for c in p_chs:
                eval_comps.add(part_map[c][0])

    # Strictly disjoint Role 0 (train) and Role 1 (cal) partial-UDG test reps (0 overlap with eval_comps, 0 reserve!)
    train_ids: list[str] = []
    cal_ids: list[str] = []
    unrel_by_reg: dict[str, list[str]] = defaultdict(list)
    for gid, (comp, prole) in sorted(part_map.items()):
        if prole == "reserve" or comp in eval_comps:
            continue
        if not (_is_partial_udg(gid) and gid in native_ind_row):
            continue
        if prole == "test":
            r_split = ak_lib.role("akbari", comp)
            if r_split == 0:
                train_ids.append(gid)
            elif r_split == 1:
                cal_ids.append(gid)
            else:
                unrel_by_reg[ak_people[gid]["region"]].append(gid)

    # Assign deterministic same-region unrelated comparators (from Role 2 disjoint pool) for every eval focal & mc parent
    rng_u = np.random.default_rng(deterministic_seed("step3-integrated-rec|unrel-assign"))
    eval_unrel_map: dict[str, list[str]] = {}
    used_unrel: set[str] = set()
    for g in eval_kin_ids:
        reg = ak_people[g]["region"]
        pool = unrel_by_reg[reg]
        k = len(rel_adj[g])
        picks = [pool[int(i)] for i in rng_u.choice(len(pool), size=min(k, len(pool)), replace=False)]
        eval_unrel_map[g] = picks
        used_unrel.update(picks)

    mc_unrel_map: dict[str, list[str]] = {}
    for pid, p_chs in mc_parents_raw:
        reg = ak_people[pid]["region"]
        pool = unrel_by_reg[reg]
        picks = [pool[int(i)] for i in rng_u.choice(len(pool), size=min(len(p_chs), len(pool)), replace=False)]
        mc_unrel_map[pid] = picks
        used_unrel.update(picks)

    all_ind_ids = sorted(set(train_ids) | set(cal_ids) | set(eval_kin_ids) | {p for p, _ in mc_parents_raw} | {c for _, cs in mc_parents_raw for c in cs} | used_unrel)
    ind_to_idx = {g: i for i, g in enumerate(all_ind_ids)}
    all_ind_src_rows = [native_ind_row[g] for g in all_ind_ids]

    comp_to_int: dict[str, int] = {}
    def _cid(g: str) -> int:
        cs = part_map[g][0]
        if cs not in comp_to_int:
            comp_to_int[cs] = len(comp_to_int)
        return comp_to_int[cs]

    eval_kin_specs = [
        {
            "idx": ind_to_idx[g],
            "comp_id": _cid(g),
            "cov": float(ak_people[g]["mean_coverage"]),
            "rels": [(ind_to_idx[r], rt) for r, rt in sorted(rel_adj[g])],
            "unrel": [ind_to_idx[u] for u in eval_unrel_map[g]],
        }
        for g in eval_kin_ids
    ]
    mc_parent_specs = [
        {
            "p_idx": ind_to_idx[pid],
            "comp_id": _cid(pid),
            "ch_idxs": [ind_to_idx[c] for c in p_chs],
            "unrel_idxs": [ind_to_idx[u] for u in mc_unrel_map[pid]],
        }
        for pid, p_chs in mc_parents_raw
    ]

    # 2. Load 45-panel Atlas reference allele freqs (p_ref on shared TVs) + native map indices
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    ref_rows = np.array([data.cohort.members[i].panel_row for i in data.cohort.reference], dtype=np.int64)
    minor_by_col: dict[int, int] = {}
    p_first_by_col: dict[int, float] = {}
    for c in CHROMS:
        for v in reference_markers(data.packed, ref_rows, data.tv[c], data.positions, data.regions):
            minor_by_col[int(v.col)] = int(v.minor_draw)
            p_first_by_col[int(v.col)] = float(v.maf if v.minor_draw == 1 else (1.0 - v.maf))
    del data

    # Map native TGENO columns by (chrom, bp) and shared historical 1240K TVs for flanking checks
    hist_by_key: dict[tuple[bytes, bytes, bytes, bytes, bytes], int] = {}
    with args.markers_snp.open("rb") as f:
        for col, line in enumerate(f):
            sid, cs, _, bp, a, b = line.split()
            if 1 <= int(cs) <= 22:
                hist_by_key[(sid, cs, bp, a, b)] = col

    native_by_cbp: dict[tuple[int, int], int] = {}
    flank_tv_by_chrom: dict[int, list[tuple[int, int, float, float]]] = {c: [] for c in CHROMS}
    with args.native_map.open("rb") as f:
        for nat_col, line in enumerate(f):
            sid, cs, cm, bp, a, b = line.split()
            ci = int(cs)
            if not (1 <= ci <= 22):
                continue
            bpi = int(bp)
            native_by_cbp[(ci, bpi)] = nat_col
            hcol = hist_by_key.get((sid, cs, bp, a, b))
            if hcol is not None and hcol in p_first_by_col:
                flank_tv_by_chrom[ci].append((nat_col, bpi, float(cm) * 100.0, p_first_by_col[hcol]))

    # 3. Assemble the 71 densified loci with their primary definition and oriented Stage D non-palindromic markers
    with gzip.open(args.myf_ledger, "rt", encoding="utf-8") as f:
        myf = json.loads(f.read())
    t2b_union = {}
    for dname in ("AB|real", "BA|real"):
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in myf[dname][tier]:
                t2b_union.setdefault(r["id"], r)

    dens_loci_rows = read_tsv(args.dens_loci)
    dens_mk_by_loc: dict[str, list[dict[str, str]]] = defaultdict(list)
    with gzip.open(args.dens_markers, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["passed"] == "1" and r["non_palindromic"] == "1":
                dens_mk_by_loc[r["locus_id"]].append(r)

    ab_full = {r["id"]: r for r in read_tsv(HERE / "akbari_branches.tsv")}
    ab_part = {r["id"]: r for r in read_tsv(HERE / "akbari_partial_branches.tsv")}
    rep_ids = {rid for rid, row in {**ab_full, **ab_part}.items() if row["prediction_pass"] == "1" or row["competition_pass"] == "1"}

    loci_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for lr in dens_loci_rows:
        lid = lr["locus_id"]
        c = int(lr["chrom"])
        lo, hi = int(lr["start_bp"]), int(lr["end_bp"])
        mks = dens_mk_by_loc[lid]
        def_counts = Counter(m["def_id"] for m in mks)
        prim_id = sorted(def_counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        r_p = t2b_union[prim_id]

        # Build shared defining markers on native map for prim_id
        def _keep_shared(cols_l, bps_l, sts_l):
            nc_out, fs_out = [], []
            for col, bp, st in zip(cols_l, bps_l, sts_l, strict=True):
                if (c, int(bp)) in native_by_cbp and int(col) in minor_by_col:
                    nc_out.append(native_by_cbp[(c, int(bp))])
                    fs_out.append(int(int(st) == minor_by_col[int(col)]))
            return nc_out, fs_out

        nc_c, fs_c = _keep_shared(r_p["core_cols"], r_p["core_bp"], r_p["core_states"])
        nc_a, fs_a = _keep_shared(r_p["ext_a_cols"], r_p["ext_a_bp"], r_p["ext_a_states"])
        nc_b, fs_b = _keep_shared(r_p["ext_b_cols"], r_p["ext_b_bp"], r_p["ext_b_states"])
        if not (nc_c and nc_a and nc_b):
            continue

        # Orient secondary def_ids strictly from ancient defining overlap (exact Step 2 rule)
        prim_a_set = set(zip(r_p["ext_a_cols"], r_p["ext_a_states"]))
        prim_b_set = set(zip(r_p["ext_b_cols"], r_p["ext_b_states"]))
        sec_ori: dict[str, int | None] = {prim_id: 1}
        for rid in sorted(rep_ids):
            if rid == prim_id or int(t2b_union[rid]["chrom"]) != c:
                continue
            rs = t2b_union[rid]
            if int(rs["span_bp"][0]) <= hi and int(rs["span_bp"][1]) >= lo:
                sa = set(zip(rs["ext_a_cols"], rs["ext_a_states"]))
                sb = set(zip(rs["ext_b_cols"], rs["ext_b_states"]))
                sc_same = len(sa & prim_a_set) + len(sb & prim_b_set)
                sc_flip = len(sa & prim_b_set) + len(sb & prim_a_set)
                sec_ori[rid] = 1 if sc_same > sc_flip else (-1 if sc_flip > sc_same else None)

        by_bp: dict[int, dict[str, Any]] = {}
        for m in mks:
            ori = sec_ori.get(m["def_id"])
            if ori is None:
                continue
            bp = int(m["bp"])
            if (c, bp) not in native_by_cbp:
                continue
            if bp in by_bp and m["def_id"] != prim_id:
                continue
            by_bp[bp] = {
                "bp": bp,
                "native_col": native_by_cbp[(c, bp)],
                "eff_sign": int(m["sign"]) * ori,
                "is_tv": m["arm"] == "tv",
            }
        loci_by_chrom[c].append({
            "locus_id": lid,
            "chrom": c,
            "start_bp": lo,
            "end_bp": hi,
            "prim_id": prim_id,
            "def_native_cols": nc_c + nc_a + nc_b,
            "def_first_states": fs_c + fs_a + fs_b,
            "def_counts": [len(nc_c), len(nc_a), len(nc_b)],
            "dens_markers": [by_bp[p] for p in sorted(by_bp)],
        })

    # 4. Dispatch per-chromosome workers + byte-identical chr21,22 serial check
    STATE.clear()
    STATE.update(
        native_geno=args.native_map.with_suffix(".geno"),
        native_total_ind=native_total_ind,
        all_ind_src_rows=all_ind_src_rows,
        train_idx=np.array([ind_to_idx[g] for g in train_ids], dtype=np.int64),
        cal_idx=np.array([ind_to_idx[g] for g in cal_ids], dtype=np.int64),
        eval_kin_specs=eval_kin_specs,
        mc_parent_specs=mc_parent_specs,
        loci_by_chrom=dict(loci_by_chrom),
        flank_tv_by_chrom=flank_tv_by_chrom,
    )

    with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        res_by_c = dict(zip(CHROMS, pool.map(_score_chrom, CHROMS), strict=True))

    serial_digests = {}
    for sc in (21, 22):
        ep = canonical(res_by_c[sc])
        es = canonical(_score_chrom(sc))
        check(ep == es, f"Worker-count determinism failed on chr{sc}")
        serial_digests[str(sc)] = sha256(es).hexdigest()

    # 5. Aggregate Experiment 3A/3B component-equalized metrics, AUC, <=5% FPR recall, and opposite-branch errors
    agg_comp: dict[tuple[str, str, int], list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0])
    agg_scores: dict[tuple[str, str], list[tuple[int, float, float, int]]] = defaultdict(list)
    flank_tot = Counter()
    all_locus_stats = []
    all_mc_records = []
    total_loci_tested = 0
    for c in CHROMS:
        rc = res_by_c[c]
        total_loci_tested += rc["loci_tested"]
        if "flank_stats" in rc:
            flank_tot.update(rc["flank_stats"])
        for k, v in rc["slice_comp"].items():
            sl, m, cid_s = k.split("|")
            acc = agg_comp[(sl, m, int(cid_s))]
            acc[0] += v[0]; acc[1] += v[1]; acc[2] += v[2]
        for k, v in rc["slice_scores"].items():
            sl, m = k.split("|")
            agg_scores[(sl, m)].extend(v)
        all_locus_stats.extend(rc["locus_stats"])
        all_mc_records.extend(rc["mc_records"])

    summary_slices: dict[str, Any] = {}
    summary_tsv_rows: list[list[Any]] = []
    for sl in COV_SLICES:
        sl_out: dict[str, Any] = {"methods": {}, "contrasts": {}}
        by_m_comp: dict[str, dict[int, tuple[float, float, int]]] = {m: {} for m in METHODS}
        for m in METHODS:
            for (sl_k, m_k, cid), (bs, ls, cnt) in agg_comp.items():
                if sl_k == sl and m_k == m and cnt > 0:
                    by_m_comp[m][cid] = (bs, ls, int(cnt))
            sc_list = agg_scores.get((sl, m), [])
            if not sc_list or not by_m_comp[m]:
                continue
            ys = np.array([x[0] for x in sc_list], dtype=np.int8)
            pa = np.array([x[1] for x in sc_list], dtype=np.float64)
            pb = np.array([x[2] for x in sc_list], dtype=np.float64)

            # Component-equalized Brier and log-loss
            b_ce = float(np.mean([v[0] / v[2] for v in by_m_comp[m].values()]))
            l_ce = float(np.mean([v[1] / v[2] for v in by_m_comp[m].values()]))
            # Branch A vs B AUC (among true A or B carriers)
            ab_m = (ys == 0) | (ys == 1)
            auc_ab = binary_roc_auc(pa[ab_m] - pb[ab_m], (ys[ab_m] == 0).astype(np.int8)) if ab_m.any() else float("nan")
            # Macro one-vs-rest branch AUC (average of A vs non-A and B vs non-B)
            auc_a = binary_roc_auc(pa, (ys == 0).astype(np.int8))
            auc_b = binary_roc_auc(pb, (ys == 1).astype(np.int8))
            auc_ovr = 0.5 * (auc_a + auc_b) if (math.isfinite(auc_a) and math.isfinite(auc_b)) else float("nan")
            # Recall at <= 5% FPR (macro average across A vs non-A and B vs non-B)
            rec_a, fpr_a = recall_at_max_fpr(pa, (ys == 0).astype(np.int8), max_fpr=0.05)
            rec_b, fpr_b = recall_at_max_fpr(pb, (ys == 1).astype(np.int8), max_fpr=0.05)
            rec_5 = 0.5 * (rec_a + rec_b) if (math.isfinite(rec_a) and math.isfinite(rec_b)) else float("nan")
            # High-confidence (P >= 0.80) true branch recall & false-positive / opposite-branch error rate
            call_a = pa >= 0.80
            call_b = pb >= 0.80
            n_true_br = int((ys == 0).sum() + (ys == 1).sum())
            n_hit_br = int((call_a & (ys == 0)).sum() + (call_b & (ys == 1)).sum())
            n_opp_err = int((call_a & (ys == 1)).sum() + (call_b & (ys == 0)).sum())
            n_noncar_fp = int(((call_a | call_b) & (ys == 2)).sum())
            n_noncar = int((ys == 2).sum())

            m_rec = {
                "n_comps": len(by_m_comp[m]),
                "n_trials": len(ys),
                "n_branch_carriers": n_true_br,
                "brier_comp_eq": round(b_ce, 6),
                "ll_comp_eq": round(l_ce, 6),
                "auc_a_vs_b": round(auc_ab, 5) if math.isfinite(auc_ab) else None,
                "auc_ovr_macro": round(auc_ovr, 5) if math.isfinite(auc_ovr) else None,
                "recall_at_5pct_fpr": round(rec_5, 5) if math.isfinite(rec_5) else None,
                "p80_carrier_recall": round(n_hit_br / n_true_br, 5) if n_true_br else None,
                "p80_opp_branch_err": round(n_opp_err / n_true_br, 5) if n_true_br else None,
                "p80_noncarrier_fpr": round(n_noncar_fp / n_noncar, 5) if n_noncar else None,
            }
            sl_out["methods"][m] = m_rec
            summary_tsv_rows.append([
                sl, m, m_rec["n_comps"], m_rec["n_trials"], m_rec["n_branch_carriers"],
                m_rec["brier_comp_eq"], m_rec["ll_comp_eq"], m_rec["auc_a_vs_b"],
                m_rec["auc_ovr_macro"], m_rec["recall_at_5pct_fpr"],
                m_rec["p80_carrier_recall"], m_rec["p80_opp_branch_err"], m_rec["p80_noncarrier_fpr"],
            ])

        # Key paired component-clustered bootstrap contrasts
        contrast_pairs = [
            ("dens_all_measured", "orig_measured"),
            ("comb_measured", "orig_measured"),
            ("comb_kin_gated", "orig_measured"),
            ("comb_kin_gated", "comb_measured"),
            ("comb_kin_gated", "orig_kin_gated"),
            ("dens_all_kin_gated", "dens_all_measured"),
            ("dens_all_kin_gated", "dens_all_kin_ungated"),
            ("dens_all_kin_gated", "dens_all_unrel_ctrl"),
            ("dens_all_kin_gated", "orig_measured"),
            ("dens_all_kin_gated", "orig_kin_gated"),
            ("orig_kin_gated", "orig_measured"),
            ("dens_all_unrel_ctrl", "dens_all_measured"),
        ]
        for ma_n, mb_n in contrast_pairs:
            common = sorted(set(by_m_comp[ma_n]) & set(by_m_comp[mb_n]))
            if len(common) < 3:
                continue
            bc = {c: (by_m_comp[ma_n][c][0], by_m_comp[mb_n][c][0], by_m_comp[ma_n][c][2]) for c in common}
            lc = {c: (by_m_comp[ma_n][c][1], by_m_comp[mb_n][c][1], by_m_comp[ma_n][c][2]) for c in common}
            bb = component_cluster_bootstrap_diff(bc, n_boot=1000, seed_label=f"step3|{sl}|{ma_n}|vs|{mb_n}|brier")
            lb = component_cluster_bootstrap_diff(lc, n_boot=1000, seed_label=f"step3|{sl}|{ma_n}|vs|{mb_n}|ll")
            sl_out["contrasts"][f"{ma_n}_vs_{mb_n}"] = {
                "n_comps": len(common),
                "brier_pct": round(float(bb["comp_eq_rel_pct"]), 3),
                "brier_p": round(float(bb["p_a_lt_b"]), 5),
                "brier_wins": f"{int(bb['comp_wins_a'])}/{len(common)}",
                "ll_pct": round(float(lb["comp_eq_rel_pct"]), 3),
                "ll_p": round(float(lb["p_a_lt_b"]), 5),
                "ll_wins": f"{int(lb['comp_wins_a'])}/{len(common)}",
            }
        summary_slices[sl] = sl_out

    # 6. Aggregate Experiment 3C: Multi-chromosome parental pattern recovery (parents carrying >= 2 distinct-chrom branches)
    by_parent: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for rec in all_mc_records:
        by_parent[rec["p_idx"]].append(rec)

    mc_summary: dict[str, Any] = {}
    for mc_sl in ("100pct", "25pct", "10pct"):
        comp_metrics: dict[int, dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
        n_qual_parents = 0
        for pi, recs in sorted(by_parent.items()):
            # Carrier loci of this parent (parent_y in {0, 1}) across distinct chromosomes
            car_by_c: dict[int, list[dict[str, Any]]] = defaultdict(list)
            non_car_recs = []
            for r in recs:
                if r["parent_y"] in (0, 1):
                    car_by_c[r["chrom"]].append(r)
                else:
                    non_car_recs.append(r)
            if len(car_by_c) < 2:
                continue
            n_qual_parents += 1
            cid = recs[0]["comp_id"]
            k_ch = len(recs[0]["per_cov"][mc_sl]["ch_orig_a"])

            # For each distinct chromosome carrying a parental branch, check recovery under Role-1 <=5% FPR call
            def _chr_hit_counts(mode_key: str) -> tuple[float, int, float]:
                ch_chrom_hits = [0] * k_ch
                union_chrom_hits = 0
                for c_k, c_recs in car_by_c.items():
                    any_u = False
                    ch_any = [False] * k_ch
                    for r in c_recs:
                        side = "a" if r["parent_y"] == 0 else "b"
                        calls = r["per_cov"][mc_sl][f"{mode_key}_{side}"]
                        for ki, cv in enumerate(calls):
                            if cv == 1:
                                ch_any[ki] = True
                                any_u = True
                    for ki in range(k_ch):
                        if ch_any[ki]:
                            ch_chrom_hits[ki] += 1
                    if any_u:
                        union_chrom_hits += 1
                s_single = float(np.mean([1.0 if h >= 2 else 0.0 for h in ch_chrom_hits]))
                s_union = 1 if union_chrom_hits >= 2 else 0
                frac_u = float(union_chrom_hits / len(car_by_c))
                return s_single, s_union, frac_u

            s1_o, su_o, fu_o = _chr_hit_counts("ch_orig")
            s1_d, su_d, fu_d = _chr_hit_counts("ch_dens")
            s1_c, su_c, fu_c = _chr_hit_counts("ch_comb")
            s1_u, su_u, fu_u = _chr_hit_counts("un_dens")
            s1_uc, su_uc, fu_uc = _chr_hit_counts("un_comb")

            fp_ch_d = fp_ch_c = fp_un_d = fp_un_c = fp_den = 0
            for r in non_car_recs:
                fp_den += 1
                if any(v == 1 for v in r["per_cov"][mc_sl]["ch_dens_a"] + r["per_cov"][mc_sl]["ch_dens_b"]):
                    fp_ch_d += 1
                if any(v == 1 for v in r["per_cov"][mc_sl]["ch_comb_a"] + r["per_cov"][mc_sl]["ch_comb_b"]):
                    fp_ch_c += 1
                if any(v == 1 for v in r["per_cov"][mc_sl]["un_dens_a"] + r["per_cov"][mc_sl]["un_dens_b"]):
                    fp_un_d += 1
                if any(v == 1 for v in r["per_cov"][mc_sl]["un_comb_a"] + r["per_cov"][mc_sl]["un_comb_b"]):
                    fp_un_c += 1

            cm = comp_metrics[cid]
            cm["single_orig_ge2"].append(s1_o)
            cm["union_orig_ge2"].append(float(su_o))
            cm["single_dens_ge2"].append(s1_d)
            cm["union_dens_ge2"].append(float(su_d))
            cm["single_comb_ge2"].append(s1_c)
            cm["union_comb_ge2"].append(float(su_c))
            cm["unrel_single_dens_ge2"].append(s1_u)
            cm["unrel_union_dens_ge2"].append(float(su_u))
            cm["unrel_union_comb_ge2"].append(float(su_uc))
            cm["frac_chroms_union_orig"].append(fu_o)
            cm["frac_chroms_union_dens"].append(fu_d)
            cm["frac_chroms_union_comb"].append(fu_c)
            cm["frac_chroms_union_unrel"].append(fu_u)
            cm["frac_chroms_union_unrel_comb"].append(fu_uc)
            if fp_den > 0:
                cm["noncar_fp_union_dens"].append(fp_ch_d / fp_den)
                cm["noncar_fp_union_comb"].append(fp_ch_c / fp_den)
                cm["noncar_fp_unrel_dens"].append(fp_un_d / fp_den)
                cm["noncar_fp_unrel_comb"].append(fp_un_c / fp_den)

        comp_eq = {}
        for metric_k in (
            "single_orig_ge2", "union_orig_ge2",
            "single_dens_ge2", "union_dens_ge2",
            "single_comb_ge2", "union_comb_ge2",
            "unrel_single_dens_ge2", "unrel_union_dens_ge2", "unrel_union_comb_ge2",
            "frac_chroms_union_orig", "frac_chroms_union_dens", "frac_chroms_union_comb",
            "frac_chroms_union_unrel", "frac_chroms_union_unrel_comb",
            "noncar_fp_union_dens", "noncar_fp_union_comb",
            "noncar_fp_unrel_dens", "noncar_fp_unrel_comb",
        ):
            vals = [float(np.mean(cm[metric_k])) for cm in comp_metrics.values() if cm[metric_k]]
            comp_eq[metric_k] = round(float(np.mean(vals)), 5) if vals else None
        mc_summary[mc_sl] = {
            "n_qualifying_parents": n_qual_parents,
            "n_components": len(comp_metrics),
            "comp_eq": comp_eq,
        }

    # 7. Write compact TSVs, archived trial ledger, and summary JSON
    args.out.mkdir(parents=True, exist_ok=True)
    sum_tsv = args.out / "integrated_recognition_summary.tsv"
    with sum_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "slice", "method", "n_comps", "n_trials", "n_branch_carriers",
            "brier_comp_eq", "ll_comp_eq", "auc_a_vs_b", "auc_ovr_macro",
            "recall_at_5pct_fpr", "p80_carrier_recall", "p80_opp_branch_err", "p80_noncarrier_fpr",
        ])
        for row in summary_tsv_rows:
            w.writerow(row)

    loci_tsv = args.out / "integrated_recognition_loci.tsv"
    loc_cols = [
        "locus_id", "chrom", "n_def", "n_dens_all", "n_dens_tv", "tau_orig", "tau_all", "n_eval",
        "brier_100_orig", "brier_100_dens", "brier_10_orig", "brier_10_dens", "brier_10_kin_gat",
        "brier_5_orig", "brier_5_dens", "brier_5_kin_gat", "brier_5_kin_ung",
    ]
    with loci_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(loc_cols)
        for r in sorted(all_locus_stats, key=lambda x: (x["chrom"], x["locus_id"])):
            w.writerow([r[k] if r[k] is not None else "" for k in loc_cols])

    trials_gz = args.out / "recognition_trials.json.gz"
    with gzip.GzipFile(trials_gz, mode="wb", compresslevel=6, mtime=0) as raw_gz:
        raw_gz.write(canonical({"locus_stats": all_locus_stats, "mc_summary": mc_summary, "summary_slices": summary_slices}) + b"\n")

    summary = {
        "design_sha256": DESIGN_PIN,
        "inputs": {
            "catalog": catalog_pins(),
            "myf_ledger_sha256": MYF_LEDGER_PIN,
            "partition_sha256": PARTITION_PIN,
            "native_map_sha256": NATIVE_MAP_PIN,
            "intake_sha256": INTAKE_PIN,
            "akbari_people_sha256": AKBARI_PEOPLE_PIN,
            "stage_c_pairs_sha256": STAGE_C_PAIRS_PIN,
        },
        "versions": {
            **VERSIONS,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "reserve_spent": 0,
        "cohorts": {
            "train_role0_partial_udg": len(train_ids),
            "cal_role1_partial_udg": len(cal_ids),
            "eval_kin_partial_udg": len(eval_kin_ids),
            "eval_kin_components": len({spec["comp_id"] for spec in eval_kin_specs}),
            "eval_nat_lt2x": sum(1 for spec in eval_kin_specs if spec["cov"] < 2.0),
            "mc_parents_partial_udg": len(mc_parents_raw),
            "loci_tested": total_loci_tested,
        },
        "flank_gating_stats": dict(sorted(flank_tot.items())),
        "serial_determinism": serial_digests,
        "experiment_3ab_slices": summary_slices,
        "experiment_3c_multichrom": mc_summary,
        "archive": {
            "summary_tsv": {"bytes": sum_tsv.stat().st_size, "sha256": file_sha256(sum_tsv), "rows": len(summary_tsv_rows)},
            "loci_tsv": {"bytes": loci_tsv.stat().st_size, "sha256": file_sha256(loci_tsv), "rows": len(all_locus_stats)},
            "trials_json_gz": {"bytes": trials_gz.stat().st_size, "sha256": file_sha256(trials_gz)},
        },
        "runtime_s": round(time.monotonic() - started, 2),
    }
    (args.out / "integrated_recognition.json").write_bytes(canonical(summary) + b"\n")
    s10 = summary_slices["10pct"]["contrasts"]
    s5 = summary_slices["5pct"]["contrasts"]
    print(
        f"Step 3 done in {summary['runtime_s']}s | loci={total_loci_tested}, eval_kin={len(eval_kin_ids)} | "
        f"10pct dens vs orig: {s10.get('dens_all_measured_vs_orig_measured', {}).get('brier_pct')}% | "
        f"5pct kin_gat vs dens: {s5.get('dens_all_kin_gated_vs_dens_all_measured', {}).get('brier_pct')}% | "
        f"5pct kin_gat vs orig: {s5.get('dens_all_kin_gated_vs_orig_measured', {}).get('brier_pct')}%",
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "release-dir", "panel-dir", "markers-snp", "akbari-release-dir",
        "source", "native-map", "partition", "stage-c-pairs",
        "myf-ledger", "dens-loci", "dens-markers", "out",
    ):
        ap.add_argument("--" + name, required=True, type=Path)
    ap.add_argument("--workers", type=int, default=12)
    run(ap.parse_args())
