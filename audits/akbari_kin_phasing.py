"""Stage C: Akbari first-degree pedigree resolution, UDG transition calibration,
independent KIN_REPAIR Module C1 replication, and Mendelian Tier 2B branch phasing.

See AKBARI_KIN_PHASING_DESIGN.md. All 1,637 Akbari reserve groups are excluded before
scoring any pedigree, transition, repair, or branch-phasing statistic.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
import io
import json
import math
import multiprocessing
import os
from pathlib import Path
import platform
import time

import numpy as np
import scipy

from pattern_atlas.adapters.discovery import (
    file_sha256,
    load_packed_panel,
    read_tsv,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, VERSIONS
from pattern_atlas.models.kin_repair import (
    bernoulli_brier,
    bernoulli_logloss,
    component_cluster_bootstrap_diff,
    coparent_conditioned_parent_posterior,
    exchangeable_parent_posterior,
)
from pattern_atlas.models.pedigree_phasing import (
    classify_first_degree,
    resolve_nuclear_pedigrees,
    sample_component_excluded_controls,
    score_po_pair_branch_cosegregation,
    score_trio_branch_transmissions,
    trio_deamination_counts,
    window_mismatch_stats,
)
from pattern_atlas.models.recognition import polarize_minor_draws
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws
from pattern_atlas.research.akbari import canonical, check, verify
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "46bc5e345c336591e1d5206bb0e24f001f3a5a0e86073d1fc94212ba4f2e131d"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
AKBARI_SHARED_PIN = "e452fcacd70b5a4fba52ec5f17b9112286ed361cadee3bdeab3e56072a5363dc"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
SURVEY_PIN = "e473e0b0e98e00b484f8cdf54d0f1e5d236eb8f966a437ca47344068f0a9980a"

TV_PAIRS = frozenset({b"AC", b"AT", b"CA", b"CG", b"GC", b"GT", b"TA", b"TG"})
MAF_EDGES = (0.005, 0.02, 0.05, 0.15)
MAF_LABELS = ("[0,0.005)", "[0.005,0.02)", "[0.02,0.05)", "[0.05,0.15)", "[0.15,0.50]")
MUT_LABELS = ("tv", "ti_deam_CT_GA", "ti_non_deam_TC_AG")

STATE: dict = {}


def _shared_all_markers(native_path: Path, hist_path: Path) -> dict[int, list[tuple]]:
    """Return {chrom: [(col, bp, cm, a_byte, b_byte, is_tv), ...]} for all 711,580 shared markers."""
    avail: set[tuple[bytes, bytes, bytes, bytes, bytes]] = set()
    with native_path.open("rb") as f:
        for line in f:
            sid, c, _, bp, a, b = line.split()
            if 1 <= int(c) <= 22:
                avail.add((sid, c, bp, a, b))
    by_chrom: dict[int, list[tuple]] = {c: [] for c in CHROMS}
    total = 0
    total_tv = 0
    with hist_path.open("rb") as f:
        for i, line in enumerate(f):
            sid, c, cm, bp, a, b = line.split()
            ci = int(c)
            if 1 <= ci <= 22 and (sid, c, bp, a, b) in avail:
                is_tv = (a + b) in TV_PAIRS
                by_chrom[ci].append((i, int(bp), float(cm) * 100.0, a, b, is_tv))
                total += 1
                total_tv += int(is_tv)
    check(total == 711580 and total_tv == 139195, f"Shared map counts changed: {total}, {total_tv}")
    return by_chrom


def _cov_bin(cov: float) -> str:
    if cov < 2.0:
        return "<2x"
    if cov < 5.0:
        return "2-5x"
    if cov < 10.0:
        return "5-10x"
    return ">=10x"


def _udg_bucket(udg: str, guard: str) -> str:
    if guard == "1":
        return "tv_only_guard"
    if udg == "USER":
        return "USER"
    if udg == "USER,partial":
        return "USER,partial"
    if udg == "partial":
        return "partial"
    return "other"


def _compute_ref_stats_chrom(chrom: int) -> dict:
    """Compute reference allele-1 freq, minor orientation, mut_class, and maf_bin on one chromosome."""
    s = STATE
    mks = s["shared_by_chrom"][chrom]
    cols = np.array([m[0] for m in mks], dtype=np.int64)
    bps = np.array([m[1] for m in mks], dtype=np.int64)
    cms = np.array([m[2] for m in mks], dtype=np.float64)
    is_tv = np.array([m[5] for m in mks], dtype=bool)
    a_arr = [m[3] for m in mks]
    b_arr = [m[4] for m in mks]

    # Reference single draws from Atlas reference (2,069 people)
    ref_d = single_draws(unpack_dosage(s["atlas_packed"], s["ref_rows"], cols))  # (N_ref, M)
    n_obs = (ref_d >= 0).sum(axis=0).astype(np.float64)
    n_one = (ref_d == 1).sum(axis=0).astype(np.float64)
    p1 = (n_one + 0.5) / (n_obs + 1.0)
    # In single_draws (unpack_dosage): dosage 2 -> draw 1 = first allele `a`; dosage 0 -> draw 0 = second allele `b`
    minor_draw = (p1 <= 0.5).astype(np.int8)
    maf = np.where(minor_draw == 1, p1, 1.0 - p1)
    # Determine major and minor nucleotide for deamination class
    mut_class = np.zeros(len(mks), dtype=np.int8)
    for j in range(len(mks)):
        if is_tv[j]:
            mut_class[j] = 0
        else:
            # draw 1 corresponds to allele a (first assay allele); draw 0 corresponds to allele b
            maj_nt = b_arr[j] if minor_draw[j] == 1 else a_arr[j]
            min_nt = a_arr[j] if minor_draw[j] == 1 else b_arr[j]
            # Deamination converts C -> T or G -> A
            if (maj_nt == b"C" and min_nt == b"T") or (maj_nt == b"G" and min_nt == b"A"):
                mut_class[j] = 1
            else:
                mut_class[j] = 2

    maf_bin = np.digitize(maf, MAF_EDGES).astype(np.int8)  # 0..4

    # Unpack the Akbari kin-graph individuals on this chromosome (TV only for Phase 1 window stats)
    tv_loc = np.flatnonzero(is_tv)
    tv_cols = cols[tv_loc]
    tv_bps = bps[tv_loc]
    tv_p1 = p1[tv_loc]
    tv_win_ids = chrom * 1000 + (tv_bps // 15_000_000)

    kin_tv_d = single_draws(unpack_dosage(s["ak_packed"], s["kin_ak_rows"], tv_cols))  # (N_kin, M_tv)

    return {
        "chrom": chrom,
        "cols": cols,
        "bps": bps,
        "cms": cms,
        "is_tv": is_tv,
        "p1": p1,
        "minor_draw": minor_draw,
        "maf": maf,
        "mut_class": mut_class,
        "maf_bin": maf_bin,
        "tv_p1": tv_p1,
        "tv_win_ids": tv_win_ids,
        "kin_tv_d": kin_tv_d,
    }


def _score_chrom_phase2(chrom: int) -> dict:
    """Phase 2 per-chromosome: UDG transition calibration, KIN_REPAIR Module C1, and Tier 2B phasing."""
    s = STATE
    meta = s["ref_meta"][chrom]
    cols = meta["cols"]
    cms = meta["cms"]
    is_tv = meta["is_tv"]
    p1 = meta["p1"]
    minor_draw = meta["minor_draw"]
    mut_class = meta["mut_class"]
    maf_bin = meta["maf_bin"]

    # Unpack ALL 711,580 shared markers ONLY for individuals in non-reserve verified trios/PO/families + unrel comparators
    active_rows = s["active_ak_rows"]
    raw_d = single_draws(unpack_dosage(s["ak_packed"], active_rows, cols))  # (N_act, M_all)
    min_d = polarize_minor_draws(raw_d, minor_draw)  # (N_act, M_all)

    # 1. UDG transition calibration on verified non-reserve trios
    trio_by_udg_denom: dict[str, np.ndarray] = defaultdict(lambda: np.zeros((3, 5), dtype=np.int64))
    trio_by_udg_numer: dict[str, np.ndarray] = defaultdict(lambda: np.zeros((3, 5), dtype=np.int64))
    trio_by_cov_denom: dict[str, np.ndarray] = defaultdict(lambda: np.zeros((3, 5), dtype=np.int64))
    trio_by_cov_numer: dict[str, np.ndarray] = defaultdict(lambda: np.zeros((3, 5), dtype=np.int64))

    for ch_i, fa_i, mo_i, udg_b, cov_b in s["trio_cal_specs"]:
        dn, nm = trio_deamination_counts(min_d[ch_i], min_d[fa_i], min_d[mo_i], mut_class, maf_bin)
        trio_by_udg_denom[udg_b] += dn
        trio_by_udg_numer[udg_b] += nm
        trio_by_cov_denom[cov_b] += dn
        trio_by_cov_numer[cov_b] += nm

    # Also PO mismatch ratio r_ti / r_tv by pair UDG class (covers USER & tv_only_guard PO pairs too!)
    exp_u_all = 2.0 * p1 * (1.0 - p1)
    po_ti_tv: dict[str, list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0, 0.0])  # [mm_tv, exp_tv, mm_ti, exp_ti]
    tv_m = is_tv
    ti_m = ~is_tv
    for ia, ib, pair_udg in s["po_udg_specs"]:
        da, db = raw_d[ia], raw_d[ib]
        both = (da >= 0) & (db >= 0)
        b_tv = both & tv_m
        b_ti = both & ti_m
        acc = po_ti_tv[pair_udg]
        if b_tv.any():
            acc[0] += float((da[b_tv] != db[b_tv]).sum())
            acc[1] += float(exp_u_all[b_tv].sum())
        if b_ti.any():
            acc[2] += float((da[b_ti] != db[b_ti]).sum())
            acc[3] += float(exp_u_all[b_ti].sum())

    # 2. KIN_REPAIR Module C1 replication on non-reserve multi-child parents (2 cM transversion blocks)
    tv_idx = np.flatnonzero(is_tv)
    tv_d = raw_d[:, tv_idx]
    tv_p1 = p1[tv_idx]
    tv_cm = cms[tv_idx]
    # Partition TV markers into non-overlapping 2 cM blocks
    block_ids = np.floor(tv_cm / 2.0).astype(np.int64)
    uniq_b = np.unique(block_ids)
    block_slices = []
    for bid in uniq_b:
        loc = np.flatnonzero(block_ids == bid)
        if len(loc) >= 10:
            block_slices.append(loc)

    # Accumulate (brier_sum, ll_sum, count) per (comp_id, model_name, slice_name)
    kr_parent_stats: dict[tuple[int, str, str], list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0])
    kr_couple_stats: dict[tuple[int, str, str], list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0])
    kr_blocks_p = 0
    kr_blocks_c = 0

    for spec in s["mc_parent_specs"]:
        p_i = spec["parent_idx"]
        ch_ix = spec["child_indices"]
        un_ix = spec["unrel_indices"]
        comp_id = spec["comp_id"]

        p_row = tv_d[p_i]
        ch_mat = tv_d[ch_ix]
        un_mat = tv_d[un_ix]

        for loc in block_slices:
            py = p_row[loc]
            p_obs = py >= 0
            if int(p_obs.sum()) < 5:
                continue
            c_sub = ch_mat[:, loc]
            c_covs = (c_sub >= 0).sum(axis=1)
            if int((c_covs >= 5).sum()) < 2:
                continue
            best_k = int(np.argmax(c_covs))
            pf_sub = tv_p1[loc]

            pred_ref = np.clip(ERROR_RATE + (1.0 - 2.0 * ERROR_RATE) * pf_sub, 1e-6, 1.0 - 1e-6)
            pred_best, _ = exchangeable_parent_posterior(c_sub[best_k:best_k + 1], pf_sub, error=ERROR_RATE)
            pred_sib, _ = exchangeable_parent_posterior(c_sub, pf_sub, error=ERROR_RATE)
            pred_un, _ = exchangeable_parent_posterior(un_mat[:, loc], pf_sub, error=ERROR_RATE)

            best_obs = c_sub[best_k] >= 0
            other_obs = (c_sub >= 0).sum(axis=0) - best_obs.astype(int) > 0
            masks = {
                "whole": p_obs,
                "gap": p_obs & (~best_obs) & other_obs,
                "both": p_obs & best_obs & other_obs,
            }
            models_p = {"ref": pred_ref, "unrel_k": pred_un, "best_child": pred_best, "sib_exch": pred_sib}
            kr_blocks_p += 1
            for sname, m in masks.items():
                cnt = int(m.sum())
                if cnt == 0:
                    continue
                y_m = py[m]
                for mname, pred in models_p.items():
                    acc = kr_parent_stats[(comp_id, mname, sname)]
                    acc[0] += float(bernoulli_brier(pred[m], y_m).sum())
                    acc[1] += float(bernoulli_logloss(pred[m], y_m).sum())
                    acc[2] += cnt

    # Strictly couple-shared children for co-parent conditioning (no half-siblings outside the couple)
    for spec in s["mc_couple_specs"]:
        p_i = spec["parent_idx"]
        cp_i = spec["coparent_idx"]
        ch_ix = spec["child_indices"]
        comp_id = spec["comp_id"]

        p_row = tv_d[p_i]
        cp_row = tv_d[cp_i]
        ch_mat = tv_d[ch_ix]

        for loc in block_slices:
            py = p_row[loc]
            p_obs = py >= 0
            if int(p_obs.sum()) < 5:
                continue
            cp_sub = cp_row[loc]
            if int((cp_sub >= 0).sum()) < 5:
                continue
            c_sub = ch_mat[:, loc]
            c_covs = (c_sub >= 0).sum(axis=1)
            if int((c_covs >= 5).sum()) < 2:
                continue
            best_k = int(np.argmax(c_covs))
            pf_sub = tv_p1[loc]

            pred_best, _ = exchangeable_parent_posterior(c_sub[best_k:best_k + 1], pf_sub, error=ERROR_RATE)
            pred_sib, _ = exchangeable_parent_posterior(c_sub, pf_sub, error=ERROR_RATE)
            pred_cp, _ = coparent_conditioned_parent_posterior(c_sub, cp_sub, pf_sub, copy_groups=None, error=ERROR_RATE)

            best_obs = c_sub[best_k] >= 0
            other_obs = (c_sub >= 0).sum(axis=0) - best_obs.astype(int) > 0
            masks = {
                "whole": p_obs,
                "gap": p_obs & (~best_obs) & other_obs,
                "both": p_obs & best_obs & other_obs,
            }
            kr_blocks_c += 1
            models_c = {"best_child": pred_best, "sib_exch": pred_sib, "coparent_exch": pred_cp}
            for sname, m in masks.items():
                cnt = int(m.sum())
                if cnt == 0:
                    continue
                y_m = py[m]
                for mname, pred in models_c.items():
                    acc = kr_couple_stats[(comp_id, mname, sname)]
                    acc[0] += float(bernoulli_brier(pred[m], y_m).sum())
                    acc[1] += float(bernoulli_logloss(pred[m], y_m).sum())
                    acc[2] += cnt

    # 3. Familial co-segregation of all Akbari-testable Tier 2B definitions on this chrom (trios, all PO pairs, FS pairs)
    col_to_loc = {int(c): i for i, c in enumerate(cols)}
    t2b_phasing = []
    for r in s["t2b_by_chrom"][chrom]:
        cols_s = r["shared_cols"]
        st_s = np.array(r["shared_states"], dtype=np.int8)
        loc_ix = [col_to_loc[c] for c in cols_s]
        d_sub = min_d[:, loc_ix].T  # (M_shared, N_act)
        d_ori = np.where(d_sub < 0, -1, (d_sub == st_s[:, None]).astype(np.int8))
        mc_s, ma_s, mb_s = r["shared_counts"]

        obs_tx = score_trio_branch_transmissions(d_ori, mc_s, ma_s, s["trio_idx_list"], s["sib_idx_list"])
        obs_po = score_po_pair_branch_cosegregation(d_ori, mc_s, ma_s, s["po_idx_list"], return_pairs=True)
        # Matched-region component-excluded unrelated controls (99 shuffles; never draws child or kin-component relatives)
        rng = np.random.default_rng(deterministic_seed(f"akbari-kin-phasing|tx|{r['id']}"))
        sh_a = []
        sh_b = []
        sh_both = []
        sh_sib = []
        sh_po_a = []
        sh_po_b = []
        sh_po_both = []
        for _ in range(99):
            fake_trios, fake_pos, fake_sibs = sample_component_excluded_controls(
                rng,
                s["trio_ctrl_specs"],
                s["po_regions"],
                s["sib_regions"],
                s["region_sex_entries"],
                s["region_all_entries"],
            )
            stx = score_trio_branch_transmissions(d_ori, mc_s, ma_s, fake_trios, fake_sibs)
            spo = score_po_pair_branch_cosegregation(d_ori, mc_s, ma_s, fake_pos)
            sh_a.append(stx["trio_tx_a"])
            sh_b.append(stx["trio_tx_b"])
            sh_both.append(stx["trio_both_tx"])
            sh_sib.append(stx["sib_opp_seg"])
            sh_po_a.append(spo["all_po_a"])
            sh_po_b.append(spo["all_po_b"])
            sh_po_both.append(spo["all_po_both"])

        t2b_phasing.append({
            "id": r["id"],
            "chrom": chrom,
            "start_bp": r["start_bp"],
            "end_bp": r["end_bp"],
            "coldspot": r["coldspot"],
            "akbari_source": r["akbari_source"],
            "pred_pass": r["pred_pass"],
            "comp_pass": r["comp_pass"],
            "phase3_aligned": r["phase3_aligned"],
            "diploid_both": r["diploid_both"],
            "shared_counts": r["shared_counts"],
            **obs_tx,
            "all_po_a": obs_po["all_po_a"],
            "all_po_b": obs_po["all_po_b"],
            "all_po_both": obs_po["all_po_both"],
            "all_po_pairs_a": obs_po["matched_pairs_a"] if obs_po["all_po_both"] else [],
            "all_po_pairs_b": obs_po["matched_pairs_b"] if obs_po["all_po_both"] else [],
            "shuf_mean_tx_a": round(float(np.mean(sh_a)), 4),
            "shuf_mean_tx_b": round(float(np.mean(sh_b)), 4),
            "shuf_mean_both": round(float(np.mean(sh_both)), 4),
            "shuf_mean_sib_opp": round(float(np.mean(sh_sib)), 4),
            "shuf_mean_all_po_a": round(float(np.mean(sh_po_a)), 4),
            "shuf_mean_all_po_b": round(float(np.mean(sh_po_b)), 4),
            "shuf_mean_all_po_both": round(float(np.mean(sh_po_both)), 4),
        })

    return {
        "chrom": chrom,
        "trio_udg_denom": {k: v.tolist() for k, v in trio_by_udg_denom.items()},
        "trio_udg_numer": {k: v.tolist() for k, v in trio_by_udg_numer.items()},
        "trio_cov_denom": {k: v.tolist() for k, v in trio_by_cov_denom.items()},
        "trio_cov_numer": {k: v.tolist() for k, v in trio_by_cov_numer.items()},
        "po_ti_tv": {k: [round(x, 6) for x in v] for k, v in po_ti_tv.items()},
        "kr_parent_stats": {f"{c}|{m}|{sl}": v for (c, m, sl), v in kr_parent_stats.items()},
        "kr_couple_stats": {f"{c}|{m}|{sl}": v for (c, m, sl), v in kr_couple_stats.items()},
        "kr_blocks_p": kr_blocks_p,
        "kr_blocks_c": kr_blocks_c,
        "t2b_phasing": t2b_phasing,
    }


def _aggregate_kr(raw_stats: dict, models: list[str], baseline: str) -> dict:
    """Aggregate component-equalized Brier/LL and cluster bootstrap diffs across 22 chromosomes."""
    out = {}
    for sname in ("whole", "gap", "both"):
        # Group by (comp, model) storing raw (brier_sum, ll_sum, count)
        by_m: dict[str, dict[int, tuple[float, float, int]]] = defaultdict(dict)
        comps: set[int] = set()
        for key, (bs, ls, cnt) in raw_stats.items():
            cid_s, mname, sl = key.split("|")
            if sl != sname or cnt == 0:
                continue
            cid = int(cid_s)
            comps.add(cid)
            by_m[mname][cid] = (float(bs), float(ls), int(cnt))
        if not comps:
            continue
        sl_out = {"n_comps": len(comps), "n_sites": sum(v[2] for v in by_m[baseline].values()), "models": {}, "contrasts": {}}
        for mname in models:
            if mname not in by_m:
                continue
            b_vals = [v[0] / v[2] for v in by_m[mname].values()]
            l_vals = [v[1] / v[2] for v in by_m[mname].values()]
            sl_out["models"][mname] = {
                "brier_comp_eq": round(float(np.mean(b_vals)), 6),
                "ll_comp_eq": round(float(np.mean(l_vals)), 6),
            }
        # Contrasts vs baseline (and vs unrel_k when present)
        compare_bases = [baseline] + (["unrel_k"] if "unrel_k" in by_m and baseline != "unrel_k" else [])
        for base in compare_bases:
            for mname in models:
                if mname == base or mname not in by_m or base not in by_m:
                    continue
                common = sorted(set(by_m[mname]) & set(by_m[base]))
                if len(common) < 2:
                    continue
                b_comp = {c: (by_m[mname][c][0], by_m[base][c][0], by_m[mname][c][2]) for c in common}
                l_comp = {c: (by_m[mname][c][1], by_m[base][c][1], by_m[mname][c][2]) for c in common}
                b_boot = component_cluster_bootstrap_diff(b_comp, n_boot=1000, seed_label=f"ak_kr|{sname}|{mname}|vs|{base}|brier")
                l_boot = component_cluster_bootstrap_diff(l_comp, n_boot=1000, seed_label=f"ak_kr|{sname}|{mname}|vs|{base}|ll")
                sl_out["contrasts"][f"{mname}_vs_{base}"] = {
                    "brier_pct": round(float(b_boot["comp_eq_rel_pct"]), 3),
                    "brier_p": round(float(b_boot["p_a_lt_b"]), 5),
                    "brier_wins": f"{int(b_boot['comp_wins_a'])}/{len(common)}",
                    "ll_pct": round(float(l_boot["comp_eq_rel_pct"]), 3),
                    "ll_p": round(float(l_boot["p_a_lt_b"]), 5),
                }
        out[sname] = sl_out
    return out


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(2 <= args.workers <= 16, "Choose 2..16 workers")
    versions = toolkit_versions()
    check(versions == VERSIONS, f"Toolkit version mismatch: {versions}")
    verify(HERE / "AKBARI_KIN_PHASING_DESIGN.md", DESIGN_PIN)
    verify(HERE / "mini_y_families.json", SURVEY_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    for item in read_tsv(args.source / "checksums.tsv"):
        verify(args.source / "outputs" / item["file"], item["sha256"])
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.partition, PARTITION_PIN)
    people_path = args.akbari_release_dir / "context" / "akbari" / "people.tsv"
    shared_path = args.akbari_release_dir / "context" / "akbari" / "shared.tsv"
    verify(people_path, AKBARI_PEOPLE_PIN)
    verify(shared_path, AKBARI_SHARED_PIN)

    args.out.mkdir(parents=True, exist_ok=False)

    # 1. Load metadata, partition, and candidate 1st-degree graph
    ak_people = {r["genetic_id"]: r for r in read_tsv(people_path)}
    part_map = {r["assay"]: (r["component"], r["role"]) for r in read_tsv(args.partition)}
    shared_edges = read_tsv(shared_path)
    all_shared_pairs = {tuple(sorted((r["a"], r["b"]))) for r in shared_edges}

    cand1_pairs = []
    reserve_cand1_excluded = 0
    for r in shared_edges:
        if float(r["joint_r_tv"]) <= 0.78:
            a, b = r["a"], r["b"]
            if a not in ak_people or b not in ak_people:
                continue
            ra = part_map.get(a, ("", ""))[1]
            rb = part_map.get(b, ("", ""))[1]
            if ra == "reserve" or rb == "reserve":
                reserve_cand1_excluded += 1
                continue
            cand1_pairs.append((a, b, float(r["joint_r_tv"])))

    # Also collect candidate parent-parent pairs (unrelated M+F pairs sharing a 1st-deg neighbor) to check r_tv >= 0.92
    adj_tmp: dict[str, set[str]] = defaultdict(set)
    for a, b, _ in cand1_pairs:
        adj_tmp[a].add(b)
        adj_tmp[b].add(a)
    parent_check_set: set[tuple[str, str]] = set()
    for u, nbrs in adj_tmp.items():
        nl = sorted(nbrs)
        for i in range(len(nl)):
            for j in range(i + 1, len(nl)):
                k = (nl[i], nl[j])
                if k not in all_shared_pairs:
                    parent_check_set.add(k)

    kin_ids = sorted(adj_tmp.keys())
    kin_idx = {k: i for i, k in enumerate(kin_ids)}
    check_pairs = [(a, b) for a, b, _ in cand1_pairs] + sorted(parent_check_set)
    check_pairs_idx = [(kin_idx[a], kin_idx[b]) for a, b in check_pairs]
    n_cand1 = len(cand1_pairs)

    # 2. Load frozen Atlas reference + packed Akbari capture panel + all 711,580 shared markers
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    ref_rows = data.cohort.panel_rows[data.cohort.reference]
    bundle_pins = {r["name"]: r for r in read_tsv(args.source / "outputs" / "bundle.tsv")}
    ak_packed, ak_roster, _ = load_packed_panel(args.capture_panel, pins=bundle_pins)
    ak_lookup = {r["genetic_id"]: i for i, r in enumerate(ak_roster)}
    kin_ak_rows = np.array([ak_lookup[k] for k in kin_ids], dtype=np.int64)
    shared_by_chrom = _shared_all_markers(args.native_map, args.panel_dir / "markers.snp")

    # Phase 1: Reference stats + 15 Mb window mismatch stats across 22 chromosomes
    STATE.clear()
    STATE.update(
        atlas_packed=data.packed,
        ref_rows=ref_rows,
        ak_packed=ak_packed,
        kin_ak_rows=kin_ak_rows,
        shared_by_chrom=shared_by_chrom,
        check_pairs_idx=check_pairs_idx,
    )
    print(f"Loaded inputs in {time.monotonic() - started:.1f}s (non-reserve 1st-deg pairs={n_cand1}, people={len(kin_ids)})", flush=True)

    with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        p1_res = dict(zip(CHROMS, pool.map(_compute_ref_stats_chrom, CHROMS), strict=True))

    # Aggregate window stats genome-wide using the exact unit-tested window_mismatch_stats()
    kin_tv_all = np.concatenate([p1_res[c]["kin_tv_d"] for c in CHROMS], axis=1)
    p1_tv_all = np.concatenate([p1_res[c]["tv_p1"] for c in CHROMS])
    win_ids_all = np.concatenate([p1_res[c]["tv_win_ids"] for c in CHROMS])
    pf_all = np.clip(p1_tv_all, 1e-4, 1.0 - 1e-4)
    exp_u_tv_all = 2.0 * pf_all * (1.0 - pf_all)

    pair_classifications = []
    po_pairs: list[tuple[str, str]] = []
    fs_pairs: list[tuple[str, str]] = []
    inbred_parent_pairs: set[tuple[str, str]] = set()
    class_counts = Counter()

    for pi, (a, b) in enumerate(check_pairs):
        ia, ib = check_pairs_idx[pi]
        da, db = kin_tv_all[ia], kin_tv_all[ib]
        if pi >= n_cand1:
            both = (da >= 0) & (db >= 0)
            tot_eu = float(exp_u_tv_all[both].sum()) if both.any() else 0.0
            r_glob = float((da[both] != db[both]).sum() / tot_eu) if tot_eu > 0 else float("nan")
            if not math.isfinite(r_glob) or r_glob < 0.92:
                inbred_parent_pairs.add(tuple(sorted((a, b))))
            continue

        st = window_mismatch_stats(da, db, p1_tv_all, win_ids_all, min_sites=50)
        label = classify_first_degree(st, min_windows=80)
        class_counts[label] += 1
        if label == "PO":
            po_pairs.append((a, b))
        elif label == "FS":
            fs_pairs.append((a, b))
        r_glob = st["r_global"]
        sd_exc = st.get("sd_excess", float("nan"))
        disp = st.get("dispersion", float("nan"))
        f0 = st.get("frac_ibd0", float("nan"))
        f2 = st.get("frac_ibd2", float("nan"))
        pair_classifications.append({
            "a": a, "b": b, "r_shared_tsv": cand1_pairs[pi][2], "class": label,
            "n_sites": st["n_sites"], "n_windows": st["n_windows"],
            "r_global": round(r_glob, 5) if math.isfinite(r_glob) else None,
            "sd_excess": round(sd_exc, 5) if math.isfinite(sd_exc) else None,
            "dispersion": round(disp, 4) if math.isfinite(disp) else None,
            "frac_ibd0": round(f0, 4) if math.isfinite(f0) else None,
            "frac_ibd2": round(f2, 4) if math.isfinite(f2) else None,
        })
    del kin_tv_all, p1_tv_all, win_ids_all, pf_all, exp_u_tv_all

    # Resolve nuclear pedigrees strictly by PO/FS topology (excluding related parent pairs r_tv < 0.92)
    sex_by_id = {k: ak_people[k]["sex"] for k in kin_ids}
    ped = resolve_nuclear_pedigrees(po_pairs, fs_pairs, sex_by_id, all_shared_pairs | inbred_parent_pairs)

    # Audit mtDNA concordance & mean_ce date gap on resolved trios!
    mt_tested = mt_exact = mt_prefix2 = 0
    date_gaps = []
    for t in ped["trios"]:
        mo_mt = ak_people[t["mother"]]["mt"].strip()
        ch_mt = ak_people[t["child"]]["mt"].strip()
        if mo_mt and ch_mt:
            mt_tested += 1
            if mo_mt == ch_mt:
                mt_exact += 1
            if mo_mt[:2] == ch_mt[:2] or mo_mt.startswith(ch_mt) or ch_mt.startswith(mo_mt):
                mt_prefix2 += 1
        mo_ce = int(ak_people[t["mother"]]["mean_ce"])
        fa_ce = int(ak_people[t["father"]]["mean_ce"])
        ch_ce = int(ak_people[t["child"]]["mean_ce"])
        date_gaps.append(ch_ce - 0.5 * (mo_ce + fa_ce))

    print(
        f"Phase 1 done in {time.monotonic() - started:.1f}s | classes={dict(class_counts)} | "
        f"trios={len(ped['trios'])}, quartets={len(ped['quartets'])}, "
        f"mc_parents={len(ped['multi_child_parents'])}, mt_concord={mt_prefix2}/{mt_tested}",
        flush=True,
    )

    # 3. Assemble active roster for Phase 2 (all kin individuals + same-region unrelated comparators for KIN_REPAIR)
    # Draw unrelated comparators strictly from non-reserve, non-kin-component people (role in {excluded, group_member, test})
    non_reserve_by_reg: dict[str, list[str]] = defaultdict(list)
    for gid, r in sorted(ak_people.items()):
        comp, prole = part_map.get(gid, ("", ""))
        if prole != "reserve" and r["unrelated_set"] == "1":
            non_reserve_by_reg[r["region"]].append(gid)

    # Select deterministic unrelated comparators for each multi-child parent
    rng_u = np.random.default_rng(deterministic_seed("akbari-kin-phasing|unrel-comparators"))
    mc_parent_raw = []
    extra_unrel: set[str] = set()
    comp_to_int: dict[str, int] = {}

    def _comp_id(gid: str) -> int:
        comp_str = part_map.get(gid, (gid, ""))[0]
        if comp_str not in comp_to_int:
            comp_to_int[comp_str] = len(comp_to_int)
        return comp_to_int[comp_str]

    for p_id, ch_list in sorted(ped["multi_child_parents"].items()):
        comp_str = part_map.get(p_id, (p_id, ""))[0]
        cid = _comp_id(p_id)
        reg = ak_people[p_id]["region"]
        pool_u = [g for g in non_reserve_by_reg[reg] if part_map.get(g, ("", ""))[0] != comp_str]
        k_ch = len(ch_list)
        chosen_u = [pool_u[int(i)] for i in rng_u.choice(len(pool_u), size=min(k_ch, len(pool_u)), replace=False)]
        extra_unrel.update(chosen_u)
        mc_parent_raw.append((p_id, ch_list, chosen_u, cid))

    # Build couple-restricted specs strictly from verified quartets (only the couple's shared children)
    mc_couple_raw = []
    for q in ped["quartets"]:
        cid = _comp_id(q["father"])
        mc_couple_raw.append((q["father"], q["mother"], q["children"], cid))
        mc_couple_raw.append((q["mother"], q["father"], q["children"], cid))

    active_ids = sorted(set(kin_ids) | extra_unrel)
    active_idx = {k: i for i, k in enumerate(active_ids)}
    active_ak_rows = np.array([ak_lookup[k] for k in active_ids], dtype=np.int64)

    trio_cal_specs = [
        (
            active_idx[t["child"]], active_idx[t["father"]], active_idx[t["mother"]],
            _udg_bucket(ak_people[t["child"]]["udg"], ak_people[t["child"]]["tv_only_guard"]),
            _cov_bin(float(ak_people[t["child"]]["mean_coverage"])),
        )
        for t in ped["trios"]
    ]
    po_udg_specs = []
    for a, b in po_pairs:
        ua = _udg_bucket(ak_people[a]["udg"], ak_people[a]["tv_only_guard"])
        ub = _udg_bucket(ak_people[b]["udg"], ak_people[b]["tv_only_guard"])
        # Classify pair by its most-conservative (or matching) UDG tier
        if ua == "tv_only_guard" or ub == "tv_only_guard":
            pu = "any_tv_only_guard"
        elif ua == "USER" and ub == "USER":
            pu = "both_USER"
        elif "USER" in (ua, ub):
            pu = "mixed_USER_partial"
        else:
            pu = "both_partial"
        po_udg_specs.append((active_idx[a], active_idx[b], pu))

    mc_parent_specs = [
        {
            "parent_idx": active_idx[p_id],
            "child_indices": [active_idx[c] for c in ch_list],
            "unrel_indices": [active_idx[u] for u in chosen_u],
            "comp_id": cid,
        }
        for p_id, ch_list, chosen_u, cid in mc_parent_raw
    ]
    mc_couple_specs = [
        {
            "parent_idx": active_idx[p_id],
            "coparent_idx": active_idx[cp_id],
            "child_indices": [active_idx[c] for c in ch_list],
            "comp_id": cid,
        }
        for p_id, cp_id, ch_list, cid in mc_couple_raw
    ]

    # Load all 208 Akbari-testable Tier 2B definitions + their Phase 3 / diploid / Akbari replication status
    survey = json.loads((HERE / "mini_y_families.json").read_bytes())
    ann = json.loads(args.annotation.read_bytes())
    ann_map = {r["id"]: r for tier in ann["tier2b_catalog"].values() for r in tier}
    ab_full = {r["id"]: r for r in read_tsv(HERE / "akbari_branches.tsv")}
    ab_part = {r["id"]: r for r in read_tsv(HERE / "akbari_partial_branches.tsv")}

    shared_tv_set = {m[0] for c in CHROMS for m in shared_by_chrom[c] if m[5]}
    with gzip.open(args.ledger) as f:
        led = json.loads(f.read())
    t2b_union = {}
    for dname in ("AB|real", "BA|real"):
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in led[dname][tier]:
                t2b_union.setdefault(r["id"], r)

    t2b_by_chrom: dict[int, list[dict]] = {c: [] for c in CHROMS}
    for rid, r in sorted(t2b_union.items()):
        if rid not in ab_full and rid not in ab_part:
            continue
        cols_all = r["core_cols"] + r["ext_a_cols"] + r["ext_b_cols"]
        st_all = r["core_states"] + r["ext_a_states"] + r["ext_b_states"]
        mc, ma = len(r["core_cols"]), len(r["ext_a_cols"])
        keep = [i for i, c in enumerate(cols_all) if c in shared_tv_set]
        mc_s = sum(1 for i in keep if i < mc)
        ma_s = sum(1 for i in keep if mc <= i < mc + ma)
        mb_s = sum(1 for i in keep if i >= mc + ma)
        src_row = ab_full.get(rid) or ab_part[rid]
        a_rec = ann_map[rid]
        t2b_by_chrom[r["chrom"]].append({
            "id": rid,
            "chrom": r["chrom"],
            "start_bp": int(r["span_bp"][0]),
            "end_bp": int(r["span_bp"][1]),
            "coldspot": bool(r["flag"]),
            "akbari_source": "full_36" if rid in ab_full else "partial_172",
            "pred_pass": src_row["prediction_pass"] == "1",
            "comp_pass": src_row["competition_pass"] == "1",
            "phase3_aligned": bool(a_rec["phase"].get("partial_aligned")),
            "diploid_both": bool(
                a_rec["diploid_real"]["branch_a"]["certain_rep97"] > 0
                and a_rec["diploid_real"]["branch_b"]["certain_rep97"] > 0
            ),
            "shared_cols": [cols_all[i] for i in keep],
            "shared_states": [st_all[i] for i in keep],
            "shared_counts": [mc_s, ma_s, mb_s],
        })

    # Pools for matched-region component-excluded unrelated controls
    region_sex_entries: dict[str, dict[str, list[tuple[int, str]]]] = defaultdict(lambda: {"M": [], "F": []})
    region_all_entries: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for k in active_ids:
        reg = ak_people[k]["region"]
        sx = ak_people[k]["sex"]
        comp_str = part_map.get(k, (k, ""))[0]
        idx_k = active_idx[k]
        region_all_entries[reg].append((idx_k, comp_str))
        if sx in ("M", "F"):
            region_sex_entries[reg][sx].append((idx_k, comp_str))

    trio_idx_list = [(active_idx[t["child"]], active_idx[t["father"]], active_idx[t["mother"]]) for t in ped["trios"]]
    trio_ctrl_specs = [
        (active_idx[t["child"]], ak_people[t["child"]]["region"], part_map.get(t["child"], (t["child"], ""))[0])
        for t in ped["trios"]
    ]
    po_idx_list = [(active_idx[a], active_idx[b]) for a, b in po_pairs]
    po_regions = [ak_people[a]["region"] for a, _ in po_pairs]
    sib_idx_list = [(active_idx[a], active_idx[b]) for a, b in fs_pairs]
    sib_regions = [ak_people[a]["region"] for a, _ in fs_pairs]

    # Free atlas_packed before Phase 2 workers
    ref_meta = {
        c: {k: p1_res[c][k] for k in ("cols", "bps", "cms", "is_tv", "p1", "minor_draw", "maf", "mut_class", "maf_bin")}
        for c in CHROMS
    }
    STATE.clear()
    del data, p1_res
    STATE.update(
        ak_packed=ak_packed,
        active_ak_rows=active_ak_rows,
        ref_meta=ref_meta,
        trio_cal_specs=trio_cal_specs,
        po_udg_specs=po_udg_specs,
        mc_parent_specs=mc_parent_specs,
        mc_couple_specs=mc_couple_specs,
        t2b_by_chrom=t2b_by_chrom,
        trio_idx_list=trio_idx_list,
        trio_ctrl_specs=trio_ctrl_specs,
        po_idx_list=po_idx_list,
        po_regions=po_regions,
        sib_idx_list=sib_idx_list,
        sib_regions=sib_regions,
        region_sex_entries={r: dict(v) for r, v in region_sex_entries.items()},
        region_all_entries=dict(region_all_entries),
    )

    with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        p2_res = dict(zip(CHROMS, pool.map(_score_chrom_phase2, CHROMS), strict=True))

    serial_digests = {}
    for sc in (21, 22):
        ep = canonical(p2_res[sc])
        es = canonical(_score_chrom_phase2(sc))
        check(ep == es, f"Worker-count determinism failed on chr{sc}")
        serial_digests[str(sc)] = sha256(es).hexdigest()
    print(f"Phase 2 done + chr21,22 serial check in {time.monotonic() - started:.1f}s", flush=True)

    # 4. Aggregate UDG transition calibration
    def _agg_deam(dkey: str, nkey: str) -> dict:
        den: dict[str, np.ndarray] = defaultdict(lambda: np.zeros((3, 5), dtype=np.int64))
        num: dict[str, np.ndarray] = defaultdict(lambda: np.zeros((3, 5), dtype=np.int64))
        for c in CHROMS:
            for g, arr in p2_res[c][dkey].items():
                den[g] += np.asarray(arr, dtype=np.int64)
            for g, arr in p2_res[c][nkey].items():
                num[g] += np.asarray(arr, dtype=np.int64)
        out = {}
        for g in sorted(den):
            d, n = den[g], num[g]
            bins_out = {}
            low_maf_excess = []
            for bi, blab in enumerate(MAF_LABELS):
                rates = {}
                for mi, mlab in enumerate(MUT_LABELS):
                    rates[mlab] = {
                        "denom": int(d[mi, bi]),
                        "numer": int(n[mi, bi]),
                        "rate": round(float(n[mi, bi] / d[mi, bi]), 6) if d[mi, bi] > 0 else None,
                    }
                r_tv = rates["tv"]["rate"]
                r_deam = rates["ti_deam_CT_GA"]["rate"]
                r_non = rates["ti_non_deam_TC_AG"]["rate"]
                exc = round(r_deam - r_tv, 6) if (r_tv is not None and r_deam is not None) else None
                exc_non = round(r_non - r_tv, 6) if (r_tv is not None and r_non is not None) else None
                if bi <= 2 and exc is not None:
                    low_maf_excess.append(exc)
                bins_out[blab] = {**rates, "excess_deam_vs_tv": exc, "excess_non_deam_vs_tv": exc_non}
            # Pooled [0, 0.05) MAF excess
            d_tv_lo = int(d[0, :3].sum()); n_tv_lo = int(n[0, :3].sum())
            d_dm_lo = int(d[1, :3].sum()); n_dm_lo = int(n[1, :3].sum())
            d_nd_lo = int(d[2, :3].sum()); n_nd_lo = int(n[2, :3].sum())
            p_exc = round(float(n_dm_lo / d_dm_lo - n_tv_lo / d_tv_lo), 6) if (d_tv_lo > 0 and d_dm_lo > 0) else None
            p_non = round(float(n_nd_lo / d_nd_lo - n_tv_lo / d_tv_lo), 6) if (d_tv_lo > 0 and d_nd_lo > 0) else None
            out[g] = {
                "pooled_lt5pct_excess_deam_vs_tv": p_exc,
                "pooled_lt5pct_excess_non_deam_vs_tv": p_non,
                "stage_d_transition_gate_pass": bool(p_exc is not None and p_exc < 0.003),
                "bins": bins_out,
            }
        return out

    udg_cal = _agg_deam("trio_udg_denom", "trio_udg_numer")
    cov_cal = _agg_deam("trio_cov_denom", "trio_cov_numer")

    po_ti_tv_agg: dict[str, list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0, 0.0])
    for c in CHROMS:
        for k, vals in p2_res[c]["po_ti_tv"].items():
            for i in range(4):
                po_ti_tv_agg[k][i] += vals[i]
    po_ti_tv_summary = {}
    for k, (mtv, etv, mti, eti) in sorted(po_ti_tv_agg.items()):
        rtv = mtv / etv if etv > 0 else float("nan")
        rti = mti / eti if eti > 0 else float("nan")
        po_ti_tv_summary[k] = {
            "n_pairs": sum(1 for _, _, pu in po_udg_specs if pu == k),
            "r_tv": round(rtv, 5),
            "r_ti": round(rti, 5),
            "ratio_ti_over_tv": round(rti / rtv, 5) if rtv > 0 else None,
            "diff_ti_minus_tv": round(rti - rtv, 5),
        }

    # 5. Aggregate KIN_REPAIR Module C1 replication
    kr_p_agg: dict[str, list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0])
    kr_c_agg: dict[str, list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0])
    tot_bp = tot_bc = 0
    for c in CHROMS:
        tot_bp += p2_res[c]["kr_blocks_p"]
        tot_bc += p2_res[c]["kr_blocks_c"]
        for k, v in p2_res[c]["kr_parent_stats"].items():
            for i in range(3):
                kr_p_agg[k][i] += v[i]
        for k, v in p2_res[c]["kr_couple_stats"].items():
            for i in range(3):
                kr_c_agg[k][i] += v[i]

    kr_summary = {
        "n_multi_child_parents": len(mc_parent_raw),
        "n_couples": len(ped["quartets"]),
        "parent_blocks": tot_bp,
        "couple_blocks": tot_bc,
        "multi_child_parents": _aggregate_kr(kr_p_agg, ["ref", "unrel_k", "best_child", "sib_exch"], baseline="best_child"),
        "couples": _aggregate_kr(kr_c_agg, ["best_child", "sib_exch", "coparent_exch"], baseline="sib_exch"),
    }

    # 6. Aggregate Tier 2B familial branch co-segregation (trios, all verified PO pairs, FS pairs)
    tx_rows = [r for c in CHROMS for r in p2_res[c]["t2b_phasing"]]
    tx_summary = {
        "tested_defs": len(tx_rows),
        "trio_any_tx": sum(1 for r in tx_rows if (r["trio_tx_a"] + r["trio_tx_b"]) > 0),
        "trio_both_branches_tx": sum(1 for r in tx_rows if r["trio_both_tx"] == 1),
        "trio_both_on_phase3_unaligned": sum(1 for r in tx_rows if r["trio_both_tx"] == 1 and not r["phase3_aligned"]),
        "trio_both_on_diploid_missing": sum(1 for r in tx_rows if r["trio_both_tx"] == 1 and not r["diploid_both"]),
        "trio_both_on_akbari_doubly_passed": sum(
            1 for r in tx_rows if r["trio_both_tx"] == 1 and r["pred_pass"] and r["comp_pass"]
        ),
        "trio_any_on_akbari_doubly_passed": sum(
            1 for r in tx_rows if (r["trio_tx_a"] + r["trio_tx_b"]) > 0 and r["pred_pass"] and r["comp_pass"]
        ),
        "all_po_any_defs": sum(1 for r in tx_rows if (r["all_po_a"] + r["all_po_b"]) > 0),
        "all_po_both_branches_defs": sum(1 for r in tx_rows if r["all_po_both"] == 1),
        "total_all_po_a": sum(r["all_po_a"] for r in tx_rows),
        "total_all_po_b": sum(r["all_po_b"] for r in tx_rows),
        "total_shuf_mean_all_po_a": round(sum(r["shuf_mean_all_po_a"] for r in tx_rows), 2),
        "total_shuf_mean_all_po_b": round(sum(r["shuf_mean_all_po_b"] for r in tx_rows), 2),
        "total_shuf_mean_all_po_both_defs": round(sum(r["shuf_mean_all_po_both"] for r in tx_rows), 2),
        "sib_opp_seg_defs": sum(1 for r in tx_rows if r["sib_opp_seg"] > 0),
        "total_trio_tx_a": sum(r["trio_tx_a"] for r in tx_rows),
        "total_trio_tx_b": sum(r["trio_tx_b"] for r in tx_rows),
        "total_shuf_mean_tx_a": round(sum(r["shuf_mean_tx_a"] for r in tx_rows), 2),
        "total_shuf_mean_tx_b": round(sum(r["shuf_mean_tx_b"] for r in tx_rows), 2),
        "total_shuf_mean_both_defs": round(sum(r["shuf_mean_both"] for r in tx_rows), 2),
        "total_sib_opp_seg": sum(r["sib_opp_seg"] for r in tx_rows),
        "total_shuf_mean_sib_opp": round(sum(r["shuf_mean_sib_opp"] for r in tx_rows), 2),
    }

    # Resolve human-readable pair details for definitions with both branches observed in verified PO pairs
    all_po_both_details = []
    for r in sorted([x for x in tx_rows if x["all_po_both"] == 1], key=lambda x: (x["chrom"], x["start_bp"], x["id"])):
        def _fmt_pairs(plist):
            return [
                {
                    "a": active_ids[u], "b": active_ids[v],
                    "ce_a": int(ak_people[active_ids[u]]["mean_ce"]),
                    "ce_b": int(ak_people[active_ids[v]]["mean_ce"]),
                    "region": ak_people[active_ids[u]]["region"],
                    "role_a": part_map.get(active_ids[u], ("", ""))[1],
                    "role_b": part_map.get(active_ids[v], ("", ""))[1],
                }
                for u, v in plist
            ]
        all_po_both_details.append({
            "id": r["id"],
            "chrom": r["chrom"],
            "start_bp": r["start_bp"],
            "end_bp": r["end_bp"],
            "pred_pass": r["pred_pass"],
            "comp_pass": r["comp_pass"],
            "phase3_aligned": r["phase3_aligned"],
            "diploid_both": r["diploid_both"],
            "shared_counts": r["shared_counts"],
            "pairs_a": _fmt_pairs(r["all_po_pairs_a"]),
            "pairs_b": _fmt_pairs(r["all_po_pairs_b"]),
        })

    # Write compact tracked tables + archived full tables
    tx_tsv = args.out / "akbari_branch_transmissions.tsv"
    tx_header = [
        "id", "chrom", "start_bp", "end_bp", "coldspot", "akbari_source",
        "pred_pass", "comp_pass", "phase3_aligned", "diploid_both",
        "shared_c", "shared_a", "shared_b",
        "trio_tx_a", "trio_tx_b", "trio_both_tx", "trio_opp_copy_ab",
        "po_co_a", "po_co_b", "all_po_a", "all_po_b", "all_po_both", "sib_opp_seg",
        "shuf_mean_tx_a", "shuf_mean_tx_b", "shuf_mean_both",
        "shuf_mean_all_po_a", "shuf_mean_all_po_b", "shuf_mean_all_po_both", "shuf_mean_sib_opp",
    ]
    with tx_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(tx_header)
        for r in tx_rows:
            w.writerow([
                r["id"], r["chrom"], r["start_bp"], r["end_bp"], int(r["coldspot"]), r["akbari_source"],
                int(r["pred_pass"]), int(r["comp_pass"]), int(r["phase3_aligned"]), int(r["diploid_both"]),
                *r["shared_counts"],
                r["trio_tx_a"], r["trio_tx_b"], r["trio_both_tx"], r["trio_opp_copy_ab"],
                r["po_co_a"], r["po_co_b"], r["all_po_a"], r["all_po_b"], r["all_po_both"], r["sib_opp_seg"],
                r["shuf_mean_tx_a"], r["shuf_mean_tx_b"], r["shuf_mean_both"],
                r["shuf_mean_all_po_a"], r["shuf_mean_all_po_b"], r["shuf_mean_all_po_both"], r["shuf_mean_sib_opp"],
            ])

    # Pedigree summary TSV (all verified non-reserve trios + quartets)
    ped_tsv = args.out / "akbari_pedigree_summary.tsv"
    with ped_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["child", "father", "mother", "region", "child_ce", "child_cov", "child_udg", "mt_mother", "mt_child", "mt_prefix_match", "in_quartet"])
        q_children = {c for q in ped["quartets"] for c in q["children"]}
        for t in ped["trios"]:
            ch, fa, mo = t["child"], t["father"], t["mother"]
            mm = ak_people[mo]["mt"].strip()
            mc_ = ak_people[ch]["mt"].strip()
            match = "" if not (mm and mc_) else ("1" if (mm[:2] == mc_[:2] or mm.startswith(mc_) or mc_.startswith(mm)) else "0")
            w.writerow([
                ch, fa, mo, ak_people[ch]["region"], ak_people[ch]["mean_ce"],
                ak_people[ch]["mean_coverage"], ak_people[ch]["udg"], mm, mc_, match, int(ch in q_children),
            ])

    # Archive full pair classifications outside Git
    pairs_gz = args.out / "first_degree_pairs.tsv.gz"
    with gzip.GzipFile(pairs_gz, mode="wb", compresslevel=6, mtime=0) as raw_gz:
        with io.TextIOWrapper(raw_gz, encoding="utf-8", newline="") as gz:
            w = csv.writer(gz, delimiter="\t", lineterminator="\n")
            w.writerow(["a", "b", "r_shared_tsv", "class", "n_sites", "n_windows", "r_global", "sd_excess", "dispersion", "frac_ibd0", "frac_ibd2"])
            for r in pair_classifications:
                w.writerow([r[k] if r[k] is not None else "" for k in ("a", "b", "r_shared_tsv", "class", "n_sites", "n_windows", "r_global", "sd_excess", "dispersion", "frac_ibd0", "frac_ibd2")])

    summary = {
        "design_sha256": DESIGN_PIN,
        "inputs": {
            "catalog": catalog_pins(),
            "intake_sha256": INTAKE_PIN,
            "akbari_people_sha256": AKBARI_PEOPLE_PIN,
            "akbari_shared_sha256": AKBARI_SHARED_PIN,
            "partition_sha256": PARTITION_PIN,
            "native_map_sha256": NATIVE_MAP_PIN,
            "survey_sha256": SURVEY_PIN,
            "capture_bundle": bundle_pins,
        },
        "versions": {
            **versions,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "reserve_protection": {
            "reserve_spent": 0,
            "reserve_cand1_pairs_excluded": reserve_cand1_excluded,
        },
        "serial_determinism": serial_digests,
        "pedigree_resolution": {
            "non_reserve_cand1_pairs": n_cand1,
            "class_counts": dict(class_counts),
            "inbred_or_related_parent_pairs_excluded": len(inbred_parent_pairs),
            "verified_trios": len(ped["trios"]),
            "verified_quartets": len(ped["quartets"]),
            "verified_multi_child_parents": len(ped["multi_child_parents"]),
            "directed_po_edges": len(ped["directed_po"]),
            "mt_audit": {
                "tested": mt_tested,
                "exact_match": mt_exact,
                "prefix_or_lineage_match": mt_prefix2,
                "concordance_rate": round(mt_prefix2 / mt_tested, 5) if mt_tested > 0 else None,
            },
            "trio_date_gap_median_yr": round(float(np.median(date_gaps)), 1) if date_gaps else None,
            "quartets_detail": [
                {
                    "father": q["father"],
                    "mother": q["mother"],
                    "n_children": len(q["children"]),
                    "region": ak_people[q["father"]]["region"],
                    "mean_ce": int(ak_people[q["father"]]["mean_ce"]),
                    "min_cov": round(min(float(ak_people[m]["mean_coverage"]) for m in [q["father"], q["mother"], *q["children"]]), 2),
                }
                for q in ped["quartets"]
            ],
        },
        "udg_transition_calibration": {
            "trio_by_udg": udg_cal,
            "trio_by_coverage": cov_cal,
            "po_ti_over_tv": po_ti_tv_summary,
        },
        "kin_repair_replication": kr_summary,
        "branch_phasing": {
            "summary": tx_summary,
            "all_po_both_branch_details": all_po_both_details,
            "top_both_branch_phased": [
                {k: v for k, v in r.items() if not k.startswith("all_po_pairs_")}
                for r in sorted(
                    [x for x in tx_rows if x["trio_both_tx"] == 1],
                    key=lambda x: (-(int(x["pred_pass"]) + int(x["comp_pass"])), -(x["trio_tx_a"] + x["trio_tx_b"]), x["id"]),
                )[:30]
            ],
        },
        "archive": {
            "branch_transmissions_tsv": {
                "bytes": tx_tsv.stat().st_size,
                "sha256": file_sha256(tx_tsv),
                "rows": len(tx_rows),
            },
            "pedigree_summary_tsv": {
                "bytes": ped_tsv.stat().st_size,
                "sha256": file_sha256(ped_tsv),
                "rows": len(ped["trios"]),
            },
            "first_degree_pairs_tsv_gz": {
                "bytes": pairs_gz.stat().st_size,
                "sha256": file_sha256(pairs_gz),
                "rows": len(pair_classifications),
            },
        },
        "runtime_s": round(time.monotonic() - started, 2),
    }
    (args.out / "akbari_kin_phasing.json").write_bytes(canonical(summary) + b"\n")
    print(
        f"Done in {summary['runtime_s']}s | PO={class_counts['PO']}, FS={class_counts['FS']}, "
        f"trios={len(ped['trios'])}, quartets={len(ped['quartets'])}, "
        f"trio_both_tx={tx_summary['trio_both_branches_tx']} (p3_unaligned={tx_summary['trio_both_on_phase3_unaligned']})",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "release-dir", "panel-dir", "akbari-release-dir",
        "source", "native-map", "capture-panel", "partition", "ledger", "annotation", "out",
    ):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--workers", type=int, default=12)
    run(p.parse_args())
