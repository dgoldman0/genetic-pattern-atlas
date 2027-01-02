"""Stage E: Reverse-direction Akbari-to-Atlas discovery (Tier 1 & Tier 2B),
Akbari-internal European-era candidate freeze (0 reserve spent), and Track 5
ancient-only haplotype audit against 1,399 1000G Phase 3 living donors.

See AKBARI_DISCOVERY_DESIGN.md for frozen inputs, error budget, controls, and stopping rules.
Zero Akbari reserve groups are accessed.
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
import multiprocessing
import os
from pathlib import Path
import platform
import time
from typing import Any, Sequence

import numpy as np
import scipy

from pattern_atlas.adapters.discovery import (
    file_sha256,
    load_packed_panel,
    read_tsv,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import VERSIONS
from pattern_atlas.models.baselines import (
    build_pc_strata,
    fit_loco_pca_suite,
    fit_logistic_ridge_prior,
    predict_logistic_ridge_prior,
    project_pca_ridge,
    tech_design_matrix,
)
from pattern_atlas.models.branch_transfer import blocks, choose_single, competition, score_masks
from pattern_atlas.models.lineage_families import (
    discover_branched_families,
    evaluate_branched_family,
    evaluate_core,
    fit_branch_templates,
    nominate_compact_mixed,
    nominate_wider_collective,
    tarone_holm,
)
from pattern_atlas.models.linked_cores import holm, shuffle_rows
from pattern_atlas.models.recognition import polarize_minor_draws
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws
from pattern_atlas.research import akbari as ak_lib
from pattern_atlas.research.akbari import canonical, check, shared as shared_tv_map, verify
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.cohorts import classify_assay
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "100aa6ea4c3f7fc9ab75849dfce9c81025d9b351b31b4fa41c5ae87cbdf9cbb9"
SURVEY_PIN = "e473e0b0e98e00b484f8cdf54d0f1e5d236eb8f966a437ca47344068f0a9980a"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
FAMILIES_LEDGER_PIN = "cf35071117e97cdf508c177e0e1ec703d0d19f6ef0c0d9bc4f6d25b4aa342b79"

ALPHA_T1_CLEAR = 0.025
ALPHA_T2B_CLEAR = 0.015
ALPHA_T1_COLD = 0.005
ALPHA_T2B_COLD = 0.005
ALPHA_INTERNAL = 0.025

# Study 73 GRCh37 centromere gaps in kilobases, ordered chr 1..22.
CENTROMERE_KB = [
    (121300, 144650), (92150, 95450), (90400, 93550), (49050, 52750), (46250, 49600),
    (58750, 62000), (57800, 61900), (43750, 46950), (39100, 71050), (39100, 42500),
    (51500, 54900), (34800, 37900), (0, 19250), (0, 20250), (0, 22800), (35200, 46550),
    (22150, 25400), (15200, 18600), (24450, 27850), (26300, 29550), (0, 14650), (0, 16900),
]

STATE: dict[str, Any] = {}


def _parse_chroms(spec: str) -> list[int]:
    out = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return sorted(set(out))


def _structural_flag(chrom: int, bp_lo: int, bp_hi: int, cm_lo: float, cm_hi: float) -> str:
    lo_kb, hi_kb = CENTROMERE_KB[chrom - 1]
    if bp_lo <= hi_kb * 1000 + 3_000_000 and bp_hi >= lo_kb * 1000 - 3_000_000:
        return "centromere"
    if chrom == 17 and bp_lo <= 45_000_000 and bp_hi >= 43_500_000:
        return "inversion"
    if bp_hi - bp_lo >= 50_000 and (cm_hi - cm_lo) * 1e6 < 0.20 * (bp_hi - bp_lo):
        return "low_recombination"
    return ""


def _canonical_id(prefix: str, chrom: int, cols: list[int], states: list[int]) -> str:
    body = f"{prefix}|{chrom}|" + ",".join(f"{c}={s}" for c, s in zip(cols, states, strict=True))
    return f"{prefix}_" + sha256(body.encode()).hexdigest()[:20]


def _orient(draws: np.ndarray, states: np.ndarray) -> np.ndarray:
    return np.where(draws < 0, -1, draws == states[:, None]).astype(np.int8)


def _orient_probs(p_minor: np.ndarray, states: np.ndarray) -> np.ndarray:
    return np.clip(np.where(states[:, None] == 1, p_minor, 1.0 - p_minor), ERROR_RATE, 1.0 - ERROR_RATE)


def _precompute_m0_ref(
    d_ref: np.ndarray,
    x_ref: np.ndarray,
    x_ak: np.ndarray,
    x_at: np.ndarray,
    maf: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit M0 ridge logistic baseline strictly on untouched 2,069-person Atlas reference cohort."""
    m = d_ref.shape[0]
    p_ak = np.empty((m, x_ak.shape[0]), dtype=np.float64)
    p_at = np.empty((m, x_at.shape[0]), dtype=np.float64)
    for j in range(m):
        y = d_ref[j]
        obs = y >= 0
        prior = float(np.clip(maf[j], 1e-4, 0.49))
        if int(obs.sum()) < 20 or int((y[obs] == 1).sum()) < 2:
            p_ak[j] = prior
            p_at[j] = prior
            continue
        inter, coef = fit_logistic_ridge_prior(x_ref[obs], (y[obs] == 1).astype(np.float64), prior)
        p_ak[j] = predict_logistic_ridge_prior(x_ak, inter, coef, error=ERROR_RATE)
        p_at[j] = predict_logistic_ridge_prior(x_at, inter, coef, error=ERROR_RATE)
    return p_ak, p_at


def _branch_date_summary(
    draws_at: np.ndarray,
    core_ix: Sequence[int],
    ext_ix: Sequence[int],
    rival_ix: Sequence[int],
    core_st: Sequence[int],
    ext_st: Sequence[int],
    rival_st: Sequence[int],
    dates: np.ndarray,
    sites: np.ndarray,
) -> dict[str, Any]:
    """Summarize Atlas dates and sites among branch-attributed carriers (requiring >= 1 observed branch marker).

    Records three transparent strictness tiers so core-only observations never supply a branch date:
    - primary (`n`, `sites`, `min_ce`, `median_ce`, `max_ce`): >= 1 core marker observed with 0 core
      mismatches, >= 1 target branch marker observed with 0 branch mismatches, and 0 rival branch matches.
    - `complete_*`: every core and every target branch marker observed and matching, with 0 rival matches.
    - `complete_excl_*`: `complete_*` AND >= 1 rival branch marker observed (all observed rival non-matching).
    """
    c_sub = draws_at[list(core_ix)]
    e_sub = draws_at[list(ext_ix)]
    r_sub = draws_at[list(rival_ix)]
    c_st = np.asarray(core_st, dtype=np.int8)[:, None]
    e_st = np.asarray(ext_st, dtype=np.int8)[:, None]
    r_st = np.asarray(rival_st, dtype=np.int8)[:, None]

    c_obs = c_sub >= 0
    e_obs = e_sub >= 0
    r_obs = r_sub >= 0
    c_ok_any = (c_obs.sum(axis=0) >= 1) & ((c_obs & (c_sub != c_st)).sum(axis=0) == 0)
    e_ok_any = (e_obs.sum(axis=0) >= 1) & ((e_obs & (e_sub != e_st)).sum(axis=0) == 0)
    r_no_match = (r_obs & (r_sub == r_st)).sum(axis=0) == 0
    r_obs_any = r_obs.sum(axis=0) >= 1

    c_full = (c_obs & (c_sub == c_st)).all(axis=0)
    e_full = (e_obs & (e_sub == e_st)).all(axis=0)

    def _stats(mask: np.ndarray) -> tuple[int, int, float | None, float | None, float | None]:
        if not mask.any():
            return 0, 0, None, None, None
        dt = dates[mask]
        dt = dt[np.isfinite(dt)]
        return (
            int(mask.sum()),
            int(len(set(sites[mask].tolist()))),
            round(float(dt.min()), 1) if len(dt) else None,
            round(float(np.median(dt)), 1) if len(dt) else None,
            round(float(dt.max()), 1) if len(dt) else None,
        )

    m_any = c_ok_any & e_ok_any & r_no_match
    m_comp = c_full & e_full & r_no_match
    m_excl = m_comp & r_obs_any
    n1, s1, lo1, med1, hi1 = _stats(m_any)
    n2, s2, lo2, _, hi2 = _stats(m_comp)
    n3, s3, lo3, _, hi3 = _stats(m_excl)
    return {
        "n": n1,
        "sites": s1,
        "min_ce": lo1,
        "median_ce": med1,
        "max_ce": hi1,
        "complete_n": n2,
        "complete_sites": s2,
        "complete_min_ce": lo2,
        "complete_max_ce": hi2,
        "complete_excl_n": n3,
        "complete_excl_sites": s3,
        "complete_excl_min_ce": lo3,
        "complete_excl_max_ce": hi3,
    }


def _carrier_date_summary(
    draws_at: np.ndarray,
    indices: Sequence[int],
    states: Sequence[int],
    dates: np.ndarray,
    sites: np.ndarray,
) -> dict[str, Any]:
    """Summarize Atlas dates and sites among strict complete-match carriers of (indices, states)."""
    sub = draws_at[list(indices)]
    st = np.asarray(states, dtype=np.int8)[:, None]
    obs = sub >= 0
    matched = (sub == st)
    # Require >= 2 observed markers (or all if len==1) with zero mismatches and >= 1 minor/focal match
    min_obs = min(len(indices), 2)
    ok = (obs.sum(axis=0) >= min_obs) & ((obs & (~matched)).sum(axis=0) == 0)
    if not ok.any():
        return {"n": 0, "sites": 0, "min_ce": None, "median_ce": None, "max_ce": None}
    dt = dates[ok]
    dt = dt[np.isfinite(dt)]
    return {
        "n": int(ok.sum()),
        "sites": int(len(set(sites[ok].tolist()))),
        "min_ce": round(float(dt.min()), 1) if len(dt) else None,
        "median_ce": round(float(np.median(dt)), 1) if len(dt) else None,
        "max_ce": round(float(dt.max()), 1) if len(dt) else None,
    }


def _process_chrom(chrom: int) -> dict[str, Any]:
    t0 = time.monotonic()
    s = STATE
    data = s["data"]
    ref_rows = s["ref_rows"]
    at_rows = s["at_rows"]
    ak_rows = s["ak_rows"]
    n_boot = s["n_boot"]
    shared_cols = s["shared_cols"]

    # 1. Project LOCO PCs on reference (2,069), Akbari test (4,909), and Atlas eval (8,586)
    axis = s["axes"][chrom]
    pcs_ref, cov_ref = project_pca_ridge(data.packed, ref_rows, axis)
    pcs_ak, cov_ak = project_pca_ridge(s["ak_packed"], ak_rows, axis)
    pcs_at, cov_at = project_pca_ridge(data.packed, at_rows, axis)
    check(np.isfinite(pcs_ref).all() and np.isfinite(pcs_ak).all() and np.isfinite(pcs_at).all(), f"PCA non-finite chr{chrom}")

    x_ref = tech_design_matrix(pcs_ref, s["ref_assay"], cov_ref)
    x_ak = tech_design_matrix(pcs_ak, s["ak_assay"], cov_ak)
    x_at = tech_design_matrix(pcs_at, s["at_assay"], cov_at)

    # 2. Eligible shared < 0.25 MAF transversions (strictly from Atlas reference)
    all_mm = reference_markers(data.packed, ref_rows, data.tv[chrom], data.positions, data.regions)
    mm = sorted([v for v in all_mm if v.maf < 0.25 and v.col in shared_cols], key=lambda v: (v.cm, v.bp, v.col))
    cols = np.array([v.col for v in mm], dtype=np.int64)
    bp = np.array([v.bp for v in mm], dtype=np.int64)
    cm = np.array([v.cm for v in mm], dtype=np.float64)
    maf = np.array([v.maf for v in mm], dtype=np.float64)
    minor = np.array([v.minor_draw for v in mm], dtype=np.int8)
    side = np.array([v.side for v in mm], dtype=np.int8)
    m_tot = len(cols)

    # Unpack minor-polarized pseudohaploid draws for reference, Akbari, and Atlas
    d_ref = np.empty((m_tot, len(ref_rows)), dtype=np.int8)
    d_ak = np.empty((m_tot, len(ak_rows)), dtype=np.int8)
    d_at = np.empty((m_tot, len(at_rows)), dtype=np.int8)
    for lo in range(0, m_tot, 512):
        sl = slice(lo, lo + 512)
        d_ref[sl] = polarize_minor_draws(single_draws(unpack_dosage(data.packed, ref_rows, cols[sl])), minor[sl]).T
        d_ak[sl] = polarize_minor_draws(single_draws(unpack_dosage(s["ak_packed"], ak_rows, cols[sl])), minor[sl]).T
        d_at[sl] = polarize_minor_draws(single_draws(unpack_dosage(data.packed, at_rows, cols[sl])), minor[sl]).T

    # Precompute M0 strictly on untouched 2,069-person Atlas reference
    tm0 = time.monotonic()
    p_m0_ak, p_m0_at = _precompute_m0_ref(d_ref, x_ref, x_ak, x_at, maf)
    t_m0 = time.monotonic() - tm0

    # Matched strata independently on Akbari and Atlas
    strata_ak, _ = build_pc_strata(pcs_ak, s["ak_assay"], cov_ak)
    strata_at, _ = build_pc_strata(pcs_at, s["at_assay"], cov_at)
    shuf_ak = shuffle_rows(np.random.default_rng(deterministic_seed(f"stageE-shuf-ak|{chrom}")), d_ak, strata_ak)
    shuf_at = shuffle_rows(np.random.default_rng(deterministic_seed(f"stageE-shuf-at|{chrom}")), d_at, strata_at)

    at_sites = s["at_sites"]
    at_site_codes = s["at_site_codes"]
    n_at_sites = s["n_at_sites"]
    at_dates = s["at_dates"]

    runs: dict[str, Any] = {}
    for arm in ("real", "shuffle"):
        ta0 = time.monotonic()
        d_tr = d_ak if arm == "real" else shuf_ak
        d_ev = d_at if arm == "real" else shuf_at

        # Discovery strictly on Akbari 4,909 test reps (Routes 1 + 2 + 3)
        t_disc0 = time.monotonic()
        core_map: dict[tuple[tuple[int, ...], tuple[int, ...]], dict[str, Any]] = {}
        counts: Counter = Counter()

        for arm_side in sorted(set(side.tolist())):
            s_ix = np.flatnonzero(side == arm_side)
            if len(s_ix) < 3:
                continue
            d_s = d_tr[s_ix]
            cm_s, bp_s, maf_s = cm[s_ix], bp[s_ix], maf[s_ix]

            r1, c1 = nominate_compact_mixed(d_s, cm_s, bp_s, maf_s)
            counts.update(c1)
            for (loc_code, st), sc in r1.items():
                chr_code = tuple(int(s_ix[i]) for i in loc_code)
                rec = core_map.setdefault((chr_code, st), {"routes": set(), "train_score": sc})
                rec["routes"].add("compact_mixed")
                rec["train_score"] = max(rec["train_score"], sc)

            r2, c2 = nominate_wider_collective(d_s, cm_s, bp_s, maf_s)
            counts.update(c2)
            for (loc_code, st), sc in r2.items():
                chr_code = tuple(int(s_ix[i]) for i in loc_code)
                rec = core_map.setdefault((chr_code, st), {"routes": set(), "train_score": sc})
                rec["routes"].add("wider_collective")
                rec["train_score"] = max(rec["train_score"], sc)

        r3_noms, c3 = discover_branched_families(d_tr, chrom, cols, bp, cm, maf, side)
        counts.update(c3)
        t_disc = time.monotonic() - t_disc0

        # Evaluate Tier 1 cores on Atlas 8,586 components
        t_t1_0 = time.monotonic()
        tier1_rows: list[dict[str, Any]] = []
        for (chr_code, st), meta in sorted(core_map.items()):
            ix = list(chr_code)
            flag = _structural_flag(chrom, int(bp[ix[0]]), int(bp[ix[-1]]), float(cm[ix[0]]), float(cm[ix[-1]]))
            if flag in ("centromere", "inversion"):
                counts[f"excluded_{flag}"] += 1
                continue
            ev = evaluate_core(
                d_tr[ix], d_ev[ix], st,
                p_m0_ak[ix], p_m0_at[ix], maf[ix],
                strata_at, at_sites,
                n_boot=n_boot,
                boot_seed=f"stageE|{arm}|{chrom}|{chr_code}|{st}",
                eval_site_codes=at_site_codes,
                n_eval_sites=n_at_sites,
                max_pi_train=0.15,
            )
            if ev.get("skipped_pi") or ev["pi_full"] > 0.15:
                counts["excluded_pi_gt_0.15"] += 1
                continue
            cid = _canonical_id("core", chrom, cols[ix].tolist(), list(st))
            row = {
                "id": cid,
                "chrom": chrom,
                "cols": cols[ix].tolist(),
                "bp": bp[ix].tolist(),
                "cm": [round(float(x), 6) for x in cm[ix]],
                "maf": [round(float(x), 6) for x in maf[ix]],
                "minor": [int(x) for x in minor[ix]],
                "states": list(st),
                "mixed_polarity": any(v == 0 for v in st),
                "flag": flag,
                "routes": sorted(meta["routes"]),
                "pi_full": round(ev["pi_full"], 6),
                "all_sufficient": ev["all_sufficient"],
                "max_floor": ev["max_floor"],
                "max_p": ev["max_p"],
                "pooled_gain_m0": round(ev["pooled_gain_m0"], 6),
                "pooled_ci_lo": None if not np.isfinite(ev["pooled_ci_lo"]) else round(ev["pooled_ci_lo"], 6),
                "pooled_over_single": round(ev["pooled_over_single"], 6),
                "min_hits": min(c["hits"] for c in ev["cuts"]),
                "min_sites": min(c["sites"] for c in ev["cuts"]),
            }
            if arm == "real" and ev["all_sufficient"] and ev["pooled_over_single"] > 0 and ev["max_p"] <= 1e-2:
                row["atlas_dates"] = _carrier_date_summary(d_ev, ix, st, at_dates, at_sites)
            tier1_rows.append(row)
        t_t1 = time.monotonic() - t_t1_0

        # Evaluate Tier 2B branched families on Atlas 8,586 components
        t_t2b_0 = time.monotonic()
        tier2b_rows: list[dict[str, Any]] = []
        for bn in r3_noms:
            if bn.kind != "branched":
                continue
            all_ix = sorted(set(bn.core_indices) | set(bn.ext_a_indices) | set(bn.ext_b_indices))
            flag = _structural_flag(chrom, int(bp[all_ix[0]]), int(bp[all_ix[-1]]), float(cm[all_ix[0]]), float(cm[all_ix[-1]]))
            if flag in ("centromere", "inversion"):
                continue
            ev = evaluate_branched_family(
                d_tr, d_ev,
                bn.core_indices, bn.ext_a_indices, bn.ext_b_indices,
                bn.core_states, bn.ext_a_states, bn.ext_b_states,
                p_m0_ak, p_m0_at, maf, strata_at, at_sites,
                n_boot=n_boot,
                boot_seed=f"stageE|{arm}|{chrom}|{bn.core_indices}|{bn.ext_a_indices}|{bn.ext_b_indices}",
            )
            c_ix, a_ix, b_ix = list(bn.core_indices), list(bn.ext_a_indices), list(bn.ext_b_indices)
            c_st, a_st, b_st = list(bn.core_states), list(bn.ext_a_states), list(bn.ext_b_states)
            bid = _canonical_id("br", chrom, cols[c_ix].tolist() + cols[a_ix].tolist() + cols[b_ix].tolist(), c_st + a_st + b_st)
            row_b = {
                "id": bid,
                "chrom": chrom,
                "interval_id": bn.interval_id,
                "core_cols": cols[c_ix].tolist(),
                "core_bp": bp[c_ix].tolist(),
                "core_states": c_st,
                "core_minor": [int(x) for x in minor[c_ix]],
                "ext_a_cols": cols[a_ix].tolist(),
                "ext_a_bp": bp[a_ix].tolist(),
                "ext_a_states": a_st,
                "ext_a_minor": [int(x) for x in minor[a_ix]],
                "ext_b_cols": cols[b_ix].tolist(),
                "ext_b_bp": bp[b_ix].tolist(),
                "ext_b_states": b_st,
                "ext_b_minor": [int(x) for x in minor[b_ix]],
                "span_bp": [int(bp[all_ix[0]]), int(bp[all_ix[-1]])],
                "span_cm": [round(float(cm[all_ix[0]]), 6), round(float(cm[all_ix[-1]]), 6)],
                "flag": flag,
                "bic_gain_train": round(bn.bic_gain, 4),
                "sufficient": ev["sufficient"],
                "core_gain_m0": round(ev["core_gain_m0"], 6),
                "core_ci_lo": None if not np.isfinite(ev["core_ci_lo"]) else round(ev["core_ci_lo"], 6),
                "branch_hits": ev["branch_hits"],
                "branch_sites": ev["branch_sites"],
                "weaker_gain_m1": round(ev["weaker_gain_m1"], 6),
                "pooled_gain_m1": round(ev["pooled_gain_m1"], 6),
                "pooled_ci_lo": None if not np.isfinite(ev["pooled_ci_lo"]) else round(ev["pooled_ci_lo"], 6),
                "incompat_ratio": round(ev["incompat_ratio"], 4),
                "max_floor": ev["max_floor"],
                "max_p": ev["max_p"],
            }
            if arm == "real":
                row_b["atlas_dates_a"] = _branch_date_summary(
                    d_ev, c_ix, a_ix, b_ix, c_st, a_st, b_st, at_dates, at_sites,
                )
                row_b["atlas_dates_b"] = _branch_date_summary(
                    d_ev, c_ix, b_ix, a_ix, c_st, b_st, a_st, at_dates, at_sites,
                )
            tier2b_rows.append(row_b)
        t_t2b = time.monotonic() - t_t2b_0

        runs[arm] = {
            "counts": dict(sorted(counts.items())),
            "timing": {
                "disc_s": round(t_disc, 3),
                "tier1_s": round(t_t1, 3),
                "tier2b_s": round(t_t2b, 3),
                "total_s": round(time.monotonic() - ta0, 3),
            },
            "tier1": tier1_rows,
            "tier2b": tier2b_rows,
        }

    # Part 2: Leakage-free Akbari-internal Route 3 branched discovery (Roles 0+1 -> Role 2; 0 reserve)
    roles = s["ak_roles"]
    m_r0 = roles == 0
    m_r1 = roles == 1
    m_r01 = roles != 2
    m_r2 = roles == 2
    strata_r2, _ = build_pc_strata(pcs_ak[m_r2], s["ak_assay"][m_r2], cov_ak[m_r2])
    shuf_r01 = shuffle_rows(np.random.default_rng(deterministic_seed(f"stageE-int-01|{chrom}")), d_ak[:, m_r01], strata_ak[m_r01])
    shuf_r2 = shuffle_rows(np.random.default_rng(deterministic_seed(f"stageE-int-2|{chrom}")), d_ak[:, m_r2], strata_r2)

    internal_t2b: dict[str, list[dict[str, Any]]] = {"real": [], "shuffle": []}
    for arm in ("real", "shuffle"):
        d_01 = d_ak[:, m_r01] if arm == "real" else shuf_r01
        d_2 = d_ak[:, m_r2] if arm == "real" else shuf_r2
        # Split d_01 into r0 and r1 masks strictly inside r01 for choose_single
        r01_roles = roles[m_r01]
        in_r0 = r01_roles == 0
        in_r1 = r01_roles == 1
        r3_int, _ = discover_branched_families(d_01, chrom, cols, bp, cm, maf, side)
        for bn in r3_int:
            if bn.kind != "branched":
                continue
            all_ix = sorted(set(bn.core_indices) | set(bn.ext_a_indices) | set(bn.ext_b_indices))
            flag = _structural_flag(chrom, int(bp[all_ix[0]]), int(bp[all_ix[-1]]), float(cm[all_ix[0]]), float(cm[all_ix[-1]]))
            if flag in ("centromere", "inversion"):
                continue
            c_ix, a_ix, b_ix = list(bn.core_indices), list(bn.ext_a_indices), list(bn.ext_b_indices)
            ord_ix = c_ix + a_ix + b_ix
            st_all = np.array(list(bn.core_states) + list(bn.ext_a_states) + list(bn.ext_b_states), dtype=np.int8)
            mc, ma, mb = len(c_ix), len(a_ix), len(b_ix)
            maf_sub = maf[ord_ix]
            priors = np.clip(np.where(st_all == 1, maf_sub, 1.0 - maf_sub), 1e-4, 1.0 - 1e-4)
            o_01 = _orient(d_01[ord_ix], st_all)
            o_2 = _orient(d_2[ord_ix], st_all)
            bg_r1_o = _orient_probs(p_m0_ak[ord_ix][:, m_r1], st_all)
            bg_r2_o = _orient_probs(p_m0_ak[ord_ix][:, m_r2], st_all)
            models = fit_branch_templates(o_01, priors, mc, ma)
            bp_ord = bp[ord_ix].tolist()
            cols_ord = cols[ord_ix].tolist()
            cuts_blk = blocks(bp_ord, mc, paired=True)
            singles_blk = [choose_single(c, cols_ord, o_01[:, in_r0], o_01[:, in_r1], bg_r1_o) for c in cuts_blk]
            sc = score_masks(o_2, bg_r2_o, models, cuts_blk, singles_blk, mc + ma, strata_r2)
            comp = competition(o_2, mc, mc + ma, strata_r2)
            # Also count branch-attributed Atlas carriers for reference (strictly descriptive; requires >= 1 branch marker)
            at_a = _branch_date_summary(
                d_at, c_ix, a_ix, b_ix,
                list(bn.core_states), list(bn.ext_a_states), list(bn.ext_b_states), at_dates, at_sites,
            ) if arm == "real" else None
            at_b = _branch_date_summary(
                d_at, c_ix, b_ix, a_ix,
                list(bn.core_states), list(bn.ext_b_states), list(bn.ext_a_states), at_dates, at_sites,
            ) if arm == "real" else None
            pred_p = float(sc["p"])
            comp_p = float(comp["p"])
            internal_t2b[arm].append({
                "id": _canonical_id("br", chrom, cols_ord, st_all.tolist()),
                "chrom": chrom,
                "span_bp": [int(bp[all_ix[0]]), int(bp[all_ix[-1]])],
                "flag": flag,
                "counts": [mc, ma, mb],
                "cols": cols_ord,
                "states": st_all.tolist(),
                "pred_p": pred_p,
                "comp_p": comp_p,
                "vs_single_nats": round(float(sc["vs_single"]["nats"]), 3),
                "a_only_r2": int(comp["a_only"]),
                "b_only_r2": int(comp["b_only"]),
                "joint_r2": int(comp["joint"]),
                "exp_joint_r2": round(float(comp["expected"]), 2),
                "atlas_carriers_a": at_a,
                "atlas_carriers_b": at_b,
            })

    chrom_s = round(time.monotonic() - t0, 2)
    print(
        f"chr{chrom:02d} done in {chrom_s:.1f}s (M={m_tot}, m0={t_m0:.1f}s | "
        f"real T1={len(runs['real']['tier1'])} T2B={len(runs['real']['tier2b'])} intT2B={len(internal_t2b['real'])} | "
        f"shuf T1={len(runs['shuffle']['tier1'])} T2B={len(runs['shuffle']['tier2b'])})",
        flush=True,
    )
    return {
        "chrom": chrom,
        "n_markers": int(m_tot),
        "timing": {"m0_s": round(t_m0, 3), "total_s": chrom_s},
        "runs": runs,
        "internal_t2b": internal_t2b,
    }


def _merge_spans(spans: list[tuple[int, int, int]]) -> list[tuple[int, int, int]]:
    if not spans:
        return []
    out = []
    for c, lo, hi in sorted(spans):
        if out and out[-1][0] == c and lo <= out[-1][2]:
            out[-1] = (c, out[-1][1], max(out[-1][2], hi))
        else:
            out.append((c, lo, hi))
    return out


def _overlaps_any(c: int, lo: int, hi: int, by_chrom: dict[int, list[tuple[int, int]]]) -> bool:
    for a, b in by_chrom.get(c, ()):
        if lo <= b and a <= hi:
            return True
    return False


def _track5_phase3_audit(
    phase_dir: Path,
    pop_tsv: Path,
    chroms: list[int],
    minor_by_col: dict[int, int],
    bp_by_col: dict[int, int],
    atlas_t1_defs: list[dict[str, Any]],
    atlas_t2b_defs: list[dict[str, Any]],
    rev_t1_defs: list[dict[str, Any]],
    rev_t2b_defs: list[dict[str, Any]],
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Track 5: Audit all doubly-replicated ancient cores & branches on 1,399 1000G Phase 3 donors."""
    pmeta = json.loads((phase_dir / "phase.json").read_bytes())
    pop_to_super = {}
    all_pops = set()
    with pop_tsv.open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pop_to_super[row["pop"]] = row["super_pop"]
            all_pops.add(row["pop"])
    sorted_pops = sorted(all_pops)

    # Index targets by chromosome
    def _group_by_c(items):
        g = defaultdict(list)
        for it in items:
            g[int(it["chrom"])].append(it)
        return g

    g_at1 = _group_by_c(atlas_t1_defs)
    g_at2b = _group_by_c(atlas_t2b_defs)
    g_rt1 = _group_by_c(rev_t1_defs)
    g_rt2b = _group_by_c(rev_t2b_defs)

    summary_cohorts: dict[str, Counter] = defaultdict(Counter)
    flagged_rows: list[dict[str, Any]] = []
    self_checks: dict[str, int] = {}

    for c in chroms:
        npz_path = phase_dir / f"{c}.npz"
        verify(npz_path, pmeta["files"][f"{c}.npz"])
        with np.load(npz_path) as z:
            p_cols = z["cols"]
            first = z["first"]       # (M, 1399)
            opp = z["opposite"]      # (M, 1399)
            pop_ix = z["pop"]        # (1399,)
        col_to_row = {int(col): i for i, col in enumerate(p_cols)}
        # Build (M, 2798) copy matrix and (2798,) superpop labels
        haps = np.concatenate([first, opp], axis=1)  # (M, 2798)
        super_1399 = np.array([pop_to_super[sorted_pops[int(ix)]] for ix in pop_ix])
        super_2798 = np.concatenate([super_1399, super_1399])
        sp_masks = {sp: (super_2798 == sp) for sp in ("EUR", "SAS", "EAS", "AMR", "AFR")}

        def _score_hap(cols_list: list[int], states_list: list[int], *, check_repulsion: bool = False) -> dict[str, Any] | None:
            if not all(col in col_to_row for col in cols_list):
                return None
            r_ix = [col_to_row[col] for col in cols_list]
            targ = np.array([int(minor_by_col[col] == st) for col, st in zip(cols_list, states_list, strict=True)], dtype=np.int8)
            sub = haps[r_ix]
            match_each = (sub == targ[:, None])
            allele_counts = match_each.sum(axis=1)
            intact = match_each.all(axis=0)
            n_copies = int(intact.sum())
            sp_counts = {sp: int((intact & m).sum()) for sp, m in sp_masks.items()}
            min_pair_cis = -1
            n_sub_ge20 = 0
            if check_repulsion and n_copies <= 5 and len(cols_list) >= 3:
                m_len = len(cols_list)
                min_pair_cis = min(
                    int((match_each[i] & match_each[j]).sum())
                    for i in range(m_len) for j in range(i + 1, m_len)
                )
                for drop_i in range(m_len):
                    keep_m = [k for k in range(m_len) if k != drop_i]
                    if int(match_each[keep_m].all(axis=0).sum()) >= 20:
                        n_sub_ge20 += 1
            return {
                "copies": n_copies,
                "min_allele_copies": int(allele_counts.min()),
                "max_allele_copies": int(allele_counts.max()),
                "min_pair_cis": min_pair_cis,
                "n_sub_ge20": n_sub_ge20,
                "super_pops": sp_counts,
            }

        def _classify_core(res: dict[str, Any]) -> str:
            n = res["copies"]
            if n == 0:
                if res["n_sub_ge20"] >= 2 and 0 <= res["min_pair_cis"] <= 2:
                    return "repulsion_branch_composite"
                return "extinct_decoupled" if res["min_allele_copies"] >= 10 else "extinct_allele_absent"
            if n <= 5:
                return "depleted_modern"
            return "modern_present"

        # Score Tier 1 cohorts
        for cohort_name, items in (("atlas_to_akbari_t1", g_at1[c]), ("akbari_to_atlas_t1", g_rt1[c])):
            cnt = summary_cohorts[cohort_name]
            for it in items:
                cnt["total"] += 1
                res = _score_hap(it["cols"], it["states"], check_repulsion=True)
                if res is None:
                    cnt["unaligned"] += 1
                    continue
                cnt["aligned"] += 1
                if it["id"] in ("core_b70860c375c8b0c621c0", "core_b81a32884080e788d146"):
                    self_checks[it["id"]] = res["copies"]
                cls = _classify_core(res)
                cnt[cls] += 1
                if cls in ("repulsion_branch_composite", "extinct_decoupled", "extinct_allele_absent", "depleted_modern"):
                    flagged_rows.append({
                        "cohort": cohort_name,
                        "kind": "core",
                        "id": it["id"],
                        "chrom": c,
                        "start_bp": int(min(it["bp"])),
                        "end_bp": int(max(it["bp"])),
                        "n_markers": len(it["cols"]),
                        "max_maf": round(float(max(it["maf"])), 5),
                        "coldspot": int(bool(it.get("flag") or it.get("coldspot"))),
                        "status": cls,
                        "modern_copies": res["copies"],
                        "min_allele_modern": res["min_allele_copies"],
                        "min_pair_cis": res["min_pair_cis"],
                        "eur_copies": res["super_pops"]["EUR"],
                        "non_eur_copies": res["copies"] - res["super_pops"]["EUR"],
                        "ancient_info": it.get("ancient_info", ""),
                    })

        # Score Tier 2B branched cohorts
        for cohort_name, items in (("atlas_to_akbari_t2b", g_at2b[c]), ("akbari_to_atlas_t2b", g_rt2b[c])):
            cnt = summary_cohorts[cohort_name]
            for it in items:
                cnt["total"] += 1
                c_cols, a_cols, b_cols = it["core_cols"], it["ext_a_cols"], it["ext_b_cols"]
                c_st, a_st, b_st = it["core_states"], it["ext_a_states"], it["ext_b_states"]
                res_c = _score_hap(c_cols, c_st)
                res_a = _score_hap(c_cols + a_cols, c_st + a_st)
                res_b = _score_hap(c_cols + b_cols, c_st + b_st)
                res_ab = _score_hap(c_cols + a_cols + b_cols, c_st + a_st + b_st)
                if res_c is None or res_a is None or res_b is None or res_ab is None:
                    cnt["unaligned"] += 1
                    continue
                cnt["aligned"] += 1
                na, nb, nc, nab = res_a["copies"], res_b["copies"], res_c["copies"], res_ab["copies"]
                if na >= 1 and nb >= 1:
                    cnt["both_branches_present"] += 1
                if nab == 0:
                    cnt["zero_recombinant_ab"] += 1
                asym = (max(na, nb) >= 20 and min(na, nb) <= 2) or (max(na, nb) >= 5 and min(na, nb) == 0)
                if nc == 0 or (na == 0 and nb == 0):
                    cls = "extinct_both_branches"
                    cnt[cls] += 1
                elif asym:
                    cls = "asymmetric_branch_extinction" if min(na, nb) == 0 else "asymmetric_branch_depletion"
                    cnt[cls] += 1
                elif min(na, nb) <= 5:
                    cls = "depleted_branch"
                    cnt[cls] += 1
                else:
                    cls = "both_modern_present"
                    cnt[cls] += 1
                if cls != "both_modern_present":
                    flagged_rows.append({
                        "cohort": cohort_name,
                        "kind": "branch_family",
                        "id": it["id"],
                        "chrom": c,
                        "start_bp": int(it["span_bp"][0]),
                        "end_bp": int(it["span_bp"][1]),
                        "n_markers": len(c_cols) + len(a_cols) + len(b_cols),
                        "max_maf": -1.0,
                        "coldspot": int(bool(it.get("flag") or it.get("coldspot"))),
                        "status": cls,
                        "modern_copies": f"C={nc}|A={na}|B={nb}|AB={nab}",
                        "min_allele_modern": min(res_a["min_allele_copies"], res_b["min_allele_copies"]),
                        "min_pair_cis": -1,
                        "eur_copies": f"A={res_a['super_pops']['EUR']}|B={res_b['super_pops']['EUR']}",
                        "non_eur_copies": f"A={na - res_a['super_pops']['EUR']}|B={nb - res_b['super_pops']['EUR']}",
                        "ancient_info": it.get("ancient_info", ""),
                    })

    # Polarity self-check on chr17/chr1 if present in scored set
    if "core_b70860c375c8b0c621c0" in self_checks:
        check(self_checks["core_b70860c375c8b0c621c0"] == 134, f"Phase 3 polarity check 000 failed: {self_checks}")
    if "core_b81a32884080e788d146" in self_checks:
        check(self_checks["core_b81a32884080e788d146"] == 120, f"Phase 3 polarity check 111 failed: {self_checks}")

    return {
        "phase_manifest": pmeta["input"],
        "polarity_self_checks": self_checks,
        "cohorts": {k: dict(sorted(v.items())) for k, v in sorted(summary_cohorts.items())},
        "flagged_count": len(flagged_rows),
    }, flagged_rows


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(1 <= args.workers <= 16, "Choose 1..16 workers")
    versions = toolkit_versions()
    check(versions == VERSIONS, f"Toolkit version mismatch: {versions}")
    verify(HERE / "AKBARI_DISCOVERY_DESIGN.md", DESIGN_PIN)
    verify(HERE / "mini_y_families.json", SURVEY_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    for item in read_tsv(args.source / "checksums.tsv"):
        verify(args.source / "outputs" / item["file"], item["sha256"])
    verify(args.partition, PARTITION_PIN)
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.families_ledger, FAMILIES_LEDGER_PIN)

    chroms = _parse_chroms(args.chroms)
    serial_chroms = _parse_chroms(args.verify_serial_chroms) if args.verify_serial_chroms else []
    args.out.mkdir(parents=True, exist_ok=False)

    # 1. Load 45-panel Atlas (8,586 eval components + 2,069 reference) and Akbari test reps (4,909)
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    shared_tv = shared_tv_map(args.native_map, args.panel_dir / "markers.snp")
    shared_cols = set(shared_tv)

    ref_members = [data.cohort.members[i] for i in data.cohort.reference]
    ref_rows = np.array([m.panel_row for m in ref_members], dtype=np.int64)
    ref_assay = np.array([m.assay for m in ref_members], dtype=np.int64)

    cat_idx, fit_idx = representatives(data.cohort, args.release_dir)
    at_members = [data.cohort.members[i] for i in np.r_[cat_idx, fit_idx]]
    at_rows = np.array([m.panel_row for m in at_members], dtype=np.int64)
    at_assay = np.array([m.assay for m in at_members], dtype=np.int64)
    at_sites = np.array([m.site_id for m in at_members], dtype=np.int64)
    at_dates = np.array([
        0.5 * (m.reviewed_burial[0] + m.reviewed_burial[1]) if m.reviewed_burial is not None else float(m.mean_ce)
        for m in at_members
    ], dtype=np.float64)
    check(len(at_rows) == 8586, f"Expected 8,586 Atlas components, got {len(at_rows)}")
    uniq_sites = sorted(set(at_sites.tolist()))
    site_map = {s: i for i, s in enumerate(uniq_sites)}
    at_site_codes = np.array([site_map[s] for s in at_sites], dtype=np.int64)

    bundle_pins = {r["name"]: r for r in read_tsv(args.source / "outputs" / "bundle.tsv")}
    ak_packed, ak_roster, _ = load_packed_panel(args.capture_panel, pins=bundle_pins)
    ak_lookup = {r["genetic_id"]: i for i, r in enumerate(ak_roster)}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs" / "capture.tsv")}
    part_rows = {r["assay"]: r for r in read_tsv(args.partition)}
    test_ids = sorted(k for k, r in part_rows.items() if r["role"] == "test")
    check(len(test_ids) == 4909, "Expected 4,909 Akbari test reps")
    ak_rows = np.array([ak_lookup[k] for k in test_ids], dtype=np.int64)
    ak_assay = np.array([classify_assay(capture[k]["assay"]) for k in test_ids], dtype=np.int64)
    ak_roles = np.array([ak_lib.role("akbari", part_rows[k]["component"]) for k in test_ids], dtype=np.int64)

    axes = fit_loco_pca_suite(data.packed, data.tv, ref_rows, chroms, n_components=10)

    STATE.clear()
    STATE.update(
        data=data,
        axes=axes,
        shared_cols=shared_cols,
        ref_rows=ref_rows,
        ref_assay=ref_assay,
        at_rows=at_rows,
        at_assay=at_assay,
        at_sites=at_sites,
        at_site_codes=at_site_codes,
        n_at_sites=len(uniq_sites),
        at_dates=at_dates,
        ak_packed=ak_packed,
        ak_rows=ak_rows,
        ak_assay=ak_assay,
        ak_roles=ak_roles,
        n_boot=args.n_boot,
    )
    print(f"Loaded Stage E inputs in {time.monotonic() - started:.1f}s (chroms={len(chroms)}, workers={args.workers})", flush=True)

    if args.workers == 1 or len(chroms) == 1:
        res_by_c = {c: _process_chrom(c) for c in chroms}
    else:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            res_by_c = dict(zip(chroms, pool.map(_process_chrom, chroms), strict=True))

    def _det_view(d: dict[str, Any]) -> dict[str, Any]:
        return {
            "chrom": d["chrom"],
            "n_markers": d["n_markers"],
            "runs": {
                arm: {k: v for k, v in run_d.items() if k != "timing"}
                for arm, run_d in d["runs"].items()
            },
            "internal_t2b": d["internal_t2b"],
        }

    serial_digests = {}
    for sc in serial_chroms:
        check(sc in res_by_c, f"Serial check chrom {sc} not in run")
        ep = canonical(_det_view(res_by_c[sc]))
        es = canonical(_det_view(_process_chrom(sc)))
        check(ep == es, f"Worker-count determinism failed on chr{sc}")
        serial_digests[str(sc)] = sha256(es).hexdigest()

    # 2. Apply Tarone-Holm decisions across all chromosomes (real + shuffle)
    t1_ok = lambda r: (
        r["all_sufficient"]
        and r["pooled_over_single"] > 0.0
        and (r["pooled_ci_lo"] is not None and r["pooled_ci_lo"] > 0.0)
    )
    t2b_ok = lambda r: r["sufficient"]

    decisions: dict[str, Any] = {}
    admitted: dict[str, dict[str, list[dict[str, Any]]]] = {"real": {}, "shuffle": {}}
    for arm in ("real", "shuffle"):
        t1_clear, t1_cold, t2b_clear, t2b_cold = [], [], [], []
        for c in chroms:
            run_c = res_by_c[c]["runs"][arm]
            for r in run_c["tier1"]:
                (t1_cold if r["flag"] == "low_recombination" else t1_clear).append(r)
            for r in run_c["tier2b"]:
                (t2b_cold if r["flag"] == "low_recombination" else t2b_clear).append(r)

        def _score_fam(rows, fk, pk, ok_fn, alpha):
            if not rows:
                return {"n": 0, "testable": 0, "k_star": 0, "admitted": 0, "merged_intervals": 0}, []
            floors = [r[fk] for r in rows]
            ps = [r[pk] if ok_fn(r) else 1.0 for r in rows]
            tr = tarone_holm(floors, ps, alpha)
            adm = []
            for i, r in enumerate(rows):
                r["tarone_testable"] = bool(tr.testable[i])
                r["tarone_adjusted"] = float(tr.adjusted[i])
                r["admitted"] = bool(tr.passed[i])
                if r["admitted"]:
                    adm.append(r)
            spans = [
                (int(r["chrom"]), int(r["bp"][0]), int(r["bp"][-1])) if "bp" in r
                else (int(r["chrom"]), int(r["span_bp"][0]), int(r["span_bp"][1]))
                for r in adm
            ]
            d = {
                "n": len(rows),
                "testable": tr.n_testable,
                "k_star": tr.k_star,
                "admitted": len(adm),
                "merged_intervals": len(_merge_spans(spans)),
            }
            if adm and "maf" in adm[0]:
                d["mixed_polarity"] = sum(1 for r in adm if r["mixed_polarity"])
                d["by_maf_band"] = {
                    "all_lt03": sum(1 for r in adm if max(r["maf"]) < 0.03),
                    "max_03_05": sum(1 for r in adm if 0.03 <= max(r["maf"]) < 0.05),
                    "max_05_10": sum(1 for r in adm if 0.05 <= max(r["maf"]) < 0.10),
                    "max_10_25": sum(1 for r in adm if max(r["maf"]) >= 0.10),
                }
            return d, adm

        dec_arm = {}
        for fam_name, rows, fk, pk, ok_fn, alp in (
            ("tier1_clear", t1_clear, "max_floor", "max_p", t1_ok, ALPHA_T1_CLEAR),
            ("tier1_coldspot", t1_cold, "max_floor", "max_p", t1_ok, ALPHA_T1_COLD),
            ("tier2b_clear", t2b_clear, "max_floor", "max_p", t2b_ok, ALPHA_T2B_CLEAR),
            ("tier2b_coldspot", t2b_cold, "max_floor", "max_p", t2b_ok, ALPHA_T2B_COLD),
        ):
            dec_arm[fam_name], admitted[arm][fam_name] = _score_fam(rows, fk, pk, ok_fn, alp)
        decisions[arm] = dec_arm

    # 3. Load MINI_Y_FAMILIES admitted union intervals for novelty accounting & Track 5 lookups
    with gzip.open(args.ledger) as f:
        myf_led = json.loads(f.read())

    myf_t1_spans: dict[int, list[tuple[int, int]]] = defaultdict(list)
    myf_t2b_spans: dict[int, list[tuple[int, int]]] = defaultdict(list)
    myf_t1_by_id: dict[str, dict[str, Any]] = {}
    myf_t2b_by_id: dict[str, dict[str, Any]] = {}
    for dname in ("AB|real", "BA|real"):
        for tier in ("tier1_clear", "coldspot_t1"):
            for r in myf_led[dname][tier]:
                myf_t1_spans[int(r["chrom"])].append((int(r["bp"][0]), int(r["bp"][-1])))
                myf_t1_by_id.setdefault(r["id"], r)
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in myf_led[dname][tier]:
                myf_t2b_spans[int(r["chrom"])].append((int(r["span_bp"][0]), int(r["span_bp"][1])))
                myf_t2b_by_id.setdefault(r["id"], r)

    # Novelty accounting on Part 1 admitted reverse-direction definitions & intervals
    novelty: dict[str, Any] = {}
    for fam_name, ref_spans in (
        ("tier1_clear", myf_t1_spans),
        ("tier1_coldspot", myf_t1_spans),
        ("tier2b_clear", myf_t2b_spans),
        ("tier2b_coldspot", myf_t2b_spans),
    ):
        adm = admitted["real"][fam_name]
        nov_defs = []
        for r in adm:
            c = int(r["chrom"])
            lo, hi = (int(r["bp"][0]), int(r["bp"][-1])) if "bp" in r else (int(r["span_bp"][0]), int(r["span_bp"][1]))
            is_nov = not _overlaps_any(c, lo, hi, ref_spans)
            r["novel_vs_myf"] = is_nov
            if is_nov:
                nov_defs.append(r)
        nov_ivs = _merge_spans([
            (int(r["chrom"]), int(r["bp"][0]), int(r["bp"][-1])) if "bp" in r
            else (int(r["chrom"]), int(r["span_bp"][0]), int(r["span_bp"][1]))
            for r in nov_defs
        ])
        novelty[fam_name] = {
            "admitted_defs": len(adm),
            "novel_defs": len(nov_defs),
            "novel_merged_intervals": len(nov_ivs),
        }
        if nov_defs and "maf" in nov_defs[0]:
            novelty[fam_name]["novel_rare_lt03"] = sum(1 for r in nov_defs if max(r["maf"]) < 0.03)
            novelty[fam_name]["novel_lt05"] = sum(1 for r in nov_defs if max(r["maf"]) < 0.05)
            novelty[fam_name]["novel_mixed"] = sum(1 for r in nov_defs if r["mixed_polarity"])

    # 4. Part 2: Akbari-internal European-era reserve-ready branched candidates (Roles 0+1 -> Role 2; 0 reserve)
    all_atlas_t2b_spans: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for c, sp_list in myf_t2b_spans.items():
        all_atlas_t2b_spans[c].extend(sp_list)
    for fam_name in ("tier2b_clear", "tier2b_coldspot"):
        for r in admitted["real"][fam_name]:
            all_atlas_t2b_spans[int(r["chrom"])].append((int(r["span_bp"][0]), int(r["span_bp"][1])))

    int_summary = {}
    reserve_ready_rows = []
    for arm in ("real", "shuffle"):
        rows = [r for c in chroms for r in res_by_c[c]["internal_t2b"][arm]]
        if rows:
            p_adj = holm([r["pred_p"] for r in rows])
            c_adj = holm([r["comp_p"] for r in rows])
            for r, pq, cq in zip(rows, p_adj, c_adj, strict=True):
                r["pred_holm"] = float(pq)
                r["comp_holm"] = float(cq)
                r["passed_any"] = bool(pq <= ALPHA_INTERNAL or cq <= ALPHA_INTERNAL)
                r["passed_both"] = bool(pq <= ALPHA_INTERNAL and cq <= ALPHA_INTERNAL)
        passed = [r for r in rows if r.get("passed_any")]
        passed_both = [r for r in rows if r.get("passed_both")]
        nov_int = [
            r for r in passed
            if not _overlaps_any(int(r["chrom"]), int(r["span_bp"][0]), int(r["span_bp"][1]), all_atlas_t2b_spans)
        ]
        nov_int_ivs = _merge_spans([(int(r["chrom"]), int(r["span_bp"][0]), int(r["span_bp"][1])) for r in nov_int])
        int_summary[arm] = {
            "nominated_r01": len(rows),
            "passed_any_r2": len(passed),
            "passed_both_r2": len(passed_both),
            "novel_vs_atlas_defs": len(nov_int),
            "novel_vs_atlas_intervals": len(nov_int_ivs),
        }
        if arm == "real":
            reserve_ready_rows = nov_int

    # 5. Part 3: Track 5 Ancient-Only Haplotype Audit on 1,399 1000G Phase 3 living donors
    minor_by_col: dict[int, int] = {}
    bp_by_col: dict[int, int] = {}
    for c in chroms:
        for v in reference_markers(data.packed, ref_rows, data.tv[c], data.positions, data.regions):
            minor_by_col[v.col] = int(v.minor_draw)
            bp_by_col[v.col] = int(v.bp)

    # Gather Stage B Atlas->Akbari Tier 1 (1,960 passing vs M0) and Tier 2B (103 passing)
    with gzip.open(args.families_ledger) as f:
        fam_led = json.loads(f.read())
    cset = set(chroms)
    at1_defs = []
    for r in fam_led["t1_primary"]:
        if int(r["chrom"]) in cset and r["observed"]["passed_p_vs_bg"]:
            src = myf_t1_by_id[r["id"]]
            at1_defs.append({
                "id": r["id"],
                "chrom": int(r["chrom"]),
                "cols": src["cols"],
                "bp": src["bp"],
                "states": src["states"],
                "maf": src["maf"],
                "coldspot": bool(r["coldspot"]),
                "ancient_info": f"ak_hits={r['observed']['min_cut_hits']};pi={r['pi_full']:.4f}",
            })
    ab_full = {r["id"]: r for r in read_tsv(HERE / "akbari_branches.tsv")}
    ab_part = {r["id"]: r for r in read_tsv(HERE / "akbari_partial_branches.tsv")}
    at2b_defs = []
    for rid, src in sorted(myf_t2b_by_id.items()):
        if int(src["chrom"]) not in cset:
            continue
        tr = ab_full.get(rid) or ab_part.get(rid)
        if tr and (tr["prediction_pass"] == "1" or tr["competition_pass"] == "1"):
            at2b_defs.append({
                **src,
                "ancient_info": f"pred={tr['prediction_pass']};comp={tr['competition_pass']};a_only={tr['a_only']};b_only={tr['b_only']}",
            })

    rt1_defs = [
        {**r, "ancient_info": f"at_hits={r['min_hits']};at_sites={r['min_sites']};nov={int(r['novel_vs_myf'])}"}
        for fam in ("tier1_clear", "tier1_coldspot") for r in admitted["real"][fam]
    ]
    rt2b_defs = [
        {**r, "ancient_info": f"at_hits={r['branch_hits']};at_sites={r['branch_sites']};nov={int(r['novel_vs_myf'])}"}
        for fam in ("tier2b_clear", "tier2b_coldspot") for r in admitted["real"][fam]
    ]

    track5_summary, flagged_rows = _track5_phase3_audit(
        args.phase_dir, args.pop_tsv, chroms, minor_by_col, bp_by_col,
        at1_defs, at2b_defs, rt1_defs, rt2b_defs,
    )

    # 6. Write compact TSVs, compressed ledger archive, and summary JSON
    novel_br_tsv = args.out / "akbari_novel_branches.tsv"
    br_header = [
        "source", "id", "chrom", "start_bp", "end_bp", "coldspot", "mc", "ma", "mb",
        "atlas_hits_a", "atlas_hits_b", "atlas_sites_a", "atlas_sites_b",
        "weaker_gain_m1", "pooled_gain_m1", "incompat_ratio", "tarone_adjusted",
        "atlas_dates_a", "atlas_dates_b", "atlas_complete_dates_a", "atlas_complete_dates_b",
    ]
    novel_br_rows = []
    with novel_br_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(br_header)
        for fam in ("tier2b_clear", "tier2b_coldspot"):
            for r in sorted(admitted["real"][fam], key=lambda x: (x["chrom"], x["span_bp"][0], x["id"])):
                if not r["novel_vs_myf"]:
                    continue
                da, db = r["atlas_dates_a"], r["atlas_dates_b"]
                sa = f"{da['min_ce']}..{da['max_ce']}(n={da['n']},s={da['sites']})" if da["n"] else ""
                sb = f"{db['min_ce']}..{db['max_ce']}(n={db['n']},s={db['sites']})" if db["n"] else ""
                ca = (
                    f"{da['complete_min_ce']}..{da['complete_max_ce']}(n={da['complete_n']},s={da['complete_sites']})"
                    if da["complete_n"] else ""
                )
                cb = (
                    f"{db['complete_min_ce']}..{db['complete_max_ce']}(n={db['complete_n']},s={db['complete_sites']})"
                    if db["complete_n"] else ""
                )
                row = [
                    "akbari_to_atlas", r["id"], r["chrom"], r["span_bp"][0], r["span_bp"][1],
                    int(r["flag"] == "low_recombination"), len(r["core_cols"]), len(r["ext_a_cols"]), len(r["ext_b_cols"]),
                    r["branch_hits"][0], r["branch_hits"][1], r["branch_sites"][0], r["branch_sites"][1],
                    r["weaker_gain_m1"], r["pooled_gain_m1"], r["incompat_ratio"], f"{r['tarone_adjusted']:.6g}",
                    sa, sb, ca, cb,
                ]
                w.writerow(row)
                novel_br_rows.append(dict(zip(br_header, row)))

    t5_tsv = args.out / "ancient_only_haplotypes.tsv"
    t5_header = [
        "cohort", "kind", "id", "chrom", "start_bp", "end_bp", "n_markers", "max_maf", "coldspot",
        "status", "modern_copies", "min_allele_modern", "min_pair_cis", "eur_copies", "non_eur_copies", "ancient_info",
    ]
    with t5_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(t5_header)
        for r in sorted(flagged_rows, key=lambda x: (x["cohort"], x["status"], x["chrom"], x["start_bp"], x["id"])):
            w.writerow([r[k] for k in t5_header])

    ledger_gz = args.out / "akbari_discovery_ledger.json.gz"
    ledger_payload = {
        "admitted_real": admitted["real"],
        "reserve_ready_internal_t2b": reserve_ready_rows,
        "track5_flagged": flagged_rows,
    }
    with gzip.GzipFile(ledger_gz, mode="wb", compresslevel=6, mtime=0) as raw_gz:
        raw_gz.write(canonical(ledger_payload) + b"\n")

    suspended = {
        fam: decisions["shuffle"][fam]["admitted"] > 0
        for fam in ("tier1_clear", "tier1_coldspot", "tier2b_clear", "tier2b_coldspot")
    }
    suspended["internal_t2b"] = int_summary["shuffle"]["passed_any_r2"] > 0

    summary = {
        "design_sha256": DESIGN_PIN,
        "chroms": chroms,
        "inputs": {
            "catalog": catalog_pins(),
            "intake_sha256": INTAKE_PIN,
            "partition_sha256": PARTITION_PIN,
            "native_map_sha256": NATIVE_MAP_PIN,
            "families_ledger_sha256": FAMILIES_LEDGER_PIN,
            "survey_sha256": SURVEY_PIN,
        },
        "versions": {
            **versions,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "cohort": {
            "akbari_discovery_test_reps": len(test_ids),
            "atlas_eval_components": len(at_rows),
            "atlas_eval_sites": len(uniq_sites),
            "atlas_reference_m0_n": len(ref_rows),
            "reserve_spent": 0,
        },
        "decisions": decisions,
        "novelty_vs_myf": novelty,
        "internal_european_era_t2b": int_summary,
        "track5_ancient_only": track5_summary,
        "suspended": suspended,
        "serial_determinism": serial_digests,
        "per_chrom_timing": {str(c): res_by_c[c]["timing"] for c in chroms},
        "top_novel_branches": sorted(novel_br_rows, key=lambda r: (-float(r["pooled_gain_m1"]), r["id"]))[:20],
        "archive": {
            "novel_branches_tsv": {"bytes": novel_br_tsv.stat().st_size, "sha256": file_sha256(novel_br_tsv), "rows": len(novel_br_rows)},
            "ancient_only_tsv": {"bytes": t5_tsv.stat().st_size, "sha256": file_sha256(t5_tsv), "rows": len(flagged_rows)},
            "ledger_json_gz": {"bytes": ledger_gz.stat().st_size, "sha256": file_sha256(ledger_gz)},
        },
        "runtime_s": round(time.monotonic() - started, 2),
    }
    (args.out / "akbari_discovery.json").write_bytes(canonical(summary) + b"\n")
    print(
        f"Stage E done in {summary['runtime_s']}s | "
        f"T1 clear={decisions['real']['tier1_clear']['admitted']} (nov_ivs={novelty['tier1_clear']['novel_merged_intervals']}, shuf={decisions['shuffle']['tier1_clear']['admitted']}) | "
        f"T2B clear={decisions['real']['tier2b_clear']['admitted']} (nov_ivs={novelty['tier2b_clear']['novel_merged_intervals']}, shuf={decisions['shuffle']['tier2b_clear']['admitted']}) | "
        f"T2B cold={decisions['real']['tier2b_coldspot']['admitted']} (nov_ivs={novelty['tier2b_coldspot']['novel_merged_intervals']}) | "
        f"intT2B nov={int_summary['real']['novel_vs_atlas_intervals']} (shuf={int_summary['shuffle']['passed_any_r2']}) | "
        f"Track5 flagged={len(flagged_rows)}",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "release-dir", "panel-dir", "source", "native-map",
        "capture-panel", "partition", "ledger", "families-ledger",
        "phase-dir", "pop-tsv", "out",
    ):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--chroms", default="1-22")
    p.add_argument("--verify-serial-chroms", default="21,22")
    p.add_argument("--workers", type=int, default=12)
    p.add_argument("--n-boot", type=int, default=500)
    run(p.parse_args())
