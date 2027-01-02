"""Targeted autosomal recombination-trough search for near-clonal (`mini-Y`) branched families.

Implements `audits/MINI_Y_TROUGH_SEARCH_DESIGN.md`:
- Unascertained dual-scale (`20 kb` + `50 kb`) `< 0.10 cM/Mb` autosomal recombination-trough
  selection (cross-checked against Atlas `markers.snp < 0.20 cM/Mb`, tiled to `<= 80 kb`
  windows, zero genotype access).
- Stage 1: De novo diploid `K = 1` vs. `K = 2` two-copy EM discovery on combined transversions
  and Stage-C-cleared `partial`-UDG transitions strictly inside Akbari `Roles 0+1` (`2,802`
  unrelated components), out-of-sample Tarone-Holm replication in Akbari `Role 2` (`1,402`
  unrelated components; `alpha = 0.04` branched + `0.01` secondary `nested_k2`), and `5`
  complete matched-stratum shuffled negative-control replays.
- Stage 2: Interior and `±100 kb` flanking marker densification (`Roles 0+1` -> `Role 2`
  `Holm <= 0.05` + `5` shuffled null replays) on all `Role 2`-replicated branched loci.
- Stage 3: Blind living `1000G` Phase 3 (`N = 688` superpopulation-matched) canonical
  `DEFINITIONS.md` regime scoring, within-superpopulation Hardy-Weinberg `F_IS` paralog
  screening, physical-spacing/UDG audits, and orthogonal 45-panel Atlas, `101`-genome ancient
  diploid, Ensembl GRCh37 `e71` EPO / archaic rooting, and RefSeq gene annotations.

Zero Akbari reserve groups are accessed (`reserve_spent = 0`).
"""
from __future__ import annotations

import argparse
from bisect import bisect_left, bisect_right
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
import tarfile
import time
from typing import Any, Sequence

import h5py
import numpy as np
import scipy
from scipy.stats import fisher_exact

from pattern_atlas.adapters import phase3
from pattern_atlas.adapters.discovery import file_sha256, load_packed_panel, read_tsv, toolkit_versions, unpack_dosage
from pattern_atlas.builders.inputs import CHROMS, VERSIONS
from pattern_atlas.models import diploid_patterns as dp
from pattern_atlas.models.baselines import (
    build_pc_strata,
    fit_loco_pca_suite,
    fit_logistic_ridge_prior,
    predict_logistic_ridge_prior,
    project_pca_ridge,
    tech_design_matrix,
)
from pattern_atlas.models.evolutionary_order import (
    classify_intermediate_haplotype,
    holm_adjust,
    score_evolutionary_polarity,
)
from pattern_atlas.models.family_taxonomy import score_phased_densified_locus
from pattern_atlas.models.historical_biographies import classify_haplotype_regime
from pattern_atlas.models.lineage_families import evaluate_branched_family, tarone_holm
from pattern_atlas.models.linked_cores import shuffle_rows
from pattern_atlas.models.markers import MASKED_BP
from pattern_atlas.models.regime_calibration import compute_haplotype_regime_metrics
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws
from pattern_atlas.models.trough_search import (
    discover_trough_candidates,
    evaluate_nested_k2_candidate,
    hwe_paralog_audit,
    select_recombination_troughs,
    spacing_and_udg_audit,
)
from pattern_atlas.research import akbari as ak_lib
from pattern_atlas.research.akbari import canonical, check, verify
from pattern_atlas.research.cohorts import MACRO_REGIONS, classify_assay
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "ee961a3f80552878a9078a1003a045ae7328bcfaca94ca58f1e0596030b41afc"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
CHRX_H5_PIN = "eae21921df71190b7f3be2c9669353092fc12ea4429f530cca9c25163ea2255a"
EPO_TAR_PIN = "5ec0d8bb169ea820f737492ee07e9a3d07063c0e4bc1449e65cc5588043e5a0f"
ARCHAIC_PANEL_PIN = "b8eb3382d1cb740c4a7145cd524646a0fb727c3ac408466b22bf36f89f1ebed0"
REFSEQ_PIN = "25d7be987073d8ecadb042da87837bfc469e432ec044353a5f28c8e9fa893238"
MARKERS_SNP_PIN = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"

ALPHA_BRANCHED = 0.04
ALPHA_NESTED = 0.01
N_NULL_REPLAYS = 5
SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
TV_NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G")})
PRIMARY_NEAN = ("AltaiNeanderthal.DG", "Vindija.DG", "Chagyrskaya8.DG")
PRIMARY_DEN = ("Denisova3.DG", "Denisova25.SG")

# GRCh37 centromere gaps in kilobases, chr 1..22.
CENTROMERE_KB = [
    (121300, 144650), (92150, 95450), (90400, 93550), (49050, 52750), (46250, 49600),
    (58750, 62000), (57800, 61900), (43750, 46950), (39100, 71050), (39100, 42500),
    (51500, 54900), (34800, 37900), (0, 19250), (0, 20250), (0, 22800), (35200, 46550),
    (22150, 25400), (15200, 18600), (24450, 27850), (26300, 29550), (0, 14650), (0, 16900),
]

_SHARED: dict[str, Any] = {}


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


def _is_struct_masked(chrom: int, bp: int) -> bool:
    lo_kb, hi_kb = CENTROMERE_KB[chrom - 1]
    if lo_kb * 1000 - 3_000_000 <= bp <= hi_kb * 1000 + 3_000_000:
        return True
    mb = MASKED_BP.get(chrom)
    if mb is not None and mb[0] <= bp <= mb[1]:
        return True
    if chrom == 17 and 43_500_000 <= bp <= 45_000_000:
        return True
    return False


def _native_rows(path: Path, rows: list[int], cols: list[int], total_ind: int) -> np.ndarray:
    width = 308254
    check(path.stat().st_size == 48 + total_ind * width, "Unexpected TGENO.geno dimensions")
    mat = np.memmap(path, mode="r", dtype=np.uint8, offset=48, shape=(total_ind, width))
    ix = np.asarray(cols, dtype=np.int64)
    y = (mat[np.ix_(rows, ix >> 2)] >> (6 - 2 * (ix & 3)).astype(np.uint8)) & 3
    check(not (y == 1).any(), "Heterozygous call in capture TGENO")
    return single_draws(y).T


def _fit_m0_for_indices(
    o_tr: np.ndarray,
    x_tr: np.ndarray,
    x_ev: np.ndarray,
    maf01: np.ndarray,
    indices: Sequence[int],
) -> tuple[dict[int, np.ndarray], dict[int, np.ndarray]]:
    """Fit M0 ridge logistic baseline strictly on `Roles 0+1` for requested marker indices."""
    p_tr_map: dict[int, np.ndarray] = {}
    p_ev_map: dict[int, np.ndarray] = {}
    for j in sorted(set(int(u) for u in indices)):
        y = o_tr[j]
        obs = y >= 0
        prior = float(np.clip(maf01[j], 1e-4, 0.49))
        if int(obs.sum()) < 20 or int((y[obs] == 1).sum()) < 2:
            p_tr_map[j] = np.full(x_tr.shape[0], prior, dtype=np.float64)
            p_ev_map[j] = np.full(x_ev.shape[0], prior, dtype=np.float64)
            continue
        inter, coef = fit_logistic_ridge_prior(x_tr[obs], (y[obs] == 1).astype(np.float64), prior)
        p_tr_map[j] = predict_logistic_ridge_prior(x_tr, inter, coef, error=ERROR_RATE)
        p_ev_map[j] = predict_logistic_ridge_prior(x_ev, inter, coef, error=ERROR_RATE)
    return p_tr_map, p_ev_map


def _stage1_chrom(chrom: int) -> dict[str, Any]:
    """Run unascertained trough selection + Stage 1 discovery & Role 2 evaluation (+ 5 nulls)."""
    t0 = time.monotonic()
    s = _SHARED
    ak = s["ak"]
    native_c = s["native_elig_by_chrom"][chrom]  # sorted list of (bp, cm, nat_col, a1, a2, is_tv)
    atlas_bps, atlas_cms = s["atlas_map_by_chrom"][chrom]
    cat_iv = s["catalog_iv_by_chrom"].get(chrom, [])

    bps_all = np.array([x[0] for x in native_c], dtype=np.int64)
    cms_all = np.array([x[1] for x in native_c], dtype=np.float64)
    tv_all = np.array([x[5] for x in native_c], dtype=bool)
    troughs, search_wins = select_recombination_troughs(
        chrom, bps_all, cms_all, atlas_bps, atlas_cms, tv_all, catalog_intervals=cat_iv,
    )

    if not search_wins:
        return {
            "chrom": chrom,
            "n_troughs": 0,
            "n_windows": 0,
            "n_trough_markers": 0,
            "trough_bp_sum": 0,
            "troughs": [],
            "arms": {arm: {"branched": [], "nested": [], "counts": {}} for arm in ["real"] + [f"null_{k}" for k in range(N_NULL_REPLAYS)]},
            "timing_s": round(time.monotonic() - t0, 3),
        }

    # Build compact trough-marker coordinate space (preserving contiguous slices inside each trough!)
    orig_to_compact: dict[int, int] = {}
    compact_orig_ix: list[int] = []
    for tr in troughs:
        for k in range(int(tr["i0"]), int(tr["i1"]) + 1):
            if k not in orig_to_compact:
                orig_to_compact[k] = len(compact_orig_ix)
                compact_orig_ix.append(k)

    c_bps = np.array([native_c[k][0] for k in compact_orig_ix], dtype=np.int64)
    c_cms = np.array([native_c[k][1] for k in compact_orig_ix], dtype=np.float64)
    c_nat_cols = [int(native_c[k][2]) for k in compact_orig_ix]
    c_alleles = [(native_c[k][3], native_c[k][4]) for k in compact_orig_ix]
    c_is_tv = [bool(native_c[k][5]) for k in compact_orig_ix]

    c_wins = []
    for w in search_wins:
        wc = dict(w)
        wc["i0"] = orig_to_compact[int(w["i0"])]
        wc["i1"] = orig_to_compact[int(w["i1"])]
        c_wins.append(wc)

    # Read native TGENO strictly for the 4,204 non-reserve partial-UDG test representatives (0 reserve!)
    mat_par = _native_rows(s["native_geno"], ak["par_src_rows"], c_nat_cols, ak["native_total_ind"])
    r0_ix, r1_ix, r2_ix = ak["par_r0"], ak["par_r1"], ak["par_r2"]
    r01_ix = np.concatenate([r0_ix, r1_ix])

    # Project LOCO PC1..PC10 from untouched Atlas reference axes onto Akbari partial-UDG test reps
    axis = s["axes"][chrom]
    pcs_par, cov_par = project_pca_ridge(s["ak_packed"], ak["par_packed_rows"], axis)
    check(np.isfinite(pcs_par).all() and np.isfinite(cov_par).all(), f"PCA non-finite chr{chrom}")
    x_par = tech_design_matrix(pcs_par, ak["par_assay"], cov_par)
    x_01 = x_par[r01_ix]
    x_2 = x_par[r2_ix]

    strata_r0, _ = build_pc_strata(pcs_par[r0_ix], ak["par_assay"][r0_ix], cov_par[r0_ix], target_size=32)
    strata_r1, _ = build_pc_strata(pcs_par[r1_ix], ak["par_assay"][r1_ix], cov_par[r1_ix], target_size=32)
    strata_r2, _ = build_pc_strata(pcs_par[r2_ix], ak["par_assay"][r2_ix], cov_par[r2_ix], target_size=32)

    r2_comp_ids = ak["par_r2_comp_ids"]
    r2_regera_ids = ak["par_r2_regera_ids"]

    d0_real = mat_par[:, r0_ix]
    d1_real = mat_par[:, r1_ix]
    d2_real = mat_par[:, r2_ix]

    arms_out: dict[str, Any] = {}
    arm_names = ["real"] + [f"null_{k}" for k in range(N_NULL_REPLAYS)]
    for arm in arm_names:
        if arm == "real":
            d0, d1, d2 = d0_real, d1_real, d2_real
        else:
            rep_k = int(arm.split("_")[1])
            rng0 = np.random.default_rng(deterministic_seed(f"trough-null|{chrom}|{rep_k}|r0"))
            rng1 = np.random.default_rng(deterministic_seed(f"trough-null|{chrom}|{rep_k}|r1"))
            rng2 = np.random.default_rng(deterministic_seed(f"trough-null|{chrom}|{rep_k}|r2"))
            d0 = shuffle_rows(rng0, d0_real, strata_r0)
            d1 = shuffle_rows(rng1, d1_real, strata_r1)
            d2 = shuffle_rows(rng2, d2_real, strata_r2)

        disc = discover_trough_candidates(chrom, d0, d1, c_bps, c_wins)
        o01 = disc["o01"]
        maf01 = disc["maf01"]
        m1_col = disc["minor_is_1"][:, None]
        o2 = np.where(d2 < 0, -1, np.where(m1_col, d2, 1 - d2)).astype(np.int8)

        # Fit M0 strictly on Roles 0+1 for all nominated marker indices
        need_ix: set[int] = set()
        for c in disc["branched"]:
            need_ix.update(c["core_ix"] + c["ext_a_ix"] + c["ext_b_ix"])
        for c in disc["nested"]:
            need_ix.update(c["core_ix"] + c["ext_d_ix"])
        p_tr_map, p_ev_map = _fit_m0_for_indices(o01, x_01, x_2, maf01, sorted(need_ix))

        br_rows: list[dict[str, Any]] = []
        for cand in disc["branched"]:
            all_loc = cand["core_ix"] + cand["ext_a_ix"] + cand["ext_b_ix"]
            loc_map = {u: idx for idx, u in enumerate(all_loc)}
            sub_tr = o01[all_loc]
            sub_ev = o2[all_loc]
            sub_m0_tr = np.stack([p_tr_map[u] for u in all_loc], axis=0)
            sub_m0_ev = np.stack([p_ev_map[u] for u in all_loc], axis=0)
            sub_maf = maf01[all_loc]
            mc = len(cand["core_ix"])
            ma = len(cand["ext_a_ix"])
            mb = len(cand["ext_b_ix"])
            c_loc = list(range(0, mc))
            a_loc = list(range(mc, mc + ma))
            b_loc = list(range(mc + ma, mc + ma + mb))

            ev = evaluate_branched_family(
                sub_tr, sub_ev, c_loc, a_loc, b_loc,
                cand["core_st"], cand["ext_a_st"], cand["ext_b_st"],
                sub_m0_tr, sub_m0_ev, sub_maf, strata_r2, r2_comp_ids,
                n_boot=s["n_boot"], boot_seed=f"br|{arm}|{chrom}|{cand['def_id']}",
            )
            # Mandatory (region x 500-yr-epoch) cluster-bootstrap sensitivity on sufficient candidates
            regera_sens = None
            if ev["sufficient"]:
                ev_re = evaluate_branched_family(
                    sub_tr, sub_ev, c_loc, a_loc, b_loc,
                    cand["core_st"], cand["ext_a_st"], cand["ext_b_st"],
                    sub_m0_tr, sub_m0_ev, sub_maf, strata_r2, r2_regera_ids,
                    n_boot=s["n_boot"], boot_seed=f"br_re|{arm}|{chrom}|{cand['def_id']}",
                )
                regera_sens = {
                    "sufficient_regera": bool(ev_re["sufficient"]),
                    "branch_regera_clusters": [int(ev_re["branch_sites"][0]), int(ev_re["branch_sites"][1])],
                    "core_ci_lo_regera": round(float(ev_re["core_ci_lo"]), 4) if math.isfinite(float(ev_re["core_ci_lo"])) else None,
                    "pooled_ci_lo_regera": round(float(ev_re["pooled_ci_lo"]), 4) if math.isfinite(float(ev_re["pooled_ci_lo"])) else None,
                    "weaker_ci_lo_regera": round(float(ev_re["weaker_ci_lo"]), 4) if math.isfinite(float(ev_re["weaker_ci_lo"])) else None,
                }

            def _pack_part(ixs: list[int], sts: list[int]) -> list[dict[str, Any]]:
                out_p = []
                for u, st in zip(ixs, sts, strict=True):
                    m1 = bool(disc["minor_is_1"][u])
                    # First-allele required state: if minor_is_1 then req_a1 == st else req_a1 == 1 - st
                    req_a1 = int(st) if m1 else int(1 - st)
                    out_p.append({
                        "bp": int(c_bps[u]),
                        "cm": round(float(c_cms[u]), 6),
                        "nat_col": int(c_nat_cols[u]),
                        "alleles": [c_alleles[u][0], c_alleles[u][1]],
                        "is_tv": bool(c_is_tv[u]),
                        "minor_is_1": m1,
                        "state": int(st),
                        "req_a1": req_a1,
                        "maf01": round(float(maf01[u]), 5),
                    })
                return out_p

            rec = {
                "kind": "branched",
                "def_id": cand["def_id"],
                "chrom": chrom,
                "trough_id": cand["trough_id"],
                "win_id": cand["win_id"],
                "trough_class": cand["trough_class"],
                "rate_band": cand["rate_band"],
                "trough_rate_native": cand["trough_rate_native"],
                "trough_rate_atlas": cand["trough_rate_atlas"],
                "catalog_overlap": cand["catalog_overlap"],
                "overlap_loci": cand["overlap_loci"],
                "start_bp": cand["start_bp"],
                "end_bp": cand["end_bp"],
                "span_bp": cand["span_bp"],
                "span_class": cand["span_class"],
                "lrt": cand["lrt"],
                "bic_gain": cand["bic_gain"],
                "pi_bg": cand["pi_bg"],
                "mass_a": cand["mass_a"],
                "mass_b": cand["mass_b"],
                "r0_a_only": cand["r0_a_only"],
                "r0_b_only": cand["r0_b_only"],
                "r1_a_only": cand["r1_a_only"],
                "r1_b_only": cand["r1_b_only"],
                "core": _pack_part(cand["core_ix"], cand["core_st"]),
                "ext_a": _pack_part(cand["ext_a_ix"], cand["ext_a_st"]),
                "ext_b": _pack_part(cand["ext_b_ix"], cand["ext_b_st"]),
                "eval_r2": {
                    "pi_core": round(float(ev["pi_core"]), 5),
                    "core_gain_m0": round(float(ev["core_gain_m0"]), 4),
                    "core_ci_lo": round(float(ev["core_ci_lo"]), 4) if math.isfinite(float(ev["core_ci_lo"])) else None,
                    "branch_hits": [int(ev["branch_hits"][0]), int(ev["branch_hits"][1])],
                    "gain_a_vs_m1": round(float(ev["gain_a_vs_m1"]), 4),
                    "gain_b_vs_m1": round(float(ev["gain_b_vs_m1"]), 4),
                    "pooled_gain_m1": round(float(ev["pooled_gain_m1"]), 4),
                    "pooled_ci_lo": round(float(ev["pooled_ci_lo"]), 4) if math.isfinite(float(ev["pooled_ci_lo"])) else None,
                    "weaker_gain_m1": round(float(ev["weaker_gain_m1"]), 4),
                    "weaker_gain_m0": round(float(ev["weaker_gain_m0"]), 4),
                    "weaker_ci_lo": round(float(ev["weaker_ci_lo"]), 4) if math.isfinite(float(ev["weaker_ci_lo"])) else None,
                    "obs_incompat_ab": int(ev["obs_incompat_ab"]),
                    "exp_incompat_ab": round(float(ev["exp_incompat_ab"]), 3),
                    "incompat_ratio": round(float(ev["incompat_ratio"]), 4),
                    "max_floor": float(ev["max_floor"]),
                    "max_p": float(ev["max_p"]),
                    "sufficient": bool(ev["sufficient"]),
                    "regera_sensitivity": regera_sens,
                },
            }
            br_rows.append(rec)

        nst_rows: list[dict[str, Any]] = []
        for cand in disc["nested"]:
            all_loc = cand["core_ix"] + cand["ext_d_ix"]
            sub_tr = o01[all_loc]
            sub_ev = o2[all_loc]
            sub_m0_tr = np.stack([p_tr_map[u] for u in all_loc], axis=0)
            sub_m0_ev = np.stack([p_ev_map[u] for u in all_loc], axis=0)
            sub_maf = maf01[all_loc]
            mc = len(cand["core_ix"])
            md = len(cand["ext_d_ix"])
            ev_n = evaluate_nested_k2_candidate(
                sub_tr, sub_ev, list(range(0, mc)), list(range(mc, mc + md)),
                cand["core_st"], cand["ext_d_st"],
                sub_m0_tr, sub_m0_ev, sub_maf, strata_r2, r2_comp_ids,
                n_boot=s["n_boot"], boot_seed=f"nst|{arm}|{chrom}|{cand['def_id']}",
            )

            def _pack_n(ixs: list[int], sts: list[int]) -> list[dict[str, Any]]:
                out_p = []
                for u, st in zip(ixs, sts, strict=True):
                    m1 = bool(disc["minor_is_1"][u])
                    req_a1 = int(st) if m1 else int(1 - st)
                    out_p.append({
                        "bp": int(c_bps[u]),
                        "cm": round(float(c_cms[u]), 6),
                        "nat_col": int(c_nat_cols[u]),
                        "alleles": [c_alleles[u][0], c_alleles[u][1]],
                        "is_tv": bool(c_is_tv[u]),
                        "minor_is_1": m1,
                        "state": int(st),
                        "req_a1": req_a1,
                        "maf01": round(float(maf01[u]), 5),
                    })
                return out_p

            nst_rows.append({
                "kind": "nested_k2",
                "def_id": cand["def_id"],
                "chrom": chrom,
                "trough_id": cand["trough_id"],
                "win_id": cand["win_id"],
                "trough_class": cand["trough_class"],
                "rate_band": cand["rate_band"],
                "trough_rate_native": cand["trough_rate_native"],
                "trough_rate_atlas": cand["trough_rate_atlas"],
                "catalog_overlap": cand["catalog_overlap"],
                "overlap_loci": cand["overlap_loci"],
                "start_bp": cand["start_bp"],
                "end_bp": cand["end_bp"],
                "span_bp": cand["span_bp"],
                "span_class": cand["span_class"],
                "lrt": cand["lrt"],
                "bic_gain": cand["bic_gain"],
                "pi_bg": cand["pi_bg"],
                "core": _pack_n(cand["core_ix"], cand["core_st"]),
                "ext_d": _pack_n(cand["ext_d_ix"], cand["ext_d_st"]),
                "eval_r2": ev_n,
            })

        arms_out[arm] = {"branched": br_rows, "nested": nst_rows, "counts": disc["counts"]}

    elapsed = round(time.monotonic() - t0, 3)
    print(
        f"Stage1 chr{chrom:02d} done in {elapsed:.1f}s "
        f"(troughs={len(troughs)} wins={len(search_wins)} M={len(c_bps)} | "
        f"real br={len(arms_out['real']['branched'])} nst={len(arms_out['real']['nested'])} | "
        f"null_br={[len(arms_out[f'null_{k}']['branched']) for k in range(N_NULL_REPLAYS)]})",
        flush=True,
    )
    return {
        "chrom": chrom,
        "n_troughs": len(troughs),
        "n_windows": len(search_wins),
        "n_trough_markers": len(c_bps),
        "trough_bp_sum": sum(int(t["span_bp"]) for t in troughs),
        "troughs": troughs,
        "arms": arms_out,
        "timing_s": elapsed,
    }


def _stage2_densify_chrom(chrom: int) -> dict[str, Any]:
    """Stage 2: `±100 kb` interior/flanking marker densification (`Roles 0+1` -> `Role 2` Holm <= 0.05)."""
    s = _SHARED
    loci = s["admitted_br_by_chrom"].get(chrom, [])
    if not loci:
        return {"chrom": chrom, "passed_by_id": {}, "null_counts": [0] * N_NULL_REPLAYS, "rows": []}

    ak = s["ak"]
    native_c = s["native_elig_by_chrom"][chrom]  # sorted list of (bp, cm, nat_col, a1, a2, is_tv)
    nat_bps = np.array([x[0] for x in native_c], dtype=np.int64)

    need_nc: set[int] = set()
    loc_cands: dict[str, list[int]] = {}
    for loc in loci:
        did = loc["def_id"]
        def_bps = set()
        for part in ("core", "ext_a", "ext_b"):
            for m in loc[part]:
                def_bps.add(int(m["bp"]))
                need_nc.add(int(m["nat_col"]))
        j0 = int(np.searchsorted(nat_bps, int(loc["start_bp"]) - 100_000, side="left"))
        j1 = int(np.searchsorted(nat_bps, int(loc["end_bp"]) + 100_000, side="right"))
        cands = []
        for idx in range(j0, j1):
            bp, _, nc, _, _, _ = native_c[idx]
            if int(bp) in def_bps:
                continue
            cands.append(idx)
            need_nc.add(int(nc))
        loc_cands[did] = cands

    sorted_nc = sorted(need_nc)
    nc_to_r = {nc: i for i, nc in enumerate(sorted_nc)}
    mat_par = _native_rows(s["native_geno"], ak["par_src_rows"], sorted_nc, ak["native_total_ind"])
    i0, i1, i2 = ak["par_r0"], ak["par_r1"], ak["par_r2"]

    passed_by_id: dict[str, list[dict[str, Any]]] = {}
    all_rows: list[list[Any]] = []
    null_counts = [0] * N_NULL_REPLAYS

    for loc in loci:
        did = loc["def_id"]

        def _attr(part_list: list[dict[str, Any]]) -> tuple[np.ndarray, np.ndarray]:
            sub = mat_par[[nc_to_r[int(m["nat_col"])] for m in part_list]]
            req = np.asarray([int(m["req_a1"]) for m in part_list], dtype=np.int8)[:, None]
            obs = sub >= 0
            hit = sub == req
            any_ok = (obs.sum(axis=0) >= 1) & ((obs & (~hit)).sum(axis=0) == 0)
            zero = (obs & hit).sum(axis=0) == 0
            return any_ok, zero

        c_ok, _ = _attr(loc["core"])
        a_ok, a_z = _attr(loc["ext_a"])
        b_ok, b_z = _attr(loc["ext_b"])
        y_br = np.full(mat_par.shape[1], -1, dtype=np.int8)
        y_br[c_ok & a_ok & b_z] = 1
        y_br[c_ok & b_ok & a_z] = 0

        cands = loc_cands[did]

        def _screen(perm_rng: np.random.Generator | None) -> list[dict[str, Any]]:
            nom: list[dict[str, Any]] = []
            p2s: list[float] = []
            for idx in cands:
                bp, _, nc, a1, a2, is_tv = native_c[idx]
                row_x = mat_par[nc_to_r[int(nc)]]
                x0 = row_x[i0] if perm_rng is None else perm_rng.permutation(row_x[i0])
                x1 = row_x[i1] if perm_rng is None else perm_rng.permutation(row_x[i1])
                y0, y1 = y_br[i0], y_br[i1]
                ok0 = (y0 >= 0) & (x0 >= 0)
                ok1 = (y1 >= 0) & (x1 >= 0)
                if int(ok0.sum()) < 20 or int(ok1.sum()) < 20:
                    continue
                y0s, x0s = y0[ok0].astype(np.float64), x0[ok0].astype(np.float64)
                y1s, x1s = y1[ok1].astype(np.float64), x1[ok1].astype(np.float64)
                if y0s.var() <= 1e-12 or x0s.var() <= 1e-12 or y1s.var() <= 1e-12 or x1s.var() <= 1e-12:
                    continue
                z0 = float(((y0s - y0s.mean()) * (x0s - x0s.mean())).mean() / math.sqrt(y0s.var() * x0s.var())) * math.sqrt(len(y0s))
                z1 = float(((y1s - y1s.mean()) * (x1s - x1s.mean())).mean() / math.sqrt(y1s.var() * x1s.var())) * math.sqrt(len(y1s))
                if abs(z0) < 3.0 or abs(z1) < 3.0 or (z0 * z1 <= 0.0):
                    continue
                eff_sign = 1 if z0 > 0 else -1

                x2 = row_x[i2] if perm_rng is None else perm_rng.permutation(row_x[i2])
                y2 = y_br[i2]
                ok2 = (y2 >= 0) & (x2 >= 0)
                if int(ok2.sum()) < 10:
                    continue
                n11 = int(((y2[ok2] == 1) & (x2[ok2] == 1)).sum())
                n10 = int(((y2[ok2] == 1) & (x2[ok2] == 0)).sum())
                n01 = int(((y2[ok2] == 0) & (x2[ok2] == 1)).sum())
                n00 = int(((y2[ok2] == 0) & (x2[ok2] == 0)).sum())
                _, fp2 = fisher_exact([[n11, n10], [n01, n00]], alternative="greater" if eff_sign > 0 else "less")
                side = "inside" if (int(loc["start_bp"]) <= int(bp) <= int(loc["end_bp"])) else ("left" if int(bp) < int(loc["start_bp"]) else "right")
                nom.append({
                    "bp": int(bp),
                    "alleles": [a1, a2],
                    "eff_sign": eff_sign,
                    "arm": "tv" if is_tv else "ti",
                    "side": side,
                    "nat_col": int(nc),
                    "z0": round(z0, 3),
                    "z1": round(z1, 3),
                    "r2_p": float(fp2),
                })
                p2s.append(float(fp2))
            qs = holm_adjust(p2s)
            out_p = []
            for rec, qv in zip(nom, qs, strict=True):
                rec["r2_holm"] = round(float(qv), 6)
                if qv <= 0.05:
                    out_p.append(rec)
            return out_p

        passed_real = _screen(None)
        passed_by_id[did] = passed_real
        for m in passed_real:
            all_rows.append([
                did, chrom, m["bp"], f"{m['alleles'][0]}/{m['alleles'][1]}", m["arm"], m["side"],
                m["eff_sign"], m["z0"], m["z1"], round(m["r2_p"], 6), m["r2_holm"],
            ])
        for rep in range(N_NULL_REPLAYS):
            rng_n = np.random.default_rng(deterministic_seed(f"trough-dens-null|{did}|{rep}"))
            null_counts[rep] += len(_screen(rng_n))

    return {"chrom": chrom, "passed_by_id": passed_by_id, "null_counts": null_counts, "rows": all_rows}


def _extract_epo_bases(
    epo_tar_bz2: Path,
    need_by_chrom: dict[int, set[int]],
    cache_path: Path | None,
) -> dict[tuple[int, int], tuple[str, str]]:
    """Extract Ensembl GRCh37 e71 EPO bases `(highconf, anycase)` for needed `(chrom, bp)` pairs."""
    tar_sha = file_sha256(epo_tar_bz2)
    check(tar_sha == EPO_TAR_PIN, f"EPO tar digest mismatch: {tar_sha}")
    want_items = sorted((ch, bp) for ch, bps in need_by_chrom.items() for bp in bps)
    if not want_items:
        return {}
    key_hash = sha256(json.dumps(want_items).encode()).hexdigest()
    if cache_path is not None and cache_path.is_file():
        cached = json.loads(cache_path.read_text(encoding="utf-8"))
        if cached.get("tar_sha256") == tar_sha and cached.get("key_hash") == key_hash:
            return {(int(k.split(":")[0]), int(k.split(":")[1])): (v[0], v[1]) for k, v in cached["bases"].items()}

    out: dict[tuple[int, int], tuple[str, str]] = {}
    need_chroms = {ch for ch, bps in need_by_chrom.items() if bps}
    with tarfile.open(epo_tar_bz2, "r:bz2") as tf:
        for member in tf:
            if not member.isfile() or not member.name.endswith(".fa"):
                continue
            tail = member.name.rsplit("_", 1)[-1].replace(".fa", "")
            if not tail.isdigit():
                continue
            ch = int(tail)
            if ch not in need_chroms:
                continue
            fobj = tf.extractfile(member)
            check(fobj is not None, f"Could not extract EPO chr{ch}")
            assert fobj is not None
            seq = b"".join(line.strip() for line in fobj if not line.startswith(b">"))
            seq_len = len(seq)
            for bp in sorted(need_by_chrom[ch]):
                pos0 = bp - 1
                if 0 <= pos0 < seq_len:
                    raw = chr(seq[pos0])
                    hi = raw if raw in ("A", "C", "G", "T") else ""
                    anyc = raw.upper() if raw.upper() in ("A", "C", "G", "T") else ""
                    out[(ch, bp)] = (hi, anyc)
                else:
                    out[(ch, bp)] = ("", "")
            del seq
            need_chroms.remove(ch)
            if not need_chroms:
                break

    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(
            json.dumps({
                "tar_sha256": tar_sha,
                "key_hash": key_hash,
                "bases": {f"{c}:{b}": [hi, anyc] for (c, b), (hi, anyc) in sorted(out.items())},
            }),
            encoding="utf-8",
        )
    return out


def _load_refseq(path: Path) -> dict[int, dict[str, Any]]:
    gene_spans: dict[int, dict[str, tuple[int, int]]] = defaultdict(dict)
    coding: dict[int, set[tuple[int, int]]] = defaultdict(set)
    chrom_strs = {str(c) for c in CHROMS}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if not t[1].startswith("NM_") or t[2][3:] not in chrom_strs:
                continue
            ch, sym = int(t[2][3:]), t[12]
            start, end = int(t[4]) + 1, int(t[5])
            a, b = gene_spans[ch].get(sym, (start, end))
            gene_spans[ch][sym] = (min(start, a), max(end, b))
            for lo, hi in zip(t[9].strip(",").split(","), t[10].strip(",").split(","), strict=True):
                s_bp, e_bp = max(int(lo), int(t[6])) + 1, min(int(hi), int(t[7]))
                if s_bp <= e_bp:
                    coding[ch].add((s_bp, e_bp))
    out: dict[int, dict[str, Any]] = {}
    for ch in CHROMS:
        genes = sorted((a, b, sym) for sym, (a, b) in gene_spans[ch].items())
        starts = [a for a, _, _ in genes]
        ends = np.maximum.accumulate([b for _, b, _ in genes]).tolist() if genes else []
        c_list = sorted(coding[ch])
        cstart = np.array([a for a, _ in c_list], dtype=np.int64) if c_list else np.zeros(0, dtype=np.int64)
        cend = np.maximum.accumulate([b for _, b in c_list]) if c_list else np.zeros(0, dtype=np.int64)
        out[ch] = {"genes": genes, "starts": starts, "ends": ends, "cstart": cstart, "cend": cend}
    return out


def _refseq_overlap(ann: dict[str, Any], lo: int, hi: int, marker_bps: list[int]) -> dict[str, Any]:
    genes = ann["genes"]
    if not genes:
        return {"n_genes": 0, "genes": [], "n_coding_markers": 0}
    hi_idx = bisect_right(ann["starts"], hi)
    lo_idx = bisect_left(ann["ends"], lo, 0, hi_idx)
    hits = sorted({sym for a, b, sym in genes[lo_idx:hi_idx] if a <= hi and b >= lo})
    n_cod = 0
    cs, ce = ann["cstart"], ann["cend"]
    if len(cs):
        for bp in marker_bps:
            k = int(np.searchsorted(cs, bp, side="right")) - 1
            if k >= 0 and int(ce[k]) >= bp:
                n_cod += 1
    return {"n_genes": len(hits), "genes": hits, "n_coding_markers": n_cod}


def _stage3_score_chrom(chrom: int) -> dict[str, Any]:
    """Stage 3: Blind living 1000G Phase 3 regime scoring, HWE paralog guard, Atlas/diploid/EPO/gene context."""
    s = _SHARED
    br_loci = s["admitted_br_by_chrom"].get(chrom, [])
    nst_loci = s["admitted_nst_by_chrom"].get(chrom, [])
    if not br_loci and not nst_loci:
        return {"chrom": chrom, "branched": [], "nested": [], "detail": {}}

    # Load 1000G Phase 3 ref/chr{chrom}.hdf5 for the 1,399 clean donors
    clean_donors = s["clean_donors"]
    donor_sp_1399 = s["donor_sp_1399"]
    p3_superpops_2798 = s["p3_superpops_2798"]
    male_sp_counts = s["male_sp_counts"]
    afr_mask_2798 = np.array([sp == "AFR" for sp in p3_superpops_2798], dtype=bool)

    with h5py.File(s["phase_root"] / f"ref/chr{chrom}.hdf5", "r") as hf:
        raw_sm = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        s2i = {sm: i for i, sm in enumerate(raw_sm)}
        col_ix = [s2i[sm] for sm in clean_donors]
        pos_p3 = hf["variants/POS"][:].astype(np.int64)
        cm_p3 = hf["variants/MAP"][:].astype(np.float64) * 100.0
        ref_p3 = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["variants/REF"][:]]
        alt_p3_raw = hf["variants/ALT"][:]
        alt_p3 = [x[0].decode("ascii") if isinstance(x[0], bytes) else str(x[0]) for x in alt_p3_raw]
        gt_dset = hf["calldata/GT"]

        # Index unique non-palindromic positions in Phase 3
        bp_counts = Counter(int(b) for b in pos_p3)
        bp_to_p3i: dict[int, int] = {}
        for i, b in enumerate(pos_p3):
            bi = int(b)
            if bp_counts[bi] == 1 and (ref_p3[i], alt_p3[i]) in NON_PAL:
                bp_to_p3i[bi] = i

        # Pre-fetch every Phase 3 row needed by any window, defining site, or densified site on this chrom
        need_p3_rows: set[int] = set()
        for loc in br_loci:
            j0 = int(np.searchsorted(pos_p3, int(loc["start_bp"]), side="left"))
            j1 = int(np.searchsorted(pos_p3, int(loc["end_bp"]), side="right"))
            for r_i in range(j0, j1):
                bi = int(pos_p3[r_i])
                if bp_to_p3i.get(bi) == r_i:
                    need_p3_rows.add(r_i)
            for part in ("core", "ext_a", "ext_b"):
                for m in loc[part]:
                    ri = bp_to_p3i.get(int(m["bp"]))
                    if ri is not None:
                        need_p3_rows.add(ri)
            for m in s["dens_by_id"].get(loc["def_id"], []):
                ri = bp_to_p3i.get(int(m["bp"]))
                if ri is not None:
                    need_p3_rows.add(ri)
        for loc in nst_loci:
            j0 = int(np.searchsorted(pos_p3, int(loc["start_bp"]), side="left"))
            j1 = int(np.searchsorted(pos_p3, int(loc["end_bp"]), side="right"))
            for r_i in range(j0, j1):
                bi = int(pos_p3[r_i])
                if bp_to_p3i.get(bi) == r_i:
                    need_p3_rows.add(r_i)
            for part in ("core", "ext_d"):
                for m in loc[part]:
                    ri = bp_to_p3i.get(int(m["bp"]))
                    if ri is not None:
                        need_p3_rows.add(ri)

        sorted_rows = sorted(need_p3_rows)
        gt_cache: dict[int, np.ndarray] = {}
        for lo in range(0, len(sorted_rows), 256):
            chunk = sorted_rows[lo:lo + 256]
            arr = gt_dset[chunk][:, col_ix, :].astype(np.int8)  # (C, 1399, 2)
            for k, r_i in enumerate(chunk):
                gt_cache[r_i] = arr[k]

    def _p3_first(bp: int, a1: str, a2: str) -> tuple[np.ndarray | None, np.ndarray | None]:
        """Return `(hap_2798 (1=a1), gt_diploid_1399x2 (1=a1))` or `(None, None)`."""
        ri = bp_to_p3i.get(bp)
        if ri is None or ri not in gt_cache:
            return None, None
        rf, al = ref_p3[ri], alt_p3[ri]
        gt = gt_cache[ri]  # (1399, 2), 1 = ALT
        if a1 == al and a2 == rf:
            g1 = gt
        elif a1 == rf and a2 == al:
            g1 = (1 - gt).astype(np.int8)
        else:
            return None, None
        return np.concatenate([g1[:, 0], g1[:, 1]], axis=0).astype(np.int8), g1

    # Load Atlas packed panel & 101-diploid archive & archaic panel & RefSeq for this chromosome
    hist_by_cbp = s["hist_by_cbp"]
    data = s["data"]
    at_rows = s["at_rows"]
    at_meta = s["at_meta"]
    epo_bases = s["epo_bases"]
    arch_dosages = s["arch_dosages"]
    arch_idx = s["arch_idx"]
    refseq_c = s["refseq"][chrom]
    sweeps_c = s["sweeps_by_chrom"].get(chrom, [])
    asup_c = s["arch_supp_by_chrom"].get(chrom, [])
    dp_npz_path = s["diploid_dir"] / f"{chrom}.npz"
    z_dp: dict[str, np.ndarray] = {}
    if dp_npz_path.is_file():
        with np.load(dp_npz_path, allow_pickle=False) as z_dp_f:
            z_dp = {k: z_dp_f[k].copy() for k in ("cols", "direct", "read")}
    dp_people = s["dp_people"]

    def _epo_a1_anc(bp: int, a1: str, a2: str, hcol: int | None = None) -> int:
        hi, anyc = epo_bases.get((chrom, bp), ("", ""))
        base = hi if hi else anyc
        t2 = 2 if base == a1 else (0 if base == a2 else -1)
        t1 = -1
        if hcol is not None and (a1, a2) in TV_NON_PAL:
            cd = int(arch_dosages[arch_idx["Chimp.REF"], hcol])
            gd = int(arch_dosages[arch_idx["Gorilla.REF"], hcol])
            if (cd == 0 and gd == 0) or (cd == 2 and gd == 2):
                t1 = cd
        if t1 >= 0 and t2 >= 0 and t1 != t2:
            return -1
        use = t1 if t1 >= 0 else t2
        return 1 if use == 2 else (0 if use == 0 else -1)

    def _arch_annot(hcol: int, a1_is_anc: int, p_afr_der: float) -> tuple[bool, int]:
        if a1_is_anc < 0 or not math.isfinite(p_afr_der) or p_afr_der >= 0.02:
            return False, 0
        der_is_a1 = (a1_is_anc == 0)
        nean_hit = any((int(arch_dosages[arch_idx[n], hcol]) > 0 if der_is_a1 else (0 <= int(arch_dosages[arch_idx[n], hcol]) < 2)) for n in PRIMARY_NEAN)
        den_hit = any((int(arch_dosages[arch_idx[d], hcol]) > 0 if der_is_a1 else (0 <= int(arch_dosages[arch_idx[d], hcol]) < 2)) for d in PRIMARY_DEN)
        if nean_hit and den_hit:
            return True, 3
        if nean_hit:
            return True, 1
        if den_hit:
            return True, 2
        return False, 0

    br_scored: list[dict[str, Any]] = []
    detail_out: dict[str, Any] = {}

    for loc in br_loci:
        did = loc["def_id"]
        lo_bp, hi_bp = int(loc["start_bp"]), int(loc["end_bp"])

        # 1. Unascertained contiguous physical window [start_bp, end_bp] on 1000G Phase 3
        j0 = int(np.searchsorted(pos_p3, lo_bp, side="left"))
        j1 = int(np.searchsorted(pos_p3, hi_bp, side="right"))
        win_rows = []
        win_cms_l = []
        for r_i in range(j0, j1):
            bi = int(pos_p3[r_i])
            if bp_to_p3i.get(bi) == r_i and r_i in gt_cache:
                g = gt_cache[r_i]
                win_rows.append(np.concatenate([g[:, 0], g[:, 1]], axis=0).astype(np.int8))
                win_cms_l.append(float(cm_p3[r_i]))
        win_mat = np.stack(win_rows, axis=0) if win_rows else np.zeros((0, 2798), dtype=np.int8)
        win_m = compute_haplotype_regime_metrics(
            win_mat, superpops=p3_superpops_2798, target_sp_counts=male_sp_counts, seed_label=f"trw|{did}",
        )
        win_cm_rate = round((win_cms_l[-1] - win_cms_l[0]) / max((hi_bp - lo_bp) / 1e6, 1e-6), 5) if len(win_cms_l) >= 2 else loc["trough_rate_native"]

        # 2. Assemble aligned defining core + branch markers (defining ext_a/ext_b + Stage 2 densified)
        by_bp: dict[int, dict[str, Any]] = {}
        for m in s["dens_by_id"].get(did, []):
            by_bp[int(m["bp"])] = dict(m)
        for m in loc["ext_a"]:
            bp = int(m["bp"])
            if bp not in by_bp:
                by_bp[bp] = {
                    "bp": bp, "alleles": list(m["alleles"]),
                    "eff_sign": 1 if int(m["req_a1"]) == 1 else -1,
                    "arm": "def_a_tv" if m["is_tv"] else "def_a_ti",
                    "side": "inside", "nat_col": int(m["nat_col"]),
                }
        for m in loc["ext_b"]:
            bp = int(m["bp"])
            if bp not in by_bp:
                by_bp[bp] = {
                    "bp": bp, "alleles": list(m["alleles"]),
                    "eff_sign": -1 if int(m["req_a1"]) == 1 else 1,
                    "arm": "def_b_tv" if m["is_tv"] else "def_b_ti",
                    "side": "inside", "nat_col": int(m["nat_col"]),
                }

        al_markers, hap_rows, gt_rows_int, flk_l, tv_l, anc_is_a_l, arch_low_l, arch_lin_l = [], [], [], [], [], [], [], []
        for bp in sorted(by_bp):
            m = by_bp[bp]
            a1, a2 = m["alleles"][0], m["alleles"][1]
            vec, gt_d = _p3_first(bp, a1, a2)
            if vec is None or gt_d is None:
                continue
            es = int(m["eff_sign"])
            a_match = vec if es > 0 else (1 - vec).astype(np.int8)
            hcol = hist_by_cbp.get((chrom, bp, a1, a2))
            hcol_rev = hist_by_cbp.get((chrom, bp, a2, a1)) if hcol is None else None
            a1_anc = _epo_a1_anc(bp, a1, a2, hcol)
            anc_a = -1
            p_afr_d = 0.0
            if a1_anc >= 0:
                a_is_a1 = (es > 0)
                anc_a = 1 if ((a1_anc == 1 and a_is_a1) or (a1_anc == 0 and not a_is_a1)) else 0
                der_v = vec if a1_anc == 0 else (1 - vec)
                p_afr_d = float(der_v[afr_mask_2798].mean())
            if hcol is not None:
                alow, alin = _arch_annot(hcol, a1_anc, p_afr_d)
            elif hcol_rev is not None and a1_anc >= 0:
                alow, alin = _arch_annot(hcol_rev, 1 - a1_anc, p_afr_d)
            else:
                alow, alin = False, 0

            al_markers.append(m)
            hap_rows.append(a_match)
            if m["side"] == "inside":
                gt_rows_int.append((bp, gt_d))
            flk_l.append(m["side"] != "inside")
            tv_l.append(m["arm"] in ("tv", "def_a_tv", "def_b_tv"))
            anc_is_a_l.append(anc_a)
            arch_low_l.append(alow)
            arch_lin_l.append(alin)

        hap_mat = np.stack(hap_rows, axis=0) if hap_rows else np.zeros((0, 2798), dtype=np.int8)
        flk_arr = np.asarray(flk_l, dtype=bool)
        int_ix = np.flatnonzero(~flk_arr)
        hap_int = hap_mat[int_ix] if len(int_ix) else np.zeros((0, 2798), dtype=np.int8)

        # Defining masks (core, A, B) on 1000G Phase 3 (plus diploid GT for HWE audit on core + interior)
        def _def_mask(part_list: list[dict[str, Any]]) -> tuple[np.ndarray, bool, list[tuple[int, np.ndarray]]]:
            ok = np.ones(2798, dtype=bool)
            gts = []
            for m in part_list:
                v, g = _p3_first(int(m["bp"]), m["alleles"][0], m["alleles"][1])
                if v is None or g is None:
                    return np.zeros(2798, dtype=bool), False, []
                ok &= (v == int(m["req_a1"]))
                gts.append((int(m["bp"]), g))
            return ok, True, gts

        cm_p3_m, c_al, c_gts = _def_mask(loc["core"])
        am_p3_m, a_al, _ = _def_mask(loc["ext_a"])
        bm_p3_m, b_al, _ = _def_mask(loc["ext_b"])
        if c_al and a_al and b_al:
            n_p3_a = int((cm_p3_m & am_p3_m & (~bm_p3_m)).sum())
            n_p3_b = int((cm_p3_m & bm_p3_m & (~am_p3_m)).sum())
            n_p3_ab = int((cm_p3_m & am_p3_m & bm_p3_m).sum())
            denom_ab = n_p3_a + n_p3_b + n_p3_ab
            ab_frac = round(n_p3_ab / float(denom_ab), 5) if denom_ab > 0 else None
        else:
            n_p3_a = n_p3_b = n_p3_ab = 0
            ab_frac = None

        # Core derived fraction via EPO
        n_c_pol = n_c_der = 0
        for m in loc["core"]:
            a1_anc = _epo_a1_anc(int(m["bp"]), m["alleles"][0], m["alleles"][1])
            if a1_anc >= 0:
                n_c_pol += 1
                if (int(m["req_a1"]) == 1 and a1_anc == 0) or (int(m["req_a1"]) == 0 and a1_anc == 1):
                    n_c_der += 1
        core_der_frac = round(n_c_der / float(n_c_pol), 4) if n_c_pol > 0 else None

        # Regime metrics on interior and full-span branch markers at N = 688
        br_int_m = compute_haplotype_regime_metrics(
            hap_int, superpops=p3_superpops_2798, target_sp_counts=male_sp_counts, seed_label=f"trbi|{did}",
        )
        br_full_m = compute_haplotype_regime_metrics(
            hap_mat, superpops=p3_superpops_2798, target_sp_counts=male_sp_counts, seed_label=f"trbf|{did}",
        )

        # Single-crossover recombination fraction (interior and full) via score_phased_densified_locus
        al_bps = [int(m["bp"]) for m in al_markers]
        recomb_int = None
        if len(int_ix) >= 4:
            pos_i = [al_bps[int(k)] for k in int_ix.tolist()]
            tv_i = [tv_l[int(k)] for k in int_ix.tolist()]
            tax_int = score_phased_densified_locus(
                hap_int, pos_i, [False] * len(pos_i), tv_i,
                superpops=p3_superpops_2798, intact_thresh=0.85, n_sign_flips=0,
            )
            denom_r = int(tax_int["branch_a_intact"]) + int(tax_int["branch_b_intact"]) + int(tax_int["recombinant_ab"])
            recomb_int = round(int(tax_int["recombinant_ab"]) / float(denom_r), 5) if denom_r > 0 else None

        recomb_full = None
        if hap_mat.shape[0] >= 4:
            tax_full = score_phased_densified_locus(
                hap_mat, al_bps, flk_l, tv_l,
                superpops=p3_superpops_2798, intact_thresh=0.85, n_sign_flips=0,
            )
            denom_rf = int(tax_full["branch_a_intact"]) + int(tax_full["branch_b_intact"]) + int(tax_full["recombinant_ab"])
            recomb_full = round(int(tax_full["recombinant_ab"]) / float(denom_rf), 5) if denom_rf > 0 else None

        # Outgroup rooting & archaic status (on full aligned branch markers) + recurring internal crossover clusters
        donor_ids_2798 = list(range(len(clean_donors))) + list(range(len(clean_donors)))
        anc_arr = np.asarray(anc_is_a_l, dtype=np.int8)
        f_a_all = hap_mat.mean(axis=0) if hap_mat.shape[0] > 0 else np.zeros(2798, dtype=np.float64)
        if c_al and a_al and b_al and n_p3_a >= 5 and n_p3_b >= 5:
            mask_a = cm_p3_m & am_p3_m & (~bm_p3_m)
            mask_b = cm_p3_m & bm_p3_m & (~am_p3_m)
        elif hap_mat.shape[0] > 0:
            mask_a = f_a_all >= 0.70
            mask_b = f_a_all <= 0.30
        else:
            mask_a = np.zeros(2798, dtype=bool)
            mask_b = np.zeros(2798, dtype=bool)

        pol_raw = score_evolutionary_polarity(
            hap_mat, anc_arr, flk_arr, mask_a, mask_b, p3_superpops_2798, donor_ids_2798,
            archaic_der_low_afr=arch_low_l, archaic_lineage=arch_lin_l,
            n_perm=1000, seed_label=f"trpol|{did}",
        ) if hap_mat.shape[0] >= 2 else None
        pol = {k: v for k, v in pol_raw.items() if not k.startswith("p_der_") and not k.endswith("_indices")} if pol_raw else None

        # Recurring internal crossover clusters (>= 5 core-carrying living copies inside [lo_bp, hi_bp])
        n_int_xover_clusters = 0
        rec_inters: list[dict[str, Any]] = []
        if hap_mat.shape[0] >= 2 and pol_raw is not None:
            inter_pool = (cm_p3_m & (~mask_a) & (~mask_b)) if c_al else ((~mask_a) & (~mask_b))
            by_pat: dict[bytes, list[int]] = defaultdict(list)
            for h_i in np.flatnonzero(inter_pool).tolist():
                by_pat[hap_mat[:, h_i].tobytes()].append(h_i)
            for pb, ixs in sorted(by_pat.items(), key=lambda kv: (-len(kv[1]), kv[0])):
                if len(ixs) < 5:
                    continue
                v = np.frombuffer(pb, dtype=np.int8)
                cl = classify_intermediate_haplotype(
                    v, anc_arr, pol_raw["priv_a_indices"], pol_raw["priv_b_indices"], pol_raw["trunk_indices"], al_bps,
                )
                cname = cl["classification"]
                if cname not in ("branch_a_like", "branch_b_like"):
                    if len(rec_inters) < 10:
                        rec_inters.append({"copies": len(ixs), "intermediate": cl})
                    if cname == "single_crossover_recombinant" and cl.get("xover") is not None:
                        xo = cl["xover"]
                        if lo_bp <= xo["left_bp"] <= hi_bp and lo_bp <= xo["right_bp"] <= hi_bp:
                            n_int_xover_clusters += 1

        # Canonical DEFINITIONS.md regime classification
        n_br_int_poly = int(br_int_m["matched_n"]["n_poly"]) if br_int_m["matched_n"] else 0
        br_int_f4 = br_int_m["matched_n"]["f_4gam"] if br_int_m["matched_n"] else None
        br_int_dp = br_int_m["matched_n"]["mean_dprime"] if br_int_m["matched_n"] else None
        win_f4 = win_m["matched_n"]["f_4gam"] if win_m["matched_n"] else None
        win_dp = win_m["matched_n"]["mean_dprime"] if win_m["matched_n"] else None
        reg_cls = classify_haplotype_regime(
            win_f4=win_f4,
            n_br_int=n_br_int_poly,
            br_int_f4=br_int_f4,
            br_int_dprime=br_int_dp,
            recomb_frac_int=recomb_int,
            ab_frac=ab_frac,
            n_internal_crossover_clusters=n_int_xover_clusters,
        )

        # Paralog / within-superpopulation HWE guard across unique aligned core + interior markers
        hwe_by_bp: dict[int, np.ndarray] = {}
        for bp_g, gd in c_gts + gt_rows_int:
            hwe_by_bp.setdefault(bp_g, gd)
        hwe_bps = sorted(hwe_by_bp)
        if hwe_bps:
            gt_stack = np.stack([hwe_by_bp[b] for b in hwe_bps], axis=0)
            hwe_res = hwe_paralog_audit(gt_stack, donor_sp_1399, hwe_bps)
        else:
            hwe_res = {"n_markers": 0, "n_tested_markers": 0, "min_fis": None, "min_p_hwe_excess": None, "n_flagged_markers": 0, "paralog_hwe_flag": False, "flagged_markers": []}

        # Spacing & UDG audit + living 1000G polarity concordance on interior branch markers
        int_markers = [al_markers[int(k)] for k in int_ix.tolist()]
        liv_conc: list[bool] = []
        if hap_int.shape[0] > 0 and n_p3_a >= 2 and n_p3_b >= 2:
            ma_m = cm_p3_m & am_p3_m & (~bm_p3_m)
            mb_m = cm_p3_m & bm_p3_m & (~am_p3_m)
            for k in range(hap_int.shape[0]):
                fa = float(hap_int[k, ma_m].mean())
                fb = float(hap_int[k, mb_m].mean())
                liv_conc.append(fa > fb)
        sp_udg = spacing_and_udg_audit(
            [int(m["bp"]) for m in int_markers],
            [(m["alleles"][0], m["alleles"][1]) for m in int_markers],
            living_concordant=liv_conc if liv_conc else None,
        )

        # Orthogonal 45-panel Atlas check on any shared transversions in defining core/ext_a/ext_b
        def _atlas_cols(part_list: list[dict[str, Any]]) -> tuple[list[int], list[int]]:
            cs, reqs = [], []
            for m in part_list:
                if not m["is_tv"]:
                    continue
                bp, a1, a2 = int(m["bp"]), m["alleles"][0], m["alleles"][1]
                hc = hist_by_cbp.get((chrom, bp, a1, a2))
                if hc is not None:
                    cs.append(hc)
                    reqs.append(int(m["req_a1"]))
                else:
                    hc2 = hist_by_cbp.get((chrom, bp, a2, a1))
                    if hc2 is not None:
                        cs.append(hc2)
                        reqs.append(int(1 - int(m["req_a1"])))
            return cs, reqs

        at_c_cols, at_c_req = _atlas_cols(loc["core"])
        at_a_cols, at_a_req = _atlas_cols(loc["ext_a"])
        at_b_cols, at_b_req = _atlas_cols(loc["ext_b"])
        atlas_check: dict[str, Any] = {
            "n_shared_tv_core": len(at_c_cols),
            "n_shared_tv_a": len(at_a_cols),
            "n_shared_tv_b": len(at_b_cols),
            "a_n": 0, "a_sites": 0, "a_min_ce": None,
            "b_n": 0, "b_sites": 0, "b_min_ce": None,
        }
        if at_c_cols and at_a_cols and at_b_cols:
            all_hc = at_c_cols + at_a_cols + at_b_cols
            at_mat = single_draws(unpack_dosage(data.packed, at_rows, np.asarray(all_hc, dtype=np.int64))).T
            mc_a, ma_a = len(at_c_cols), len(at_a_cols)

            def _at_part(sl: slice, reqs: list[int]) -> tuple[np.ndarray, np.ndarray]:
                sub = at_mat[sl]
                rq = np.asarray(reqs, dtype=np.int8)[:, None]
                obs = sub >= 0
                hit = sub == rq
                return (obs.sum(axis=0) >= 1) & ((obs & (~hit)).sum(axis=0) == 0), (obs & hit).sum(axis=0) == 0

            ac_ok, _ = _at_part(slice(0, mc_a), at_c_req)
            aa_ok, aa_z = _at_part(slice(mc_a, mc_a + ma_a), at_a_req)
            ab_ok, ab_z = _at_part(slice(mc_a + ma_a, None), at_b_req)
            for tag, mask in (("a", ac_ok & aa_ok & ab_z), ("b", ac_ok & ab_ok & aa_z)):
                ixs = np.flatnonzero(mask).tolist()
                if ixs:
                    dts = [at_meta[i]["mean_ce"] for i in ixs if math.isfinite(at_meta[i]["mean_ce"])]
                    atlas_check[f"{tag}_n"] = len(ixs)
                    atlas_check[f"{tag}_sites"] = len({at_meta[i]["site_id"] for i in ixs})
                    atlas_check[f"{tag}_min_ce"] = round(min(dts), 1) if dts else None

        # 101-genome ancient diploid check on shared markers present in z_dp
        dp_check: dict[str, Any] = {"a_rx": 0, "a_rx_min_ce": None, "b_rx": 0, "b_rx_min_ce": None}
        if z_dp and at_c_cols and at_a_cols and at_b_cols:
            lu = {int(c): i for i, c in enumerate(z_dp["cols"].astype(np.int64).tolist())}
            mat_101 = np.column_stack((z_dp["direct"], z_dp["read"])).astype(np.int8)
            for tag, b_cols, b_reqs, anti_c, anti_r in (
                ("a", at_c_cols + at_a_cols, at_c_req + at_a_req, at_b_cols, at_b_req),
                ("b", at_c_cols + at_b_cols, at_c_req + at_b_req, at_a_cols, at_a_req),
            ):
                if any(c not in lu for c in b_cols):
                    continue
                ix = [lu[c] for c in b_cols]
                od = dp.orient(mat_101[ix], np.array(b_reqs, dtype=bool)[:, None])
                bnd = dp.bounds(od)
                cert_rx_dates: list[float] = []
                n_rx = 0
                for idx_p in np.flatnonzero(bnd == dp.CERTAIN):
                    p_obj = dp_people[int(idx_p)]
                    rx = False
                    if anti_c and all(c in lu for c in anti_c):
                        aix = [lu[c] for c in anti_c]
                        aod = dp.orient(mat_101[aix, int(idx_p):int(idx_p) + 1], np.array(anti_r, dtype=bool)[:, None])[:, 0]
                        rx = bool((aod >= 0).any() and (aod[aod >= 0] == 0).all())
                    if rx:
                        n_rx += 1
                        if p_obj.get("date") is not None:
                            cert_rx_dates.append(float(p_obj["date"]))
                dp_check[f"{tag}_rx"] = n_rx
                dp_check[f"{tag}_rx_min_ce"] = round(min(cert_rx_dates), 1) if cert_rx_dates else None

        # RefSeq genes, archaic supplement, and sweep overlaps
        gene_ov = _refseq_overlap(refseq_c, lo_bp, hi_bp, al_bps)
        sweep_hits = sorted({sw["locus"] for sw in sweeps_c if not (hi_bp < sw["start_bp"] or lo_bp > sw["end_bp"])})
        asup_hits = Counter(a["category"] for a in asup_c if not (hi_bp < a["start_bp"] or lo_bp > a["end_bp"]))

        is_near_miss = bool(
            (not reg_cls["passes_mini_y_near_limit"])
            and n_br_int_poly >= 5
            and br_int_f4 is not None and br_int_f4 <= 0.20
            and recomb_int is not None and recomb_int <= 0.05
        )

        rec_out = {
            **{k: loc[k] for k in (
                "def_id", "chrom", "trough_id", "win_id", "trough_class", "rate_band",
                "trough_rate_native", "trough_rate_atlas", "catalog_overlap", "overlap_loci",
                "start_bp", "end_bp", "span_bp", "span_class", "lrt", "bic_gain", "pi_bg",
                "mass_a", "mass_b", "r0_a_only", "r0_b_only", "r1_a_only", "r1_b_only", "eval_r2",
            )},
            "n_def_core": len(loc["core"]),
            "n_def_a": len(loc["ext_a"]),
            "n_def_b": len(loc["ext_b"]),
            "n_dens_passed": len(s["dens_by_id"].get(did, [])),
            "n_dens_inside": sum(1 for m in s["dens_by_id"].get(did, []) if m["side"] == "inside"),
            "n_dens_flank": sum(1 for m in s["dens_by_id"].get(did, []) if m["side"] != "inside"),
            "regime": reg_cls,
            "is_close_near_miss": is_near_miss,
            "metrics_688": {
                "win_n_markers": int(win_mat.shape[0]),
                "win_n_poly": int(win_m["matched_n"]["n_poly"]) if win_m["matched_n"] else 0,
                "win_f4": win_f4,
                "win_dprime": win_dp,
                "win_r2": win_m["matched_n"]["mean_r2"] if win_m["matched_n"] else None,
                "win_n80": win_m["matched_n"]["n_haps_80pct"] if win_m["matched_n"] else None,
                "win_cm_per_mb": win_cm_rate,
                "n_br_int": n_br_int_poly,
                "n_br_int_total": int(hap_int.shape[0]),
                "n_br_full": int(hap_mat.shape[0]),
                "br_int_f4": br_int_f4,
                "br_int_dprime": br_int_dp,
                "br_full_f4": br_full_m["matched_n"]["f_4gam"] if br_full_m["matched_n"] else None,
                "recomb_frac_int": recomb_int,
                "recomb_frac_full": recomb_full,
                "ab_frac": ab_frac,
                "n_p3_a": n_p3_a,
                "n_p3_b": n_p3_b,
                "n_p3_ab": n_p3_ab,
                "n_internal_crossover_clusters": n_int_xover_clusters,
            },
            "hwe_paralog_audit": hwe_res,
            "spacing_udg_audit": sp_udg,
            "core_der_frac": core_der_frac,
            "polarity": pol,
            "atlas_shared_tv_check": atlas_check,
            "ancient_diploid_101": dp_check,
            "genes": gene_ov,
            "sweep_overlaps": sweep_hits,
            "archaic_supp_overlaps": dict(asup_hits),
        }
        br_scored.append(rec_out)
        detail_out[did] = {
            "core": loc["core"],
            "ext_a": loc["ext_a"],
            "ext_b": loc["ext_b"],
            "densified_markers": s["dens_by_id"].get(did, []),
            "rec_inters": rec_inters,
        }

    # Score admitted secondary nested_k2 loci on 1000G Phase 3 (N = 688) + HWE guard
    nst_scored: list[dict[str, Any]] = []
    for loc in nst_loci:
        did = loc["def_id"]
        lo_bp, hi_bp = int(loc["start_bp"]), int(loc["end_bp"])
        j0 = int(np.searchsorted(pos_p3, lo_bp, side="left"))
        j1 = int(np.searchsorted(pos_p3, hi_bp, side="right"))
        win_rows = []
        for r_i in range(j0, j1):
            bi = int(pos_p3[r_i])
            if bp_to_p3i.get(bi) == r_i and r_i in gt_cache:
                g = gt_cache[r_i]
                win_rows.append(np.concatenate([g[:, 0], g[:, 1]], axis=0).astype(np.int8))
        win_mat = np.stack(win_rows, axis=0) if win_rows else np.zeros((0, 2798), dtype=np.int8)
        win_m = compute_haplotype_regime_metrics(
            win_mat, superpops=p3_superpops_2798, target_sp_counts=male_sp_counts, seed_label=f"trnw|{did}",
        )
        def_rows, def_gts, def_bps = [], [], []
        for part in ("core", "ext_d"):
            for m in loc[part]:
                v, g = _p3_first(int(m["bp"]), m["alleles"][0], m["alleles"][1])
                if v is not None and g is not None:
                    def_rows.append(v if int(m["req_a1"]) == 1 else (1 - v).astype(np.int8))
                    def_gts.append(g)
                    def_bps.append(int(m["bp"]))
        def_mat = np.stack(def_rows, axis=0) if def_rows else np.zeros((0, 2798), dtype=np.int8)
        def_m = compute_haplotype_regime_metrics(
            def_mat, superpops=p3_superpops_2798, target_sp_counts=male_sp_counts, seed_label=f"trnd|{did}",
        )
        hwe_n = hwe_paralog_audit(np.stack(def_gts, axis=0), donor_sp_1399, def_bps) if def_gts else {
            "n_markers": 0, "n_tested_markers": 0, "min_fis": None, "min_p_hwe_excess": None,
            "n_flagged_markers": 0, "paralog_hwe_flag": False, "flagged_markers": [],
        }
        dm688 = def_m["matched_n"] or {}
        n_poly = int(dm688.get("n_poly", 0))
        def_f4 = dm688.get("f_4gam")
        def_dp = dm688.get("mean_dprime")
        clonal_nested = bool(n_poly >= 5 and def_f4 is not None and float(def_f4) <= 0.05 and not hwe_n["paralog_hwe_flag"])
        gene_ov = _refseq_overlap(refseq_c, lo_bp, hi_bp, def_bps)
        nst_scored.append({
            **{k: loc[k] for k in (
                "def_id", "chrom", "trough_id", "win_id", "trough_class", "rate_band",
                "trough_rate_native", "trough_rate_atlas", "catalog_overlap", "overlap_loci",
                "start_bp", "end_bp", "span_bp", "span_class", "lrt", "bic_gain", "pi_bg", "eval_r2",
            )},
            "n_def_core": len(loc["core"]),
            "n_def_d": len(loc["ext_d"]),
            "def_n_poly_688": n_poly,
            "def_f4_688": def_f4,
            "def_dprime_688": def_dp,
            "win_f4_688": win_m["matched_n"]["f_4gam"] if win_m["matched_n"] else None,
            "clonal_nested": clonal_nested,
            "hwe_paralog_audit": hwe_n,
            "genes": gene_ov,
        })

    return {"chrom": chrom, "branched": br_scored, "nested": nst_scored, "detail": detail_out}


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(1 <= args.workers <= 16, "Choose 1..16 workers")
    check(toolkit_versions() == VERSIONS, "Toolkit version mismatch")
    verify(HERE / "MINI_Y_TROUGH_SEARCH_DESIGN.md", DESIGN_PIN)
    verify(args.partition, PARTITION_PIN)
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    for item in read_tsv(args.source / "checksums.tsv"):
        verify(args.source / "outputs" / item["file"], item["sha256"])
    verify(args.akbari_release_dir / "context/akbari/people.tsv", AKBARI_PEOPLE_PIN)
    verify(args.chrx_h5, CHRX_H5_PIN)
    verify(args.epo_tar_bz2, EPO_TAR_PIN)
    verify(args.archaic_panel, ARCHAIC_PANEL_PIN)
    verify(args.refseq_gz, REFSEQ_PIN)
    verify(args.markers_snp, MARKERS_SNP_PIN)

    chroms = _parse_chroms(args.chroms)
    serial_chroms = _parse_chroms(args.verify_serial_chroms) if args.verify_serial_chroms else []
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.archive_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load 1000G Phase 3 donor metadata + exact N=688 male superpop counts + eligible Phase 3 bp positions (NO living genotypes loaded yet!)
    _, clean_donors = phase3.donors(args.phase_root, args.phase_manifest, genomes=True)
    superpop_by_sample = {r["sample"]: r["super_pop"] for r in read_tsv(args.phase_root / "population.tsv")}
    donor_sp_1399 = [superpop_by_sample[sm] for sm in clean_donors]
    p3_superpops_2798 = donor_sp_1399 + donor_sp_1399
    with h5py.File(args.chrx_h5, "r") as hf:
        raw_sm = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        s2i = {sm: i for i, sm in enumerate(raw_sm)}
        gt100 = hf["calldata/GT"][100]
        male_sp_counts = {sp: 0 for sp in SUPERPOPS}
        for sm in clean_donors:
            if gt100[s2i[sm], 1] == -1:
                male_sp_counts[superpop_by_sample[sm]] += 1
    check(sum(male_sp_counts.values()) == 688, "Unexpected clean male count")

    # Read ONLY Phase 3 variant positions (no genotypes!) to define unascertained 1240K map grid
    p3_pos_by_chrom: dict[int, set[int]] = {}
    for ch in chroms:
        with h5py.File(args.phase_root / f"ref/chr{ch}.hdf5", "r") as hf:
            pos_arr = hf["variants/POS"][:]
            bc = Counter(int(x) for x in pos_arr)
            p3_pos_by_chrom[ch] = {bp for bp, cnt in bc.items() if cnt == 1}

    # Load Atlas markers.snp genetic map & hist_by_cbp lookup
    atlas_map_raw: dict[int, tuple[list[int], list[float]]] = defaultdict(lambda: ([], []))
    hist_by_cbp: dict[tuple[int, int, str, str], int] = {}
    chrom_set = set(chroms)
    with args.markers_snp.open("rb") as f:
        for col, line in enumerate(f):
            _, cs, ms, bp, a1, a2 = line.split()
            if cs.isdigit():
                ci = int(cs)
                if ci in chrom_set:
                    bpi, s1, s2 = int(bp), a1.decode(), a2.decode()
                    atlas_map_raw[ci][0].append(bpi)
                    atlas_map_raw[ci][1].append(float(ms) * 100.0)
                    hist_by_cbp[(ci, bpi, s1, s2)] = col
    atlas_map_by_chrom = {
        ch: (np.asarray(v[0], dtype=np.int64), np.asarray(v[1], dtype=np.float64))
        for ch, v in atlas_map_raw.items()
    }

    # Load native map unmasked non-palindromic markers aligned to Phase 3 positions
    native_elig_raw: dict[int, dict[int, tuple[float, int, str, str, bool] | None]] = {ch: {} for ch in chroms}
    with args.native_map.open("rb") as f:
        for nc, line in enumerate(f):
            _, cs, ms, bp, a1, a2 = line.split()
            if not cs.isdigit():
                continue
            ci = int(cs)
            if ci not in chrom_set:
                continue
            bpi = int(bp)
            s1, s2 = a1.decode(), a2.decode()
            if _is_struct_masked(ci, bpi) or (s1, s2) not in NON_PAL or bpi not in p3_pos_by_chrom[ci]:
                continue
            d_c = native_elig_raw[ci]
            if bpi in d_c:
                d_c[bpi] = None  # exclude duplicate native coordinates
            else:
                d_c[bpi] = (float(ms) * 100.0, nc, s1, s2, (s1, s2) in TV_NON_PAL)
    native_elig_by_chrom = {
        ch: [(bp, v[0], v[1], v[2], v[3], v[4]) for bp, v in sorted(d_c.items()) if v is not None]
        for ch, d_c in native_elig_raw.items()
    }

    # Load existing 101 primary catalog intervals for upfront catalog_overlap tagging
    catalog_iv_by_chrom: dict[int, list[tuple[int, int, str]]] = defaultdict(list)
    for row in read_tsv(HERE / "historical_biographies_catalog.tsv"):
        if row["cohort"] != "companion_1":
            catalog_iv_by_chrom[int(row["chrom"])].append((int(row["start_bp"]), int(row["end_bp"]), row["locus_id"]))

    # 2. Load Akbari non-reserve partial-UDG test representatives (ZERO reserve access!)
    part_map = {r["assay"]: (r["component"], r["role"]) for r in read_tsv(args.partition)}
    ak_people = {r["genetic_id"]: r for r in read_tsv(args.akbari_release_dir / "context/akbari/people.tsv")}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs/capture.tsv")}
    native_ind_ids = [line.split()[0] for line in args.native_map.with_suffix(".ind").read_text(encoding="utf-8").splitlines()]
    native_total_ind = len(native_ind_ids)
    native_ind_row = {k: int(r["source_row"]) - 1 for k, r in capture.items()}
    check(all(native_ind_ids[row] == capture[k]["genetic_id"] for k, row in native_ind_row.items()), "Native ind mismatch")

    bundle_pins = {r["name"]: r for r in read_tsv(args.source / "outputs/bundle.tsv")}
    ak_packed, ak_roster, _ = load_packed_panel(args.capture_panel, pins=bundle_pins)
    ak_packed_lookup = {r["genetic_id"]: i for i, r in enumerate(ak_roster)}

    test_ids = sorted(g for g, (_, role) in part_map.items() if role == "test" and g in native_ind_row and g in ak_people)
    check(len(test_ids) == 4909, f"Expected 4,909 test reps, got {len(test_ids)}")
    check(all(part_map[g][1] == "test" for g in test_ids), "Reserve leaked into test_ids")
    par_ids = [g for g in test_ids if ak_people[g]["udg"] == "partial" and ak_people[g]["tv_only_guard"] == "0"]
    check(len(par_ids) == 4204, f"Expected 4,204 partial-UDG test reps, got {len(par_ids)}")
    par_roles = np.array([ak_lib.role("akbari", part_map[g][0]) for g in par_ids], dtype=np.int8)
    par_r0 = np.flatnonzero(par_roles == 0)
    par_r1 = np.flatnonzero(par_roles == 1)
    par_r2 = np.flatnonzero(par_roles == 2)
    check((len(par_r0), len(par_r1), len(par_r2)) == (1389, 1413, 1402), "Unexpected Role 0/1/2 partial-UDG counts")

    par_r2_comp_ids = np.array([part_map[par_ids[int(i)]][0] for i in par_r2])
    par_r2_regera_ids = np.array([
        f"{ak_people[par_ids[int(i)]]['region']}|{int(math.floor(float(ak_people[par_ids[int(i)]]['mean_ce']) / 500.0)) * 500}"
        for i in par_r2
    ])
    ak = {
        "native_total_ind": native_total_ind,
        "par_ids": par_ids,
        "par_src_rows": [native_ind_row[g] for g in par_ids],
        "par_packed_rows": np.array([ak_packed_lookup[g] for g in par_ids], dtype=np.int64),
        "par_assay": np.array([classify_assay(capture[g]["assay"]) for g in par_ids], dtype=np.int64),
        "par_r0": par_r0,
        "par_r1": par_r1,
        "par_r2": par_r2,
        "par_r2_comp_ids": par_r2_comp_ids,
        "par_r2_regera_ids": par_r2_regera_ids,
    }

    # 3. Load untouched Atlas catalog + reference LOCO PC1..PC10 axes + orthogonal metadata
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    ref_rows = np.array([data.cohort.members[i].panel_row for i in data.cohort.reference], dtype=np.int64)
    axes = fit_loco_pca_suite(data.packed, data.tv, ref_rows, chroms, n_components=10)

    cat_idx, fit_idx = representatives(data.cohort, args.release_dir)
    at_members = [data.cohort.members[i] for i in np.r_[cat_idx, fit_idx]]
    at_rows = np.array([m.panel_row for m in at_members], dtype=np.int64)

    def _safe_ce(m: Any) -> float:
        if m.reviewed_burial is not None:
            return 0.5 * (m.reviewed_burial[0] + m.reviewed_burial[1])
        try:
            return float(m.mean_ce)
        except ValueError:
            return float("nan")

    at_meta = [
        {
            "genetic_id": m.genetic_id,
            "site_id": int(m.site_id),
            "macro_region": MACRO_REGIONS[m.region(prefer_registry=True)],
            "mean_ce": _safe_ce(m),
        }
        for m in at_members
    ]

    # Archaic panel, RefSeq, sweeps, archaic supplement, and 101-diploid manifest
    with np.load(args.archaic_panel, allow_pickle=False) as za:
        arch_names = [str(x) for x in za["names"].tolist()]
        arch_dosages = za["dosages"]
    arch_idx = {n: i for i, n in enumerate(arch_names)}
    refseq = _load_refseq(args.refseq_gz)
    sweeps_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    if (HERE / "sweeps.json").is_file():
        sw_doc = json.loads((HERE / "sweeps.json").read_text(encoding="utf-8"))["module_s1_enrichment"]
        for row in sw_doc.get("tier_a_inventory", []) + sw_doc.get("tier_b_inventory", []):
            sweeps_by_chrom[int(row["chrom"])].append({
                "locus": str(row["locus"]),
                "start_bp": int(row["start_bp"]),
                "end_bp": int(row["end_bp"]),
            })
    arch_supp_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    if (HERE / "archaic_supplement.json").is_file():
        as_doc = json.loads((HERE / "archaic_supplement.json").read_text(encoding="utf-8"))
        for row in as_doc.get("annotations", []) + as_doc.get("companion_patterns", []):
            arch_supp_by_chrom[int(row["chrom"])].append({
                "category": str(row["category"]),
                "start_bp": int(row["start_bp"]),
                "end_bp": int(row["end_bp"]),
            })
    dp_man = json.loads(args.diploid_manifest.read_text(encoding="utf-8"))
    dp_people = dp_man["people"]

    _SHARED.clear()
    _SHARED.update(
        ak=ak,
        ak_packed=ak_packed,
        native_geno=args.native_map.with_suffix(".geno"),
        native_elig_by_chrom=native_elig_by_chrom,
        atlas_map_by_chrom=atlas_map_by_chrom,
        catalog_iv_by_chrom=catalog_iv_by_chrom,
        axes=axes,
        n_boot=args.n_boot,
        phase_root=args.phase_root,
        clean_donors=clean_donors,
        donor_sp_1399=donor_sp_1399,
        p3_superpops_2798=p3_superpops_2798,
        male_sp_counts=male_sp_counts,
        hist_by_cbp=hist_by_cbp,
        data=data,
        at_rows=at_rows,
        at_meta=at_meta,
        arch_dosages=arch_dosages,
        arch_idx=arch_idx,
        refseq=refseq,
        sweeps_by_chrom=sweeps_by_chrom,
        arch_supp_by_chrom=arch_supp_by_chrom,
        diploid_dir=args.diploid_dir,
        dp_people=dp_people,
    )
    print(f"Loaded inputs in {time.monotonic() - started:.1f}s (chroms={len(chroms)}, workers={args.workers})", flush=True)

    # 4. Stage 1 across chromosomes
    t_s1 = time.monotonic()
    if args.workers == 1 or len(chroms) == 1:
        s1_by_c = {c: _stage1_chrom(c) for c in chroms}
    else:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            s1_by_c = dict(zip(chroms, pool.map(_stage1_chrom, chroms), strict=True))
    s1_elapsed = round(time.monotonic() - t_s1, 2)

    # Serial vs. parallel determinism verification on requested small chromosomes (Stage 1)
    serial_s1_digests: dict[str, str] = {}
    for sc in serial_chroms:
        check(sc in s1_by_c, f"Serial check chrom {sc} not in run")
        def _s1_view(d: dict[str, Any]) -> dict[str, Any]:
            return {k: v for k, v in d.items() if k != "timing_s"}
        ep = canonical(_s1_view(s1_by_c[sc]))
        es = canonical(_s1_view(_stage1_chrom(sc)))
        check(ep == es, f"Stage 1 worker-count determinism failed on chr{sc}")
        serial_s1_digests[str(sc)] = sha256(es).hexdigest()

    # 5. Global Tarone-Holm FWER decisions across all chromosomes (real + 5 null replays)
    def _apply_tarone(items: list[dict[str, Any]], alpha: float) -> tuple[list[dict[str, Any]], dict[str, Any]]:
        if not items:
            return [], {"n_nominated": 0, "k_star": 0, "n_testable": 0, "n_admitted": 0}
        floors = [float(r["eval_r2"]["max_floor"]) for r in items]
        pvals = [float(r["eval_r2"]["max_p"]) for r in items]
        tr = tarone_holm(floors, pvals, alpha)
        admitted = []
        for idx, r in enumerate(items):
            r["eval_r2"]["tarone_testable"] = bool(tr.testable[idx])
            r["eval_r2"]["tarone_holm_p"] = float(tr.adjusted[idx])
            r["eval_r2"]["admitted"] = bool(r["eval_r2"]["sufficient"] and tr.passed[idx])
            if r["eval_r2"]["admitted"]:
                admitted.append(r)
        return admitted, {
            "n_nominated": len(items),
            "k_star": int(tr.k_star),
            "n_testable": int(tr.n_testable),
            "floor_cutoff": float(tr.floor_cutoff),
            "n_admitted": len(admitted),
        }

    arm_decisions: dict[str, Any] = {}
    admitted_real_br: list[dict[str, Any]] = []
    admitted_real_nst: list[dict[str, Any]] = []
    for arm in ["real"] + [f"null_{k}" for k in range(N_NULL_REPLAYS)]:
        all_br = [r for c in chroms for r in s1_by_c[c]["arms"][arm]["branched"]]
        all_nst = [r for c in chroms for r in s1_by_c[c]["arms"][arm]["nested"]]
        adm_br, dec_br = _apply_tarone(all_br, ALPHA_BRANCHED)
        adm_nst, dec_nst = _apply_tarone(all_nst, ALPHA_NESTED)
        arm_decisions[arm] = {"branched": dec_br, "nested": dec_nst}
        if arm == "real":
            admitted_real_br = adm_br
            admitted_real_nst = adm_nst

    print(
        f"Stage 1 global Tarone-Holm: branched real={len(admitted_real_br)}/{arm_decisions['real']['branched']['n_nominated']} "
        f"(nulls={[arm_decisions[f'null_{k}']['branched']['n_admitted'] for k in range(N_NULL_REPLAYS)]}) | "
        f"nested real={len(admitted_real_nst)}/{arm_decisions['real']['nested']['n_nominated']} "
        f"(nulls={[arm_decisions[f'null_{k}']['nested']['n_admitted'] for k in range(N_NULL_REPLAYS)]})",
        flush=True,
    )

    admitted_br_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for r in admitted_real_br:
        admitted_br_by_chrom[int(r["chrom"])].append(r)
    admitted_nst_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for r in admitted_real_nst:
        admitted_nst_by_chrom[int(r["chrom"])].append(r)
    _SHARED["admitted_br_by_chrom"] = admitted_br_by_chrom
    _SHARED["admitted_nst_by_chrom"] = admitted_nst_by_chrom

    # 6. Stage 2: Interior & +-100 kb densification on admitted real branched loci
    t_s2 = time.monotonic()
    active_br_chroms = sorted(admitted_br_by_chrom)
    if args.workers == 1 or len(active_br_chroms) <= 1:
        s2_by_c = {c: _stage2_densify_chrom(c) for c in active_br_chroms}
    else:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            s2_by_c = dict(zip(active_br_chroms, pool.map(_stage2_densify_chrom, active_br_chroms), strict=True))
    s2_elapsed = round(time.monotonic() - t_s2, 2)

    dens_by_id: dict[str, list[dict[str, Any]]] = {}
    dens_all_rows: list[list[Any]] = []
    dens_null_totals = [0] * N_NULL_REPLAYS
    for c in active_br_chroms:
        dens_by_id.update(s2_by_c[c]["passed_by_id"])
        dens_all_rows.extend(s2_by_c[c]["rows"])
        for k in range(N_NULL_REPLAYS):
            dens_null_totals[k] += int(s2_by_c[c]["null_counts"][k])
    _SHARED["dens_by_id"] = dens_by_id
    print(f"Stage 2 densification done in {s2_elapsed:.1f}s (markers={len(dens_all_rows)}, nulls={dens_null_totals})", flush=True)

    # 7. Extract EPO ancestral bases strictly for admitted branched loci markers
    t_s3 = time.monotonic()
    epo_need: dict[int, set[int]] = defaultdict(set)
    for loc in admitted_real_br:
        ch = int(loc["chrom"])
        for part in ("core", "ext_a", "ext_b"):
            for m in loc[part]:
                epo_need[ch].add(int(m["bp"]))
        for m in dens_by_id.get(loc["def_id"], []):
            epo_need[ch].add(int(m["bp"]))
    _SHARED["epo_bases"] = _extract_epo_bases(args.epo_tar_bz2, epo_need, args.epo_cache)

    # Stage 3: Blind living 1000G Phase 3 regime scoring & artifact guards
    active_s3_chroms = sorted(set(admitted_br_by_chrom) | set(admitted_nst_by_chrom))
    if args.workers == 1 or len(active_s3_chroms) <= 1:
        s3_by_c = {c: _stage3_score_chrom(c) for c in active_s3_chroms}
    else:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            s3_by_c = dict(zip(active_s3_chroms, pool.map(_stage3_score_chrom, active_s3_chroms), strict=True))
    s3_elapsed = round(time.monotonic() - t_s3, 2)

    serial_s3_digests: dict[str, str] = {}
    for sc in serial_chroms:
        if sc in s3_by_c:
            ep = canonical(s3_by_c[sc])
            es = canonical(_stage3_score_chrom(sc))
            check(ep == es, f"Stage 3 worker-count determinism failed on chr{sc}")
            serial_s3_digests[str(sc)] = sha256(es).hexdigest()

    # 8. Aggregate outputs & write compact tables + compressed archives
    all_br_scored = [r for c in active_s3_chroms for r in s3_by_c[c]["branched"]]
    all_nst_scored = [r for c in active_s3_chroms for r in s3_by_c[c]["nested"]]
    all_detail = {did: det for c in active_s3_chroms for did, det in s3_by_c[c]["detail"].items()}

    all_br_scored.sort(key=lambda r: (int(r["chrom"]), int(r["start_bp"]), r["def_id"]))
    all_nst_scored.sort(key=lambda r: (int(r["chrom"]), int(r["start_bp"]), r["def_id"]))

    regime_counts = Counter(r["regime"]["regime"] for r in all_br_scored)
    miniy_all = [r for r in all_br_scored if r["regime"]["passes_mini_y_near_limit"]]
    miniy_hwe_clean = [r for r in miniy_all if not r["hwe_paralog_audit"]["paralog_hwe_flag"]]
    miniy_hwe_flagged = [r for r in miniy_all if r["hwe_paralog_audit"]["paralog_hwe_flag"]]
    near_misses = [r for r in all_br_scored if r["is_close_near_miss"]]
    local_islands = [r for r in all_br_scored if r["regime"]["local_branch_island"]]
    clonal_nst = [r for r in all_nst_scored if r["clonal_nested"]]

    # Write compressed archive detail JSON + densified markers TSV (deterministic mtime=0)
    detail_gz = args.archive_dir / "mini_y_trough_detail.json.gz"
    detail_bytes = json.dumps({
        "chroms": chroms,
        "troughs_by_chrom": {str(c): s1_by_c[c]["troughs"] for c in chroms},
        "branched_scored": all_br_scored,
        "nested_scored": all_nst_scored,
        "branched_detail": all_detail,
    }, sort_keys=True, separators=(",", ":")).encode("utf-8")
    with detail_gz.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        gz.write(detail_bytes)

    dens_gz = args.archive_dir / "trough_densification_markers.tsv.gz"
    dens_lines = ["def_id\tchrom\tbp\talleles\tarm\tside\teff_sign\tz0\tz1\tr2_p\tr2_holm\n"]
    for row in sorted(dens_all_rows, key=lambda r: (int(r[1]), int(r[2]), str(r[0]))):
        dens_lines.append("\t".join(str(x) for x in row) + "\n")
    with dens_gz.open("wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        gz.write("".join(dens_lines).encode("utf-8"))

    # Write compact TSV of all Role 2-replicated trough branched loci
    loci_tsv = args.out_dir / "mini_y_trough_loci.tsv"
    with loci_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "def_id", "chrom", "start_bp", "end_bp", "span_bp", "span_class", "trough_class",
            "rate_band", "trough_rate_native", "trough_rate_atlas", "catalog_overlap", "overlap_loci",
            "pi_bg", "r2_hits_a", "r2_hits_b", "r2_incompat", "r2_tarone_p", "regera_ok",
            "n_def_core", "n_def_a", "n_def_b", "n_dens_inside", "n_dens_flank",
            "regime", "passes_mini_y", "local_branch_island", "close_near_miss",
            "win_f4_688", "win_cm_per_mb", "n_br_int", "br_int_f4_688", "br_int_dprime_688",
            "br_full_f4_688", "recomb_frac_int", "recomb_frac_full", "ab_frac", "n_int_xover_clusters",
            "paralog_hwe_flag", "hwe_min_fis", "hwe_flagged_markers", "n_spaced_500bp", "n_int_tv", "n_int_ti",
            "liv_conc", "liv_disc", "split_topology", "archaic_status", "atlas_a_n", "atlas_b_n",
            "dp_a_rx", "dp_b_rx", "genes",
        ])
        for r in all_br_scored:
            m6 = r["metrics_688"]
            ev = r["eval_r2"]
            re_ok = 1 if (ev.get("regera_sensitivity") or {}).get("sufficient_regera") else 0
            hw = r["hwe_paralog_audit"]
            su = r["spacing_udg_audit"]
            pol = r["polarity"] or {}
            at = r["atlas_shared_tv_check"]
            dp_c = r["ancient_diploid_101"]
            w.writerow([
                r["def_id"], r["chrom"], r["start_bp"], r["end_bp"], r["span_bp"], r["span_class"],
                r["trough_class"], r["rate_band"], r["trough_rate_native"], r["trough_rate_atlas"],
                r["catalog_overlap"], ",".join(r["overlap_loci"]), r["pi_bg"],
                ev["branch_hits"][0], ev["branch_hits"][1], ev["incompat_ratio"], f"{ev['tarone_holm_p']:.3e}", re_ok,
                r["n_def_core"], r["n_def_a"], r["n_def_b"], r["n_dens_inside"], r["n_dens_flank"],
                r["regime"]["regime"], int(r["regime"]["passes_mini_y_near_limit"]),
                int(r["regime"]["local_branch_island"]), int(r["is_close_near_miss"]),
                m6["win_f4"], m6["win_cm_per_mb"], m6["n_br_int"], m6["br_int_f4"], m6["br_int_dprime"],
                m6["br_full_f4"], m6["recomb_frac_int"], m6["recomb_frac_full"], m6["ab_frac"], m6["n_internal_crossover_clusters"],
                int(hw["paralog_hwe_flag"]), hw["min_fis"], hw["n_flagged_markers"],
                su["n_spaced_500bp"], su["n_tv"], su["n_ti"], su["n_living_concordant"], su["n_living_discordant"],
                pol.get("split_topology", ""), pol.get("archaic_status", ""),
                at["a_n"], at["b_n"], dp_c["a_rx"], dp_c["b_rx"], ",".join(r["genes"]["genes"][:8]),
            ])

    # Write compact TSV of mini-Y passes + close near-misses
    cands_tsv = args.out_dir / "mini_y_trough_candidates.tsv"
    cand_list = sorted(
        miniy_all + near_misses,
        key=lambda r: (
            0 if (r["regime"]["passes_mini_y_near_limit"] and not r["hwe_paralog_audit"]["paralog_hwe_flag"]) else (1 if r["regime"]["passes_mini_y_near_limit"] else 2),
            r["metrics_688"]["br_int_f4"] if r["metrics_688"]["br_int_f4"] is not None else 9.0,
            r["chrom"], r["start_bp"],
        ),
    )
    with cands_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "tier", "def_id", "chrom", "start_bp", "end_bp", "span_bp", "trough_rate_native",
            "trough_rate_atlas", "catalog_overlap", "overlap_loci", "n_br_int", "br_int_f4_688",
            "br_int_dprime_688", "recomb_frac_int", "ab_frac", "br_full_f4_688", "win_f4_688",
            "n_p3_a", "n_p3_b", "n_p3_ab", "paralog_hwe_flag", "hwe_min_fis", "n_int_tv", "n_int_ti",
            "liv_conc", "liv_disc", "split_topology", "archaic_status", "core_der_frac",
            "atlas_a_n", "atlas_a_sites", "atlas_a_min_ce", "atlas_b_n", "atlas_b_sites", "atlas_b_min_ce",
            "dp_a_rx", "dp_b_rx", "genes",
        ])
        for r in cand_list:
            m6 = r["metrics_688"]
            hw = r["hwe_paralog_audit"]
            su = r["spacing_udg_audit"]
            pol = r["polarity"] or {}
            at = r["atlas_shared_tv_check"]
            dp_c = r["ancient_diploid_101"]
            if r["regime"]["passes_mini_y_near_limit"]:
                tier = "mini_y_hwe_flagged" if hw["paralog_hwe_flag"] else "mini_y_hwe_clean"
            else:
                tier = "close_near_miss"
            w.writerow([
                tier, r["def_id"], r["chrom"], r["start_bp"], r["end_bp"], r["span_bp"],
                r["trough_rate_native"], r["trough_rate_atlas"], r["catalog_overlap"], ",".join(r["overlap_loci"]),
                m6["n_br_int"], m6["br_int_f4"], m6["br_int_dprime"], m6["recomb_frac_int"], m6["ab_frac"],
                m6["br_full_f4"], m6["win_f4"], m6["n_p3_a"], m6["n_p3_b"], m6["n_p3_ab"],
                int(hw["paralog_hwe_flag"]), hw["min_fis"], su["n_tv"], su["n_ti"],
                su["n_living_concordant"], su["n_living_discordant"],
                pol.get("split_topology", ""), pol.get("archaic_status", ""), r["core_der_frac"],
                at["a_n"], at["a_sites"], at["a_min_ce"], at["b_n"], at["b_sites"], at["b_min_ce"],
                dp_c["a_rx"], dp_c["b_rx"], ",".join(r["genes"]["genes"][:8]),
            ])

    # Write compact summary JSON
    summary = {
        "study": "mini_y_trough_search",
        "design_sha256": DESIGN_PIN,
        "reserve_spent": 0,
        "chroms": chroms,
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "toolkit": toolkit_versions(),
            "workers": args.workers,
            "stage1_s": s1_elapsed,
            "stage2_s": s2_elapsed,
            "stage3_s": s3_elapsed,
            "total_s": round(time.monotonic() - started, 2),
        },
        "cohort": {
            "akbari_test_total": 4909,
            "akbari_partial_udg_total": 4204,
            "role0_partial": len(par_r0),
            "role1_partial": len(par_r1),
            "role2_partial": len(par_r2),
            "reserve_untouched_components": 1637,
            "living_1000g_clean_donors": len(clean_donors),
            "living_matched_n": sum(male_sp_counts.values()),
            "living_matched_sp_counts": male_sp_counts,
        },
        "trough_landscape": {
            "n_troughs": sum(s1_by_c[c]["n_troughs"] for c in chroms),
            "n_search_windows": sum(s1_by_c[c]["n_windows"] for c in chroms),
            "n_unique_trough_markers": sum(s1_by_c[c]["n_trough_markers"] for c in chroms),
            "total_trough_mb": round(sum(s1_by_c[c]["trough_bp_sum"] for c in chroms) / 1e6, 3),
        },
        "stage1_decisions": arm_decisions,
        "stage1_null_summary": {
            "branched_null_admissions": [arm_decisions[f"null_{k}"]["branched"]["n_admitted"] for k in range(N_NULL_REPLAYS)],
            "branched_null_max": max(arm_decisions[f"null_{k}"]["branched"]["n_admitted"] for k in range(N_NULL_REPLAYS)),
            "nested_null_admissions": [arm_decisions[f"null_{k}"]["nested"]["n_admitted"] for k in range(N_NULL_REPLAYS)],
            "nested_null_max": max(arm_decisions[f"null_{k}"]["nested"]["n_admitted"] for k in range(N_NULL_REPLAYS)),
        },
        "stage2_densification": {
            "n_replicated_markers": len(dens_all_rows),
            "n_inside": sum(1 for r in dens_all_rows if r[5] == "inside"),
            "n_flank": sum(1 for r in dens_all_rows if r[5] != "inside"),
            "n_tv": sum(1 for r in dens_all_rows if r[4] == "tv"),
            "n_ti": sum(1 for r in dens_all_rows if r[4] == "ti"),
            "null_counts": dens_null_totals,
            "null_max": max(dens_null_totals),
        },
        "stage3_regime_summary": {
            "n_branched_admitted": len(all_br_scored),
            "by_regime": dict(sorted(regime_counts.items())),
            "n_mini_y_total": len(miniy_all),
            "n_mini_y_hwe_clean": len(miniy_hwe_clean),
            "n_mini_y_hwe_flagged": len(miniy_hwe_flagged),
            "n_mini_y_hwe_clean_novel": sum(1 for r in miniy_hwe_clean if r["catalog_overlap"] == "novel_trough"),
            "n_mini_y_hwe_clean_subtrough": sum(1 for r in miniy_hwe_clean if r["catalog_overlap"] == "subtrough_inside_catalog"),
            "n_mini_y_hwe_clean_span_10_80kb": sum(1 for r in miniy_hwe_clean if r["span_class"] == "span_10_80kb"),
            "n_close_near_misses": len(near_misses),
            "n_local_branch_islands": len(local_islands),
            "n_branched_novel": sum(1 for r in all_br_scored if r["catalog_overlap"] == "novel_trough"),
            "n_branched_subtrough": sum(1 for r in all_br_scored if r["catalog_overlap"] == "subtrough_inside_catalog"),
            "n_branched_regera_ok": sum(1 for r in all_br_scored if (r["eval_r2"].get("regera_sensitivity") or {}).get("sufficient_regera")),
            "n_nested_admitted": len(all_nst_scored),
            "n_nested_clonal_hwe_clean": len(clonal_nst),
        },
        "mini_y_hwe_clean_loci": [
            {
                "def_id": r["def_id"], "chrom": r["chrom"], "start_bp": r["start_bp"], "end_bp": r["end_bp"],
                "span_bp": r["span_bp"], "span_class": r["span_class"], "trough_class": r["trough_class"],
                "trough_rate_native": r["trough_rate_native"], "trough_rate_atlas": r["trough_rate_atlas"],
                "catalog_overlap": r["catalog_overlap"], "overlap_loci": r["overlap_loci"],
                "metrics_688": r["metrics_688"], "hwe_paralog_audit": r["hwe_paralog_audit"],
                "spacing_udg_audit": r["spacing_udg_audit"], "polarity": r["polarity"],
                "atlas_shared_tv_check": r["atlas_shared_tv_check"], "ancient_diploid_101": r["ancient_diploid_101"],
                "genes": r["genes"], "sweep_overlaps": r["sweep_overlaps"],
                "archaic_supp_overlaps": r["archaic_supp_overlaps"],
            }
            for r in miniy_hwe_clean
        ],
        "serial_determinism": {
            "chroms": serial_chroms,
            "stage1_digests": serial_s1_digests,
            "stage3_digests": serial_s3_digests,
            "all_byte_identical": bool(serial_chroms) and len(serial_s1_digests) == len(serial_chroms),
        },
        "artifacts": {
            "loci_tsv_sha256": file_sha256(loci_tsv),
            "candidates_tsv_sha256": file_sha256(cands_tsv),
            "detail_json_gz_sha256": file_sha256(detail_gz),
            "detail_json_gz_bytes": detail_gz.stat().st_size,
            "dens_markers_tsv_gz_sha256": file_sha256(dens_gz),
            "dens_markers_tsv_gz_bytes": dens_gz.stat().st_size,
        },
    }
    summary_path = args.out_dir / "mini_y_trough_search.json"
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        f"COMPLETE in {summary['runtime']['total_s']:.1f}s | "
        f"branched={len(all_br_scored)} (mini_y_clean={len(miniy_hwe_clean)}, mini_y_flagged={len(miniy_hwe_flagged)}, "
        f"mini_x={regime_counts.get('mini_x', 0)}, broad={regime_counts.get('broad_window', 0)}, near_miss={len(near_misses)}) | "
        f"nested={len(all_nst_scored)} (clonal_clean={len(clonal_nst)}) | reserve_spent=0",
        flush=True,
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "panel-dir", "release-dir", "markers-snp", "capture-panel", "source",
        "partition", "native-map", "akbari-release-dir", "phase-root", "phase-manifest",
        "chrx-h5", "epo-tar-bz2", "archaic-panel", "refseq-gz", "diploid-dir", "diploid-manifest",
        "out-dir", "archive-dir",
    ):
        ap.add_argument(f"--{name}", type=Path, required=True)
    ap.add_argument("--epo-cache", type=Path, default=None)
    ap.add_argument("--chroms", type=str, default="1-22")
    ap.add_argument("--verify-serial-chroms", type=str, default="")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--n-boot", type=int, default=1000)
    run(ap.parse_args())


if __name__ == "__main__":
    main()
