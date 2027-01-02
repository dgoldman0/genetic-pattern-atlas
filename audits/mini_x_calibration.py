"""Empirical calibration of `mini-Y` vs. `mini-X` vs. autosomal haplotype regimes.

Implements `audits/MINI_X_CALIBRATION_DESIGN.md`:
- Module M1: Phasing-error calibration on real human `chrX` (`688` zero-phasing-error
  hemizygous `1000G` males vs. `688` phased female X copies and strict `652` 1-copy-per-donor
  male-vs.-female parity) across `71` matched non-PAR `chrX` windows.
- Module M2: Four-way recombination spectrum separating **unascertained contiguous physical
  windows** (`[start_bp, end_bp]`) AND **branch-differentiating interior vs. full (`±100 kb`)
  spans** across all `71` Stage D autosomal loci (`14` coldspots, `57` non-coldspots), `71`
  matched non-PAR `chrX` windows (`chrX_matched_71`), and `71` same-chromosome background
  autosomal windows (`auto_bg_71`).
- Module M3: Ascertainment-matched real `chrX` branched families discovered strictly in
  `Roles 0+1` hemizygous non-reserve ancient Akbari males, evaluated out-of-sample in `Role 2`
  ancient males (plus `5` marker-shuffled null replays), densified `±100 kb` in `partial`-UDG
  males, and scored independently on living `1000G chrX` (`688` males + `2,110` all clean X)
  and Ensembl GRCh37 `e71` `homo_sapiens_ancestor_X.fa`.
- Module M4: Quantile tables and empirical placement of all `71` Stage D autosomal loci (and
  the `30` Tier A rooted loci) onto the calibrated `mini-Y` / `mini-X` / background spectrum.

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
import tarfile
import time
from typing import Any

import h5py
import numpy as np
import scipy
from scipy.stats import fisher_exact

from pattern_atlas.adapters import phase3
from pattern_atlas.adapters.discovery import file_sha256, read_tsv, toolkit_versions
from pattern_atlas.builders.inputs import VERSIONS
from pattern_atlas.models.evolutionary_order import (
    classify_intermediate_haplotype,
    holm_adjust,
    score_evolutionary_polarity,
    stratified_flank_decay_test,
)
from pattern_atlas.models.family_taxonomy import score_phased_densified_locus
from pattern_atlas.models.markers import MASKED_BP
from pattern_atlas.models.regime_calibration import (
    compute_haplotype_regime_metrics,
    discover_hemizygous_branched_families,
    match_control_window,
    subsample_superpop_indices,
    summarize_quantiles,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research import akbari as ak_lib
from pattern_atlas.research.akbari import canonical, check, verify
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.inputs import load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "e418954affa1610cbb95c4b080bbf01e51a534ca6c0582d3109cffdbc00ae265"
MYF_LEDGER_PIN = "a7e31e7707f12b4b11b9153b8db02acb01e3d314cf613bbb4039148d9b2fba7e"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
CHRX_H5_PIN = "eae21921df71190b7f3be2c9669353092fc12ea4429f530cca9c25163ea2255a"
EPO_TAR_PIN = "5ec0d8bb169ea820f737492ee07e9a3d07063c0e4bc1449e65cc5588043e5a0f"
MARKERS_SNP_PIN = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"

NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
TV_NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G")})
SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
NONPAR_MIN_BP = 3_000_000
NONPAR_MAX_BP = 154_000_000
N_NULL_REPLAYS = 5

# GRCh37 centromere gaps in kilobases, chr 1..22.
CENTROMERE_KB = [
    (121300, 144650), (92150, 95450), (90400, 93550), (49050, 52750), (46250, 49600),
    (58750, 62000), (57800, 61900), (43750, 46950), (39100, 71050), (39100, 42500),
    (51500, 54900), (34800, 37900), (0, 19250), (0, 20250), (0, 22800), (35200, 46550),
    (22150, 25400), (15200, 18600), (24450, 27850), (26300, 29550), (0, 14650), (0, 16900),
]
CHRX_CENTROMERE_BP = (58_632_012, 61_632_012)

_SHARED: dict[str, Any] = {}


def _native_rows(path: Path, rows: list[int], cols: list[int], total_ind: int) -> np.ndarray:
    width = 308254
    check(path.stat().st_size == 48 + total_ind * width, "Unexpected TGENO.geno dimensions")
    mat = np.memmap(path, mode="r", dtype=np.uint8, offset=48, shape=(total_ind, width))
    ix = np.asarray(cols, dtype=np.int64)
    y = (mat[np.ix_(rows, ix >> 2)] >> (6 - 2 * (ix & 3)).astype(np.uint8)) & 3
    check(not (y == 1).any(), "Heterozygous call in capture TGENO")
    return single_draws(y).T


def _extract_epo_chrx(
    epo_tar_bz2: Path,
    bps: list[int],
    cache_path: Path | None,
) -> dict[int, tuple[str, str]]:
    """Extract Ensembl GRCh37 e71 `homo_sapiens_ancestor_X.fa` bases `(highconf, anycase)`."""
    tar_sha = file_sha256(epo_tar_bz2)
    check(tar_sha == EPO_TAR_PIN, f"EPO tar digest mismatch: {tar_sha}")
    want_bps = sorted(set(bps))
    key_hash = sha256(json.dumps(want_bps).encode()).hexdigest()

    if cache_path is not None and cache_path.is_file():
        cached = json.loads(cache_path.read_text(encoding="utf-8"))
        if cached.get("tar_sha256") == tar_sha and cached.get("key_hash") == key_hash:
            return {int(k): (v[0], v[1]) for k, v in cached["bases"].items()}

    out: dict[int, tuple[str, str]] = {}
    found = False
    with tarfile.open(epo_tar_bz2, "r:bz2") as tf:
        for member in tf:
            if not member.isfile() or not member.name.endswith("_X.fa"):
                continue
            fobj = tf.extractfile(member)
            check(fobj is not None, "Could not extract homo_sapiens_ancestor_X.fa")
            assert fobj is not None
            chunks = [line.strip() for line in fobj if not line.startswith(b">")]
            seq = b"".join(chunks)
            seq_len = len(seq)
            for bp in want_bps:
                pos0 = bp - 1
                if 0 <= pos0 < seq_len:
                    raw = chr(seq[pos0])
                    hi = raw if raw in ("A", "C", "G", "T") else ""
                    anyc = raw.upper() if raw.upper() in ("A", "C", "G", "T") else ""
                    out[bp] = (hi, anyc)
                else:
                    out[bp] = ("", "")
            found = True
            del seq, chunks
            break
    check(found, "homo_sapiens_ancestor_X.fa not found in EPO archive")

    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(
            json.dumps({
                "tar_sha256": tar_sha,
                "key_hash": key_hash,
                "bases": {str(bp): [hi, anyc] for bp, (hi, anyc) in sorted(out.items())},
            }),
            encoding="utf-8",
        )
    return out


def _recomb_frac_from_scored(scored: dict[str, Any], n_markers: int) -> float | None:
    """Compute single-crossover fraction among branch-assigned + recombinant copies when `L >= 4`."""
    if n_markers < 4:
        return None
    a_i = int(scored.get("branch_a_intact", 0))
    b_i = int(scored.get("branch_b_intact", 0))
    rec = int(scored.get("recombinant_ab", 0))
    denom = a_i + b_i + rec
    if denom <= 0:
        return None
    return round(rec / float(denom), 5)


def _rate_cm_per_mb(cm_lo: float, cm_hi: float, bp_lo: int, bp_hi: int) -> float | None:
    span_mb = (bp_hi - bp_lo) / 1e6
    if span_mb <= 0:
        return None
    return round(max(0.0, cm_hi - cm_lo) / span_mb, 4)


def _load_clean_nonpal_h5_chrom(
    h5_path: Path,
    clean_donors: list[str],
    superpop_by_sample: dict[str, str],
) -> dict[str, Any]:
    """Load all unique biallelic non-palindromic SNPs from an autosomal Phase 3 HDF5 for clean donors."""
    donor_keep = set(clean_donors)
    with h5py.File(h5_path, "r") as hf:
        raw_samples = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        s_to_i = {sm: i for i, sm in enumerate(raw_samples) if sm in donor_keep}
        ordered = [sm for sm in clean_donors if sm in s_to_i]
        check(len(ordered) == 1399, f"Expected 1,399 clean donors in {h5_path.name}, got {len(ordered)}")
        col_ix = np.array([s_to_i[sm] for sm in ordered], dtype=np.int64)
        hap_sps = [sp for sm in ordered for sp in (superpop_by_sample[sm], superpop_by_sample[sm])]

        pos_h5 = hf["variants/POS"][:].astype(np.int64)
        cm_h5 = hf["variants/MAP"][:].astype(np.float64) * 100.0
        ref_h5 = hf["variants/REF"].asstr()[:]
        alt_h5 = hf["variants/ALT"].asstr()[:]

        unique = np.r_[True, np.diff(pos_h5) > 0] & np.r_[np.diff(pos_h5) > 0, True]
        biallelic = (alt_h5[:, 1] == "") & (alt_h5[:, 2] == "")
        nonpal = np.array([(ref_h5[j], alt_h5[j, 0]) in NON_PAL for j in range(len(pos_h5))], dtype=bool)
        keep_j = np.flatnonzero(unique & biallelic & nonpal & (cm_h5 >= 0))

        gt_all = hf["calldata/GT"][:]
        gt_clean = gt_all[keep_j][:, col_ix, :].reshape(len(keep_j), -1).astype(np.int8)
        check(gt_clean.shape[1] == 2798 and gt_clean.min() >= 0 and gt_clean.max() <= 1, f"Bad GT on {h5_path.name}")

    pos_k = pos_h5[keep_j]
    cm_k = cm_h5[keep_j]
    ref_k = ref_h5[keep_j]
    alt_k = alt_h5[keep_j, 0]
    p_alt = gt_clean.mean(axis=1, dtype=np.float64)
    mafs = np.minimum(p_alt, 1.0 - p_alt)
    pos_to_idx = {int(pos_k[r]): r for r in range(len(pos_k))}
    return {
        "pos": pos_k,
        "cm": cm_k,
        "ref": ref_k,
        "alt": alt_k,
        "gt": gt_clean,
        "mafs": mafs,
        "pos_to_idx": pos_to_idx,
        "hap_sps": hap_sps,
    }


def _score_autosomal_chrom(chrom: int) -> dict[str, Any]:
    """Score all Stage D loci and matched same-chromosome background windows on one autosome."""
    s = _SHARED
    loci_on_c = s["loci_by_chrom"].get(chrom, [])
    if not loci_on_c:
        return {"chrom": chrom, "loci": {}, "bg_windows": {}, "detail": {}}

    h5_path = s["phase_root"] / "ref" / f"chr{chrom}.hdf5"
    ch_data = _load_clean_nonpal_h5_chrom(h5_path, s["clean_donors"], s["superpop_by_sample"])
    pos = ch_data["pos"]
    cm = ch_data["cm"]
    ref = ch_data["ref"]
    alt = ch_data["alt"]
    gt = ch_data["gt"]
    mafs = ch_data["mafs"]
    p2i = ch_data["pos_to_idx"]
    hap_sps = ch_data["hap_sps"]
    male_sp_counts = s["male_sp_counts"]
    markers_info = s["markers_info"]
    minor_by_col = s["minor_by_col"]

    # Polymorphic subset for unascertained contiguous window comparison (MAF >= 0.02 in 2,798 copies)
    poly_idx = np.flatnonzero(mafs >= 0.02)
    poly_pos = pos[poly_idx]
    poly_cm = cm[poly_idx]
    poly_mafs = mafs[poly_idx]

    # Build exclusion intervals for background window matching:
    # >= 1 Mb around every Stage D locus on this chrom, centromere +-3 Mb, and MASKED_BP (MHC/8p23)
    excl: list[tuple[int, int]] = []
    for it in loci_on_c:
        excl.append((it["start_bp"] - 1_000_000, it["end_bp"] + 1_000_000))
    c_lo, c_hi = CENTROMERE_KB[chrom - 1]
    excl.append((max(0, c_lo * 1000 - 3_000_000), c_hi * 1000 + 3_000_000))
    if chrom in MASKED_BP:
        excl.append(MASKED_BP[chrom])

    def _first_allele_vec(bp: int, a1: str, a2: str) -> tuple[np.ndarray | None, float | None]:
        r = p2i.get(bp)
        if r is None:
            return None, None
        rf, al = str(ref[r]), str(alt[r])
        if a1 == rf and a2 == al:
            return (gt[r] == 0).astype(np.int8), float(cm[r])
        if a1 == al and a2 == rf:
            return (gt[r] == 1).astype(np.int8), float(cm[r])
        return None, None

    def _def_mask(cols: list[int], states: list[int]) -> tuple[np.ndarray | None, int]:
        m = np.ones(gt.shape[1], dtype=bool)
        na = 0
        for col, st in zip(cols, states, strict=True):
            _, bp, a1, a2 = markers_info[col]
            req_a1 = int(int(st) == minor_by_col[col])
            vec, _ = _first_allele_vec(bp, a1, a2)
            if vec is None:
                continue
            na += 1
            m &= (vec == req_a1)
        return (m if na > 0 else None), na

    used_bg: list[tuple[int, int]] = []
    out_loci: dict[str, Any] = {}
    out_bg: dict[str, Any] = {}
    out_detail: dict[str, Any] = {}

    for item in loci_on_c:
        lid = item["locus_id"]
        lo_bp = int(item["start_bp"])
        hi_bp = int(item["end_bp"])
        span_bp = hi_bp - lo_bp
        prim_def = item["prim_def"]
        c_cols = [int(c) for c in prim_def["core_cols"]]
        a_cols = [int(c) for c in prim_def["ext_a_cols"]]
        b_cols = [int(c) for c in prim_def["ext_b_cols"]]

        # --- Layer A: Unascertained contiguous physical window [start_bp, end_bp] ---
        i_lo = int(np.searchsorted(poly_pos, lo_bp, side="left"))
        i_hi = int(np.searchsorted(poly_pos, hi_bp, side="right"))
        win_poly_rows = poly_idx[i_lo:i_hi]
        n_win = len(win_poly_rows)
        if n_win >= 2:
            win_mat = gt[win_poly_rows]
            win_span_bp = int(poly_pos[i_hi - 1] - poly_pos[i_lo])
            win_cm_span = round(float(poly_cm[i_hi - 1] - poly_cm[i_lo]), 5)
            win_cm_per_mb = _rate_cm_per_mb(float(poly_cm[i_lo]), float(poly_cm[i_hi - 1]), int(poly_pos[i_lo]), int(poly_pos[i_hi - 1]))
            win_med_maf = round(float(np.median(poly_mafs[i_lo:i_hi])), 4)
            win_metrics = compute_haplotype_regime_metrics(
                win_mat, superpops=hap_sps, target_sp_counts=male_sp_counts, min_maf=0.02, min_gamete=2, seed_label=f"autowin|{lid}"
            )
        else:
            win_span_bp = span_bp
            win_cm_span = None
            win_cm_per_mb = None
            win_med_maf = 0.15
            win_metrics = None

        # Match 1:1 same-chromosome autosomal background window (unascertained contiguous)
        bg_rec = None
        if n_win >= 2:
            bg_m = match_control_window(
                max(win_span_bp, 1000),
                n_win,
                win_med_maf,
                poly_pos,
                poly_mafs,
                exclude_intervals=excl,
                used_intervals=used_bg,
            )
            if bg_m is not None:
                used_bg.append((bg_m["start_bp"], bg_m["end_bp"]))
                bg_rows = poly_idx[bg_m["start_idx"]:bg_m["end_idx"]]
                bg_cm_lo = float(poly_cm[bg_m["start_idx"]])
                bg_cm_hi = float(poly_cm[bg_m["end_idx"] - 1])
                bg_metrics = compute_haplotype_regime_metrics(
                    gt[bg_rows], superpops=hap_sps, target_sp_counts=male_sp_counts, min_maf=0.02, min_gamete=2, seed_label=f"autobg|{lid}"
                )
                bg_rec = {
                    "locus_id": lid,
                    "chrom": chrom,
                    **bg_m,
                    "cm_span": round(bg_cm_hi - bg_cm_lo, 5),
                    "cm_per_mb": _rate_cm_per_mb(bg_cm_lo, bg_cm_hi, bg_m["start_bp"], bg_m["end_bp"]),
                    "metrics": bg_metrics,
                }
        out_bg[lid] = bg_rec

        # --- Layer B: Branch-differentiating interior vs. full (+-100 kb) span ---
        by_bp: dict[int, dict[str, Any]] = {}
        for m in item["branch_markers"]:
            by_bp[int(m["bp"])] = dict(m)
        for col, st in zip(a_cols, prim_def["ext_a_states"], strict=True):
            _, bp, a1, a2 = markers_info[col]
            if bp not in by_bp:
                req_a1 = int(int(st) == minor_by_col[col])
                by_bp[bp] = {"bp": bp, "alleles": (a1, a2), "eff_sign": 1 if req_a1 == 1 else -1, "arm": "def_a", "side": "inside"}
        for col, st in zip(b_cols, prim_def["ext_b_states"], strict=True):
            _, bp, a1, a2 = markers_info[col]
            if bp not in by_bp:
                req_a1 = int(int(st) == minor_by_col[col])
                by_bp[bp] = {"bp": bp, "alleles": (a1, a2), "eff_sign": -1 if req_a1 == 1 else 1, "arm": "def_b", "side": "inside"}

        rows_full, pos_full, cm_full, flk_full, tv_full = [], [], [], [], []
        for bp in sorted(by_bp):
            m = by_bp[bp]
            a1, a2 = m["alleles"]
            vec, cm_v = _first_allele_vec(bp, a1, a2)
            if vec is None or cm_v is None:
                continue
            a_match = vec if int(m["eff_sign"]) > 0 else (1 - vec).astype(np.int8)
            rows_full.append(a_match)
            pos_full.append(bp)
            cm_full.append(cm_v)
            flk_full.append(m["side"] != "inside")
            tv_full.append(m["arm"] in ("tv", "def_a", "def_b"))

        # Original defining masks for cis AB fraction
        cm_m, c_na = _def_mask(c_cols, prim_def["core_states"])
        am_m, a_na = _def_mask(a_cols, prim_def["ext_a_states"])
        bm_m, b_na = _def_mask(b_cols, prim_def["ext_b_states"])
        na_m, _ = _def_mask(a_cols, [1 - int(x) for x in prim_def["ext_a_states"]])
        nb_m, _ = _def_mask(b_cols, [1 - int(x) for x in prim_def["ext_b_states"]])
        if cm_m is not None and am_m is not None and bm_m is not None and na_m is not None and nb_m is not None:
            orig_a = int((cm_m & am_m & nb_m).sum())
            orig_b = int((cm_m & bm_m & na_m).sum())
            orig_ab = int((cm_m & am_m & bm_m).sum())
            orig_c0 = int((cm_m & na_m & nb_m).sum())
            ab_denom = orig_a + orig_b + orig_ab
            ab_frac = round(orig_ab / float(ab_denom), 5) if ab_denom > 0 else None
        else:
            orig_a = orig_b = orig_ab = orig_c0 = None
            ab_frac = None

        if rows_full:
            mat_full = np.stack(rows_full, axis=0)
            flk_arr = np.asarray(flk_full, dtype=bool)
            int_ix = np.flatnonzero(~flk_arr)

            # Full-span branch metrics
            full_reg = compute_haplotype_regime_metrics(
                mat_full, superpops=hap_sps, target_sp_counts=male_sp_counts, min_maf=0.02, min_gamete=2, seed_label=f"brfull|{lid}"
            )
            full_sc = score_phased_densified_locus(
                mat_full, pos_full, flk_full, tv_full, superpops=hap_sps, intact_thresh=0.85, n_sign_flips=0
            )
            full_rec_frac = _recomb_frac_from_scored(full_sc, len(rows_full))
            full_cm_span = round(cm_full[-1] - cm_full[0], 5)
            full_cm_rate = _rate_cm_per_mb(cm_full[0], cm_full[-1], pos_full[0], pos_full[-1])

            # Interior-only branch metrics
            if len(int_ix) >= 2:
                mat_int = mat_full[int_ix]
                pos_int = [pos_full[i] for i in int_ix]
                cm_int = [cm_full[i] for i in int_ix]
                tv_int = [tv_full[i] for i in int_ix]
                int_reg = compute_haplotype_regime_metrics(
                    mat_int, superpops=hap_sps, target_sp_counts=male_sp_counts, min_maf=0.02, min_gamete=2, seed_label=f"brint|{lid}"
                )
                int_sc = score_phased_densified_locus(
                    mat_int, pos_int, [False] * len(pos_int), tv_int, superpops=hap_sps, intact_thresh=0.85, n_sign_flips=0
                )
                int_rec_frac = _recomb_frac_from_scored(int_sc, len(int_ix))
                int_cm_span = round(cm_int[-1] - cm_int[0], 5)
                int_cm_rate = _rate_cm_per_mb(cm_int[0], cm_int[-1], pos_int[0], pos_int[-1])
            else:
                int_reg = None
                int_sc = None
                int_rec_frac = None
                int_cm_span = None
                int_cm_rate = None
        else:
            full_reg = full_sc = full_rec_frac = full_cm_span = full_cm_rate = None
            int_reg = int_sc = int_rec_frac = int_cm_span = int_cm_rate = None
            int_ix = np.array([], dtype=np.int64)

        out_loci[lid] = {
            "locus_id": lid,
            "chrom": chrom,
            "start_bp": lo_bp,
            "end_bp": hi_bp,
            "span_bp": span_bp,
            "coldspot": bool(item["coldspot"]),
            "in_tier_a30": bool(item["in_tier_a30"]),
            "primary_def_id": prim_def["id"],
            "n_win_poly": n_win,
            "win_span_bp": win_span_bp,
            "win_med_maf": win_med_maf,
            "win_cm_span": win_cm_span,
            "win_cm_per_mb": win_cm_per_mb,
            "win_metrics": win_metrics,
            "n_br_int": int(len(int_ix)),
            "n_br_full": len(rows_full),
            "br_int_cm_span": int_cm_span,
            "br_int_cm_per_mb": int_cm_rate,
            "br_full_cm_span": full_cm_span,
            "br_full_cm_per_mb": full_cm_rate,
            "br_int_metrics": int_reg,
            "br_full_metrics": full_reg,
            "br_int_a_intact": int(int_sc["branch_a_intact"]) if int_sc else None,
            "br_int_b_intact": int(int_sc["branch_b_intact"]) if int_sc else None,
            "br_int_recomb": int(int_sc["recombinant_ab"]) if int_sc else None,
            "recomb_frac_int": int_rec_frac,
            "br_full_a_intact": int(full_sc["branch_a_intact"]) if full_sc else None,
            "br_full_b_intact": int(full_sc["branch_b_intact"]) if full_sc else None,
            "br_full_recomb": int(full_sc["recombinant_ab"]) if full_sc else None,
            "recomb_frac_full": full_rec_frac,
            "orig_a_copies": orig_a,
            "orig_b_copies": orig_b,
            "orig_ab_copies": orig_ab,
            "orig_c0_copies": orig_c0,
            "ab_frac": ab_frac,
        }
        out_detail[lid] = {"n_br_markers": len(rows_full), "n_int_markers": int(len(int_ix))}

    return {"chrom": chrom, "loci": out_loci, "bg_windows": out_bg, "detail": out_detail}


def _score_chrx_module(
    chrx_h5: Path,
    clean_donors: list[str],
    superpop_by_sample: dict[str, str],
    autosomal_loci_ordered: list[dict[str, Any]],
    native_map: Path,
    native_geno: Path,
    native_total_ind: int,
    ak_males: dict[str, Any],
    epo_tar_bz2: Path,
    epo_chrx_cache: Path | None,
) -> dict[str, Any]:
    """Run Module M1 (`chrX` phasing calibration), matched `chrX_71` windows, and Module M3 (`chrX` branched families)."""
    donor_keep = set(clean_donors)
    with h5py.File(chrx_h5, "r") as hf:
        raw_samples = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        s_to_i = {sm: i for i, sm in enumerate(raw_samples) if sm in donor_keep}
        ordered = [sm for sm in clean_donors if sm in s_to_i]
        check(len(ordered) == 1399, f"Expected 1,399 clean donors on chrX, got {len(ordered)}")
        col_ix = np.array([s_to_i[sm] for sm in ordered], dtype=np.int64)

        pos_all = hf["variants/POS"][:].astype(np.int64)
        cm_all = hf["variants/MAP"][:].astype(np.float64) * 100.0
        ref_all = hf["variants/REF"].asstr()[:]
        alt_all = hf["variants/ALT"].asstr()[:]

        unique = np.r_[True, np.diff(pos_all) > 0] & np.r_[np.diff(pos_all) > 0, True]
        biallelic = (alt_all[:, 1] == "") & (alt_all[:, 2] == "")
        nonpar = (pos_all >= NONPAR_MIN_BP) & (pos_all <= NONPAR_MAX_BP)
        nonpal = np.array([(ref_all[j], alt_all[j, 0]) in NON_PAL for j in range(len(pos_all))], dtype=bool)
        keep_j = np.flatnonzero(unique & biallelic & nonpar & nonpal & (cm_all >= 0))

        gt_raw = hf["calldata/GT"][:][keep_j][:, col_ix, :].astype(np.int8)  # (K, 1399, 2)

    # Split 1,399 clean donors into physically hemizygous males vs diploid females
    is_male = (gt_raw[0, :, 1] == -1)
    check(bool((gt_raw[:, is_male, 1] == -1).all()), "Non-hemizygous male call inside non-PAR chrX")
    check(bool((gt_raw[:, is_male, 0] >= 0).all() and (gt_raw[:, is_male, 0] <= 1).all()), "Invalid male chrX GT")
    check(bool((gt_raw[:, ~is_male, :] >= 0).all() and (gt_raw[:, ~is_male, :] <= 1).all()), "Invalid female chrX GT")

    male_donors = [ordered[i] for i in np.flatnonzero(is_male)]
    female_donors = [ordered[i] for i in np.flatnonzero(~is_male)]
    check(len(male_donors) == 688 and len(female_donors) == 711, f"Unexpected clean sex counts: {len(male_donors)}M/{len(female_donors)}F")

    male_sps = [superpop_by_sample[sm] for sm in male_donors]
    female_1per_sps = [superpop_by_sample[sm] for sm in female_donors]
    female_2_sps = [sp for sm in female_donors for sp in (superpop_by_sample[sm], superpop_by_sample[sm])]
    all_x_sps = male_sps + female_2_sps

    male_sp_counts = {sp: int(sum(1 for x in male_sps if x == sp)) for sp in SUPERPOPS}
    female_donor_sp_counts = {sp: int(sum(1 for x in female_1per_sps if x == sp)) for sp in SUPERPOPS}
    parity_1per_sp_counts = {sp: min(male_sp_counts[sp], female_donor_sp_counts[sp]) for sp in SUPERPOPS}  # sum = 652

    gt_male = gt_raw[:, is_male, 0]  # (K, 688)
    gt_female_2 = gt_raw[:, ~is_male, :].reshape(len(keep_j), -1)  # (K, 1422)
    gt_female_copy0 = gt_raw[:, ~is_male, 0]  # (K, 711) strictly 1 copy per female
    gt_all_x = np.hstack((gt_male, gt_female_2))  # (K, 2110)

    pos_x = pos_all[keep_j]
    cm_x = cm_all[keep_j]
    ref_x = ref_all[keep_j]
    alt_x = alt_all[keep_j, 0]
    p_alt_x = gt_all_x.mean(axis=1, dtype=np.float64)
    mafs_x = np.minimum(p_alt_x, 1.0 - p_alt_x)
    pos_to_x = {int(pos_x[r]): r for r in range(len(pos_x))}

    # Polymorphic subset (MAF >= 0.02 in 2,110 clean X copies) for 1:1 matched chrX_71 windows
    poly_x_ix = np.flatnonzero(mafs_x >= 0.02)
    poly_x_pos = pos_x[poly_x_ix]
    poly_x_cm = cm_x[poly_x_ix]
    poly_x_mafs = mafs_x[poly_x_ix]

    # Pre-draw deterministic superpop-matched female/male indices for M1 parity checks
    fem_688_ix = subsample_superpop_indices(female_2_sps, male_sp_counts, seed_label="m1|fem688")
    fem_688_sps = [female_2_sps[i] for i in fem_688_ix]
    m652_ix = subsample_superpop_indices(male_sps, parity_1per_sp_counts, seed_label="m1|m652")
    f652_ix = subsample_superpop_indices(female_1per_sps, parity_1per_sp_counts, seed_label="m1|f652")

    # --- Module M1 + Matched `chrX_71` windows (excluding chrX centromere +-3 Mb) ---
    chrx_excl = [(CHRX_CENTROMERE_BP[0] - 3_000_000, CHRX_CENTROMERE_BP[1] + 3_000_000)]
    used_chrx: list[tuple[int, int]] = []
    chrx_matched: dict[str, Any] = {}

    for loc in autosomal_loci_ordered:
        lid = loc["locus_id"]
        n_win = int(loc["n_win_poly"])
        if n_win < 2:
            chrx_matched[lid] = None
            continue
        wm = match_control_window(
            max(int(loc["win_span_bp"]), 1000),
            n_win,
            float(loc["win_med_maf"]),
            poly_x_pos,
            poly_x_mafs,
            exclude_intervals=chrx_excl,
            used_intervals=used_chrx,
            min_bp=NONPAR_MIN_BP,
            max_bp=NONPAR_MAX_BP,
        )
        if wm is None:
            chrx_matched[lid] = None
            continue
        used_chrx.append((wm["start_bp"], wm["end_bp"]))
        rows = poly_x_ix[wm["start_idx"]:wm["end_idx"]]
        cm_lo = float(poly_x_cm[wm["start_idx"]])
        cm_hi = float(poly_x_cm[wm["end_idx"] - 1])

        m_male688 = compute_haplotype_regime_metrics(gt_male[rows], superpops=male_sps, min_maf=0.02, min_gamete=2, seed_label=f"xm|{lid}")
        m_fem688 = compute_haplotype_regime_metrics(gt_female_2[rows][:, fem_688_ix], superpops=fem_688_sps, min_maf=0.02, min_gamete=2, seed_label=f"xf|{lid}")
        m_all2110 = compute_haplotype_regime_metrics(gt_all_x[rows], superpops=all_x_sps, target_sp_counts=male_sp_counts, min_maf=0.02, min_gamete=2, seed_label=f"xa|{lid}")
        m_m652 = compute_haplotype_regime_metrics(gt_male[rows][:, m652_ix], min_maf=0.02, min_gamete=2)
        m_f652 = compute_haplotype_regime_metrics(gt_female_copy0[rows][:, f652_ix], min_maf=0.02, min_gamete=2)

        chrx_matched[lid] = {
            "locus_id": lid,
            **wm,
            "cm_span": round(cm_hi - cm_lo, 5),
            "cm_per_mb": _rate_cm_per_mb(cm_lo, cm_hi, wm["start_bp"], wm["end_bp"]),
            "male_688": m_male688,
            "female_688": m_fem688,
            "all_2110": m_all2110,
            "male_652_1per": m_m652["full"],
            "female_652_1per": m_f652["full"],
        }

    # --- Sensitivity control: uniform non-PAR `chrX` physical-span-matched windows (71) ---
    # Diagnoses and eliminates the 1240K SNP-density telomeric shift observed when forcing sparse chrX
    # (~236 poly SNPs/Mb) to match autosomal Stage D density (~383 poly SNPs/Mb).
    rng_uni = np.random.default_rng(deterministic_seed("chrx-span-uniform-71"))
    chrx_span_uniform: dict[str, Any] = {}
    used_uni: list[tuple[int, int]] = []
    for loc in autosomal_loci_ordered:
        lid = loc["locus_id"]
        w_bp = max(int(loc["win_span_bp"]), 1000)
        picked = None
        for allow_ov in (False, True):
            for _ in range(300):
                lo = int(rng_uni.integers(NONPAR_MIN_BP, NONPAR_MAX_BP - w_bp))
                hi = lo + w_bp
                if lo <= CHRX_CENTROMERE_BP[1] + 3_000_000 and hi >= CHRX_CENTROMERE_BP[0] - 3_000_000:
                    continue
                if (not allow_ov) and any(not (hi < ulo or lo > uhi) for ulo, uhi in used_uni):
                    continue
                i0 = int(np.searchsorted(poly_x_pos, lo, side="left"))
                i1 = int(np.searchsorted(poly_x_pos, hi, side="right"))
                if i1 - i0 < 4:
                    continue
                rows_u = poly_x_ix[i0:i1]
                m_m = compute_haplotype_regime_metrics(gt_male[rows_u], superpops=male_sps, min_maf=0.02, min_gamete=2, seed_label=f"xum|{lid}")
                if m_m["full"]["f_4gam"] is None:
                    continue
                m_f = compute_haplotype_regime_metrics(gt_female_2[rows_u][:, fem_688_ix], superpops=fem_688_sps, min_maf=0.02, min_gamete=2, seed_label=f"xuf|{lid}")
                m_a = compute_haplotype_regime_metrics(gt_all_x[rows_u], superpops=all_x_sps, target_sp_counts=male_sp_counts, min_maf=0.02, min_gamete=2, seed_label=f"xua|{lid}")
                cm_u_lo = float(poly_x_cm[i0])
                cm_u_hi = float(poly_x_cm[i1 - 1])
                s_bp = int(poly_x_pos[i0])
                e_bp = int(poly_x_pos[i1 - 1])
                used_uni.append((s_bp, e_bp))
                picked = {
                    "locus_id": lid,
                    "start_bp": s_bp,
                    "end_bp": e_bp,
                    "span_bp": e_bp - s_bp,
                    "n_markers": i1 - i0,
                    "cm_span": round(cm_u_hi - cm_u_lo, 5),
                    "cm_per_mb": _rate_cm_per_mb(cm_u_lo, cm_u_hi, s_bp, e_bp),
                    "male_688": m_m,
                    "female_688": m_f,
                    "all_2110": m_a,
                }
                break
            if picked is not None:
                break
        chrx_span_uniform[lid] = picked

    # Summarize M1 phasing calibration across matched chrX windows (and uniform-span sensitivity windows)
    m1_diffs_f4_688, m1_diffs_dp_688, m1_diffs_h80_688 = [], [], []
    m1_diffs_f4_652, m1_diffs_dp_652 = [], []
    m1_diffs_f4_eur, m1_diffs_dp_eur = [], []
    m1_uni_f4_688, m1_uni_dp_688 = [], []
    for rec in chrx_span_uniform.values():
        if rec is None:
            continue
        mf, ff = rec["male_688"]["full"], rec["female_688"]["full"]
        if mf["f_4gam"] is not None and ff["f_4gam"] is not None:
            m1_uni_f4_688.append(ff["f_4gam"] - mf["f_4gam"])
            m1_uni_dp_688.append(ff["mean_dprime"] - mf["mean_dprime"])
    for rec in chrx_matched.values():
        if rec is None:
            continue
        mf, ff = rec["male_688"]["full"], rec["female_688"]["full"]
        if mf["f_4gam"] is not None and ff["f_4gam"] is not None:
            m1_diffs_f4_688.append(ff["f_4gam"] - mf["f_4gam"])
            m1_diffs_dp_688.append(ff["mean_dprime"] - mf["mean_dprime"])
            m1_diffs_h80_688.append(ff["n_haps_80pct"] - mf["n_haps_80pct"])
        m6, f6 = rec["male_652_1per"], rec["female_652_1per"]
        if m6["f_4gam"] is not None and f6["f_4gam"] is not None:
            m1_diffs_f4_652.append(f6["f_4gam"] - m6["f_4gam"])
            m1_diffs_dp_652.append(f6["mean_dprime"] - m6["mean_dprime"])
        me, fe = rec["male_688"]["eur"], rec["female_688"]["eur"]
        if me and fe and me["f_4gam"] is not None and fe["f_4gam"] is not None:
            m1_diffs_f4_eur.append(fe["f_4gam"] - me["f_4gam"])
            m1_diffs_dp_eur.append(fe["mean_dprime"] - me["mean_dprime"])

    m1_summary = {
        "n_windows": sum(1 for r in chrx_matched.values() if r is not None),
        "n_uniform_windows": sum(1 for r in chrx_span_uniform.values() if r is not None),
        "male_688_sp_counts": male_sp_counts,
        "female_donor_sp_counts": female_donor_sp_counts,
        "parity_652_sp_counts": parity_1per_sp_counts,
        "female_minus_male_688": {
            "f_4gam": summarize_quantiles(m1_diffs_f4_688),
            "mean_dprime": summarize_quantiles(m1_diffs_dp_688),
            "n_haps_80pct": summarize_quantiles(m1_diffs_h80_688),
        },
        "female_minus_male_688_uniform_span": {
            "f_4gam": summarize_quantiles(m1_uni_f4_688),
            "mean_dprime": summarize_quantiles(m1_uni_dp_688),
        },
        "female_minus_male_652_1per": {
            "f_4gam": summarize_quantiles(m1_diffs_f4_652),
            "mean_dprime": summarize_quantiles(m1_diffs_dp_652),
        },
        "female_minus_male_eur": {
            "f_4gam": summarize_quantiles(m1_diffs_f4_eur),
            "mean_dprime": summarize_quantiles(m1_diffs_dp_eur),
        },
    }

    # --- Module M3: Ascertainment-matched real `chrX` branched families in hemizygous ancient Akbari males ---
    # Align Akbari native chr23 non-PAR non-palindromic SNPs to chX1240/chrX.hdf5
    aligned_chrx_snps: list[dict[str, Any]] = []
    with native_map.open("r", encoding="utf-8") as f:
        for nat_col, line in enumerate(f):
            parts = line.split()
            if parts[1] != "23":
                continue
            bp = int(parts[3])
            if bp < NONPAR_MIN_BP or bp > NONPAR_MAX_BP:
                continue
            a1, a2 = parts[4], parts[5]
            if (a1, a2) not in NON_PAL:
                continue
            xr = pos_to_x.get(bp)
            if xr is None:
                continue
            rf, al = str(ref_x[xr]), str(alt_x[xr])
            if a1 == rf and a2 == al:
                a1_is_alt = 0
            elif a1 == al and a2 == rf:
                a1_is_alt = 1
            else:
                continue
            aligned_chrx_snps.append({
                "nat_col": nat_col,
                "x_row": xr,
                "bp": bp,
                "cm": float(cm_x[xr]),
                "a1": a1,
                "a2": a2,
                "a1_is_alt": a1_is_alt,
                "is_tv": (a1, a2) in TV_NON_PAL,
            })

    aligned_chrx_snps.sort(key=lambda d: d["bp"])
    nat_cols_all = [d["nat_col"] for d in aligned_chrx_snps]
    tv_local_ix = [i for i, d in enumerate(aligned_chrx_snps) if d["is_tv"]]

    # Load all aligned non-PAR non-palindromic chr23 calls for non-reserve test males (0 reserve!)
    mat_ak_all = _native_rows(native_geno, ak_males["src_rows"], nat_cols_all, native_total_ind)  # (M_all, N_males)
    r0_ix = ak_males["r0_ix"]
    r1_ix = ak_males["r1_ix"]
    r2_ix = ak_males["r2_ix"]
    r0_p_ix = ak_males["r0_partial_ix"]
    r1_p_ix = ak_males["r1_partial_ix"]
    r2_p_ix = ak_males["r2_partial_ix"]
    all_p_ix = ak_males["all_partial_ix"]

    # Discovery on TVs strictly across Roles 0+1 -> out-of-sample evaluation on Role 2
    tv_pos = np.array([aligned_chrx_snps[i]["bp"] for i in tv_local_ix], dtype=np.int64)
    tv_cm = np.array([aligned_chrx_snps[i]["cm"] for i in tv_local_ix], dtype=np.float64)
    mat_tv = mat_ak_all[tv_local_ix]

    disc_real = discover_hemizygous_branched_families(
        mat_tv[:, r0_ix], mat_tv[:, r1_ix], mat_tv[:, r2_ix], tv_pos, tv_cm
    )

    # 5 within-role marker-shuffled negative controls (carrying missingness with calls)
    null_replays: list[dict[str, Any]] = []
    for rep in range(N_NULL_REPLAYS):
        rng = np.random.default_rng(deterministic_seed(f"chrx-null-replay|{rep}"))
        s0 = np.stack([rng.permutation(mat_tv[i, r0_ix]) for i in range(len(tv_local_ix))], axis=0)
        s1 = np.stack([rng.permutation(mat_tv[i, r1_ix]) for i in range(len(tv_local_ix))], axis=0)
        s2 = np.stack([rng.permutation(mat_tv[i, r2_ix]) for i in range(len(tv_local_ix))], axis=0)
        res_n = discover_hemizygous_branched_families(s0, s1, s2, tv_pos, tv_cm)
        null_replays.append({
            "replay": rep,
            "n_components": res_n["n_components"],
            "n_nominated": res_n["n_nominated"],
            "n_replicated": res_n["n_replicated"],
        })

    # Replicated chrX branched loci: +-100 kb densification (Roles 0+1 partial -> Role 2 partial Holm <= 0.05)
    # + living 1000G chrX (688 males + 2,110 all) + EPO chrX rooting + Holocene flank decay
    all_bps_arr = np.array([d["bp"] for d in aligned_chrx_snps], dtype=np.int64)
    rep_cands = [c for c in disc_real["loci"] if c["replicated_r2"]]

    # First perform +-100 kb densification for each replicated chrX locus so we know exact EPO sites to query
    densified_chrx_specs: list[dict[str, Any]] = []
    epo_need_bps: list[int] = []

    for idx_c, cand in enumerate(rep_cands):
        clid = f"chrx_{idx_c + 1:02d}_{cand['start_bp']}"
        # Map raw TV indices back to aligned_chrx_snps local indices
        c_loc = [tv_local_ix[i] for i in cand["core_raw"]]
        a_loc = [tv_local_ix[i] for i in cand["a_raw"]]
        b_loc = [tv_local_ix[i] for i in cand["b_raw"]]
        c_m1 = cand["core_minor_is_1"]
        a_m1 = cand["a_minor_is_1"]
        b_m1 = cand["b_minor_is_1"]
        def_loc_set = set(c_loc) | set(a_loc) | set(b_loc)

        # Build defining masks across ALL test males (1 = minor allele)
        def _def_ak_mask(loc_ixs: list[int], m1_flags: list[bool]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            sub = mat_ak_all[loc_ixs]
            req = np.array([1 if f else 0 for f in m1_flags], dtype=np.int8)[:, None]
            obs = (sub >= 0).all(axis=0)
            all_hit = obs & (sub == req).all(axis=0)
            all_zer = obs & (sub == (1 - req)).all(axis=0)
            return obs, all_hit, all_zer

        c_obs, c_hit, _ = _def_ak_mask(c_loc, c_m1)
        a_obs, a_hit, a_zer = _def_ak_mask(a_loc, a_m1)
        b_obs, b_hit, b_zer = _def_ak_mask(b_loc, b_m1)
        ak_comp = c_obs & a_obs & b_obs
        ak_a_only = ak_comp & c_hit & a_hit & b_zer
        ak_b_only = ak_comp & c_hit & b_hit & a_zer
        ak_ab = ak_comp & c_hit & a_hit & b_hit
        ak_c0 = ak_comp & c_hit & a_zer & b_zer

        # Densify +-100 kb on partial-UDG Roles 0+1 males, evaluate on Role 2 partial-UDG males
        win_lo = cand["start_bp"] - 100_000
        win_hi = cand["end_bp"] + 100_000
        j0 = int(np.searchsorted(all_bps_arr, win_lo, side="left"))
        j1 = int(np.searchsorted(all_bps_arr, win_hi, side="right"))

        # Branch label vector y in {-1, 0, 1}: 1 = Branch A, 0 = Branch B
        y_ak = np.full(mat_ak_all.shape[1], -1, dtype=np.int8)
        y_ak[ak_a_only] = 1
        y_ak[ak_b_only] = 0

        y_r0p = y_ak[r0_p_ix]
        y_r1p = y_ak[r1_p_ix]
        y_r2p = y_ak[r2_p_ix]

        nom_dens: list[dict[str, Any]] = []
        p_r2_list: list[float] = []
        for li in range(j0, j1):
            if li in def_loc_set:
                continue
            # Check Role 0 partial and Role 1 partial
            x0 = mat_ak_all[li, r0_p_ix]
            x1 = mat_ak_all[li, r1_p_ix]
            ok0 = (y_r0p >= 0) & (x0 >= 0)
            ok1 = (y_r1p >= 0) & (x1 >= 0)
            if int(ok0.sum()) < 12 or int(ok1.sum()) < 12:
                continue
            y0s, x0s = y_r0p[ok0].astype(np.float64), x0[ok0].astype(np.float64)
            y1s, x1s = y_r1p[ok1].astype(np.float64), x1[ok1].astype(np.float64)
            if y0s.var() <= 1e-12 or x0s.var() <= 1e-12 or y1s.var() <= 1e-12 or x1s.var() <= 1e-12:
                continue
            z0 = float(((y0s - y0s.mean()) * (x0s - x0s.mean())).mean() / math.sqrt(y0s.var() * x0s.var())) * math.sqrt(len(y0s))
            z1 = float(((y1s - y1s.mean()) * (x1s - x1s.mean())).mean() / math.sqrt(y1s.var() * x1s.var())) * math.sqrt(len(y1s))
            if abs(z0) < 3.0 or abs(z1) < 3.0 or (z0 * z1 <= 0.0):
                continue
            eff_sign = 1 if z0 > 0 else -1

            # Evaluate in held-out Role 2 partial-UDG males
            x2 = mat_ak_all[li, r2_p_ix]
            ok2 = (y_r2p >= 0) & (x2 >= 0)
            if int(ok2.sum()) < 8:
                continue
            n11 = int(((y_r2p[ok2] == 1) & (x2[ok2] == 1)).sum())
            n10 = int(((y_r2p[ok2] == 1) & (x2[ok2] == 0)).sum())
            n01 = int(((y_r2p[ok2] == 0) & (x2[ok2] == 1)).sum())
            n00 = int(((y_r2p[ok2] == 0) & (x2[ok2] == 0)).sum())
            # One-sided Fisher in the exact discovery sign direction
            alt_dir = "greater" if eff_sign > 0 else "less"
            _, fp2 = fisher_exact([[n11, n10], [n01, n00]], alternative=alt_dir)
            d_snp = aligned_chrx_snps[li]
            side = "inside" if (cand["start_bp"] <= d_snp["bp"] <= cand["end_bp"]) else ("left" if d_snp["bp"] < cand["start_bp"] else "right")
            nom_dens.append({
                "local_ix": li,
                "x_row": d_snp["x_row"],
                "bp": d_snp["bp"],
                "cm": d_snp["cm"],
                "a1": d_snp["a1"],
                "a2": d_snp["a2"],
                "a1_is_alt": d_snp["a1_is_alt"],
                "is_tv": d_snp["is_tv"],
                "eff_sign": eff_sign,
                "side": side,
                "z0": round(z0, 3),
                "z1": round(z1, 3),
                "r2_p": float(fp2),
            })
            p_r2_list.append(float(fp2))

        q_r2 = holm_adjust(p_r2_list)
        passed_dens = []
        for rec_d, qv in zip(nom_dens, q_r2, strict=True):
            rec_d["r2_holm"] = round(float(qv), 6)
            if qv <= 0.05:
                passed_dens.append(rec_d)
                epo_need_bps.append(rec_d["bp"])

        for li in (*c_loc, *a_loc, *b_loc):
            epo_need_bps.append(aligned_chrx_snps[li]["bp"])

        densified_chrx_specs.append({
            "clid": clid,
            "cand": cand,
            "c_loc": c_loc, "a_loc": a_loc, "b_loc": b_loc,
            "c_m1": c_m1, "a_m1": a_m1, "b_m1": b_m1,
            "ak_counts": {
                "n_comp": int(ak_comp.sum()),
                "a_only": int(ak_a_only.sum()),
                "b_only": int(ak_b_only.sum()),
                "ab": int(ak_ab.sum()),
                "c0": int(ak_c0.sum()),
                "ab_frac": round(int(ak_ab.sum()) / float(max(int(ak_a_only.sum() + ak_b_only.sum() + ak_ab.sum()), 1)), 5),
            },
            "n_dens_nominated": len(nom_dens),
            "passed_dens": passed_dens,
        })

    # Extract EPO chrX ancestral bases once for all needed coordinates
    epo_chrx = _extract_epo_chrx(epo_tar_bz2, epo_need_bps, epo_chrx_cache) if epo_need_bps else {}

    def _epo_a1_is_anc(bp: int, a1: str, a2: str) -> int:
        hi, _ = epo_chrx.get(bp, ("", ""))
        if hi == a1:
            return 1
        if hi == a2:
            return 0
        return -1

    # Score every replicated chrX branched locus on living 1000G (688 males + 2,110 all X), EPO chrX, & ancient males
    chrx_branched_out: list[dict[str, Any]] = []
    chrx_flank_tests: list[dict[str, Any]] = []

    for spec in densified_chrx_specs:
        clid = spec["clid"]
        cand = spec["cand"]
        lo_bp, hi_bp = int(cand["start_bp"]), int(cand["end_bp"])
        c_loc, a_loc, b_loc = spec["c_loc"], spec["a_loc"], spec["b_loc"]
        c_m1, a_m1, b_m1 = spec["c_m1"], spec["a_m1"], spec["b_m1"]

        # Unascertained contiguous physical window on chrX [start_bp, end_bp]
        i_lo = int(np.searchsorted(poly_x_pos, lo_bp, side="left"))
        i_hi = int(np.searchsorted(poly_x_pos, hi_bp, side="right"))
        win_rows = poly_x_ix[i_lo:i_hi]
        if len(win_rows) >= 2:
            win_male688 = compute_haplotype_regime_metrics(gt_male[win_rows], superpops=male_sps, min_maf=0.02, min_gamete=2, seed_label=f"xbrw|{clid}")
            win_all2110 = compute_haplotype_regime_metrics(gt_all_x[win_rows], superpops=all_x_sps, target_sp_counts=male_sp_counts, min_maf=0.02, min_gamete=2, seed_label=f"xbrwa|{clid}")
            win_cm_span = round(float(poly_x_cm[i_hi - 1] - poly_x_cm[i_lo]), 5)
            win_cm_rate = _rate_cm_per_mb(float(poly_x_cm[i_lo]), float(poly_x_cm[i_hi - 1]), int(poly_x_pos[i_lo]), int(poly_x_pos[i_hi - 1]))
        else:
            win_male688 = win_all2110 = win_cm_span = win_cm_rate = None

        # Core EPO polarization
        n_c_pol = n_c_der = 0
        for li, m1 in zip(c_loc, c_m1, strict=True):
            ds = aligned_chrx_snps[li]
            a1_anc = _epo_a1_is_anc(ds["bp"], ds["a1"], ds["a2"])
            if a1_anc >= 0:
                n_c_pol += 1
                # Target allele is a1 iff m1 is True
                if (m1 and a1_anc == 0) or ((not m1) and a1_anc == 1):
                    n_c_der += 1
        core_der_frac = round(n_c_der / float(n_c_pol), 4) if n_c_pol > 0 else None

        # Build branch-differentiating marker list: passed_dens + defining ext_a (+1) + ext_b (-1)
        br_items: dict[int, dict[str, Any]] = {}
        for dm in spec["passed_dens"]:
            br_items[dm["bp"]] = dm
        for li, m1 in zip(a_loc, a_m1, strict=True):
            ds = aligned_chrx_snps[li]
            br_items[ds["bp"]] = {**ds, "local_ix": li, "eff_sign": 1 if m1 else -1, "side": "inside"}
        for li, m1 in zip(b_loc, b_m1, strict=True):
            ds = aligned_chrx_snps[li]
            br_items[ds["bp"]] = {**ds, "local_ix": li, "eff_sign": -1 if m1 else 1, "side": "inside"}

        ordered_br = [br_items[bp] for bp in sorted(br_items)]

        def _x_first_vec(gt_mat: np.ndarray, x_row: int, a1_is_alt: int) -> np.ndarray:
            return (gt_mat[x_row] == a1_is_alt).astype(np.int8)

        def _x_def_masks(gt_mat: np.ndarray) -> dict[str, np.ndarray]:
            H = gt_mat.shape[1]
            def _all_hit_zer(locs: list[int], flags: list[bool]) -> tuple[np.ndarray, np.ndarray]:
                h = np.ones(H, dtype=bool)
                z = np.ones(H, dtype=bool)
                for li, f in zip(locs, flags, strict=True):
                    ds = aligned_chrx_snps[li]
                    v = _x_first_vec(gt_mat, ds["x_row"], ds["a1_is_alt"])
                    req = 1 if f else 0
                    h &= (v == req)
                    z &= (v == (1 - req))
                return h, z
            ch, _ = _all_hit_zer(c_loc, c_m1)
            ah, az = _all_hit_zer(a_loc, a_m1)
            bh, bz = _all_hit_zer(b_loc, b_m1)
            return {"a": ch & ah & bz, "b": ch & bh & az, "ab": ch & ah & bh, "c0": ch & az & bz, "c": ch}

        def _score_x_cohort(gt_mat: np.ndarray, sps: list[str], donor_ids: list[int], tag: str) -> dict[str, Any]:
            rows_a = []
            bps_o = []
            cms_o = []
            flks_o = []
            tvs_o = []
            anc_is_a = []
            for m in ordered_br:
                v = _x_first_vec(gt_mat, m["x_row"], m["a1_is_alt"])
                a_match = v if m["eff_sign"] > 0 else (1 - v).astype(np.int8)
                rows_a.append(a_match)
                bps_o.append(m["bp"])
                cms_o.append(m["cm"])
                flks_o.append(m["side"] != "inside")
                tvs_o.append(m["is_tv"])
                a1_anc = _epo_a1_is_anc(m["bp"], m["a1"], m["a2"])
                anc_is_a.append((a1_anc if m["eff_sign"] > 0 else (1 - a1_anc)) if a1_anc >= 0 else -1)

            mat_f = np.stack(rows_a, axis=0)
            flk_arr = np.asarray(flks_o, dtype=bool)
            int_ix = np.flatnonzero(~flk_arr)
            dmasks = _x_def_masks(gt_mat)
            na_c, nb_c, nab_c, nc0_c = int(dmasks["a"].sum()), int(dmasks["b"].sum()), int(dmasks["ab"].sum()), int(dmasks["c0"].sum())
            ab_f = round(nab_c / float(na_c + nb_c + nab_c), 5) if (na_c + nb_c + nab_c) > 0 else None

            full_reg = compute_haplotype_regime_metrics(mat_f, superpops=sps, min_maf=0.02, min_gamete=2, seed_label=f"xbrf|{tag}|{clid}")
            full_sc = score_phased_densified_locus(mat_f, bps_o, flks_o, tvs_o, superpops=sps, intact_thresh=0.85, n_sign_flips=400, seed_label=f"xsf|{tag}|{clid}")
            full_rec_f = _recomb_frac_from_scored(full_sc, len(ordered_br))

            if len(int_ix) >= 2:
                mat_i = mat_f[int_ix]
                bps_i = [bps_o[i] for i in int_ix]
                tvs_i = [tvs_o[i] for i in int_ix]
                int_reg = compute_haplotype_regime_metrics(mat_i, superpops=sps, min_maf=0.02, min_gamete=2, seed_label=f"xbri|{tag}|{clid}")
                int_sc = score_phased_densified_locus(mat_i, bps_i, [False] * len(bps_i), tvs_i, superpops=sps, intact_thresh=0.85, n_sign_flips=0)
                int_rec_f = _recomb_frac_from_scored(int_sc, len(int_ix))
            else:
                int_reg = int_sc = int_rec_f = None

            # EPO polarity + recurring intermediate classification
            anc_arr = np.asarray(anc_is_a, dtype=np.int8)
            pol = score_evolutionary_polarity(
                mat_f, anc_arr, flk_arr, dmasks["a"], dmasks["b"], sps, donor_ids,
                n_perm=500, seed_label=f"xpol|{tag}|{clid}",
            )
            # Recurring intermediates (>= 5 copies among non-A, non-B core carriers)
            inter_mechs: Counter[str] = Counter()
            other_m = (~dmasks["a"]) & (~dmasks["b"]) & dmasks["c"]
            if int(other_m.sum()) > 0:
                c_haps = Counter(mat_f[:, i].tobytes() for i in np.flatnonzero(other_m))
                for hbytes, cnt in c_haps.most_common(10):
                    if cnt < 5:
                        continue
                    hv = np.frombuffer(hbytes, dtype=np.int8)
                    cl = classify_intermediate_haplotype(
                        hv, anc_arr,
                        pol["priv_a_indices"], pol["priv_b_indices"], pol["trunk_indices"],
                        bps_o,
                    )
                    inter_mechs[cl["classification"]] += 1

            return {
                "n_br_int": int(len(int_ix)),
                "n_br_full": len(ordered_br),
                "orig_a": na_c, "orig_b": nb_c, "orig_ab": nab_c, "orig_c0": nc0_c, "ab_frac": ab_f,
                "br_int_metrics": int_reg,
                "br_full_metrics": full_reg,
                "recomb_frac_int": int_rec_f,
                "recomb_frac_full": full_rec_f,
                "full_sign_flip_p": full_sc.get("sign_flip_p"),
                "full_mean_signed_r": full_sc.get("mean_signed_r"),
                "polarity": {k: v for k, v in pol.items() if not k.startswith("p_der_") and not k.endswith("_indices")},
                "inter_mechanisms": dict(inter_mechs),
            }

        male_donor_ids = list(range(len(male_sps)))
        all_x_donor_ids = list(range(len(male_sps))) + [len(male_sps) + i for i in range(len(female_donors)) for _ in (0, 1)]
        sc_m688 = _score_x_cohort(gt_male, male_sps, male_donor_ids, "m688")
        sc_a2110 = _score_x_cohort(gt_all_x, all_x_sps, all_x_donor_ids, "a2110")

        # Ancient hemizygous male Holocene flanking decay test (strictly partial-UDG non-reserve males)
        flk_flags_br = np.array([m["side"] != "inside" for m in ordered_br], dtype=bool)
        int_m_br = ~flk_flags_br
        flk_m_br = flk_flags_br
        flank_res_loc = []
        if int(int_m_br.sum()) >= 5 and int(flk_m_br.sum()) >= 3:
            br_loc_ixs = [m["local_ix"] for m in ordered_br]
            br_signs = np.array([m["eff_sign"] for m in ordered_br], dtype=np.int8)
            raw_p = mat_ak_all[br_loc_ixs][:, all_p_ix]
            ori_p = np.where(raw_p < 0, -1, np.where(br_signs[:, None] > 0, raw_p, 1 - raw_p)).astype(np.int8)
            d_i = ori_p[int_m_br]
            d_f = ori_p[flk_m_br]
            i_obs = (d_i >= 0).sum(axis=0)
            f_obs = (d_f >= 0).sum(axis=0)
            ok_c = (i_obs >= 5) & (f_obs >= 3)
            fi = np.where(ok_c, np.where(d_i >= 0, d_i, 0).sum(axis=0) / np.maximum(i_obs, 1), np.nan)
            ff = np.where(ok_c, np.where(d_f >= 0, d_f, 0).sum(axis=0) / np.maximum(f_obs, 1), np.nan)
            for br_lbl, smask, is_b in (("A", ok_c & (fi >= 0.85), False), ("B", ok_c & (fi <= 0.15), True)):
                pos_s = np.flatnonzero(smask)
                if len(pos_s) < 20:
                    continue
                orig_mi = [int(all_p_ix[p]) for p in pos_s]
                dates_fd = [ak_males["mean_ce"][i] for i in orig_mi]
                if (max(dates_fd) - min(dates_fd)) < 1500.0:
                    continue
                y_fd = [float(1.0 - ff[p]) if is_b else float(ff[p]) for p in pos_s]
                reg_fd = [ak_males["region"][i] for i in orig_mi]
                fd = stratified_flank_decay_test(dates_fd, y_fd, reg_fd, n_perm=2000, seed_label=f"xfd|{clid}|{br_lbl}")
                if fd.get("testable"):
                    rec_fd = {"clid": clid, "branch": br_lbl, **fd}
                    flank_res_loc.append(rec_fd)
                    chrx_flank_tests.append(rec_fd)

        chrx_branched_out.append({
            "locus_id": clid,
            "start_bp": lo_bp,
            "end_bp": hi_bp,
            "span_bp": hi_bp - lo_bp,
            "span_cm": cand["span_cm"],
            "near_centromere": bool(lo_bp <= CHRX_CENTROMERE_BP[1] + 3_000_000 and hi_bp >= CHRX_CENTROMERE_BP[0] - 3_000_000),
            "n_def_core": len(c_loc),
            "n_def_a": len(a_loc),
            "n_def_b": len(b_loc),
            "n_dens_nominated": spec["n_dens_nominated"],
            "n_dens_passed": len(spec["passed_dens"]),
            "disc_counts_01": cand["disc_counts_01"],
            "eval_r2": cand["eval_r2"],
            "ak_all_males": spec["ak_counts"],
            "core_der_frac": core_der_frac,
            "n_win_poly": int(len(win_rows)),
            "win_cm_span": win_cm_span,
            "win_cm_per_mb": win_cm_rate,
            "win_male_688": win_male688,
            "win_all_2110": win_all2110,
            "living_male_688": sc_m688,
            "living_all_2110": sc_a2110,
            "holocene_flank_tests": flank_res_loc,
        })

    # Global Holm across all testable chrX Holocene flank-decay tests
    if chrx_flank_tests:
        q_fd = holm_adjust([t["perm_p_one_sided_decay"] for t in chrx_flank_tests])
        for t, qv in zip(chrx_flank_tests, q_fd, strict=True):
            t["holm_p"] = round(float(qv), 6)
            t["holm_pass"] = bool(qv <= 0.05)

    return {
        "male_sp_counts": male_sp_counts,
        "m1_phasing_calibration": m1_summary,
        "chrx_matched_71": chrx_matched,
        "chrx_span_uniform_71": chrx_span_uniform,
        "m3_discovery": {
            "n_aligned_nonpal_snps": len(aligned_chrx_snps),
            "n_aligned_tv": len(tv_local_ix),
            "n_eligible_tv": disc_real["n_eligible_markers"],
            "n_components": disc_real["n_components"],
            "n_nominated": disc_real["n_nominated"],
            "n_replicated": disc_real["n_replicated"],
            "null_replays": null_replays,
            "null_max_replicated": max((r["n_replicated"] for r in null_replays), default=0),
            "n_flank_decay_tests": len(chrx_flank_tests),
            "n_flank_decay_holm_pass": sum(1 for t in chrx_flank_tests if t.get("holm_pass")),
        },
        "chrx_branched_loci": chrx_branched_out,
    }


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(toolkit_versions() == VERSIONS, "Toolkit version mismatch")
    verify(HERE / "MINI_X_CALIBRATION_DESIGN.md", DESIGN_PIN)
    verify(args.myf_ledger, MYF_LEDGER_PIN)
    verify(args.partition, PARTITION_PIN)
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    verify(args.akbari_release_dir / "context/akbari/people.tsv", AKBARI_PEOPLE_PIN)
    verify(args.chrx_h5, CHRX_H5_PIN)
    verify(args.epo_tar_bz2, EPO_TAR_PIN)
    verify(args.markers_snp, MARKERS_SNP_PIN)

    # 1. Read all 71 Stage D densified loci and Tier A 30 flags
    dens_loci = read_tsv(HERE / "branch_densification_loci.tsv")
    tax_by_loc = {r["locus_id"]: r for r in read_tsv(HERE / "family_taxonomy_loci.tsv")}
    dens_loci.sort(key=lambda r: (int(r["chrom"]), int(r["start_bp"]), r["locus_id"]))
    check(len(dens_loci) == 71, f"Expected 71 Stage D loci, got {len(dens_loci)}")
    lids_71 = {r["locus_id"] for r in dens_loci}

    with gzip.open(args.myf_ledger, "rt", encoding="utf-8") as f:
        myf = json.loads(f.read())
    t2b_map: dict[str, dict[str, Any]] = {}
    for dname in ("AB|real", "BA|real"):
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in myf[dname][tier]:
                t2b_map.setdefault(r["id"], r)

    raw_dens_by_loc: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with gzip.open(args.dens_markers, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["passed"] == "1" and r["non_palindromic"] == "1" and r["locus_id"] in lids_71:
                al = r["alleles"].replace("/", "")
                raw_dens_by_loc[r["locus_id"]].append({
                    "bp": int(r["bp"]),
                    "alleles": (al[0], al[1]),
                    "sign": int(r["sign"]),
                    "def_id": r["def_id"],
                    "arm": r["arm"],
                    "side": r["side"],
                    "chrom": int(r["chrom"]),
                })

    need_chroms = sorted({int(r["chrom"]) for r in dens_loci})
    need_chrom_bytes = {str(c).encode() for c in need_chroms}

    markers_info: dict[int, tuple[int, int, str, str]] = {}
    with args.markers_snp.open("rb") as f:
        for col, line in enumerate(f):
            _, cs, _, bp, a1, a2 = line.split()
            if cs in need_chrom_bytes:
                markers_info[col] = (int(cs), int(bp), a1.decode(), a2.decode())

    # Assemble harmonized loci per chromosome (exact sec_orient alignment to primary_def_id)
    loci_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)

    def _def_ab_sets(rec: dict[str, Any]) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
        return (
            {(int(c), int(s)) for c, s in zip(rec["ext_a_cols"], rec["ext_a_states"], strict=True)},
            {(int(c), int(s)) for c, s in zip(rec["ext_b_cols"], rec["ext_b_states"], strict=True)},
        )

    for row in dens_loci:
        lid = row["locus_id"]
        ch = int(row["chrom"])
        tax_r = tax_by_loc[lid]
        prim_id = tax_r["primary_def_id"]
        prim_def = t2b_map[prim_id]
        pa_set, pb_set = _def_ab_sets(prim_def)

        sec_orient: dict[str, int | None] = {prim_id: 1}
        for m in raw_dens_by_loc[lid]:
            did = m["def_id"]
            if did in sec_orient:
                continue
            d_rec = t2b_map.get(did)
            if d_rec is None:
                sec_orient[did] = None
                continue
            sa, sb = _def_ab_sets(d_rec)
            same_sc = len(sa & pa_set) + len(sb & pb_set)
            flip_sc = len(sa & pb_set) + len(sb & pa_set)
            sec_orient[did] = 1 if same_sc > flip_sc else (-1 if flip_sc > same_sc else None)

        dedup_m: dict[int, dict[str, Any]] = {}
        for m in raw_dens_by_loc[lid]:
            ori = sec_orient.get(m["def_id"])
            if ori is None:
                continue
            bp = m["bp"]
            if bp in dedup_m and m["def_id"] != prim_id:
                continue
            dedup_m[bp] = {
                "bp": bp, "alleles": m["alleles"], "eff_sign": int(m["sign"]) * ori,
                "arm": m["arm"], "side": m["side"],
            }

        loci_by_chrom[ch].append({
            "locus_id": lid,
            "chrom": ch,
            "start_bp": int(row["start_bp"]),
            "end_bp": int(row["end_bp"]),
            "coldspot": int(row["any_coldspot"]) == 1,
            "in_tier_a30": (int(row["any_both"]) == 1 or int(row["any_diploid_both"]) == 1),
            "prim_def": prim_def,
            "branch_markers": [dedup_m[bp] for bp in sorted(dedup_m)],
        })

    # 2. Verify Phase 3 donors + read reference minor_by_col from frozen 45-panel store
    _, clean_donors = phase3.donors(args.phase_root, args.phase_manifest, genomes=True)
    superpop_by_sample = {r["sample"]: r["super_pop"] for r in read_tsv(args.phase_root / "population.tsv")}

    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    ref_rows = np.array([data.cohort.members[i].panel_row for i in data.cohort.reference], dtype=np.int64)
    minor_by_col: dict[int, int] = {}
    for ch in need_chroms:
        for v in reference_markers(data.packed, ref_rows, data.tv[ch], data.positions, data.regions):
            minor_by_col[int(v.col)] = int(v.minor_draw)

    # Determine exact 688 clean male superpop counts from chrX.hdf5 up front (needed for autosomal N=688 matching)
    with h5py.File(args.chrx_h5, "r") as hf:
        raw_sm = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        s2i = {sm: i for i, sm in enumerate(raw_sm)}
        gt100 = hf["calldata/GT"][100]
        male_sp_counts = {sp: 0 for sp in SUPERPOPS}
        for sm in clean_donors:
            if gt100[s2i[sm], 1] == -1:
                male_sp_counts[superpop_by_sample[sm]] += 1
    check(sum(male_sp_counts.values()) == 688, f"Expected 688 clean males, got {sum(male_sp_counts.values())}")

    # 3. Run Module M2 across autosomes in parallel (fork pool) + serial determinism check on chr21 & chr22
    _SHARED.clear()
    _SHARED.update({
        "loci_by_chrom": loci_by_chrom,
        "markers_info": markers_info,
        "minor_by_col": minor_by_col,
        "phase_root": args.phase_root,
        "clean_donors": clean_donors,
        "superpop_by_sample": superpop_by_sample,
        "male_sp_counts": male_sp_counts,
    })

    workers = max(1, min(args.workers, len(need_chroms)))
    if workers > 1:
        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
            auto_by_c = {res["chrom"]: res for res in ex.map(_score_autosomal_chrom, need_chroms)}
    else:
        auto_by_c = {ch: _score_autosomal_chrom(ch) for ch in need_chroms}

    serial_det: dict[str, Any] = {}
    for sch in (21, 22):
        if sch in auto_by_c:
            ser = _score_autosomal_chrom(sch)
            d_par = sha256(canonical(auto_by_c[sch])).hexdigest()
            d_ser = sha256(canonical(ser)).hexdigest()
            check(d_par == d_ser, f"Serial determinism mismatch on chr{sch}: {d_par} != {d_ser}")
            serial_det[f"chr{sch}"] = {"sha256": d_ser, "byte_identical": True}

    auto_loci: dict[str, Any] = {}
    auto_bg: dict[str, Any] = {}
    for ch in need_chroms:
        auto_loci.update(auto_by_c[ch]["loci"])
        auto_bg.update(auto_by_c[ch]["bg_windows"])
    auto_loci_ordered = [auto_loci[r["locus_id"]] for r in dens_loci]

    # 4. Prepare non-reserve Akbari test males (strictly 0 reserve!) for Module M3
    part_map = {r["assay"]: (r["component"], r["role"]) for r in read_tsv(args.partition)}
    ak_people = {r["genetic_id"]: r for r in read_tsv(args.akbari_release_dir / "context/akbari/people.tsv")}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs/capture.tsv")}
    native_ind_ids = [line.split()[0] for line in args.native_map.with_suffix(".ind").read_text(encoding="utf-8").splitlines()]
    native_total_ind = len(native_ind_ids)
    native_ind_row = {k: int(r["source_row"]) - 1 for k, r in capture.items()}
    check(all(native_ind_ids[row] == capture[k]["genetic_id"] for k, row in native_ind_row.items()), "Native ind mismatch")

    male_ids = sorted(
        g for g, (_, role) in part_map.items()
        if role == "test" and g in native_ind_row and g in ak_people and ak_people[g]["sex"] == "M"
    )
    check(all(part_map[g][1] == "test" for g in male_ids), "Non-test individual leaked into male_ids")
    check(len({part_map[g][0] for g in male_ids}) == len(male_ids), "Duplicate component in test males")

    roles_m = np.array([ak_lib.role("akbari", part_map[g][0]) for g in male_ids], dtype=np.int8)
    partial_m = np.array([ak_people[g]["udg"] == "partial" and ak_people[g]["tv_only_guard"] == "0" for g in male_ids], dtype=bool)
    ak_males = {
        "ids": male_ids,
        "src_rows": [native_ind_row[g] for g in male_ids],
        "r0_ix": np.flatnonzero(roles_m == 0),
        "r1_ix": np.flatnonzero(roles_m == 1),
        "r2_ix": np.flatnonzero(roles_m == 2),
        "r0_partial_ix": np.flatnonzero((roles_m == 0) & partial_m),
        "r1_partial_ix": np.flatnonzero((roles_m == 1) & partial_m),
        "r2_partial_ix": np.flatnonzero((roles_m == 2) & partial_m),
        "all_partial_ix": np.flatnonzero(partial_m),
        "region": [ak_people[g]["region"] for g in male_ids],
        "mean_ce": [float(ak_people[g]["mean_ce"]) for g in male_ids],
    }

    # Run chrX Module (M1 + matched chrX_71 + M3) + exact repeat determinism check on chrX
    chrx_res = _score_chrx_module(
        args.chrx_h5, clean_donors, superpop_by_sample, auto_loci_ordered,
        args.native_map, args.native_map.with_suffix(".geno"), native_total_ind,
        ak_males, args.epo_tar_bz2, args.epo_chrx_cache,
    )
    chrx_rep = _score_chrx_module(
        args.chrx_h5, clean_donors, superpop_by_sample, auto_loci_ordered,
        args.native_map, args.native_map.with_suffix(".geno"), native_total_ind,
        ak_males, args.epo_tar_bz2, args.epo_chrx_cache,
    )
    d_x1 = sha256(canonical(chrx_res)).hexdigest()
    d_x2 = sha256(canonical(chrx_rep)).hexdigest()
    check(d_x1 == d_x2, f"chrX determinism mismatch: {d_x1} != {d_x2}")
    serial_det["chrX"] = {"sha256": d_x1, "byte_identical": True}

    # 5. Module M4: Empirical regime quantile summaries across all calibrated cohorts
    def _extract_group_stats(records: list[dict[str, Any]], kind: str) -> dict[str, Any]:
        if kind == "auto_stage_d":
            return {
                "n": len(records),
                "win_f4_688": summarize_quantiles([r["win_metrics"]["matched_n"]["f_4gam"] if r["win_metrics"] else None for r in records]),
                "win_dprime_688": summarize_quantiles([r["win_metrics"]["matched_n"]["mean_dprime"] if r["win_metrics"] else None for r in records]),
                "win_r2_688": summarize_quantiles([r["win_metrics"]["matched_n"]["mean_r2"] if r["win_metrics"] else None for r in records]),
                "win_n80_688": summarize_quantiles([r["win_metrics"]["matched_n"]["n_haps_80pct"] if r["win_metrics"] else None for r in records]),
                "win_he_688": summarize_quantiles([r["win_metrics"]["matched_n"]["haplotype_diversity_he"] if r["win_metrics"] else None for r in records]),
                "win_f4_eur": summarize_quantiles([r["win_metrics"]["eur"]["f_4gam"] if r["win_metrics"] and r["win_metrics"]["eur"] else None for r in records]),
                "win_cm_per_mb": summarize_quantiles([r["win_cm_per_mb"] for r in records]),
                "br_int_f4_688": summarize_quantiles([r["br_int_metrics"]["matched_n"]["f_4gam"] if r["br_int_metrics"] else None for r in records]),
                "br_int_dprime_688": summarize_quantiles([r["br_int_metrics"]["matched_n"]["mean_dprime"] if r["br_int_metrics"] else None for r in records]),
                "br_full_f4_688": summarize_quantiles([r["br_full_metrics"]["matched_n"]["f_4gam"] if r["br_full_metrics"] else None for r in records]),
                "br_full_dprime_688": summarize_quantiles([r["br_full_metrics"]["matched_n"]["mean_dprime"] if r["br_full_metrics"] else None for r in records]),
                "recomb_frac_int": summarize_quantiles([r["recomb_frac_int"] for r in records]),
                "recomb_frac_full": summarize_quantiles([r["recomb_frac_full"] for r in records]),
                "ab_frac": summarize_quantiles([r["ab_frac"] for r in records]),
            }
        if kind == "auto_bg":
            valid = [r for r in records if r is not None]
            return {
                "n": len(valid),
                "win_f4_688": summarize_quantiles([r["metrics"]["matched_n"]["f_4gam"] for r in valid]),
                "win_dprime_688": summarize_quantiles([r["metrics"]["matched_n"]["mean_dprime"] for r in valid]),
                "win_r2_688": summarize_quantiles([r["metrics"]["matched_n"]["mean_r2"] for r in valid]),
                "win_n80_688": summarize_quantiles([r["metrics"]["matched_n"]["n_haps_80pct"] for r in valid]),
                "win_he_688": summarize_quantiles([r["metrics"]["matched_n"]["haplotype_diversity_he"] for r in valid]),
                "win_f4_eur": summarize_quantiles([r["metrics"]["eur"]["f_4gam"] if r["metrics"]["eur"] else None for r in valid]),
                "win_cm_per_mb": summarize_quantiles([r["cm_per_mb"] for r in valid]),
            }
        if kind == "chrx_matched":
            valid = [r for r in records if r is not None]
            return {
                "n": len(valid),
                "win_f4_male688": summarize_quantiles([r["male_688"]["full"]["f_4gam"] for r in valid]),
                "win_dprime_male688": summarize_quantiles([r["male_688"]["full"]["mean_dprime"] for r in valid]),
                "win_r2_male688": summarize_quantiles([r["male_688"]["full"]["mean_r2"] for r in valid]),
                "win_n80_male688": summarize_quantiles([r["male_688"]["full"]["n_haps_80pct"] for r in valid]),
                "win_he_male688": summarize_quantiles([r["male_688"]["full"]["haplotype_diversity_he"] for r in valid]),
                "win_f4_fem688": summarize_quantiles([r["female_688"]["full"]["f_4gam"] for r in valid]),
                "win_dprime_fem688": summarize_quantiles([r["female_688"]["full"]["mean_dprime"] for r in valid]),
                "win_f4_all2110": summarize_quantiles([r["all_2110"]["full"]["f_4gam"] for r in valid]),
                "win_f4_male_eur": summarize_quantiles([r["male_688"]["eur"]["f_4gam"] if r["male_688"]["eur"] else None for r in valid]),
                "win_cm_per_mb": summarize_quantiles([r["cm_per_mb"] for r in valid]),
                "win_eff_cm_per_mb": summarize_quantiles([(2.0 / 3.0) * r["cm_per_mb"] if r["cm_per_mb"] is not None else None for r in valid]),
            }
        # chrx_branched
        return {
            "n": len(records),
            "win_f4_male688": summarize_quantiles([r["win_male_688"]["full"]["f_4gam"] if r["win_male_688"] else None for r in records]),
            "win_dprime_male688": summarize_quantiles([r["win_male_688"]["full"]["mean_dprime"] if r["win_male_688"] else None for r in records]),
            "win_r2_male688": summarize_quantiles([r["win_male_688"]["full"]["mean_r2"] if r["win_male_688"] else None for r in records]),
            "win_n80_male688": summarize_quantiles([r["win_male_688"]["full"]["n_haps_80pct"] if r["win_male_688"] else None for r in records]),
            "win_he_male688": summarize_quantiles([r["win_male_688"]["full"]["haplotype_diversity_he"] if r["win_male_688"] else None for r in records]),
            "win_f4_male_eur": summarize_quantiles([r["win_male_688"]["eur"]["f_4gam"] if r["win_male_688"] and r["win_male_688"]["eur"] else None for r in records]),
            "win_cm_per_mb": summarize_quantiles([r["win_cm_per_mb"] for r in records]),
            "win_eff_cm_per_mb": summarize_quantiles([(2.0 / 3.0) * r["win_cm_per_mb"] if r["win_cm_per_mb"] is not None else None for r in records]),
            "br_int_f4_male688": summarize_quantiles([r["living_male_688"]["br_int_metrics"]["full"]["f_4gam"] if r["living_male_688"]["br_int_metrics"] else None for r in records]),
            "br_int_dprime_male688": summarize_quantiles([r["living_male_688"]["br_int_metrics"]["full"]["mean_dprime"] if r["living_male_688"]["br_int_metrics"] else None for r in records]),
            "br_full_f4_male688": summarize_quantiles([r["living_male_688"]["br_full_metrics"]["full"]["f_4gam"] if r["living_male_688"]["br_full_metrics"] else None for r in records]),
            "br_full_dprime_male688": summarize_quantiles([r["living_male_688"]["br_full_metrics"]["full"]["mean_dprime"] if r["living_male_688"]["br_full_metrics"] else None for r in records]),
            "recomb_frac_int_male688": summarize_quantiles([r["living_male_688"]["recomb_frac_int"] for r in records]),
            "recomb_frac_full_male688": summarize_quantiles([r["living_male_688"]["recomb_frac_full"] for r in records]),
            "recomb_frac_int_all2110": summarize_quantiles([r["living_all_2110"]["recomb_frac_int"] for r in records]),
            "recomb_frac_full_all2110": summarize_quantiles([r["living_all_2110"]["recomb_frac_full"] for r in records]),
            "ab_frac_male688": summarize_quantiles([r["living_male_688"]["ab_frac"] for r in records]),
            "ab_frac_all2110": summarize_quantiles([r["living_all_2110"]["ab_frac"] for r in records]),
            "ab_frac_ancient_males": summarize_quantiles([r["ak_all_males"]["ab_frac"] for r in records]),
            "core_der_frac": summarize_quantiles([r["core_der_frac"] for r in records]),
            "split_topologies_all2110": dict(Counter(r["living_all_2110"]["polarity"]["split_topology"] for r in records)),
            "split_topologies_male688": dict(Counter(r["living_male_688"]["polarity"]["split_topology"] for r in records)),
        }

    cold_14 = [r for r in auto_loci_ordered if r["coldspot"]]
    noncold_57 = [r for r in auto_loci_ordered if not r["coldspot"]]
    tiera_30 = [r for r in auto_loci_ordered if r["in_tier_a30"]]
    chrx_br = chrx_res["chrx_branched_loci"]

    regime_summaries = {
        "stage_d_all_71": _extract_group_stats(auto_loci_ordered, "auto_stage_d"),
        "stage_d_coldspots_14": _extract_group_stats(cold_14, "auto_stage_d"),
        "stage_d_noncoldspots_57": _extract_group_stats(noncold_57, "auto_stage_d"),
        "tier_a_30": _extract_group_stats(tiera_30, "auto_stage_d"),
        "chrx_branched": _extract_group_stats(chrx_br, "chrx_branched"),
        "chrx_matched_71": _extract_group_stats(list(chrx_res["chrx_matched_71"].values()), "chrx_matched"),
        "chrx_span_uniform_71": _extract_group_stats(list(chrx_res["chrx_span_uniform_71"].values()), "chrx_matched"),
        "auto_bg_71": _extract_group_stats(list(auto_bg.values()), "auto_bg"),
    }

    # Empirical placement of each Stage D locus relative to unbiased chrX_span_uniform_71, chrX_branched, auto_bg_71
    x_win_f4_p25 = regime_summaries["chrx_span_uniform_71"]["win_f4_male688"].get("p25")
    x_win_f4_med = regime_summaries["chrx_span_uniform_71"]["win_f4_male688"].get("median")
    x_win_f4_p75 = regime_summaries["chrx_span_uniform_71"]["win_f4_male688"].get("p75")
    xb_f4_p25 = regime_summaries["chrx_branched"]["win_f4_male688"].get("p25")
    xb_f4_med = regime_summaries["chrx_branched"]["win_f4_male688"].get("median")
    xb_f4_p75 = regime_summaries["chrx_branched"]["win_f4_male688"].get("p75")
    abg_win_f4_med = regime_summaries["auto_bg_71"]["win_f4_688"].get("median")

    placement_counts: Counter[str] = Counter()
    placement_vs_chrx_br: Counter[str] = Counter()
    for r in auto_loci_ordered:
        wm = r["win_metrics"]["matched_n"] if r["win_metrics"] else None
        wf4 = wm["f_4gam"] if wm else None
        bi_f4 = r["br_int_metrics"]["matched_n"]["f_4gam"] if r["br_int_metrics"] else None
        rf_i = r["recomb_frac_int"]
        abf = r["ab_frac"]

        # Empirical band on unascertained physical window f_4gam (N=688) vs unbiased uniform non-PAR chrX
        if wf4 is None:
            win_band = "underpowered_window"
        elif wf4 == 0.0:
            win_band = "clonal_zero_4gam"
        elif x_win_f4_p25 is not None and wf4 <= x_win_f4_p25:
            win_band = "below_chrx_uni_p25"
        elif x_win_f4_med is not None and wf4 <= x_win_f4_med:
            win_band = "chrx_uni_p25_to_median"
        elif abg_win_f4_med is not None and wf4 <= abg_win_f4_med:
            win_band = "chrx_uni_median_to_autobg_median"
        else:
            win_band = "above_autobg_median"

        if wf4 is None:
            br_band = "underpowered_window"
        elif xb_f4_p25 is not None and wf4 <= xb_f4_p25:
            br_band = "below_chrx_br_p25"
        elif xb_f4_med is not None and wf4 <= xb_f4_med:
            br_band = "chrx_br_p25_to_median"
        elif xb_f4_p75 is not None and wf4 <= xb_f4_p75:
            br_band = "chrx_br_median_to_p75"
        else:
            br_band = "above_chrx_br_p75"

        strict_int_clonal = bool(
            (bi_f4 is not None and bi_f4 <= 0.05)
            and (rf_i is None or rf_i <= 0.02)
            and (abf is None or abf == 0.0)
        )
        r["empirical_placement"] = {
            "win_band": win_band,
            "vs_chrx_branched_band": br_band,
            "strict_branch_interior_clonal": strict_int_clonal,
        }
        placement_counts[win_band] += 1
        placement_vs_chrx_br[br_band] += 1

    # 6. Write compact TSVs + compressed detail archive + main JSON ledger
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.archive_dir.mkdir(parents=True, exist_ok=True)

    def _fmt(v: Any) -> Any:
        return "" if v is None else v

    # Table 1: mini_x_autosomal_loci.tsv (all 71 Stage D loci)
    auto_tsv = args.out_dir / "mini_x_autosomal_loci.tsv"
    auto_cols = [
        "locus_id", "chrom", "start_bp", "end_bp", "span_bp", "coldspot", "in_tier_a30", "primary_def_id",
        "n_win_poly", "win_cm_span", "win_cm_per_mb",
        "win_f4_688", "win_dprime_688", "win_r2_688", "win_n80_688", "win_he_688", "win_f4_eur",
        "n_br_int", "n_br_full", "br_int_cm_span", "br_int_cm_per_mb", "br_full_cm_span", "br_full_cm_per_mb",
        "br_int_f4_688", "br_int_dprime_688", "br_full_f4_688", "br_full_dprime_688",
        "recomb_frac_int", "recomb_frac_full", "orig_a_copies", "orig_b_copies", "orig_ab_copies", "ab_frac",
        "win_band", "strict_branch_interior_clonal",
    ]
    with auto_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(auto_cols)
        for r in auto_loci_ordered:
            wm = r["win_metrics"]["matched_n"] if r["win_metrics"] else {}
            we = (r["win_metrics"]["eur"] or {}) if r["win_metrics"] else {}
            bi = r["br_int_metrics"]["matched_n"] if r["br_int_metrics"] else {}
            bf = r["br_full_metrics"]["matched_n"] if r["br_full_metrics"] else {}
            w.writerow([
                r["locus_id"], r["chrom"], r["start_bp"], r["end_bp"], r["span_bp"],
                int(r["coldspot"]), int(r["in_tier_a30"]), r["primary_def_id"],
                r["n_win_poly"], _fmt(r["win_cm_span"]), _fmt(r["win_cm_per_mb"]),
                _fmt(wm.get("f_4gam")), _fmt(wm.get("mean_dprime")), _fmt(wm.get("mean_r2")),
                _fmt(wm.get("n_haps_80pct")), _fmt(wm.get("haplotype_diversity_he")), _fmt(we.get("f_4gam")),
                r["n_br_int"], r["n_br_full"], _fmt(r["br_int_cm_span"]), _fmt(r["br_int_cm_per_mb"]),
                _fmt(r["br_full_cm_span"]), _fmt(r["br_full_cm_per_mb"]),
                _fmt(bi.get("f_4gam")), _fmt(bi.get("mean_dprime")), _fmt(bf.get("f_4gam")), _fmt(bf.get("mean_dprime")),
                _fmt(r["recomb_frac_int"]), _fmt(r["recomb_frac_full"]),
                _fmt(r["orig_a_copies"]), _fmt(r["orig_b_copies"]), _fmt(r["orig_ab_copies"]), _fmt(r["ab_frac"]),
                r["empirical_placement"]["win_band"], int(r["empirical_placement"]["strict_branch_interior_clonal"]),
            ])

    # Table 2: mini_x_chrx_branches.tsv (all replicated real chrX branched families)
    chrx_tsv = args.out_dir / "mini_x_chrx_branches.tsv"
    chrx_cols = [
        "locus_id", "start_bp", "end_bp", "span_bp", "span_cm", "near_centromere",
        "n_def_core", "n_def_a", "n_def_b", "n_dens_passed", "r2_holm_p",
        "ak_a_only", "ak_b_only", "ak_ab", "ak_ab_frac", "core_der_frac",
        "n_win_poly", "win_cm_per_mb", "win_f4_m688", "win_dprime_m688", "win_n80_m688",
        "n_br_int", "n_br_full", "br_int_f4_m688", "br_int_dprime_m688", "br_full_f4_m688", "br_full_dprime_m688",
        "recomb_frac_int_m688", "recomb_frac_full_m688", "recomb_frac_int_a2110", "recomb_frac_full_a2110",
        "living_a_m688", "living_b_m688", "living_ab_m688", "ab_frac_m688", "ab_frac_a2110",
        "split_topology_m688", "split_topology_a2110", "n_priv_a_a2110", "n_priv_b_a2110",
    ]
    with chrx_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(chrx_cols)
        for r in chrx_br:
            wm = r["win_male_688"]["full"] if r["win_male_688"] else {}
            lm = r["living_male_688"]
            la = r["living_all_2110"]
            bi = lm["br_int_metrics"]["full"] if lm["br_int_metrics"] else {}
            bf = lm["br_full_metrics"]["full"] if lm["br_full_metrics"] else {}
            w.writerow([
                r["locus_id"], r["start_bp"], r["end_bp"], r["span_bp"], r["span_cm"], int(r["near_centromere"]),
                r["n_def_core"], r["n_def_a"], r["n_def_b"], r["n_dens_passed"], r["eval_r2"]["holm_p_r2"],
                r["ak_all_males"]["a_only"], r["ak_all_males"]["b_only"], r["ak_all_males"]["ab"], r["ak_all_males"]["ab_frac"],
                _fmt(r["core_der_frac"]),
                r["n_win_poly"], _fmt(r["win_cm_per_mb"]), _fmt(wm.get("f_4gam")), _fmt(wm.get("mean_dprime")), _fmt(wm.get("n_haps_80pct")),
                lm["n_br_int"], lm["n_br_full"], _fmt(bi.get("f_4gam")), _fmt(bi.get("mean_dprime")),
                _fmt(bf.get("f_4gam")), _fmt(bf.get("mean_dprime")),
                _fmt(lm["recomb_frac_int"]), _fmt(lm["recomb_frac_full"]), _fmt(la["recomb_frac_int"]), _fmt(la["recomb_frac_full"]),
                lm["orig_a"], lm["orig_b"], lm["orig_ab"], _fmt(lm["ab_frac"]), _fmt(la["ab_frac"]),
                lm["polarity"]["split_topology"], la["polarity"]["split_topology"],
                la["polarity"]["n_priv_der_a"], la["polarity"]["n_priv_der_b"],
            ])

    # Table 3: mini_x_matched_windows.tsv (1:1 paired Stage D vs chrX_matched_71 vs auto_bg_71)
    mw_tsv = args.out_dir / "mini_x_matched_windows.tsv"
    mw_cols = [
        "locus_id", "chrom", "coldspot", "n_win_poly", "auto_span_bp", "auto_cm_per_mb",
        "auto_f4_688", "auto_dprime_688", "auto_n80_688",
        "chrx_start_bp", "chrx_end_bp", "chrx_cm_per_mb",
        "chrx_f4_m688", "chrx_dprime_m688", "chrx_n80_m688",
        "chrx_f4_f688", "chrx_dprime_f688", "chrx_f4_m652", "chrx_f4_f652", "chrx_f4_a2110",
        "bg_start_bp", "bg_end_bp", "bg_cm_per_mb", "bg_f4_688", "bg_dprime_688", "bg_n80_688",
    ]
    with mw_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(mw_cols)
        for r in auto_loci_ordered:
            lid = r["locus_id"]
            wm = r["win_metrics"]["matched_n"] if r["win_metrics"] else {}
            xm = chrx_res["chrx_matched_71"].get(lid) or {}
            bm = auto_bg.get(lid) or {}
            x_m688 = (xm.get("male_688") or {}).get("full", {})
            x_f688 = (xm.get("female_688") or {}).get("full", {})
            x_a2110 = (xm.get("all_2110") or {}).get("full", {})
            b_m688 = (bm.get("metrics") or {}).get("matched_n", {})
            w.writerow([
                lid, r["chrom"], int(r["coldspot"]), r["n_win_poly"], r["win_span_bp"], _fmt(r["win_cm_per_mb"]),
                _fmt(wm.get("f_4gam")), _fmt(wm.get("mean_dprime")), _fmt(wm.get("n_haps_80pct")),
                _fmt(xm.get("start_bp")), _fmt(xm.get("end_bp")), _fmt(xm.get("cm_per_mb")),
                _fmt(x_m688.get("f_4gam")), _fmt(x_m688.get("mean_dprime")), _fmt(x_m688.get("n_haps_80pct")),
                _fmt(x_f688.get("f_4gam")), _fmt(x_f688.get("mean_dprime")),
                _fmt((xm.get("male_652_1per") or {}).get("f_4gam")),
                _fmt((xm.get("female_652_1per") or {}).get("f_4gam")),
                _fmt(x_a2110.get("f_4gam")),
                _fmt(bm.get("start_bp")), _fmt(bm.get("end_bp")), _fmt(bm.get("cm_per_mb")),
                _fmt(b_m688.get("f_4gam")), _fmt(b_m688.get("mean_dprime")), _fmt(b_m688.get("n_haps_80pct")),
            ])

    # Compressed archive outside Git
    detail_gz = args.archive_dir / "mini_x_calibration_detail.json.gz"
    detail_payload = {
        "autosomal_loci_71": auto_loci,
        "auto_bg_71": auto_bg,
        "chrx_matched_71": chrx_res["chrx_matched_71"],
        "chrx_span_uniform_71": chrx_res["chrx_span_uniform_71"],
        "chrx_branched": chrx_br,
    }
    with detail_gz.open("wb") as raw_f, gzip.GzipFile(filename="mini_x_calibration_detail.json", mode="wb", fileobj=raw_f, mtime=0) as gz:
        gz.write(canonical(detail_payload))

    out_doc = {
        "audit": "mini_x_calibration",
        "design_sha256": DESIGN_PIN,
        "reserve_spent": 0,
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "h5py": h5py.__version__,
            "toolkit_versions": toolkit_versions(),
            "workers": workers,
            "elapsed_seconds": round(time.monotonic() - started, 2),
        },
        "input_pins": {
            "myf_ledger": MYF_LEDGER_PIN,
            "partition": PARTITION_PIN,
            "native_map": NATIVE_MAP_PIN,
            "intake_checksums": INTAKE_PIN,
            "akbari_people": AKBARI_PEOPLE_PIN,
            "chrx_h5": CHRX_H5_PIN,
            "epo_tar_bz2": EPO_TAR_PIN,
            "markers_snp": MARKERS_SNP_PIN,
            "phase3_manifest": phase3.MANIFEST,
        },
        "cohorts": {
            "n_stage_d_loci": len(auto_loci_ordered),
            "n_coldspots": len(cold_14),
            "n_noncoldspots": len(noncold_57),
            "n_tier_a_30": len(tiera_30),
            "clean_1000g_males": 688,
            "clean_1000g_females": 711,
            "akbari_test_males": {
                "total": len(male_ids),
                "role0": int(len(ak_males["r0_ix"])),
                "role1": int(len(ak_males["r1_ix"])),
                "role2": int(len(ak_males["r2_ix"])),
                "partial_total": int(len(ak_males["all_partial_ix"])),
                "partial_role0": int(len(ak_males["r0_partial_ix"])),
                "partial_role1": int(len(ak_males["r1_partial_ix"])),
                "partial_role2": int(len(ak_males["r2_partial_ix"])),
            },
        },
        "serial_determinism": serial_det,
        "m1_phasing_calibration": chrx_res["m1_phasing_calibration"],
        "m3_chrx_discovery": chrx_res["m3_discovery"],
        "m4_regime_summaries": regime_summaries,
        "m4_stage_d_placement_counts": dict(placement_counts),
        "m4_stage_d_placement_vs_chrx_branched": dict(placement_vs_chrx_br),
        "m4_stage_d_strict_interior_clonal_count": sum(1 for r in auto_loci_ordered if r["empirical_placement"]["strict_branch_interior_clonal"]),
        "m4_stage_d_strict_interior_clonal_loci": [r["locus_id"] for r in auto_loci_ordered if r["empirical_placement"]["strict_branch_interior_clonal"]],
        "archive": {
            "autosomal_loci_tsv": {"rows": len(auto_loci_ordered), "bytes": auto_tsv.stat().st_size, "sha256": file_sha256(auto_tsv)},
            "chrx_branches_tsv": {"rows": len(chrx_br), "bytes": chrx_tsv.stat().st_size, "sha256": file_sha256(chrx_tsv)},
            "matched_windows_tsv": {"rows": len(auto_loci_ordered), "bytes": mw_tsv.stat().st_size, "sha256": file_sha256(mw_tsv)},
            "detail_json_gz": {"bytes": detail_gz.stat().st_size, "sha256": file_sha256(detail_gz)},
        },
    }
    out_json = args.out_dir / "mini_x_calibration.json"
    out_json.write_text(json.dumps(out_doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        f"DONE mini_x_calibration in {out_doc['runtime']['elapsed_seconds']}s: "
        f"71 Stage D loci, {chrx_res['m3_discovery']['n_replicated']}/{chrx_res['m3_discovery']['n_nominated']} chrX branched "
        f"(null_max={chrx_res['m3_discovery']['null_max_replicated']}), "
        f"det=chr21+chr22+chrX, reserve_spent=0"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--markers-snp", type=Path, required=True)
    ap.add_argument("--myf-ledger", type=Path, required=True)
    ap.add_argument("--dens-markers", type=Path, required=True)
    ap.add_argument("--phase-root", type=Path, required=True)
    ap.add_argument("--phase-manifest", type=Path, required=True)
    ap.add_argument("--chrx-h5", type=Path, required=True)
    ap.add_argument("--epo-tar-bz2", type=Path, required=True)
    ap.add_argument("--epo-chrx-cache", type=Path, default=None)
    ap.add_argument("--partition", type=Path, required=True)
    ap.add_argument("--native-map", type=Path, required=True)
    ap.add_argument("--source", type=Path, required=True)
    ap.add_argument("--akbari-release-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--archive-dir", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    run(args)


if __name__ == "__main__":
    main()
