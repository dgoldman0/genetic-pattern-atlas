"""Track 3 audit: Cis-hitchhiking, selective sweeps, and conserved divergent haplotypes.

Implements Modules S1-S4 specified in `audits/SWEEPS_DESIGN.md` read-only on the frozen
`atlas-catalog` store with strict connected-component split isolation (`cat_cc`, `held_cc`,
`fit_cc`), local 1240K transversion-density and recombination-rate controls, and
byte-identical deterministic aggregation across worker counts.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
import math
import multiprocessing
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

from pattern_atlas import __version__, canonical_json
from pattern_atlas.adapters.discovery import (
    load_panel_marker_axes,
    read_intervals,
    related_components,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, COLLECTION
from pattern_atlas.models.baselines import fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.hypergraph import posterior_to_llr
from pattern_atlas.models.markers import in_masked_region
from pattern_atlas.models.recognition import (
    RareCluster,
    chain_target_posterior,
    fit_chain_model,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
    two_copy_carrier_posterior,
    two_copy_posterior,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import MIN_OBS_WINDOW, single_draws
from pattern_atlas.models.sweeps import (
    block_sign_flip_test,
    dosage_phase_pinning_stats,
    find_disjoint_subblocks,
    fit_additive_snp_time_model,
    fit_cis_block_marginals,
    fit_pair_loglinear,
    heldout_pair_score_test,
    k2_exclusivity_stats,
    ols_confound_residualize,
    partial_ols_slope,
    residualize_vector,
    score_additive_snp_time_model,
    score_pair_loglinear,
    stratified_enrichment_test,
)
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns

DESIGN_FILE = Path(__file__).with_name("SWEEPS_DESIGN.md")
DESIGN_SHA256 = "09d1da3f23b4f2cfee29631b15730708a3f10e1218816197ce40c1cf834d5005"

# GRCh37 centromere & heterochromatin gap intervals (matching Study 73 exactly)
GRCH37_CENTROMERE_GAPS: dict[int, tuple[int, int]] = {
    1: (121_300_000, 144_650_000),
    2: (92_150_000, 95_450_000),
    3: (90_400_000, 93_550_000),
    4: (49_050_000, 52_750_000),
    5: (46_250_000, 49_600_000),
    6: (58_750_000, 62_000_000),
    7: (57_800_000, 61_900_000),
    8: (43_750_000, 46_950_000),
    9: (39_100_000, 71_050_000),
    10: (39_100_000, 42_500_000),
    11: (51_500_000, 54_900_000),
    12: (34_800_000, 37_900_000),
    13: (0, 19_250_000),
    14: (0, 20_250_000),
    15: (0, 22_800_000),
    16: (35_200_000, 46_550_000),
    17: (22_150_000, 25_400_000),
    18: (15_200_000, 18_600_000),
    19: (24_450_000, 27_850_000),
    20: (26_300_000, 29_550_000),
    21: (0, 14_650_000),
    22: (0, 16_900_000),
}
CENTROMERE_BUFFER_BP = 3_000_000
BIN_SIZE_BP = 500_000
LOCUS_PAD_BP = 100_000
LOCUS_PAD_SENS_BP = 150_000

# Pre-registered external published GRCh37 locus catalog (exact Ensembl GRCh37 gene intervals).
# Tuple: (name, tier, category, chrom, start_bp, end_bp)
BENCHMARK_LOCI: tuple[tuple[str, str, str, int, int, int], ...] = (
    # --- Tier A: Canonical sweeps (32) ---
    ("LCT/MCM6", "tier_a", "sweep", 2, 136_545_410, 136_633_996),
    ("SLC24A5", "tier_a", "sweep", 15, 48_413_169, 48_434_869),
    ("SLC45A2", "tier_a", "sweep", 5, 33_944_721, 33_984_835),
    ("HERC2/OCA2", "tier_a", "sweep", 15, 28_000_021, 28_567_298),
    ("FADS1/2", "tier_a", "sweep", 11, 61_560_452, 61_634_826),
    ("5q31/SLC22A4/IRF1", "tier_a", "sweep", 5, 131_630_136, 131_826_490),
    ("TLR1/6/10", "tier_a", "sweep", 4, 38_773_860, 38_858_438),
    ("TYR", "tier_a", "sweep", 11, 88_910_620, 89_028_927),
    ("KITLG", "tier_a", "sweep", 12, 88_886_570, 88_974_628),
    ("IRF4", "tier_a", "sweep", 6, 391_739, 411_447),
    ("ASIP", "tier_a", "sweep", 20, 32_782_375, 32_857_150),
    ("TYRP1", "tier_a", "sweep", 9, 12_685_439, 12_710_290),
    ("SH2B3/ALDH2", "tier_a", "sweep", 12, 111_843_752, 112_247_782),
    ("CYP3A4/5", "tier_a", "sweep", 7, 99_245_817, 99_381_888),
    ("ERAP1/2", "tier_a", "sweep", 5, 96_096_521, 96_255_420),
    ("FUT2", "tier_a", "sweep", 19, 49_199_228, 49_209_207),
    ("ABO", "tier_a", "sweep", 9, 136_125_788, 136_150_617),
    ("TRPM8", "tier_a", "sweep", 2, 234_826_043, 234_928_166),
    ("SLC2A9", "tier_a", "sweep", 4, 9_772_777, 10_056_560),
    ("EDAR", "tier_a", "sweep", 2, 109_510_927, 109_605_828),
    ("ADH1B", "tier_a", "sweep", 4, 100_226_121, 100_242_558),
    ("ABCC11", "tier_a", "sweep", 16, 48_200_821, 48_281_479),
    ("EGLN1", "tier_a", "sweep", 1, 231_499_497, 231_560_790),
    ("DARC/ACKR1", "tier_a", "sweep", 1, 159_173_097, 159_176_290),
    ("HBB", "tier_a", "sweep", 11, 5_246_694, 5_250_625),
    ("FREM3/GYPA", "tier_a", "sweep", 4, 144_498_455, 145_061_904),
    ("APOL1", "tier_a", "sweep", 22, 36_649_056, 36_663_576),
    ("LARGE1", "tier_a", "sweep", 22, 33_558_212, 34_318_829),
    ("MFSD12", "tier_a", "sweep", 19, 3_538_259, 3_574_288),
    ("DDB1", "tier_a", "sweep", 11, 61_066_923, 61_110_068),
    ("CPT1A", "tier_a", "sweep", 11, 68_522_088, 68_611_878),
    ("CREBRF", "tier_a", "sweep", 5, 172_483_355, 172_566_291),
    # --- Tier A: Adaptive archaic introgression (15) ---
    ("EPAS1/TMEM247", "tier_a", "archaic", 2, 46_520_806, 46_711_564),
    ("MUC19/LRRK2", "tier_a", "archaic", 12, 40_590_546, 40_964_632),
    ("BNC2", "tier_a", "archaic", 9, 16_409_501, 16_870_841),
    ("OAS1/3", "tier_a", "archaic", 12, 113_344_582, 113_411_054),
    ("HYAL2", "tier_a", "archaic", 3, 50_355_221, 50_360_337),
    ("POU2F3", "tier_a", "archaic", 11, 120_107_349, 120_190_653),
    ("TBX15/WARS2", "tier_a", "archaic", 1, 119_425_669, 119_683_294),
    ("STAT2", "tier_a", "archaic", 12, 56_735_381, 56_753_939),
    ("TNFAIP3", "tier_a", "archaic", 6, 138_188_351, 138_204_449),
    ("SLC30A9", "tier_a", "archaic", 4, 41_992_489, 42_092_474),
    ("IFIH1", "tier_a", "archaic", 2, 163_123_589, 163_175_213),
    ("CCR5/LZTFL1", "tier_a", "archaic", 3, 45_864_808, 46_417_697),
    ("MC1R", "tier_a", "archaic", 16, 89_978_527, 89_987_385),
    ("SIPA1L2", "tier_a", "archaic", 1, 232_533_711, 232_697_304),
    ("PNPLA3", "tier_a", "archaic", 22, 44_319_619, 44_360_368),
    # --- Tier A: Deep balancing / structural / immune (3) ---
    ("GPHN", "tier_a", "balancing", 14, 66_974_125, 67_648_520),
    ("MAPT/17q21.31", "tier_a", "balancing", 17, 43_971_748, 44_105_700),
    ("SIGLEC12/6", "tier_a", "balancing", 19, 51_994_611, 52_035_110),
    # --- Tier A-scoped disease/trait comparators (8, excluded from Tier B) ---
    ("PTPN22", "tier_a_ext", "scoped_comp", 1, 114_356_433, 114_414_381),
    ("NOD2", "tier_a_ext", "scoped_comp", 16, 50_727_514, 50_766_988),
    ("IL23R", "tier_a_ext", "scoped_comp", 1, 67_632_083, 67_725_662),
    ("CTLA4", "tier_a_ext", "scoped_comp", 2, 204_732_509, 204_738_683),
    ("TYK2", "tier_a_ext", "scoped_comp", 19, 10_461_209, 10_491_352),
    ("APOE", "tier_a_ext", "scoped_comp", 19, 45_409_011, 45_412_650),
    ("GDF5", "tier_a_ext", "scoped_comp", 20, 34_021_145, 34_042_568),
    ("TSHR", "tier_a_ext", "scoped_comp", 14, 81_421_333, 81_612_646),
    # --- Tier B: Strictly UNINSPECTED published selection loci (28) ---
    ("DHCR7/NADSYN1", "tier_b", "uninspected", 11, 71_139_239, 71_235_153),
    ("TRPV6", "tier_b", "uninspected", 7, 142_568_956, 142_583_507),
    ("PPARA", "tier_b", "uninspected", 22, 46_546_424, 46_639_653),
    ("HMOX2", "tier_b", "uninspected", 16, 4_524_691, 4_560_348),
    ("NAT2", "tier_b", "uninspected", 8, 18_248_755, 18_258_728),
    ("GC", "tier_b", "uninspected", 4, 72_607_410, 72_669_758),
    ("TLR5", "tier_b", "uninspected", 1, 223_282_748, 223_316_624),
    ("APOBEC3B", "tier_b", "uninspected", 22, 39_378_352, 39_388_809),
    ("CIITA/CLEC16A", "tier_b", "uninspected", 16, 10_971_055, 11_276_046),
    ("G6PC2", "tier_b", "uninspected", 2, 169_757_750, 169_766_505),
    ("PCSK9", "tier_b", "uninspected", 1, 55_505_221, 55_530_525),
    ("TPCN2", "tier_b", "uninspected", 11, 68_816_365, 68_858_072),
    ("CASP12", "tier_b", "uninspected", 11, 104_756_445, 104_769_397),
    ("SPINK5", "tier_b", "uninspected", 5, 147_405_246, 147_516_852),
    ("PCDH15", "tier_b", "uninspected", 10, 55_562_531, 57_387_702),
    ("SYT1", "tier_b", "uninspected", 12, 79_257_773, 79_845_788),
    ("GCH1", "tier_b", "uninspected", 14, 55_308_726, 55_369_570),
    ("DTNBP1", "tier_b", "uninspected", 6, 15_523_032, 15_663_289),
    ("TCF7L2", "tier_b", "uninspected", 10, 114_710_009, 114_927_437),
    ("FTO", "tier_b", "uninspected", 16, 53_737_875, 54_155_853),
    ("APOA5", "tier_b", "uninspected", 11, 116_660_083, 116_663_136),
    ("EDARADD", "tier_b", "uninspected", 1, 236_511_562, 236_648_214),
    ("CYP2R1", "tier_b", "uninspected", 11, 14_899_553, 14_913_798),
    ("LPP", "tier_b", "uninspected", 3, 187_871_072, 188_608_460),
    ("CTSH", "tier_b", "uninspected", 15, 79_213_400, 79_241_916),
    ("PRDM9", "tier_b", "uninspected", 5, 23_507_264, 23_528_706),
    ("KCNQ1", "tier_b", "uninspected", 11, 2_465_914, 2_870_339),
    ("BMP3", "tier_b", "uninspected", 4, 81_952_119, 81_978_685),
    ("HERC1", "tier_b", "uninspected", 15, 63_900_817, 64_126_141),
    ("SLC22A1", "tier_b", "uninspected", 6, 160_542_821, 160_579_750),
)


def _is_pericentromeric(chrom: int, start_bp: int, end_bp: int) -> int:
    lo, hi = GRCH37_CENTROMERE_GAPS[chrom]
    return int(start_bp <= hi + CENTROMERE_BUFFER_BP and end_bp >= max(0, lo - CENTROMERE_BUFFER_BP))


def _bh_fdr(pvals: list[float]) -> list[float]:
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: (1.0 if not math.isfinite(pvals[i]) else pvals[i], i))
    q = [1.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        p = pvals[idx]
        val = 1.0 if not math.isfinite(p) else min(prev, p * m / rank)
        prev = val
        q[idx] = val
    return q


def _overlap_loci(chrom: int, start_bp: int, end_bp: int, pad: int = LOCUS_PAD_BP) -> list[str]:
    hits = []
    for name, _, _, ch, s, e in BENCHMARK_LOCI:
        if ch == chrom and end_bp >= s - pad and start_bp <= e + pad:
            hits.append(name)
    return hits


def _interval_map_metrics(
    bp_arr: np.ndarray,
    cm_arr: np.ndarray,
    start_bp: int,
    end_bp: int,
    *,
    min_window_bp: int = 100_000,
) -> tuple[float, float, int]:
    """Compute local 1240K transversion density (SNPs/100kb) and local cM/Mb around [start_bp, end_bp]."""
    mid = (start_bp + end_bp) // 2
    ws = min(start_bp, mid - min_window_bp // 2)
    we = max(end_bp, mid + min_window_bp // 2)
    i0 = int(np.searchsorted(bp_arr, ws, side="left"))
    i1 = int(np.searchsorted(bp_arr, we, side="right"))
    n_tv = max(0, i1 - i0)
    tv_per_100kb = float(n_tv / max((we - ws) / 100_000.0, 0.1))

    # Recombination rate over a >= 1 Mb flank centered on midpoint for stable cM/Mb estimation
    rs = min(start_bp, mid - 500_000)
    re_ = max(end_bp, mid + 500_000)
    j0 = int(np.searchsorted(bp_arr, rs, side="left"))
    j1 = int(np.searchsorted(bp_arr, re_, side="right"))
    if j1 - j0 >= 2:
        dbp = max(1, int(bp_arr[j1 - 1] - bp_arr[j0]))
        dcm = max(0.0, float(cm_arr[j1 - 1] - cm_arr[j0]))
        cm_per_mb = float(dcm / (dbp / 1_000_000.0))
    else:
        cm_per_mb = 1.0
    return tv_per_100kb, max(cm_per_mb, 1e-3), n_tv


def _vectorized_best_snp_cat(
    draws_cat: np.ndarray,
    time_cat: np.ndarray,
    cov_cat: np.ndarray,
) -> tuple[int, float]:
    """Fast vectorized nomination of constituent SNP with largest `|t_cat|` controlling for `cov_cat`."""
    n, m = draws_cat.shape
    obs = draws_cat >= 0
    best_j = 0
    best_abs_t = -1.0
    best_t = 0.0
    # Use exact per-SNP Frisch-Waugh when M <= 25 (rare clusters); fast pre-projected screen when M > 25
    if m <= 25:
        for j in range(m):
            ok = obs[:, j]
            if int(ok.sum()) < 40:
                continue
            y = draws_cat[ok, j].astype(np.float64)
            if y.std() <= 1e-8:
                continue
            st = partial_ols_slope(y, time_cat[ok], cov_cat[ok])
            if abs(float(st["t"])) > best_abs_t:
                best_abs_t = abs(float(st["t"]))
                best_t = float(st["t"])
                best_j = j
        return best_j, best_t

    # Fast vectorized screen on mean-imputed residualized draws to shortlist top 8 SNPs, then exact FWL
    z = np.column_stack([np.ones(n, dtype=np.float64), cov_cat])
    q, _ = np.linalg.qr(z, mode="reduced")
    tr = time_cat - q @ (q.T @ time_cat)
    cnts = obs.sum(axis=0).astype(np.float64)
    ones = (draws_cat == 1).sum(axis=0).astype(np.float64)
    means = np.where(cnts > 0, ones / np.maximum(cnts, 1.0), 0.0)
    x_mat = np.where(obs, draws_cat.astype(np.float64) - means[None, :], 0.0)
    x_res = x_mat - q @ (q.T @ x_mat)
    num = x_res.T @ tr
    denom = np.sqrt(np.maximum((x_res * x_res).sum(axis=0) * float(np.dot(tr, tr)), 1e-18))
    approx_r = np.where(cnts >= 40, np.abs(num / denom), -1.0)
    top_k = np.argsort(approx_r)[::-1][:8]
    for j_val in top_k.tolist():
        ok = obs[:, j_val]
        if int(ok.sum()) < 40:
            continue
        y = draws_cat[ok, j_val].astype(np.float64)
        if y.std() <= 1e-8:
            continue
        st = partial_ols_slope(y, time_cat[ok], cov_cat[ok])
        if abs(float(st["t"])) > best_abs_t:
            best_abs_t = abs(float(st["t"]))
            best_t = float(st["t"])
            best_j = int(j_val)
    return best_j, best_t


def _inject_noise_and_mask(
    draws: np.ndarray,
    held_mask: np.ndarray,
    *,
    err_rate: float,
    mask_frac: float,
    seed_token: str,
) -> np.ndarray:
    """Apply deterministic symmetric error flip (all rows) or held-out masking without mutating input."""
    out = draws.copy()
    rng = np.random.default_rng(deterministic_seed(seed_token))
    if err_rate > 0.0:
        obs = out >= 0
        flips = obs & (rng.random(out.shape) < err_rate)
        out[flips] = 1 - out[flips]
    if mask_frac > 0.0:
        hm = np.asarray(held_mask, dtype=bool)
        sub = out[hm]
        obs = sub >= 0
        drop = obs & (rng.random(sub.shape) < mask_frac)
        sub[drop] = -1
        out[hm] = sub
    return out


@dataclass
class SweepState:
    packed: np.ndarray
    tv: dict[int, tuple[np.ndarray, np.ndarray]]
    axes: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]]  # chrom -> (bp, cm, col)
    loco_suite: dict[int, Any]
    all_rows: np.ndarray
    cat_fit_idx: np.ndarray       # all 8,273 catalog rows (for local two-copy/chain model fitting)
    cat_cc_idx: np.ndarray        # 7,999 connected-component catalog reps
    held_cc_idx: np.ndarray       # 2,530 connected-component ref+fit reps free of catalog
    fit_cc_idx: np.ndarray        # 587 connected-component fit reps free of catalog+ref
    ref_idx: np.ndarray           # 2,069 reference rows (for ref MAF of neutral matched SNPs)
    mean_ce: np.ndarray
    region_id: np.ndarray
    assay_cat: np.ndarray
    master_ids: list[str]
    countries: list[str]
    sites: list[str]
    clusters_by_chrom: dict[int, list[RareCluster]]
    windows_by_chrom: dict[int, list[dict[str, Any]]]
    combos_by_chrom: dict[int, list[dict[str, Any]]]
    lc_meta_by_vid: dict[str, dict[str, float]]


_STATE: SweepState | None = None


def _run_chrom(chrom: int) -> dict[str, Any]:
    st = _STATE
    assert st is not None
    t0 = time.time()

    n_all = len(st.all_rows)
    bp_arr, cm_arr, col_arr = st.axes[chrom]
    col_to_bp = {int(c): int(b) for b, c in zip(bp_arr.tolist(), col_arr.tolist())}
    pcs, gcov = project_pca_ridge(st.packed, st.all_rows, st.loco_suite[chrom])
    # Assay indicator matrix (3 dummies for Shotgun, Twist, Other; 1240k reference)
    assay_d = np.column_stack([
        (st.assay_cat == 1).astype(np.float64),
        (st.assay_cat == 2).astype(np.float64),
        (st.assay_cat == 3).astype(np.float64),
    ])
    cov_base = np.column_stack([pcs, assay_d])
    cov_with_gcov = np.column_stack([pcs, assay_d, gcov])
    time_kyr = st.mean_ce / 1000.0

    # Boolean masks for splits and macro-regions
    is_cat_cc = np.zeros(n_all, dtype=bool); is_cat_cc[st.cat_cc_idx] = True
    is_held_cc = np.zeros(n_all, dtype=bool); is_held_cc[st.held_cc_idx] = True
    is_fit_cc = np.zeros(n_all, dtype=bool); is_fit_cc[st.fit_cc_idx] = True
    is_eval_cc = is_held_cc | is_fit_cc
    is_we = st.region_id == 0
    is_ee = st.region_id == 1

    # Helper masks for WestEurasia and EastEurasia
    scope_masks = {
        "WE": {
            "cat": is_cat_cc & is_we,
            "held": is_held_cc & is_we,
            "fit": is_fit_cc & is_we,
        },
        "EE": {
            "cat": is_cat_cc & is_ee,
            "held": is_held_cc & is_ee,
            "fit": is_fit_cc & is_ee,
        },
    }
    we_early = is_we & (st.mean_ce < 0.0)
    we_late = is_we & (st.mean_ce >= 0.0)

    # Precompute cluster-occupied columns so neutral matched single SNPs stay outside all rare clusters
    cluster_cols: set[int] = set()
    for cl in st.clusters_by_chrom[chrom]:
        cluster_cols.update(int(c) for c in cl.cols.tolist())

    # Build a deterministic candidate pool of ~400 neutral autosomal transversions across chrom for MatchedSingleSNP
    outside_idx = np.array([i for i, c in enumerate(col_arr.tolist()) if c not in cluster_cols], dtype=np.int64)
    step = max(1, len(outside_idx) // 400)
    cand_pool_idx = outside_idx[::step][:400]
    cand_pool_cols = col_arr[cand_pool_idx]
    cand_raw = unpack_dosage(st.packed, st.all_rows, cand_pool_cols)
    cand_draws_clean = single_draws(cand_raw)
    # Orient neutral pool SNPs to minor allele on reference
    ref_d = cand_draws_clean[st.ref_idx]
    ref_obs = (ref_d >= 0).sum(axis=0).astype(np.float64)
    ref_ones = (ref_d == 1).sum(axis=0).astype(np.float64)
    ref_af = np.where(ref_obs > 0, ref_ones / np.maximum(ref_obs, 1.0), 0.0)
    flip_minor = ref_af > 0.5
    cand_draws_clean = np.where(
        (cand_draws_clean >= 0) & flip_minor[None, :],
        1 - cand_draws_clean,
        cand_draws_clean,
    ).astype(np.int8)
    cand_maf = np.minimum(ref_af, 1.0 - ref_af)
    cand_dens = np.empty(len(cand_pool_idx), dtype=np.float64)
    cand_rec = np.empty(len(cand_pool_idx), dtype=np.float64)
    for k, ci in enumerate(cand_pool_idx.tolist()):
        bp_c = int(bp_arr[ci])
        d_c, r_c, _ = _interval_map_metrics(bp_arr, cm_arr, bp_c, bp_c)
        cand_dens[k] = d_c
        cand_rec[k] = r_c

    # Pre-generate perturbed neutral pool draws for err_1.0% and mask_50%
    cand_draws_by_regime = {
        "clean": cand_draws_clean,
        "err_1.0%": _inject_noise_and_mask(
            cand_draws_clean, is_held_cc, err_rate=0.01, mask_frac=0.0,
            seed_token=f"sweeps:pool_err:chr{chrom}",
        ),
        "mask_50%": _inject_noise_and_mask(
            cand_draws_clean, is_eval_cc, err_rate=0.0, mask_frac=0.50,
            seed_token=f"sweeps:pool_mask:chr{chrom}",
        ),
    }

    def pick_matched_neutral_snp(target_maf: float, target_dens: float, target_rec: float) -> int:
        # Match on log(MAF), log(tv_density), and log(cM/Mb)
        valid = (cand_maf >= 0.002) & (ref_obs >= 500)
        if not valid.any():
            valid = ref_obs >= 100
        d_maf = (np.log(np.maximum(cand_maf, 1e-4)) - math.log(max(target_maf, 1e-4))) / 0.5
        d_den = (np.log(np.maximum(cand_dens, 0.5)) - math.log(max(target_dens, 0.5))) / 0.5
        d_rec = (np.log(np.maximum(cand_rec, 1e-3)) - math.log(max(target_rec, 1e-3))) / 0.5
        dist = np.where(valid, d_maf * d_maf + d_den * d_den + d_rec * d_rec, 1e18)
        return int(np.argmin(dist))

    # --- 1. Build 500 kb genomic bins for Module S1 ---
    bins_out: list[dict[str, Any]] = []
    if len(bp_arr) > 0:
        min_bin = int(bp_arr[0] // BIN_SIZE_BP)
        max_bin = int(bp_arr[-1] // BIN_SIZE_BP)
        for b_idx in range(min_bin, max_bin + 1):
            bs = b_idx * BIN_SIZE_BP
            be = bs + BIN_SIZE_BP - 1
            if in_masked_region(chrom, bs, be):
                continue
            i0 = int(np.searchsorted(bp_arr, bs, side="left"))
            i1 = int(np.searchsorted(bp_arr, be, side="right"))
            n_tv = i1 - i0
            if n_tv < 5:
                continue
            tv_100 = float(n_tv / (BIN_SIZE_BP / 100_000.0))
            _, cm_mb, _ = _interval_map_metrics(bp_arr, cm_arr, bs, be)
            peri = _is_pericentromeric(chrom, bs, be)
            bins_out.append({
                "bin_id": f"chr{chrom}_{b_idx}",
                "chrom": chrom,
                "start_bp": bs,
                "end_bp": be,
                "n_tv": int(n_tv),
                "tv_per_100kb": round(tv_100, 3),
                "cm_per_mb": round(cm_mb, 4),
                "pericentromeric": peri,
            })

    # --- 2. Score all rare_pair clusters on chrom ---
    rare_cluster_rows: list[dict[str, Any]] = []
    rare_s2a_rows: list[dict[str, Any]] = []
    rare_s3_rows: list[dict[str, Any]] = []
    k2_rows: list[dict[str, Any]] = []

    for cl in st.clusters_by_chrom[chrom]:
        # Map bp and cM for cluster markers (cl.bps is already sorted by (bp, col))
        bp_s, bp_e = int(cl.bps.min()), int(cl.bps.max())
        if in_masked_region(chrom, bp_s, bp_e):
            continue
        raw = unpack_dosage(st.packed, st.all_rows, cl.cols)
        draws_clean = polarize_minor_draws(single_draws(raw), cl.minor_draws)
        span_bp = max(0, bp_e - bp_s)
        tv_100, cm_mb, _ = _interval_map_metrics(bp_arr, cm_arr, bp_s, bp_e)
        peri = _is_pericentromeric(chrom, bp_s, bp_e)
        mean_maf = float(np.mean(cl.p_ref_minor))
        n_pairs = int(len(cl.vertex_ids))

        # Fit frozen two-copy model strictly on catalog (clean)
        model_clean = fit_rare_cluster(draws_clean[st.cat_fit_idx], cl.p_ref_minor, max_k=2)
        k_haps = model_clean.theta.shape[0] - 1
        gamma_clean, _ = two_copy_posterior(draws_clean, model_clean)
        obs_any = (draws_clean >= 0).any(axis=1)
        cf_clean = (draws_clean >= 0).mean(axis=1).astype(np.float64)

        rare_cluster_rows.append({
            "cluster_id": cl.cluster_id,
            "chrom": chrom,
            "bp_start": bp_s,
            "bp_end": bp_e,
            "span_bp": span_bp,
            "span_cm": round(float(cl.span_cm), 4),
            "n_markers": int(cl.n_markers),
            "n_pairs": n_pairs,
            "k_haps": int(k_haps),
            "tv_per_100kb": round(tv_100, 3),
            "cm_per_mb": round(cm_mb, 4),
            "pericentromeric": peri,
            "mean_ref_maf": round(mean_maf, 5),
            "loci": _overlap_loci(chrom, bp_s, bp_e),
        })

        # --- Module S4: K=2 bridged-cluster exclusivity audit ---
        if k_haps == 2:
            p_c1 = np.clip(gamma_clean[:, 1, :].sum(axis=1) + gamma_clean[:, :, 1].sum(axis=1) - gamma_clean[:, 1, 1], 0.0, 1.0)
            p_c2 = np.clip(gamma_clean[:, 2, :].sum(axis=1) + gamma_clean[:, :, 2].sum(axis=1) - gamma_clean[:, 2, 2], 0.0, 1.0)
            cov_f = np.column_stack([cov_base, cf_clean])
            r_h1_held = np.zeros(n_all, dtype=np.float64)
            r_h2_held = np.zeros(n_all, dtype=np.float64)
            hm_obs = is_held_cc & obs_any
            if int(hm_obs.sum()) >= 25:
                r_h1_held[hm_obs] = residualize_vector(p_c1[hm_obs], cov_f[hm_obs])
                r_h2_held[hm_obs] = residualize_vector(p_c2[hm_obs], cov_f[hm_obs])
            exc_held = k2_exclusivity_stats(
                gamma_clean[is_held_cc], r_h1_held[is_held_cc], r_h2_held[is_held_cc],
                obs_any[is_held_cc], st.region_id[is_held_cc],
            )
            fm_obs = is_fit_cc & obs_any
            r_h1_fit = np.zeros(n_all, dtype=np.float64)
            r_h2_fit = np.zeros(n_all, dtype=np.float64)
            if int(fm_obs.sum()) >= 25:
                r_h1_fit[fm_obs] = residualize_vector(p_c1[fm_obs], cov_f[fm_obs])
                r_h2_fit[fm_obs] = residualize_vector(p_c2[fm_obs], cov_f[fm_obs])
            exc_fit = k2_exclusivity_stats(
                gamma_clean[is_fit_cc], r_h1_fit[is_fit_cc], r_h2_fit[is_fit_cc],
                obs_any[is_fit_cc], st.region_id[is_fit_cc],
            )
            k2_rows.append({
                "cluster_id": cl.cluster_id,
                "chrom": chrom,
                "bp_start": bp_s,
                "bp_end": bp_e,
                "span_bp": span_bp,
                "n_markers": int(cl.n_markers),
                "n_pairs": n_pairs,
                "tv_per_100kb": round(tv_100, 3),
                "cm_per_mb": round(cm_mb, 4),
                "pericentromeric": peri,
                "loci": _overlap_loci(chrom, bp_s, bp_e),
                "held_cc": exc_held,
                "fit_cc": exc_fit,
            })

        # --- Module S2a: m >= 3 rare haplotypes vs single-SNP baselines under 3 noise regimes ---
        if cl.n_markers >= 3:
            draws_reg = {
                "clean": draws_clean,
                "err_1.0%": _inject_noise_and_mask(
                    draws_clean, is_held_cc, err_rate=0.01, mask_frac=0.0,
                    seed_token=f"sweeps:rc_err:{cl.cluster_id}",
                ),
                "mask_50%": _inject_noise_and_mask(
                    draws_clean, is_eval_cc, err_rate=0.0, mask_frac=0.50,
                    seed_token=f"sweeps:rc_mask:{cl.cluster_id}",
                ),
            }
            neu_idx = pick_matched_neutral_snp(mean_maf, tv_100, cm_mb)
            models_reg = {
                "clean": model_clean,
                "err_1.0%": fit_rare_cluster(draws_reg["err_1.0%"][st.cat_fit_idx], cl.p_ref_minor, max_k=k_haps),
                "mask_50%": model_clean,
            }
            post_reg = {
                rg: two_copy_carrier_posterior(draws_reg[rg], models_reg[rg])
                for rg in ("clean", "err_1.0%", "mask_50%")
            }
            for h_idx in range(k_haps):
                hap_id = f"{cl.cluster_id}:h{h_idx + 1}"
                reg_out: dict[str, Any] = {}
                for scope in ("WE", "EE"):
                    sm = scope_masks[scope]
                    reg_out[scope] = {}
                    for rg in ("clean", "err_1.0%", "mask_50%"):
                        dr = draws_reg[rg]
                        pr = post_reg[rg]
                        # Match haplotype order under err_1.0% if k_haps==2 by max correlation on cat_cc
                        hi = h_idx if h_idx < pr.shape[1] else 0
                        if rg == "err_1.0%" and k_haps == 2 and pr.shape[1] == 2:
                            p_ref_v = post_reg["clean"][sm["cat"], h_idx]
                            p0_v = pr[sm["cat"], 0]
                            p1_v = pr[sm["cat"], 1]
                            ok_c = np.isfinite(p_ref_v) & np.isfinite(p0_v) & np.isfinite(p1_v)
                            if int(ok_c.sum()) >= 5:
                                rv, v0, v1 = p_ref_v[ok_c], p0_v[ok_c], p1_v[ok_c]
                                c0 = float(np.corrcoef(rv, v0)[0, 1]) if rv.std() > 1e-8 and v0.std() > 1e-8 else 0.0
                                c1 = float(np.corrcoef(rv, v1)[0, 1]) if rv.std() > 1e-8 and v1.std() > 1e-8 else 0.0
                                hi = 0 if c0 >= c1 else 1
                        p_vec = pr[:, hi]
                        obs_r = (dr >= 0).any(axis=1) & np.isfinite(p_vec)
                        cf_r = (dr >= 0).mean(axis=1).astype(np.float64)
                        cov_r = np.column_stack([cov_base, cf_r])

                        mc = sm["cat"] & obs_r
                        mh = sm["held"] & obs_r
                        mf = sm["fit"] & obs_r
                        pat_cat = partial_ols_slope(p_vec[mc], time_kyr[mc], cov_r[mc])
                        pat_held = partial_ols_slope(p_vec[mh], time_kyr[mh], cov_r[mh])
                        pat_fit = partial_ols_slope(p_vec[mf], time_kyr[mf], cov_r[mf])

                        # BestConstitSNP nominated on cat_cc
                        bj, b_tcat = _vectorized_best_snp_cat(dr[sm["cat"]], time_kyr[sm["cat"]], cov_base[sm["cat"]])
                        bh_ok = sm["held"] & (dr[:, bj] >= 0)
                        bf_ok = sm["fit"] & (dr[:, bj] >= 0)
                        best_held = partial_ols_slope(dr[bh_ok, bj].astype(np.float64), time_kyr[bh_ok], cov_base[bh_ok])
                        best_fit = partial_ols_slope(dr[bf_ok, bj].astype(np.float64), time_kyr[bf_ok], cov_base[bf_ok])

                        # AdditiveSNP fitted on cat_cc
                        add_m = fit_additive_snp_time_model(dr[sm["cat"]], time_kyr[sm["cat"]], cov_base[sm["cat"]], lam=10.0)
                        add_held = score_additive_snp_time_model(dr[sm["held"]], time_kyr[sm["held"]], cov_base[sm["held"]], add_m)
                        add_fit = score_additive_snp_time_model(dr[sm["fit"]], time_kyr[sm["fit"]], cov_base[sm["fit"]], add_m)

                        # MatchedSingleSNP
                        nd = cand_draws_by_regime[rg][:, neu_idx]
                        nc_ok = sm["cat"] & (nd >= 0)
                        nh_ok = sm["held"] & (nd >= 0)
                        nf_ok = sm["fit"] & (nd >= 0)
                        neu_cat = partial_ols_slope(nd[nc_ok].astype(np.float64), time_kyr[nc_ok], cov_base[nc_ok])
                        neu_held = partial_ols_slope(nd[nh_ok].astype(np.float64), time_kyr[nh_ok], cov_base[nh_ok])
                        neu_fit = partial_ols_slope(nd[nf_ok].astype(np.float64), time_kyr[nf_ok], cov_base[nf_ok])

                        reg_out[scope][rg] = {
                            "pat_t_cat": round(float(pat_cat["t"]), 4),
                            "pat_p_cat": float(pat_cat["p"]),
                            "pat_t_held": round(float(pat_held["t"]), 4),
                            "pat_p_held": float(pat_held["p"]),
                            "pat_r2_held": round(float(pat_held["partial_r2"]), 6),
                            "pat_t_fit": round(float(pat_fit["t"]), 4),
                            "pat_p_fit": float(pat_fit["p"]),
                            "best_t_cat": round(float(b_tcat), 4),
                            "best_t_held": round(float(best_held["t"]), 4),
                            "best_p_held": float(best_held["p"]),
                            "best_r2_held": round(float(best_held["partial_r2"]), 6),
                            "best_t_fit": round(float(best_fit["t"]), 4),
                            "add_t_cat": round(float(add_m.t_cat), 4),
                            "add_t_held": round(float(add_held["t"]), 4),
                            "add_p_held": float(add_held["p"]),
                            "add_r2_held": round(float(add_held["partial_r2"]), 6),
                            "add_t_fit": round(float(add_fit["t"]), 4),
                            "neu_t_cat": round(float(neu_cat["t"]), 4),
                            "neu_t_held": round(float(neu_held["t"]), 4),
                            "neu_t_fit": round(float(neu_fit["t"]), 4),
                        }
                rare_s2a_rows.append({
                    "hap_id": hap_id,
                    "cluster_id": cl.cluster_id,
                    "chrom": chrom,
                    "bp_start": bp_s,
                    "bp_end": bp_e,
                    "n_markers": int(cl.n_markers),
                    "n_pairs": n_pairs,
                    "tv_per_100kb": round(tv_100, 3),
                    "cm_per_mb": round(cm_mb, 4),
                    "pericentromeric": peri,
                    "loci": _overlap_loci(chrom, bp_s, bp_e),
                    "regimes": reg_out,
                })

        # --- Module S3: Disjoint Left vs Right sub-block cis-hitchhiking & Z=2 homozygote pinning ---
        if cl.n_markers >= 4 and span_bp >= 50_000:
            mbps = [int(b) for b in cl.bps.tolist()]
            order_m = np.argsort(mbps)
            mbps_sorted = [mbps[i] for i in order_m.tolist()]
            split = find_disjoint_subblocks(mbps_sorted, min_gap_bp=20_000, min_side=2)
            if split is not None:
                l_loc, r_loc, gap_bp = split
                l_cols = order_m[l_loc]
                r_cols = order_m[r_loc]
                d_l = draws_clean[:, l_cols]
                d_r = draws_clean[:, r_cols]
                m_l = fit_rare_cluster(d_l[st.cat_fit_idx], cl.p_ref_minor[l_cols], max_k=1)
                m_r = fit_rare_cluster(d_r[st.cat_fit_idx], cl.p_ref_minor[r_cols], max_k=1)
                gl, _ = two_copy_posterior(d_l, m_l)
                gr, _ = two_copy_posterior(d_r, m_r)
                obs_l = (d_l >= 0).any(axis=1)
                obs_r = (d_r >= 0).any(axis=1)
                obs_lr = obs_l & obs_r

                p_l = np.clip(1.0 - gl[:, 0, 0], 0.0, 1.0)
                p_r = np.clip(1.0 - gr[:, 0, 0], 0.0, 1.0)
                pi_l_u = float(1.0 - (1.0 - m_l.pi[1]) ** 2)
                pi_r_u = float(1.0 - (1.0 - m_r.pi[1]) ** 2)
                llr_l = posterior_to_llr(p_l, obs_l, pi_l_u)
                llr_r = posterior_to_llr(p_r, obs_r, pi_r_u)

                eta_l, eta_r = fit_cis_block_marginals(
                    llr_l, llr_r, obs_l, obs_r, cov_with_gcov, is_cat_cc, lam=1.0,
                )
                cat_joint = is_cat_cc & obs_lr
                held_joint = is_held_cc & obs_lr
                fit_joint = is_fit_cc & obs_lr
                if int(cat_joint.sum()) >= 80 and float(p_l[cat_joint].sum()) >= 6.0 and float(p_r[cat_joint].sum()) >= 6.0:
                    fit_c = fit_pair_loglinear(llr_l[cat_joint], llr_r[cat_joint], eta_l[cat_joint], eta_r[cat_joint], lam=1.0)
                    sc_h = score_pair_loglinear(llr_l[held_joint], llr_r[held_joint], eta_l[held_joint], eta_r[held_joint], fit_c["theta"])
                    sc_f = score_pair_loglinear(llr_l[fit_joint], llr_r[fit_joint], eta_l[fit_joint], eta_r[fit_joint], fit_c["theta"])
                    ht = heldout_pair_score_test(llr_l[held_joint], llr_r[held_joint], eta_l[held_joint], eta_r[held_joint], lam=1.0)

                    # Expected diploid copy count on Right, residualized on PC10 + assay + Right cf
                    ez_r = (gr[:, 0, 1] + gr[:, 1, 0]) + 2.0 * gr[:, 1, 1]
                    cf_r_vec = (d_r >= 0).mean(axis=1).astype(np.float64)
                    cov_r_full = np.column_stack([cov_base, cf_r_vec])
                    r_ez_held = np.zeros(n_all, dtype=np.float64)
                    if int(held_joint.sum()) >= 25:
                        r_ez_held[held_joint] = residualize_vector(ez_r[held_joint], cov_r_full[held_joint])
                    pin_h = dosage_phase_pinning_stats(
                        gl[is_held_cc, 0, 0],
                        gl[is_held_cc, 0, 1] + gl[is_held_cc, 1, 0],
                        gl[is_held_cc, 1, 1],
                        r_ez_held[is_held_cc],
                        obs_lr[is_held_cc],
                        thresh=0.80,
                    )
                    # Check >= 2,000 yr span among confident joint held-out carriers and Z_L=2 homozygotes
                    joint_conf = np.where(held_joint & (p_l >= 0.80) & (p_r >= 0.80))[0]
                    joint_span = float(st.mean_ce[joint_conf].max() - st.mean_ce[joint_conf].min()) if len(joint_conf) >= 2 else 0.0
                    z2_conf = np.where(held_joint & (gl[:, 1, 1] >= 0.80) & (p_r >= 0.80))[0]
                    z2_span = float(st.mean_ce[z2_conf].max() - st.mean_ce[z2_conf].min()) if len(z2_conf) >= 2 else 0.0
                    # Also check Z_L=2 in all dated (catalog + heldout) for dossier context
                    z2_all = np.where(obs_lr & (gl[:, 1, 1] >= 0.80) & (p_r >= 0.80))[0]
                    z2_all_span = float(st.mean_ce[z2_all].max() - st.mean_ce[z2_all].min()) if len(z2_all) >= 2 else 0.0

                    rare_s3_rows.append({
                        "cluster_id": cl.cluster_id,
                        "chrom": chrom,
                        "bp_start": bp_s,
                        "bp_end": bp_e,
                        "span_bp": span_bp,
                        "gap_bp": int(gap_bp),
                        "m_left": int(len(l_cols)),
                        "m_right": int(len(r_cols)),
                        "tv_per_100kb": round(tv_100, 3),
                        "cm_per_mb": round(cm_mb, 4),
                        "pericentromeric": peri,
                        "loci": _overlap_loci(chrom, bp_s, bp_e),
                        "j_cat": round(float(fit_c["j_ab"]), 4),
                        "dll_held": round(float(sc_h["dll"]), 4),
                        "mean_dll_held": round(float(sc_h["mean_dll"]), 6),
                        "dll_fit": round(float(sc_f["dll"]), 4),
                        "j_held": round(float(ht["j_held"]), 4),
                        "z_j_held": round(float(ht["z_j_held"]), 3),
                        "n_held_joint_conf": int(len(joint_conf)),
                        "held_joint_span_yr": round(joint_span, 1),
                        "n_held_z2_pinned": int(len(z2_conf)),
                        "held_z2_span_yr": round(z2_span, 1),
                        "n_all_z2_pinned": int(len(z2_all)),
                        "all_z2_span_yr": round(z2_all_span, 1),
                        "pinning_held": pin_h,
                    })

    # --- 3. Score all local_combinations on chrom ---
    # Index constituent short_ld windows needed by local_combinations on this chromosome
    win_by_vid: dict[str, tuple[dict[str, Any], int]] = {}
    for w in st.windows_by_chrom[chrom]:
        for rank_idx, wvid in enumerate(w["vids"]):
            win_by_vid[wvid] = (w, rank_idx + 1)  # state_idx 1..K (0 = bg)

    # Fit TwoCopyModel once per unique window touched by any short_ld-backed local_combination
    needed_w_keys: dict[str, dict[str, Any]] = {}
    valid_combos: list[dict[str, Any]] = []
    for combo in st.combos_by_chrom[chrom]:
        parts = combo["parts"]
        if len(parts) < 2 or not all(pvid in win_by_vid for pvid in parts):
            continue
        valid_combos.append(combo)
        for pvid in parts:
            w, _ = win_by_vid[pvid]
            wkey = w["vids"][0]
            if wkey not in needed_w_keys:
                needed_w_keys[wkey] = w

    win_cache: dict[str, dict[str, Any]] = {}
    for wkey, w in needed_w_keys.items():
        raw = unpack_dosage(st.packed, st.all_rows, w["cols"])
        draws_clean = single_draws(raw)
        model_clean = fit_short_ld_two_copy(draws_clean[st.cat_fit_idx], w["seq"], w["p_ref"])
        gamma_clean, _ = two_copy_posterior(draws_clean, model_clean)
        obs_w = (draws_clean >= 0).sum(axis=1) >= MIN_OBS_WINDOW
        wbps = [col_to_bp[int(c)] for c in w["cols"].tolist() if int(c) in col_to_bp]
        win_cache[wkey] = {
            "w": w,
            "draws_clean": draws_clean,
            "draws_err": _inject_noise_and_mask(
                draws_clean, is_eval_cc, err_rate=0.01, mask_frac=0.0,
                seed_token=f"sweeps:w_err:{wkey}",
            ),
            "draws_mask": _inject_noise_and_mask(
                draws_clean, is_eval_cc, err_rate=0.0, mask_frac=0.50,
                seed_token=f"sweeps:w_mask:{wkey}",
            ),
            "model_clean": model_clean,
            "gamma_clean": gamma_clean,
            "obs_clean": obs_w,
            "bp_start": min(wbps) if wbps else 0,
            "bp_end": max(wbps) if wbps else 0,
        }
        win_cache[wkey]["model_err"] = fit_short_ld_two_copy(
            win_cache[wkey]["draws_err"][st.cat_fit_idx], w["seq"], w["p_ref"],
        )

    lc_rows: list[dict[str, Any]] = []
    lc_s2b_rows: list[dict[str, Any]] = []
    lc_s3_rows: list[dict[str, Any]] = []

    for combo in valid_combos:
        vid = combo["vid"]
        parts = combo["parts"]
        p_entries = []
        p_states = []
        for pvid in parts:
            w, st_idx = win_by_vid[pvid]
            p_entries.append(win_cache[w["vids"][0]])
            p_states.append(st_idx)

        bp_s = min(pe["bp_start"] for pe in p_entries)
        bp_e = max(pe["bp_end"] for pe in p_entries)
        if in_masked_region(chrom, bp_s, bp_e):
            continue
        span_bp = max(0, bp_e - bp_s)
        gaps_cm = [
            max(0.05, float(p_entries[i + 1]["w"]["start_cm"] - p_entries[i]["w"]["end_cm"]))
            for i in range(len(p_entries) - 1)
        ]
        span_cm = float(p_entries[-1]["w"]["end_cm"] - p_entries[0]["w"]["start_cm"])
        tv_100, cm_mb, _ = _interval_map_metrics(bp_arr, cm_arr, bp_s, bp_e)
        peri = _is_pericentromeric(chrom, bp_s, bp_e)
        meta_lc = st.lc_meta_by_vid.get(vid, {})
        all_pref = np.concatenate([pe["w"]["p_ref"] for pe in p_entries])
        mean_maf = float(np.mean(np.minimum(all_pref, 1.0 - all_pref)))
        neu_idx = pick_matched_neutral_snp(mean_maf, tv_100, cm_mb)

        # --- Module S2a for local_combination under 3 noise regimes ---
        reg_out_lc: dict[str, Any] = {}
        # Precompute chain posteriors per regime once (reused for both WE and EE)
        lc_post_reg: dict[str, np.ndarray] = {}
        lc_draws_reg: dict[str, np.ndarray] = {}
        lc_obs_reg: dict[str, np.ndarray] = {}
        for rg, dkey, mkey in (
            ("clean", "draws_clean", "model_clean"),
            ("err_1.0%", "draws_err", "model_err"),
            ("mask_50%", "draws_mask", "model_clean"),
        ):
            p_draws = [pe[dkey] for pe in p_entries]
            p_models = [pe[mkey] for pe in p_entries]
            chain = fit_chain_model([d[st.cat_fit_idx] for d in p_draws], p_models, gaps_cm)
            lc_post_reg[rg] = chain_target_posterior(p_draws, chain, p_states)
            lc_draws_reg[rg] = np.hstack(p_draws)
            obs_parts = np.column_stack([(d >= 0).sum(axis=1) >= MIN_OBS_WINDOW for d in p_draws])
            lc_obs_reg[rg] = (obs_parts.sum(axis=1) >= 2) & np.isfinite(lc_post_reg[rg])

        for scope in ("WE", "EE"):
            sm = scope_masks[scope]
            reg_out_lc[scope] = {}
            for rg in ("clean", "err_1.0%", "mask_50%"):
                p_vec = lc_post_reg[rg]
                dr = lc_draws_reg[rg]
                obs_r = lc_obs_reg[rg]
                cf_r = (dr >= 0).mean(axis=1).astype(np.float64)
                cov_r = np.column_stack([cov_base, cf_r])

                mc = sm["cat"] & obs_r
                mh = sm["held"] & obs_r
                mf = sm["fit"] & obs_r
                pat_cat = partial_ols_slope(p_vec[mc], time_kyr[mc], cov_r[mc])
                pat_held = partial_ols_slope(p_vec[mh], time_kyr[mh], cov_r[mh])
                pat_fit = partial_ols_slope(p_vec[mf], time_kyr[mf], cov_r[mf])

                bj, b_tcat = _vectorized_best_snp_cat(dr[sm["cat"]], time_kyr[sm["cat"]], cov_base[sm["cat"]])
                bh_ok = sm["held"] & (dr[:, bj] >= 0)
                bf_ok = sm["fit"] & (dr[:, bj] >= 0)
                best_held = partial_ols_slope(dr[bh_ok, bj].astype(np.float64), time_kyr[bh_ok], cov_base[bh_ok])
                best_fit = partial_ols_slope(dr[bf_ok, bj].astype(np.float64), time_kyr[bf_ok], cov_base[bf_ok])

                # Cap additive SNP input to <= 200 evenly-spaced constituent SNPs if huge for speed/stability
                m_tot = dr.shape[1]
                if m_tot > 200:
                    sub_cols = np.linspace(0, m_tot - 1, 200, dtype=np.int64)
                    dr_add = dr[:, sub_cols]
                else:
                    dr_add = dr
                add_m = fit_additive_snp_time_model(dr_add[sm["cat"]], time_kyr[sm["cat"]], cov_base[sm["cat"]], lam=25.0)
                add_held = score_additive_snp_time_model(dr_add[sm["held"]], time_kyr[sm["held"]], cov_base[sm["held"]], add_m)
                add_fit = score_additive_snp_time_model(dr_add[sm["fit"]], time_kyr[sm["fit"]], cov_base[sm["fit"]], add_m)

                nd = cand_draws_by_regime[rg][:, neu_idx]
                nc_ok = sm["cat"] & (nd >= 0)
                nh_ok = sm["held"] & (nd >= 0)
                nf_ok = sm["fit"] & (nd >= 0)
                neu_cat = partial_ols_slope(nd[nc_ok].astype(np.float64), time_kyr[nc_ok], cov_base[nc_ok])
                neu_held = partial_ols_slope(nd[nh_ok].astype(np.float64), time_kyr[nh_ok], cov_base[nh_ok])
                neu_fit = partial_ols_slope(nd[nf_ok].astype(np.float64), time_kyr[nf_ok], cov_base[nf_ok])

                reg_out_lc[scope][rg] = {
                    "pat_t_cat": round(float(pat_cat["t"]), 4),
                    "pat_p_cat": float(pat_cat["p"]),
                    "pat_t_held": round(float(pat_held["t"]), 4),
                    "pat_p_held": float(pat_held["p"]),
                    "pat_r2_held": round(float(pat_held["partial_r2"]), 6),
                    "pat_t_fit": round(float(pat_fit["t"]), 4),
                    "pat_p_fit": float(pat_fit["p"]),
                    "best_t_cat": round(float(b_tcat), 4),
                    "best_t_held": round(float(best_held["t"]), 4),
                    "best_p_held": float(best_held["p"]),
                    "best_r2_held": round(float(best_held["partial_r2"]), 6),
                    "best_t_fit": round(float(best_fit["t"]), 4),
                    "add_t_cat": round(float(add_m.t_cat), 4),
                    "add_t_held": round(float(add_held["t"]), 4),
                    "add_p_held": float(add_held["p"]),
                    "add_r2_held": round(float(add_held["partial_r2"]), 6),
                    "add_t_fit": round(float(add_fit["t"]), 4),
                    "neu_t_cat": round(float(neu_cat["t"]), 4),
                    "neu_t_held": round(float(neu_held["t"]), 4),
                    "neu_t_fit": round(float(neu_fit["t"]), 4),
                }

        loci_hit = _overlap_loci(chrom, bp_s, bp_e)
        lc_rows.append({
            "vid": vid,
            "chrom": chrom,
            "bp_start": bp_s,
            "bp_end": bp_e,
            "span_bp": span_bp,
            "span_cm": round(span_cm, 4),
            "n_parts": int(len(parts)),
            "min_z": round(float(meta_lc.get("min_z", 0.0)), 3),
            "eff_mass": round(float(meta_lc.get("eff_mass", 0.0)), 1),
            "tv_per_100kb": round(tv_100, 3),
            "cm_per_mb": round(cm_mb, 4),
            "pericentromeric": peri,
            "mean_ref_maf": round(mean_maf, 5),
            "loci": loci_hit,
            "regimes": reg_out_lc,
        })

        # --- Module S2b & S3 on disjoint endpoint windows A (first part) vs B (last part) ---
        pe_a, st_a = p_entries[0], p_states[0]
        pe_b, st_b = p_entries[-1], p_states[-1]
        ga = pe_a["gamma_clean"]
        gb = pe_b["gamma_clean"]
        obs_a = pe_a["obs_clean"]
        obs_b = pe_b["obs_clean"]
        obs_ab = obs_a & obs_b

        # Exact carrier probabilities and diploid copy states for target template st_a / st_b
        pa_z2 = ga[:, st_a, st_a]
        pa_z1 = ga[:, st_a, :].sum(axis=1) + ga[:, :, st_a].sum(axis=1) - 2.0 * pa_z2
        pa_z0 = np.clip(1.0 - pa_z1 - pa_z2, 0.0, 1.0)
        p_a = np.clip(pa_z1 + pa_z2, 0.0, 1.0)

        pb_z2 = gb[:, st_b, st_b]
        pb_z1 = gb[:, st_b, :].sum(axis=1) + gb[:, :, st_b].sum(axis=1) - 2.0 * pb_z2
        p_b = np.clip(pb_z1 + pb_z2, 0.0, 1.0)
        ez_b = pb_z1 + 2.0 * pb_z2

        pi_a_u = float(1.0 - (1.0 - pe_a["model_clean"].pi[st_a]) ** 2)
        pi_b_u = float(1.0 - (1.0 - pe_b["model_clean"].pi[st_b]) ** 2)
        llr_a = posterior_to_llr(p_a, obs_a, pi_a_u)
        llr_b = posterior_to_llr(p_b, obs_b, pi_b_u)

        # S2b: Frequency-invariant J_AB(Early < 0 CE) vs J_AB(Late >= 0 CE) inside WestEurasia
        ce_m = is_cat_cc & we_early & obs_ab
        cl_m = is_cat_cc & we_late & obs_ab
        he_m = is_held_cc & we_early & obs_ab
        hl_m = is_held_cc & we_late & obs_ab
        fe_m = is_fit_cc & we_early & obs_ab
        fl_m = is_fit_cc & we_late & obs_ab

        if (
            int(he_m.sum()) >= 40 and int(hl_m.sum()) >= 40
            and float(p_a[he_m].sum()) >= 5.0 and float(p_b[he_m].sum()) >= 5.0
            and float(p_a[hl_m].sum()) >= 5.0 and float(p_b[hl_m].sum()) >= 5.0
            and int(ce_m.sum()) >= 60 and int(cl_m.sum()) >= 60
        ):
            eta_ae, eta_be = fit_cis_block_marginals(
                llr_a, llr_b, obs_a, obs_b, cov_with_gcov, is_cat_cc & we_early, lam=1.0,
            )
            eta_al, eta_bl = fit_cis_block_marginals(
                llr_a, llr_b, obs_a, obs_b, cov_with_gcov, is_cat_cc & we_late, lam=1.0,
            )
            # Fit J_AB on held_cc in Early and Late (holding cat_cc-fitted marginal PC10 priors fixed)
            fit_he = fit_pair_loglinear(llr_a[he_m], llr_b[he_m], eta_ae[he_m], eta_be[he_m], lam=1.0)
            fit_hl = fit_pair_loglinear(llr_a[hl_m], llr_b[hl_m], eta_al[hl_m], eta_bl[hl_m], lam=1.0)
            # Also fit J_AB on cat_cc and evaluate held-out predictive gain in Early & Late
            fit_ce = fit_pair_loglinear(llr_a[ce_m], llr_b[ce_m], eta_ae[ce_m], eta_be[ce_m], lam=1.0)
            fit_cl = fit_pair_loglinear(llr_a[cl_m], llr_b[cl_m], eta_al[cl_m], eta_bl[cl_m], lam=1.0)
            sc_he = score_pair_loglinear(llr_a[he_m], llr_b[he_m], eta_ae[he_m], eta_be[he_m], fit_ce["theta"])
            sc_hl = score_pair_loglinear(llr_a[hl_m], llr_b[hl_m], eta_al[hl_m], eta_bl[hl_m], fit_cl["theta"])

            # Strict fit_cc replication of Early vs Late J_AB
            fit_fe_j = math.nan
            fit_fl_j = math.nan
            if (
                int(fe_m.sum()) >= 20 and int(fl_m.sum()) >= 20
                and float(p_a[fe_m].sum()) >= 2.0 and float(p_b[fe_m].sum()) >= 2.0
                and float(p_a[fl_m].sum()) >= 2.0 and float(p_b[fl_m].sum()) >= 2.0
            ):
                fit_fe_j = float(fit_pair_loglinear(llr_a[fe_m], llr_b[fe_m], eta_ae[fe_m], eta_be[fe_m], lam=1.0)["j_ab"])
                fit_fl_j = float(fit_pair_loglinear(llr_a[fl_m], llr_b[fl_m], eta_al[fl_m], eta_bl[fl_m], lam=1.0)["j_ab"])

            # Continuous mean_ce slope of per-person held_cc cis dll (using pooled cat_cc J_AB)
            we_h_all = is_held_cc & is_we & obs_ab
            eta_ap, eta_bp = fit_cis_block_marginals(
                llr_a, llr_b, obs_a, obs_b, cov_with_gcov, is_cat_cc & is_we, lam=1.0,
            )
            fit_cp = fit_pair_loglinear(
                llr_a[is_cat_cc & is_we & obs_ab], llr_b[is_cat_cc & is_we & obs_ab],
                eta_ap[is_cat_cc & is_we & obs_ab], eta_bp[is_cat_cc & is_we & obs_ab], lam=1.0,
            )
            sc_hp = score_pair_loglinear(
                llr_a[we_h_all], llr_b[we_h_all], eta_ap[we_h_all], eta_bp[we_h_all], fit_cp["theta"],
            )
            dll_slope = partial_ols_slope(sc_hp["dll_vec"], time_kyr[we_h_all], cov_with_gcov[we_h_all])

            lc_s2b_rows.append({
                "vid": vid,
                "chrom": chrom,
                "bp_start": bp_s,
                "bp_end": bp_e,
                "span_cm": round(span_cm, 4),
                "tv_per_100kb": round(tv_100, 3),
                "cm_per_mb": round(cm_mb, 4),
                "pericentromeric": peri,
                "loci": loci_hit,
                "t_cat_we": reg_out_lc["WE"]["clean"]["pat_t_cat"],
                "t_held_we": reg_out_lc["WE"]["clean"]["pat_t_held"],
                "j_cat_early": round(float(fit_ce["j_ab"]), 4),
                "j_cat_late": round(float(fit_cl["j_ab"]), 4),
                "j_held_early": round(float(fit_he["j_ab"]), 4),
                "j_held_late": round(float(fit_hl["j_ab"]), 4),
                "delta_j_held": round(float(fit_hl["j_ab"] - fit_he["j_ab"]), 4),
                "delta_j_cat": round(float(fit_cl["j_ab"] - fit_ce["j_ab"]), 4),
                "delta_j_fit": round(float(fit_fl_j - fit_fe_j), 4) if (math.isfinite(fit_fe_j) and math.isfinite(fit_fl_j)) else None,
                "mean_dll_held_early": round(float(sc_he["mean_dll"]), 6),
                "mean_dll_held_late": round(float(sc_hl["mean_dll"]), 6),
                "delta_mean_dll_held": round(float(sc_hl["mean_dll"] - sc_he["mean_dll"]), 6),
                "dll_time_t_held": round(float(dll_slope["t"]), 4),
                "n_held_early": int(he_m.sum()),
                "n_held_late": int(hl_m.sum()),
            })

        # S3: Pooled global disjoint A vs B cis-hitchhiking & Z_A=2 homozygote phase-pinning
        eta_ag, eta_bg = fit_cis_block_marginals(
            llr_a, llr_b, obs_a, obs_b, cov_with_gcov, is_cat_cc, lam=1.0,
        )
        cat_j = is_cat_cc & obs_ab
        held_j = is_held_cc & obs_ab
        fit_j = is_fit_cc & obs_ab
        if int(cat_j.sum()) >= 80 and float(p_a[cat_j].sum()) >= 6.0 and float(p_b[cat_j].sum()) >= 6.0:
            fit_cg = fit_pair_loglinear(llr_a[cat_j], llr_b[cat_j], eta_ag[cat_j], eta_bg[cat_j], lam=1.0)
            sc_hg = score_pair_loglinear(llr_a[held_j], llr_b[held_j], eta_ag[held_j], eta_bg[held_j], fit_cg["theta"])
            sc_fg = score_pair_loglinear(llr_a[fit_j], llr_b[fit_j], eta_ag[fit_j], eta_bg[fit_j], fit_cg["theta"])
            ht_g = heldout_pair_score_test(llr_a[held_j], llr_b[held_j], eta_ag[held_j], eta_bg[held_j], lam=1.0)

            cf_b = (pe_b["draws_clean"] >= 0).mean(axis=1).astype(np.float64)
            cov_b_full = np.column_stack([cov_base, cf_b])
            r_ezb_held = np.zeros(n_all, dtype=np.float64)
            if int(held_j.sum()) >= 25:
                r_ezb_held[held_j] = residualize_vector(ez_b[held_j], cov_b_full[held_j])
            pin_lc = dosage_phase_pinning_stats(
                pa_z0[is_held_cc], pa_z1[is_held_cc], pa_z2[is_held_cc],
                r_ezb_held[is_held_cc], obs_ab[is_held_cc], thresh=0.80,
            )
            z2_lc_held = np.where(held_j & (pa_z2 >= 0.80) & (p_b >= 0.80))[0]
            z2_lc_span = float(st.mean_ce[z2_lc_held].max() - st.mean_ce[z2_lc_held].min()) if len(z2_lc_held) >= 2 else 0.0

            lc_s3_rows.append({
                "vid": vid,
                "chrom": chrom,
                "bp_start": bp_s,
                "bp_end": bp_e,
                "span_bp": span_bp,
                "span_cm": round(span_cm, 4),
                "n_parts": int(len(parts)),
                "tv_per_100kb": round(tv_100, 3),
                "cm_per_mb": round(cm_mb, 4),
                "pericentromeric": peri,
                "loci": loci_hit,
                "j_cat": round(float(fit_cg["j_ab"]), 4),
                "dll_held": round(float(sc_hg["dll"]), 4),
                "mean_dll_held": round(float(sc_hg["mean_dll"]), 6),
                "dll_fit": round(float(sc_fg["dll"]), 4),
                "j_held": round(float(ht_g["j_held"]), 4),
                "z_j_held": round(float(ht_g["z_j_held"]), 3),
                "n_held_z2_pinned": int(len(z2_lc_held)),
                "held_z2_span_yr": round(z2_lc_span, 1),
                "pinning_held": pin_lc,
            })

    return {
        "chrom": chrom,
        "elapsed_s": round(time.time() - t0, 2),
        "bins": bins_out,
        "rare_clusters": rare_cluster_rows,
        "rare_s2a": rare_s2a_rows,
        "rare_s3": rare_s3_rows,
        "k2": k2_rows,
        "lc_rows": lc_rows,
        "lc_s2b": lc_s2b_rows,
        "lc_s3": lc_s3_rows,
    }


def _aggregate_s1(
    all_bins: list[dict[str, Any]],
    all_clusters: list[dict[str, Any]],
    all_lcs: list[dict[str, Any]],
) -> dict[str, Any]:
    """Module S1: Confound-stratified enrichment across Tier A, Tier B (uninspected), and subsets."""
    # Map clusters and local_combinations to 500kb bins by overlap
    cl_by_ch: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for cl in all_clusters:
        cl_by_ch[cl["chrom"]].append(cl)
    lc_by_ch: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for lc in all_lcs:
        lc_by_ch[lc["chrom"]].append(lc)

    n_bins = len(all_bins)
    tv_arr = np.array([b["tv_per_100kb"] for b in all_bins], dtype=np.float64)
    cm_arr = np.array([b["cm_per_mb"] for b in all_bins], dtype=np.float64)
    peri_arr = np.array([b["pericentromeric"] for b in all_bins], dtype=np.int64)

    q_tv = np.digitize(tv_arr, np.quantile(tv_arr, [0.2, 0.4, 0.6, 0.8])) if n_bins >= 10 else np.zeros(n_bins, dtype=int)
    q_cm = np.digitize(cm_arr, np.quantile(cm_arr, [0.2, 0.4, 0.6, 0.8])) if n_bins >= 10 else np.zeros(n_bins, dtype=int)
    strata = peri_arr * 100 + q_tv * 10 + q_cm

    # Compute per-bin observables
    has_lc = np.zeros(n_bins, dtype=np.float64)
    lc_max_z = np.zeros(n_bins, dtype=np.float64)
    lc_max_abs_t = np.zeros(n_bins, dtype=np.float64)
    has_rc3 = np.zeros(n_bins, dtype=np.float64)
    rc_max_m = np.zeros(n_bins, dtype=np.float64)
    rc_max_pairs = np.zeros(n_bins, dtype=np.float64)
    has_k2 = np.zeros(n_bins, dtype=np.float64)

    for i, b in enumerate(all_bins):
        ch, bs, be = b["chrom"], b["start_bp"], b["end_bp"]
        lcs_ov = [lc for lc in lc_by_ch[ch] if lc["bp_end"] >= bs and lc["bp_start"] <= be]
        if lcs_ov:
            has_lc[i] = 1.0
            lc_max_z[i] = max(lc["min_z"] for lc in lcs_ov)
            lc_max_abs_t[i] = max(abs(lc["regimes"]["WE"]["clean"]["pat_t_held"]) for lc in lcs_ov)
        cls_ov = [cl for cl in cl_by_ch[ch] if cl["bp_end"] >= bs and cl["bp_start"] <= be]
        if cls_ov:
            rc_max_m[i] = max(cl["n_markers"] for cl in cls_ov)
            rc_max_pairs[i] = max(cl["n_pairs"] for cl in cls_ov)
            if any(cl["n_markers"] >= 3 for cl in cls_ov):
                has_rc3[i] = 1.0
            if any(cl["k_haps"] == 2 for cl in cls_ov):
                has_k2[i] = 1.0

    metrics = {
        "has_lc": has_lc,
        "lc_max_min_z": lc_max_z,
        "lc_max_abs_t_held_we": lc_max_abs_t,
        "has_rare_m3": has_rc3,
        "rare_max_markers": rc_max_m,
        "rare_max_pairs": rc_max_pairs,
        "has_k2_bridge": has_k2,
    }

    def bins_for(loci_sub: list[tuple[str, str, str, int, int, int]], pad: int) -> np.ndarray:
        m = np.zeros(n_bins, dtype=bool)
        for i, b in enumerate(all_bins):
            ch, bs, be = b["chrom"], b["start_bp"], b["end_bp"]
            for _, _, _, lch, ls, le in loci_sub:
                if lch == ch and be >= ls - pad and bs <= le + pad:
                    m[i] = True
                    break
        return m

    all_loci_list = list(BENCHMARK_LOCI)
    tier_a = [x for x in BENCHMARK_LOCI if x[1] == "tier_a"]
    tier_a_no_epas1 = [x for x in tier_a if x[0] != "EPAS1/TMEM247"]
    tier_b = [x for x in BENCHMARK_LOCI if x[1] == "tier_b"]
    tier_a_sweeps = [x for x in tier_a if x[2] == "sweep"]
    tier_a_archaic = [x for x in tier_a if x[2] == "archaic"]

    bg_mask_100 = ~bins_for(all_loci_list, LOCUS_PAD_BP)
    bg_mask_150 = ~bins_for(all_loci_list, LOCUS_PAD_SENS_BP)

    tiers_out: dict[str, Any] = {}
    for label, sub, pad, bg in (
        ("all_benchmark_100kb", all_loci_list, LOCUS_PAD_BP, bg_mask_100),
        ("tier_a_canonical_100kb", tier_a, LOCUS_PAD_BP, bg_mask_100),
        ("tier_a_excl_epas1_100kb", tier_a_no_epas1, LOCUS_PAD_BP, bg_mask_100),
        ("tier_a_sweeps_100kb", tier_a_sweeps, LOCUS_PAD_BP, bg_mask_100),
        ("tier_a_archaic_100kb", tier_a_archaic, LOCUS_PAD_BP, bg_mask_100),
        ("tier_b_uninspected_100kb", tier_b, LOCUS_PAD_BP, bg_mask_100),
        ("tier_b_uninspected_150kb", tier_b, LOCUS_PAD_SENS_BP, bg_mask_150),
    ):
        tmask = bins_for(sub, pad)
        tiers_out[label] = stratified_enrichment_test(
            strata, tmask, bg, metrics, n_draws=999, seed_token=f"sweeps:s1:{label}",
        )

    # Build per-locus inventory for Tier A and Tier B (strictly uninspected) so every hit and miss is visible
    def _build_inv(loci_list: list[tuple[str, str, str, int, int, int]]) -> list[dict[str, Any]]:
        inv = []
        for name, tier, cat, lch, ls, le in loci_list:
            lcs_ov = [lc for lc in lc_by_ch[lch] if lc["bp_end"] >= ls - LOCUS_PAD_BP and lc["bp_start"] <= le + LOCUS_PAD_BP]
            cls_ov = [cl for cl in cl_by_ch[lch] if cl["bp_end"] >= ls - LOCUS_PAD_BP and cl["bp_start"] <= le + LOCUS_PAD_BP]
            inv.append({
                "locus": name,
                "tier": tier,
                "category": cat,
                "chrom": lch,
                "start_bp": ls,
                "end_bp": le,
                "n_lc": len(lcs_ov),
                "top_lc_min_z": round(max((lc["min_z"] for lc in lcs_ov), default=0.0), 3),
                "top_lc_t_held_we": round(max((abs(lc["regimes"]["WE"]["clean"]["pat_t_held"]) for lc in lcs_ov), default=0.0), 3),
                "n_rare_clusters": len(cls_ov),
                "max_rare_markers": max((cl["n_markers"] for cl in cls_ov), default=0),
                "max_rare_pairs": max((cl["n_pairs"] for cl in cls_ov), default=0),
                "has_k2": any(cl["k_haps"] == 2 for cl in cls_ov),
            })
        return inv

    return {
        "n_bins": n_bins,
        "n_loci_total": len(BENCHMARK_LOCI),
        "n_loci_tier_a": len(tier_a),
        "n_loci_tier_b_uninspected": len(tier_b),
        "masked_exclusions": ["chr6:25-35Mb (MHC/HLA, HFE)", "chr8:7-13Mb (8p23 inversion)"],
        "tiers": tiers_out,
        "tier_a_inventory": _build_inv(tier_a),
        "tier_b_inventory": _build_inv(tier_b),
    }


def _aggregate_s2a(
    rows: list[dict[str, Any]],
    layer: str,
) -> dict[str, Any]:
    """Module S2a: Multi-locus vs BestConstitSNP / AdditiveSNP / MatchedSingleSNP on held_cc & fit_cc."""
    out: dict[str, Any] = {}
    for scope in ("WE", "EE"):
        out[scope] = {}
        for rg in ("clean", "err_1.0%", "mask_50%"):
            pvals_cat = [r["regimes"][scope][rg]["pat_p_cat"] for r in rows]
            qvals_cat = _bh_fdr(pvals_cat)
            # Nominate strictly on cat_cc: BH-FDR < 0.05 and |t_cat| >= 3.0
            nom_all = [
                (r, qvals_cat[i]) for i, r in enumerate(rows)
                if qvals_cat[i] < 0.05 and abs(r["regimes"][scope][rg]["pat_t_cat"]) >= 3.0
            ]
            nom_rise = [
                (r, q) for r, q in nom_all if r["regimes"][scope][rg]["pat_t_cat"] >= 3.0
            ]

            def eval_subset(sub: list[tuple[dict[str, Any], float]], tag: str) -> dict[str, Any]:
                if not sub:
                    return {"n_nominated": 0}
                chroms = np.array([r["chrom"] for r, _ in sub], dtype=np.int64)
                pat_sh, best_sh, add_sh, neu_sh = [], [], [], []
                pat_sf, best_sf, add_sf = [], [], []
                pat_r2, best_r2, add_r2 = [], [], []
                rep_p05 = {"pattern": 0, "best_snp": 0, "additive_snp": 0}
                same_sign = {"pattern": 0, "best_snp": 0, "additive_snp": 0}

                for r, _ in sub:
                    m = r["regimes"][scope][rg]
                    s_pat = 1.0 if m["pat_t_cat"] >= 0.0 else -1.0
                    s_best = 1.0 if m["best_t_cat"] >= 0.0 else -1.0
                    s_add = 1.0 if m["add_t_cat"] >= 0.0 else -1.0
                    s_neu = 1.0 if m["neu_t_cat"] >= 0.0 else -1.0

                    tp_h = s_pat * m["pat_t_held"]
                    tb_h = s_best * m["best_t_held"]
                    ta_h = s_add * m["add_t_held"]
                    tn_h = s_neu * m["neu_t_held"]
                    pat_sh.append(tp_h); best_sh.append(tb_h); add_sh.append(ta_h); neu_sh.append(tn_h)

                    pat_sf.append(s_pat * m["pat_t_fit"])
                    best_sf.append(s_best * m["best_t_fit"])
                    add_sf.append(s_add * m["add_t_fit"])

                    pat_r2.append(m["pat_r2_held"])
                    best_r2.append(m["best_r2_held"])
                    add_r2.append(m["add_r2_held"])

                    if tp_h > 0: same_sign["pattern"] += 1
                    if tb_h > 0: same_sign["best_snp"] += 1
                    if ta_h > 0: same_sign["additive_snp"] += 1
                    if tp_h > 0 and (m["pat_p_held"] / 2.0) < 0.05: rep_p05["pattern"] += 1
                    if tb_h > 0 and (m["best_p_held"] / 2.0) < 0.05: rep_p05["best_snp"] += 1
                    if ta_h > 0 and (m["add_p_held"] / 2.0) < 0.05: rep_p05["additive_snp"] += 1

                p_a = np.array(pat_sh); b_a = np.array(best_sh); a_a = np.array(add_sh); n_a = np.array(neu_sh)
                pf_a = np.array(pat_sf); bf_a = np.array(best_sf); af_a = np.array(add_sf)
                n_s = len(sub)
                return {
                    "n_nominated": n_s,
                    "mean_signed_t_held": {
                        "pattern": round(float(p_a.mean()), 4),
                        "best_constit_snp": round(float(b_a.mean()), 4),
                        "additive_snp": round(float(a_a.mean()), 4),
                        "matched_neutral_snp": round(float(n_a.mean()), 4),
                    },
                    "mean_signed_t_fit": {
                        "pattern": round(float(pf_a.mean()), 4),
                        "best_constit_snp": round(float(bf_a.mean()), 4),
                        "additive_snp": round(float(af_a.mean()), 4),
                    },
                    "mean_partial_r2_held": {
                        "pattern": round(float(np.mean(pat_r2)), 6),
                        "best_constit_snp": round(float(np.mean(best_r2)), 6),
                        "additive_snp": round(float(np.mean(add_r2)), 6),
                    },
                    "same_sign_held": {k: f"{v}/{n_s} ({100.0 * v / n_s:.1f}%)" for k, v in same_sign.items()},
                    "rep_onesided_p05_held": {k: f"{v}/{n_s} ({100.0 * v / n_s:.1f}%)" for k, v in rep_p05.items()},
                    "pattern_vs_best_snp_held": block_sign_flip_test(
                        p_a - b_a, chroms, n_perm=999, seed_token=f"s2a:{layer}:{scope}:{rg}:{tag}:best_h",
                    ),
                    "pattern_vs_best_snp_fit": block_sign_flip_test(
                        pf_a - bf_a, chroms, n_perm=999, seed_token=f"s2a:{layer}:{scope}:{rg}:{tag}:best_f",
                    ),
                    "pattern_vs_additive_held": block_sign_flip_test(
                        p_a - a_a, chroms, n_perm=999, seed_token=f"s2a:{layer}:{scope}:{rg}:{tag}:add_h",
                    ),
                    "pattern_vs_additive_fit": block_sign_flip_test(
                        pf_a - af_a, chroms, n_perm=999, seed_token=f"s2a:{layer}:{scope}:{rg}:{tag}:add_f",
                    ),
                    "pattern_vs_matched_neutral_held": block_sign_flip_test(
                        p_a - n_a, chroms, n_perm=999, seed_token=f"s2a:{layer}:{scope}:{rg}:{tag}:neu_h",
                    ),
                }

            # Also evaluate across ALL patterns (unfiltered, using |t_held| and signed_t_held) for power-neutral view
            all_pair = [(r, qvals_cat[i]) for i, r in enumerate(rows)]
            res_rg: dict[str, Any] = {
                "nominated_all": eval_subset(nom_all, "nom_all"),
                "nominated_rising": eval_subset(nom_rise, "nom_rise"),
                "all_patterns_unfiltered": eval_subset(all_pair, "all_unfilt"),
            }
            if rg == "clean":
                id_k = "vid" if layer == "lc" else "hap_id"
                dossiers = []
                for r, qv in sorted(nom_all, key=lambda x: (-abs(x[0]["regimes"][scope]["clean"]["pat_t_cat"]), x[0][id_k]))[:40]:
                    m = r["regimes"][scope]["clean"]
                    dossiers.append({
                        "id": r[id_k],
                        "chrom": r["chrom"],
                        "bp_start": r["bp_start"],
                        "bp_end": r["bp_end"],
                        "loci": r["loci"],
                        "q_cat": round(float(qv), 6),
                        "pat_t_cat": m["pat_t_cat"],
                        "pat_t_held": m["pat_t_held"],
                        "pat_t_fit": m["pat_t_fit"],
                        "best_t_held": m["best_t_held"],
                        "add_t_held": m["add_t_held"],
                    })
                res_rg["nominated_dossiers_clean"] = dossiers
            out[scope][rg] = res_rg
    return out


def _aggregate_s2b(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Module S2b: Frequency-invariant cis-coupling retention ΔJ_AB(Late - Early) at sweeps vs matched neutral."""
    n = len(rows)
    if n < 10:
        return {"n_eligible": n}
    dj_held = np.array([r["delta_j_held"] for r in rows], dtype=np.float64)
    je_held = np.array([r["j_held_early"] for r in rows], dtype=np.float64)
    jl_held = np.array([r["j_held_late"] for r in rows], dtype=np.float64)
    ddll = np.array([r["delta_mean_dll_held"] for r in rows], dtype=np.float64)
    dll_t = np.array([r["dll_time_t_held"] for r in rows], dtype=np.float64)
    t_cat = np.array([r["t_cat_we"] for r in rows], dtype=np.float64)
    span = np.array([r["span_cm"] for r in rows], dtype=np.float64)
    dens = np.array([r["tv_per_100kb"] for r in rows], dtype=np.float64)
    rec = np.array([r["cm_per_mb"] for r in rows], dtype=np.float64)
    has_locus = np.array([len(r["loci"]) > 0 for r in rows], dtype=bool)
    chroms = np.array([r["chrom"] for r in rows], dtype=np.int64)

    # Stratify by (span_bin, rec_quartile, dens_quartile) for matched neutral resampling
    span_bin = (span > 1.0).astype(int) + (span > 1.5).astype(int)
    q_r = np.digitize(rec, np.quantile(rec, [0.25, 0.50, 0.75]))
    q_d = np.digitize(dens, np.quantile(dens, [0.25, 0.50, 0.75]))
    strata = span_bin * 100 + q_r * 10 + q_d

    rising = t_cat >= 2.0
    falling = t_cat <= -2.0
    neutral_pool = (np.abs(t_cat) < 1.5) & (~has_locus)
    if int(neutral_pool.sum()) < 20:
        neutral_pool = np.abs(t_cat) < 1.5

    # Also build covariate-adjusted ΔJ_AB controlling for J_held_early and span_cm
    ols_dj = ols_confound_residualize(dj_held, np.column_stack([je_held, span, np.log(np.maximum(rec, 1e-3))]))
    dj_adj = ols_dj["residuals"]

    metrics = {
        "delta_j_held": dj_held,
        "delta_j_held_adj_early_span": dj_adj,
        "delta_mean_dll_held": ddll,
        "dll_time_t_held": dll_t,
    }
    # Add fit_cc delta_j where finite
    dj_fit = np.array([math.nan if r["delta_j_fit"] is None else r["delta_j_fit"] for r in rows], dtype=np.float64)
    metrics["delta_j_fit"] = dj_fit

    # Continuous correlation across all eligible LCs: does t_cat predict delta_j_held beyond J_early + span?
    cont_cov = np.column_stack([je_held, span, np.log(np.maximum(rec, 1e-3)), np.log(np.maximum(dens, 0.5))])
    cont_ols = partial_ols_slope(dj_held, t_cat, cont_cov)
    cont_dll = partial_ols_slope(dll_t, t_cat, cont_cov)

    named_loci_rows = [
        {k: r[k] for k in (
            "vid", "chrom", "bp_start", "bp_end", "span_cm", "loci",
            "t_cat_we", "t_held_we", "j_held_early", "j_held_late", "delta_j_held",
            "delta_j_fit", "delta_mean_dll_held", "dll_time_t_held",
        )}
        for r in rows if r["loci"]
    ]
    named_loci_rows.sort(key=lambda x: (-x["t_cat_we"], x["vid"]))

    rising_dossiers = [
        {k: r[k] for k in (
            "vid", "chrom", "bp_start", "bp_end", "span_cm", "loci",
            "t_cat_we", "t_held_we", "j_held_early", "j_held_late", "delta_j_held",
            "delta_j_fit", "delta_mean_dll_held", "dll_time_t_held",
        )}
        for r in rows if r["t_cat_we"] >= 2.0
    ]
    rising_dossiers.sort(key=lambda x: (-x["t_cat_we"], x["vid"]))

    return {
        "n_eligible": n,
        "overall_j_held_early_mean": round(float(je_held.mean()), 4),
        "overall_j_held_late_mean": round(float(jl_held.mean()), 4),
        "overall_delta_j_held": block_sign_flip_test(dj_held, chroms, n_perm=999, seed_token="s2b:overall_dj"),
        "overall_delta_mean_dll": block_sign_flip_test(ddll, chroms, n_perm=999, seed_token="s2b:overall_ddll"),
        "continuous_tcat_predicts_delta_j": {k: (round(float(v), 6) if math.isfinite(v) else None) if isinstance(v, float) else v for k, v in cont_ols.items()},
        "continuous_tcat_predicts_dll_time_t": {k: (round(float(v), 6) if math.isfinite(v) else None) if isinstance(v, float) else v for k, v in cont_dll.items()},
        "group_counts": {
            "rising_tcat_ge2": int(rising.sum()),
            "falling_tcat_le_neg2": int(falling.sum()),
            "sweep_overlap": int(has_locus.sum()),
            "neutral_pool": int(neutral_pool.sum()),
        },
        "rising_vs_matched_neutral": stratified_enrichment_test(
            strata, rising, neutral_pool, metrics, n_draws=999, seed_token="s2b:rising_vs_neutral",
        ),
        "falling_vs_matched_neutral": stratified_enrichment_test(
            strata, falling, neutral_pool, metrics, n_draws=999, seed_token="s2b:falling_vs_neutral",
        ),
        "sweep_overlap_vs_matched_neutral": stratified_enrichment_test(
            strata, has_locus, neutral_pool, metrics, n_draws=999, seed_token="s2b:sweep_vs_neutral",
        ),
        "rising_dossiers": rising_dossiers,
        "named_benchmark_overlaps": named_loci_rows,
    }


def _aggregate_s3(rare_s3: list[dict[str, Any]], lc_s3: list[dict[str, Any]]) -> dict[str, Any]:
    """Module S3: Genome-wide disjoint cis-hitchhiking and Z=2 homozygote phase-pinning."""
    def summarize_layer(rows: list[dict[str, Any]], id_key: str, tag: str) -> dict[str, Any]:
        n = len(rows)
        if n == 0:
            return {"n_eligible": 0}
        dll_h = np.array([r["dll_held"] for r in rows], dtype=np.float64)
        dll_f = np.array([r["dll_fit"] for r in rows], dtype=np.float64)
        zj = np.array([r["z_j_held"] for r in rows], dtype=np.float64)
        chroms = np.array([r["chrom"] for r in rows], dtype=np.int64)
        replicated = [r for r in rows if r["dll_held"] > 0.0 and r["dll_fit"] > 0.0 and r["j_held"] > 0.0 and r["z_j_held"] >= 2.5]

        # Posterior-weighted dosage phase pinning across all eligible loci (mass_z2 >= 2, mass_z1 >= 5, mass_z0 >= 10)
        w_elig = [
            r for r in rows
            if r["pinning_held"]["mass_z2"] >= 2.0
            and r["pinning_held"]["mass_z1"] >= 5.0
            and r["pinning_held"]["mass_z0"] >= 10.0
            and r["pinning_held"]["wdelta_2_vs_1"] is not None
        ]
        w_d21 = np.array([r["pinning_held"]["wdelta_2_vs_1"] for r in w_elig], dtype=np.float64)
        w_d10 = np.array([r["pinning_held"]["wdelta_1_vs_0"] for r in w_elig], dtype=np.float64)
        w_ch = np.array([r["chrom"] for r in w_elig], dtype=np.int64)
        w_mono = sum(1 for r in w_elig if r["pinning_held"]["w_monotonic"])

        # Strict hard-thresholded P(Z=2) >= 0.80 pinning (n_z2 >= 3, n_z1 >= 5, n_z0 >= 20)
        h_elig = [
            r for r in rows
            if r["pinning_held"]["n_z2"] >= 3
            and r["pinning_held"]["n_z1"] >= 5
            and r["pinning_held"]["n_z0"] >= 20
            and r["pinning_held"]["delta_2_vs_1"] is not None
        ]
        h_d21 = np.array([r["pinning_held"]["delta_2_vs_1"] for r in h_elig], dtype=np.float64)
        h_d10 = np.array([r["pinning_held"]["delta_1_vs_0"] for r in h_elig], dtype=np.float64)
        h_ch = np.array([r["chrom"] for r in h_elig], dtype=np.int64)
        h_mono = sum(1 for r in h_elig if r["pinning_held"]["monotonic"])

        # Exploratory lower-mass posterior-weighted pinning (for rare haplotypes where global pi^2 yields mass_z2 < 2)
        wl_elig = [
            r for r in rows
            if r["pinning_held"]["mass_z2"] >= 0.25
            and r["pinning_held"]["mass_z1"] >= 10.0
            and r["pinning_held"]["mass_z0"] >= 20.0
            and r["pinning_held"]["wdelta_2_vs_1"] is not None
        ]
        wl_d21 = np.array([r["pinning_held"]["wdelta_2_vs_1"] for r in wl_elig], dtype=np.float64)
        wl_d10 = np.array([r["pinning_held"]["wdelta_1_vs_0"] for r in wl_elig], dtype=np.float64)
        wl_ch = np.array([r["chrom"] for r in wl_elig], dtype=np.int64)
        wl_mono = sum(
            1 for r in wl_elig
            if (r["pinning_held"]["wdelta_2_vs_1"] or 0.0) > 0.0
            and (r["pinning_held"]["wdelta_1_vs_0"] or 0.0) > 0.0
        )

        top_cis = sorted(replicated, key=lambda r: (-r["dll_held"], r[id_key]))[:25]
        top_z2 = sorted(
            [r for r in rows if r["held_z2_span_yr"] >= 2000.0 or r["pinning_held"]["n_z2"] >= 3],
            key=lambda r: (-r["held_z2_span_yr"], -r["dll_held"], r[id_key]),
        )[:25]
        named_s3 = sorted([r for r in rows if r["loci"]], key=lambda r: (-r["dll_held"], r[id_key]))
        return {
            "n_eligible": n,
            "n_replicated_cis": len(replicated),
            "total_dll_held": round(float(dll_h.sum()), 2),
            "total_dll_fit": round(float(dll_f.sum()), 2),
            "dll_held_test": block_sign_flip_test(dll_h, chroms, n_perm=999, seed_token=f"s3:{tag}:dll_h"),
            "dll_fit_test": block_sign_flip_test(dll_f, chroms, n_perm=999, seed_token=f"s3:{tag}:dll_f"),
            "median_z_j_held": round(float(np.median(zj)), 3),
            "posterior_weighted_pinning": {
                "n_eligible": len(w_elig),
                "n_monotonic": int(w_mono),
                "frac_monotonic": round(w_mono / len(w_elig), 4) if w_elig else None,
                "delta_2_vs_1_test": block_sign_flip_test(w_d21, w_ch, n_perm=999, seed_token=f"s3:{tag}:wd21"),
                "delta_1_vs_0_test": block_sign_flip_test(w_d10, w_ch, n_perm=999, seed_token=f"s3:{tag}:wd10"),
            },
            "exploratory_low_mass_pinning": {
                "n_eligible": len(wl_elig),
                "n_monotonic": int(wl_mono),
                "frac_monotonic": round(wl_mono / len(wl_elig), 4) if wl_elig else None,
                "delta_2_vs_1_test": block_sign_flip_test(wl_d21, wl_ch, n_perm=999, seed_token=f"s3:{tag}:wld21"),
                "delta_1_vs_0_test": block_sign_flip_test(wl_d10, wl_ch, n_perm=999, seed_token=f"s3:{tag}:wld10"),
            },
            "hard_z2_pinning": {
                "n_eligible": len(h_elig),
                "n_monotonic": int(h_mono),
                "frac_monotonic": round(h_mono / len(h_elig), 4) if h_elig else None,
                "delta_2_vs_1_test": block_sign_flip_test(h_d21, h_ch, n_perm=999, seed_token=f"s3:{tag}:hd21"),
                "delta_1_vs_0_test": block_sign_flip_test(h_d10, h_ch, n_perm=999, seed_token=f"s3:{tag}:hd10"),
            },
            "n_held_z2_span_ge2000yr": sum(1 for r in rows if r["held_z2_span_yr"] >= 2000.0),
            "top_replicated_cis": top_cis,
            "top_z2_phase_pinned": top_z2,
            "named_benchmark_s3": named_s3,
        }

    return {
        "rare_pair_disjoint_subblocks": summarize_layer(rare_s3, "cluster_id", "rare"),
        "local_combination_endpoints": summarize_layer(lc_s3, "vid", "lc"),
    }


def _aggregate_s4(
    all_clusters: list[dict[str, Any]],
    all_lcs: list[dict[str, Any]],
    all_k2: list[dict[str, Any]],
) -> dict[str, Any]:
    """Module S4: Confound OLS decomposition and K=2 bridged-cluster exclusivity audit."""
    # Rare clusters confound OLS
    rc_x = np.column_stack([
        np.log(np.maximum([r["tv_per_100kb"] for r in all_clusters], 0.5)),
        np.log(np.maximum([r["cm_per_mb"] for r in all_clusters], 1e-3)),
        np.array([r["pericentromeric"] for r in all_clusters], dtype=np.float64),
        np.array([r["mean_ref_maf"] for r in all_clusters], dtype=np.float64),
    ])
    cov_names = ["log_tv_per_100kb", "log_cm_per_mb", "pericentromeric", "mean_ref_maf"]
    y_pairs = np.log1p(np.array([r["n_pairs"] for r in all_clusters], dtype=np.float64))
    y_markers = np.log(np.maximum([r["n_markers"] for r in all_clusters], 1.0))
    y_span = np.log1p(np.array([r["span_bp"] for r in all_clusters], dtype=np.float64))

    ols_pairs = ols_confound_residualize(y_pairs, rc_x)
    ols_markers = ols_confound_residualize(y_markers, rc_x)
    ols_span = ols_confound_residualize(y_span, rc_x)

    # Raw vs confound-residualized ranks for rare clusters
    raw_order = np.argsort(-y_pairs)
    raw_rank = {int(idx): rnk + 1 for rnk, idx in enumerate(raw_order.tolist())}
    res_order = np.argsort(-ols_pairs["z_residuals"])
    res_rank = {int(idx): rnk + 1 for rnk, idx in enumerate(res_order.tolist())}

    top_resid_rc = []
    for idx in res_order[:25].tolist():
        r = all_clusters[idx]
        top_resid_rc.append({
            **r,
            "raw_pair_rank": raw_rank[idx],
            "resid_pair_rank": res_rank[idx],
            "z_resid_pairs": round(float(ols_pairs["z_residuals"][idx]), 3),
            "z_resid_markers": round(float(ols_markers["z_residuals"][idx]), 3),
        })

    # Named benchmark locus raw vs residualized rank comparison
    named_rc_ranks = []
    for idx, r in enumerate(all_clusters):
        if r["loci"] and (r["n_markers"] >= 5 or r["n_pairs"] >= 6 or r["k_haps"] == 2):
            named_rc_ranks.append({
                "cluster_id": r["cluster_id"],
                "loci": r["loci"],
                "chrom": r["chrom"],
                "bp_start": r["bp_start"],
                "bp_end": r["bp_end"],
                "n_markers": r["n_markers"],
                "n_pairs": r["n_pairs"],
                "k_haps": r["k_haps"],
                "tv_per_100kb": r["tv_per_100kb"],
                "cm_per_mb": r["cm_per_mb"],
                "pericentromeric": r["pericentromeric"],
                "raw_pair_rank": raw_rank[idx],
                "resid_pair_rank": res_rank[idx],
                "z_resid_pairs": round(float(ols_pairs["z_residuals"][idx]), 3),
            })
    named_rc_ranks.sort(key=lambda x: (x["resid_pair_rank"], x["cluster_id"]))

    # Local combinations confound OLS
    lc_x = np.column_stack([
        np.log(np.maximum([r["tv_per_100kb"] for r in all_lcs], 0.5)),
        np.log(np.maximum([r["cm_per_mb"] for r in all_lcs], 1e-3)),
        np.array([r["pericentromeric"] for r in all_lcs], dtype=np.float64),
        np.array([r["mean_ref_maf"] for r in all_lcs], dtype=np.float64),
    ])
    y_minz = np.array([r["min_z"] for r in all_lcs], dtype=np.float64)
    y_lct = np.array([abs(r["regimes"]["WE"]["clean"]["pat_t_held"]) for r in all_lcs], dtype=np.float64)
    ols_minz = ols_confound_residualize(y_minz, lc_x)
    ols_lct = ols_confound_residualize(y_lct, lc_x)

    def _compact_ols(o: dict[str, Any]) -> dict[str, Any]:
        return {
            "n": o["n"],
            "r2": round(o["r2"], 4),
            "adj_r2": round(o["adj_r2"], 4),
            "std_betas": {k: round(v, 4) for k, v in zip(cov_names, o["std_betas"])},
            "t_stats": {k: round(v, 2) for k, v in zip(cov_names, o["t_stats"])},
        }

    # K=2 audit summary
    k2_counts_held = Counter(r["held_cc"]["class"] for r in all_k2)
    k2_counts_fit = Counter(r["fit_cc"]["class"] for r in all_k2)
    k2_divergent = [r for r in all_k2 if r["held_cc"]["class"] == "divergent_exclusive"]
    k2_divergent.sort(key=lambda r: (r["held_cc"]["r_pc10"], -r["n_pairs"], r["cluster_id"]))

    return {
        "rare_cluster_confound_ols": {
            "log1p_n_pairs": _compact_ols(ols_pairs),
            "log_n_markers": _compact_ols(ols_markers),
            "log1p_span_bp": _compact_ols(ols_span),
            "top_25_residualized_outliers": top_resid_rc,
            "named_benchmark_ranks": named_rc_ranks,
        },
        "local_combination_confound_ols": {
            "min_z": _compact_ols(ols_minz),
            "abs_t_held_we": _compact_ols(ols_lct),
        },
        "k2_bridged_audit": {
            "n_total": len(all_k2),
            "classes_held_cc": dict(sorted(k2_counts_held.items())),
            "classes_fit_cc": dict(sorted(k2_counts_fit.items())),
            "n_distinct_peak_regions_held": sum(1 for r in all_k2 if r["held_cc"].get("distinct_peak_regions")),
            "divergent_exclusive_dossiers": k2_divergent,
        },
    }


def run_audit(args: argparse.Namespace) -> dict[str, Any]:
    global _STATE
    t0 = time.time()
    if not 1 <= args.workers <= 12:
        raise ValueError("Expected 1..12 workers")

    # Verify design file pin
    design_digest = sha256(DESIGN_FILE.read_bytes()).hexdigest()
    if design_digest != DESIGN_SHA256:
        raise ValueError(f"SWEEPS_DESIGN.md SHA-256 mismatch: expected {DESIGN_SHA256}, got {design_digest}")

    chroms = list(CHROMS)
    if args.chroms:
        chroms = sorted({int(x.strip()) for x in args.chroms.split(",") if x.strip()})

    print(f"[{time.time()-t0:.1f}s] Loading frozen atlas-catalog and panel inputs...", flush=True)
    data = load_catalog(args.store, args.panel_dir, args.release_dir, load_incidences=False)
    store, packed, tv = data.store, data.packed, data.tv
    cohort = data.cohort
    members = cohort.members
    all_rows = cohort.panel_rows

    # Build conservative connected-component representatives (zero cross-split kinship leakage)
    first: dict[str, str] = {}
    edges = [(p.genetic_id, first.setdefault(p.family, p.genetic_id)) for p in members]
    roots = related_components(read_intervals(args.release_dir, COLLECTION), edges)
    groups = [roots[p.genetic_id] for p in members]
    cat_groups = {groups[i] for i in cohort.catalog.tolist()}
    ref_groups = {groups[i] for i in cohort.reference.tolist()}

    def pick_cc(indices: np.ndarray, blocked: set[Any]) -> np.ndarray:
        sel: dict[Any, int] = {}
        for i in sorted(indices.tolist(), key=lambda idx: members[idx].master_id):
            g = groups[i]
            if g not in blocked:
                sel.setdefault(g, i)
        return np.array(sorted(sel.values()), dtype=np.int64)

    cat_cc_idx = pick_cc(cohort.catalog, set())
    held_cc_idx = pick_cc(cohort.held_all, cat_groups)
    fit_cc_idx = pick_cc(cohort.fit_only, cat_groups | ref_groups)
    print(
        f"[{time.time()-t0:.1f}s] Connected-component reps: cat_cc={len(cat_cc_idx)}, "
        f"held_cc={len(held_cc_idx)}, fit_cc={len(fit_cc_idx)}",
        flush=True,
    )

    mean_ce = np.array([p.mean_ce for p in members], dtype=np.float64)
    region_id = np.array([p.region(prefer_registry=False) for p in members], dtype=np.int8)
    assay_cat = np.array([p.assay for p in members], dtype=np.int8)
    master_ids = [p.master_id for p in members]
    countries = [p.country(prefer_registry=False) for p in members]
    sites = [(p.registry.get("site") or p.roster.get("site") or "").strip() for p in members]

    patterns = index_patterns(store)
    axes_raw = load_panel_marker_axes(args.panel_dir)
    axes = {
        ch: (np.asarray(ax.positions_bp, dtype=np.int64), cm_a, col_a)
        for ch, (ax, cm_a, col_a) in axes_raw.items()
    }

    # Extract local_combination support stats
    lc_meta_by_vid: dict[str, dict[str, float]] = {}
    for vid, v in sorted(store.vertices.items()):
        if v.builder == "local_combination":
            sup = v.metadata.get("support", {})
            halves = sup.get("halves", [])
            zs = [float(h["z"]) for h in halves if h.get("z") is not None]
            lc_meta_by_vid[vid] = {
                "min_z": min(zs) if zs else 0.0,
                "eff_mass": float(v.eff_mass_fit),
            }

    print(f"[{time.time()-t0:.1f}s] Fitting LOCO PC1..PC10 on reference ({len(cohort.reference)} people)...", flush=True)
    ref_rows = all_rows[cohort.reference]
    loco_suite = fit_loco_pca_suite(packed, tv, ref_rows, chroms)

    _STATE = SweepState(
        packed=packed, tv=tv, axes=axes, loco_suite=loco_suite, all_rows=all_rows,
        cat_fit_idx=cohort.catalog, cat_cc_idx=cat_cc_idx, held_cc_idx=held_cc_idx,
        fit_cc_idx=fit_cc_idx, ref_idx=cohort.reference, mean_ce=mean_ce,
        region_id=region_id, assay_cat=assay_cat, master_ids=master_ids,
        countries=countries, sites=sites,
        clusters_by_chrom=patterns.clusters, windows_by_chrom=patterns.windows,
        combos_by_chrom=patterns.combinations,
        lc_meta_by_vid=lc_meta_by_vid,
    )

    verify_chroms = sorted({int(x.strip()) for x in getattr(args, "verify_chroms", "").split(",") if x.strip()})
    print(f"[{time.time()-t0:.1f}s] Scoring {len(chroms)} chromosomes with {args.workers} worker(s)...", flush=True)
    determinism_check: dict[str, Any] = {"checked_chroms": []}
    try:
        if args.workers == 1:
            chrom_out = [_run_chrom(ch) for ch in chroms]
        else:
            with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
                chrom_out = list(pool.map(_run_chrom, chroms))
            if verify_chroms:
                by_ch = {r["chrom"]: r for r in chrom_out}
                v_list = [ch for ch in verify_chroms if ch in by_ch]
                print(f"[{time.time()-t0:.1f}s] Spot-checking serial vs. {args.workers}-worker determinism on chroms {v_list}...", flush=True)
                for ch in v_list:
                    ser = _run_chrom(ch)
                    pool_clean = {k: v for k, v in by_ch[ch].items() if k != "elapsed_s"}
                    ser_clean = {k: v for k, v in ser.items() if k != "elapsed_s"}
                    if canonical_json(pool_clean) != canonical_json(ser_clean):
                        raise RuntimeError(f"Determinism mismatch on chr{ch}: {args.workers}-worker output differs from serial")
                determinism_check = {"checked_chroms": v_list, "workers_compared": [args.workers, 1], "byte_identical": True}
    finally:
        _STATE = None

    chrom_out.sort(key=lambda r: r["chrom"])
    all_bins = sorted((b for r in chrom_out for b in r["bins"]), key=lambda x: (x["chrom"], x["start_bp"]))
    all_clusters = sorted((c for r in chrom_out for c in r["rare_clusters"]), key=lambda x: (x["chrom"], x["bp_start"], x["cluster_id"]))
    all_rare_s2a = sorted((c for r in chrom_out for c in r["rare_s2a"]), key=lambda x: (x["chrom"], x["bp_start"], x["hap_id"]))
    all_rare_s3 = sorted((c for r in chrom_out for c in r["rare_s3"]), key=lambda x: (x["chrom"], x["bp_start"], x["cluster_id"]))
    all_k2 = sorted((c for r in chrom_out for c in r["k2"]), key=lambda x: (x["chrom"], x["bp_start"], x["cluster_id"]))
    all_lcs = sorted((c for r in chrom_out for c in r["lc_rows"]), key=lambda x: (x["chrom"], x["bp_start"], x["vid"]))
    all_lc_s2b = sorted((c for r in chrom_out for c in r["lc_s2b"]), key=lambda x: (x["chrom"], x["bp_start"], x["vid"]))
    all_lc_s3 = sorted((c for r in chrom_out for c in r["lc_s3"]), key=lambda x: (x["chrom"], x["bp_start"], x["vid"]))

    print(f"[{time.time()-t0:.1f}s] Aggregating Modules S1-S4...", flush=True)
    mod_s1 = _aggregate_s1(all_bins, all_clusters, all_lcs)
    mod_s2a = {
        "local_combinations": _aggregate_s2a(all_lcs, "lc"),
        "rare_haplotypes_m3": _aggregate_s2a(all_rare_s2a, "rare"),
    }
    mod_s2b = _aggregate_s2b(all_lc_s2b)
    mod_s3 = _aggregate_s3(all_rare_s3, all_lc_s3)
    mod_s4 = _aggregate_s4(all_clusters, all_lcs, all_k2)

    elapsed = round(time.time() - t0, 2)
    print(f"[{elapsed:.1f}s] Sweep audit complete.", flush=True)

    return {
        "design": {"file": DESIGN_FILE.name, "sha256": design_digest},
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": __version__,
            "toolkit": data.versions,
        },
        "pins": catalog_pins(),
        "scope": {
            "chroms": chroms,
            "is_pilot": len(chroms) < 22,
            "n_catalog_fit": int(len(cohort.catalog)),
            "n_cat_cc": int(len(cat_cc_idx)),
            "n_held_cc": int(len(held_cc_idx)),
            "n_fit_cc": int(len(fit_cc_idx)),
            "n_rare_clusters": len(all_clusters),
            "n_rare_haplotypes_m3": len(all_rare_s2a),
            "n_local_combinations": len(all_lcs),
            "n_k2_clusters": len(all_k2),
            "determinism_spot_check": determinism_check,
        },
        "module_s1_enrichment": mod_s1,
        "module_s2a_trajectories_vs_snps": mod_s2a,
        "module_s2b_cis_coupling_retention": mod_s2b,
        "module_s3_cis_hitchhiking_and_z2_pinning": mod_s3,
        "module_s4_confounds_and_k2": mod_s4,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--chroms", type=str, default="", help="Optional comma-separated chromosome subset for pilot timing")
    ap.add_argument(
        "--verify-chroms",
        type=str,
        default="",
        help="Optional comma-separated chromosomes to re-score serially in-process against multi-worker output",
    )
    args = ap.parse_args(argv)
    report = run_audit(args)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(report) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
