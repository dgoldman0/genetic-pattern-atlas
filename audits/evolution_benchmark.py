"""Pre-registered multi-chromosome pattern evolution identifiability benchmark.

Implements the Phase 1 benchmark specified in `audits/EVOLUTION_BENCHMARK_DESIGN.md`:
- Grounded strictly in frozen `atlas-catalog` (`91f503e7...`) fitted haplotype profiles,
  real marker grids, real adjacent cis-flank windows, real ancient callability masks,
  real LOCO PC1..PC10 covariates, and real 5-horizon sample schedules (`H0..H4`).
- Strictly disjoint 50/50 Calibration vs. Evaluation splits on both constituent loci
  (per chromosome and tier) and ancient individuals (atomic nuclear `family_unit`s).
- Seven competing regimes:
    H1 (H1a anchored, H1b_loc Ship-of-Theseus locus chain, H1b_all allele turnover)
    H2 (H2a compositional branching, H2b Tier S2 structural inversion at fixed marginals)
    H3 (H3a full fusion, H3b asymmetric hybrid fusion)
    H4 (H4a disintegration + reassembly, H4b Tier S2 decay + reassembly)
    H5 (H5a disjoint-locus structural convergence, H5b same-locus orthogonal-flank origin)
    N1 (N1a smooth LOCO-PC cline drift null, N1b empirical real-genome permutation null)
    N2 (N2a hard unsampled-refuge gap -> ABSTAIN_GAP, N2b flank-resolvable refuge)
- Three paired observation ladders (`L1` phased diploid, `L2` complete pseudohaploid,
  `L3` authentic ancient sparsity) across Grids M1-M4 and four comparator baselines.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from hashlib import sha256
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
    file_sha256,
    load_packed_panel,
    physical_regions,
    read_intervals,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.partition import build_catalog_partition
from pattern_atlas.builders.populate import CHROMS, COLLECTION, GRID, PINS, check_partition, representative_rows
from pattern_atlas.models.baselines import build_pc_strata, fit_loco_pca_suite, permute_within_strata, project_pca_ridge
from pattern_atlas.models.evolution import (
    EpochData,
    EvolutionCall,
    LocusObservation,
    TierS2Observation,
    TrackerThresholds,
    classify_evolution,
    evaluate_evidence_calibrator,
    fit_evidence_calibrator,
    locus_obs_from_binary_posterior,
    locus_obs_from_two_copy,
    prepare_cross_epoch_cache,
    summarize_epoch,
)
from pattern_atlas.models.recognition import (
    ChainModel,
    TwoCopyModel,
    chain_target_posterior,
    error_adjusted,
    extract_rare_clusters,
    fit_chain_model,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
    two_copy_carrier_posterior,
    two_copy_posterior,
)
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws

STORE_MANIFEST_PIN = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
TOOLKIT_PIN = {"adaptive_kinship": "0.4.1", "genetic_network": "0.8.5", "genetic_kinship": "0.2.5"}

# 5 additive chronological horizons coarsened from the 8 BIOGRAPHIES_DESIGN eras
HORIZONS: tuple[tuple[str, float, float], ...] = (
    ("H0_Paleo_Neo", -1e9, -3000.0),
    ("H1_Bronze", -3000.0, -1000.0),
    ("H2_Iron", -1000.0, 0.0),
    ("H3_Roman_EarlyMed", 0.0, 1000.0),
    ("H4_HighMed_PostMed", 1000.0, 2100.0),
)
N_HORIZONS = 5

# Masked structural/MHC exclusions matching audits/PATTERN_QUESTIONS.md
MASKED_BP: dict[int, tuple[int, int]] = {
    6: (25_000_000, 35_000_000),
    8: (7_000_000, 13_000_000),
}

TOP_LABELS = ("H1", "H2", "H3", "H4", "H5", "N1", "ABSTAIN")
REGIMES_M1 = ("H1", "H2", "H3", "H4", "H5", "N1", "N2")

SUBTYPE_SCHEDULES: dict[str, tuple[str, ...]] = {
    "H1": ("H1a", "H1b_loc", "H1b_all"),
    "H2": ("H2a",),
    "H3": ("H3a", "H3b"),
    "H4": ("H4a",),
    "H5": ("H5a", "H5b"),
    "N1": ("N1a",),
    "N2": ("N2a", "N2b"),
}


def _seed(token: str) -> int:
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def _hash_half(token: str) -> int:
    """Deterministic 50/50 split: 0 = Calibration half, 1 = Evaluation half."""
    return int(sha256(token.encode("utf-8")).digest()[0] & 1)


def _horizon_index(ce: float) -> int:
    for i, (_, lo, hi) in enumerate(HORIZONS):
        if lo <= ce < hi:
            return i
    return N_HORIZONS - 1


def _classify_assay(raw: str) -> int:
    s = raw.lower()
    if "twist" in s:
        return 2
    if "1240k" in s:
        return 0
    if "shotgun" in s:
        return 1
    return 3


@dataclass
class CatalogLocusSpec:
    """Frozen real catalog locus specification with pre-unpacked masks and optional cis flank."""

    locus_id: str
    chrom: int
    tier: str                      # "short_ld" | "local_combination" | "rare_pair"
    split_half: int                # 0 = cal, 1 = eval
    model: TwoCopyModel            # primary recognition model (or part 0 for local_combination)
    mask_all: np.ndarray           # (N_all, M) bool authentic callability mask
    draws_all: np.ndarray | None   # (N_all, M) int8 real polarized draws (for N1b empirical null)
    # Optional local_combination chain fields
    chain: ChainModel | None = None
    chain_target: tuple[int, ...] | None = None
    chain_masks: tuple[np.ndarray, ...] | None = None
    chain_draws: tuple[np.ndarray, ...] | None = None
    # Optional adjacent cis-flank short_ld window (0.5-2.5 cM away)
    flank_model: TwoCopyModel | None = None
    flank_mask: np.ndarray | None = None
    flank_cm: float = 1.0


@dataclass
class BenchmarkState:
    loci_by_half_tier_chrom: dict[tuple[int, str, int], list[CatalogLocusSpec]]
    all_loci_by_half_chrom: dict[tuple[int, int], list[CatalogLocusSpec]]
    # Real individual index pools per (split_half, horizon, role_group: "disc"|"rep")
    ind_pools: dict[tuple[int, int, str], np.ndarray]
    # Exact atlas-catalog horizon sample sizes for full discovery & held-out family reps
    horizon_n_disc: tuple[int, ...]
    horizon_n_rep: tuple[int, ...]
    # Sparse 8-era tail stress counts (Paleo_Meso and Post_Med unmerged endpoints)
    tail_n_disc: tuple[int, ...]
    tail_n_rep: tuple[int, ...]
    # Standardized covariates (N_all, 13): [PC1..PC10, assay1..assay3] per genome (global PCA averaged or per-chrom)
    cov_by_chrom: dict[int, np.ndarray]
    # Precomputed within-horizon PC strata for N1b empirical permutation null
    perm_strata_by_chrom: dict[int, np.ndarray]
    # Global covariate matrix (chrom-averaged LOCO PCs for multi-chromosome N1a cline generation)
    cov_global: np.ndarray


_STATE: BenchmarkState | None = None


def _is_masked_region(chrom: int, bp_lo: int, bp_hi: int) -> bool:
    span = MASKED_BP.get(chrom)
    if span is None:
        return False
    return not (bp_hi < span[0] or bp_lo > span[1])


def _load_chrom_loci(
    chrom: int,
    store: AtlasStore,
    packed: np.ndarray,
    all_rows: np.ndarray,
    cat_idx: np.ndarray,
    positions: np.ndarray,
    clusters_c: list[Any],
    sld_c: list[dict[str, Any]],
    lc_c: list[dict[str, Any]],
    max_per_tier: int = 24,
) -> list[CatalogLocusSpec]:
    """Load and fit a compact deterministic pool of real catalog loci on one chromosome."""
    out: list[CatalogLocusSpec] = []

    # 1. Fit eligible short_ld windows (preferring K >= 2 templates, >= 8 markers, outside masked regions)
    sld_eligible: list[tuple[int, dict[str, Any]]] = []
    for wi, w in enumerate(sld_c):
        cols = w["cols"]
        if len(cols) < 8 or w["seq"].shape[0] < 2:
            continue
        bp_lo, bp_hi = int(positions[int(cols[0])]), int(positions[int(cols[-1])])
        if _is_masked_region(chrom, bp_lo, bp_hi):
            continue
        sld_eligible.append((wi, w))

    # Deterministic stride selection preserving both Calibration and Evaluation halves
    sld_models_cache: dict[int, tuple[TwoCopyModel, np.ndarray, np.ndarray]] = {}
    sld_vid_to_wi: dict[str, tuple[int, int]] = {}
    for wi, w in enumerate(sld_c):
        for rnk, vid in enumerate(w["vids"]):
            sld_vid_to_wi[vid] = (wi, rnk)

    def _get_sld(wi: int) -> tuple[TwoCopyModel, np.ndarray, np.ndarray]:
        if wi not in sld_models_cache:
            w = sld_c[wi]
            d_all = single_draws(unpack_dosage(packed, all_rows, w["cols"]))
            mod = fit_short_ld_two_copy(d_all[cat_idx], w["seq"], w["p_ref"])
            sld_models_cache[wi] = (mod, (d_all >= 0), d_all)
        return sld_models_cache[wi]

    def _find_flank_sld(center_cm: float, exclude_wi: int | None = None) -> tuple[TwoCopyModel | None, np.ndarray | None, float]:
        best: tuple[float, int] | None = None
        for wi, w in sld_eligible:
            if wi == exclude_wi:
                continue
            mid = 0.5 * (w["start_cm"] + w["end_cm"])
            dist = abs(mid - center_cm)
            if 0.5 <= dist <= 2.5:
                if best is None or abs(dist - 1.0) < abs(best[0] - 1.0):
                    best = (dist, wi)
        if best is None:
            return None, None, 1.0
        dist, wi = best
        f_mod, f_mask, _ = _get_sld(wi)
        return f_mod, f_mask, float(dist)

    # Select up to max_per_tier short_ld windows balanced across halves
    sld_by_half: dict[int, list[tuple[int, dict[str, Any]]]] = {0: [], 1: []}
    for wi, w in sld_eligible:
        h = _hash_half(f"locus-half-v1|sld|{chrom}|{w['vids'][0]}")
        sld_by_half[h].append((wi, w))
    for h in (0, 1):
        cand = sld_by_half[h]
        if not cand:
            continue
        k_take = min(len(cand), max_per_tier // 2)
        idxs = np.linspace(0, len(cand) - 1, k_take, dtype=int)
        for idx in sorted(set(idxs.tolist())):
            wi, w = cand[idx]
            mod, mask, draws = _get_sld(wi)
            mid_cm = 0.5 * (w["start_cm"] + w["end_cm"])
            f_mod, f_mask, f_cm = _find_flank_sld(mid_cm, exclude_wi=wi)
            out.append(CatalogLocusSpec(
                locus_id=f"sld:{chrom}:{w['vids'][0]}",
                chrom=chrom,
                tier="short_ld",
                split_half=h,
                model=mod,
                mask_all=mask,
                draws_all=draws,
                flank_model=f_mod,
                flank_mask=f_mask,
                flank_cm=f_cm,
            ))

    # 2. Fit eligible rare_pair clusters (outside masked regions, preferring m >= 2 with non-trivial pi)
    rare_by_half: dict[int, list[Any]] = {0: [], 1: []}
    for cl in clusters_c:
        if _is_masked_region(chrom, int(cl.bps[0]), int(cl.bps[-1])):
            continue
        h = _hash_half(f"locus-half-v1|rare|{chrom}|{cl.cluster_id}")
        rare_by_half[h].append(cl)
    for h in (0, 1):
        # Prioritize multi-marker (m >= 3) clusters first, then pairs, deterministically
        cand = sorted(rare_by_half[h], key=lambda c: (-min(c.n_markers, 6), c.cluster_id))
        k_take = min(len(cand), max_per_tier // 2)
        for cl in cand[:k_take]:
            raw = single_draws(unpack_dosage(packed, all_rows, cl.cols))
            draws = polarize_minor_draws(raw, cl.minor_draws)
            mod = fit_rare_cluster(draws[cat_idx], cl.p_ref_minor, max_k=2)
            mid_cm = 0.5 * (cl.start_cm + cl.end_cm)
            f_mod, f_mask, f_cm = _find_flank_sld(mid_cm)
            out.append(CatalogLocusSpec(
                locus_id=f"rare:{chrom}:{cl.cluster_id}",
                chrom=chrom,
                tier="rare_pair",
                split_half=h,
                model=mod,
                mask_all=(draws >= 0),
                draws_all=draws,
                flank_model=f_mod,
                flank_mask=f_mask,
                flank_cm=f_cm,
            ))

    # 3. Fit eligible local_combination chains (short_ld multi-part chains)
    lc_by_half: dict[int, list[dict[str, Any]]] = {0: [], 1: []}
    for lc in lc_c:
        if not all(p in sld_vid_to_wi for p in lc["parts"]):
            continue
        wis = [sld_vid_to_wi[p][0] for p in lc["parts"]]
        w0, w_last = sld_c[wis[0]], sld_c[wis[-1]]
        bp_lo = int(positions[int(w0["cols"][0])])
        bp_hi = int(positions[int(w_last["cols"][-1])])
        if _is_masked_region(chrom, bp_lo, bp_hi):
            continue
        h = _hash_half(f"locus-half-v1|lc|{chrom}|{lc['vid']}")
        lc_by_half[h].append(lc)
    for h in (0, 1):
        cand = sorted(lc_by_half[h], key=lambda x: (-len(x["parts"]), x["vid"]))
        k_take = min(len(cand), max(4, max_per_tier // 3))
        for lc in cand[:k_take]:
            part_models: list[TwoCopyModel] = []
            part_draws_cat: list[np.ndarray] = []
            part_draws_all: list[np.ndarray] = []
            part_masks: list[np.ndarray] = []
            target_states: list[int] = []
            starts: list[float] = []
            ends: list[float] = []
            for p_vid in lc["parts"]:
                wi, rnk = sld_vid_to_wi[p_vid]
                mod, mask, d_all = _get_sld(wi)
                part_models.append(mod)
                part_draws_cat.append(d_all[cat_idx])
                part_draws_all.append(d_all)
                part_masks.append(mask)
                target_states.append(rnk + 1)
                starts.append(sld_c[wi]["start_cm"])
                ends.append(sld_c[wi]["end_cm"])
            gaps = [max(0.05, starts[i + 1] - ends[i]) for i in range(len(part_models) - 1)]
            chain = fit_chain_model(part_draws_cat, part_models, gaps)
            mid_cm = 0.5 * (starts[0] + ends[-1])
            f_mod, f_mask, f_cm = _find_flank_sld(mid_cm, exclude_wi=sld_vid_to_wi[lc["parts"][0]][0])
            out.append(CatalogLocusSpec(
                locus_id=f"lc:{chrom}:{lc['vid']}",
                chrom=chrom,
                tier="local_combination",
                split_half=h,
                model=part_models[0],
                mask_all=part_masks[0],
                draws_all=part_draws_all[0],
                chain=chain,
                chain_target=tuple(target_states),
                chain_masks=tuple(part_masks),
                chain_draws=tuple(part_draws_all),
                flank_model=f_mod,
                flank_mask=f_mask,
                flank_cm=f_cm,
            ))

    return out


# ---------------------------------------------------------------------------
# Generative marker simulation with local template dispersion & 3 ladders
# ---------------------------------------------------------------------------

def _perturb_theta(theta: np.ndarray, tier: str, rng: np.random.Generator) -> np.ndarray:
    """Apply pre-registered local template dispersion to prevent model-match optimism.

    10% Gaussian allele perturbation on short_ld/local_combination, 5% on rare_pair.
    """
    sigma = 0.05 if tier == "rare_pair" else 0.10
    lo, hi = (0.001, 0.999) if tier == "rare_pair" else (0.01, 0.99)
    out = theta.copy()
    # Perturb non-background haplotype rows (rows 1..S-1) and slight 3% jitter on background
    out[1:] = np.clip(out[1:] + rng.normal(0.0, sigma, size=out[1:].shape), lo, hi)
    out[0] = np.clip(out[0] + rng.normal(0.0, 0.03 * (1.0 if tier != "rare_pair" else 0.2), size=out[0].shape), lo, hi)
    return out


def _draw_two_copy_alleles(
    c1: np.ndarray,
    c2: np.ndarray,
    mu_gen: np.ndarray,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample phased diploid alleles (a1, a2) and complete pseudohaploid draw x."""
    p1 = mu_gen[c1]
    p2 = mu_gen[c2]
    a1 = (rng.random(p1.shape) < p1).astype(np.int8)
    a2 = (rng.random(p2.shape) < p2).astype(np.int8)
    pick = rng.random(p1.shape) < 0.5
    x_ph = np.where(pick, a1, a2).astype(np.int8)
    return a1, a2, x_ph


def _build_locus_obs_for_ladders(
    spec: CatalogLocusSpec,
    c1: np.ndarray,
    c2: np.ndarray,
    f1: np.ndarray | None,
    f2: np.ndarray | None,
    mask_rows: np.ndarray,
    theta_gen: np.ndarray,
    chain_thetas_gen: list[np.ndarray] | None,
    flank_theta_gen: np.ndarray | None,
    ladders: tuple[str, ...],
    rng: np.random.Generator,
) -> dict[str, LocusObservation]:
    """Generate paired L1 (diploid), L2 (complete pseudohaploid), and L3 (sparse) LocusObservations."""
    n = len(c1)
    out: dict[str, LocusObservation] = {}

    # Generate cis-flank marker observations if flank exists and f1/f2 provided
    flank_posts: dict[str, np.ndarray | None] = {lad: None for lad in ladders}
    if spec.flank_model is not None and f1 is not None and f2 is not None and flank_theta_gen is not None:
        f_mu = error_adjusted(flank_theta_gen, ERROR_RATE)
        fa1, fa2, fx_ph = _draw_two_copy_alleles(f1, f2, f_mu, rng)
        f_dip = (fa1 + fa2).astype(np.int8)
        f_mask = spec.flank_mask[mask_rows] if spec.flank_mask is not None else np.ones_like(fx_ph, dtype=bool)
        for lad in ladders:
            if lad == "L1":
                obs_f, mode_f = f_dip, "diploid"
            elif lad == "L2":
                obs_f, mode_f = fx_ph, "pseudohaploid"
            else:
                obs_f = np.where(f_mask, fx_ph, -1).astype(np.int8)
                mode_f = "pseudohaploid"
            # Soft posterior over flank states (cols 0..S_f-1)
            gam_f, _ = two_copy_posterior(obs_f, spec.flank_model, spec.flank_model, mode=mode_f)
            # Marginal copy distribution per person (N, S_f)
            fp = 0.5 * (gam_f.sum(axis=2) + gam_f.sum(axis=1))
            has_f = (obs_f >= 0).any(axis=1)
            fp[~has_f] = np.nan
            flank_posts[lad] = fp

    # Generate focal locus observations
    if spec.tier == "local_combination" and spec.chain is not None and spec.chain_target is not None:
        assert chain_thetas_gen is not None and spec.chain_masks is not None
        # Copy 1 & Copy 2 follow target chain when c1==1 / c2==1, else draw non-target background states
        l_parts = len(spec.chain.part_models)
        dip_parts: list[np.ndarray] = []
        ph_parts: list[np.ndarray] = []
        sp_parts: list[np.ndarray] = []
        for p_idx, (pm, tg, t_st, pmask) in enumerate(
            zip(spec.chain.part_models, chain_thetas_gen, spec.chain_target, spec.chain_masks, strict=True)
        ):
            s_p = pm.n_states
            bg_p = pm.pi.copy()
            bg_p[t_st] = 0.0
            bg_p = bg_p / max(bg_p.sum(), 1e-8)
            if bg_p.sum() < 0.5:
                bg_p = np.zeros(s_p, dtype=np.float64)
                bg_p[0] = 1.0
            bg1 = rng.choice(s_p, size=n, p=bg_p)
            bg2 = rng.choice(s_p, size=n, p=bg_p)
            st1 = np.where(c1 == 1, t_st, bg1)
            st2 = np.where(c2 == 1, t_st, bg2)
            a1, a2, x_ph = _draw_two_copy_alleles(st1, st2, error_adjusted(tg, ERROR_RATE), rng)
            dip_parts.append((a1 + a2).astype(np.int8))
            ph_parts.append(x_ph)
            m_sub = pmask[mask_rows]
            sp_parts.append(np.where(m_sub, x_ph, -1).astype(np.int8))

        # Global prior for target chain path (approximate diploid carrier prob)
        p_path = float(spec.chain.part_models[0].pi[spec.chain_target[0]])
        for t_i in range(l_parts - 1):
            p_path *= float(spec.chain.transitions[t_i][spec.chain_target[t_i], spec.chain_target[t_i + 1]])
        pi_carry = float(np.clip(1.0 - (1.0 - p_path) ** 2, 0.005, 0.50))

        for lad in ladders:
            if lad == "L1":
                p_c = chain_target_posterior(dip_parts, spec.chain, spec.chain_target, mode="diploid")
                cf = np.ones(n, dtype=np.float64)
            elif lad == "L2":
                p_c = chain_target_posterior(ph_parts, spec.chain, spec.chain_target, mode="pseudohaploid")
                cf = np.ones(n, dtype=np.float64)
            else:
                p_c = chain_target_posterior(sp_parts, spec.chain, spec.chain_target, mode="pseudohaploid")
                cf = np.mean([(p >= 0).mean(axis=1) for p in sp_parts], axis=0)
            out[lad] = locus_obs_from_binary_posterior(
                p_c,
                pi_carry,
                locus_id=spec.locus_id,
                chrom=spec.chrom,
                tier=spec.tier,
                call_frac=cf,
                flank_post=flank_posts[lad],
                flank_cm=spec.flank_cm,
            )
        return out

    # Standard TwoCopyModel locus (`short_ld` or `rare_pair`)
    mu_gen = error_adjusted(theta_gen, ERROR_RATE)
    a1, a2, x_ph = _draw_two_copy_alleles(c1, c2, mu_gen, rng)
    g_dip = (a1 + a2).astype(np.int8)
    m_sub = spec.mask_all[mask_rows]

    for lad in ladders:
        if lad == "L1":
            obs, mode = g_dip, "diploid"
        elif lad == "L2":
            obs, mode = x_ph, "pseudohaploid"
        else:
            obs = np.where(m_sub, x_ph, -1).astype(np.int8)
            mode = "pseudohaploid"
        out[lad] = locus_obs_from_two_copy(
            obs,
            spec.model,
            locus_id=spec.locus_id,
            chrom=spec.chrom,
            tier=spec.tier,
            mode=mode,
            flank_post=flank_posts[lad],
            flank_cm=spec.flank_cm,
        )
    return out


def _sample_candidate_loci(
    st: BenchmarkState,
    split_half: int,
    freq_tier: str,
    n_cand: int,
    need_multi_state_count: int,
    rng: np.random.Generator,
) -> list[CatalogLocusSpec]:
    """Sample `n_cand` loci on `n_cand` distinct chromosomes matching `freq_tier`."""
    chroms = list(CHROMS)
    rng.shuffle(chroms)

    if freq_tier == "Common":
        tier_plan = ["short_ld"] * n_cand
    elif freq_tier == "Rare":
        tier_plan = ["rare_pair"] * n_cand
    else:
        # Mixed: 50% short_ld, 25% local_combination, 25% rare_pair (exact 2:1:1 per 4 chromosomes)
        base = ["short_ld", "short_ld", "local_combination", "rare_pair"]
        tier_plan = [base[i % 4] for i in range(n_cand)]

    # If H1b_all needs multi-state (S >= 3) loci on the first `need_multi_state_count` slots, ensure S >= 3
    chosen: list[CatalogLocusSpec] = []
    used_chroms: set[int] = set()
    for slot_i in range(n_cand):
        want_tier = tier_plan[slot_i]
        need_s3 = slot_i < need_multi_state_count
        picked: CatalogLocusSpec | None = None
        for c in chroms:
            if c in used_chroms:
                continue
            pool = st.loci_by_half_tier_chrom.get((split_half, want_tier, c), [])
            if need_s3:
                pool_s3 = [x for x in pool if x.model.n_states >= 3 and x.tier == "short_ld"]
                if not pool_s3:
                    pool_s3 = [x for x in st.loci_by_half_tier_chrom.get((split_half, "short_ld", c), []) if x.model.n_states >= 3]
                if pool_s3:
                    picked = pool_s3[int(rng.integers(0, len(pool_s3)))]
            elif pool:
                picked = pool[int(rng.integers(0, len(pool)))]
            if picked is not None:
                used_chroms.add(c)
                chosen.append(picked)
                break
        if picked is None:
            # Fallback to any available locus on an unused chromosome in this split half
            for c in chroms:
                if c in used_chroms:
                    continue
                pool = st.all_loci_by_half_chrom.get((split_half, c), [])
                if pool:
                    picked = pool[int(rng.integers(0, len(pool)))]
                    used_chroms.add(c)
                    chosen.append(picked)
                    break
        if picked is None:
            raise RuntimeError(f"Insufficient loci for split_half={split_half}, tier={freq_tier}, n_cand={n_cand}")
    return chosen


def _draw_horizon_indices(
    pool: np.ndarray,
    n_target: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Draw `n_target` real individual indices from a split-disjoint horizon pool."""
    if n_target <= len(pool):
        return rng.choice(pool, size=n_target, replace=False)
    # Exact stratified fill: take full pool once + remainder without duplication bias
    extra = rng.choice(pool, size=n_target - len(pool), replace=True)
    return np.concatenate([pool, extra])


def _simulate_s1_replicate(
    st: BenchmarkState,
    *,
    split_half: int,
    regime: str,
    subtype: str,
    freq_tier: str,
    breadth_l: int,
    n_cand: int,
    ladders: tuple[str, ...],
    n_disc_sched: tuple[int, ...],
    n_rep_sched: tuple[int, ...],
    seed_token: str,
) -> dict[str, list[EpochData]]:
    """Simulate one full 5-epoch Tier S1 replicate paired across requested ladders."""
    rng = np.random.default_rng(_seed(seed_token))
    need_s3 = breadth_l if subtype == "H1b_all" else 0
    specs = _sample_candidate_loci(st, split_half, freq_tier, n_cand, need_s3, rng)

    # Shuffle candidate order so active indices are NEVER positional (preventing index leakage)
    # Keep track of logical slot -> shuffled candidate index
    perm_slots = rng.permutation(n_cand)
    slot_of = {logical: int(perm_slots[logical]) for logical in range(n_cand)}
    # Reorder specs so specs[slot_of[logical]] corresponds to the chosen spec for `logical`
    ordered_specs: list[CatalogLocusSpec | None] = [None] * n_cand
    for logical, spec in enumerate(specs):
        ordered_specs[slot_of[logical]] = spec
    cand_specs = tuple(s for s in ordered_specs if s is not None)

    # Pre-perturb generative haplotype templates once per replicate (consistent across all 5 epochs)
    thetas_gen = [_perturb_theta(sp.model.theta, sp.tier, rng) for sp in cand_specs]
    chain_thetas_gen = [
        [_perturb_theta(pm.theta, "short_ld", rng) for pm in sp.chain.part_models] if sp.chain is not None else None
        for sp in cand_specs
    ]
    flank_thetas_gen = [
        _perturb_theta(sp.flank_model.theta, "short_ld", rng) if sp.flank_model is not None else None
        for sp in cand_specs
    ]

    # Frequency-tier prevalence and background baseline parameters
    if freq_tier == "Common":
        rho = float(rng.uniform(0.11, 0.22))
        bg_base_hi = 0.08
    elif freq_tier == "Rare":
        rho = float(rng.uniform(0.020, 0.040))
        bg_base_hi = 0.008
    else:
        rho = float(rng.uniform(0.07, 0.14))
        bg_base_hi = 0.05

    fidelity = float(rng.uniform(0.70, 0.84))  # realistic imperfect co-transmission alpha in [0.65, 0.85]

    # Fixed PC-cline weights for N1a (smooth macro-ancestry drift matching raw correlation of H1-H4)
    pc_slopes = rng.normal(0.0, 0.9, size=(n_cand, 3))
    # Ensure N1a has strong coherent PC1 loading across at least breadth_l chromosomes
    for logical in range(breadth_l):
        pc_slopes[slot_of[logical], 0] = float(rng.uniform(1.1, 1.6))

    # Pick fixed early/orthogonal flank template indices per candidate locus
    early_flank_state = [
        int(rng.integers(1, sp.flank_model.n_states)) if (sp.flank_model is not None and sp.flank_model.n_states >= 2) else 0
        for sp in cand_specs
    ]
    orth_flank_state = [
        ((early_flank_state[i] % max(sp.flank_model.n_states - 1, 1)) + 1)
        if (sp.flank_model is not None and sp.flank_model.n_states >= 3)
        else 0
        for i, sp in enumerate(cand_specs)
    ]

    # Helper: locus non-carrier background chromosome state distribution
    def _bg_state_dist(sp: CatalogLocusSpec, low_rare: bool = False) -> np.ndarray:
        s = sp.model.n_states
        p = np.zeros(s, dtype=np.float64)
        if sp.tier == "rare_pair":
            r_rate = 0.0015 if low_rare else min(bg_base_hi, 0.008)
            p[1:] = r_rate / max(s - 1, 1)
        elif sp.tier == "local_combination":
            r_rate = 0.004 if low_rare else min(bg_base_hi, 0.035)
            p[1] = r_rate
        else:
            r_rate = 0.015 if low_rare else min(bg_base_hi, 0.08)
            p[1:] = r_rate / max(s - 1, 1)
        p[0] = max(1.0 - p[1:].sum(), 0.5)
        p /= p.sum()
        return p

    # Epoch-by-epoch generation
    epochs_by_ladder: dict[str, list[EpochData]] = {lad: [] for lad in ladders}

    for t in range(N_HORIZONS):
        disc_rows = _draw_horizon_indices(st.ind_pools[(split_half, t, "disc")], n_disc_sched[t], rng)
        rep_rows = _draw_horizon_indices(st.ind_pools[(split_half, t, "rep")], n_rep_sched[t], rng)
        cov_d = st.cov_global[disc_rows]
        cov_r = st.cov_global[rep_rows]

        def _gen_split(rows: np.ndarray, cov_mat: np.ndarray) -> dict[str, tuple[LocusObservation, ...]]:
            n = len(rows)
            # Determine latent composite carrier membership & per-locus active state targets
            # carrier_groups: list of (bool mask (n,), dict[cand_idx -> target_state], flank_mode)
            # flank_mode in {"early_decay", "orth", "bg", "weak"}
            groups: list[tuple[np.ndarray, dict[int, int], str]] = []
            low_rare_loci: set[int] = set()
            decoupled_loci: dict[int, float] = {}

            if subtype == "H1a":
                # Keep 2 anchors (or 1 when L=2), swap peripheral 1/epoch
                n_anc = 1 if breadth_l == 2 else 2
                n_per = breadth_l - n_anc
                act_logical = list(range(n_anc)) + [n_anc + (t + k) for k in range(n_per)]
                act_logical = [x % n_cand for x in act_logical]
                car = rng.random(n) < rho
                groups.append((car, {slot_of[x]: 1 for x in act_logical}, "early_decay"))
            elif subtype == "H1_intact":
                # Zero-turnover continuous composite keeping all L chromosomes intact H0..H4
                car = rng.random(n) < rho
                groups.append((car, {slot_of[k % n_cand]: 1 for k in range(breadth_l)}, "early_decay"))
            elif subtype == "H1_static_k2":
                # Two parallel continuous lineages coexisting across all 5 epochs H0..H4 (no divergence)
                n_shared = max(1, breadth_l // 2)
                n_priv = max(1, breadth_l - n_shared)
                u = rng.random(n)
                r_b = 0.85 * rho
                c1_m = u < r_b
                c2_m = (u >= r_b) & (u < 2.0 * r_b)
                b1_l = list(range(n_shared)) + [breadth_l + k for k in range(n_priv)]
                b2_l = list(range(n_shared)) + [breadth_l + n_priv + k for k in range(n_priv)]
                groups.append((c1_m, {slot_of[k % n_cand]: 1 for k in b1_l}, "early_decay"))
                groups.append((c2_m, {slot_of[k % n_cand]: 1 for k in b2_l}, "early_decay"))
            elif subtype == "H_pulse":
                # Single-epoch manifestation confined strictly to H3 (origin and fate absent)
                if t == 3:
                    car = rng.random(n) < (1.15 * rho)
                    groups.append((car, {slot_of[k % n_cand]: 1 for k in range(breadth_l)}, "early_decay"))
            elif subtype == "H1b_loc":
                # Unanchored Ship-of-Theseus sliding window across chromosomes (0% endpoint overlap at H4!)
                if breadth_l <= 4:
                    start_l = t
                elif breadth_l <= 8:
                    start_l = 2 * t
                else:
                    # Guarantees exact 0/L endpoint overlap at t=N_HORIZONS-1 inside n_cand >= 2*L
                    start_l = int(round(t * breadth_l / (N_HORIZONS - 1)))
                act_logical = [(start_l + k) % n_cand for k in range(breadth_l)]
                car = rng.random(n) < rho
                groups.append((car, {slot_of[x]: 1 for x in act_logical}, "early_decay"))
            elif subtype == "H1b_all":
                # Locus-anchored allele turnover: same L chromosomes, state flips 1 -> 2 stepwise until 0/L state overlap
                car = rng.random(n) < rho
                st_map = {}
                for k in range(breadth_l):
                    ci = slot_of[k]
                    s_max = cand_specs[ci].model.n_states
                    # Flip from state 1 to state 2 across epochs 1..4 so t=0 is all 1, t=4 is all 2
                    threshold_t = max(1, int(round((k + 1) * 4.0 / breadth_l)))
                    st_val = 2 if (t >= threshold_t and s_max >= 3) else 1
                    st_map[ci] = st_val
                groups.append((car, st_map, "early_decay"))
            elif subtype == "H2a":
                # Ancestral L loci at H0-H1; split into 2 mutually exclusive daughters at H2-H4 sharing half + diverging
                n_shared = max(1, breadth_l // 2)
                n_priv = max(1, breadth_l - n_shared)
                if t < 2:
                    car = rng.random(n) < (1.15 * rho)
                    groups.append((car, {slot_of[k]: 1 for k in range(breadth_l)}, "early_decay"))
                else:
                    u = rng.random(n)
                    r_b = 0.85 * rho
                    c1_m = u < r_b
                    c2_m = (u >= r_b) & (u < 2.0 * r_b)
                    b1_l = list(range(n_shared)) + [breadth_l + k for k in range(n_priv)]
                    b2_l = list(range(n_shared)) + [breadth_l + n_priv + k for k in range(n_priv)]
                    groups.append((c1_m, {slot_of[k % n_cand]: 1 for k in b1_l}, "early_decay"))
                    groups.append((c2_m, {slot_of[k % n_cand]: 1 for k in b2_l}, "early_decay"))
            elif subtype in ("H3a", "H3b"):
                # Two disjoint modules at H0-H1 -> unified fused composite at H2-H4
                m_sz = max(2, breadth_l // 2) if subtype == "H3b" else max(2, min(3, breadth_l - 1))
                m1_l = list(range(m_sz))
                m2_l = list(range(m_sz, 2 * m_sz))
                if t < 2:
                    u = rng.random(n)
                    r_m = 0.90 * rho
                    c1_m = u < r_m
                    c2_m = (u >= r_m) & (u < 2.0 * r_m)
                    groups.append((c1_m, {slot_of[k % n_cand]: 1 for k in m1_l}, "early_decay"))
                    groups.append((c2_m, {slot_of[k % n_cand]: 1 for k in m2_l}, "early_decay"))
                else:
                    car = rng.random(n) < (1.05 * rho)
                    all_f = {slot_of[k % n_cand]: 1 for k in (m1_l + m2_l)}
                    groups.append((car, all_f, "early_decay"))
            elif subtype == "H4a":
                # Intact at H0; decoupled (well-powered circulating constituents) at H1-H2; reassembled on bg flanks at H3-H4
                act = [slot_of[k] for k in range(breadth_l)]
                if t == 0:
                    car = rng.random(n) < rho
                    groups.append((car, {ci: 1 for ci in act}, "early_decay"))
                elif t in (1, 2):
                    for ci in act:
                        decoupled_loci[ci] = max(0.70 * rho * fidelity, 0.03 if freq_tier != "Rare" else 0.018)
                else:
                    car = rng.random(n) < rho
                    groups.append((car, {ci: 1 for ci in act}, "bg"))
            elif subtype == "H5a":
                # Disjoint-locus structural convergence: loci [0..L-1] at H0-H1, disjoint [L..2L-1] at H3-H4, empty H2
                if t in (0, 1):
                    car = rng.random(n) < rho
                    groups.append((car, {slot_of[k]: 1 for k in range(breadth_l)}, "early_decay"))
                elif t in (3, 4):
                    car = rng.random(n) < rho
                    groups.append((car, {slot_of[(breadth_l + k) % n_cand]: 1 for k in range(breadth_l)}, "bg"))
            elif subtype == "H5b":
                # Same-locus recurrent origin on orthogonal cis flanks at H3-H4, absent at H1-H2
                act = [slot_of[k] for k in range(breadth_l)]
                if t == 0:
                    car = rng.random(n) < rho
                    groups.append((car, {ci: 1 for ci in act}, "early_decay"))
                elif t in (1, 2):
                    low_rare_loci.update(act)
                else:
                    car = rng.random(n) < rho
                    groups.append((car, {ci: 1 for ci in act}, "orth"))
            elif subtype in ("N2a", "N2b"):
                # Unsampled ghost refuge during H1-H2 (true H1 outside sampled cohort)
                act = [slot_of[k] for k in range(breadth_l)]
                if t == 0:
                    car = rng.random(n) < rho
                    groups.append((car, {ci: 1 for ci in act}, "early_decay"))
                elif t in (1, 2):
                    low_rare_loci.update(act)
                else:
                    car = rng.random(n) < rho
                    fmode = "early_decay" if subtype == "N2b" else "weak"
                    groups.append((car, {ci: 1 for ci in act}, fmode))
            elif subtype == "N1a":
                # Pure smooth PC-cline drift: no discrete composite groups; chromosomes drawn conditionally independent given PC
                pass
            else:
                raise ValueError(f"Unknown Tier S1 subtype {subtype!r}")

            loci_per_lad: dict[str, list[LocusObservation]] = {lad: [] for lad in ladders}
            for ci, sp in enumerate(cand_specs):
                s = sp.model.n_states
                if subtype == "N1a":
                    # Smooth logistic function of individual's real PC1..PC3 (with subtle era drift)
                    base_logit = math.log(max(bg_base_hi, 0.015) / (1.0 - max(bg_base_hi, 0.015))) + 0.15 * (t - 2)
                    lin = base_logit + cov_mat[:, :3] @ pc_slopes[ci]
                    p1 = np.clip(1.0 / (1.0 + np.exp(-np.clip(lin, -12.0, 12.0))), 0.002, 0.45)
                    c1 = (rng.random(n) < p1).astype(np.int64)
                    c2 = (rng.random(n) < p1).astype(np.int64)
                else:
                    bg_p = _bg_state_dist(sp, low_rare=(ci in low_rare_loci))
                    if ci in decoupled_loci:
                        # Circulating independently at target frequency during H4a disintegration
                        p_dec = np.zeros(s, dtype=np.float64)
                        p_dec[1] = min(decoupled_loci[ci], 0.35)
                        if s > 2:
                            p_dec[2:] = bg_p[2:]
                        p_dec[0] = max(1.0 - p_dec[1:].sum(), 0.2)
                        p_dec /= p_dec.sum()
                        bg_p = p_dec
                    # Add gentle realistic background PC modulation on ALL regimes (so PCs are always non-trivial)
                    c1 = rng.choice(s, size=n, p=bg_p)
                    c2 = rng.choice(s, size=n, p=bg_p)

                # Simulate cis-flank states alongside c1/c2
                f1: np.ndarray | None = None
                f2: np.ndarray | None = None
                if sp.flank_model is not None and sp.flank_model.n_states >= 2:
                    sf = sp.flank_model.n_states
                    fp_bg = np.clip(sp.flank_model.pi, 0.05, 0.90)
                    fp_bg = fp_bg / fp_bg.sum()
                    f1 = rng.choice(sf, size=n, p=fp_bg)
                    f2 = rng.choice(sf, size=n, p=fp_bg)

                # Apply composite lineage carriage on copy 1
                p_intact = math.exp(-(60.0 * t) * max(sp.flank_cm, 0.05) / 100.0)
                for car_mask, st_map, fmode in groups:
                    if ci not in st_map:
                        continue
                    target_s = min(st_map[ci], s - 1)
                    hit = car_mask & (rng.random(n) < fidelity)
                    c1[hit] = target_s
                    if f1 is not None and sp.flank_model is not None and sp.flank_model.n_states >= 2:
                        if fmode == "early_decay":
                            # Flank preserved with probability p_intact (higher in N2b where flank is tight)
                            keep_p = max(p_intact, 0.65) if subtype == "N2b" else p_intact
                            keep = hit & (rng.random(n) < keep_p)
                            f1[keep] = early_flank_state[ci]
                        elif fmode == "orth":
                            # Orthogonal independent origin on distinct flank haplotype
                            keep = hit & (rng.random(n) < 0.85)
                            f1[keep] = orth_flank_state[ci]
                        elif fmode == "weak":
                            # N2a hard ambiguity: weak/uninformative flank observations (mask flanks out)
                            f1 = None
                            f2 = None

                lad_obs = _build_locus_obs_for_ladders(
                    sp, c1, c2, f1, f2, rows,
                    thetas_gen[ci], chain_thetas_gen[ci], flank_thetas_gen[ci],
                    ladders, rng,
                )
                for lad in ladders:
                    loci_per_lad[lad].append(lad_obs[lad])

            return {lad: tuple(loci_per_lad[lad]) for lad in ladders}

        d_lads = _gen_split(disc_rows, cov_d)
        r_lads = _gen_split(rep_rows, cov_r)
        for lad in ladders:
            epochs_by_ladder[lad].append(EpochData(
                epoch=t,
                loci_disc=d_lads[lad],
                loci_rep=r_lads[lad],
                cov_disc=cov_d,
                cov_rep=cov_r,
            ))
    return epochs_by_ladder


def _simulate_s2_replicate(
    st: BenchmarkState,
    *,
    split_half: int,
    subtype: str,            # "H2b" | "H4b" | "H5a_S2" | "N1_S2"
    freq_tier: str,          # "Common" | "Mixed"
    ladders: tuple[str, ...],
    n_disc_sched: tuple[int, ...],
    n_rep_sched: tuple[int, ...],
    seed_token: str,
) -> dict[str, list[EpochData]]:
    """Simulate Tier S2 higher-order conditional interaction (4-cell A/B x C/D -> Y) with exact marginal invariance."""
    rng = np.random.default_rng(_seed(seed_token))
    # Pick 2 candidate (focal, partner) chromosome pairs (Pair 0 and Pair 1 on 4 distinct chromosomes)
    # Pair 0 uses 2 adjacent/paired short_ld loci (L, R) + partner Y; Pair 1 is disjoint (for H5a_S2 or decoy)
    specs = _sample_candidate_loci(st, split_half, freq_tier, 6, 0, rng)
    # Use short_ld windows for left/right flanks so all 4 cells (AXC, AXD, BXC, BXD) have realistic marker grids
    sld_pool = [
        sp for c in CHROMS for sp in st.loci_by_half_tier_chrom.get((split_half, "short_ld", c), [])
        if sp.model.n_states >= 3
    ]
    rng.shuffle(sld_pool)
    pair_specs: list[tuple[CatalogLocusSpec, CatalogLocusSpec, CatalogLocusSpec]] = []
    used_c: set[int] = set()
    for p_i in range(2):
        # Need 2 distinct short_ld windows on one focal chromosome (or distinct specs) + 1 partner chrom
        fl = None
        fr = None
        for sp in sld_pool:
            if sp.chrom in used_c:
                continue
            same_c = [x for x in sld_pool if x.chrom == sp.chrom and x.locus_id != sp.locus_id]
            if same_c:
                fl = sp
                fr = same_c[0]
                used_c.add(sp.chrom)
                break
        fy = None
        y_tier = "short_ld" if freq_tier == "Common" else "rare_pair"
        for sp in specs:
            if sp.chrom not in used_c:
                fy = sp
                used_c.add(sp.chrom)
                break
        if fl is None or fr is None or fy is None:
            fl, fr, fy = sld_pool[3 * p_i], sld_pool[3 * p_i + 1], sld_pool[3 * p_i + 2]
        pair_specs.append((fl, fr, fy))

    # Perturbed templates per pair
    pair_thetas = [
        (
            _perturb_theta(fl.model.theta, fl.tier, rng),
            _perturb_theta(fr.model.theta, fr.tier, rng),
            _perturb_theta(fy.model.theta, fy.tier, rng),
        )
        for fl, fr, fy in pair_specs
    ]

    # Exact marginal-invariant 4-cell Y probabilities: p_diag + p_anti == 1.0 (every flank marginal == 0.5!)
    # Cell encoding: 0=AXC (L=1,R=1), 1=AXD (L=1,R=2), 2=BXC (L=2,R=1), 3=BXD (L=2,R=2)
    epochs_by_ladder: dict[str, list[EpochData]] = {lad: [] for lad in ladders}

    for t in range(N_HORIZONS):
        disc_rows = _draw_horizon_indices(st.ind_pools[(split_half, t, "disc")], n_disc_sched[t], rng)
        rep_rows = _draw_horizon_indices(st.ind_pools[(split_half, t, "rep")], n_rep_sched[t], rng)
        cov_d = st.cov_global[disc_rows]
        cov_r = st.cov_global[rep_rows]

        def _gen_s2_split(rows: np.ndarray, cov_mat: np.ndarray) -> dict[str, tuple[TierS2Observation, ...]]:
            n = len(rows)
            s2_per_lad: dict[str, list[TierS2Observation]] = {lad: [] for lad in ladders}
            for p_idx, ((fl, fr, fy), (tl, tr, ty)) in enumerate(zip(pair_specs, pair_thetas, strict=True)):
                # Determine p_diag (probability of Y=1 given AXC or BXD) vs p_anti = 1 - p_diag
                # All marginal frequencies (L=1: 0.5, R=1: 0.5, Y=1: 0.5 among core carriers) stay IDENTICAL!
                if subtype == "H2b" and p_idx == 0:
                    p_diag = 0.82 if t < 2 else (0.50 if t == 2 else 0.18)
                elif subtype == "H4b" and p_idx == 0:
                    p_diag = 0.82 if t in (0, 3, 4) else 0.50
                elif subtype == "H5a_S2":
                    if p_idx == 0:
                        p_diag = 0.82 if t in (0, 1) else 0.50
                    else:
                        p_diag = 0.82 if t in (3, 4) else 0.50
                else:
                    p_diag = 0.50  # N1_S2 null or decoy pair

                # Core carrier fraction (matching realistic common/mixed carrier mass)
                core_rate = 0.60 if freq_tier == "Common" else 0.42
                is_core = rng.random(n) < core_rate
                cells = rng.integers(0, 4, size=n)  # balanced 25% per cell among core carriers
                # Map cell -> (L_state, R_state) on copy 1; copy 2 is background state 0
                c1_l = np.zeros(n, dtype=np.int64)
                c1_r = np.zeros(n, dtype=np.int64)
                c2_l = rng.choice(fl.model.n_states, size=n, p=fl.model.pi)
                c2_r = rng.choice(fr.model.n_states, size=n, p=fr.model.pi)
                c1_l[is_core] = np.where((cells[is_core] == 0) | (cells[is_core] == 1), 1, 2)
                c1_r[is_core] = np.where((cells[is_core] == 0) | (cells[is_core] == 2), 1, 2)

                # Partner Y on distant chromosome
                c1_y = np.zeros(n, dtype=np.int64)
                c2_y = np.zeros(n, dtype=np.int64)
                if subtype == "N1_S2":
                    # Pure PC-driven Y prevalence (independent of L x R interaction!)
                    py_pc = 1.0 / (1.0 + np.exp(-np.clip(0.9 * cov_mat[:, 0], -8.0, 8.0)))
                    c1_y = (rng.random(n) < py_pc).astype(np.int64)
                else:
                    p_y = np.where((cells == 0) | (cells == 3), p_diag, 1.0 - p_diag)
                    c1_y[is_core] = (rng.random(int(is_core.sum())) < p_y[is_core]).astype(np.int64)
                    c1_y[~is_core] = (rng.random(int((~is_core).sum())) < 0.20).astype(np.int64)

                # Draw phased markers & convert through ladders L1/L2/L3
                la1, la2, lx = _draw_two_copy_alleles(c1_l, c2_l, error_adjusted(tl, ERROR_RATE), rng)
                ra1, ra2, rx = _draw_two_copy_alleles(c1_r, c2_r, error_adjusted(tr, ERROR_RATE), rng)
                ya1, ya2, yx = _draw_two_copy_alleles(c1_y, c2_y, error_adjusted(ty, ERROR_RATE), rng)

                ml = fl.mask_all[rows]
                mr = fr.mask_all[rows]
                my = fy.mask_all[rows]

                for lad in ladders:
                    if lad == "L1":
                        # Phased diploid: exact cis-phase awareness on copy 1 vs copy 2!
                        # Compute exact copy-1 and copy-2 state posteriors on phased copies separately
                        p_l1 = two_copy_carrier_posterior((2 * la1).astype(np.int8), fl.model, mode="diploid")
                        p_l2 = two_copy_carrier_posterior((2 * la2).astype(np.int8), fl.model, mode="diploid")
                        p_r1 = two_copy_carrier_posterior((2 * ra1).astype(np.int8), fr.model, mode="diploid")
                        p_r2 = two_copy_carrier_posterior((2 * ra2).astype(np.int8), fr.model, mode="diploid")
                        # Cis cell probability: copy 1 carries (a,b) OR copy 2 carries (a,b)
                        c_post = np.zeros((n, 4), dtype=np.float64)
                        for idx_c, (il, ir) in enumerate(((0, 0), (0, 1), (1, 0), (1, 1))):
                            e1 = p_l1[:, il] * p_r1[:, ir]
                            e2 = p_l2[:, il] * p_r2[:, ir]
                            c_post[:, idx_c] = np.clip(e1 + e2 - e1 * e2, 0.0, 1.0)
                        y_post = two_copy_carrier_posterior((ya1 + ya2).astype(np.int8), fy.model, mode="diploid")[:, 0]
                    else:
                        if lad == "L2":
                            ol, or_, oy = lx, rx, yx
                        else:
                            ol = np.where(ml, lx, -1).astype(np.int8)
                            or_ = np.where(mr, rx, -1).astype(np.int8)
                            oy = np.where(my, yx, -1).astype(np.int8)
                        pl = two_copy_carrier_posterior(ol, fl.model, mode="pseudohaploid")
                        pr = two_copy_carrier_posterior(or_, fr.model, mode="pseudohaploid")
                        c_post = np.full((n, 4), np.nan, dtype=np.float64)
                        valid_lr = np.isfinite(pl[:, 0]) & np.isfinite(pr[:, 0])
                        for idx_c, (il, ir) in enumerate(((0, 0), (0, 1), (1, 0), (1, 1))):
                            c_post[valid_lr, idx_c] = pl[valid_lr, il] * pr[valid_lr, ir]
                        y_post = two_copy_carrier_posterior(oy, fy.model, mode="pseudohaploid")[:, 0]

                    s2_per_lad[lad].append(TierS2Observation(
                        pair_id=f"s2_p{p_idx}",
                        focal_chrom=fl.chrom,
                        partner_chrom=fy.chrom,
                        cell_post=c_post,
                        partner_post=y_post,
                    ))
            return {lad: tuple(s2_per_lad[lad]) for lad in ladders}

        s2_d = _gen_s2_split(disc_rows, cov_d)
        s2_r = _gen_s2_split(rep_rows, cov_r)
        # Dummy minimal loci (classify_evolution routes straight to Tier S2 when s2_disc is non-empty)
        d_dummy = (
            locus_obs_from_binary_posterior(np.full(len(disc_rows), 0.1), 0.1, locus_id="d0", chrom=1, tier="short_ld"),
            locus_obs_from_binary_posterior(np.full(len(disc_rows), 0.1), 0.1, locus_id="d1", chrom=2, tier="short_ld"),
        )
        r_dummy = (
            locus_obs_from_binary_posterior(np.full(len(rep_rows), 0.1), 0.1, locus_id="d0", chrom=1, tier="short_ld"),
            locus_obs_from_binary_posterior(np.full(len(rep_rows), 0.1), 0.1, locus_id="d1", chrom=2, tier="short_ld"),
        )
        for lad in ladders:
            epochs_by_ladder[lad].append(EpochData(
                epoch=t,
                loci_disc=d_dummy,
                loci_rep=r_dummy,
                cov_disc=cov_d,
                cov_rep=cov_r,
                s2_disc=s2_d[lad],
                s2_rep=s2_r[lad],
            ))
    return epochs_by_ladder


def _simulate_n1b_empirical_replicate(
    st: BenchmarkState,
    *,
    split_half: int,
    n_cand: int,
    seed_token: str,
) -> list[EpochData]:
    """Empirical real-genome permutation null (`N1b`): real atlas-catalog draws permuted within PC+assay strata."""
    rng = np.random.default_rng(_seed(seed_token))
    specs = _sample_candidate_loci(st, split_half, "Mixed", n_cand, 0, rng)
    epochs: list[EpochData] = []
    for t in range(N_HORIZONS):
        # Use exact real disjoint discovery and replication individuals in this half-horizon
        d_rows = st.ind_pools[(split_half, t, "disc")]
        r_rows = st.ind_pools[(split_half, t, "rep")]
        cov_d = st.cov_global[d_rows]
        cov_r = st.cov_global[r_rows]

        def _perm_loci(rows: np.ndarray) -> tuple[LocusObservation, ...]:
            out_l: list[LocusObservation] = []
            for sp in specs:
                strata = st.perm_strata_by_chrom[sp.chrom][rows]
                order = permute_within_strata(rng, strata)
                p_rows = rows[order]
                if sp.tier == "local_combination" and sp.chain is not None and sp.chain_draws is not None and sp.chain_target is not None:
                    parts = [cd[p_rows] for cd in sp.chain_draws]
                    p_c = chain_target_posterior(parts, sp.chain, sp.chain_target, mode="pseudohaploid")
                    p_path = float(sp.chain.part_models[0].pi[sp.chain_target[0]])
                    for ti in range(len(parts) - 1):
                        p_path *= float(sp.chain.transitions[ti][sp.chain_target[ti], sp.chain_target[ti + 1]])
                    pi_c = float(np.clip(1.0 - (1.0 - p_path) ** 2, 0.005, 0.50))
                    out_l.append(locus_obs_from_binary_posterior(
                        p_c, pi_c, locus_id=sp.locus_id, chrom=sp.chrom, tier=sp.tier
                    ))
                else:
                    assert sp.draws_all is not None
                    obs = sp.draws_all[p_rows]
                    out_l.append(locus_obs_from_two_copy(
                        obs, sp.model, locus_id=sp.locus_id, chrom=sp.chrom, tier=sp.tier, mode="pseudohaploid"
                    ))
            return tuple(out_l)

        epochs.append(EpochData(
            epoch=t,
            loci_disc=_perm_loci(d_rows),
            loci_rep=_perm_loci(r_rows),
            cov_disc=cov_d,
            cov_rep=cov_r,
        ))
    return epochs


# ---------------------------------------------------------------------------
# Worker execution, threshold calibration, confusion matrices & bootstrap CIs
# ---------------------------------------------------------------------------

def _run_task(task: dict[str, Any]) -> dict[str, Any]:
    st = _STATE
    assert st is not None
    kind = task["kind"]
    th = TrackerThresholds(**task["thresholds"])
    ladders = tuple(task["ladders"])
    run_baselines = bool(task.get("run_baselines", False))

    if kind == "S1":
        n_d = st.tail_n_disc if task.get("sparse_tail") else st.horizon_n_disc
        n_r = st.tail_n_rep if task.get("sparse_tail") else st.horizon_n_rep
        ep_map = _simulate_s1_replicate(
            st,
            split_half=task["split_half"],
            regime=task["regime"],
            subtype=task["subtype"],
            freq_tier=task["freq_tier"],
            breadth_l=task["breadth_l"],
            n_cand=task["n_cand"],
            ladders=ladders,
            n_disc_sched=n_d,
            n_rep_sched=n_r,
            seed_token=task["seed_token"],
        )
        res_by_lad: dict[str, Any] = {}
        for lad in ladders:
            eps = ep_map[lad]
            # Fit EM summaries and cross-epoch cache once so AnchoredCore reuses them with zero extra work
            sums_main = [summarize_epoch(ep, th, use_covariates=True, hard_binary=False) for ep in eps]
            ce_cache = prepare_cross_epoch_cache(sums_main)
            call = classify_evolution(
                eps, th, seed_token=f"{task['seed_token']}|{lad}",
                precomputed_summaries=sums_main, cross_epoch_cache=ce_cache,
            )
            entry: dict[str, Any] = {
                "label": call.label,
                "subtype": call.subtype,
                "epoch_k": list(call.epoch_k),
                "epoch_dll_raw": list(call.epoch_dll_raw),
                "epoch_dll_adj": list(call.epoch_dll_adj),
                "endpoint_j_state": call.endpoint_j_state,
                "endpoint_j_locus": call.endpoint_j_locus,
                "endpoint_iso": call.endpoint_iso,
                "perm_p_chain": call.perm_p_chain,
                "flank_llr": call.flank_llr,
                "mid_presence_ratio": call.mid_presence_ratio,
                "mid_eff_carriers": call.mid_eff_carriers,
            }
            if task.get("record_evidence_features") and call.evidence is not None:
                ev = call.evidence
                entry["evidence_record"] = {
                    "cell": task["cell"],
                    "regime": task["regime"],
                    "subtype": task["subtype"],
                    "call_label": call.label,
                    "call_subtype": call.subtype,
                    "breadth_l": ev.existence.max_active_breadth,
                    "tier_mix": ev.observation_envelope["tier_mix"],
                    "history_evaluable": ev.history.evaluable,
                    "unresolved_reason": ev.history.unresolved_reason,
                    "existence_features": ev.existence_features,
                    "history_features": ev.history_features,
                    "h3_actively_refuted": ev.history.competitor_refutation["h3_actively_refuted"],
                    "h2_actively_refuted": ev.history.competitor_refutation["h2_actively_refuted"],
                }
            if run_baselines and lad == "L3":
                c_bin = classify_evolution(eps, th, hard_binary=True, seed_token=f"{task['seed_token']}|bin")
                c_anc = classify_evolution(
                    eps, th, anchored_core_only=True, seed_token=f"{task['seed_token']}|anc",
                    precomputed_summaries=sums_main, cross_epoch_cache=ce_cache,
                )
                c_raw = classify_evolution(eps, th, use_covariates=False, seed_token=f"{task['seed_token']}|raw")
                c_sgl = classify_evolution(eps, th, single_locus_only=True, seed_token=f"{task['seed_token']}|sgl")
                entry["baselines"] = {
                    "HardBinary": {"label": c_bin.label, "subtype": c_bin.subtype},
                    "AnchoredCore": {"label": c_anc.label, "subtype": c_anc.subtype},
                    "Unadjusted_Raw": {"label": c_raw.label, "subtype": c_raw.subtype},
                    "SingleLocus_Marginal": {"label": c_sgl.label, "subtype": c_sgl.subtype},
                }
            res_by_lad[lad] = entry
        return {
            "grid": task["grid"],
            "cell": task["cell"],
            "regime": task["regime"],
            "subtype": task["subtype"],
            "rep": task["rep"],
            "results": res_by_lad,
        }

    if kind == "S2":
        ep_map = _simulate_s2_replicate(
            st,
            split_half=task["split_half"],
            subtype=task["subtype"],
            freq_tier=task["freq_tier"],
            ladders=ladders,
            n_disc_sched=st.horizon_n_disc,
            n_rep_sched=st.horizon_n_rep,
            seed_token=task["seed_token"],
        )
        # Compute both 5-horizon and coarsened 3-horizon (Pre-1000 BCE, 1000 BCE-500 CE, >=500 CE) summaries
        res_by_lad = {}
        for lad in ladders:
            eps = ep_map[lad]
            call = classify_evolution(eps, th, seed_token=f"{task['seed_token']}|{lad}")
            # Coarsened 3-horizon pooling: merge H0+H1 -> early, H2 -> mid, H3+H4 -> late
            s2_3h = _score_s2_3horizon(eps, th)
            res_by_lad[lad] = {
                "label": call.label,
                "subtype": call.subtype,
                "diagnostics": call.diagnostics,
                "coarsened_3horizon": s2_3h,
            }
        return {
            "grid": task["grid"],
            "cell": task["cell"],
            "regime": task["regime"],
            "subtype": task["subtype"],
            "rep": task["rep"],
            "results": res_by_lad,
        }

    if kind == "N1b":
        eps = _simulate_n1b_empirical_replicate(
            st,
            split_half=task["split_half"],
            n_cand=task["n_cand"],
            seed_token=task["seed_token"],
        )
        call = classify_evolution(eps, th, seed_token=f"{task['seed_token']}|L3")
        entry_n1b: dict[str, Any] = {
            "label": call.label,
            "subtype": call.subtype,
            "epoch_dll_raw": list(call.epoch_dll_raw),
            "epoch_dll_adj": list(call.epoch_dll_adj),
        }
        if task.get("record_evidence_features") and call.evidence is not None:
            ev = call.evidence
            entry_n1b["evidence_record"] = {
                "cell": task["cell"],
                "regime": "N1",
                "subtype": "N1b",
                "call_label": call.label,
                "call_subtype": call.subtype,
                "breadth_l": ev.existence.max_active_breadth,
                "tier_mix": ev.observation_envelope["tier_mix"],
                "history_evaluable": ev.history.evaluable,
                "unresolved_reason": ev.history.unresolved_reason,
                "existence_features": ev.existence_features,
                "history_features": ev.history_features,
                "h3_actively_refuted": ev.history.competitor_refutation["h3_actively_refuted"],
                "h2_actively_refuted": ev.history.competitor_refutation["h2_actively_refuted"],
            }
        else:
            c_raw = classify_evolution(eps, th, use_covariates=False, seed_token=f"{task['seed_token']}|raw")
            entry_n1b["baselines"] = {"Unadjusted_Raw": {"label": c_raw.label, "subtype": c_raw.subtype}}
        return {
            "grid": task["grid"],
            "cell": task["cell"],
            "regime": "N1",
            "subtype": "N1b",
            "rep": task["rep"],
            "results": {"L3": entry_n1b},
        }

    raise ValueError(f"Unknown task kind {kind!r}")


def _parallel(fn, items: list[dict[str, Any]], workers: int) -> list[dict[str, Any]]:
    if workers == 1 or len(items) <= 1:
        return [fn(x) for x in items]
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
        return list(pool.map(fn, items))


def _target_label(regime: str, subtype: str) -> str:
    if regime == "N2":
        return "ABSTAIN" if subtype == "N2a" else "H1"
    return regime


def _summarize_records(
    rows: list[dict[str, Any]],
    ladder: str,
    *,
    baseline_key: str | None = None,
) -> dict[str, Any]:
    """Compute 7x7 confusion + abstention matrix, subtype table, precision/recall, and gates."""
    conf: dict[str, dict[str, int]] = {r: {p: 0 for p in TOP_LABELS} for r in REGIMES_M1}
    sub_conf: dict[str, dict[str, int]] = defaultdict(lambda: {p: 0 for p in TOP_LABELS})

    pos_called = 0
    pos_correct = 0
    pos_total = 0
    n1_total = 0
    n1_fp_h = 0
    n2a_total = 0
    n2a_abstain = 0
    n2a_false_h4 = 0
    n2b_total = 0
    n2b_rescued_h1 = 0
    n2b_false_h4 = 0
    h1b_total = 0
    h1b_correct = 0

    for row in rows:
        reg = row["regime"]
        sub = row["subtype"]
        entry = row["results"][ladder]
        pred = entry["baselines"][baseline_key]["label"] if baseline_key else entry["label"]
        pred_sub = entry["baselines"][baseline_key]["subtype"] if baseline_key else entry["subtype"]
        if reg in conf:
            conf[reg][pred] += 1
        sub_conf[sub][pred] += 1

        if reg in ("H1", "H2", "H3", "H4", "H5"):
            pos_total += 1
            if pred in ("H1", "H2", "H3", "H4", "H5"):
                pos_called += 1
                if pred == reg:
                    pos_correct += 1
            if sub in ("H1b_loc", "H1b_all"):
                h1b_total += 1
                if pred == "H1":
                    h1b_correct += 1
        elif reg == "N1":
            n1_total += 1
            if pred in ("H1", "H2", "H3", "H4", "H5"):
                n1_fp_h += 1
        elif sub == "N2a":
            n2a_total += 1
            if pred == "ABSTAIN":
                n2a_abstain += 1
            if pred == "H4":
                n2a_false_h4 += 1
        elif sub == "N2b":
            n2b_total += 1
            if pred == "H1":
                n2b_rescued_h1 += 1
            if pred == "H4":
                n2b_false_h4 += 1

    # Macro F1 across H1..H5
    f1s: list[float] = []
    per_regime: dict[str, dict[str, Any]] = {}
    for r in ("H1", "H2", "H3", "H4", "H5"):
        tp = conf[r][r]
        tot_r = sum(conf[r].values())
        pred_r = sum(conf[x][r] for x in REGIMES_M1)
        prec = tp / pred_r if pred_r > 0 else 0.0
        rec_r = tp / tot_r if tot_r > 0 else 0.0
        f1 = (2.0 * prec * rec_r / (prec + rec_r)) if (prec + rec_r) > 0 else 0.0
        if tot_r > 0:
            f1s.append(f1)
            per_regime[r] = {
                "n": tot_r,
                "correct": tp,
                "abstain": conf[r]["ABSTAIN"],
                "recall": round(rec_r, 4),
                "precision": round(prec, 4),
                "f1": round(f1, 4),
            }

    precision_called = (pos_correct / pos_called) if pos_called > 0 else None
    recall_pos = (pos_correct / pos_total) if pos_total > 0 else None
    return {
        "n_total": len(rows),
        "confusion_7x7": conf,
        "by_subtype": {k: dict(v) for k, v in sorted(sub_conf.items())},
        "per_regime": per_regime,
        "pos_total": pos_total,
        "pos_called": pos_called,
        "pos_correct": pos_correct,
        "precision_among_called": None if precision_called is None else round(precision_called, 4),
        "recall_positive": None if recall_pos is None else round(recall_pos, 4),
        "macro_f1_h1_h5": round(float(np.mean(f1s)), 4) if f1s else None,
        "n1_total": n1_total,
        "n1_false_history": n1_fp_h,
        "n1_fpr": round(n1_fp_h / n1_total, 4) if n1_total else None,
        "n2a_total": n2a_total,
        "n2a_abstain": n2a_abstain,
        "n2a_abstain_rate": round(n2a_abstain / n2a_total, 4) if n2a_total else None,
        "n2a_false_h4": n2a_false_h4,
        "n2a_false_h4_rate": round(n2a_false_h4 / n2a_total, 4) if n2a_total else None,
        "n2b_total": n2b_total,
        "n2b_rescued_h1": n2b_rescued_h1,
        "n2b_false_h4": n2b_false_h4,
        "h1b_total": h1b_total,
        "h1b_correct": h1b_correct,
        "h1b_recall": round(h1b_correct / h1b_total, 4) if h1b_total else None,
    }


def _paired_bootstrap_f1_diff(
    rows: list[dict[str, Any]],
    ladder: str,
    baseline_key: str,
    *,
    n_boot: int = 2000,
    seed_token: str = "boot-f1",
) -> dict[str, Any]:
    """Paired bootstrap 95% CI for macro-F1 (H1-H5) and N1-specificity lift over a baseline."""
    rng = np.random.default_rng(_seed(seed_token))
    n = len(rows)
    if n == 0:
        return {}
    # Encode arrays for fast resampling
    reg_idx = {r: i for i, r in enumerate(REGIMES_M1)}
    lab_idx = {l: i for i, l in enumerate(TOP_LABELS)}
    y_true = np.array([reg_idx[r["regime"]] for r in rows], dtype=np.int8)
    y_main = np.array([lab_idx[r["results"][ladder]["label"]] for r in rows], dtype=np.int8)
    y_base = np.array([lab_idx[r["results"][ladder]["baselines"][baseline_key]["label"]] for r in rows], dtype=np.int8)

    def _macro_f1(yt: np.ndarray, yp: np.ndarray) -> float:
        f1s = []
        for c in range(5):
            tp = int(((yt == c) & (yp == c)).sum())
            tot = int((yt == c).sum())
            pr = int((yp == c).sum())
            if tot == 0:
                continue
            p = tp / pr if pr > 0 else 0.0
            r = tp / tot
            f1s.append((2.0 * p * r / (p + r)) if (p + r) > 0 else 0.0)
        return float(np.mean(f1s)) if f1s else 0.0

    def _n1_spec(yt: np.ndarray, yp: np.ndarray) -> float:
        m = yt == 5
        tot = int(m.sum())
        if tot == 0:
            return 1.0
        fp = int((m & (yp < 5)).sum())
        return 1.0 - fp / tot

    obs_f1_d = _macro_f1(y_true, y_main) - _macro_f1(y_true, y_base)
    obs_sp_d = _n1_spec(y_true, y_main) - _n1_spec(y_true, y_base)
    f1_diffs = np.empty(n_boot, dtype=np.float64)
    sp_diffs = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt = y_true[idx]
        f1_diffs[b] = _macro_f1(yt, y_main[idx]) - _macro_f1(yt, y_base[idx])
        sp_diffs[b] = _n1_spec(yt, y_main[idx]) - _n1_spec(yt, y_base[idx])
    return {
        "macro_f1_diff": round(obs_f1_d, 4),
        "macro_f1_ci95": [round(float(np.quantile(f1_diffs, 0.025)), 4), round(float(np.quantile(f1_diffs, 0.975)), 4)],
        "n1_spec_diff": round(obs_sp_d, 4),
        "n1_spec_ci95": [round(float(np.quantile(sp_diffs, 0.025)), 4), round(float(np.quantile(sp_diffs, 0.975)), 4)],
    }


def _build_tasks_for_grid(
    grid: str,
    cell: str,
    *,
    split_half: int,
    n_per_regime: int,
    freq_tier: str,
    breadth_l: int,
    n_cand: int,
    ladders: tuple[str, ...],
    thresholds: TrackerThresholds,
    run_baselines: bool = False,
    sparse_tail: bool = False,
    seed_prefix: str = "evo-bench-v1",
) -> list[dict[str, Any]]:
    tasks: list[dict[str, Any]] = []
    th_dict = asdict(thresholds)
    for reg in REGIMES_M1:
        subs = SUBTYPE_SCHEDULES[reg]
        for rep in range(n_per_regime):
            sub = subs[rep % len(subs)]
            tasks.append({
                "kind": "S1",
                "grid": grid,
                "cell": cell,
                "split_half": split_half,
                "regime": reg,
                "subtype": sub,
                "rep": rep,
                "freq_tier": freq_tier,
                "breadth_l": breadth_l,
                "n_cand": n_cand,
                "ladders": list(ladders),
                "thresholds": th_dict,
                "run_baselines": run_baselines,
                "sparse_tail": sparse_tail,
                "seed_token": f"{seed_prefix}|{grid}|{cell}|h{split_half}|{reg}|{sub}|{rep}",
            })
    return tasks


def _build_s2_tasks(
    grid: str,
    cell: str,
    *,
    split_half: int,
    n_per_regime: int,
    freq_tier: str,
    ladders: tuple[str, ...],
    thresholds: TrackerThresholds,
) -> list[dict[str, Any]]:
    tasks: list[dict[str, Any]] = []
    th_dict = asdict(thresholds)
    s2_specs = [("H2", "H2b"), ("H4", "H4b"), ("H5", "H5a_S2"), ("N1", "N1_S2")]
    for reg, sub in s2_specs:
        for rep in range(n_per_regime):
            tasks.append({
                "kind": "S2",
                "grid": grid,
                "cell": cell,
                "split_half": split_half,
                "regime": reg,
                "subtype": sub,
                "rep": rep,
                "freq_tier": freq_tier,
                "ladders": list(ladders),
                "thresholds": th_dict,
                "seed_token": f"evo-bench-v1|{grid}|{cell}|h{split_half}|{reg}|{sub}|{rep}",
            })
    return tasks


def _score_s2_3horizon(eps: list[EpochData], th: TrackerThresholds) -> dict[str, Any]:
    """Evaluate Tier S2 after pooling into 3 coarse horizons: (H0+H1), (H2), (H3+H4)."""
    from pattern_atlas.models.evolution import score_tier_s2_epoch

    if not eps[0].s2_disc:
        return {"label": "ABSTAIN", "subtype": "ABSTAIN_LOW_POWER"}
    n_pairs = len(eps[0].s2_disc)

    def _concat_s2(idxs: tuple[int, ...], p_idx: int, split: str) -> TierS2Observation:
        items = [getattr(eps[t], split)[p_idx] for t in idxs]
        return TierS2Observation(
            pair_id=items[0].pair_id,
            focal_chrom=items[0].focal_chrom,
            partner_chrom=items[0].partner_chrom,
            cell_post=np.vstack([x.cell_post for x in items]),
            partner_post=np.concatenate([x.partner_post for x in items]),
        )

    best_flip = (0.0, -1)
    best_reassem = (0.0, -1)
    early_act: set[int] = set()
    late_act: set[int] = set()
    any_pow = False
    for p_idx in range(n_pairs):
        s_e = score_tier_s2_epoch(_concat_s2((0, 1), p_idx, "s2_disc"), _concat_s2((0, 1), p_idx, "s2_rep"))
        s_m = score_tier_s2_epoch(_concat_s2((2,), p_idx, "s2_disc"), _concat_s2((2,), p_idx, "s2_rep"))
        s_l = score_tier_s2_epoch(_concat_s2((3, 4), p_idx, "s2_disc"), _concat_s2((3, 4), p_idx, "s2_rep"))
        if not (s_e.underpowered and s_m.underpowered and s_l.underpowered):
            any_pow = True
        ze = s_e.z_rep if (s_e.contrast_rep * s_e.contrast_disc > 0) else 0.0
        zm = s_m.z_rep if (s_m.contrast_rep * s_m.contrast_disc > 0) else 0.0
        zl = s_l.z_rep if (s_l.contrast_rep * s_l.contrast_disc > 0) else 0.0
        if not s_e.underpowered and abs(ze) >= th.theta_s2_z:
            early_act.add(p_idx)
        if not s_l.underpowered and abs(zl) >= th.theta_s2_z:
            late_act.add(p_idx)
        if (not s_e.underpowered) and (not s_l.underpowered) and (s_e.contrast_rep * s_l.contrast_rep < 0):
            zf = abs(s_e.contrast_rep - s_l.contrast_rep) / math.sqrt(s_e.se_rep ** 2 + s_l.se_rep ** 2)
            if abs(ze) >= 0.75 * th.theta_s2_z and abs(zl) >= 0.75 * th.theta_s2_z and zf >= th.theta_s2_flip_z:
                if zf > best_flip[0]:
                    best_flip = (zf, p_idx)
        if (not s_e.underpowered) and (not s_m.underpowered) and (not s_l.underpowered):
            if abs(ze) >= th.theta_s2_z and abs(zm) < 1.5 and abs(zl) >= th.theta_s2_z:
                sc = min(abs(ze), abs(zl)) - abs(zm)
                if sc > best_reassem[0]:
                    best_reassem = (sc, p_idx)

    if not any_pow:
        return {"label": "ABSTAIN", "subtype": "ABSTAIN_LOW_POWER"}
    if best_flip[1] >= 0:
        return {"label": "H2", "subtype": "H2b"}
    if early_act and late_act and early_act.isdisjoint(late_act):
        return {"label": "H5", "subtype": "H5a_S2"}
    if best_reassem[1] >= 0:
        return {"label": "H4", "subtype": "H4b"}
    if not early_act and not late_act:
        return {"label": "N1", "subtype": "NULL_ANCESTRY"}
    return {"label": "ABSTAIN", "subtype": "ABSTAIN_AMBIGUOUS"}


def _run_cal_multi_task(task: dict[str, Any]) -> dict[str, Any]:
    """Simulate one Calibration replicate once and evaluate all candidate threshold tuples."""
    st = _STATE
    assert st is not None
    ep_map = _simulate_s1_replicate(
        st,
        split_half=0,
        regime=task["regime"],
        subtype=task["subtype"],
        freq_tier="Mixed",
        breadth_l=4,
        n_cand=12,
        ladders=("L3",),
        n_disc_sched=st.horizon_n_disc,
        n_rep_sched=st.horizon_n_rep,
        seed_token=task["seed_token"],
    )
    eps = ep_map["L3"]
    # Fit EM and cross-epoch nominations once per Calibration replicate
    base_th = TrackerThresholds(theta_adj=12.0, theta_k2=3.0)
    sums_once = [summarize_epoch(ep, base_th, use_covariates=True, hard_binary=False) for ep in eps]
    ce_cache = prepare_cross_epoch_cache(sums_once)
    # Evaluate all candidate threshold configs on the exact same precomputed EpochSummary + cache
    calls_by_cand: dict[str, dict[str, str]] = {}
    for ci, th_dict in enumerate(task["candidate_thresholds"]):
        th = TrackerThresholds(**th_dict)
        c = classify_evolution(
            eps, th, seed_token=f"{task['seed_token']}|c{ci}",
            precomputed_summaries=sums_once, cross_epoch_cache=ce_cache,
        )
        calls_by_cand[str(ci)] = {"label": c.label, "subtype": c.subtype}
    return {
        "regime": task["regime"],
        "subtype": task["subtype"],
        "rep": task["rep"],
        "by_cand": calls_by_cand,
    }


def _calibrate_thresholds_on_cal_half(
    workers: int,
    n_cal: int,
) -> tuple[TrackerThresholds, dict[str, Any]]:
    """Select decision thresholds strictly on the disjoint Calibration half (split_half=0) on L3."""
    candidates = [
        # theta_adj=4.0 with 3 Fisher-z effect-size change strictness levels
        TrackerThresholds(
            theta_adj=4.0, theta_raw=5.0, theta_k2=3.0, theta_decouple=2.8,
            theta_flank_cont=2.0, theta_flank_orth=-2.0,
            theta_pair_within=1.8, theta_pair_late_min=2.6, theta_pair_jump=2.2,
            theta_br_anc=1.8, theta_br_attach=2.0, theta_br_excl=1.8, theta_br_jump=1.6,
        ),
        TrackerThresholds(
            theta_adj=4.0, theta_raw=5.0, theta_k2=3.0, theta_decouple=2.8,
            theta_flank_cont=2.0, theta_flank_orth=-2.0,
            theta_pair_within=2.0, theta_pair_late_min=3.0, theta_pair_jump=2.5,
            theta_br_anc=2.0, theta_br_attach=2.2, theta_br_excl=2.0, theta_br_jump=1.9,
        ),
        TrackerThresholds(
            theta_adj=4.0, theta_raw=5.0, theta_k2=3.0, theta_decouple=2.8,
            theta_flank_cont=2.0, theta_flank_orth=-2.0,
            theta_pair_within=2.3, theta_pair_late_min=3.3, theta_pair_jump=2.8,
            theta_br_anc=2.2, theta_br_attach=2.4, theta_br_excl=2.3, theta_br_jump=2.2,
        ),
        # theta_adj=5.5 with 3 Fisher-z effect-size change strictness levels
        TrackerThresholds(
            theta_adj=5.5, theta_raw=6.0, theta_k2=4.0, theta_decouple=3.5,
            theta_flank_cont=2.0, theta_flank_orth=-2.0,
            theta_pair_within=1.8, theta_pair_late_min=2.6, theta_pair_jump=2.2,
            theta_br_anc=1.8, theta_br_attach=2.0, theta_br_excl=1.8, theta_br_jump=1.6,
        ),
        TrackerThresholds(
            theta_adj=5.5, theta_raw=6.0, theta_k2=4.0, theta_decouple=3.5,
            theta_flank_cont=2.0, theta_flank_orth=-2.0,
            theta_pair_within=2.1, theta_pair_late_min=3.1, theta_pair_jump=2.6,
            theta_br_anc=2.0, theta_br_attach=2.3, theta_br_excl=2.1, theta_br_jump=2.0,
        ),
        TrackerThresholds(
            theta_adj=5.5, theta_raw=6.0, theta_k2=4.0, theta_decouple=3.5,
            theta_flank_cont=2.0, theta_flank_orth=-2.0,
            theta_pair_within=2.4, theta_pair_late_min=3.4, theta_pair_jump=2.9,
            theta_br_anc=2.2, theta_br_attach=2.5, theta_br_excl=2.4, theta_br_jump=2.3,
        ),
        # Higher theta_adj=7.0 and 9.0 guards
        TrackerThresholds(
            theta_adj=7.0, theta_raw=7.5, theta_k2=5.0, theta_decouple=4.0,
            theta_flank_cont=2.0, theta_flank_orth=-2.0,
            theta_pair_within=2.1, theta_pair_late_min=3.1, theta_pair_jump=2.6,
            theta_br_anc=2.0, theta_br_attach=2.3, theta_br_excl=2.1, theta_br_jump=2.0,
        ),
        TrackerThresholds(
            theta_adj=7.0, theta_raw=7.5, theta_k2=5.0, theta_decouple=4.0,
            theta_flank_cont=2.0, theta_flank_orth=-2.0,
            theta_pair_within=2.5, theta_pair_late_min=3.5, theta_pair_jump=3.0,
            theta_br_anc=2.3, theta_br_attach=2.6, theta_br_excl=2.5, theta_br_jump=2.4,
        ),
        TrackerThresholds(
            theta_adj=9.0, theta_raw=9.0, theta_k2=6.5, theta_decouple=4.5,
            theta_flank_cont=2.5, theta_flank_orth=-2.5,
            theta_pair_within=2.6, theta_pair_late_min=3.6, theta_pair_jump=3.2,
            theta_br_anc=2.4, theta_br_attach=2.6, theta_br_excl=2.6, theta_br_jump=2.5,
        ),
    ]
    cand_dicts = [asdict(th) for th in candidates]
    tasks: list[dict[str, Any]] = []
    for reg in REGIMES_M1:
        subs = SUBTYPE_SCHEDULES[reg]
        for rep in range(n_cal):
            sub = subs[rep % len(subs)]
            tasks.append({
                "regime": reg,
                "subtype": sub,
                "rep": rep,
                "candidate_thresholds": cand_dicts,
                "seed_token": f"evo-bench-v1|CAL|M1_L3|h0|{reg}|{sub}|{rep}",
            })
    multi_rows = _parallel(_run_cal_multi_task, tasks, workers)

    best_th = candidates[0]
    best_key: tuple[int, float, float] = (-1, -1.0, -1.0)
    cal_reports: list[dict[str, Any]] = []

    for ci, th in enumerate(candidates):
        rows_ci = [
            {
                "regime": r["regime"],
                "subtype": r["subtype"],
                "rep": r["rep"],
                "results": {"L3": r["by_cand"][str(ci)]},
            }
            for r in multi_rows
        ]
        summ = _summarize_records(rows_ci, "L3")
        n1_ok = (summ["n1_false_history"] <= max(2, int(round(0.0625 * max(summ["n1_total"], 1)))))
        n2_ok = (summ["n2a_false_h4"] <= max(1, int(round(0.05 * max(summ["n2a_total"], 1)))))
        prec = float(summ["precision_among_called"] or 0.0)
        f1 = float(summ["macro_f1_h1_h5"] or 0.0)
        abst = float(summ["n2a_abstain_rate"] or 0.0)
        key = (int(n1_ok and n2_ok and prec >= 0.90), round(f1 + 0.25 * abst, 4), round(prec, 4))
        cal_reports.append({
            "cand_idx": ci,
            "theta_adj": th.theta_adj,
            "theta_k2": th.theta_k2,
            "theta_pair_within": th.theta_pair_within,
            "theta_pair_jump": th.theta_pair_jump,
            "theta_br_excl": th.theta_br_excl,
            "theta_br_jump": th.theta_br_jump,
            "n1_fpr": summ["n1_fpr"],
            "n2a_abstain_rate": summ["n2a_abstain_rate"],
            "n2a_false_h4_rate": summ["n2a_false_h4_rate"],
            "precision_among_called": summ["precision_among_called"],
            "recall_positive": summ["recall_positive"],
            "macro_f1_h1_h5": summ["macro_f1_h1_h5"],
            "h1b_recall": summ["h1b_recall"],
        })
        if key > best_key:
            best_key = key
            best_th = th

    return best_th, {"n_per_regime": n_cal, "candidates": cal_reports, "selected": asdict(best_th)}


_LOAD_CTX: dict[str, Any] | None = None


def _load_one_chrom_worker(chrom: int) -> dict[str, Any]:
    ctx = _LOAD_CTX
    assert ctx is not None
    packed = ctx["packed"]
    all_rows = ctx["all_rows"]
    pcs, cov_gw = project_pca_ridge(packed, all_rows, ctx["loco_suite"][chrom])
    sd = np.where(pcs.std(axis=0) > 1e-6, pcs.std(axis=0), 1.0)
    pcs_std = (pcs - pcs.mean(axis=0)) / sd
    st_lbl, _ = build_pc_strata(pcs, ctx["assay_cat"], cov_gw)
    c_loci = _load_chrom_loci(
        chrom,
        ctx["store"],
        packed,
        all_rows,
        ctx["cat_idx"],
        ctx["positions"],
        ctx["clusters_by_chrom"][chrom],
        ctx["sld_by_chrom"][chrom],
        ctx["lc_by_chrom"][chrom],
        max_per_tier=20,
    )
    return {
        "chrom": chrom,
        "pcs_std": pcs_std,
        "st_lbl": st_lbl,
        "loci": c_loci,
    }


def _load_state(args: argparse.Namespace) -> BenchmarkState:
    global _LOAD_CTX
    t0 = time.time()
    versions = toolkit_versions()
    if versions != TOOLKIT_PIN:
        raise ValueError(f"Expected pinned Discovery toolkit {TOOLKIT_PIN}, got {versions}")
    if file_sha256(args.store / "manifest.json") != STORE_MANIFEST_PIN:
        raise ValueError("Store manifest digest mismatch")
    for fname in ("merge_manifest.tsv", "panel.tsv", "panel.npz"):
        if file_sha256(args.panel_dir / fname) != PINS["catalog"][fname]:
            raise ValueError(f"Panel input mismatch: {fname}")
    if file_sha256(args.panel_dir / "markers.snp") != GRID:
        raise ValueError("markers.snp digest mismatch")

    print("[0.0s] Loading atlas-catalog, release dates, and pinned partition...", flush=True)
    store = AtlasStore.load(args.store, load_profiles=True, load_incidences=False)
    plan, _ = build_catalog_partition(
        release_dir=args.release_dir,
        roster_path=args.panel_dir / "panel.tsv",
        markers_path=args.panel_dir / "markers.snp",
        chroms=CHROMS,
        expected_collection=COLLECTION,
        review_policy="catalog_with_udg_damage",
    )
    check_partition(store, plan)
    src = read_intervals(args.release_dir, COLLECTION)
    packed, roster, tv = load_packed_panel(args.panel_dir)
    positions, _ = physical_regions(args.panel_dir / "markers.snp")

    roles = plan["roles"]
    cat_entries = roles["catalog"]
    ref_entries = roles["reference"]
    fit_entries = roles["fit"]
    all_entries = cat_entries + ref_entries + fit_entries
    n_cat, n_ref = len(cat_entries), len(ref_entries)
    all_rows = np.array([r[0] for r in all_entries], dtype=np.int64)

    pid_to_all = {r[5]: i for i, r in enumerate(all_entries)}
    cat_idx = np.arange(0, n_cat, dtype=np.int64)
    ref_reps = representative_rows(ref_entries)
    fit_reps = representative_rows(fit_entries)
    held_all_idx = np.array([pid_to_all[r[5]] for r in (ref_reps + fit_reps)], dtype=np.int64)

    # Map each person to atomic family_unit half (0=Cal, 1=Eval), horizon (0..4), and assay class
    horizon_id = np.empty(len(all_entries), dtype=np.int8)
    assay_cat = np.empty(len(all_entries), dtype=np.int8)
    person_half = np.empty(len(all_entries), dtype=np.int8)
    is_cat = np.zeros(len(all_entries), dtype=bool)
    is_cat[cat_idx] = True
    is_held_rep = np.zeros(len(all_entries), dtype=bool)
    is_held_rep[held_all_idx] = True

    for i, entry in enumerate(all_entries):
        row_idx = entry[0]
        pid, gid = entry[5], entry[6]
        r_meta = roster[row_idx]
        p_meta = src.panel.people.get(gid, {})
        raw_ce = p_meta.get("mean_ce")
        if raw_ce is None or str(raw_ce).strip() == "":
            raw_ce = r_meta.get("mean_ce", "")
        ce = float(raw_ce)
        horizon_id[i] = _horizon_index(ce)
        assay = (p_meta.get("assay") or r_meta.get("assay") or "").strip()
        assay_cat[i] = _classify_assay(assay)
        fam = store.family_unit(pid)
        person_half[i] = _hash_half(f"person-half-v1|{fam}")

    # Compute exact atlas-catalog horizon sample sizes
    horizon_n_disc = tuple(int((is_cat & (horizon_id == h)).sum()) for h in range(N_HORIZONS))
    horizon_n_rep = tuple(int((is_held_rep & (horizon_id == h)).sum()) for h in range(N_HORIZONS))
    # Unbalanced 8-era tail stress (Paleo_Meso = 349 cat / 100 rep; Post_Med = 374 cat / 145 rep)
    tail_n_disc = (349, horizon_n_disc[1], horizon_n_disc[2], horizon_n_disc[3], 374)
    tail_n_rep = (100, horizon_n_rep[1], horizon_n_rep[2], horizon_n_rep[3], 145)

    ind_pools: dict[tuple[int, int, str], np.ndarray] = {}
    for half in (0, 1):
        for h in range(N_HORIZONS):
            ind_pools[(half, h, "disc")] = np.where((person_half == half) & is_cat & (horizon_id == h))[0]
            ind_pools[(half, h, "rep")] = np.where((person_half == half) & is_held_rep & (horizon_id == h))[0]

    print(f"[{time.time()-t0:.1f}s] Fitting LOCO PC1..PC10 on reference ({n_ref} people)...", flush=True)
    ref_rows = np.array([r[0] for r in ref_entries], dtype=np.int64)
    loco_suite = fit_loco_pca_suite(packed, tv, ref_rows, CHROMS)

    a_dum = np.column_stack([
        (assay_cat == 1).astype(np.float64),
        (assay_cat == 2).astype(np.float64),
        (assay_cat == 3).astype(np.float64),
    ])

    # Group store vertices by chromosome and load real locus pools + PCA projections in parallel
    clusters = extract_rare_clusters(store)
    clusters_by_chrom: dict[int, list[Any]] = {c: [] for c in CHROMS}
    for cl in clusters:
        clusters_by_chrom[cl.chrom].append(cl)

    sld_groups = defaultdict(lambda: defaultdict(list))
    for v in store.vertices.values():
        if v.builder == "short_ld":
            sld_groups[v.chrom][(v.start_cm, v.end_cm)].append(v)
    sld_by_chrom: dict[int, list[dict[str, Any]]] = {c: [] for c in CHROMS}
    for c in CHROMS:
        for (s_cm, e_cm), grp in sorted(sld_groups[c].items()):
            ordered = sorted(grp, key=lambda v: v.metadata["template_rank"])
            payloads = [store.profiles[v.profile_digest] for v in ordered]
            sld_by_chrom[c].append({
                "vids": [v.vertex_id for v in ordered],
                "start_cm": float(s_cm),
                "end_cm": float(e_cm),
                "cols": payloads[0]["cols"],
                "p_ref": payloads[0]["p_ref"],
                "seq": np.stack([p["seq"] for p in payloads]),
            })

    lc_by_chrom: dict[int, list[dict[str, Any]]] = {c: [] for c in CHROMS}
    for vid, v in sorted(store.vertices.items()):
        if v.builder == "local_combination":
            lc_by_chrom[v.chrom].append({
                "vid": vid,
                "parts": list(v.metadata["parts"]),
                "search": v.metadata["support"]["search"],
            })

    print(f"[{time.time()-t0:.1f}s] Projecting LOCO PCs & loading catalog locus pools across 22 autosomes ({args.workers} workers)...", flush=True)
    _LOAD_CTX = {
        "packed": packed,
        "all_rows": all_rows,
        "loco_suite": loco_suite,
        "assay_cat": assay_cat,
        "store": store,
        "cat_idx": cat_idx,
        "positions": positions,
        "clusters_by_chrom": clusters_by_chrom,
        "sld_by_chrom": sld_by_chrom,
        "lc_by_chrom": lc_by_chrom,
    }
    if args.workers == 1:
        chrom_loaded = [_load_one_chrom_worker(c) for c in CHROMS]
    else:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            chrom_loaded = list(pool.map(_load_one_chrom_worker, list(CHROMS)))
    _LOAD_CTX = None

    cov_by_chrom: dict[int, np.ndarray] = {}
    perm_strata_by_chrom: dict[int, np.ndarray] = {}
    pcs_sum = np.zeros((len(all_entries), 10), dtype=np.float64)
    loci_by_half_tier_chrom: dict[tuple[int, str, int], list[CatalogLocusSpec]] = defaultdict(list)
    all_loci_by_half_chrom: dict[tuple[int, int], list[CatalogLocusSpec]] = defaultdict(list)
    n_loaded = 0
    for item in chrom_loaded:
        c = item["chrom"]
        pcs_std = item["pcs_std"]
        pcs_sum += pcs_std
        cov_by_chrom[c] = np.column_stack([pcs_std, a_dum])
        perm_strata_by_chrom[c] = item["st_lbl"]
        for sp in item["loci"]:
            loci_by_half_tier_chrom[(sp.split_half, sp.tier, sp.chrom)].append(sp)
            all_loci_by_half_chrom[(sp.split_half, sp.chrom)].append(sp)
            n_loaded += 1
    cov_global = np.column_stack([pcs_sum / float(len(CHROMS)), a_dum])
    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    print(f"[{time.time()-t0:.1f}s] Loaded {n_loaded} real catalog loci (peak RSS {rss_mb:.1f} MiB).", flush=True)

    return BenchmarkState(
        loci_by_half_tier_chrom=dict(loci_by_half_tier_chrom),
        all_loci_by_half_chrom=dict(all_loci_by_half_chrom),
        ind_pools=ind_pools,
        horizon_n_disc=horizon_n_disc,
        horizon_n_rep=horizon_n_rep,
        tail_n_disc=tail_n_disc,
        tail_n_rep=tail_n_rep,
        cov_by_chrom=cov_by_chrom,
        perm_strata_by_chrom=perm_strata_by_chrom,
        cov_global=cov_global,
    )


def _build_evidence_cal_tasks(
    split_half: int,
    n_per_regime: int,
    thresholds: TrackerThresholds,
    *,
    seed_prefix: str,
    strata: tuple[tuple[str, str, int, int], ...],
) -> list[dict[str, Any]]:
    """Build multi-stratum L3 tasks for Phase 1 Existence + History calibrator fitting/validation."""
    th_dict = asdict(thresholds)
    h1_subs = ("H1_intact", "H1_static_k2", "H1a", "H1b_loc", "H1b_all")
    reg_specs: list[tuple[str, tuple[str, ...], int]] = [
        ("H1", h1_subs, n_per_regime),
        ("H2", ("H2a",), n_per_regime),
        ("H3", ("H3a", "H3b"), n_per_regime),
        ("H4", ("H4a",), n_per_regime),
        ("H5", ("H5a", "H5b"), n_per_regime),
        ("N1", ("N1a",), n_per_regime),
        ("N2", ("N2a", "N2b"), n_per_regime),
        ("H_pulse", ("H_pulse",), max(4, n_per_regime // 2)),
    ]
    tasks: list[dict[str, Any]] = []
    for cell_name, freq_tier, breadth_l, n_cand in strata:
        for reg, subs, n_rep in reg_specs:
            for rep in range(n_rep):
                sub = subs[rep % len(subs)]
                tasks.append({
                    "kind": "S1",
                    "grid": "EVCAL",
                    "cell": cell_name,
                    "split_half": split_half,
                    "regime": reg,
                    "subtype": sub,
                    "freq_tier": freq_tier,
                    "breadth_l": breadth_l,
                    "n_cand": n_cand,
                    "ladders": ["L3"],
                    "thresholds": th_dict,
                    "run_baselines": False,
                    "record_evidence_features": True,
                    "rep": rep,
                    "seed_token": f"{seed_prefix}|EVCAL|{cell_name}|{reg}|{sub}|h{split_half}|{rep}",
                })
    return tasks


def run_benchmark(args: argparse.Namespace) -> dict[str, Any]:
    global _STATE
    t_start = time.time()
    _STATE = _load_state(args)
    st = _STATE
    t_loaded = time.time()

    if args.calibrate_evidence:
        frozen_th = TrackerThresholds(
            theta_adj=4.0,
            theta_raw=5.0,
            theta_k2=3.0,
            theta_decouple=2.8,
            theta_pair_within=1.8,
            theta_pair_early_max=1.2,
            theta_pair_late_min=2.6,
            theta_pair_jump=2.2,
            theta_br_anc=1.8,
            theta_br_attach=2.0,
            theta_br_excl=1.8,
            theta_br_jump=1.6,
            min_pair_w=80.0,
            min_excl_w=20.0,
        )
        all_strata = (
            ("Mixed_L4", "Mixed", 4, 12),
            ("Rare_L4", "Rare", 4, 12),
            ("Mixed_L6", "Mixed", 6, 16),
            ("Mixed_L10", "Mixed", 10, 20),
        )
        if args.pilot:
            t_p0 = time.time()
            pilot_strata = (("Mixed_L6", "Mixed", 6, 16), ("Mixed_L10", "Mixed", 10, 20))
            p_tasks = _build_evidence_cal_tasks(
                split_half=0, n_per_regime=4, thresholds=frozen_th,
                seed_prefix="evo-evcal-pilot", strata=pilot_strata,
            )
            p_rows = _parallel(_run_task, p_tasks, args.workers)
            dt_p = time.time() - t_p0
            rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
            recs = [r["results"]["L3"]["evidence_record"] for r in p_rows]
            out = {
                "mode": "calibrate_evidence_pilot",
                "workers": args.workers,
                "load_sec": round(t_loaded - t_start, 2),
                "pilot_tasks": len(p_tasks),
                "pilot_sec": round(dt_p, 2),
                "sec_per_task_effective": round(dt_p / max(len(p_tasks), 1), 4),
                "peak_rss_mib": round(rss_mb, 1),
                "h1_intact_h3_refuted": sum(1 for x in recs if x["subtype"] == "H1_intact" and x["h3_actively_refuted"]),
                "h1_intact_h2_refuted": sum(1 for x in recs if x["subtype"] == "H1_intact" and x["h2_actively_refuted"]),
                "h1_intact_total": sum(1 for x in recs if x["subtype"] == "H1_intact"),
                "h_pulse_unresolved": sum(1 for x in recs if x["regime"] == "H_pulse" and not x["history_evaluable"]),
                "h_pulse_total": sum(1 for x in recs if x["regime"] == "H_pulse"),
            }
            print(json.dumps(out, indent=2), flush=True)
            _STATE = None
            return out

        n_rep_ev = args.n_evcal
        print(f"[{time.time()-t_start:.1f}s] Generating Phase 1 calibration train split (split_half=0, n={n_rep_ev}/regime x 4 strata)...", flush=True)
        train_tasks = _build_evidence_cal_tasks(
            split_half=0, n_per_regime=n_rep_ev, thresholds=frozen_th,
            seed_prefix="evo-evcal-train", strata=all_strata,
        )
        train_rows = _parallel(_run_task, train_tasks, args.workers)
        train_recs = [r["results"]["L3"]["evidence_record"] for r in train_rows]

        print(f"[{time.time()-t_start:.1f}s] Fitting continuous Existence + History calibrators strictly on split_half=0 ({len(train_recs)} reps)...", flush=True)
        cal, fit_diag = fit_evidence_calibrator(train_recs, seed_token="evo-evcal-fit")

        print(f"[{time.time()-t_start:.1f}s] Evaluating strictly out-of-sample on unseen split_half=1 (n={n_rep_ev}/regime x 4 strata + 64 N1b)...", flush=True)
        eval_tasks = _build_evidence_cal_tasks(
            split_half=1, n_per_regime=n_rep_ev, thresholds=frozen_th,
            seed_prefix="evo-evcal-eval", strata=all_strata,
        )
        n1b_tasks = [
            {
                "kind": "N1b", "grid": "EVCAL", "cell": f"N1b_C{12 if rep < 32 else 16}",
                "split_half": 1, "rep": rep, "n_cand": 12 if rep < 32 else 16,
                "ladders": ["L3"], "thresholds": asdict(frozen_th),
                "record_evidence_features": True,
                "seed_token": f"evo-evcal-eval|N1b|h1|{rep}",
            }
            for rep in range(64)
        ]
        eval_rows = _parallel(_run_task, eval_tasks + n1b_tasks, args.workers)
        eval_sim_recs = [r["results"]["L3"]["evidence_record"] for r in eval_rows if r["subtype"] != "N1b"]
        eval_n1b_recs = [r["results"]["L3"]["evidence_record"] for r in eval_rows if r["subtype"] == "N1b"]

        eval_overall = evaluate_evidence_calibrator(cal, eval_sim_recs)
        eval_by_cell = {
            cell: evaluate_evidence_calibrator(cal, [x for x in eval_sim_recs if x["cell"] == cell])
            for cell, _, _, _ in all_strata
        }
        # Subtype-specific H1 continuity calibration check on unseen split_half=1
        h1_sub_audit: dict[str, Any] = {}
        for sub_name in ("H1_intact", "H1_static_k2", "H1a", "H1b_loc", "H1b_all"):
            sub_recs = [x for x in eval_sim_recs if x["subtype"] == sub_name and x["call_label"] == "H1" and x["history_evaluable"]]
            ps = [cal.predict_history(x["history_features"])["H1"] for x in sub_recs]
            h1_sub_audit[sub_name] = {
                "n_called_h1": len(sub_recs),
                "n_strong_ge85": sum(p >= 0.85 for p in ps),
                "median_p_h1": round(float(np.median(ps)), 4) if ps else None,
                "max_p_h1": round(float(max(ps)), 4) if ps else None,
                "min_p_h1": round(float(min(ps)), 4) if ps else None,
                "h3_refuted_count": sum(1 for x in sub_recs if x["h3_actively_refuted"]),
                "h2_refuted_count": sum(1 for x in sub_recs if x["h2_actively_refuted"]),
            }
        # False H1 calls (true H2/H3 miscalled as H1) check on unseen split_half=1
        false_h1_recs = [
            x for x in eval_sim_recs
            if x["regime"] in ("H2", "H3", "H4", "H5") and x["call_label"] == "H1" and x["history_evaluable"]
        ]
        false_h1_ps = [cal.predict_history(x["history_features"])["H1"] for x in false_h1_recs]
        h1_sub_audit["false_H1_from_H2_H5"] = {
            "n_called_h1": len(false_h1_recs),
            "n_strong_ge85": sum(p >= 0.85 for p in false_h1_ps),
            "median_p_h1": round(float(np.median(false_h1_ps)), 4) if false_h1_ps else None,
            "max_p_h1": round(float(max(false_h1_ps)), 4) if false_h1_ps else None,
        }

        # N1b empirical permutation null check
        n1b_p_ex = [cal.predict_existence(x["existence_features"]) for x in eval_n1b_recs]
        n1b_strong_ex = sum(
            1 for x, p in zip(eval_n1b_recs, n1b_p_ex, strict=True)
            if x["existence_features"]["n_active_frac"] > 0.0 and p >= 0.85
        )
        n1b_called_h = sum(1 for x in eval_n1b_recs if x["call_label"] in ("H1", "H2", "H3", "H4", "H5"))
        rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        payload = {
            "mode": "calibrate_evidence",
            "environment": {
                "python": sys.version.split()[0],
                "numpy": np.__version__,
                "pattern_atlas": __version__,
                "toolkit": toolkit_versions(),
            },
            "pins": {
                "store_manifest": STORE_MANIFEST_PIN,
                "collection": COLLECTION,
                "merge_manifest": PINS["catalog"]["merge_manifest.tsv"],
                "markers_snp": GRID,
                "panel_tsv": PINS["catalog"]["panel.tsv"],
                "panel_npz": PINS["catalog"]["panel.npz"],
            },
            "frozen_thresholds": asdict(frozen_th),
            "strata": [list(s) for s in all_strata],
            "n_per_regime": n_rep_ev,
            "fit_diagnostics": fit_diag,
            "calibrator": cal.to_dict(),
            "out_of_sample_eval_overall": eval_overall,
            "out_of_sample_eval_by_cell": eval_by_cell,
            "out_of_sample_h1_subtype_audit": h1_sub_audit,
            "out_of_sample_n1b_empirical_null": {
                "n_replicates": len(eval_n1b_recs),
                "false_history_calls": n1b_called_h,
                "false_strong_existence": n1b_strong_ex,
                "max_p_present": round(float(max(n1b_p_ex)), 4) if n1b_p_ex else 0.0,
                "median_p_present": round(float(np.median(n1b_p_ex)), 4) if n1b_p_ex else 0.0,
            },
        }
        _STATE = None
        print(f"[{time.time()-t_start:.1f}s] Evidence calibration complete (peak RSS {rss_mb:.1f} MiB).", flush=True)
        return payload

    if args.pilot:
        # < 30 s pilot: 4 replicates per regime on L3 (Grid M1) to measure exact scaling & RAM
        t_p0 = time.time()
        th = TrackerThresholds()
        pilot_tasks = _build_tasks_for_grid(
            "PILOT", "M1_L3", split_half=0, n_per_regime=4,
            freq_tier="Mixed", breadth_l=4, n_cand=12, ladders=("L3",),
            thresholds=th, run_baselines=True,
        )
        pilot_rows = _parallel(_run_task, pilot_tasks, args.workers)
        t_p1 = time.time()
        dt_pilot = t_p1 - t_p0
        sec_per_rep_w = dt_pilot / len(pilot_tasks)
        rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        summ = _summarize_records(pilot_rows, "L3")
        out = {
            "mode": "pilot",
            "workers": args.workers,
            "load_sec": round(t_loaded - t_start, 2),
            "pilot_replicates": len(pilot_tasks),
            "pilot_sec": round(dt_pilot, 2),
            "sec_per_rep_effective": round(sec_per_rep_w, 3),
            "peak_rss_mib": round(rss_mb, 1),
            "horizon_n_disc": list(st.horizon_n_disc),
            "horizon_n_rep": list(st.horizon_n_rep),
            "pilot_summary_L3": summ,
        }
        print(json.dumps(out, indent=2), flush=True)
        _STATE = None
        return out

    if args.patch_eval:
        # Focused paired Phase 1 M1 + fresh unseen evo-bench-v2 evaluation of cross-epoch H2a/H3 patch
        n_cal = args.n_cal
        n_eval = args.n_eval_m1
        n_m2 = args.n_eval_m2
        print(f"[{time.time()-t_start:.1f}s] Calibrating patched tracker on Calibration half (n={n_cal}/regime)...", flush=True)
        frozen_th, cal_report = _calibrate_thresholds_on_cal_half(args.workers, n_cal)
        print(f"[{time.time()-t_start:.1f}s] Frozen calibrated thresholds: {asdict(frozen_th)}", flush=True)

        print(f"[{time.time()-t_start:.1f}s] Evaluating paired Phase 1 Grid M1 (L1/L2/L3 + baselines + N1b)...", flush=True)
        m1_v1_tasks = _build_tasks_for_grid(
            "M1", "Mixed_L4_C12", split_half=1, n_per_regime=n_eval,
            freq_tier="Mixed", breadth_l=4, n_cand=12, ladders=("L1", "L2", "L3"),
            thresholds=frozen_th, run_baselines=True, seed_prefix="evo-bench-v1",
        )
        m1_v1_rows = _parallel(_run_task, m1_v1_tasks, args.workers)
        n1b_v1_tasks = [
            {
                "kind": "N1b", "grid": "M1", "cell": "N1b_empirical", "split_half": 1, "rep": rep,
                "n_cand": 12, "ladders": ["L3"], "thresholds": asdict(frozen_th),
                "seed_token": f"evo-bench-v1|M1|N1b|h1|{rep}",
            }
            for rep in range(n_eval)
        ]
        n1b_v1_rows = _parallel(_run_task, n1b_v1_tasks, args.workers)

        print(f"[{time.time()-t_start:.1f}s] Evaluating fresh unseen evo-bench-v2 split (M1_L3, Mixed_L6, Rare_L4, N1b)...", flush=True)
        v2_m1_tasks = _build_tasks_for_grid(
            "M1", "Mixed_L4_C12", split_half=1, n_per_regime=n_eval,
            freq_tier="Mixed", breadth_l=4, n_cand=12, ladders=("L3",),
            thresholds=frozen_th, run_baselines=True, seed_prefix="evo-bench-v2",
        )
        v2_l6_tasks = _build_tasks_for_grid(
            "M2", "Mixed_L6_C16", split_half=1, n_per_regime=n_m2,
            freq_tier="Mixed", breadth_l=6, n_cand=16, ladders=("L3",),
            thresholds=frozen_th, seed_prefix="evo-bench-v2",
        )
        v2_r4_tasks = _build_tasks_for_grid(
            "M2", "Rare_L4_C12", split_half=1, n_per_regime=n_m2,
            freq_tier="Rare", breadth_l=4, n_cand=12, ladders=("L3",),
            thresholds=frozen_th, seed_prefix="evo-bench-v2",
        )
        v2_n1b_tasks = [
            {
                "kind": "N1b", "grid": "M1", "cell": "N1b_v2", "split_half": 1, "rep": rep,
                "n_cand": 12, "ladders": ["L3"], "thresholds": asdict(frozen_th),
                "seed_token": f"evo-bench-v2|M1|N1b|h1|{rep}",
            }
            for rep in range(n_eval)
        ]
        v2_all_rows = _parallel(_run_task, v2_m1_tasks + v2_l6_tasks + v2_r4_tasks + v2_n1b_tasks, args.workers)
        v2_m1_rows = [r for r in v2_all_rows if r["cell"] == "Mixed_L4_C12"]
        v2_l6_rows = [r for r in v2_all_rows if r["cell"] == "Mixed_L6_C16"]
        v2_r4_rows = [r for r in v2_all_rows if r["cell"] == "Rare_L4_C12"]
        v2_n1b_rows = [r for r in v2_all_rows if r["cell"] == "N1b_v2"]

        def _pack_m1(rows: list[dict[str, Any]], n1b_r: list[dict[str, Any]], lads: tuple[str, ...]) -> dict[str, Any]:
            return {
                "by_ladder": {lad: _summarize_records(rows, lad) for lad in lads},
                "baselines_L3": {
                    bkey: _summarize_records(rows, "L3", baseline_key=bkey)
                    for bkey in ("HardBinary", "AnchoredCore", "Unadjusted_Raw", "SingleLocus_Marginal")
                },
                "paired_bootstrap_vs_baselines_L3": {
                    bkey: _paired_bootstrap_f1_diff(rows, "L3", bkey, n_boot=10000, seed_token=f"eval-boot-v2|{bkey}")
                    for bkey in ("HardBinary", "AnchoredCore", "Unadjusted_Raw", "SingleLocus_Marginal")
                },
                "empirical_null_N1b_L3": {
                    "n_replicates": len(n1b_r),
                    "false_history": sum(r["results"]["L3"]["label"] in ("H1", "H2", "H3", "H4", "H5") for r in n1b_r),
                    "label_counts": dict(sorted(Counter(r["results"]["L3"]["label"] for r in n1b_r).items())),
                    "unadjusted_raw_false_history": sum(
                        r["results"]["L3"]["baselines"]["Unadjusted_Raw"]["label"] in ("H1", "H2", "H3", "H4", "H5")
                        for r in n1b_r
                    ),
                },
            }

        m1_v1_sum = _pack_m1(m1_v1_rows, n1b_v1_rows, ("L1", "L2", "L3"))
        m1_v2_sum = _pack_m1(v2_m1_rows, v2_n1b_rows, ("L3",))
        l3_v2 = m1_v2_sum["by_ladder"]["L3"]
        n1b_v2 = m1_v2_sum["empirical_null_N1b_L3"]
        gates_v2 = {
            "gate1_n1a_fpr_le_005": (l3_v2["n1_fpr"] is not None and l3_v2["n1_fpr"] <= 0.05),
            "gate1_n1b_fpr_le_005": (n1b_v2["false_history"] / max(n1b_v2["n_replicates"], 1) <= 0.05),
            "gate2_n2a_abstain_ge_080": (l3_v2["n2a_abstain_rate"] is not None and l3_v2["n2a_abstain_rate"] >= 0.80),
            "gate2_n2a_false_h4_le_005": (l3_v2["n2a_false_h4_rate"] is not None and l3_v2["n2a_false_h4_rate"] <= 0.05),
            "gate3_precision_ge_090": (l3_v2["precision_among_called"] is not None and l3_v2["precision_among_called"] >= 0.90),
            "gate4_h1b_positive_recall": (l3_v2["h1b_recall"] is not None and l3_v2["h1b_recall"] > 0.0),
        }
        payload = {
            "mode": "patch_eval_v2",
            "environment": {
                "python": sys.version.split()[0],
                "numpy": np.__version__,
                "pattern_atlas": __version__,
                "toolkit": toolkit_versions(),
            },
            "pins": {
                "store_manifest": STORE_MANIFEST_PIN,
                "collection": COLLECTION,
                "merge_manifest": PINS["catalog"]["merge_manifest.tsv"],
                "markers_snp": GRID,
                "panel_tsv": PINS["catalog"]["panel.tsv"],
                "panel_npz": PINS["catalog"]["panel.npz"],
            },
            "calibration": cal_report,
            "paired_v1_grid_m1": m1_v1_sum,
            "unseen_v2_grid_m1_L3": m1_v2_sum,
            "unseen_v2_Mixed_L6_L3": _summarize_records(v2_l6_rows, "L3"),
            "unseen_v2_Rare_L4_L3": _summarize_records(v2_r4_rows, "L3"),
            "gates_unseen_v2_M1_L3": gates_v2,
        }
        _STATE = None
        print(f"[{time.time()-t_start:.1f}s] Patch evaluation complete.", flush=True)
        return payload

    # --- Full pre-registered benchmark ---
    n_cal = args.n_cal
    n_eval_m1 = args.n_eval_m1
    n_eval_m2 = args.n_eval_m2

    print(f"[{time.time()-t_start:.1f}s] Calibrating thresholds on disjoint Calibration half (n={n_cal}/regime)...", flush=True)
    frozen_th, cal_report = _calibrate_thresholds_on_cal_half(args.workers, n_cal)
    print(f"[{time.time()-t_start:.1f}s] Frozen calibrated thresholds: {asdict(frozen_th)}", flush=True)

    # 1. Grid M1: Primary mixed-frequency 4-chrom S1 across L1, L2, L3 + baselines on L3 + N1b empirical null
    print(f"[{time.time()-t_start:.1f}s] Running Grid M1 (Evaluation half, n={n_eval_m1}/regime, L1/L2/L3 + baselines)...", flush=True)
    m1_tasks = _build_tasks_for_grid(
        "M1", "Mixed_L4_C12", split_half=1, n_per_regime=n_eval_m1,
        freq_tier="Mixed", breadth_l=4, n_cand=12, ladders=("L1", "L2", "L3"),
        thresholds=frozen_th, run_baselines=True,
    )
    m1_rows = _parallel(_run_task, m1_tasks, args.workers)

    n1b_tasks = [
        {
            "kind": "N1b",
            "grid": "M1",
            "cell": "N1b_empirical",
            "split_half": 1,
            "rep": rep,
            "n_cand": 12,
            "ladders": ["L3"],
            "thresholds": asdict(frozen_th),
            "seed_token": f"evo-bench-v1|M1|N1b|h1|{rep}",
        }
        for rep in range(n_eval_m1)
    ]
    n1b_rows = _parallel(_run_task, n1b_tasks, args.workers)

    grid_m1_summary: dict[str, Any] = {
        "by_ladder": {lad: _summarize_records(m1_rows, lad) for lad in ("L1", "L2", "L3")},
        "baselines_L3": {
            bkey: _summarize_records(m1_rows, "L3", baseline_key=bkey)
            for bkey in ("HardBinary", "AnchoredCore", "Unadjusted_Raw", "SingleLocus_Marginal")
        },
        "paired_bootstrap_vs_baselines_L3": {
            bkey: _paired_bootstrap_f1_diff(m1_rows, "L3", bkey, n_boot=10000, seed_token=f"eval-boot-v1|{bkey}")
            for bkey in ("HardBinary", "AnchoredCore", "Unadjusted_Raw", "SingleLocus_Marginal")
        },
        "empirical_null_N1b_L3": {
            "n_replicates": len(n1b_rows),
            "false_history": sum(r["results"]["L3"]["label"] in ("H1", "H2", "H3", "H4", "H5") for r in n1b_rows),
            "label_counts": dict(sorted(Counter(r["results"]["L3"]["label"] for r in n1b_rows).items())),
            "unadjusted_raw_false_history": sum(
                r["results"]["L3"]["baselines"]["Unadjusted_Raw"]["label"] in ("H1", "H2", "H3", "H4", "H5")
                for r in n1b_rows
            ),
        },
    }

    # 2. Grid M2: 3x3 Frequency tier (Common, Mixed, Rare) x Breadth (L=2, 4, 6) on L3
    print(f"[{time.time()-t_start:.1f}s] Running Grid M2 (3x3 tier x breadth on L3, n={n_eval_m2}/regime)...", flush=True)
    m2_cells = [
        (ft, bl, 2 * bl + 4)
        for ft in ("Common", "Mixed", "Rare")
        for bl in (2, 4, 6)
    ]
    m2_tasks: list[dict[str, Any]] = []
    for ft, bl, nc in m2_cells:
        m2_tasks.extend(_build_tasks_for_grid(
            "M2", f"{ft}_L{bl}_C{nc}", split_half=1, n_per_regime=n_eval_m2,
            freq_tier=ft, breadth_l=bl, n_cand=nc, ladders=("L3",), thresholds=frozen_th,
        ))
    m2_rows = _parallel(_run_task, m2_tasks, args.workers)
    m2_by_cell: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in m2_rows:
        m2_by_cell[r["cell"]].append(r)
    grid_m2_summary = {
        cell: _summarize_records(crows, "L3")
        for cell, crows in sorted(m2_by_cell.items())
    }

    # 3. Grid M3: Tier S2 higher-order conditional interactions across L1, L2, L3
    print(f"[{time.time()-t_start:.1f}s] Running Grid M3 (Tier S2 conditional interactions, n={n_eval_m1}/regime)...", flush=True)
    m3_tasks: list[dict[str, Any]] = []
    for ft in ("Common", "Mixed"):
        m3_tasks.extend(_build_s2_tasks(
            "M3", f"S2_{ft}", split_half=1, n_per_regime=n_eval_m1,
            freq_tier=ft, ladders=("L1", "L2", "L3"), thresholds=frozen_th,
        ))
    m3_rows = _parallel(_run_task, m3_tasks, args.workers)
    m3_by_cell: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in m3_rows:
        m3_by_cell[r["cell"]].append(r)
    grid_m3_summary = {}
    for cell, crows in sorted(m3_by_cell.items()):
        cell_d: dict[str, Any] = {}
        for lad in ("L1", "L2", "L3"):
            rows_3h = [
                {
                    "regime": r["regime"],
                    "subtype": r["subtype"],
                    "rep": r["rep"],
                    "results": {lad: r["results"][lad]["coarsened_3horizon"]},
                }
                for r in crows
            ]
            cell_d[lad] = {
                "horizons_5": _summarize_records(crows, lad),
                "horizons_3": _summarize_records(rows_3h, lad),
            }
        grid_m3_summary[cell] = cell_d

    # 4. Grid M4: Stress checks (Full-autosome C=22 decoy stress + Sparse 8-era tail endpoints) on L3
    print(f"[{time.time()-t_start:.1f}s] Running Grid M4 (C=22 decoy stress + sparse tail stress on L3, n={n_eval_m2}/regime)...", flush=True)
    m4_tasks = _build_tasks_for_grid(
        "M4", "FullAutosome_C22", split_half=1, n_per_regime=n_eval_m2,
        freq_tier="Mixed", breadth_l=4, n_cand=22, ladders=("L3",), thresholds=frozen_th,
    ) + _build_tasks_for_grid(
        "M4", "SparseTail_8Era", split_half=1, n_per_regime=n_eval_m2,
        freq_tier="Mixed", breadth_l=4, n_cand=12, ladders=("L3",), thresholds=frozen_th,
        sparse_tail=True,
    )
    m4_rows = _parallel(_run_task, m4_tasks, args.workers)
    m4_by_cell: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in m4_rows:
        m4_by_cell[r["cell"]].append(r)
    grid_m4_summary = {
        cell: _summarize_records(crows, "L3")
        for cell, crows in sorted(m4_by_cell.items())
    }

    # Phase 2 gate summary
    l3_m1 = grid_m1_summary["by_ladder"]["L3"]
    n1b_s = grid_m1_summary["empirical_null_N1b_L3"]
    gates = {
        "gate1_n1a_fpr_le_005": (l3_m1["n1_fpr"] is not None and l3_m1["n1_fpr"] <= 0.05),
        "gate1_n1b_fpr_le_005": (n1b_s["false_history"] / max(n1b_s["n_replicates"], 1) <= 0.05),
        "gate2_n2a_abstain_ge_080": (l3_m1["n2a_abstain_rate"] is not None and l3_m1["n2a_abstain_rate"] >= 0.80),
        "gate2_n2a_false_h4_le_005": (l3_m1["n2a_false_h4_rate"] is not None and l3_m1["n2a_false_h4_rate"] <= 0.05),
        "gate3_precision_ge_090": (l3_m1["precision_among_called"] is not None and l3_m1["precision_among_called"] >= 0.90),
        "gate4_h1b_positive_recall": (l3_m1["h1b_recall"] is not None and l3_m1["h1b_recall"] > 0.0),
    }

    payload = {
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": __version__,
            "toolkit": toolkit_versions(),
        },
        "pins": {
            "store_manifest": STORE_MANIFEST_PIN,
            "collection": COLLECTION,
            "merge_manifest": PINS["catalog"]["merge_manifest.tsv"],
            "markers_snp": GRID,
            "panel_tsv": PINS["catalog"]["panel.tsv"],
            "panel_npz": PINS["catalog"]["panel.npz"],
        },
        "schedule": {
            "horizons": [h[0] for h in HORIZONS],
            "horizon_n_disc": list(st.horizon_n_disc),
            "horizon_n_rep": list(st.horizon_n_rep),
            "tail_n_disc": list(st.tail_n_disc),
            "tail_n_rep": list(st.tail_n_rep),
        },
        "calibration": cal_report,
        "grid_m1_primary": grid_m1_summary,
        "grid_m2_tier_x_breadth_L3": grid_m2_summary,
        "grid_m3_tier_s2": grid_m3_summary,
        "grid_m4_stress_L3": grid_m4_summary,
        "gates_M1_L3": gates,
    }
    _STATE = None
    print(f"[{time.time()-t_start:.1f}s] Benchmark complete.", flush=True)
    return payload


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Pre-registered multi-chromosome pattern evolution identifiability benchmark.")
    ap.add_argument("--store", type=Path, required=True, help="Frozen atlas-catalog store directory")
    ap.add_argument("--panel-dir", type=Path, required=True, help="Verified 45-panel genotype bundle directory")
    ap.add_argument("--release-dir", type=Path, required=True, help="Pinned genetic-networks release directory")
    ap.add_argument("--out", type=Path, default=None, help="Output canonical JSON path")
    ap.add_argument("--workers", type=int, default=4, help="Worker processes (1..16)")
    ap.add_argument("--pilot", action="store_true", help="Run <30s timing/RAM pilot (4 reps/regime on L3)")
    ap.add_argument("--patch-eval", action="store_true", help="Run paired v1 M1 + fresh unseen v2 evaluation of H2a/H3 patch")
    ap.add_argument("--calibrate-evidence", action="store_true", help="Fit and validate continuous Existence/History calibrators strictly on Phase 1 splits")
    ap.add_argument("--n-evcal", type=int, default=32, help="Replicates per regime per stratum for --calibrate-evidence")
    ap.add_argument("--n-cal", type=int, default=32, help="Calibration replicates per regime")
    ap.add_argument("--n-eval-m1", type=int, default=64, help="Evaluation replicates per regime for Grids M1 and M3")
    ap.add_argument("--n-eval-m2", type=int, default=32, help="Evaluation replicates per regime for Grids M2 and M4")
    args = ap.parse_args(argv)

    payload = run_benchmark(args)
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(canonical_json(payload) + "\n", encoding="utf-8")
        print(f"Wrote {args.out} ({args.out.stat().st_size} bytes, sha256={file_sha256(args.out)})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
