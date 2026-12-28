"""Pre-registered audit of haplotype biographies across time on the frozen atlas-catalog.

Implements the four modules specified in audits/BIOGRAPHIES_DESIGN.md:
- B1: Multi-scale temporal lifespans, geographic footprints, and 50%-masking coverage control
- B2: Coverage-unbiased era trajectories (two-copy EM), LOCO-PCA/assay/coverage-controlled
      temporal slopes, date-permutation null, biographical archetypes, and held-out replication
- B3: Scale-dependent coupling persistence across eras and component-vs.-pattern birth lag
- B4: Cross-scale fragmentation tracing of ibd_clade cores to disjoint earlier precursors and
      later descendants via nested rare_pair clusters vs. matched uncarried overlapping controls
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass
from hashlib import sha256
import json
import math
import multiprocessing
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
from scipy.stats import t as student_t, wilcoxon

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
from pattern_atlas.models.recognition import (
    ChainModel,
    RareCluster,
    TwoCopyModel,
    _run_two_copy_em,
    chain_log_marginal,
    chain_target_posterior,
    extract_rare_clusters,
    fit_chain_model,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    leave_one_marker_out_predictions,
    polarize_minor_draws,
    two_copy_carrier_posterior,
    two_copy_log_marginal,
)
from pattern_atlas.models.short_ld import MIN_OBS_WINDOW, single_draws

STORE_MANIFEST_PIN = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
TOOLKIT_PIN = {"adaptive_kinship": "0.4.1", "genetic_network": "0.8.5", "genetic_kinship": "0.2.5"}

ERAS: tuple[tuple[str, float, float], ...] = (
    ("Paleo_Meso", -1e9, -6000.0),
    ("Neolithic_CA", -6000.0, -3000.0),
    ("Bronze_Age", -3000.0, -1000.0),
    ("Iron_Age", -1000.0, 0.0),
    ("Roman_LateAnt", 0.0, 500.0),
    ("Early_Med", 500.0, 1000.0),
    ("High_Late_Med", 1000.0, 1500.0),
    ("Post_Med", 1500.0, 2100.0),
)
N_ERAS = len(ERAS)

MACRO_REGIONS = ("WestEurasia", "EastEurasia_CentralAsia", "Americas", "Oceania", "Africa")

_WEST_EURASIA_PANELS = frozenset({
    "aegean_anatolia_ba", "anatolia_levant_early_neolithic", "balkans_adriatic_ia",
    "carpathian_migration", "central_europe_neolithic_ca", "central_europe_steppe_ba",
    "europe_paleo_meso", "iron_age_nw_europe", "jewish", "lake_sevan",
    "late_medieval_early_modern_europe", "medieval_mediterranean", "medieval_nw_europe",
    "mediterranean", "middle_east", "pontic_volga_steppe_ba", "punic_greek_med",
    "roman_anatolia", "roman_balkans", "roman_iberia", "roman_italy",
    "sarmatian_wielbark", "south_caucasus", "viking_scandinavia",
})
_EAST_EURASIA_PANELS = frozenset({
    "central_asia_bmac_steppe", "dulan", "east_asia_plains_ne_jp_kr", "east_asia_tibet_sw",
    "iron_age_kazakhstan", "kazakh_elite_nomads", "mainland_se_asia", "siberia_far_east",
    "south_asia_himalayas", "steppe_altai", "xinjiang", "xiongnu_mongolia",
})
_AFRICA_PANELS = frozenset({"maghreb_canaries", "nubia_kulubnarti", "sub_saharan_africa", "swahili_coast"})
_AMERICAS_PANELS = frozenset({"americas"})
_OCEANIA_PANELS = frozenset({"oceania_australia_ext", "oceania_isea", "pacific"})
_WEST_EUR_COUNTRIES = frozenset({"Germany", "Croatia", "Poland", "Ukraine", "Latvia"})


def _seed(token: str) -> int:
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def _classify_assay(raw: str) -> int:
    s = raw.lower()
    if "twist" in s:
        return 2
    if "1240k" in s:
        return 0
    if "shotgun" in s:
        return 1
    return 3


def _classify_region(nets: list[str], owning_panel: str, country: str) -> int:
    candidates = list(nets)
    if owning_panel:
        candidates.extend(x.strip() for x in owning_panel.split(",") if x.strip())
    for n in candidates:
        if n in _AMERICAS_PANELS:
            return 2
        if n in _OCEANIA_PANELS:
            return 3
        if n in _AFRICA_PANELS:
            return 4
        if n in _EAST_EURASIA_PANELS:
            return 1
        if n in _WEST_EURASIA_PANELS:
            return 0
    if country in _WEST_EUR_COUNTRIES:
        return 0
    raise ValueError(f"Unmapped region for nets={nets}, owning_panel={owning_panel!r}, country={country!r}")


def _era_index(ce: float) -> int:
    for i, (_, lo, hi) in enumerate(ERAS):
        if lo <= ce < hi:
            return i
    raise ValueError(f"Calendar date {ce} outside era bounds")


def _lifespan_record(
    idxs: np.ndarray,
    mean_ce: np.ndarray,
    countries: list[str],
    sites: list[str],
    regions: np.ndarray,
) -> dict[str, Any] | None:
    n = int(len(idxs))
    if n < 2:
        return None
    ds = mean_ce[idxs]
    q10, q25, q50, q75, q90 = np.quantile(ds, [0.10, 0.25, 0.50, 0.75, 0.90])
    c_set = {countries[int(i)] for i in idxs.tolist()}
    s_set = {sites[int(i)] for i in idxs.tolist()}
    r_set = {int(regions[int(i)]) for i in idxs.tolist()}
    return {
        "n_carriers": n,
        "min_ce": float(ds.min()),
        "max_ce": float(ds.max()),
        "med_ce": float(q50),
        "iqr_yr": float(q75 - q25),
        "span_10_90_yr": float(q90 - q10),
        "span_full_yr": float(ds.max() - ds.min()),
        "n_countries": len(c_set),
        "n_sites": len(s_set),
        "n_regions": len(r_set),
    }


def _summarize_lifespans(records: list[dict[str, Any]]) -> dict[str, Any]:
    if not records:
        return {"n_patterns": 0}
    def _med_p90(key: str) -> dict[str, float]:
        vals = np.array([r[key] for r in records], dtype=np.float64)
        return {
            "median": round(float(np.median(vals)), 2),
            "mean": round(float(np.mean(vals)), 2),
            "p25": round(float(np.quantile(vals, 0.25)), 2),
            "p75": round(float(np.quantile(vals, 0.75)), 2),
            "p90": round(float(np.quantile(vals, 0.90)), 2),
        }
    return {
        "n_patterns": len(records),
        "carriers_per_pattern": _med_p90("n_carriers"),
        "iqr_yr": _med_p90("iqr_yr"),
        "span_10_90_yr": _med_p90("span_10_90_yr"),
        "span_full_yr": _med_p90("span_full_yr"),
        "n_countries": _med_p90("n_countries"),
        "n_sites": _med_p90("n_sites"),
        "n_regions": _med_p90("n_regions"),
    }


def _partial_ols(
    y: np.ndarray,
    x_time_kyr: np.ndarray,
    cov_z: np.ndarray | None,
) -> dict[str, float | int | None]:
    """Exact OLS / Frisch-Waugh-Lovell partial slope and t-stat of y on x_time_kyr given cov_z."""
    n = int(len(y))
    p = 1 if cov_z is None else int(cov_z.shape[1])
    df = n - p - 1
    if df < 20:
        return {"n": n, "beta": None, "se": None, "t": None, "p": None}
    if cov_z is None:
        xm = x_time_kyr - x_time_kyr.mean()
        ym = y - y.mean()
    else:
        bx, *_ = np.linalg.lstsq(cov_z, x_time_kyr, rcond=None)
        by, *_ = np.linalg.lstsq(cov_z, y, rcond=None)
        xm = x_time_kyr - cov_z @ bx
        ym = y - cov_z @ by
    sxx = float(xm @ xm)
    syy = float(ym @ ym)
    if sxx < 1e-12 or syy < 1e-12:
        return {"n": n, "beta": None, "se": None, "t": None, "p": None}
    beta = float((xm @ ym) / sxx)
    resid = ym - beta * xm
    rss = float(resid @ resid)
    se = math.sqrt(max(rss / df, 1e-24) / sxx)
    t_val = beta / se if se > 0 else 0.0
    p_val = float(2.0 * student_t.sf(abs(t_val), df))
    return {
        "n": n,
        "beta": round(beta, 6),
        "se": round(se, 6),
        "t": round(t_val, 4),
        "p": p_val,
    }


def _bh_fdr(pvals: list[float | None]) -> list[float | None]:
    """Benjamini-Hochberg FDR-adjusted q-values preserving None positions."""
    valid = [(i, p) for i, p in enumerate(pvals) if p is not None and math.isfinite(p)]
    m = len(valid)
    out: list[float | None] = [None] * len(pvals)
    if m == 0:
        return out
    valid.sort(key=lambda x: x[1])
    running = 1.0
    for rank in range(m, 0, -1):
        idx, p = valid[rank - 1]
        q = min(running, p * m / rank)
        running = q
        out[idx] = q
    return out


def _em_era_freq(
    draws: np.ndarray,
    base_model: TwoCopyModel,
    alpha_pi: float = 0.25,
) -> np.ndarray:
    """Coverage-unbiased chromosome haplotype frequencies via frozen-theta two-copy EM."""
    s = base_model.n_states
    if len(draws) == 0 or not (draws >= 0).any():
        return np.zeros(s - 1, dtype=np.float64)
    prior_pi = np.full(s, 1e-4, dtype=np.float64)
    prior_pi[0] = 1.0 - 1e-4 * (s - 1)
    init_pi = np.full(s, 0.05 / max(s - 1, 1), dtype=np.float64)
    init_pi[0] = 0.95
    mod, _, _ = _run_two_copy_em(
        draws,
        theta_init=base_model.theta,
        pi_init=init_pi,
        p_bg_prior=base_model.theta[0],
        error=base_model.error,
        n_iter=15,
        update_theta=False,
        update_bg=False,
        pi_prior=prior_pi,
        alpha_pi=alpha_pi,
    )
    return mod.pi[1:]


def _binary_any_pair_hit(minor_draws: np.ndarray, pairs: tuple[tuple[int, int], ...]) -> tuple[np.ndarray, np.ndarray]:
    """Return (any_pair_callable, any_pair_hit) across rare_pair vertices in a cluster."""
    n = minor_draws.shape[0]
    cal = np.zeros(n, dtype=bool)
    hit = np.zeros(n, dtype=bool)
    for a, b in pairs:
        v = (minor_draws[:, a] >= 0) & (minor_draws[:, b] >= 0)
        cal |= v
        hit |= v & (minor_draws[:, a] == 1) & (minor_draws[:, b] == 1)
    return cal, hit


@dataclass
class BioState:
    packed: np.ndarray
    tv: dict[int, tuple[np.ndarray, np.ndarray]]
    loco_suite: dict[int, Any]
    all_rows: np.ndarray
    cat_idx: np.ndarray
    held_all_idx: np.ndarray
    fit_only_idx: np.ndarray
    disjoint_non_fit_idx: np.ndarray
    mean_ce: np.ndarray
    era_id: np.ndarray
    region_id: np.ndarray
    assay_cat: np.ndarray
    countries: list[str]
    sites: list[str]
    master_ids: list[str]
    clusters_by_chrom: dict[int, list[RareCluster]]
    sld_by_chrom: dict[int, list[dict[str, Any]]]
    lc_by_chrom: dict[int, list[dict[str, Any]]]
    ibd_by_chrom: dict[int, list[dict[str, Any]]]


_STATE: BioState | None = None


def _run_chrom(chrom: int) -> dict[str, Any]:
    st = _STATE
    assert st is not None
    n_all = len(st.all_rows)
    pcs, cov_gw = project_pca_ridge(st.packed, st.all_rows, st.loco_suite[chrom])

    # Build shared design covariates [1, LOCO_PC1..10, assay_1, assay_2, assay_3]
    a_dum = np.column_stack([
        (st.assay_cat == 1).astype(np.float64),
        (st.assay_cat == 2).astype(np.float64),
        (st.assay_cat == 3).astype(np.float64),
    ])
    base_cov = np.column_stack([np.ones(n_all, dtype=np.float64), pcs, a_dum])  # (N, 14)
    time_kyr = st.mean_ce / 1000.0

    # Ancestry-stratified date permutation inside catalog per macro-region (for null calibration)
    perm_time_kyr = time_kyr.copy()
    for reg_i in (0, 1):  # WestEurasia, EastEurasia_CentralAsia
        sub = st.cat_idx[st.region_id[st.cat_idx] == reg_i]
        strata_lbl, _ = build_pc_strata(pcs[sub], st.assay_cat[sub], cov_gw[sub])
        rng_p = np.random.default_rng(_seed(f"bio-date-perm-v1|{chrom}|{reg_i}"))
        order = permute_within_strata(rng_p, strata_lbl)
        perm_time_kyr[sub] = time_kyr[sub[order]]

    # Index masks by split and region
    splits = {
        "catalog": st.cat_idx,
        "heldout_all": st.held_all_idx,
        "fit_only": st.fit_only_idx,
    }
    scope_indices: dict[tuple[str, str], np.ndarray] = {}
    for sname, sidx in splits.items():
        scope_indices[("Global", sname)] = sidx
        scope_indices[("WestEurasia", sname)] = sidx[st.region_id[sidx] == 0]
        scope_indices[("EastEurasia_CentralAsia", sname)] = sidx[st.region_id[sidx] == 1]

    # Precompute era subsets for each (scope, split)
    era_subsets: dict[tuple[str, str], list[np.ndarray]] = {}
    for key, idx in scope_indices.items():
        era_subsets[key] = [idx[st.era_id[idx] == e] for e in range(N_ERAS)]

    # Held-out Medieval mask for Module B1 50%-masking coverage-invariance control
    med_held = st.held_all_idx[(st.era_id[st.held_all_idx] == 5) | (st.era_id[st.held_all_idx] == 6)]

    # --- 1. Unpack & process all rare_pair clusters on this chromosome ---
    clusters = st.clusters_by_chrom[chrom]
    unique_rare_cols = sorted({int(c) for cl in clusters for c in cl.cols.tolist()})
    col_to_u = {c: i for i, c in enumerate(unique_rare_cols)}
    if unique_rare_cols:
        raw_rare_all = single_draws(unpack_dosage(st.packed, st.all_rows, np.array(unique_rare_cols, dtype=np.int64)))
    else:
        raw_rare_all = np.empty((n_all, 0), dtype=np.int8)

    b1_rare_copy_cat: list[dict[str, Any]] = []
    b1_rare_copy_held: list[dict[str, Any]] = []
    b1_rare_bin_cat: list[dict[str, Any]] = []
    b1_rare_bin_held: list[dict[str, Any]] = []
    b1_cov_ratios = {"bin": [], "post": [], "em": []}

    rare_bio_rows: list[dict[str, Any]] = []
    b3_rare_era_brier = {
        e: {"n": 0, "ref_brier": 0.0, "cl_brier": 0.0, "ref_ll": 0.0, "cl_ll": 0.0, "o1_n": 0, "o1_y": 0.0}
        for e in range(N_ERAS)
    }

    # Cache cluster models, draws, and posteriors for local_combination & Module B4
    cluster_models: list[TwoCopyModel] = []
    cluster_draws_all: list[np.ndarray] = []
    cluster_post_all: list[np.ndarray] = []
    cluster_nminor_all: list[np.ndarray] = []
    cluster_vid_lookup: dict[str, tuple[int, TwoCopyModel]] = {}

    we_held_idx = scope_indices[("WestEurasia", "heldout_all")]

    for ci, cl in enumerate(clusters):
        u_idx = np.array([col_to_u[int(c)] for c in cl.cols.tolist()], dtype=np.int64)
        draws_all = polarize_minor_draws(raw_rare_all[:, u_idx], cl.minor_draws)
        mod = fit_rare_cluster(draws_all[st.cat_idx], cl.p_ref_minor, max_k=2)
        p_carry = two_copy_carrier_posterior(draws_all, mod)  # (N_all, K)
        call_frac = (draws_all >= 0).mean(axis=1)
        n_minor = (draws_all == 1).sum(axis=1)
        k_haps = mod.n_states - 1

        cluster_models.append(mod)
        cluster_draws_all.append(draws_all)
        cluster_post_all.append(p_carry)
        cluster_nminor_all.append(n_minor)
        for vid in cl.vertex_ids:
            cluster_vid_lookup[vid] = (ci, mod)

        # Native binary rare_pair lifespans
        b_cal, b_hit = _binary_any_pair_hit(draws_all, cl.pair_local_indices)
        rec_bc = _lifespan_record(st.cat_idx[b_hit[st.cat_idx]], st.mean_ce, st.countries, st.sites, st.region_id)
        if rec_bc:
            b1_rare_bin_cat.append(rec_bc)
        rec_bh = _lifespan_record(st.held_all_idx[b_hit[st.held_all_idx]], st.mean_ce, st.countries, st.sites, st.region_id)
        if rec_bh:
            b1_rare_bin_held.append(rec_bh)

        # Module B1: 50%-masking coverage-invariance control on held-out Medieval families
        d_med_100 = draws_all[med_held]
        rng_m = np.random.default_rng(_seed(f"cov-ctrl-v1|{cl.cluster_id}"))
        d_med_50 = np.where(rng_m.random(d_med_100.shape) < 0.5, -1, d_med_100).astype(np.int8)
        em_100 = _em_era_freq(d_med_100, mod)
        em_50 = _em_era_freq(d_med_50, mod)
        p_100 = two_copy_carrier_posterior(d_med_100, mod)
        p_50 = two_copy_carrier_posterior(d_med_50, mod)
        bc100, bh100 = _binary_any_pair_hit(d_med_100, cl.pair_local_indices)
        bc50, bh50 = _binary_any_pair_hit(d_med_50, cl.pair_local_indices)
        # Note: raw binary detection rate per person (including abstentions) shows real recall drop
        br100 = float(bh100.mean())
        br50 = float(bh50.mean())
        if br100 >= 0.005:
            b1_cov_ratios["bin"].append(br50 / br100)
        for k in range(k_haps):
            if em_100[k] >= 0.005:
                b1_cov_ratios["em"].append(float(em_50[k] / em_100[k]))
                if np.isfinite(p_100[:, k]).any() and np.isfinite(p_50[:, k]).any():
                    mp100 = float(np.nanmean(p_100[:, k]))
                    mp50 = float(np.nanmean(p_50[:, k]))
                    if mp100 >= 0.005:
                        b1_cov_ratios["post"].append(mp50 / mp100)

        # Module B3a: WestEurasia held-out per-era LOO Brier & other1 coherence
        d_we = draws_all[we_held_idx]
        pred_we, valid_we = leave_one_marker_out_predictions(d_we, mod)
        tot_min_we = (d_we == 1).sum(axis=1)
        era_we = st.era_id[we_held_idx]
        for j in range(cl.n_markers):
            vj = valid_we[:, j]
            if not vj.any():
                continue
            yj = d_we[vj, j].astype(np.float64)
            pj = np.clip(pred_we[vj, j], 1e-6, 1.0 - 1e-6)
            pr = float(np.clip(cl.p_ref_minor[j], 1e-6, 1.0 - 1e-6))
            om = tot_min_we[vj] - d_we[vj, j]
            ej = era_we[vj]
            for e in range(N_ERAS):
                emk = ej == e
                if not emk.any():
                    continue
                ye = yj[emk]
                pe = pj[emk]
                acc = b3_rare_era_brier[e]
                acc["n"] += int(len(ye))
                acc["ref_brier"] += float(((pr - ye) ** 2).sum())
                acc["cl_brier"] += float(((pe - ye) ** 2).sum())
                acc["ref_ll"] += float(-(ye * math.log(pr) + (1.0 - ye) * math.log(1.0 - pr)).sum())
                acc["cl_ll"] += float(-(ye * np.log(pe) + (1.0 - ye) * np.log(1.0 - pe)).sum())
                o1 = om[emk] == 1
                if o1.any():
                    acc["o1_n"] += int(o1.sum())
                    acc["o1_y"] += float(ye[o1].sum())

        # Per-haplotype Module B1/B2/B3b summaries
        # Precompute era EM frequencies once per (scope, split) across all k_haps
        era_em: dict[str, dict[str, list[list[float]]]] = {}
        era_neff: dict[str, dict[str, list[float]]] = {}
        era_nconf: dict[str, dict[str, list[list[int]]]] = {}
        for scope in ("Global", "WestEurasia", "EastEurasia_CentralAsia"):
            era_em[scope] = {}
            era_neff[scope] = {}
            era_nconf[scope] = {}
            for sname in ("catalog", "heldout_all", "fit_only"):
                esubs = era_subsets[(scope, sname)]
                em_list = []
                nf_list = []
                nc_list = []
                for e in range(N_ERAS):
                    sub = esubs[e]
                    em_e = _em_era_freq(draws_all[sub], mod)
                    em_list.append([round(float(x), 6) for x in em_e])
                    nf_list.append(round(float(2.0 * call_frac[sub].sum()), 2))
                    nc_list.append([int(np.nansum(p_carry[sub, k] >= 0.8)) for k in range(k_haps)])
                era_em[scope][sname] = em_list
                era_neff[scope][sname] = nf_list
                era_nconf[scope][sname] = nc_list

        for k in range(k_haps):
            pk = p_carry[:, k]
            # Module B1 lifespan for copy-aware confident carriers (P >= 0.8)
            cat_conf = st.cat_idx[np.nan_to_num(pk[st.cat_idx], nan=0.0) >= 0.8]
            held_conf = st.held_all_idx[np.nan_to_num(pk[st.held_all_idx], nan=0.0) >= 0.8]
            rec_cc = _lifespan_record(cat_conf, st.mean_ce, st.countries, st.sites, st.region_id)
            rec_ch = _lifespan_record(held_conf, st.mean_ce, st.countries, st.sites, st.region_id)
            if rec_cc:
                b1_rare_copy_cat.append(rec_cc)
            if rec_ch:
                b1_rare_copy_held.append(rec_ch)

            # Module B2 partial OLS regressions in WestEurasia and EastEurasia_CentralAsia
            reg_stats: dict[str, Any] = {}
            for scope in ("WestEurasia", "EastEurasia_CentralAsia"):
                sc_d: dict[str, Any] = {}
                for sname in ("catalog", "heldout_all", "fit_only"):
                    sidx = scope_indices[(scope, sname)]
                    obs_m = np.isfinite(pk[sidx])
                    sub = sidx[obs_m]
                    y_sub = pk[sub]
                    z_sub = np.column_stack([base_cov[sub], call_frac[sub]])
                    sc_d[sname] = {
                        "raw": _partial_ols(y_sub, time_kyr[sub], None),
                        "adj": _partial_ols(y_sub, time_kyr[sub], z_sub),
                    }
                    if sname == "catalog":
                        sc_d["catalog_perm_adj"] = _partial_ols(y_sub, perm_time_kyr[sub], z_sub)
                reg_stats[scope] = sc_d

            # Earliest & latest confident carriers on catalog and heldout_all
            def _carrier_bounds(c_idx: np.ndarray) -> dict[str, Any] | None:
                if len(c_idx) == 0:
                    return None
                ord_i = c_idx[np.argsort(st.mean_ce[c_idx], kind="mergesort")]
                i0, i1 = int(ord_i[0]), int(ord_i[-1])
                ctry_cnt = Counter(st.countries[int(i)] for i in ord_i.tolist())
                top_c = ctry_cnt.most_common(3)
                top2_share = sum(v for _, v in ctry_cnt.most_common(2)) / len(ord_i)
                return {
                    "n": int(len(ord_i)),
                    "earliest": {
                        "id": st.master_ids[i0], "ce": round(float(st.mean_ce[i0]), 1),
                        "era": ERAS[int(st.era_id[i0])][0], "country": st.countries[i0],
                        "region": MACRO_REGIONS[int(st.region_id[i0])],
                    },
                    "latest": {
                        "id": st.master_ids[i1], "ce": round(float(st.mean_ce[i1]), 1),
                        "era": ERAS[int(st.era_id[i1])][0], "country": st.countries[i1],
                        "region": MACRO_REGIONS[int(st.region_id[i1])],
                    },
                    "top_countries": [[c, int(v)] for c, v in top_c],
                    "top2_country_share": round(float(top2_share), 4),
                    "iqr_yr": round(float(np.quantile(st.mean_ce[ord_i], 0.75) - np.quantile(st.mean_ce[ord_i], 0.25)), 1),
                    "span_yr": round(float(st.mean_ce[i1] - st.mean_ce[i0]), 1),
                }

            # Expected total carrier chroms in catalog & heldout_all
            cat_exp_ch = float(2.0 * np.nansum(pk[st.cat_idx]))
            held_exp_ch = float(2.0 * np.nansum(pk[st.held_all_idx]))

            # Module B3b: pre-emergence component-vs-pattern birth lag check for m >= 3
            birth_lag = None
            if cl.n_markers >= 3:
                # Check earliest coupled carrier (n_minor >= 2 and pk >= 0.8) in catalog & heldout
                cat_coup = st.cat_idx[(n_minor[st.cat_idx] >= 2) & (np.nan_to_num(pk[st.cat_idx], nan=0.0) >= 0.8)]
                held_coup = st.held_all_idx[(n_minor[st.held_all_idx] >= 2) & (np.nan_to_num(pk[st.held_all_idx], nan=0.0) >= 0.8)]
                if len(cat_coup) > 0:
                    first_era_cat = int(st.era_id[cat_coup].min())
                    if first_era_cat >= 2:  # Bronze_Age or later
                        pre_cat = st.cat_idx[st.era_id[st.cat_idx] < 2]
                        pre_held = st.held_all_idx[st.era_id[st.held_all_idx] < 2]
                        dc_pre = draws_all[pre_cat]
                        dh_pre = draws_all[pre_held]
                        maf_c = np.where((dc_pre >= 0).sum(0) >= 20, (dc_pre == 1).sum(0) / np.maximum((dc_pre >= 0).sum(0), 1), 0.0)
                        maf_h = np.where((dh_pre >= 0).sum(0) >= 20, (dh_pre == 1).sum(0) / np.maximum((dh_pre >= 0).sum(0), 1), 0.0)
                        birth_lag = {
                            "first_coupled_era_cat": ERAS[first_era_cat][0],
                            "first_coupled_era_held": ERAS[int(st.era_id[held_coup].min())][0] if len(held_coup) else None,
                            "pre_cat_n_coupled": int(((n_minor[pre_cat] >= 2) & (np.nan_to_num(pk[pre_cat], nan=0.0) >= 0.8)).sum()),
                            "pre_held_n_coupled": int(((n_minor[pre_held] >= 2) & (np.nan_to_num(pk[pre_held], nan=0.0) >= 0.8)).sum()),
                            "pre_cat_max_snp_maf": round(float(maf_c.max()), 5),
                            "pre_cat_n_snps_ge005": int((maf_c >= 0.005).sum()),
                            "pre_held_max_snp_maf": round(float(maf_h.max()), 5),
                            "pre_held_n_snps_ge005": int((maf_h >= 0.005).sum()),
                        }

            rare_bio_rows.append({
                "hap_id": f"{cl.cluster_id}:h{k + 1}",
                "cluster_id": cl.cluster_id,
                "chrom": chrom,
                "bp_start": int(cl.bps[0]),
                "bp_end": int(cl.bps[-1]),
                "span_cm": round(cl.span_cm, 5),
                "n_markers": cl.n_markers,
                "k_in_cluster": k_haps,
                "global_pi": round(float(mod.pi[k + 1]), 6),
                "cat_exp_chroms": round(cat_exp_ch, 2),
                "held_exp_chroms": round(held_exp_ch, 2),
                "era_em": {
                    sc: {sn: [era_em[sc][sn][e][k] for e in range(N_ERAS)] for sn in ("catalog", "heldout_all", "fit_only")}
                    for sc in ("Global", "WestEurasia", "EastEurasia_CentralAsia")
                },
                "era_neff": era_neff,
                "era_nconf": {
                    sc: {sn: [era_nconf[sc][sn][e][k] for e in range(N_ERAS)] for sn in ("catalog", "heldout_all", "fit_only")}
                    for sc in ("Global", "WestEurasia", "EastEurasia_CentralAsia")
                },
                "regressions": reg_stats,
                "bounds_cat": _carrier_bounds(cat_conf),
                "bounds_held": _carrier_bounds(held_conf),
                "birth_lag": birth_lag,
            })

    # --- 2. Unpack short_ld windows and process Module B1 + local_combination (B1, B2, B3a) ---
    sld_windows = st.sld_by_chrom[chrom]
    sld_draws_all: list[np.ndarray] = []
    sld_models: list[TwoCopyModel] = []
    sld_vid_to_wi: dict[str, tuple[int, int]] = {}
    b1_sld_copy_cat: list[dict[str, Any]] = []
    b1_sld_copy_held: list[dict[str, Any]] = []

    for wi, w in enumerate(sld_windows):
        d_all = single_draws(unpack_dosage(st.packed, st.all_rows, w["cols"]))
        mod2 = fit_short_ld_two_copy(d_all[st.cat_idx], w["seq"], w["p_ref"])
        sld_draws_all.append(d_all)
        sld_models.append(mod2)
        p_sld = two_copy_carrier_posterior(d_all, mod2)  # (N_all, K)
        for rnk, vid in enumerate(w["vids"]):
            sld_vid_to_wi[vid] = (wi, rnk)
            rc = _lifespan_record(st.cat_idx[np.nan_to_num(p_sld[st.cat_idx, rnk], nan=0.0) >= 0.8],
                                  st.mean_ce, st.countries, st.sites, st.region_id)
            if rc:
                b1_sld_copy_cat.append(rc)
            rh = _lifespan_record(st.held_all_idx[np.nan_to_num(p_sld[st.held_all_idx, rnk], nan=0.0) >= 0.8],
                                  st.mean_ce, st.countries, st.sites, st.region_id)
            if rh:
                b1_sld_copy_held.append(rh)

    # Local combinations
    b1_lc_copy_cat: list[dict[str, Any]] = []
    b1_lc_copy_held: list[dict[str, Any]] = []
    b1_lc_bin_cat: list[dict[str, Any]] = []
    b1_lc_bin_held: list[dict[str, Any]] = []
    lc_bio_rows: list[dict[str, Any]] = []
    b3_lc_era_coupling = {
        gap_tag: {e: {"n": 0, "dll_sum": 0.0, "obs_joint": 0, "exp_joint": 0.0, "cal": 0} for e in range(N_ERAS)}
        for gap_tag in ("all", "gap_le05", "gap_gt05")
    }

    for lc in st.lc_by_chrom[chrom]:
        part_draws_all = []
        part_models = []
        target_states = []
        part_starts = []
        part_ends = []
        part_bin_hits = []
        part_bin_cals = []

        for p_vid in lc["parts"]:
            if p_vid in sld_vid_to_wi:
                wi, rnk = sld_vid_to_wi[p_vid]
                w = sld_windows[wi]
                d_w = sld_draws_all[wi]
                part_draws_all.append(d_w)
                part_models.append(sld_models[wi])
                target_states.append(rnk + 1)
                part_starts.append(w["start_cm"])
                part_ends.append(w["end_cm"])
                # Native binary (>0.5 with >=6 markers)
                p_w = two_copy_carrier_posterior(d_w, sld_models[wi])[:, rnk]
                cal_w = (d_w >= 0).sum(axis=1) >= MIN_OBS_WINDOW
                part_bin_cals.append(cal_w)
                part_bin_hits.append(cal_w & (np.nan_to_num(p_w, nan=0.0) > 0.5))
            else:
                ci, cmod = cluster_vid_lookup[p_vid]
                cl = clusters[ci]
                d_c = cluster_draws_all[ci]
                part_draws_all.append(d_c)
                part_models.append(cmod)
                target_states.append(1)  # primary rare haplotype state
                part_starts.append(cl.start_cm)
                part_ends.append(cl.end_cm)
                cal_c, hit_c = _binary_any_pair_hit(d_c, cl.pair_local_indices)
                part_bin_cals.append(cal_c)
                part_bin_hits.append(hit_c)

        gaps = [max(0.0, float(part_starts[t + 1]) - float(part_ends[t])) for t in range(len(part_starts) - 1)]
        tot_gap = float(sum(gaps))
        chain = fit_chain_model([d[st.cat_idx] for d in part_draws_all], part_models, gaps, n_iter=10)
        p_lc = chain_target_posterior(part_draws_all, chain, target_states)
        call_lc = np.mean([(d >= 0).mean(axis=1) for d in part_draws_all], axis=0)

        # Native binary conjunction
        lc_cal = np.logical_and.reduce(part_bin_cals)
        lc_hit = np.logical_and.reduce(part_bin_hits)
        for tgt_list, sidx, mask_v in (
            (b1_lc_copy_cat, st.cat_idx, np.nan_to_num(p_lc, nan=0.0) >= 0.8),
            (b1_lc_copy_held, st.held_all_idx, np.nan_to_num(p_lc, nan=0.0) >= 0.8),
            (b1_lc_bin_cat, st.cat_idx, lc_hit),
            (b1_lc_bin_held, st.held_all_idx, lc_hit),
        ):
            rec = _lifespan_record(sidx[mask_v[sidx]], st.mean_ce, st.countries, st.sites, st.region_id)
            if rec:
                tgt_list.append(rec)

        # Module B2 regressions on local_combination
        reg_lc: dict[str, Any] = {}
        for scope in ("WestEurasia", "EastEurasia_CentralAsia"):
            sc_d = {}
            for sname in ("catalog", "heldout_all", "fit_only"):
                sidx = scope_indices[(scope, sname)]
                sub = sidx[np.isfinite(p_lc[sidx])]
                z_sub = np.column_stack([base_cov[sub], call_lc[sub]])
                sc_d[sname] = {
                    "raw": _partial_ols(p_lc[sub], time_kyr[sub], None),
                    "adj": _partial_ols(p_lc[sub], time_kyr[sub], z_sub),
                }
                if sname == "catalog":
                    sc_d["catalog_perm_adj"] = _partial_ols(p_lc[sub], perm_time_kyr[sub], z_sub)
            reg_lc[scope] = sc_d

        lc_bio_rows.append({
            "vertex_id": lc["vid"],
            "chrom": chrom,
            "search": lc["search"],
            "n_parts": len(part_draws_all),
            "span_cm": round(float(part_ends[-1] - part_starts[0]), 4),
            "tot_gap_cm": round(tot_gap, 4),
            "regressions": reg_lc,
        })

        # Module B3a: WestEurasia held-out chain coupling gain (chain vs independent parts) by era
        we_parts = [d[we_held_idx] for d in part_draws_all]
        lm_chain = chain_log_marginal(we_parts, chain, chain)
        lm_indep = np.zeros(len(we_held_idx), dtype=np.float64)
        for d_p, m_p in zip(we_parts, part_models):
            lm_indep += two_copy_log_marginal(d_p, m_p, m_p)
        dll = lm_chain - lm_indep
        has_ge2_parts = sum((d >= 0).any(axis=1).astype(np.int32) for d in we_parts) >= 2
        gap_tags = ("all", "gap_le05" if tot_gap <= 0.5 else "gap_gt05")
        era_we = st.era_id[we_held_idx]
        # Binary excess joint match within era
        cal_we = lc_cal[we_held_idx]
        hit_we = lc_hit[we_held_idx]
        p0_we = part_bin_hits[0][we_held_idx]
        p1_we = part_bin_hits[-1][we_held_idx]
        for e in range(N_ERAS):
            emk = (era_we == e) & has_ge2_parts
            if emk.any():
                dll_s = float(dll[emk].sum())
                n_e = int(emk.sum())
                for gt in gap_tags:
                    b3_lc_era_coupling[gt][e]["n"] += n_e
                    b3_lc_era_coupling[gt][e]["dll_sum"] += dll_s
            cmk = (era_we == e) & cal_we
            if cmk.any():
                nc = int(cmk.sum())
                oj = int(hit_we[cmk].sum())
                ej = float(p0_we[cmk].sum() * p1_we[cmk].sum() / nc) if len(part_bin_hits) == 2 else 0.0
                for gt in gap_tags:
                    b3_lc_era_coupling[gt][e]["cal"] += nc
                    b3_lc_era_coupling[gt][e]["obs_joint"] += oj
                    b3_lc_era_coupling[gt][e]["exp_joint"] += ej

    # --- 3. Module B1 (ibd_clade lifespans) & Module B4 (cross-scale core fragmentation) ---
    b1_ibd_all: list[dict[str, Any]] = []
    b1_ibd_ge5: list[dict[str, Any]] = []
    b4_paired_cores: list[dict[str, Any]] = []
    b4_examples: list[dict[str, Any]] = []
    b4_stats_carried: list[dict[str, Any]] = []
    b4_stats_control: list[dict[str, Any]] = []

    disj = st.disjoint_non_fit_idx
    disj_ce = st.mean_ce[disj]
    disj_reg = st.region_id[disj]

    # Pre-index disjoint confident carriers per cluster haplotype
    cl_disj_conf: list[list[np.ndarray]] = []
    for ci, cl in enumerate(clusters):
        k_haps = cluster_models[ci].n_states - 1
        h_list = []
        for k in range(k_haps):
            pk_d = cluster_post_all[ci][disj, k]
            nm_d = cluster_nminor_all[ci][disj]
            ok = (np.nan_to_num(pk_d, nan=0.0) >= 0.8) & (nm_d >= 1)
            h_list.append(disj[ok])
        cl_disj_conf.append(h_list)

    for core in st.ibd_by_chrom[chrom]:
        c_idx = core["fit_indices"]
        rec_c = _lifespan_record(c_idx, st.mean_ce, st.countries, st.sites, st.region_id)
        if rec_c:
            b1_ibd_all.append(rec_c)
            if len(c_idx) >= 5:
                b1_ibd_ge5.append(rec_c)

        c_min = float(st.mean_ce[c_idx].min())
        c_max = float(st.mean_ce[c_idx].max())
        dom_reg = Counter(int(st.region_id[int(i)]) for i in c_idx.tolist()).most_common(1)[0][0]
        core_countries = {st.countries[int(i)] for i in c_idx.tolist()}

        # Overlapping rare clusters on chrom
        carried_metrics = []
        control_metrics = []
        for ci, cl in enumerate(clusters):
            if cl.end_cm < core["start_cm"] or cl.start_cm > core["end_cm"]:
                continue
            k_haps = cluster_models[ci].n_states - 1
            for k in range(k_haps):
                pk_core = cluster_post_all[ci][c_idx, k]
                n_obs_c = int(np.isfinite(pk_core).sum())
                if n_obs_c < 2:
                    continue
                mean_p = float(np.nanmean(pk_core))
                n_ge05 = int(np.nansum(pk_core >= 0.5))
                is_carried = (mean_p >= 0.35) and (n_ge05 >= 2)
                is_control = mean_p < 0.05
                if not (is_carried or is_control):
                    continue
                d_conf = cl_disj_conf[ci][k]
                if len(d_conf) == 0:
                    continue
                d_ce = st.mean_ce[d_conf]
                pre_m = d_ce < c_min
                post_m = d_ce > c_max
                pre_idx = d_conf[pre_m]
                post_idx = d_conf[post_m]
                pre_reg_f = float(np.mean(st.region_id[pre_idx] == dom_reg)) if len(pre_idx) else None
                post_reg_f = float(np.mean(st.region_id[post_idx] == dom_reg)) if len(post_idx) else None
                pre_ctry_f = float(np.mean([st.countries[int(i)] in core_countries for i in pre_idx.tolist()])) if len(pre_idx) else None
                post_ctry_f = float(np.mean([st.countries[int(i)] in core_countries for i in post_idx.tolist()])) if len(post_idx) else None
                all_reg_f = float(np.mean(st.region_id[d_conf] == dom_reg))
                all_ctry_f = float(np.mean([st.countries[int(i)] in core_countries for i in d_conf.tolist()]))
                lookback = float(c_min - d_ce[pre_m].min()) if pre_m.any() else 0.0
                persist = float(d_ce[post_m].max() - c_max) if post_m.any() else 0.0
                entry = {
                    "lookback_yr": lookback,
                    "persist_yr": persist,
                    "n_disj": int(len(d_conf)),
                    "n_pre": int(len(pre_idx)),
                    "n_post": int(len(post_idx)),
                    "pre_reg_f": pre_reg_f,
                    "post_reg_f": post_reg_f,
                    "pre_ctry_f": pre_ctry_f,
                    "post_ctry_f": post_ctry_f,
                    "all_reg_f": all_reg_f,
                    "all_ctry_f": all_ctry_f,
                }
                if is_carried:
                    carried_metrics.append(entry)
                    b4_stats_carried.append(entry)
                    if len(pre_idx) >= 2 and len(post_idx) >= 2 and lookback >= 500 and persist >= 200 and cl.n_markers >= 3:
                        i_pre = int(pre_idx[np.argmin(st.mean_ce[pre_idx])])
                        i_post = int(post_idx[np.argmax(st.mean_ce[post_idx])])
                        b4_examples.append({
                            "core_vertex_id": core["vid"],
                            "chrom": chrom,
                            "core_cm": [round(core["start_cm"], 2), round(core["end_cm"], 2)],
                            "core_n_fit": int(len(c_idx)),
                            "core_ce": [round(c_min, 1), round(c_max, 1)],
                            "core_region": MACRO_REGIONS[dom_reg],
                            "core_countries": sorted(core_countries)[:5],
                            "cluster_id": f"{cl.cluster_id}:h{k + 1}",
                            "cluster_markers": cl.n_markers,
                            "cluster_span_cm": round(cl.span_cm, 4),
                            "core_mean_post": round(mean_p, 3),
                            "n_precursors": int(len(pre_idx)),
                            "n_descendants": int(len(post_idx)),
                            "lookback_yr": round(lookback, 1),
                            "persist_yr": round(persist, 1),
                            "all_reg_match": round(all_reg_f, 3),
                            "earliest_precursor": {
                                "id": st.master_ids[i_pre], "ce": round(float(st.mean_ce[i_pre]), 1),
                                "country": st.countries[i_pre], "region": MACRO_REGIONS[int(st.region_id[i_pre])],
                            },
                            "latest_descendant": {
                                "id": st.master_ids[i_post], "ce": round(float(st.mean_ce[i_post]), 1),
                                "country": st.countries[i_post], "region": MACRO_REGIONS[int(st.region_id[i_post])],
                            },
                        })
                else:
                    control_metrics.append(entry)
                    b4_stats_control.append(entry)

        if carried_metrics and control_metrics:
            def _mean_opt(lst: list[dict[str, Any]], key: str) -> float | None:
                vals = [x[key] for x in lst if x[key] is not None]
                return float(np.mean(vals)) if vals else None
            b4_paired_cores.append({
                "core_vid": core["vid"],
                "carried_reg": _mean_opt(carried_metrics, "all_reg_f"),
                "control_reg": _mean_opt(control_metrics, "all_reg_f"),
                "carried_ctry": _mean_opt(carried_metrics, "all_ctry_f"),
                "control_ctry": _mean_opt(control_metrics, "all_ctry_f"),
                "carried_pre_reg": _mean_opt(carried_metrics, "pre_reg_f"),
                "control_pre_reg": _mean_opt(control_metrics, "pre_reg_f"),
                "carried_post_reg": _mean_opt(carried_metrics, "post_reg_f"),
                "control_post_reg": _mean_opt(control_metrics, "post_reg_f"),
                "carried_pre_ctry": _mean_opt(carried_metrics, "pre_ctry_f"),
                "control_pre_ctry": _mean_opt(control_metrics, "pre_ctry_f"),
                "carried_post_ctry": _mean_opt(carried_metrics, "post_ctry_f"),
                "control_post_ctry": _mean_opt(control_metrics, "post_ctry_f"),
                "carried_lookback": _mean_opt(carried_metrics, "lookback_yr"),
                "control_lookback": _mean_opt(control_metrics, "lookback_yr"),
                "carried_persist": _mean_opt(carried_metrics, "persist_yr"),
                "control_persist": _mean_opt(control_metrics, "persist_yr"),
            })

    return {
        "chrom": chrom,
        "b1": {
            "ibd_all": b1_ibd_all,
            "ibd_ge5": b1_ibd_ge5,
            "lc_copy_cat": b1_lc_copy_cat,
            "lc_copy_held": b1_lc_copy_held,
            "lc_bin_cat": b1_lc_bin_cat,
            "lc_bin_held": b1_lc_bin_held,
            "rare_copy_cat": b1_rare_copy_cat,
            "rare_copy_held": b1_rare_copy_held,
            "rare_bin_cat": b1_rare_bin_cat,
            "rare_bin_held": b1_rare_bin_held,
            "sld_copy_cat": b1_sld_copy_cat,
            "sld_copy_held": b1_sld_copy_held,
            "cov_ratios": b1_cov_ratios,
        },
        "rare_bio_rows": rare_bio_rows,
        "lc_bio_rows": lc_bio_rows,
        "b3_rare_era_brier": b3_rare_era_brier,
        "b3_lc_era_coupling": b3_lc_era_coupling,
        "b4_paired_cores": b4_paired_cores,
        "b4_stats_carried": b4_stats_carried,
        "b4_stats_control": b4_stats_control,
        "b4_examples": b4_examples,
    }


def _parallel(fn, items, workers: int):
    if workers == 1:
        return [fn(x) for x in items]
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
        return list(pool.map(fn, items))


def _paired_wilcoxon(a_vals: list[float], b_vals: list[float]) -> dict[str, Any]:
    a = np.array(a_vals, dtype=np.float64)
    b = np.array(b_vals, dtype=np.float64)
    diff = a - b
    nz = diff[diff != 0]
    p = float(wilcoxon(nz).pvalue) if len(nz) >= 6 else None
    return {
        "n_pairs": int(len(diff)),
        "mean_carried": round(float(a.mean()), 4) if len(a) else None,
        "mean_control": round(float(b.mean()), 4) if len(b) else None,
        "mean_diff": round(float(diff.mean()), 4) if len(diff) else None,
        "median_diff": round(float(np.median(diff)), 4) if len(diff) else None,
        "wins": int((diff > 0).sum()),
        "ties": int((diff == 0).sum()),
        "losses": int((diff < 0).sum()),
        "wilcoxon_p": p,
    }


def _summarize_movers(rows: list[dict[str, Any]], scope: str, id_key: str) -> dict[str, Any]:
    """Apply BH-FDR on catalog ancestry-adjusted slopes and measure strict held-out replication."""
    cat_p = [r["regressions"][scope]["catalog"]["adj"]["p"] for r in rows]
    perm_p = [r["regressions"][scope]["catalog_perm_adj"]["p"] for r in rows]
    cat_q = _bh_fdr(cat_p)
    perm_q = _bh_fdr(perm_p)

    nominated_idx = []
    perm_nom = 0
    for i, r in enumerate(rows):
        t_c = r["regressions"][scope]["catalog"]["adj"]["t"]
        if cat_q[i] is not None and cat_q[i] < 0.05 and t_c is not None and abs(t_c) >= 3.5:
            nominated_idx.append(i)
        t_p = r["regressions"][scope]["catalog_perm_adj"]["t"]
        if perm_q[i] is not None and perm_q[i] < 0.05 and t_p is not None and abs(t_p) >= 3.5:
            perm_nom += 1

    def _rep_stats(indices: list[int], split_name: str) -> dict[str, Any]:
        same_sign = 0
        sig_same = 0
        assessable = 0
        for i in indices:
            tc = rows[i]["regressions"][scope]["catalog"]["adj"]["t"]
            th = rows[i]["regressions"][scope][split_name]["adj"]["t"]
            ph = rows[i]["regressions"][scope][split_name]["adj"]["p"]
            if tc is None or th is None or ph is None:
                continue
            assessable += 1
            if (tc > 0 and th > 0) or (tc < 0 and th < 0):
                same_sign += 1
                if ph < 0.10:  # one-sided p < 0.05 == two-sided p < 0.10 with matching sign
                    sig_same += 1
        return {
            "nominated": len(indices),
            "assessable": assessable,
            "same_sign": same_sign,
            "same_sign_frac": round(same_sign / assessable, 4) if assessable else None,
            "onesided_p05": sig_same,
            "onesided_p05_frac": round(sig_same / assessable, 4) if assessable else None,
        }

    rising = [i for i in nominated_idx if rows[i]["regressions"][scope]["catalog"]["adj"]["t"] > 0]
    falling = [i for i in nominated_idx if rows[i]["regressions"][scope]["catalog"]["adj"]["t"] < 0]

    # Raw (unadjusted) vs ancestry-adjusted correlation across all rows on catalog
    raw_t = [r["regressions"][scope]["catalog"]["raw"]["t"] for r in rows]
    adj_t = [r["regressions"][scope]["catalog"]["adj"]["t"] for r in rows]
    n_raw_sig = sum(
        p is not None and p < 0.05 and t is not None and abs(t) >= 3.5
        for p, t in zip(_bh_fdr([r["regressions"][scope]["catalog"]["raw"]["p"] for r in rows]), raw_t)
    )

    # Top 20 replicated hits (10 rising, 10 falling) ranked by |t_cat|
    def _top_list(indices: list[int], limit: int = 10) -> list[dict[str, Any]]:
        ordered = sorted(
            indices,
            key=lambda i: (-abs(rows[i]["regressions"][scope]["catalog"]["adj"]["t"]), rows[i][id_key]),
        )
        out = []
        for i in ordered:
            r = rows[i]
            tc = r["regressions"][scope]["catalog"]["adj"]["t"]
            th = r["regressions"][scope]["heldout_all"]["adj"]["t"]
            ph = r["regressions"][scope]["heldout_all"]["adj"]["p"]
            if th is None or ph is None or (tc * th <= 0) or ph >= 0.10:
                continue
            item = {
                "id": r[id_key],
                "chrom": r["chrom"],
                "cat_adj": r["regressions"][scope]["catalog"]["adj"],
                "cat_q": round(float(cat_q[i]), 8),
                "held_adj": r["regressions"][scope]["heldout_all"]["adj"],
                "fit_only_adj": r["regressions"][scope]["fit_only"]["adj"],
            }
            if "bp_start" in r:
                item.update({
                    "bp_start": r["bp_start"],
                    "bp_end": r["bp_end"],
                    "n_markers": r["n_markers"],
                    "span_cm": r["span_cm"],
                    "era_em_cat": r["era_em"][scope]["catalog"],
                    "era_em_held": r["era_em"][scope]["heldout_all"],
                    "bounds_cat": r["bounds_cat"],
                    "bounds_held": r["bounds_held"],
                })
            else:
                item.update({
                    "search": r["search"],
                    "n_parts": r["n_parts"],
                    "span_cm": r["span_cm"],
                })
            out.append(item)
            if len(out) >= limit:
                break
        return out

    return {
        "n_tested": len(rows),
        "raw_fdr05_t35": int(n_raw_sig),
        "adj_fdr05_t35": len(nominated_idx),
        "adj_rising": len(rising),
        "adj_falling": len(falling),
        "perm_null_fdr05_t35": int(perm_nom),
        "replication_heldout_all": _rep_stats(nominated_idx, "heldout_all"),
        "replication_fit_only": _rep_stats(nominated_idx, "fit_only"),
        "rising_heldout_all": _rep_stats(rising, "heldout_all"),
        "falling_heldout_all": _rep_stats(falling, "heldout_all"),
        "top_replicated_rising": _top_list(rising, 10),
        "top_replicated_falling": _top_list(falling, 10),
    }


def _classify_archetypes(rare_rows: list[dict[str, Any]], scope: str) -> dict[str, Any]:
    """Catalog-nominated biographical archetypes and held-out validation."""
    eligible = [r for r in rare_rows if r["cat_exp_chroms"] >= 10.0 and r["held_exp_chroms"] >= 5.0]
    counts = Counter()
    replicated = Counter()
    examples: dict[str, list[dict[str, Any]]] = defaultdict(list)

    for r in eligible:
        ec = r["era_em"][scope]["catalog"]
        eh = r["era_em"][scope]["heldout_all"]
        nc = r["era_neff"][scope]["catalog"]
        nh = r["era_neff"][scope]["heldout_all"]
        cc = r["era_nconf"][scope]["catalog"]
        ch = r["era_nconf"][scope]["heldout_all"]
        bc = r["bounds_cat"]
        bh = r["bounds_held"]

        # 1. Deep persistent: >=1% in Paleo/Neo AND >=1% in Early/High Med, span >= 6000 yr
        early_c = max(ec[0], ec[1])
        med_c = max(ec[5], ec[6])
        early_h = max(eh[0], eh[1])
        med_h = max(eh[5], eh[6])
        if early_c >= 0.01 and med_c >= 0.01 and bc and bc["span_yr"] >= 6000.0:
            counts["deep_persistent"] += 1
            rep = (early_h >= 0.005 and med_h >= 0.005 and bh is not None and bh["span_yr"] >= 4500.0)
            if rep:
                replicated["deep_persistent"] += 1
                examples["deep_persistent"].append(r)

        # 2. Early declining (turnover): peak >=2% in Paleo/Neo (N_eff>=100) and >=3x drop in Med (N_eff>=400)
        med_mean_c = 0.5 * (ec[5] + ec[6])
        med_mean_h = 0.5 * (eh[5] + eh[6])
        if (
            early_c >= 0.02
            and (nc[0] + nc[1]) >= 100.0
            and (nc[5] + nc[6]) >= 400.0
            and early_c >= 3.0 * max(med_mean_c, 1e-6)
        ):
            counts["early_declining"] += 1
            if early_h >= 2.0 * max(med_mean_h, 1e-6) and early_h >= 0.005:
                replicated["early_declining"] += 1
                examples["early_declining"].append(r)

        # 3. Horizon emergent: 0 confident carriers & EM<0.002 prior to transition (cum N_eff>=250), rising to >=0.02 after
        emerged_era = None
        for t_era in (2, 3, 4):  # Bronze_Age, Iron_Age, Historical (>=0 CE)
            pre_neff = sum(nc[:t_era])
            pre_conf = sum(cc[:t_era])
            pre_max_em = max(ec[:t_era])
            post_max_em = max(ec[t_era:])
            if pre_neff >= 250.0 and pre_conf == 0 and pre_max_em < 0.002 and post_max_em >= 0.02:
                emerged_era = t_era
                break
        if emerged_era is not None:
            counts["horizon_emergent"] += 1
            pre_h_em = max(eh[:emerged_era])
            post_h_em = max(eh[emerged_era:])
            if sum(ch[:emerged_era]) == 0 and post_h_em >= 0.005 and post_h_em >= 3.0 * max(pre_h_em, 1e-5):
                replicated["horizon_emergent"] += 1
                examples["horizon_emergent"].append({**r, "_emerged_era": ERAS[emerged_era][0]})

        # 4. Localized transient: IQR <= 500 yr and top-2 countries >= 80%
        if bc and bc["n"] >= 5 and bc["iqr_yr"] <= 500.0 and bc["top2_country_share"] >= 0.80:
            counts["localized_transient"] += 1
            if bh and bh["n"] >= 2 and bh["iqr_yr"] <= 750.0 and bh["top2_country_share"] >= 0.70:
                replicated["localized_transient"] += 1
                examples["localized_transient"].append(r)

    def _compact_ex(arch: str, limit: int = 8) -> list[dict[str, Any]]:
        lst = examples[arch]
        if arch == "deep_persistent":
            lst.sort(key=lambda x: (x["bounds_cat"]["span_yr"], x["n_markers"]), reverse=True)
        elif arch == "early_declining":
            lst.sort(key=lambda x: max(x["era_em"][scope]["catalog"][:2]), reverse=True)
        elif arch == "horizon_emergent":
            lst.sort(key=lambda x: max(x["era_em"][scope]["catalog"][2:]), reverse=True)
        else:
            lst.sort(key=lambda x: (x["bounds_cat"]["n"], -x["bounds_cat"]["iqr_yr"]), reverse=True)
        out = []
        for x in lst[:limit]:
            d = {
                "hap_id": x["hap_id"],
                "chrom": x["chrom"],
                "bp_start": x["bp_start"],
                "bp_end": x["bp_end"],
                "n_markers": x["n_markers"],
                "span_cm": x["span_cm"],
                "era_em_cat": x["era_em"][scope]["catalog"],
                "era_em_held": x["era_em"][scope]["heldout_all"],
                "bounds_cat": x["bounds_cat"],
                "bounds_held": x["bounds_held"],
            }
            if "_emerged_era" in x:
                d["emerged_era"] = x["_emerged_era"]
            if x.get("birth_lag"):
                d["birth_lag"] = x["birth_lag"]
            out.append(d)
        return out

    return {
        "n_eligible_haplotypes": len(eligible),
        "archetypes": {
            arch: {
                "catalog_nominated": int(counts[arch]),
                "heldout_replicated": int(replicated[arch]),
                "replication_frac": round(replicated[arch] / counts[arch], 4) if counts[arch] else None,
                "examples": _compact_ex(arch),
            }
            for arch in ("deep_persistent", "early_declining", "horizon_emergent", "localized_transient")
        },
    }


def run_audit(args: argparse.Namespace) -> dict[str, Any]:
    global _STATE
    t0 = time.time()
    versions = toolkit_versions()
    if versions != TOOLKIT_PIN:
        raise ValueError(f"Expected pinned Discovery toolkit {TOOLKIT_PIN}, got {versions}")
    if not 1 <= args.workers <= 8:
        raise ValueError("Expected 1..8 workers")

    # Verify pins
    if file_sha256(args.store / "manifest.json") != STORE_MANIFEST_PIN:
        raise ValueError("Store manifest digest mismatch")
    for fname in ("merge_manifest.tsv", "panel.tsv", "panel.npz"):
        if file_sha256(args.panel_dir / fname) != PINS["catalog"][fname]:
            raise ValueError(f"Panel input mismatch: {fname}")
    if file_sha256(args.panel_dir / "markers.snp") != GRID:
        raise ValueError("markers.snp digest mismatch")

    print("[0.0s] Loading atlas-catalog, release dates, and pinned partition...", flush=True)
    store = AtlasStore.load(args.store, load_profiles=True, load_incidences=True)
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
    n_cat, n_ref, n_fit = len(cat_entries), len(ref_entries), len(fit_entries)
    all_rows = np.array([r[0] for r in all_entries], dtype=np.int64)

    pid_to_all = {r[5]: i for i, r in enumerate(all_entries)}
    cat_idx = np.arange(0, n_cat, dtype=np.int64)
    ref_reps = representative_rows(ref_entries)
    fit_reps = representative_rows(fit_entries)
    ref_rep_idx = np.array([pid_to_all[r[5]] for r in ref_reps], dtype=np.int64)
    fit_only_idx = np.array([pid_to_all[r[5]] for r in fit_reps], dtype=np.int64)
    held_all_idx = np.r_[ref_rep_idx, fit_only_idx]
    disjoint_non_fit_idx = np.arange(0, n_cat + n_ref, dtype=np.int64)

    # Extract 100%-complete date, country, site, macro-region, and assay metadata
    mean_ce = np.empty(len(all_entries), dtype=np.float64)
    era_id = np.empty(len(all_entries), dtype=np.int8)
    region_id = np.empty(len(all_entries), dtype=np.int8)
    assay_cat = np.empty(len(all_entries), dtype=np.int8)
    countries: list[str] = []
    sites: list[str] = []
    master_ids: list[str] = []

    for i, entry in enumerate(all_entries):
        row_idx = entry[0]
        pid, gid = entry[5], entry[6]
        r_meta = roster[row_idx]
        p_meta = src.panel.people.get(gid, {})
        raw_ce = p_meta.get("mean_ce")
        if raw_ce is None or str(raw_ce).strip() == "":
            raw_ce = r_meta.get("mean_ce", "")
        if raw_ce is None or str(raw_ce).strip() == "":
            raise ValueError(f"Missing date for {pid} ({gid})")
        ce = float(raw_ce)
        if not (-45000.0 <= ce <= 1950.0):
            raise ValueError(f"Out-of-range calendar date {ce} for {pid}")
        ctry = (r_meta.get("country") or "").strip()
        site = (p_meta.get("site") or r_meta.get("site") or "").strip()
        assay = (p_meta.get("assay") or r_meta.get("assay") or "").strip()
        nets = list(p_meta.get("source_networks") or [])
        mean_ce[i] = ce
        era_id[i] = _era_index(ce)
        region_id[i] = _classify_region(nets, r_meta.get("owning_panel", ""), ctry)
        assay_cat[i] = _classify_assay(assay)
        countries.append(ctry)
        sites.append(site)
        master_ids.append(pid)

    # Group atlas structures by chromosome
    clusters = extract_rare_clusters(store)
    clusters_by_chrom: dict[int, list[RareCluster]] = {c: [] for c in CHROMS}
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

    inc_by_v: dict[str, list[int]] = defaultdict(list)
    for inc in store.incidences:
        if inc.supported and inc.person_id in pid_to_all:
            inc_by_v[inc.vertex_id].append(pid_to_all[inc.person_id])
    ibd_by_chrom: dict[int, list[dict[str, Any]]] = {c: [] for c in CHROMS}
    for vid, v in sorted(store.vertices.items()):
        if v.builder == "ibd_clade":
            f_idx = sorted(set(inc_by_v.get(vid, [])))
            if len(f_idx) >= 2:
                ibd_by_chrom[v.chrom].append({
                    "vid": vid,
                    "start_cm": float(v.start_cm),
                    "end_cm": float(v.end_cm),
                    "fit_indices": np.array(f_idx, dtype=np.int64),
                })

    print(f"[{time.time()-t0:.1f}s] Fitting LOCO PC1..PC10 on reference ({n_ref} people)...", flush=True)
    ref_rows = np.array([r[0] for r in ref_entries], dtype=np.int64)
    loco_suite = fit_loco_pca_suite(packed, tv, ref_rows, CHROMS)

    _STATE = BioState(
        packed=packed, tv=tv, loco_suite=loco_suite, all_rows=all_rows,
        cat_idx=cat_idx, held_all_idx=held_all_idx, fit_only_idx=fit_only_idx,
        disjoint_non_fit_idx=disjoint_non_fit_idx, mean_ce=mean_ce, era_id=era_id,
        region_id=region_id, assay_cat=assay_cat, countries=countries, sites=sites,
        master_ids=master_ids, clusters_by_chrom=clusters_by_chrom,
        sld_by_chrom=sld_by_chrom, lc_by_chrom=lc_by_chrom, ibd_by_chrom=ibd_by_chrom,
    )
    print(f"[{time.time()-t0:.1f}s] Running Modules B1-B4 across 22 autosomes ({args.workers} workers)...", flush=True)
    chrom_out = _parallel(_run_chrom, list(CHROMS), args.workers)
    _STATE = None
    print(f"[{time.time()-t0:.1f}s] Aggregating biography tables...", flush=True)

    # --- Aggregate Module B1 ---
    b1_lists = defaultdict(list)
    cov_acc = {"bin": [], "post": [], "em": []}
    for r in chrom_out:
        for k, v in r["b1"].items():
            if k == "cov_ratios":
                for ck in cov_acc:
                    cov_acc[ck].extend(v[ck])
            else:
                b1_lists[k].extend(v)

    cov_ctrl_summary = {}
    for ck, vals in cov_acc.items():
        arr = np.array(vals, dtype=np.float64)
        cov_ctrl_summary[ck] = {
            "n_haplotypes": int(len(arr)),
            "median_ratio_50_vs_100": round(float(np.median(arr)), 4) if len(arr) else None,
            "mean_ratio_50_vs_100": round(float(np.mean(arr)), 4) if len(arr) else None,
            "p25": round(float(np.quantile(arr, 0.25)), 4) if len(arr) else None,
            "p75": round(float(np.quantile(arr, 0.75)), 4) if len(arr) else None,
        }

    b1_summary = {
        "lifespans": {k: _summarize_lifespans(v) for k, v in sorted(b1_lists.items())},
        "coverage_invariance_50pct_mask": cov_ctrl_summary,
    }

    # --- Aggregate Module B2 ---
    all_rare_rows = [row for r in chrom_out for row in r["rare_bio_rows"]]
    all_lc_rows = [row for r in chrom_out for row in r["lc_bio_rows"]]
    b2_summary = {
        "n_rare_haplotypes": len(all_rare_rows),
        "n_local_combinations": len(all_lc_rows),
        "rare_movers_WestEurasia": _summarize_movers(all_rare_rows, "WestEurasia", "hap_id"),
        "rare_movers_EastEurasia": _summarize_movers(all_rare_rows, "EastEurasia_CentralAsia", "hap_id"),
        "lc_movers_WestEurasia": _summarize_movers(all_lc_rows, "WestEurasia", "vertex_id"),
        "lc_movers_EastEurasia": _summarize_movers(all_lc_rows, "EastEurasia_CentralAsia", "vertex_id"),
        "archetypes_WestEurasia": _classify_archetypes(all_rare_rows, "WestEurasia"),
        "archetypes_Global": _classify_archetypes(all_rare_rows, "Global"),
    }

    # --- Aggregate Module B3 ---
    b3_rare_by_era = {}
    for e in range(N_ERAS):
        n_t = sum(r["b3_rare_era_brier"][e]["n"] for r in chrom_out)
        rb = sum(r["b3_rare_era_brier"][e]["ref_brier"] for r in chrom_out)
        cb = sum(r["b3_rare_era_brier"][e]["cl_brier"] for r in chrom_out)
        rl = sum(r["b3_rare_era_brier"][e]["ref_ll"] for r in chrom_out)
        cll = sum(r["b3_rare_era_brier"][e]["cl_ll"] for r in chrom_out)
        o1n = sum(r["b3_rare_era_brier"][e]["o1_n"] for r in chrom_out)
        o1y = sum(r["b3_rare_era_brier"][e]["o1_y"] for r in chrom_out)
        b3_rare_by_era[ERAS[e][0]] = {
            "n_calls": int(n_t),
            "ref_brier": round(rb / n_t, 7) if n_t else None,
            "cluster_brier": round(cb / n_t, 7) if n_t else None,
            "brier_rel_gain": round((rb - cb) / rb, 5) if rb > 0 else None,
            "ll_rel_gain": round((rl - cll) / rl, 5) if rl > 0 else None,
            "other1_n": int(o1n),
            "other1_minor_rate": round(o1y / o1n, 5) if o1n else None,
        }

    b3_lc_by_era: dict[str, dict[str, Any]] = {}
    for gt in ("all", "gap_le05", "gap_gt05"):
        b3_lc_by_era[gt] = {}
        for e in range(N_ERAS):
            n_t = sum(r["b3_lc_era_coupling"][gt][e]["n"] for r in chrom_out)
            ds = sum(r["b3_lc_era_coupling"][gt][e]["dll_sum"] for r in chrom_out)
            cal = sum(r["b3_lc_era_coupling"][gt][e]["cal"] for r in chrom_out)
            oj = sum(r["b3_lc_era_coupling"][gt][e]["obs_joint"] for r in chrom_out)
            ej = sum(r["b3_lc_era_coupling"][gt][e]["exp_joint"] for r in chrom_out)
            b3_lc_by_era[gt][ERAS[e][0]] = {
                "n_obs": int(n_t),
                "mean_chain_dll": round(ds / n_t, 6) if n_t else None,
                "binary_callable": int(cal),
                "binary_obs_joint": int(oj),
                "binary_exp_joint": round(ej, 2),
                "binary_excess_ratio": round(oj / ej, 4) if ej > 0 else None,
            }

    # Module B3b: birth lag summary across catalog-emergent m>=3 rare haplotypes
    bl_rows = [r for r in all_rare_rows if r["birth_lag"] is not None]
    # Also restrict to catalog horizon_emergent haplotypes with m>=3
    we_emergent_ids = {
        x["hap_id"] for x in b2_summary["archetypes_WestEurasia"]["archetypes"]["horizon_emergent"]["examples"]
    }
    gl_emergent_all = []
    for r in all_rare_rows:
        if r["n_markers"] >= 3 and r["birth_lag"] is not None:
            ec = r["era_em"]["Global"]["catalog"]
            nc = r["era_neff"]["Global"]["catalog"]
            cc = r["era_nconf"]["Global"]["catalog"]
            if sum(nc[:2]) >= 250.0 and sum(cc[:2]) == 0 and max(ec[:2]) < 0.002 and max(ec[2:]) >= 0.01:
                gl_emergent_all.append(r)

    def _bl_summary(lst: list[dict[str, Any]]) -> dict[str, Any]:
        if not lst:
            return {"n_clusters": 0}
        cat_uncoup = sum(x["birth_lag"]["pre_cat_n_snps_ge005"] >= 1 for x in lst)
        cat_uncoup_ge2 = sum(x["birth_lag"]["pre_cat_n_snps_ge005"] >= 2 for x in lst)
        held_uncoup = sum(x["birth_lag"]["pre_held_n_snps_ge005"] >= 1 for x in lst)
        held_no_pre_coup = sum(x["birth_lag"]["pre_held_n_coupled"] == 0 for x in lst)
        return {
            "n_clusters": len(lst),
            "pre_cat_any_component_ge005": int(cat_uncoup),
            "pre_cat_ge2_components_ge005": int(cat_uncoup_ge2),
            "pre_held_any_component_ge005": int(held_uncoup),
            "pre_held_zero_coupled": int(held_no_pre_coup),
            "median_pre_cat_max_snp_maf": round(float(np.median([x["birth_lag"]["pre_cat_max_snp_maf"] for x in lst])), 5),
            "median_pre_held_max_snp_maf": round(float(np.median([x["birth_lag"]["pre_held_max_snp_maf"] for x in lst])), 5),
        }

    b3_summary = {
        "rare_cluster_coherence_by_era_WestEurasia_heldout": b3_rare_by_era,
        "local_combination_coupling_by_era_WestEurasia_heldout": b3_lc_by_era,
        "birth_lag_all_post_neolithic_m_ge3": _bl_summary(bl_rows),
        "birth_lag_emergent_m_ge3": _bl_summary(gl_emergent_all),
        "we_emergent_example_count": len(we_emergent_ids),
    }

    # --- Aggregate Module B4 ---
    paired_cores = [x for r in chrom_out for x in r["b4_paired_cores"]]
    carried_all = [x for r in chrom_out for x in r["b4_stats_carried"]]
    control_all = [x for r in chrom_out for x in r["b4_stats_control"]]
    examples_all = [x for r in chrom_out for x in r["b4_examples"]]
    examples_all.sort(
        key=lambda x: (-x["all_reg_match"], -(x["lookback_yr"] + x["persist_yr"]), -x["cluster_markers"], x["core_vertex_id"], x["cluster_id"])
    )
    # Deduplicate examples by cluster_id for diverse worked cases
    seen_cl = set()
    top_b4_examples = []
    for ex in examples_all:
        if ex["cluster_id"] in seen_cl:
            continue
        seen_cl.add(ex["cluster_id"])
        top_b4_examples.append(ex)
        if len(top_b4_examples) >= 15:
            break

    def _pair_test(k_a: str, k_b: str) -> dict[str, Any]:
        av, bv = [], []
        for row in paired_cores:
            if row[k_a] is not None and row[k_b] is not None:
                av.append(row[k_a])
                bv.append(row[k_b])
        return _paired_wilcoxon(av, bv)

    def _dist_stat(lst: list[dict[str, Any]], key: str) -> dict[str, float | int]:
        vals = np.array([x[key] for x in lst if x[key] is not None], dtype=np.float64)
        nz = vals[vals > 0]
        return {
            "n": int(len(vals)),
            "n_positive": int(len(nz)),
            "median_all": round(float(np.median(vals)), 1) if len(vals) else 0.0,
            "median_positive": round(float(np.median(nz)), 1) if len(nz) else 0.0,
            "p90_all": round(float(np.quantile(vals, 0.90)), 1) if len(vals) else 0.0,
        }

    b4_summary = {
        "n_core_carried_pairs": len(carried_all),
        "n_core_control_pairs": len(control_all),
        "n_paired_cores": len(paired_cores),
        "carried_lookback_yr": _dist_stat(carried_all, "lookback_yr"),
        "carried_persist_yr": _dist_stat(carried_all, "persist_yr"),
        "paired_tests": {
            "all_disjoint_same_region": _pair_test("carried_reg", "control_reg"),
            "all_disjoint_same_country": _pair_test("carried_ctry", "control_ctry"),
            "precursors_same_region": _pair_test("carried_pre_reg", "control_pre_reg"),
            "precursors_same_country": _pair_test("carried_pre_ctry", "control_pre_ctry"),
            "descendants_same_region": _pair_test("carried_post_reg", "control_post_reg"),
            "descendants_same_country": _pair_test("carried_post_ctry", "control_post_ctry"),
            "lookback_yr": _pair_test("carried_lookback", "control_lookback"),
            "persist_yr": _pair_test("carried_persist", "control_persist"),
        },
        "top_fragmentation_examples": top_b4_examples,
    }

    report = {
        "pins": {
            "store_manifest": STORE_MANIFEST_PIN,
            "collection": COLLECTION,
            "merge_manifest": PINS["catalog"]["merge_manifest.tsv"],
            "panel_tsv": PINS["catalog"]["panel.tsv"],
            "panel_npz": PINS["catalog"]["panel.npz"],
            "markers_snp": GRID,
        },
        "environment": {
            "pattern_atlas": __version__,
            "toolkit": versions,
            "numpy": np.__version__,
            "python": sys.version.split()[0],
        },
        "roster": {
            "total_dated": len(all_entries),
            "catalog": n_cat,
            "reference": n_ref,
            "fit": n_fit,
            "heldout_all_family_reps": int(len(held_all_idx)),
            "fit_only_family_reps": int(len(fit_only_idx)),
            "by_region": {
                MACRO_REGIONS[ri]: int((region_id == ri).sum()) for ri in range(len(MACRO_REGIONS))
            },
            "by_era": {
                ERAS[ei][0]: int((era_id == ei).sum()) for ei in range(N_ERAS)
            },
        },
        "module_b1_lifespans_and_coverage": b1_summary,
        "module_b2_trajectories_and_archetypes": b2_summary,
        "module_b3_coupling_and_birth_lag": b3_summary,
        "module_b4_core_fragmentation": b4_summary,
    }
    print(f"[{time.time()-t0:.1f}s] Haplotype biographies audit complete.", flush=True)
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args(argv)
    report = run_audit(args)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(report) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
