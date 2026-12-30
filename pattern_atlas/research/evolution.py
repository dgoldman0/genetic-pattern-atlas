"""Empirical multi-chromosome pattern observations for evolution and hierarchy studies."""
from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
import multiprocessing
from typing import Any

import numpy as np

from ..adapters.discovery import in_masked_region, unpack_dosage
from ..builders.inputs import CHROMS
from ..models.baselines import build_pc_strata, fit_loco_pca_suite, permute_within_strata, project_pca_ridge
from ..models.evolution import (
    EpochData, LocusObservation, TrackerThresholds, locus_obs_from_binary_posterior,
    locus_obs_from_two_copy,
)
from ..models.recognition import (
    ChainModel, TwoCopyModel, chain_target_posterior, fit_chain_model,
    fit_rare_cluster, fit_short_ld_two_copy, polarize_minor_draws, two_copy_carrier_posterior,
)
from ..models.short_ld import single_draws
from .chronology import HORIZONS, N_HORIZONS, horizon_index
from .inputs import CatalogInputs
from .patterns import PatternIndex


# Exact frozen calibrated thresholds from Phase 1 post-v1 patch (`audits/evolution_benchmark_patch.json`, d54ee53)
FROZEN_THRESHOLDS = TrackerThresholds(
    theta_adj=4.0,
    theta_raw=5.0,
    theta_k2=3.0,
    theta_active_w=0.08,
    theta_step_j=0.25,
    theta_disjoint_j=0.12,
    theta_iso=0.55,
    theta_excl=-0.20,
    theta_fuse_jump=0.05,
    theta_decouple=2.8,
    theta_mid_pres=0.35,
    theta_eff_mid=8.0,
    theta_flank_cont=2.0,
    theta_flank_orth=-2.0,
    theta_s2_z=2.6,
    theta_s2_flip_z=3.0,
    theta_perm_p=0.15,
    delta_abstain=0.15,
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
    min_cut_carriers=8.0,
)


def _seed(token: str) -> int:
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


@dataclass(frozen=True)
class PatternMeta:
    """Compact metadata for one constituent pattern across all 13,152 dated individuals."""

    idx: int                       # column index in global P_mat / O_mat / CF_mat / DIRECT_mat
    pattern_id: str                # e.g. "rcl_xxx:h1", "lc_vtx_xxx", "sld_chr1_0012"
    chrom: int
    tier: str                      # "rare_pair" | "local_combination" | "short_ld"
    start_bp: int
    end_bp: int
    start_cm: float
    end_cm: float
    n_markers: int
    pi_global: float               # global carrier prior (for binary_like fallback)
    state_idx: int                 # 1-based state index inside TwoCopyModel (for rare_pair/short_ld)
    flank_sld_idx: int | None      # index into chrom's short_ld window list for adjacent cis flank
    flank_cm: float
    in_pool_r: bool                # True for rare_pair + local_combination
    in_pool_m: bool                # True for Pool R + selected short_ld windows


@dataclass
class EvolutionState:
    """Read-only in-memory state shared across forked workers."""

    n_all: int
    horizon_id: np.ndarray         # (N_all,) int8 in 0..4
    region_id: np.ndarray          # (N_all,) int8 in 0..4 (0=WestEurasia)
    assay_cat: np.ndarray          # (N_all,) int8 in 0..3
    panel_names: list[str]         # (N_all,) owning_panel string per individual
    countries: list[str]           # (N_all,) country string per individual
    mean_ce: np.ndarray            # (N_all,) float64 calendar year
    is_cat: np.ndarray             # (N_all,) bool
    is_held_all: np.ndarray        # (N_all,) bool (3,915 family reps)
    is_fit_only: np.ndarray        # (N_all,) bool (1,853 fit-only family reps)

    # Covariates per chromosome (LOCO) and global averages for EvolutionTracker
    cov10_by_chrom: dict[int, np.ndarray]        # (N_all, 14) [10 PCs, 3 assay, coverage]
    cov20p_by_chrom: dict[int, np.ndarray]       # (N_all, 24 + P_panel) with coverage and panel dummies
    cov10_global: np.ndarray                     # (N_all, 13)
    cov20p_global: np.ndarray                    # (N_all, 23 + P_panel)
    perm_strata_by_chrom: dict[int, np.ndarray]  # (N_all,) int64 stratum labels for N1b
    panel_dummy_names: list[str]

    # Pattern matrices across all Pool M patterns (Pool R is a column subset)
    patterns: list[PatternMeta]
    pat_chroms: np.ndarray         # (M,) int64
    p_mat: np.ndarray              # (N_all, M) float32 carrier posterior (NaN when unobserved)
    o_mat: np.ndarray              # (N_all, M) bool observed mask
    cf_mat: np.ndarray             # (N_all, M) float32 call fraction
    direct_mat: np.ndarray         # (N_all, M) bool direct multi-marker or P>=0.8 call

    # Raw two-copy model payloads keyed by pattern_id for exact LocusObservation construction
    two_copy_specs: dict[str, dict[str, Any]]
    # Flanking short_ld posteriors keyed by (chrom, sld_local_idx) -> (N_all, F) float32
    flank_posts: dict[tuple[int, int], np.ndarray]


# Only forked worker processes hold this reference. Sequential callers pass data directly.
_WORKER_INPUTS: dict[str, Any] | None = None


def _initialize_worker(inputs: dict[str, Any]) -> None:
    global _WORKER_INPUTS
    _WORKER_INPUTS = inputs


def _load_one_chrom_real(chrom: int, ctx: dict[str, Any] | None = None) -> dict[str, Any]:
    """Fit catalog patterns and project chromosome-specific ancestry covariates."""
    if ctx is None:
        ctx = _WORKER_INPUTS
    assert ctx is not None
    packed = ctx["packed"]
    all_rows = ctx["all_rows"]
    cat_idx = ctx["cat_idx"]
    positions = ctx["positions"]

    pcs20, cov_gw = project_pca_ridge(packed, all_rows, ctx["loco_suite"][chrom])
    # Standardize PCs and genome-wide coverage strictly on catalog rows so held-out never leaks
    c_mean = pcs20[cat_idx].mean(axis=0)
    c_sd = pcs20[cat_idx].std(axis=0)
    c_sd = np.where(c_sd > 1e-6, c_sd, 1.0)
    pcs20_std = (pcs20 - c_mean) / c_sd
    cg_mean = float(cov_gw[cat_idx].mean())
    cg_sd = float(cov_gw[cat_idx].std())
    cov_gw_std = (cov_gw - cg_mean) / (cg_sd if cg_sd > 1e-6 else 1.0)
    st_lbl, _ = build_pc_strata(pcs20[:, :10], ctx["assay_cat"], cov_gw)

    n_all = len(all_rows)

    # 1. Fit all short_ld windows on this chromosome (used as cis flanks, local_combination parts, and Pool M)
    sld_entries = ctx["sld_by_chrom"][chrom]
    sld_fitted: list[dict[str, Any]] = []
    sld_vid_to_sf: dict[str, tuple[dict[str, Any], int]] = {}
    flank_posts_c: dict[int, np.ndarray] = {}
    for s_idx, entry in enumerate(sld_entries):
        cols = entry["cols"]
        s_bp = int(positions[int(cols[0])])
        e_bp = int(positions[int(cols[-1])])
        dos = unpack_dosage(packed, all_rows, cols)
        draws = single_draws(dos)
        mod = fit_short_ld_two_copy(draws[cat_idx], entry["seq"], entry["p_ref"])
        post = two_copy_carrier_posterior(draws, mod, mode="pseudohaploid")  # (N_all, S-1)
        obs = (draws >= 0).any(axis=1)
        cf = (draws >= 0).mean(axis=1).astype(np.float32)
        masked = in_masked_region(chrom, s_bp, e_bp)
        # Flank posterior vector (N_all, S): [bg, state1, state2, ...] for cis-flank continuity
        p_any = np.clip(np.where(np.isfinite(post), post, 0.0), 0.0, 1.0)
        p_bg = np.clip(1.0 - p_any.sum(axis=1, keepdims=True), 0.01, 1.0)
        fp = np.hstack([p_bg, p_any])
        fp /= np.maximum(fp.sum(axis=1, keepdims=True), 1e-8)
        fp[~obs] = np.nan
        if not masked:
            flank_posts_c[s_idx] = fp.astype(np.float32)

        # Pick strongest non-background template on catalog for Pool M candidate evaluation
        cat_obs_rate = float(obs[cat_idx].mean())
        cat_p = post[cat_idx]
        best_s = 0
        best_info = -1.0
        if not masked and len(cols) >= 8 and entry["seq"].shape[0] >= 2:
            for st_j in range(mod.n_states - 1):
                v = cat_p[:, st_j]
                vm = v[np.isfinite(v)]
                if len(vm) < 50:
                    continue
                mu = float(vm.mean())
                if 0.04 <= mu <= 0.60:
                    info = float(vm.var()) * cat_obs_rate
                    if info > best_info:
                        best_info = info
                        best_s = st_j
        sf_rec = {
            "s_idx": s_idx,
            "vid": entry["vids"][0],
            "start_bp": s_bp,
            "end_bp": e_bp,
            "start_cm": float(entry["start_cm"]),
            "end_cm": float(entry["end_cm"]),
            "mid_cm": 0.5 * (float(entry["start_cm"]) + float(entry["end_cm"])),
            "n_markers": int(len(cols)),
            "draws": draws,
            "model": mod,
            "post": post,
            "obs": obs,
            "cf": cf,
            "best_s": best_s,
            "best_info": best_info,
            "masked": masked,
        }
        sld_fitted.append(sf_rec)
        for rnk, vid in enumerate(entry["vids"]):
            sld_vid_to_sf[vid] = (sf_rec, rnk)

    def _nearest_flank(mid_cm: float, exclude_s_idx: int = -1) -> tuple[int | None, float]:
        best_i: int | None = None
        best_d = 1e9
        for sf in sld_fitted:
            if sf["masked"] or sf["s_idx"] == exclude_s_idx:
                continue
            d = abs(sf["mid_cm"] - mid_cm)
            if 0.5 <= d <= 2.5 and d < best_d:
                best_d = d
                best_i = sf["s_idx"]
        return best_i, (best_d if best_i is not None else 1.0)

    # Collect per-pattern outputs on this chromosome
    metas: list[dict[str, Any]] = []
    p_cols: list[np.ndarray] = []
    o_cols: list[np.ndarray] = []
    cf_cols: list[np.ndarray] = []
    dir_cols: list[np.ndarray] = []
    tc_specs: dict[str, dict[str, Any]] = {}
    used_flank_idxs: set[int] = set()

    # 2. All connected rare_pair clusters (3,131 clusters -> 3,204 haplotypes)
    for cl in ctx["clusters_by_chrom"][chrom]:
        cols = cl.cols
        s_bp = int(cl.bps[0])
        e_bp = int(cl.bps[-1])
        if in_masked_region(chrom, s_bp, e_bp):
            continue
        dos = unpack_dosage(packed, all_rows, cols)
        draws = polarize_minor_draws(single_draws(dos), cl.minor_draws)
        mod = fit_rare_cluster(draws[cat_idx], cl.p_ref_minor, max_k=2)
        post = two_copy_carrier_posterior(draws, mod, mode="pseudohaploid")  # (N_all, K)
        obs = (draws >= 0).any(axis=1)
        cf = (draws >= 0).mean(axis=1).astype(np.float32)
        n_minor_obs = (draws == 1).sum(axis=1)
        mid_cm = 0.5 * (float(cl.start_cm) + float(cl.end_cm))
        fl_idx, fl_cm = _nearest_flank(mid_cm)

        for k_i in range(mod.n_states - 1):
            pid = f"{cl.cluster_id}:h{k_i + 1}"
            p_vec = post[:, k_i]
            # Direct carrier: >= 2 observed minor calls in the cluster OR confident P >= 0.8
            direct = obs & ((n_minor_obs >= 2) | (np.where(np.isfinite(p_vec), p_vec, 0.0) >= 0.80))
            pi_g = float(np.clip(1.0 - (1.0 - mod.pi[k_i + 1]) ** 2, 0.001, 0.50))
            if fl_idx is not None:
                used_flank_idxs.add(fl_idx)
            metas.append({
                "pattern_id": pid,
                "chrom": chrom,
                "tier": "rare_pair",
                "start_bp": s_bp,
                "end_bp": e_bp,
                "start_cm": float(cl.start_cm),
                "end_cm": float(cl.end_cm),
                "n_markers": int(len(cols)),
                "pi_global": pi_g,
                "state_idx": k_i + 1,
                "flank_sld_idx": fl_idx,
                "flank_cm": fl_cm,
                "in_pool_r": True,
                "in_pool_m": True,
            })
            p_cols.append(p_vec.astype(np.float32))
            o_cols.append(obs)
            cf_cols.append(cf)
            dir_cols.append(direct)
            tc_specs[pid] = {
                "kind": "two_copy",
                "draws": draws,
                "model": mod,
                "state_idx": k_i + 1,
            }

    # 3. All local_combination chains (935 chains, reusing already-fitted short_ld parts!)
    for lc in ctx["lc_by_chrom"][chrom]:
        part_vids = lc["parts"]
        if not all(pv in sld_vid_to_sf for pv in part_vids) or len(part_vids) < 2:
            continue
        part_models: list[TwoCopyModel] = []
        part_draws: list[np.ndarray] = []
        target_states: list[int] = []
        starts_cm: list[float] = []
        ends_cm: list[float] = []
        all_bp: list[int] = []
        n_mk = 0
        for pvid in part_vids:
            sf, rnk = sld_vid_to_sf[pvid]
            part_models.append(sf["model"])
            part_draws.append(sf["draws"])
            target_states.append(rnk + 1)
            starts_cm.append(sf["start_cm"])
            ends_cm.append(sf["end_cm"])
            all_bp.extend([sf["start_bp"], sf["end_bp"]])
            n_mk += sf["n_markers"]
        s_bp, e_bp = min(all_bp), max(all_bp)
        if in_masked_region(chrom, s_bp, e_bp):
            continue
        gaps = [max(0.05, starts_cm[i + 1] - ends_cm[i]) for i in range(len(part_models) - 1)]
        ch_mod: ChainModel = fit_chain_model([d[cat_idx] for d in part_draws], part_models, gaps)
        p_vec = chain_target_posterior(part_draws, ch_mod, target_states, mode="pseudohaploid")
        obs = np.isfinite(p_vec)
        cf = np.mean([(d >= 0).mean(axis=1) for d in part_draws], axis=0).astype(np.float32)
        direct = obs & (np.where(obs, p_vec, 0.0) >= 0.80)
        p_path = float(ch_mod.part_models[0].pi[target_states[0]])
        for ti in range(len(part_models) - 1):
            p_path *= float(ch_mod.transitions[ti][target_states[ti], target_states[ti + 1]])
        pi_g = float(np.clip(1.0 - (1.0 - p_path) ** 2, 0.005, 0.50))
        mid_cm = 0.5 * (min(starts_cm) + max(ends_cm))
        fl_idx, fl_cm = _nearest_flank(mid_cm, exclude_s_idx=sld_vid_to_sf[part_vids[0]][0]["s_idx"])
        if fl_idx is not None:
            used_flank_idxs.add(fl_idx)
        pid = f"lc:{lc['vid']}"
        metas.append({
            "pattern_id": pid,
            "chrom": chrom,
            "tier": "local_combination",
            "start_bp": s_bp,
            "end_bp": e_bp,
            "start_cm": float(min(starts_cm)),
            "end_cm": float(max(ends_cm)),
            "n_markers": n_mk,
            "pi_global": pi_g,
            "state_idx": 1,
            "flank_sld_idx": fl_idx,
            "flank_cm": fl_cm,
            "in_pool_r": True,
            "in_pool_m": True,
        })
        p_cols.append(p_vec.astype(np.float32))
        o_cols.append(obs)
        cf_cols.append(cf)
        dir_cols.append(direct)
        tc_specs[pid] = {
            "kind": "binary",
            "pi_global": pi_g,
        }
        if pid in ctx["retain_chains"]:
            # Let a study mask marker blocks under this exact fitted chain.
            tc_specs[pid].update(chain=ch_mod, part_draws=part_draws, target_states=target_states)

    # 4. Top <= 20 non-overlapping (>= 2 cM spaced) short_ld windows for Pool M (selected strictly on catalog)
    sld_ranked = sorted(
        [sf for sf in sld_fitted if sf["best_info"] > 0.0],
        key=lambda sf: (-round(sf["best_info"], 8), sf["vid"]),
    )
    chosen_sld: list[dict[str, Any]] = []
    for sf in sld_ranked:
        if any(abs(sf["mid_cm"] - prev["mid_cm"]) < 2.0 for prev in chosen_sld):
            continue
        chosen_sld.append(sf)
        if len(chosen_sld) >= 20:
            break
    for sf in chosen_sld:
        st_j = sf["best_s"]
        p_vec = sf["post"][:, st_j]
        obs = sf["obs"]
        direct = obs & (np.where(obs, p_vec, 0.0) >= 0.80)
        pi_g = float(np.clip(1.0 - (1.0 - sf["model"].pi[st_j + 1]) ** 2, 0.01, 0.80))
        fl_idx, fl_cm = _nearest_flank(sf["mid_cm"], exclude_s_idx=sf["s_idx"])
        if fl_idx is not None:
            used_flank_idxs.add(fl_idx)
        pid = f"sld:{sf['vid']}:s{st_j + 1}"
        metas.append({
            "pattern_id": pid,
            "chrom": chrom,
            "tier": "short_ld",
            "start_bp": sf["start_bp"],
            "end_bp": sf["end_bp"],
            "start_cm": sf["start_cm"],
            "end_cm": sf["end_cm"],
            "n_markers": sf["n_markers"],
            "pi_global": pi_g,
            "state_idx": st_j + 1,
            "flank_sld_idx": fl_idx,
            "flank_cm": fl_cm,
            "in_pool_r": False,
            "in_pool_m": True,
        })
        p_cols.append(p_vec.astype(np.float32))
        o_cols.append(obs)
        cf_cols.append(sf["cf"])
        dir_cols.append(direct)
        tc_specs[pid] = {
            "kind": "two_copy",
            "draws": sf["draws"],
            "model": sf["model"],
            "state_idx": st_j + 1,
        }

    kept_flanks = {k: flank_posts_c[k] for k in sorted(used_flank_idxs) if k in flank_posts_c}
    return {
        "chrom": chrom,
        "pcs20_std": pcs20_std,
        "cov_gw_std": cov_gw_std,
        "st_lbl": st_lbl,
        "metas": metas,
        "p_cols": np.column_stack(p_cols) if p_cols else np.empty((n_all, 0), dtype=np.float32),
        "o_cols": np.column_stack(o_cols) if o_cols else np.empty((n_all, 0), dtype=bool),
        "cf_cols": np.column_stack(cf_cols) if cf_cols else np.empty((n_all, 0), dtype=np.float32),
        "dir_cols": np.column_stack(dir_cols) if dir_cols else np.empty((n_all, 0), dtype=bool),
        "tc_specs": tc_specs,
        "flank_posts": kept_flanks,
    }


def build_evolution_state(
    data: CatalogInputs,
    index: PatternIndex,
    *,
    workers: int = 1,
    retain_chains: frozenset[str] = frozenset(),
) -> EvolutionState:
    """Fit templates on catalog rows and estimate ancestry axes from reference rows."""
    if workers < 1:
        raise ValueError("Expected at least one worker")
    cohort = data.cohort
    members = cohort.members
    n_all = len(members)
    all_rows, cat_idx = cohort.panel_rows, cohort.catalog
    is_cat = cohort.mask(cat_idx)
    is_held_all = cohort.mask(cohort.held_all)
    is_fit_only = cohort.mask(cohort.fit_only)

    mean_ce = np.array([p.mean_ce for p in members], dtype=np.float64)
    horizon_id = np.array([horizon_index(ce) for ce in mean_ce], dtype=np.int8)
    region_id = np.array([p.region(prefer_registry=True) for p in members], dtype=np.int8)
    assay_cat = np.array([p.assay for p in members], dtype=np.int8)
    panel_names = [p.primary_panel for p in members]
    countries = [p.country(prefer_registry=True) for p in members]

    # Panel fixed-effect dummies for PC1..PC20 + owning_panel sensitivity audit (defined strictly on catalog >= 20)
    cat_panel_counts = Counter(panel_names[i] for i in cat_idx.tolist())
    panel_dummy_names = sorted(p for p, cnt in cat_panel_counts.items() if cnt >= 20)
    panel_to_col = {p: j for j, p in enumerate(panel_dummy_names)}
    panel_dummies = np.zeros((n_all, len(panel_dummy_names)), dtype=np.float64)
    for i, p in enumerate(panel_names):
        j = panel_to_col.get(p)
        if j is not None:
            panel_dummies[i, j] = 1.0

    a_dum = np.column_stack([
        (assay_cat == 1).astype(np.float64),
        (assay_cat == 2).astype(np.float64),
        (assay_cat == 3).astype(np.float64),
    ])

    ref_rows = all_rows[cohort.reference]
    loco_suite = fit_loco_pca_suite(data.packed, data.tv, ref_rows, CHROMS, n_components=20)
    context = {
        "packed": data.packed,
        "all_rows": all_rows,
        "loco_suite": loco_suite,
        "assay_cat": assay_cat,
        "cat_idx": cat_idx,
        "positions": data.positions,
        "clusters_by_chrom": index.clusters,
        "sld_by_chrom": index.windows,
        "lc_by_chrom": index.combinations,
        "retain_chains": retain_chains,
    }
    if workers == 1:
        chrom_res = [_load_one_chrom_real(c, context) for c in CHROMS]
    else:
        with ProcessPoolExecutor(
            max_workers=workers, mp_context=multiprocessing.get_context("fork"),
            initializer=_initialize_worker, initargs=(context,),
        ) as pool:
            chrom_res = list(pool.map(_load_one_chrom_real, CHROMS))

    cov10_by_chrom: dict[int, np.ndarray] = {}
    cov20p_by_chrom: dict[int, np.ndarray] = {}
    perm_strata_by_chrom: dict[int, np.ndarray] = {}
    pcs20_sum = np.zeros((n_all, 20), dtype=np.float64)

    patterns: list[PatternMeta] = []
    p_blocks: list[np.ndarray] = []
    o_blocks: list[np.ndarray] = []
    cf_blocks: list[np.ndarray] = []
    dir_blocks: list[np.ndarray] = []
    tc_specs: dict[str, dict[str, Any]] = {}
    flank_posts: dict[tuple[int, int], np.ndarray] = {}

    cur_idx = 0
    for item in chrom_res:
        c = item["chrom"]
        p20 = item["pcs20_std"]
        cg = item["cov_gw_std"]
        pcs20_sum += p20
        cov10_by_chrom[c] = np.column_stack([p20[:, :10], a_dum, cg])
        cov20p_by_chrom[c] = np.column_stack([p20, a_dum, cg, panel_dummies])
        perm_strata_by_chrom[c] = item["st_lbl"]
        for k_fl, arr_fl in item["flank_posts"].items():
            flank_posts[(c, k_fl)] = arr_fl
        for m in item["metas"]:
            patterns.append(PatternMeta(idx=cur_idx, **m))
            cur_idx += 1
        if item["p_cols"].shape[1] > 0:
            p_blocks.append(item["p_cols"])
            o_blocks.append(item["o_cols"])
            cf_blocks.append(item["cf_cols"])
            dir_blocks.append(item["dir_cols"])
        tc_specs.update(item["tc_specs"])

    pcs20_avg = pcs20_sum / float(len(CHROMS))
    cov10_global = np.column_stack([pcs20_avg[:, :10], a_dum])
    cov20p_global = np.column_stack([pcs20_avg, a_dum, panel_dummies])

    p_mat = np.hstack(p_blocks)
    o_mat = np.hstack(o_blocks)
    cf_mat = np.hstack(cf_blocks)
    direct_mat = np.hstack(dir_blocks)
    pat_chroms = np.array([m.chrom for m in patterns], dtype=np.int64)

    return EvolutionState(
        n_all=n_all,
        horizon_id=horizon_id,
        region_id=region_id,
        assay_cat=assay_cat,
        panel_names=panel_names,
        countries=countries,
        mean_ce=mean_ce,
        is_cat=is_cat,
        is_held_all=is_held_all,
        is_fit_only=is_fit_only,
        cov10_by_chrom=cov10_by_chrom,
        cov20p_by_chrom=cov20p_by_chrom,
        cov10_global=cov10_global,
        cov20p_global=cov20p_global,
        perm_strata_by_chrom=perm_strata_by_chrom,
        panel_dummy_names=panel_dummy_names,
        patterns=patterns,
        pat_chroms=pat_chroms,
        p_mat=p_mat,
        o_mat=o_mat,
        cf_mat=cf_mat,
        direct_mat=direct_mat,
        two_copy_specs=tc_specs,
        flank_posts=flank_posts,
    )


def eligible_pattern_cols(
    st: EvolutionState,
    scope: str,
    pool: str,
) -> np.ndarray:
    """Filter strictly on `catalog` to patterns with actual carrier presence (`>= 5` at P>=0.25 and `>= 3` at P>=0.50)."""
    if scope not in ("Global", "WestEurasia") or pool not in ("R", "M"):
        raise ValueError(f"Unknown scope or pattern pool: {scope!r}, {pool!r}")
    cat_mask = st.is_cat if scope == "Global" else (st.is_cat & (st.region_id == 0))
    cat_rows = np.where(cat_mask)[0]
    eligible: list[int] = []
    for m in st.patterns:
        if pool == "R" and not m.in_pool_r:
            continue
        if pool == "M" and not m.in_pool_m:
            continue
        p_c = st.p_mat[cat_rows, m.idx]
        o_c = st.o_mat[cat_rows, m.idx]
        p_obs = np.where(o_c, p_c, 0.0)
        if int((p_obs >= 0.25).sum()) < 5 or int((p_obs >= 0.50).sum()) < 3:
            continue
        # Active with >= 25 observed catalog individuals in at least 2 horizons
        n_h_ok = 0
        for h in range(N_HORIZONS):
            hm = cat_mask & (st.horizon_id == h)
            if int(st.o_mat[hm, m.idx].sum()) >= 25:
                n_h_ok += 1
        if n_h_ok >= 2:
            eligible.append(m.idx)
    return np.array(eligible, dtype=np.int64)


def scope_horizon_rows(
    st: EvolutionState,
    scope: str,
    split: str,  # "cat" | "held_all" | "fit_only"
) -> list[np.ndarray]:
    if scope not in ("Global", "WestEurasia"):
        raise ValueError(f"Unknown geographic scope {scope!r}")
    reg_ok = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
    if split == "cat":
        sp_ok = st.is_cat
    elif split == "held_all":
        sp_ok = st.is_held_all
    elif split == "fit_only":
        sp_ok = st.is_fit_only
    else:
        raise ValueError(f"Unknown split {split!r}")
    return [np.where(reg_ok & sp_ok & (st.horizon_id == h))[0] for h in range(N_HORIZONS)]


def make_chrom_permutations(
    st: EvolutionState,
    rows: np.ndarray,
    seed_token: str,
) -> dict[int, np.ndarray]:
    """Permute individuals within `(LOCO-PC stratum, assay)` cells independently per chromosome."""
    out: dict[int, np.ndarray] = {}
    for c in CHROMS:
        rng = np.random.default_rng(_seed(f"{seed_token}|chr{c}"))
        strata = st.perm_strata_by_chrom[c][rows]
        out[c] = permute_within_strata(rng, strata)
    return out


def build_locus_obs_for_rows(
    st: EvolutionState,
    col_idx: int,
    rows: np.ndarray,
    perm_orders: dict[int, np.ndarray] | None = None,
) -> LocusObservation:
    """Build exact `LocusObservation` (with adjacent cis flank) for one pattern on `rows`."""
    m = st.patterns[col_idx]
    use_rows = rows[perm_orders[m.chrom]] if perm_orders is not None else rows
    fl_post: np.ndarray | None = None
    if m.flank_sld_idx is not None:
        fp_full = st.flank_posts.get((m.chrom, m.flank_sld_idx))
        if fp_full is not None:
            fl_post = fp_full[use_rows].astype(np.float64, copy=False)
    spec = st.two_copy_specs[m.pattern_id]
    if spec["kind"] == "two_copy":
        # Note: if a rare cluster has K=2 (2 haplotypes) or short_ld has multiple states,
        # exact two-copy ratio_mat preserves all states natively!
        obs_draws = spec["draws"][use_rows]
        return locus_obs_from_two_copy(
            obs_draws,
            spec["model"],
            locus_id=m.pattern_id,
            chrom=m.chrom,
            tier=m.tier,
            mode="pseudohaploid",
            flank_post=fl_post,
            flank_cm=m.flank_cm,
        )
    # Binary-like posterior (`local_combination` chain)
    p_sub = st.p_mat[use_rows, col_idx].astype(np.float64, copy=False)
    cf_sub = st.cf_mat[use_rows, col_idx].astype(np.float64, copy=False)
    return locus_obs_from_binary_posterior(
        p_sub,
        m.pi_global,
        locus_id=m.pattern_id,
        chrom=m.chrom,
        tier=m.tier,
        call_frac=cf_sub,
        flank_post=fl_post,
        flank_cm=m.flank_cm,
    )


def build_epochs_for_constellation(
    st: EvolutionState,
    pat_cols: list[int],
    scope: str,
    *,
    rep_split: str = "held_all",   # "held_all" | "fit_only"
    cov_kind: str = "pc10",        # "pc10" | "pc20p"
    perm_token: str | None = None,
) -> list[EpochData]:
    if rep_split not in ("held_all", "fit_only") or cov_kind not in ("pc10", "pc20p"):
        raise ValueError("Expected a held-out replication split and a known covariate set")
    d_rows_h = scope_horizon_rows(st, scope, "cat")
    r_rows_h = scope_horizon_rows(st, scope, rep_split)
    cov_mat = st.cov10_global if cov_kind == "pc10" else st.cov20p_global
    epochs: list[EpochData] = []
    for h in range(N_HORIZONS):
        dr = d_rows_h[h]
        rr = r_rows_h[h]
        pd = make_chrom_permutations(st, dr, f"{perm_token}|h{h}|disc") if perm_token is not None else None
        pr = make_chrom_permutations(st, rr, f"{perm_token}|h{h}|rep") if perm_token is not None else None
        l_d = tuple(build_locus_obs_for_rows(st, c, dr, pd) for c in pat_cols)
        l_r = tuple(build_locus_obs_for_rows(st, c, rr, pr) for c in pat_cols)
        epochs.append(EpochData(
            epoch=h,
            loci_disc=l_d,
            loci_rep=l_r,
            cov_disc=cov_mat[dr],
            cov_rep=cov_mat[rr],
        ))
    return epochs


def direct_carrier_audit(
    st: EvolutionState,
    pat_cols: list[int],
    scope: str,
    active_by_epoch: list[list[int]],
    post_by_epoch: list[np.ndarray | None],
) -> dict[str, Any]:
    """Audit direct multi-marker co-carriage (`>= 2` and `>= 3` chroms) & top aggregate panels/countries."""
    r_rows_h = scope_horizon_rows(st, scope, "held_all")
    per_h: list[dict[str, Any]] = []
    panel_tot: Counter[str] = Counter()
    country_tot: Counter[str] = Counter()
    for h in range(N_HORIZONS):
        rr = r_rows_h[h]
        act = active_by_epoch[h]
        act_cols = [pat_cols[i] for i in act] if act else pat_cols
        dir_sub = st.direct_mat[np.ix_(rr, act_cols)]
        n_dir_per_person = dir_sub.sum(axis=1)
        ge2 = int((n_dir_per_person >= 2).sum())
        ge3 = int((n_dir_per_person >= 3).sum())
        ge4 = int((n_dir_per_person >= 4).sum())
        post = post_by_epoch[h]
        n_post50 = int((post >= 0.50).sum()) if post is not None else 0
        n_post80 = int((post >= 0.80).sum()) if post is not None else 0
        # Record aggregate panel/country distribution among held-out carriers (post >= 0.50 or >= 2 direct)
        car_mask = (post >= 0.50) if (post is not None and n_post50 > 0) else (n_dir_per_person >= 2)
        h_panels = Counter(st.panel_names[int(rr[i])] for i in np.where(car_mask)[0].tolist())
        h_countries = Counter(st.countries[int(rr[i])] for i in np.where(car_mask)[0].tolist())
        panel_tot.update(h_panels)
        country_tot.update(h_countries)
        per_h.append({
            "horizon": HORIZONS[h][0],
            "n_held": len(rr),
            "n_active_loci": len(act),
            "direct_ge2_chroms": ge2,
            "direct_ge3_chroms": ge3,
            "direct_ge4_chroms": ge4,
            "post_ge_050": n_post50,
            "post_ge_080": n_post80,
            "top_panels": h_panels.most_common(4),
            "top_countries": h_countries.most_common(4),
        })
    return {
        "by_horizon": per_h,
        "top_panels_all": panel_tot.most_common(8),
        "top_countries_all": country_tot.most_common(8),
    }
