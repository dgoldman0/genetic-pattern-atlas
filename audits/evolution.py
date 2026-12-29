"""Pre-registered Phase 2 empirical multi-chromosome pattern evolution scan on atlas-catalog.

Implements the four modules specified in `audits/EVOLUTION_DESIGN.md` using the frozen
patched `EvolutionTracker` (`pattern_atlas.models.evolution`, commit `d54ee53`):
- E1: Genome-wide cross-chromosome excess coupling census (`LOCO PC1..PC10` + assay/call_frac)
      vs. `19`-permutation real-genome null (`N1b`), plus `LOCO PC1..PC20 + owning_panel` audit.
- E2: Track A — Beyond-`LOCO PC1..PC10` multi-chromosome pattern evolution across `H0..H4`
      (`Global` and `WestEurasia`, Pool R `C=12` rare-anchored and Pool M `C=16` mixed),
      calibrated against `5` end-to-end genome-wide `N1b` permutations and audited under
      `LOCO PC1..PC20 + owning_panel` and `fit_only` families.
- E3: Track B — Ancestry-inclusive (`use_covariates=False`) composite pattern biographies
      across `H0..H4` with nested cohesion decomposition (`raw` / `PC10` / `PC20+panel`).
- E4: Worked real-data multi-chromosome pattern dossiers with direct multi-marker vs.
      probabilistic partial-observation carrier audits.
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
    DEFAULT_EVIDENCE_CALIBRATOR,
    EpochData,
    EvolutionCall,
    LocusObservation,
    TrackerThresholds,
    _epoch_pair_corr_mats,
    _std_resid_matrix,
    apply_phase1_empirical_gate,
    classify_evolution,
    locus_obs_from_binary_posterior,
    locus_obs_from_two_copy,
    prepare_cross_epoch_cache,
    summarize_epoch,
)
from pattern_atlas.models.recognition import (
    ChainModel,
    TwoCopyModel,
    chain_target_posterior,
    extract_rare_clusters,
    fit_chain_model,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.short_ld import MIN_OBS_WINDOW, single_draws

from audits.biographies import (
    MACRO_REGIONS,
    STORE_MANIFEST_PIN,
    TOOLKIT_PIN,
    _classify_assay,
    _classify_region,
)
from audits.evolution_benchmark import HORIZONS, N_HORIZONS, _horizon_index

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
)

# Masked structural/MHC windows excluded throughout (same coordinates as catalog builder)
MASKED_WINDOWS: dict[int, tuple[float, float]] = {
    6: (25.0e6, 35.0e6),
    8: (7.0e6, 13.0e6),
}


def _seed(token: str) -> int:
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def _in_masked_region(chrom: int, start_bp: float, end_bp: float) -> bool:
    bounds = MASKED_WINDOWS.get(chrom)
    if bounds is None:
        return False
    return not (end_bp < bounds[0] or start_bp > bounds[1])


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
class RealAtlasState:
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
    cov10_by_chrom: dict[int, np.ndarray]        # (N_all, 13) [10 PCs, 3 assay]
    cov20p_by_chrom: dict[int, np.ndarray]       # (N_all, 23 + P_panel) [20 PCs, 3 assay, panel dummies]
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


_STATE: RealAtlasState | None = None
_LOAD_CTX: dict[str, Any] | None = None


def _load_one_chrom_real(chrom: int) -> dict[str, Any]:
    """Load LOCO PC1..PC20 and fit all catalog patterns on one chromosome."""
    ctx = _LOAD_CTX
    assert ctx is not None
    packed = ctx["packed"]
    all_rows = ctx["all_rows"]
    cat_idx = ctx["cat_idx"]
    positions = ctx["positions"]
    store: AtlasStore = ctx["store"]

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
        masked = _in_masked_region(chrom, s_bp, e_bp)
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
        if _in_masked_region(chrom, s_bp, e_bp):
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
        if _in_masked_region(chrom, s_bp, e_bp):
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


def _load_real_state(args: argparse.Namespace) -> RealAtlasState:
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

    print("[0.0s] Loading frozen atlas-catalog, release metadata, and pinned partition...", flush=True)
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
    n_all = len(all_entries)
    n_cat, n_ref = len(cat_entries), len(ref_entries)
    all_rows = np.array([r[0] for r in all_entries], dtype=np.int64)
    pid_to_all = {r[5]: i for i, r in enumerate(all_entries)}

    cat_idx = np.arange(0, n_cat, dtype=np.int64)
    ref_reps = representative_rows(ref_entries)
    fit_reps = representative_rows(fit_entries)
    held_all_idx = np.array([pid_to_all[r[5]] for r in (ref_reps + fit_reps)], dtype=np.int64)
    fit_only_idx = np.array([pid_to_all[r[5]] for r in fit_reps], dtype=np.int64)

    is_cat = np.zeros(n_all, dtype=bool)
    is_cat[cat_idx] = True
    is_held_all = np.zeros(n_all, dtype=bool)
    is_held_all[held_all_idx] = True
    is_fit_only = np.zeros(n_all, dtype=bool)
    is_fit_only[fit_only_idx] = True

    horizon_id = np.empty(n_all, dtype=np.int8)
    region_id = np.empty(n_all, dtype=np.int8)
    assay_cat = np.empty(n_all, dtype=np.int8)
    mean_ce = np.empty(n_all, dtype=np.float64)
    panel_names: list[str] = []
    countries: list[str] = []

    for i, entry in enumerate(all_entries):
        row_idx = entry[0]
        gid = entry[6]
        r_meta = roster[row_idx]
        p_meta = src.panel.people.get(gid, {})
        raw_ce = p_meta.get("mean_ce")
        if raw_ce is None or str(raw_ce).strip() == "":
            raw_ce = r_meta.get("mean_ce", "")
        ce = float(raw_ce)
        mean_ce[i] = ce
        horizon_id[i] = _horizon_index(ce)
        assay = (p_meta.get("assay") or r_meta.get("assay") or "").strip()
        assay_cat[i] = _classify_assay(assay)
        op = (r_meta.get("owning_panel") or "").strip()
        ctry = (p_meta.get("country") or r_meta.get("country") or "Unknown").strip() or "Unknown"
        nets = list(p_meta.get("source_networks", []))
        region_id[i] = _classify_region(nets, op, ctry)
        # Canonical primary panel label (first owning_panel token or first source network)
        primary_panel = op.split(",")[0].strip() if op else (nets[0] if nets else "unassigned")
        panel_names.append(primary_panel)
        countries.append(ctry)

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

    print(f"[{time.time()-t0:.1f}s] Fitting LOCO PC1..PC20 on reference ({n_ref} people)...", flush=True)
    ref_rows = np.array([r[0] for r in ref_entries], dtype=np.int64)
    loco_suite = fit_loco_pca_suite(packed, tv, ref_rows, CHROMS, n_components=20)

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

    print(f"[{time.time()-t0:.1f}s] Fitting all catalog patterns & projecting LOCO PC1..PC20 across 22 autosomes ({args.workers}w)...", flush=True)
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
        chrom_res = [_load_one_chrom_real(c) for c in CHROMS]
    else:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            chrom_res = list(pool.map(_load_one_chrom_real, list(CHROMS)))
    _LOAD_CTX = None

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

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    n_r = sum(m.in_pool_r for m in patterns)
    n_m = len(patterns)
    print(f"[{time.time()-t0:.1f}s] Loaded {n_r} Pool-R + {n_m - n_r} short_ld = {n_m} patterns across 22 autosomes (RSS {rss_mb:.1f} MiB).", flush=True)

    return RealAtlasState(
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


# ---------------------------------------------------------------------------
# Fast exact-mask within-horizon residualization and pairwise Fisher-z engine
# ---------------------------------------------------------------------------

def _eligible_pattern_cols(
    st: RealAtlasState,
    scope: str,
    pool: str,
) -> np.ndarray:
    """Filter strictly on `catalog` to patterns with actual carrier presence (`>= 5` at P>=0.25 and `>= 3` at P>=0.50)."""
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


def _fit_ridge_logistic_irls(
    x: np.ndarray,
    y: np.ndarray,
    ridge_diag: np.ndarray,
    *,
    max_iter: int = 12,
) -> np.ndarray:
    """Exact monotone-convergent damped Newton-IRLS ridge logistic fit for soft `y in [0, 1]`."""
    y_c = np.clip(y, 1e-5, 1.0 - 1e-5)
    p0 = float(np.clip(y_c.mean(), 1e-4, 1.0 - 1e-4))
    beta = np.zeros(x.shape[1], dtype=np.float64)
    beta[0] = math.log(p0 / (1.0 - p0))

    def _nll(b: np.ndarray) -> float:
        eta = x @ b
        # Numerically stable log(1 + exp(eta)) - y * eta
        ll = np.logaddexp(0.0, eta) - y_c * eta
        return float(ll.sum() + 0.5 * float(np.dot(ridge_diag * b, b)))

    cur_loss = _nll(beta)
    for _ in range(max_iter):
        eta = np.clip(x @ beta, -20.0, 20.0)
        mu = 1.0 / (1.0 + np.exp(-eta))
        w = np.clip(mu * (1.0 - mu), 1e-5, 0.25)
        h_mat = (x * w[:, None]).T @ x
        h_mat[np.diag_indices_from(h_mat)] += ridge_diag
        grad = x.T @ (y_c - mu) - ridge_diag * beta
        step = np.linalg.solve(h_mat, grad)
        # Backtracking line search guarantees monotone decrease of the strictly convex objective
        alpha = 1.0
        accepted = False
        for _ in range(10):
            cand = beta + alpha * step
            cand_loss = _nll(cand)
            if cand_loss <= cur_loss + 1e-9:
                beta = cand
                cur_loss = cand_loss
                accepted = True
                break
            alpha *= 0.5
        if not accepted or float(np.max(np.abs(alpha * step))) < 1e-4:
            break
    return beta


def _compute_horizon_residuals(
    st: RealAtlasState,
    disc_rows: np.ndarray,
    rep_rows: np.ndarray,
    pat_cols: np.ndarray,
    *,
    mode: str,   # "pc10" | "pc20p" | "raw"
    perm_orders_disc: dict[int, np.ndarray] | None = None,
    perm_orders_rep: dict[int, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Fit nonlinear logistic (or raw) baseline strictly on `disc_rows`, returning `(std_d, obs_d, std_r, obs_r)`.

    Patterns lacking actual carriers in this horizon (`< 5` catalog individuals at P>=0.25 or
    `< 3` at P>=0.50) are left at `0.0` so non-carrier depth shrinkage never enters correlations.
    """
    n_d = len(disc_rows)
    n_r = len(rep_rows)
    m_len = len(pat_cols)
    res_d = np.zeros((n_d, m_len), dtype=np.float64)
    obs_d = np.zeros((n_d, m_len), dtype=bool)
    res_r = np.zeros((n_r, m_len), dtype=np.float64)
    obs_r = np.zeros((n_r, m_len), dtype=bool)

    by_chr: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for local_j, col_idx in enumerate(pat_cols.tolist()):
        by_chr[int(st.pat_chroms[col_idx])].append((local_j, col_idx))

    ones_d = np.ones((n_d, 1), dtype=np.float64)
    ones_r = np.ones((n_r, 1), dtype=np.float64)

    for c, items in by_chr.items():
        d_idx = disc_rows[perm_orders_disc[c]] if perm_orders_disc is not None else disc_rows
        r_idx = rep_rows[perm_orders_rep[c]] if perm_orders_rep is not None else rep_rows
        if mode == "pc10":
            x_base_d = np.hstack([ones_d, st.cov10_by_chrom[c][disc_rows]])
            x_base_r = np.hstack([ones_r, st.cov10_by_chrom[c][rep_rows]])
            ridge_diag = np.ones(x_base_d.shape[1] + 1, dtype=np.float64)
            ridge_diag[0] = 0.0
        elif mode == "pc20p":
            x_base_d = np.hstack([ones_d, st.cov20p_by_chrom[c][disc_rows]])
            x_base_r = np.hstack([ones_r, st.cov20p_by_chrom[c][rep_rows]])
            ridge_diag = np.ones(x_base_d.shape[1] + 1, dtype=np.float64)
            ridge_diag[0] = 0.0
        else:
            x_base_d = None
            x_base_r = None
            ridge_diag = None

        for local_j, col_idx in items:
            od = st.o_mat[d_idx, col_idx]
            or_ = st.o_mat[r_idx, col_idx]
            obs_d[:, local_j] = od
            obs_r[:, local_j] = or_
            if int(od.sum()) < 25:
                continue
            yd = st.p_mat[d_idx, col_idx].astype(np.float64, copy=False)
            yd_o = yd[od]
            # Per-horizon actual-carrier gate strictly on catalog (prevents 0-carrier depth artifacts)
            if int((yd_o >= 0.25).sum()) < 5 or int((yd_o >= 0.50).sum()) < 3:
                continue
            yr = st.p_mat[r_idx, col_idx].astype(np.float64, copy=False)
            if mode == "raw":
                mu = float(yd_o.mean())
                res_d[od, local_j] = yd_o - mu
                if int(or_.sum()) > 0:
                    res_r[or_, local_j] = yr[or_] - mu
            else:
                assert x_base_d is not None and x_base_r is not None and ridge_diag is not None
                cfd = st.cf_mat[d_idx, col_idx].astype(np.float64, copy=False)
                cfr = st.cf_mat[r_idx, col_idx].astype(np.float64, copy=False)
                xd = np.column_stack([x_base_d[od], cfd[od]])
                beta = _fit_ridge_logistic_irls(xd, yd_o, ridge_diag)
                mu_d = 1.0 / (1.0 + np.exp(-np.clip(xd @ beta, -14.0, 14.0)))
                res_d[od, local_j] = yd_o - mu_d
                if int(or_.sum()) > 0:
                    xr = np.column_stack([x_base_r[or_], cfr[or_]])
                    mu_r = 1.0 / (1.0 + np.exp(-np.clip(xr @ beta, -14.0, 14.0)))
                    res_r[or_, local_j] = yr[or_] - mu_r

    return _std_resid_matrix(res_d, obs_d), obs_d, _std_resid_matrix(res_r, obs_r), obs_r


def _scope_horizon_rows(
    st: RealAtlasState,
    scope: str,
    split: str,  # "cat" | "held_all" | "fit_only"
) -> list[np.ndarray]:
    reg_ok = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
    if split == "cat":
        sp_ok = st.is_cat
    elif split == "held_all":
        sp_ok = st.is_held_all
    else:
        sp_ok = st.is_fit_only
    return [np.where(reg_ok & sp_ok & (st.horizon_id == h))[0] for h in range(N_HORIZONS)]


def _make_chrom_permutations(
    st: RealAtlasState,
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


# ---------------------------------------------------------------------------
# Module E1: Genome-wide cross-chromosome excess coupling census vs N1b
# ---------------------------------------------------------------------------

def _pair_corr_for_indices(
    std_r: np.ndarray,
    obs: np.ndarray,
    i_arr: np.ndarray,
    j_arr: np.ndarray,
    min_n: int = 25,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact-mask `(zeta, w, z)` for a selected list of `(i, j)` column pairs."""
    k = len(i_arr)
    zeta_o = np.zeros(k, dtype=np.float64)
    w_o = np.zeros(k, dtype=np.float64)
    z_o = np.zeros(k, dtype=np.float64)
    for idx in range(k):
        ii = int(i_arr[idx])
        jj = int(j_arr[idx])
        valid = obs[:, ii] & obs[:, jj]
        nv = int(valid.sum())
        if nv < min_n:
            continue
        xv = std_r[valid, ii]
        yv = std_r[valid, jj]
        dx = xv - xv.mean()
        dy = yv - yv.mean()
        vx = float(dx @ dx)
        vy = float(dy @ dy)
        if vx < 1e-12 or vy < 1e-12:
            continue
        r = float(np.clip((dx @ dy) / math.sqrt(vx * vy), -0.995, 0.995))
        zt = math.atanh(r)
        ww = float(max(nv - 3, 1))
        zeta_o[idx] = zt
        w_o[idx] = ww
        z_o[idx] = zt * math.sqrt(ww)
    return zeta_o, w_o, z_o


def _e1_horizon_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Evaluate one `(scope, horizon, perm_idx)` slice for Module E1."""
    st = _STATE
    assert st is not None
    scope = task["scope"]
    h = int(task["horizon"])
    perm_idx = int(task["perm_idx"])
    pat_cols = np.asarray(task["pat_cols"], dtype=np.int64)
    chroms = st.pat_chroms[pat_cols]

    d_rows = _scope_horizon_rows(st, scope, "cat")[h]
    r_rows = _scope_horizon_rows(st, scope, "held_all")[h]
    if perm_idx >= 0:
        pd = _make_chrom_permutations(st, d_rows, f"e1|{scope}|h{h}|p{perm_idx}|disc")
        pr = _make_chrom_permutations(st, r_rows, f"e1|{scope}|h{h}|p{perm_idx}|rep")
    else:
        pd, pr = None, None

    std_d, obs_d, std_r, obs_r = _compute_horizon_residuals(
        st, d_rows, r_rows, pat_cols, mode="pc10", perm_orders_disc=pd, perm_orders_rep=pr
    )
    _, _, z_d = _epoch_pair_corr_mats(std_d, obs_d, chroms, min_n=25)
    # Inspect upper triangle only (strictly distinct chromosomes)
    m = len(pat_cols)
    tri_i, tri_j = np.triu_indices(m, k=1)
    z_vals = z_d[tri_i, tri_j]
    abs_z = np.abs(z_vals)
    # Count tail thresholds on discovery
    tail_counts = {
        "disc_ge_40": int((abs_z >= 4.0).sum()),
        "disc_ge_45": int((abs_z >= 4.5).sum()),
        "disc_ge_50": int((abs_z >= 5.0).sum()),
    }
    # Top K=500 discovery pairs (deterministic tie-break by (i, j))
    k_top = min(500, len(abs_z))
    if k_top > 0:
        part_idx = np.argpartition(-abs_z, k_top - 1)[:k_top]
        # Deterministic sort descending by rounded |z| then (i, j)
        order = sorted(
            part_idx.tolist(),
            key=lambda p: (-round(float(abs_z[p]), 6), int(tri_i[p]), int(tri_j[p])),
        )
        sel_i = tri_i[order]
        sel_j = tri_j[order]
        sel_zd = z_vals[order]
        sgn_d = np.sign(sel_zd)
        zt_r, w_r, z_r = _pair_corr_for_indices(std_r, obs_r, sel_i, sel_j, min_n=25)
        powered = w_r > 0.0
        signed_zr = z_r * sgn_d
        signed_ztr = zt_r * sgn_d
        n_pow = int(powered.sum())
        n_same_sign = int((powered & (signed_zr > 0.0)).sum())
        n_rep_ge20 = int((powered & (signed_zr >= 2.0)).sum())
        n_rep_ge25 = int((powered & (signed_zr >= 2.5)).sum())
        n_rep_ge30 = int((powered & (signed_zr >= 3.0)).sum())
        mean_signed_zeta = float(signed_ztr[powered].mean()) if n_pow > 0 else 0.0
    else:
        sel_i = np.empty(0, dtype=np.int64)
        sel_j = np.empty(0, dtype=np.int64)
        sel_zd = np.empty(0, dtype=np.float64)
        sgn_d = np.empty(0, dtype=np.float64)
        signed_zr = np.empty(0, dtype=np.float64)
        n_pow = n_same_sign = n_rep_ge20 = n_rep_ge25 = n_rep_ge30 = 0
        mean_signed_zeta = 0.0

    out: dict[str, Any] = {
        "scope": scope,
        "horizon": h,
        "perm_idx": perm_idx,
        "n_patterns": m,
        "n_disc": len(d_rows),
        "n_rep": len(r_rows),
        "tail_counts": tail_counts,
        "top500_powered": n_pow,
        "top500_same_sign": n_same_sign,
        "top500_rep_ge_20": n_rep_ge20,
        "top500_rep_ge_25": n_rep_ge25,
        "top500_rep_ge_30": n_rep_ge30,
        "top500_mean_signed_zeta_rep": round(mean_signed_zeta, 5),
    }

    # For real data (perm_idx == -1), run PC1..PC20 + owning_panel sensitivity audit on replicated pairs (z_rep >= 2.5)
    if perm_idx == -1 and n_rep_ge25 > 0:
        rep_mask = (w_r > 0.0) & (signed_zr >= 2.5)
        rep_i = sel_i[rep_mask]
        rep_j = sel_j[rep_mask]
        rep_sgn = sgn_d[rep_mask]
        # Only residualize the unique columns involved in replicated pairs under pc20p (fast!)
        uniq_loc = np.unique(np.concatenate([rep_i, rep_j]))
        remap = {int(u): k for k, u in enumerate(uniq_loc.tolist())}
        sub_pat_cols = pat_cols[uniq_loc]
        _, _, std_r20, obs_r20 = _compute_horizon_residuals(
            st, d_rows, r_rows, sub_pat_cols, mode="pc20p"
        )
        ri_sub = np.array([remap[int(x)] for x in rep_i.tolist()], dtype=np.int64)
        rj_sub = np.array([remap[int(x)] for x in rep_j.tolist()], dtype=np.int64)
        zt_20, w_20, z_20 = _pair_corr_for_indices(std_r20, obs_r20, ri_sub, rj_sub, min_n=25)
        sz_20 = z_20 * rep_sgn
        out["pc20_panel_audit"] = {
            "n_tested_pc10_ge25": int(len(rep_i)),
            "n_survive_pc20p_ge20": int(((w_20 > 0) & (sz_20 >= 2.0)).sum()),
            "n_survive_pc20p_ge25": int(((w_20 > 0) & (sz_20 >= 2.5)).sum()),
            "n_survive_pc20p_ge30": int(((w_20 > 0) & (sz_20 >= 3.0)).sum()),
            "mean_signed_zeta_pc10": round(float((zt_r[rep_mask] * rep_sgn).mean()), 5),
            "mean_signed_zeta_pc20p": round(float((zt_20 * rep_sgn)[w_20 > 0].mean()), 5) if (w_20 > 0).any() else 0.0,
        }
    elif perm_idx == -1:
        out["pc20_panel_audit"] = {
            "n_tested_pc10_ge25": 0,
            "n_survive_pc20p_ge20": 0,
            "n_survive_pc20p_ge25": 0,
            "n_survive_pc20p_ge30": 0,
            "mean_signed_zeta_pc10": 0.0,
            "mean_signed_zeta_pc20p": 0.0,
        }
    return out


# ---------------------------------------------------------------------------
# Candidate constellation nomination strictly on `catalog` (Modules E2 & E3)
# ---------------------------------------------------------------------------

def _nominate_constellations_from_catalog(
    pat_cols: np.ndarray,
    pat_chroms: np.ndarray,
    zeta_mats: list[np.ndarray],
    w_mats: list[np.ndarray],
    z_mats: list[np.ndarray],
    *,
    c_target: int,      # 12 for Pool R, 16 for Pool M
    l_seed: int,        # 4 for Pool R, 6 for Pool M
    max_keep: int,      # 48 for Track A, 32 for Track B
) -> list[dict[str, Any]]:
    """Nominate distinct-chromosome candidate constellations strictly from `catalog` matrices."""
    m = len(pat_cols)
    if m < c_target:
        return []

    # Precompute IVW pooled early (0,1), late (2,3,4), and jump z-matrices strictly on catalog
    w_e = w_mats[0] + w_mats[1]
    w_l = w_mats[2] + w_mats[3] + w_mats[4]
    ok_e = w_e > 0.0
    ok_l = w_l > 0.0
    zeta_e = np.where(ok_e, (w_mats[0] * zeta_mats[0] + w_mats[1] * zeta_mats[1]) / np.where(ok_e, w_e, 1.0), 0.0)
    zeta_l = np.where(ok_l, (w_mats[2] * zeta_mats[2] + w_mats[3] * zeta_mats[3] + w_mats[4] * zeta_mats[4]) / np.where(ok_l, w_l, 1.0), 0.0)
    z_e = np.where(ok_e, zeta_e * np.sqrt(np.where(ok_e, w_e, 0.0)), 0.0)
    z_l = np.where(ok_l, zeta_l * np.sqrt(np.where(ok_l, w_l, 0.0)), 0.0)
    ok_both = (w_e >= 60.0) & (w_l >= 60.0)
    se_jmp = np.sqrt(np.where(ok_both, (1.0 / np.where(ok_both, w_e, 1.0)) + (1.0 / np.where(ok_both, w_l, 1.0)), 1.0))
    z_jmp = np.where(ok_both, (zeta_l - zeta_e) / se_jmp, 0.0)
    z_max_all = np.maximum.reduce(z_mats)

    def _expand_to_c(seed_nodes: list[int], pref_mat: np.ndarray) -> list[int]:
        chosen = list(seed_nodes)
        used_c = {int(pat_chroms[i]) for i in chosen}
        while len(chosen) < c_target:
            # Rank unused-chrom nodes by mean coupling to current set across all horizons
            sc = np.maximum(0.0, pref_mat[chosen].mean(axis=0))
            best_j = -1
            for j in np.argsort(-sc, kind="stable").tolist():
                c_j = int(pat_chroms[j])
                if c_j in used_c:
                    continue
                best_j = j
                break
            if best_j < 0:
                break
            chosen.append(best_j)
            used_c.add(int(pat_chroms[best_j]))
        return chosen

    def _greedy_clique(z_mat: np.ndarray, start_node: int, size_l: int) -> tuple[list[int], float]:
        clq = [start_node]
        used_c = {int(pat_chroms[start_node])}
        while len(clq) < size_l:
            mean_z = z_mat[clq].mean(axis=0)
            best_j = -1
            for j in np.argsort(-mean_z, kind="stable").tolist():
                if int(pat_chroms[j]) in used_c:
                    continue
                best_j = j
                break
            if best_j < 0:
                break
            clq.append(best_j)
            used_c.add(int(pat_chroms[best_j]))
        # Mean pairwise z inside clique
        if len(clq) < 2:
            return clq, 0.0
        sub = z_mat[np.ix_(clq, clq)]
        iu = np.triu_indices(len(clq), k=1)
        return clq, float(sub[iu].mean())

    raw_noms: list[tuple[float, str, list[int]]] = []
    per_h_cliques: list[list[tuple[float, list[int]]]] = [[] for _ in range(N_HORIZONS)]

    # Path 1: Per-horizon hubs (H0..H4)
    for t in range(N_HORIZONS):
        deg = np.maximum(0.0, z_mats[t] - 2.2).sum(axis=1)
        order = np.argsort(-deg, kind="stable").tolist()
        used_seeds: set[int] = set()
        found_t = 0
        for u in order[:120]:
            if u in used_seeds or float(deg[u]) < 2.0:
                continue
            clq, sc = _greedy_clique(z_mats[t], u, l_seed)
            if len(clq) < l_seed:
                continue
            used_seeds.update(clq)
            per_h_cliques[t].append((sc, clq))
            expanded = _expand_to_c(clq, z_max_all)
            if len(expanded) == c_target:
                raw_noms.append((sc, f"hub_H{t}", expanded))
                found_t += 1
            if found_t >= 6:
                break

    # Path 2: Cross-epoch Fusion nominations (early disjoint pairs -> strong late jump)
    # Find top early-coupled pairs (a, b) with z_e >= 2.2
    tri_i, tri_j = np.triu_indices(m, k=1)
    ze_tri = z_e[tri_i, tri_j]
    cand_ep = np.where(ze_tri >= 2.2)[0]
    if len(cand_ep) > 0:
        ord_ep = cand_ep[np.argsort(-ze_tri[cand_ep], kind="stable")[:40]]
        early_pairs = [(int(tri_i[k]), int(tri_j[k]), float(ze_tri[k])) for k in ord_ep.tolist()]
        fuse_hits: list[tuple[float, list[int]]] = []
        for idx_a in range(len(early_pairs)):
            a1, a2, za = early_pairs[idx_a]
            ca = {int(pat_chroms[a1]), int(pat_chroms[a2])}
            for idx_b in range(idx_a + 1, len(early_pairs)):
                b1, b2, zb = early_pairs[idx_b]
                if int(pat_chroms[b1]) in ca or int(pat_chroms[b2]) in ca:
                    continue
                cross_e = [float(z_e[x, y]) for x in (a1, a2) for y in (b1, b2)]
                if max(cross_e) > 1.2:
                    continue
                cross_j = [float(z_jmp[x, y]) for x in (a1, a2) for y in (b1, b2)]
                cross_l = [float(z_l[x, y]) for x in (a1, a2) for y in (b1, b2)]
                mean_j = float(np.mean(cross_j))
                mean_l = float(np.mean(cross_l))
                if mean_j >= 1.8 and mean_l >= 2.2:
                    fuse_hits.append((min(za, zb, mean_j), [a1, a2, b1, b2]))
        fuse_hits.sort(key=lambda x: (-round(x[0], 6), tuple(sorted(x[1]))))
        for sc, quad in fuse_hits[:8]:
            expanded = _expand_to_c(quad, np.maximum(z_l, z_e))
            if len(expanded) == c_target:
                raw_noms.append((sc + 0.5, "fusion_cand", expanded))

    # Path 3: Cross-epoch Branching nominations (early core + two late-gaining low-coupled branches)
    deg_e = np.maximum(0.0, z_e - 1.8).sum(axis=1)
    deg_l = np.maximum(0.0, z_l - 1.8).sum(axis=1)
    anc_cands = [i for i in np.argsort(-(deg_e + deg_l), kind="stable").tolist()[:40] if deg_e[i] >= 2.0 and deg_l[i] >= 2.0]
    br_hits: list[tuple[float, list[int]]] = []
    for a in anc_cands[:20]:
        ca = int(pat_chroms[a])
        # Late-gaining partners of `a`
        gain_mask = (pat_chroms != ca) & (z_l[a] >= 2.2) & (z_jmp[a] >= 1.5) & (z_e[a] <= 1.5)
        g_nodes = np.where(gain_mask)[0]
        if len(g_nodes) < 2:
            continue
        g_ord = g_nodes[np.argsort(-z_jmp[a, g_nodes], kind="stable")[:12]].tolist()
        best_pair: tuple[float, int, int] | None = None
        for i1 in range(len(g_ord)):
            p1 = g_ord[i1]
            for i2 in range(i1 + 1, len(g_ord)):
                p2 = g_ord[i2]
                if pat_chroms[p1] == pat_chroms[p2]:
                    continue
                if z_l[p1, p2] <= 0.5:
                    sc = min(float(z_jmp[a, p1]), float(z_jmp[a, p2]), float(z_l[a, p1]), float(z_l[a, p2])) - max(0.0, float(z_l[p1, p2]))
                    if best_pair is None or sc > best_pair[0]:
                        best_pair = (sc, p1, p2)
        if best_pair is not None:
            sc, p1, p2 = best_pair
            # Also include strongest early partner of `a` on unused chrom
            used_c = {ca, int(pat_chroms[p1]), int(pat_chroms[p2])}
            early_p = [j for j in np.argsort(-z_e[a], kind="stable").tolist() if int(pat_chroms[j]) not in used_c]
            base = [a, p1, p2] + (early_p[:1] if early_p else [])
            br_hits.append((sc, base))
    br_hits.sort(key=lambda x: (-round(x[0], 6), tuple(sorted(x[1]))))
    for sc, base in br_hits[:8]:
        expanded = _expand_to_c(base, np.maximum(z_l, z_e))
        if len(expanded) == c_target:
            raw_noms.append((sc + 0.5, "branch_cand", expanded))

    # Path 4: Unanchored turnover chains (H0 -> H1 -> H2 -> H3 -> H4) + disjoint convergence pairs (H0-1 vs H3-4)
    for sc0, clq0 in per_h_cliques[0][:4]:
        chain_nodes = list(clq0)
        used_c = {int(pat_chroms[i]) for i in chain_nodes}
        cur_win = list(clq0)
        for t in range(1, N_HORIZONS):
            # Pull 1-2 highest-coupled unused-chrom nodes in horizon t relative to cur_win
            mz = z_mats[t][cur_win].mean(axis=0)
            added = 0
            for j in np.argsort(-mz, kind="stable").tolist():
                if int(pat_chroms[j]) in used_c:
                    continue
                if len(chain_nodes) < c_target:
                    chain_nodes.append(j)
                    used_c.add(int(pat_chroms[j]))
                    cur_win = cur_win[1:] + [j]
                    added += 1
                if added >= 2 or len(chain_nodes) >= c_target:
                    break
        expanded = _expand_to_c(chain_nodes, z_max_all)
        if len(expanded) == c_target:
            raw_noms.append((sc0, "turnover_chain", expanded))

    # Disjoint early (H0) + late (H3/H4) convergence pairs
    late_clqs = sorted(per_h_cliques[3] + per_h_cliques[4], key=lambda x: -x[0])
    conv_added = 0
    for sc_e, ce in per_h_cliques[0][:4]:
        ch_e = {int(pat_chroms[i]) for i in ce}
        for sc_l, cl in late_clqs[:8]:
            if any(int(pat_chroms[i]) in ch_e for i in cl):
                continue
            combo = list(ce) + list(cl)
            if len(combo) <= c_target:
                expanded = _expand_to_c(combo, z_max_all)
                if len(expanded) == c_target:
                    raw_noms.append((0.5 * (sc_e + sc_l), "disjoint_conv", expanded))
                    conv_added += 1
                    break
        if conv_added >= 4:
            break

    # Deterministic deduplication (locus Jaccard < 0.50) keeping highest catalog score first
    raw_noms.sort(key=lambda x: (-round(x[0], 6), x[1], tuple(sorted(int(pat_cols[i]) for i in x[2]))))
    kept: list[dict[str, Any]] = []
    kept_sets: list[set[int]] = []
    for sc, source_tag, local_nodes in raw_noms:
        glob_cols = sorted(int(pat_cols[i]) for i in local_nodes)
        g_set = set(glob_cols)
        if any((len(g_set & prev) / max(len(g_set | prev), 1)) >= 0.50 for prev in kept_sets):
            continue
        kept_sets.append(g_set)
        kept.append({
            "source": source_tag,
            "catalog_score": round(float(sc), 4),
            "pat_cols": glob_cols,
        })
        if len(kept) >= max_keep:
            break
    return kept


# ---------------------------------------------------------------------------
# Constellation evaluation via exact frozen EvolutionTracker (Modules E2, E3, E4)
# ---------------------------------------------------------------------------

def _build_locus_obs_for_rows(
    st: RealAtlasState,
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


def _build_epochs_for_constellation(
    st: RealAtlasState,
    pat_cols: list[int],
    scope: str,
    *,
    rep_split: str = "held_all",   # "held_all" | "fit_only"
    cov_kind: str = "pc10",        # "pc10" | "pc20p"
    perm_token: str | None = None,
) -> list[EpochData]:
    d_rows_h = _scope_horizon_rows(st, scope, "cat")
    r_rows_h = _scope_horizon_rows(st, scope, rep_split)
    cov_mat = st.cov10_global if cov_kind == "pc10" else st.cov20p_global
    epochs: list[EpochData] = []
    for h in range(N_HORIZONS):
        dr = d_rows_h[h]
        rr = r_rows_h[h]
        pd = _make_chrom_permutations(st, dr, f"{perm_token}|h{h}|disc") if perm_token is not None else None
        pr = _make_chrom_permutations(st, rr, f"{perm_token}|h{h}|rep") if perm_token is not None else None
        l_d = tuple(_build_locus_obs_for_rows(st, c, dr, pd) for c in pat_cols)
        l_r = tuple(_build_locus_obs_for_rows(st, c, rr, pr) for c in pat_cols)
        epochs.append(EpochData(
            epoch=h,
            loci_disc=l_d,
            loci_rep=l_r,
            cov_disc=cov_mat[dr],
            cov_rep=cov_mat[rr],
        ))
    return epochs


def _direct_carrier_audit(
    st: RealAtlasState,
    pat_cols: list[int],
    scope: str,
    active_by_epoch: list[list[int]],
    post_by_epoch: list[np.ndarray | None],
) -> dict[str, Any]:
    """Audit direct multi-marker co-carriage (`>= 2` and `>= 3` chroms) & top aggregate panels/countries."""
    r_rows_h = _scope_horizon_rows(st, scope, "held_all")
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


def _eval_constellation_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Evaluate one nominated real (or permuted) constellation via frozen EvolutionTracker."""
    st = _STATE
    assert st is not None
    track = task["track"]           # "A" | "B" | "N1b"
    scope = task["scope"]
    pool = task["pool"]
    pat_cols: list[int] = task["pat_cols"]
    seed_token: str = task["seed_token"]
    perm_token: str | None = task.get("perm_token")
    use_cov = (track != "B")

    eps_pc10 = _build_epochs_for_constellation(
        st, pat_cols, scope, rep_split="held_all", cov_kind="pc10", perm_token=perm_token
    )
    sums = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=use_cov, hard_binary=False) for ep in eps_pc10]
    ce_cache = prepare_cross_epoch_cache(sums)
    call = classify_evolution(
        eps_pc10,
        FROZEN_THRESHOLDS,
        use_covariates=use_cov,
        seed_token=seed_token,
        precomputed_summaries=sums,
        cross_epoch_cache=ce_cache,
    )
    active_by_epoch = [list(s.modules[0].active_loci) if s.modules else [] for s in sums]
    max_act = max((len(a) for a in active_by_epoch), default=0)
    min_breadth = 4 if pool == "R" else 6
    gated_label, gated_subtype, gated_ev = apply_phase1_empirical_gate(call, min_breadth=min_breadth)

    rec: dict[str, Any] = {
        "track": track,
        "scope": scope,
        "pool": pool,
        "cand_idx": task["cand_idx"],
        "source": task["source"],
        "catalog_score": task["catalog_score"],
        "perm_idx": task.get("perm_idx", -1),
        "pat_cols": pat_cols,
        "pattern_ids": [st.patterns[c].pattern_id for c in pat_cols],
        "chroms": [st.patterns[c].chrom for c in pat_cols],
        "tiers": [st.patterns[c].tier for c in pat_cols],
        "label": gated_label,
        "subtype": gated_subtype,
        "raw_label": call.label,
        "raw_subtype": call.subtype,
        "epoch_k": list(call.epoch_k),
        "epoch_dll_raw": list(call.epoch_dll_raw),
        "epoch_dll_adj": list(call.epoch_dll_adj),
        "sum_dll_adj": round(float(sum(call.epoch_dll_adj)), 3),
        "max_dll_adj": round(float(max(call.epoch_dll_adj)), 3),
        "step_j_state": list(call.step_j_state),
        "step_j_locus": list(call.step_j_locus),
        "endpoint_j_state": call.endpoint_j_state,
        "endpoint_j_locus": call.endpoint_j_locus,
        "endpoint_iso": call.endpoint_iso,
        "perm_p_chain": call.perm_p_chain,
        "flank_llr": call.flank_llr,
        "max_active_loci": max_act,
        "active_by_epoch": active_by_epoch,
        "diagnostics": call.diagnostics,
    }
    if gated_ev is not None:
        ex = gated_ev.existence
        hist = gated_ev.history
        rec["evidence"] = {
            "existence": {
                "baseline_mode": ex.baseline_mode,
                "call": ex.call,
                "epistemic_state": ex.epistemic_state,
                "confidence": ex.confidence,
                "p_present": ex.p_present,
                "temporal_span": ex.temporal_span,
                "active_epochs": list(ex.active_epochs),
                "strong_epochs": list(ex.strong_epochs),
                "max_dll_active": ex.max_dll_active,
                "min_active_dll": ex.min_active_dll,
                "sum_pos_dll_active": ex.sum_pos_dll_active,
                "max_dll_raw": ex.max_dll_raw,
                "max_active_breadth": ex.max_active_breadth,
                "out_of_envelope_high_snr": ex.out_of_envelope_high_snr,
                "per_epoch": [asdict(ep_r) for ep_r in ex.per_epoch],
                "reasons": list(ex.reasons),
                "narrative": ex.narrative,
            },
            "history": {
                "call": hist.call,
                "subtype": hist.subtype,
                "epistemic_state": hist.epistemic_state,
                "evaluable": hist.evaluable,
                "unresolved_reason": hist.unresolved_reason,
                "confidence": hist.confidence,
                "calibrated_posteriors": hist.calibrated_posteriors,
                "plausible_histories": list(hist.plausible_histories),
                "principal_competitor": hist.principal_competitor,
                "competitor_refutation": hist.competitor_refutation,
                "missing_discriminators": list(hist.missing_discriminators),
                "calibration_source": hist.calibration_source,
                "out_of_envelope_high_snr": hist.out_of_envelope_high_snr,
                "narrative": hist.narrative,
                "histories": {
                    hk: {
                        "support": hv.support,
                        "contradiction": hv.contradiction,
                        "observability": hv.observability,
                        "reasons": list(hv.reasons),
                    }
                    for hk, hv in hist.histories.items()
                },
            },
            "observation_envelope": gated_ev.observation_envelope,
            "narrative": gated_ev.narrative,
        }

    # For real Track A/B calls (H1..H5) AND active unresolved trajectories (max_dll >= 10), run:
    # (1) PC1..PC10 vs PC1..PC20 + owning_panel sensitivity decomposition,
    # (2) fit_only strict secondary replication,
    # (3) direct vs partial multi-chromosome carrier dossier (Module E4)
    strong_unresolved = (
        track in ("A", "B")
        and gated_label == "ABSTAIN"
        and max(max(call.epoch_dll_adj), max(call.epoch_dll_raw)) >= 10.0
    )
    if (track in ("A", "B") and gated_label in ("H1", "H2", "H3", "H4", "H5")) or strong_unresolved:
        # Nested PC10 & PC20+panel decomposition on exact same heldout_all families
        if track == "B":
            sums_pc10 = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=True, hard_binary=False) for ep in eps_pc10]
            call_pc10 = classify_evolution(eps_pc10, FROZEN_THRESHOLDS, use_covariates=True, seed_token=f"{seed_token}|pc10", precomputed_summaries=sums_pc10)
            dll_raw_vec = [round(s.total_dll_raw_k1, 4) for s in sums]
            dll_pc10_vec = [round(s.total_dll_adj_k1, 4) for s in sums_pc10]
            pc10_label = call_pc10.label
            pc10_subtype = call_pc10.subtype
        else:
            # Also get raw K=1 gain across all 5 epochs for clean decomposition
            sums_raw = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=False, hard_binary=False) for ep in eps_pc10]
            dll_raw_vec = [round(s.total_dll_raw_k1, 4) for s in sums_raw]
            dll_pc10_vec = list(call.epoch_dll_adj)
            pc10_label = gated_label
            pc10_subtype = gated_subtype

        eps_pc20p = _build_epochs_for_constellation(st, pat_cols, scope, rep_split="held_all", cov_kind="pc20p")
        sums_pc20p = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=True, hard_binary=False) for ep in eps_pc20p]
        call_pc20p = classify_evolution(
            eps_pc20p, FROZEN_THRESHOLDS, use_covariates=True, seed_token=f"{seed_token}|pc20p", precomputed_summaries=sums_pc20p
        )
        dll_pc20p_vec = [round(s.total_dll_adj_k1, 4) for s in sums_pc20p]
        raw_tot = sum(max(0.0, x) for x in dll_raw_vec)
        pc10_tot = sum(max(0.0, x) for x in dll_pc10_vec)
        pc20p_tot = sum(max(0.0, x) for x in dll_pc20p_vec)

        # Strict fit_only replication (never entered reference PCA or MAF)
        eps_fit = _build_epochs_for_constellation(st, pat_cols, scope, rep_split="fit_only", cov_kind="pc10")
        sums_fit = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=use_cov, hard_binary=False) for ep in eps_fit]
        call_fit = classify_evolution(
            eps_fit, FROZEN_THRESHOLDS, use_covariates=use_cov, seed_token=f"{seed_token}|fit", precomputed_summaries=sums_fit
        )

        # Direct carrier & geographic dossier
        post_by_ep = [s.modules[0].post_rep if s.modules else None for s in sums]
        dossier = _direct_carrier_audit(st, pat_cols, scope, active_by_epoch, post_by_ep)
        dossier["constituents"] = [
            {
                "slot": i,
                "pattern_id": st.patterns[c].pattern_id,
                "chrom": st.patterns[c].chrom,
                "tier": st.patterns[c].tier,
                "start_mb": round(st.patterns[c].start_bp / 1e6, 3),
                "end_mb": round(st.patterns[c].end_bp / 1e6, 3),
                "n_markers": st.patterns[c].n_markers,
            }
            for i, c in enumerate(pat_cols)
        ]

        rec["sensitivity_and_decomposition"] = {
            "dll_raw_by_epoch": dll_raw_vec,
            "dll_pc10_by_epoch": dll_pc10_vec,
            "dll_pc20p_by_epoch": dll_pc20p_vec,
            "sum_dll_raw": round(raw_tot, 3),
            "sum_dll_pc10": round(pc10_tot, 3),
            "sum_dll_pc20p": round(pc20p_tot, 3),
            "frac_explained_by_pc10": round(max(0.0, 1.0 - pc10_tot / raw_tot), 4) if raw_tot > 1e-6 else None,
            "frac_explained_by_pc20p": round(max(0.0, 1.0 - pc20p_tot / raw_tot), 4) if raw_tot > 1e-6 else None,
            "pc10_label": pc10_label,
            "pc10_subtype": pc10_subtype,
            "pc20p_label": call_pc20p.label,
            "pc20p_subtype": call_pc20p.subtype,
            "fit_only_label": call_fit.label,
            "fit_only_subtype": call_fit.subtype,
            "fit_only_dll_by_epoch": list(call_fit.epoch_dll_adj),
            "fit_only_sum_dll": round(float(sum(call_fit.epoch_dll_adj)), 3),
        }
        rec["dossier"] = dossier

    return rec


def _nominate_one_cell_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Compute catalog-only within-horizon matrices and nominate candidate constellations for one cell."""
    st = _STATE
    assert st is not None
    scope = task["scope"]
    pool = task["pool"]
    mode = task["mode"]          # "pc10" | "raw"
    perm_idx = int(task["perm_idx"])
    pat_cols = np.asarray(task["pat_cols"], dtype=np.int64)
    chroms = st.pat_chroms[pat_cols]

    d_rows_h = _scope_horizon_rows(st, scope, "cat")
    r_rows_h = _scope_horizon_rows(st, scope, "held_all")
    zeta_mats: list[np.ndarray] = []
    w_mats: list[np.ndarray] = []
    z_mats: list[np.ndarray] = []
    perm_token = f"n1b_e2|{scope}|{pool}|p{perm_idx}" if perm_idx >= 0 else None

    for h in range(N_HORIZONS):
        dr = d_rows_h[h]
        rr = r_rows_h[h]
        pd = _make_chrom_permutations(st, dr, f"{perm_token}|h{h}|disc") if perm_token is not None else None
        # Note: compute discovery residuals ONLY using a tiny 1-row placeholder for rep (zero rep leakage!)
        std_d, obs_d, _, _ = _compute_horizon_residuals(
            st, dr, rr[:1], pat_cols, mode=mode, perm_orders_disc=pd
        )
        zt, ww, zz = _epoch_pair_corr_mats(std_d, obs_d, chroms, min_n=25)
        zeta_mats.append(zt)
        w_mats.append(ww)
        z_mats.append(zz)

    noms = _nominate_constellations_from_catalog(
        pat_cols,
        chroms,
        zeta_mats,
        w_mats,
        z_mats,
        c_target=task["c_target"],
        l_seed=task["l_seed"],
        max_keep=task["max_keep"],
    )
    return {
        "track": task["track"],
        "scope": scope,
        "pool": pool,
        "perm_idx": perm_idx,
        "perm_token": perm_token,
        "n_eligible": len(pat_cols),
        "nominations": noms,
    }


def _parallel(fn, items: list[dict[str, Any]], workers: int) -> list[dict[str, Any]]:
    if workers == 1 or len(items) <= 1:
        return [fn(x) for x in items]
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
        return list(pool.map(fn, items))


def _summarize_track_records(rows: list[dict[str, Any]]) -> dict[str, Any]:
    lab_counts = dict(sorted(Counter(r["label"] for r in rows).items()))
    sub_counts = dict(sorted(Counter(r["subtype"] for r in rows).items()))
    h_rows = [r for r in rows if r["label"] in ("H1", "H2", "H3", "H4", "H5")]
    pc20_surv = [
        r for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("pc20p_label") in ("H1", "H2", "H3", "H4", "H5")
    ]
    pc20_same = [
        r for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("pc20p_label") == r["label"]
    ]
    fit_pos = [
        r for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("fit_only_label") in ("H1", "H2", "H3", "H4", "H5")
    ]
    fit_same = [
        r for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("fit_only_label") == r["label"]
    ]
    frac_pc10 = [
        r["sensitivity_and_decomposition"]["frac_explained_by_pc10"]
        for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("frac_explained_by_pc10") is not None
    ]
    frac_pc20 = [
        r["sensitivity_and_decomposition"]["frac_explained_by_pc20p"]
        for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("frac_explained_by_pc20p") is not None
    ]
    ex_call_counts = dict(sorted(Counter(
        r.get("evidence", {}).get("existence", {}).get("call", "UNRESOLVED") for r in rows
    ).items()))
    ex_state_counts = dict(sorted(Counter(
        r.get("evidence", {}).get("existence", {}).get("epistemic_state", "INSUFFICIENT_EVIDENCE") for r in rows
    ).items()))
    ex_present_strong = sum(
        1 for r in rows
        if r.get("evidence", {}).get("existence", {}).get("call") == "PRESENT"
        and r.get("evidence", {}).get("existence", {}).get("epistemic_state") == "STRONG_EVIDENCE"
    )
    ex_single_epoch_strong = sum(
        1 for r in rows
        if r.get("evidence", {}).get("existence", {}).get("call") == "PRESENT"
        and r.get("evidence", {}).get("existence", {}).get("epistemic_state") == "STRONG_EVIDENCE"
        and r.get("evidence", {}).get("existence", {}).get("temporal_span") == "single_epoch"
    )
    ex_null_strong = sum(
        1 for r in rows
        if r.get("evidence", {}).get("existence", {}).get("call") == "NULL_ANCESTRY"
        and r.get("evidence", {}).get("existence", {}).get("epistemic_state") == "STRONG_EVIDENCE"
    )
    hist_state_counts = dict(sorted(Counter(
        r.get("evidence", {}).get("history", {}).get("epistemic_state", "INSUFFICIENT_EVIDENCE") for r in rows
    ).items()))
    hist_unres_counts = dict(sorted(Counter(
        r.get("evidence", {}).get("history", {}).get("unresolved_reason")
        for r in rows
        if r.get("evidence", {}).get("history", {}).get("unresolved_reason") is not None
    ).items()))
    return {
        "n_nominated": len(rows),
        "n_called_h1_h5": len(h_rows),
        "label_counts": lab_counts,
        "subtype_counts": sub_counts,
        "existence_call_counts": ex_call_counts,
        "existence_state_counts": ex_state_counts,
        "existence_present_strong": ex_present_strong,
        "existence_single_epoch_strong": ex_single_epoch_strong,
        "existence_null_strong": ex_null_strong,
        "history_state_counts": hist_state_counts,
        "history_unresolved_reason_counts": hist_unres_counts,
        "pc20p_surviving_h1_h5": len(pc20_surv),
        "pc20p_same_label": len(pc20_same),
        "fit_only_surviving_h1_h5": len(fit_pos),
        "fit_only_same_label": len(fit_same),
        "median_frac_explained_by_pc10": round(float(np.median(frac_pc10)), 4) if frac_pc10 else None,
        "median_frac_explained_by_pc20p": round(float(np.median(frac_pc20)), 4) if frac_pc20 else None,
    }


def _select_worked_dossiers(rows: list[dict[str, Any]], max_per_label: int = 3, *, track: str = "A") -> list[dict[str, Any]]:
    """Select representative top dossiers per called regime plus top unresolved active biographies."""
    h_rows = [r for r in rows if r["label"] in ("H1", "H2", "H3", "H4", "H5") and "dossier" in r]
    by_lab: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in h_rows:
        by_lab[r["label"]].append(r)
    chosen: list[dict[str, Any]] = []
    for lab in ("H1", "H2", "H3", "H4", "H5"):
        grp = by_lab.get(lab, [])
        if track == "B":
            grp.sort(key=lambda r: (
                -round(float(r["sum_dll_adj"]), 4),
                -round(float(r["sensitivity_and_decomposition"]["sum_dll_pc20p"]), 4),
                tuple(r["pattern_ids"]),
            ))
        else:
            grp.sort(key=lambda r: (
                -round(float(r["sensitivity_and_decomposition"]["sum_dll_pc20p"]), 4),
                -round(float(r["sum_dll_adj"]), 4),
                tuple(r["pattern_ids"]),
            ))
        chosen.extend(grp[:max_per_label])
    # Also include up to 2 top active unresolved (ABSTAIN) biographies showing where discrimination stalls
    unres = [r for r in rows if r["label"] == "ABSTAIN" and "dossier" in r]
    unres.sort(key=lambda r: (
        -round(float(r["sensitivity_and_decomposition"]["sum_dll_raw"]), 4),
        -round(float(r["max_dll_adj"]), 4),
        tuple(r["pattern_ids"]),
    ))
    chosen.extend(unres[:2])
    return chosen


def run_empirical_evolution(args: argparse.Namespace) -> dict[str, Any]:
    global _STATE
    t_start = time.time()
    _STATE = _load_real_state(args)
    st = _STATE
    t_loaded = time.time()

    scopes = ("Global", "WestEurasia")
    elig_cols: dict[tuple[str, str], np.ndarray] = {}
    for sc in scopes:
        for pl in ("R", "M"):
            elig_cols[(sc, pl)] = _eligible_pattern_cols(st, sc, pl)

    if args.pilot:
        # < 30s timing & RAM pilot: 1 horizon E1 BLAS + 1 Track A cell nomination + 8 EvolutionTracker evals
        t_e1 = time.time()
        e1_sample = _e1_horizon_worker({
            "scope": "Global", "horizon": 3, "perm_idx": -1,
            "pat_cols": elig_cols[("Global", "R")].tolist(),
        })
        dt_e1 = time.time() - t_e1

        t_nom = time.time()
        nom_sample = _nominate_one_cell_worker({
            "track": "A", "scope": "WestEurasia", "pool": "R", "mode": "pc10",
            "perm_idx": -1, "pat_cols": elig_cols[("WestEurasia", "R")].tolist(),
            "c_target": 12, "l_seed": 4, "max_keep": 16,
        })
        dt_nom = time.time() - t_nom

        t_ev = time.time()
        ev_tasks = [
            {
                "track": "A", "scope": "WestEurasia", "pool": "R", "cand_idx": i,
                "source": nom["source"], "catalog_score": nom["catalog_score"],
                "pat_cols": nom["pat_cols"], "seed_token": f"pilot|A|WE|R|{i}",
            }
            for i, nom in enumerate(nom_sample["nominations"][:8])
        ]
        ev_res = _parallel(_eval_constellation_worker, ev_tasks, min(args.workers, 8))
        dt_ev = time.time() - t_ev
        rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        out = {
            "mode": "pilot",
            "workers": args.workers,
            "load_sec": round(t_loaded - t_start, 2),
            "eligible_counts": {f"{s}_{p}": int(len(v)) for (s, p), v in elig_cols.items()},
            "e1_h3_global_sec": round(dt_e1, 2),
            "e1_h3_global_sample": e1_sample,
            "nom_we_r_5horizons_sec": round(dt_nom, 2),
            "nom_we_r_count": len(nom_sample["nominations"]),
            "eval_8_constellations_sec": round(dt_ev, 2),
            "eval_labels": dict(sorted(Counter(r["label"] for r in ev_res).items())),
            "peak_rss_mib": round(rss_mb, 1),
        }
        print(json.dumps(out, indent=2), flush=True)
        _STATE = None
        return out

    # --- Full Pre-Registered Phase 2 Run (Modules E1 - E4) ---
    n_e1_perms = args.n_e1_perms
    n_e2_perms = args.n_e2_perms

    # 1. Module E1: Genome-wide cross-chromosome excess coupling census (Pool R, 19 N1b permutations)
    print(f"[{time.time()-t_start:.1f}s] Module E1: Genome-wide Pool-R cross-chrom census + {n_e1_perms} N1b permutations...", flush=True)
    e1_tasks: list[dict[str, Any]] = []
    for sc in scopes:
        p_list = elig_cols[(sc, "R")].tolist()
        for h in range(N_HORIZONS):
            e1_tasks.append({"scope": sc, "horizon": h, "perm_idx": -1, "pat_cols": p_list})
            for p_i in range(n_e1_perms):
                e1_tasks.append({"scope": sc, "horizon": h, "perm_idx": p_i, "pat_cols": p_list})
    e1_raw = _parallel(_e1_horizon_worker, e1_tasks, args.workers)

    module_e1: dict[str, Any] = {}
    for sc in scopes:
        sc_by_h: list[dict[str, Any]] = []
        for h in range(N_HORIZONS):
            obs_r = next(x for x in e1_raw if x["scope"] == sc and x["horizon"] == h and x["perm_idx"] == -1)
            perm_rs = [x for x in e1_raw if x["scope"] == sc and x["horizon"] == h and x["perm_idx"] >= 0]
            p_ge20 = [x["top500_rep_ge_20"] for x in perm_rs]
            p_ge25 = [x["top500_rep_ge_25"] for x in perm_rs]
            p_ge30 = [x["top500_rep_ge_30"] for x in perm_rs]
            p_same = [x["top500_same_sign"] for x in perm_rs]
            p_zeta = [x["top500_mean_signed_zeta_rep"] for x in perm_rs]
            sc_by_h.append({
                "horizon": HORIZONS[h][0],
                "n_patterns": obs_r["n_patterns"],
                "n_disc": obs_r["n_disc"],
                "n_rep": obs_r["n_rep"],
                "observed": {
                    "tail_counts_disc": obs_r["tail_counts"],
                    "top500_powered": obs_r["top500_powered"],
                    "top500_same_sign": obs_r["top500_same_sign"],
                    "top500_rep_ge_20": obs_r["top500_rep_ge_20"],
                    "top500_rep_ge_25": obs_r["top500_rep_ge_25"],
                    "top500_rep_ge_30": obs_r["top500_rep_ge_30"],
                    "top500_mean_signed_zeta_rep": obs_r["top500_mean_signed_zeta_rep"],
                },
                "perm_null_n1b": {
                    "n_perms": len(perm_rs),
                    "same_sign_med_max": [round(float(np.median(p_same)), 1), int(max(p_same))] if p_same else [0, 0],
                    "rep_ge_20_med_max": [round(float(np.median(p_ge20)), 1), int(max(p_ge20))] if p_ge20 else [0, 0],
                    "rep_ge_25_med_max": [round(float(np.median(p_ge25)), 1), int(max(p_ge25))] if p_ge25 else [0, 0],
                    "rep_ge_30_med_max": [round(float(np.median(p_ge30)), 1), int(max(p_ge30))] if p_ge30 else [0, 0],
                    "mean_zeta_med_max": [round(float(np.median(p_zeta)), 5), round(float(max(p_zeta)), 5)] if p_zeta else [0.0, 0.0],
                    "emp_p_rep_ge_20": round((1 + sum(v >= obs_r["top500_rep_ge_20"] for v in p_ge20)) / (len(p_ge20) + 1), 4),
                    "emp_p_rep_ge_25": round((1 + sum(v >= obs_r["top500_rep_ge_25"] for v in p_ge25)) / (len(p_ge25) + 1), 4),
                    "emp_p_rep_ge_30": round((1 + sum(v >= obs_r["top500_rep_ge_30"] for v in p_ge30)) / (len(p_ge30) + 1), 4),
                },
                "pc20_panel_audit": obs_r["pc20_panel_audit"],
            })
        module_e1[sc] = sc_by_h

    # 2. Candidate nomination strictly on `catalog` for Track A (real + N1b perms) and Track B (real)
    print(f"[{time.time()-t_start:.1f}s] Nominating candidate constellations strictly on catalog (Track A, {n_e2_perms} N1b perms, Track B)...", flush=True)
    nom_tasks: list[dict[str, Any]] = []
    for sc in scopes:
        for pl, c_tgt, l_sd in (("R", 12, 4), ("M", 16, 6)):
            p_list = elig_cols[(sc, pl)].tolist()
            # Track A real
            nom_tasks.append({
                "track": "A", "scope": sc, "pool": pl, "mode": "pc10", "perm_idx": -1,
                "pat_cols": p_list, "c_target": c_tgt, "l_seed": l_sd, "max_keep": 48,
            })
            # Track A end-to-end N1b permutations
            for p_i in range(n_e2_perms):
                nom_tasks.append({
                    "track": "N1b", "scope": sc, "pool": pl, "mode": "pc10", "perm_idx": p_i,
                    "pat_cols": p_list, "c_target": c_tgt, "l_seed": l_sd, "max_keep": 48,
                })
            # Track B real (ancestry-inclusive)
            nom_tasks.append({
                "track": "B", "scope": sc, "pool": pl, "mode": "raw", "perm_idx": -1,
                "pat_cols": p_list, "c_target": c_tgt, "l_seed": l_sd, "max_keep": 32,
            })
    nom_results = _parallel(_nominate_one_cell_worker, nom_tasks, args.workers)

    # 3. Evaluate all nominated constellations strictly on heldout_all (+ fit_only & PC20+panel sensitivity)
    eval_tasks: list[dict[str, Any]] = []
    for nr in nom_results:
        for ci, nom in enumerate(nr["nominations"]):
            eval_tasks.append({
                "track": nr["track"],
                "scope": nr["scope"],
                "pool": nr["pool"],
                "perm_idx": nr["perm_idx"],
                "perm_token": nr["perm_token"],
                "cand_idx": ci,
                "source": nom["source"],
                "catalog_score": nom["catalog_score"],
                "pat_cols": nom["pat_cols"],
                "seed_token": f"evo-real-v1|{nr['track']}|{nr['scope']}|{nr['pool']}|p{nr['perm_idx']}|c{ci}",
            })
    print(f"[{time.time()-t_start:.1f}s] Scoring {len(eval_tasks)} nominated constellations via frozen EvolutionTracker ({args.workers}w)...", flush=True)
    eval_rows = _parallel(_eval_constellation_worker, eval_tasks, args.workers)

    # Assemble structured summaries for Modules E2, E3, E4
    module_e2_track_a: dict[str, Any] = {}
    module_e3_track_b: dict[str, Any] = {}
    module_e4_dossiers: dict[str, Any] = {"track_a": {}, "track_b": {}}

    for sc in scopes:
        for pl in ("R", "M"):
            cell = f"{sc}_Pool{pl}"
            rows_a = [r for r in eval_rows if r["track"] == "A" and r["scope"] == sc and r["pool"] == pl]
            rows_n1b = [r for r in eval_rows if r["track"] == "N1b" and r["scope"] == sc and r["pool"] == pl]
            rows_b = [r for r in eval_rows if r["track"] == "B" and r["scope"] == sc and r["pool"] == pl]

            n1b_by_p: list[dict[str, Any]] = []
            for p_i in range(n_e2_perms):
                sub_p = [r for r in rows_n1b if r["perm_idx"] == p_i]
                n1b_by_p.append({
                    "perm_idx": p_i,
                    "n_nominated": len(sub_p),
                    "n_called_h1_h5": sum(r["label"] in ("H1", "H2", "H3", "H4", "H5") for r in sub_p),
                    "label_counts": dict(sorted(Counter(r["label"] for r in sub_p).items())),
                })
            n1b_h_counts = [x["n_called_h1_h5"] for x in n1b_by_p]
            obs_a_h = sum(r["label"] in ("H1", "H2", "H3", "H4", "H5") for r in rows_a)

            # Compact per-constellation ledger preserving full plausible-history evidence across all nominations
            def _compact_row(r: dict[str, Any]) -> dict[str, Any]:
                out_r = {k: v for k, v in r.items() if k != "dossier"}
                return out_r

            def _ledger_entry(r: dict[str, Any]) -> dict[str, Any]:
                ev = r.get("evidence", {})
                ex = ev.get("existence", {})
                hist = ev.get("history", {})
                cr = hist.get("competitor_refutation", {})
                sd = r.get("sensitivity_and_decomposition")
                return {
                    "cand_idx": r["cand_idx"],
                    "source": r["source"],
                    "label": r["label"],
                    "subtype": r["subtype"],
                    "existence_call": ex.get("call"),
                    "existence_state": ex.get("epistemic_state"),
                    "existence_confidence": ex.get("confidence"),
                    "p_present": ex.get("p_present"),
                    "temporal_span": ex.get("temporal_span"),
                    "strong_epochs": ex.get("strong_epochs"),
                    "history_call": hist.get("call"),
                    "history_state": hist.get("epistemic_state"),
                    "history_confidence": hist.get("confidence"),
                    "history_evaluable": hist.get("evaluable"),
                    "unresolved_reason": hist.get("unresolved_reason"),
                    "principal_competitor": hist.get("principal_competitor"),
                    "plausible_histories": hist.get("plausible_histories"),
                    "calibrated_posteriors": hist.get("calibrated_posteriors"),
                    "h3_actively_refuted": cr.get("h3_actively_refuted"),
                    "h2_actively_refuted": cr.get("h2_actively_refuted"),
                    "early_cut_powered": cr.get("early_cut_powered"),
                    "early_cut_carriers": cr.get("early_cut_carriers"),
                    "early_cut_s1_chroms": cr.get("early_cut_s1_chroms"),
                    "early_cut_s2_chroms": cr.get("early_cut_s2_chroms"),
                    "out_of_envelope_high_snr": hist.get("out_of_envelope_high_snr"),
                    "missing_discriminators": hist.get("missing_discriminators"),
                    "epoch_k": r["epoch_k"],
                    "epoch_dll_raw": r["epoch_dll_raw"],
                    "epoch_dll_adj": r["epoch_dll_adj"],
                    "pc20p_label": sd["pc20p_label"] if sd else None,
                    "fit_only_label": sd["fit_only_label"] if sd else None,
                    "narrative": ev.get("narrative"),
                }

            module_e2_track_a[cell] = {
                "summary": _summarize_track_records(rows_a),
                "n1b_end_to_end_null": {
                    "n_perms": n_e2_perms,
                    "called_h1_h5_per_perm": n1b_h_counts,
                    "called_h1_h5_med_max": [round(float(np.median(n1b_h_counts)), 1), int(max(n1b_h_counts))] if n1b_h_counts else [0, 0],
                    "emp_p_called_h1_h5": round((1 + sum(v >= obs_a_h for v in n1b_h_counts)) / (len(n1b_h_counts) + 1), 4),
                    "by_perm": n1b_by_p,
                },
                "called_constellations": [
                    _compact_row(r) for r in rows_a if r["label"] in ("H1", "H2", "H3", "H4", "H5")
                ],
                "plausible_history_ledger": [_ledger_entry(r) for r in rows_a],
            }
            module_e3_track_b[cell] = {
                "summary": _summarize_track_records(rows_b),
                "called_constellations": [
                    _compact_row(r) for r in rows_b if r["label"] in ("H1", "H2", "H3", "H4", "H5")
                ],
                "plausible_history_ledger": [_ledger_entry(r) for r in rows_b],
            }
            module_e4_dossiers["track_a"][cell] = _select_worked_dossiers(rows_a, max_per_label=3, track="A")
            module_e4_dossiers["track_b"][cell] = _select_worked_dossiers(rows_b, max_per_label=3, track="B")

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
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
        "frozen_thresholds": asdict(FROZEN_THRESHOLDS),
        "evidence_calibrator_provenance": (
            DEFAULT_EVIDENCE_CALIBRATOR.provenance if DEFAULT_EVIDENCE_CALIBRATOR is not None else None
        ),
        "roster_horizons": {
            sc: {
                "horizons": [h[0] for h in HORIZONS],
                "n_cat": [len(x) for x in _scope_horizon_rows(st, sc, "cat")],
                "n_held_all": [len(x) for x in _scope_horizon_rows(st, sc, "held_all")],
                "n_fit_only": [len(x) for x in _scope_horizon_rows(st, sc, "fit_only")],
            }
            for sc in scopes
        },
        "eligible_pattern_counts": {f"{s}_Pool{p}": int(len(v)) for (s, p), v in elig_cols.items()},
        "n_panel_dummies_pc20p": len(st.panel_dummy_names),
        "module_e1_cross_chrom_census": module_e1,
        "module_e2_track_a_pc10": module_e2_track_a,
        "module_e3_track_b_ancestry_inclusive": module_e3_track_b,
        "module_e4_worked_dossiers": module_e4_dossiers,
    }
    _STATE = None
    print(f"[{time.time()-t_start:.1f}s] Phase 2 empirical evolution scan complete (peak RSS {rss_mb:.1f} MiB).", flush=True)
    return payload


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Phase 2 real-data multi-chromosome pattern evolution scan on atlas-catalog.")
    ap.add_argument("--store", type=Path, required=True, help="Frozen atlas-catalog store directory")
    ap.add_argument("--panel-dir", type=Path, required=True, help="Verified 45-panel genotype bundle directory")
    ap.add_argument("--release-dir", type=Path, required=True, help="Pinned genetic-networks release directory")
    ap.add_argument("--out", type=Path, default=None, help="Output canonical JSON path")
    ap.add_argument("--workers", type=int, default=8, help="Worker processes (1..16)")
    ap.add_argument("--pilot", action="store_true", help="Run <30s timing/RAM pilot before full execution")
    ap.add_argument("--n-e1-perms", type=int, default=19, help="Permutation replicates for Module E1 N1b null")
    ap.add_argument("--n-e2-perms", type=int, default=5, help="End-to-end genome-wide N1b permutations for Module E2")
    args = ap.parse_args(argv)

    payload = run_empirical_evolution(args)
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(canonical_json(payload) + "\n", encoding="utf-8")
        print(f"Wrote {args.out} ({args.out.stat().st_size} bytes, sha256={file_sha256(args.out)})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
