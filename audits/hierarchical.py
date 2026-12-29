"""Pre-registered self-nesting pattern hierarchy and internal-relationship evolution audit.

Implements the four modules specified in `audits/HIERARCHICAL_DESIGN.md` read-only on
`atlas-catalog` (`91f503e7...`) using `pattern_atlas.models.hierarchy` and the verified
carrier-power-gated `EvolutionTracker` (`51beb05`):
- H1: Bidirectional validation-gated self-nesting DAG (`catalog_train` -> `catalog_valid`)
      across Global & WestEurasia (`Track B` ancestry-inclusive & `Track A` `LOCO PC1..PC10`),
      with untouched `heldout_all` (`3,915`) and `fit_only` (`1,853`) biographies for every
      node, including the 6-chromosome West Eurasian Carpathian shared core.
- H2: Direct test of whether an enclosing persistent pattern is older than its internal
      relationships (`Z_delta_zeta` between validated child subpatterns & internal edges),
      under Tier 1 (full cohort, carrier-power gated), Tier 2 (fixed-geography continuous
      panels + region-composition-matched weights), Tier 3 (`LOCO PC1..PC10`-adjusted), and
      19 stratified horizon-permutation replicates.
- H3: Single-chromosome (`cis`) hierarchical pattern-vs.-relationship ages across all 935
      `local_combination` chains (2-part and 3+-part `A-X-C` edge asymmetry) and proximal
      0.5-5 cM `rare_pair` cluster pairs (raw and `LOCO PC1..PC10`-adjusted, vs. 19
      stratified horizon permutations).
- H4: Complete multi-scale worked dossiers (6-chrom West Eurasian shared core + enclosing
      patterns, cross-chromosome internal transitions across Tiers 1-3, and cis chains).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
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
    load_packed_panel,
    physical_regions,
    read_intervals,
    unpack_dosage,
)
from pattern_atlas.builders.partition import build_catalog_partition
from pattern_atlas.builders.populate import CHROMS, COLLECTION
from pattern_atlas.models.evolution import (
    BaselineFit,
    DEFAULT_EVIDENCE_CALIBRATOR,
    EpochData,
    _epoch_pair_corr_mats,
    _fisher_diff_z,
    _ivw_between_blocks,
    _std_resid_matrix,
    apply_phase1_empirical_gate,
    classify_evolution,
    fit_locus_baseline,
    prepare_cross_epoch_cache,
    summarize_epoch,
)
from pattern_atlas.models.hierarchy import (
    MAX_DEPTH,
    MIN_BRANCH_LOCI,
    MIN_CHILD_COHESION_Z,
    MIN_VALIDATION_GAIN,
    PatternHierarchyDAG,
    build_self_nesting_dag,
    compute_region_matched_weights,
    evaluate_internal_subblock_transition,
    nominate_unbounded_roots,
    pattern_node_id,
    split_catalog_families_two_way,
)
from pattern_atlas.models.recognition import (
    ChainModel,
    chain_log_marginal,
    fit_chain_model,
    fit_short_ld_two_copy,
    two_copy_carrier_posterior,
    two_copy_log_marginal,
)
from pattern_atlas.models.short_ld import single_draws

from audits.biographies import MACRO_REGIONS, STORE_MANIFEST_PIN, TOOLKIT_PIN
from audits.evolution import (
    FROZEN_THRESHOLDS,
    RealAtlasState,
    _build_epochs_for_constellation,
    _build_locus_obs_for_rows,
    _compute_horizon_residuals,
    _direct_carrier_audit,
    _eligible_pattern_cols,
    _fit_ridge_logistic_irls,
    _in_masked_region,
    _load_real_state,
    _scope_horizon_rows,
)
from audits.evolution_benchmark import HORIZONS, N_HORIZONS

# Module-level fork state (read-only across forked workers)
_HSTATE: dict[str, Any] | None = None


def _parallel(fn, items: list[dict[str, Any]], workers: int) -> list[dict[str, Any]]:
    if workers <= 1 or len(items) <= 1:
        return [fn(it) for it in items]
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=min(workers, len(items)), mp_context=ctx) as ex:
        return list(ex.map(fn, items))


def _seed_u64(token: str) -> int:
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def _compute_continuous_geo_mask(
    st: RealAtlasState,
    scope: str,
    *,
    min_cat_per_period: int = 10,
    min_held_per_period: int = 5,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Identify geographically continuous strata with coverage in BOTH H0-H1 and H2-H4.

    In `Global`, filters by `owning_panel` (excluding late-only panels such as `swahili_coast`,
    `nubia_kulubnarti`, and `oceania_isea`) and balances by `macro_region`. In `WestEurasia`
    (where panel names encode eras like `europe_paleo_meso` vs. `medieval_nw_europe`), filters
    and balances by `country` so European/Anatolian regions sampled in both early and late
    horizons are preserved on a strictly fixed geographic footprint.
    """
    scope_m = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
    early_m = st.horizon_id <= 1
    late_m = st.horizon_id >= 2
    labels = st.panel_names if scope == "Global" else st.countries
    cat_e = Counter(labels[i] for i in np.where(scope_m & st.is_cat & early_m)[0])
    cat_l = Counter(labels[i] for i in np.where(scope_m & st.is_cat & late_m)[0])
    hel_e = Counter(labels[i] for i in np.where(scope_m & st.is_held_all & early_m)[0])
    hel_l = Counter(labels[i] for i in np.where(scope_m & st.is_held_all & late_m)[0])
    kept = sorted(
        g for g in (set(cat_e) & set(cat_l) & set(hel_e) & set(hel_l))
        if g != "Unknown"
        and cat_e[g] >= min_cat_per_period
        and cat_l[g] >= min_cat_per_period
        and hel_e[g] >= min_held_per_period
        and hel_l[g] >= min_held_per_period
    )
    kept_set = set(kept)
    row_mask = np.array([g in kept_set for g in labels], dtype=bool)
    if scope == "Global":
        group_id = st.region_id.astype(np.int64)
    else:
        g_to_i = {g: idx for idx, g in enumerate(kept)}
        group_id = np.array([g_to_i.get(g, -1) for g in labels], dtype=np.int64)
    return row_mask, group_id, kept


def _permute_horizons_within_strata(
    horizon_id: np.ndarray,
    strata: np.ndarray,
    rows: np.ndarray,
    token: str,
) -> np.ndarray:
    """Permute horizon labels (H0..H4) strictly within `(region, PC-stratum, assay)` cells on `rows`."""
    rng = np.random.default_rng(_seed_u64(token))
    out = horizon_id[rows].copy()
    st_sub = strata[rows]
    groups: dict[int, list[int]] = defaultdict(list)
    for pos, sv in enumerate(st_sub.tolist()):
        groups[sv].append(pos)
    for sv in sorted(groups):
        idxs = groups[sv]
        if len(idxs) > 1:
            arr = np.array(idxs, dtype=np.int64)
            out[arr] = out[arr[rng.permutation(len(arr))]]
    return out


# ---------------------------------------------------------------------------
# Module H1 worker: build self-nesting DAG for one (scope, pool, mode) cell
# ---------------------------------------------------------------------------

def _build_dag_cell_worker(task: dict[str, Any]) -> dict[str, Any]:
    hs = _HSTATE
    assert hs is not None
    st: RealAtlasState = hs["st"]
    scope: str = task["scope"]
    pool: str = task["pool"]
    mode: str = task["mode"]           # "raw" (Track B) | "pc10" (Track A)
    pat_cols = np.array(task["pat_cols"], dtype=np.int64)
    seed_specs: list[tuple[str, list[str]]] = task["seed_specs"]
    cat_tr_mask: np.ndarray = hs["cat_tr_mask"]
    cat_va_mask: np.ndarray = hs["cat_va_mask"]
    scope_m = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)

    pat_chroms = st.pat_chroms[pat_cols]
    pat_ids = [st.patterns[c].pattern_id for c in pat_cols.tolist()]
    pid_to_local = {pid: i for i, pid in enumerate(pat_ids)}

    zeta_tr_h, w_tr_h, z_tr_h = [], [], []
    zeta_va_h, w_va_h, z_va_h = [], [], []
    for h in range(N_HORIZONS):
        tr_rows = np.where(scope_m & cat_tr_mask & (st.horizon_id == h))[0]
        va_rows = np.where(scope_m & cat_va_mask & (st.horizon_id == h))[0]
        # Fit residualization strictly on catalog_train, apply read-only to catalog_valid!
        std_tr, o_tr, std_va, o_va = _compute_horizon_residuals(
            st, tr_rows, va_rows, pat_cols, mode=mode,
        )
        zt_t, w_t, z_t = _epoch_pair_corr_mats(std_tr, o_tr, pat_chroms, min_n=20)
        zt_v, w_v, z_v = _epoch_pair_corr_mats(std_va, o_va, pat_chroms, min_n=20)
        zeta_tr_h.append(zt_t)
        w_tr_h.append(w_t)
        z_tr_h.append(z_t)
        zeta_va_h.append(zt_v)
        w_va_h.append(w_v)
        z_va_h.append(z_v)

    min_root_l = 4 if pool == "R" else 6
    roots = nominate_unbounded_roots(
        pat_cols, pat_chroms, z_tr_h,
        min_root_loci=min_root_l,
        max_root_loci=22,
        min_attach_z=2.0,
        max_per_horizon=3,
        max_pooled=5,
        jaccard_dedup=0.85,
    )

    # Include catalog-nominated Phase 2 reference seeds (strictly by pattern IDs, no heldout look)
    for stag, spids in seed_specs:
        loc_idxs = [pid_to_local[p] for p in spids if p in pid_to_local]
        if len(loc_idxs) >= 4:
            # Ensure distinct chroms
            seen_c: set[int] = set()
            clean_loc: list[int] = []
            for li in loc_idxs:
                c = int(pat_chroms[li])
                if c not in seen_c:
                    seen_c.add(c)
                    clean_loc.append(li)
            if len(clean_loc) >= 4:
                roots.append((stag, sorted(clean_loc)))

    dag: PatternHierarchyDAG = build_self_nesting_dag(
        pat_cols, pat_ids, pat_chroms,
        zeta_tr_h, w_tr_h, zeta_va_h, w_va_h,
        roots,
        min_branch_loci=MIN_BRANCH_LOCI,
        max_depth=MAX_DEPTH,
        min_gain=MIN_VALIDATION_GAIN,
        min_child_z=MIN_CHILD_COHESION_Z,
        promote_shared_cores=True,
        max_shared_cores=32,
        max_shared_cores_per_round=12,
        enable_upward_extension=True,
        max_upward_extensions=24,
        max_upward_per_round=12,
    )

    return {
        "scope": scope,
        "pool": pool,
        "mode": mode,
        "n_roots_nominated": len(roots),
        "nodes": {nid: asdict(n) for nid, n in sorted(dag.nodes.items())},
        "edges": [asdict(e) for e in dag.edges],
        "trace": [asdict(t) for t in dag.trace],
        "upward_trace": [asdict(u) for u in dag.upward_trace],
        "rounds": [asdict(r) for r in dag.rounds],
    }


# ---------------------------------------------------------------------------
# Module H1 + H2 worker: score one DAG node on untouched heldout_all + fit_only
# ---------------------------------------------------------------------------

def _precompute_baselines_worker(task: dict[str, Any]) -> tuple[str, dict[tuple[str, int, str, int, bool], BaselineFit]]:
    """Precompute exact per-locus `BaselineFit` entries once per unique `(scope, col_idx)`.

    Shared read-only across forked `_eval_dag_node_worker` processes to eliminate redundant
    L-BFGS-B background fits across overlapping DAG nodes while remaining bit-for-bit identical.
    """
    hs = _HSTATE
    assert hs is not None
    st: RealAtlasState = hs["st"]
    scope: str = task["scope"]
    cols: list[int] = list(task["cols"])
    d_rows_h = _scope_horizon_rows(st, scope, "cat")
    h_rows_h = _scope_horizon_rows(st, scope, "held_all")
    f_rows_h = _scope_horizon_rows(st, scope, "fit_only")
    cov_mat = st.cov10_global
    cov_dim = int(cov_mat.shape[1])
    out: dict[tuple[str, int, str, int, bool], BaselineFit] = {}
    for h in range(N_HORIZONS):
        dr = d_rows_h[h]
        hr = h_rows_h[h]
        fr = f_rows_h[h]
        cov_d = cov_mat[dr]
        cov_h = cov_mat[hr]
        cov_f = cov_mat[fr]
        for col_idx in cols:
            pid = st.patterns[col_idx].pattern_id
            loc_d = _build_locus_obs_for_rows(st, col_idx, dr)
            out[("cat", h, pid, cov_dim, False)] = fit_locus_baseline(loc_d, cov_d, use_covariates=True)
            out[("cat", h, pid, 0, False)] = fit_locus_baseline(loc_d, cov_d, use_covariates=False)
            loc_h = _build_locus_obs_for_rows(st, col_idx, hr)
            out[("held_all", h, pid, 0, False)] = fit_locus_baseline(loc_h, cov_h, use_covariates=False)
            loc_f = _build_locus_obs_for_rows(st, col_idx, fr)
            out[("fit_only", h, pid, 0, False)] = fit_locus_baseline(loc_f, cov_f, use_covariates=False)
    return scope, out


def _eval_dag_node_worker(task: dict[str, Any]) -> dict[str, Any]:
    hs = _HSTATE
    assert hs is not None
    st: RealAtlasState = hs["st"]
    scope: str = task["scope"]
    pool: str = task["pool"]
    mode: str = task["mode"]          # "raw" | "pc10"
    node: dict[str, Any] = task["node"]
    pat_cols: list[int] = list(node["pat_cols"])
    use_cov = (mode != "raw")
    seed_token = f"hier-v1|{mode}|{scope}|{pool}|{node['node_id']}"
    bcache = hs.get("baseline_cache", {}).get(scope)
    disc_em_cache: dict[Any, Any] = {}
    disc_ce_cache: dict[Any, Any] = {}

    eps = _build_epochs_for_constellation(st, pat_cols, scope, rep_split="held_all", cov_kind="pc10")
    sums = [
        summarize_epoch(
            ep, FROZEN_THRESHOLDS, use_covariates=use_cov, hard_binary=False,
            baseline_cache=bcache, disc_cache_tag="cat", rep_cache_tag="held_all",
            disc_cache=disc_em_cache,
        )
        for ep in eps
    ]
    ce_cache = prepare_cross_epoch_cache(sums, disc_cache=disc_ce_cache)
    call = classify_evolution(
        eps, FROZEN_THRESHOLDS, use_covariates=use_cov, seed_token=seed_token,
        precomputed_summaries=sums, cross_epoch_cache=ce_cache,
    )
    active_by_epoch = [list(s.modules[0].active_loci) if s.modules else [] for s in sums]
    min_breadth = 4 if (pool == "R" or len(pat_cols) < 6) else 6
    gated_label, gated_subtype, gated_ev = apply_phase1_empirical_gate(call, min_breadth=min_breadth)

    # Also score fit_only strict replication and (for Track B) PC10 decomposition on exact same node
    eps_fit = _build_epochs_for_constellation(st, pat_cols, scope, rep_split="fit_only", cov_kind="pc10")
    sums_fit = [
        summarize_epoch(
            ep, FROZEN_THRESHOLDS, use_covariates=use_cov, hard_binary=False,
            baseline_cache=bcache, disc_cache_tag="cat", rep_cache_tag="fit_only",
            disc_cache=disc_em_cache,
        )
        for ep in eps_fit
    ]
    ce_cache_fit = prepare_cross_epoch_cache(sums_fit, disc_cache=disc_ce_cache)
    call_fit = classify_evolution(
        eps_fit, FROZEN_THRESHOLDS, use_covariates=use_cov, seed_token=f"{seed_token}|fit",
        precomputed_summaries=sums_fit, cross_epoch_cache=ce_cache_fit,
    )

    pc10_label = gated_label
    dll_pc10 = list(call.epoch_dll_adj)
    frac_pc10 = None
    if mode == "raw":
        sums_pc10 = [
            summarize_epoch(
                ep, FROZEN_THRESHOLDS, use_covariates=True, hard_binary=False,
                baseline_cache=bcache, disc_cache_tag="cat", rep_cache_tag="held_all",
                disc_cache=disc_em_cache,
            )
            for ep in eps
        ]
        call_pc10 = classify_evolution(
            eps, FROZEN_THRESHOLDS, use_covariates=True, seed_token=f"{seed_token}|pc10",
            precomputed_summaries=sums_pc10,
        )
        pc10_label = call_pc10.label
        dll_pc10 = [round(s.total_dll_adj_k1, 4) for s in sums_pc10]
        raw_tot = sum(max(0.0, x) for x in call.epoch_dll_raw)
        pc10_tot = sum(max(0.0, x) for x in dll_pc10)
        frac_pc10 = round(max(0.0, 1.0 - pc10_tot / raw_tot), 4) if raw_tot > 1e-6 else None

    # Direct carrier dossier for strong or reference/shared_core nodes
    ex = gated_ev.existence if gated_ev is not None else None
    hist = gated_ev.history if gated_ev is not None else None
    dossier = None
    if (
        node["kind"] in ("shared_core", "reference_seed", "upward_extension")
        or (ex is not None and ex.epistemic_state == "STRONG_EVIDENCE")
    ):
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

    return {
        "scope": scope,
        "pool": pool,
        "mode": mode,
        "node_id": node["node_id"],
        "kind": node["kind"],
        "depth": node["depth"],
        "breadth_l": len(pat_cols),
        "chroms": list(node["chroms"]),
        "pattern_ids": list(node["pattern_ids"]),
        "pat_cols": pat_cols,
        "parent_ids": list(node["parent_ids"]),
        "split_axis": node["split_axis"],
        "validation_gain": node["validation_gain"],
        "cohesion_valid_z": node["cohesion_valid_z"],
        "source_tag": node["source_tag"],
        "discovery_round": node.get("discovery_round", 0),
        "label": gated_label,
        "subtype": gated_subtype,
        "epoch_k": list(call.epoch_k),
        "epoch_dll_raw": [round(float(x), 3) for x in call.epoch_dll_raw],
        "epoch_dll_adj": [round(float(x), 3) for x in call.epoch_dll_adj],
        "epoch_dll_pc10": [round(float(x), 3) for x in dll_pc10],
        "sum_dll_adj": round(float(sum(call.epoch_dll_adj)), 3),
        "endpoint_j_locus": call.endpoint_j_locus,
        "endpoint_j_state": call.endpoint_j_state,
        "endpoint_iso": call.endpoint_iso,
        "existence_call": None if ex is None else ex.call,
        "existence_state": None if ex is None else ex.epistemic_state,
        "p_present": None if ex is None else ex.p_present,
        "temporal_span": None if ex is None else ex.temporal_span,
        "active_epochs": [] if ex is None else list(ex.active_epochs),
        "strong_epochs": [] if ex is None else list(ex.strong_epochs),
        "history_call": None if hist is None else hist.call,
        "history_state": None if hist is None else hist.epistemic_state,
        "history_confidence": None if hist is None else hist.confidence,
        "unresolved_reason": None if hist is None else hist.unresolved_reason,
        "principal_competitor": None if hist is None else hist.principal_competitor,
        "calibrated_posteriors": {} if hist is None else dict(hist.calibrated_posteriors),
        "competitor_refutation": {} if hist is None else dict(hist.competitor_refutation),
        "out_of_envelope_high_snr": False if hist is None else hist.out_of_envelope_high_snr,
        "narrative": "" if gated_ev is None else gated_ev.narrative,
        "pc10_label": pc10_label,
        "frac_explained_by_pc10": frac_pc10,
        "fit_only_label": call_fit.label,
        "fit_only_sum_dll": round(float(sum(call_fit.epoch_dll_adj)), 3),
        "dossier": dossier,
    }


# ---------------------------------------------------------------------------
# Module H2 worker: internal relationship evolution inside persistent parent nodes
# ---------------------------------------------------------------------------

def _eval_internal_parent_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Evaluate validated child splits (P_L, P_R) AND all C(L, 2) internal edges under Tiers 1-3 + null."""
    hs = _HSTATE
    assert hs is not None
    st: RealAtlasState = hs["st"]
    scope: str = task["scope"]
    mode: str = task["mode"]
    parent: dict[str, Any] = task["parent"]
    child_splits: list[dict[str, Any]] = task["child_splits"]
    n_perms: int = int(task["n_perms"])
    pat_cols = np.array(parent["pat_cols"], dtype=np.int64)
    col_to_pos = {int(c): i for i, c in enumerate(pat_cols.tolist())}
    l_n = len(pat_cols)

    scope_m = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
    cont_panel_mask: np.ndarray = hs["cont_panel_masks"][scope]
    cont_group_id: np.ndarray = hs["cont_group_ids"][scope]
    cat_rows_h = [np.where(scope_m & st.is_cat & (st.horizon_id == h))[0] for h in range(N_HORIZONS)]
    rep_rows_h = [np.where(scope_m & st.is_held_all & (st.horizon_id == h))[0] for h in range(N_HORIZONS)]
    fit_rows_h = [np.where(scope_m & st.is_fit_only & (st.horizon_id == h))[0] for h in range(N_HORIZONS)]

    # Compute raw (Tier 1 & Tier 2) and PC10-adjusted (Tier 3) standardized residuals per horizon on heldout_all
    std_raw_rep, obs_raw_rep = [], []
    std_pc10_rep, obs_pc10_rep = [], []
    std_raw_fit, obs_raw_fit = [], []
    reg_rep_h, pmask_rep_h = [], []
    # Also retain unsplit heldout_all raw residuals across all rows for exact horizon-permutation null
    all_rep_rows = np.where(scope_m & st.is_held_all)[0]
    all_cat_rows = np.where(scope_m & st.is_cat)[0]
    # Compute global (non-horizon-specific) unstandardized raw & PC10 residuals on heldout_all for clean horizon permutation
    o_rep_all = st.o_mat[all_rep_rows][:, pat_cols]
    r_rep_all_raw = np.zeros((len(all_rep_rows), l_n), dtype=np.float64)
    r_rep_all_pc10 = np.zeros((len(all_rep_rows), l_n), dtype=np.float64)
    ones_ca = np.ones((len(all_cat_rows), 1), dtype=np.float64)
    ones_ra = np.ones((len(all_rep_rows), 1), dtype=np.float64)
    for j, col_idx in enumerate(pat_cols.tolist()):
        ch_j = int(st.pat_chroms[col_idx])
        oc = st.o_mat[all_cat_rows, col_idx]
        or_ = o_rep_all[:, j]
        if int(oc.sum()) < 20 or int(or_.sum()) == 0:
            continue
        yc = st.p_mat[all_cat_rows[oc], col_idx].astype(np.float64)
        yr = st.p_mat[all_rep_rows[or_], col_idx].astype(np.float64)
        r_rep_all_raw[or_, j] = yr - float(yc.mean())
        xc = np.column_stack([ones_ca[oc], st.cov10_by_chrom[ch_j][all_cat_rows[oc]], st.cf_mat[all_cat_rows[oc], col_idx]])
        xr = np.column_stack([ones_ra[or_], st.cov10_by_chrom[ch_j][all_rep_rows[or_]], st.cf_mat[all_rep_rows[or_], col_idx]])
        rdiag = np.full(xc.shape[1], 2.0, dtype=np.float64)
        rdiag[0] = 1e-4
        beta = _fit_ridge_logistic_irls(xc, yc, rdiag)
        pred_r = 1.0 / (1.0 + np.exp(-np.clip(xr @ beta, -14.0, 14.0)))
        r_rep_all_pc10[or_, j] = yr - pred_r

    for h in range(N_HORIZONS):
        _, _, sr_raw, or_raw = _compute_horizon_residuals(st, cat_rows_h[h], rep_rows_h[h], pat_cols, mode="raw")
        _, _, sr_pc, or_pc = _compute_horizon_residuals(st, cat_rows_h[h], rep_rows_h[h], pat_cols, mode="pc10")
        _, _, sf_raw, of_raw = _compute_horizon_residuals(st, cat_rows_h[h], fit_rows_h[h], pat_cols, mode="raw")
        std_raw_rep.append(sr_raw)
        obs_raw_rep.append(or_raw)
        std_pc10_rep.append(sr_pc)
        obs_pc10_rep.append(or_pc)
        std_raw_fit.append(sf_raw)
        obs_raw_fit.append(of_raw)
        reg_rep_h.append(cont_group_id[rep_rows_h[h]])
        pmask_rep_h.append(cont_panel_mask[rep_rows_h[h]])

    # Tier 2: Fixed-geography continuous-strata + composition-matched weights on heldout_all
    w_tier2_rep = compute_region_matched_weights(pmask_rep_h, reg_rep_h)
    # Also compute Tier 2 matched weights on fit_only
    reg_fit_h = [cont_group_id[fit_rows_h[h]] for h in range(N_HORIZONS)]
    pmask_fit_h = [cont_panel_mask[fit_rows_h[h]] for h in range(N_HORIZONS)]
    w_tier2_fit = compute_region_matched_weights(pmask_fit_h, reg_fit_h)

    # Prebuild stratified horizon-permutation residual views on heldout_all (19 replicates)
    strata_rep_all = st.perm_strata_by_chrom[1]  # global LOCO PC + assay stratum
    perm_views_t1: list[tuple[list[np.ndarray], list[np.ndarray]]] = []
    perm_views_t2: list[tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]] = []
    perm_views_t3: list[tuple[list[np.ndarray], list[np.ndarray]]] = []
    for p_i in range(n_perms):
        ph = _permute_horizons_within_strata(
            st.horizon_id, strata_rep_all, all_rep_rows,
            f"hier-h2-perm|{scope}|{parent['node_id']}|p{p_i}",
        )
        sr1, so1, sr3, pr_h, pm_h = [], [], [], [], []
        for h in range(N_HORIZONS):
            mh = (ph == h)
            sub_o = o_rep_all[mh]
            sr1.append(_std_resid_matrix(r_rep_all_raw[mh], sub_o))
            so1.append(sub_o)
            sr3.append(_std_resid_matrix(r_rep_all_pc10[mh], sub_o))
            pr_h.append(cont_group_id[all_rep_rows[mh]])
            pm_h.append(cont_panel_mask[all_rep_rows[mh]])
        perm_views_t1.append((sr1, so1))
        perm_views_t2.append((sr1, so1, compute_region_matched_weights(pm_h, pr_h)))
        perm_views_t3.append((sr3, so1))

    # 1. Evaluate each validated child split (P_L, P_R) across Tiers 1, 2, 3, fit_only, and 19 perms
    split_reports: list[dict[str, Any]] = []
    for sp in child_splits:
        s1 = tuple(col_to_pos[c] for c in sp["left_pat_cols"] if c in col_to_pos)
        s2 = tuple(col_to_pos[c] for c in sp["right_pat_cols"] if c in col_to_pos)
        if not s1 or not s2:
            continue
        t1 = evaluate_internal_subblock_transition(std_raw_rep, obs_raw_rep, s1, s2)
        t2 = evaluate_internal_subblock_transition(std_raw_rep, obs_raw_rep, s1, s2, matched_weights_by_h=w_tier2_rep)
        t3 = evaluate_internal_subblock_transition(std_pc10_rep, obs_pc10_rep, s1, s2)
        t1_fit = evaluate_internal_subblock_transition(std_raw_fit, obs_raw_fit, s1, s2)
        t2_fit = evaluate_internal_subblock_transition(std_raw_fit, obs_raw_fit, s1, s2, matched_weights_by_h=w_tier2_fit)

        # Within-child early & late cohesion check (verify both sub-blocks already existed in H0-H1!)
        w1_e, _ = _ivw_between_blocks(std_raw_rep, obs_raw_rep, (0, 1), s1[:len(s1)//2], s1[len(s1)//2:]) if len(s1) >= 2 else (None, [])
        w2_e, _ = _ivw_between_blocks(std_raw_rep, obs_raw_rep, (0, 1), s2[:len(s2)//2], s2[len(s2)//2:]) if len(s2) >= 2 else (None, [])

        # Empirical permutation p-values for |Z_delta_zeta| under Tier 1 and Tier 2
        p_t1_vals, p_t2_vals, p_t3_vals = [], [], []
        for p_i in range(n_perms):
            r1p = evaluate_internal_subblock_transition(perm_views_t1[p_i][0], perm_views_t1[p_i][1], s1, s2)
            r2p = evaluate_internal_subblock_transition(
                perm_views_t2[p_i][0], perm_views_t2[p_i][1], s1, s2, matched_weights_by_h=perm_views_t2[p_i][2],
            )
            r3p = evaluate_internal_subblock_transition(perm_views_t3[p_i][0], perm_views_t3[p_i][1], s1, s2)
            if r1p["z_diff"] is not None:
                p_t1_vals.append(float(r1p["z_diff"]))
            if r2p["z_diff"] is not None:
                p_t2_vals.append(float(r2p["z_diff"]))
            if r3p["z_diff"] is not None:
                p_t3_vals.append(float(r3p["z_diff"]))

        def _emp_p(obs_z: float | None, null_zs: list[float]) -> float | None:
            if obs_z is None or not null_zs:
                return None
            return round((1 + sum(abs(v) >= abs(obs_z) for v in null_zs)) / (len(null_zs) + 1), 4)

        split_reports.append({
            "parent_id": parent["node_id"],
            "left_id": sp["left_id"],
            "right_id": sp["right_id"],
            "left_chroms": sp["left_chroms"],
            "right_chroms": sp["right_chroms"],
            "split_axis": sp["split_axis"],
            "validation_gain": sp["validation_gain"],
            "left_early_within_z": None if w1_e is None else round(float(w1_e.z), 3),
            "right_early_within_z": None if w2_e is None else round(float(w2_e.z), 3),
            "tier1_full": t1,
            "tier1_perm_p_two_sided": _emp_p(t1["z_diff"], p_t1_vals),
            "tier1_perm_max_abs_z": round(max((abs(v) for v in p_t1_vals), default=0.0), 3),
            "tier2_fixed_geo": t2,
            "tier2_perm_p_two_sided": _emp_p(t2["z_diff"], p_t2_vals),
            "tier2_perm_max_abs_z": round(max((abs(v) for v in p_t2_vals), default=0.0), 3),
            "tier3_pc10": t3,
            "tier3_perm_p_two_sided": _emp_p(t3["z_diff"], p_t3_vals),
            "fit_only_tier1": t1_fit,
            "fit_only_tier2": t2_fit,
        })

    # 2. Pairwise internal edge-age census across all C(L, 2) pairs inside parent
    edge_counts_t1: Counter[str] = Counter()
    edge_counts_t2: Counter[str] = Counter()
    edge_counts_t3: Counter[str] = Counter()
    top_edges: list[dict[str, Any]] = []
    for i in range(l_n):
        for j in range(i + 1, l_n):
            e1 = evaluate_internal_subblock_transition(std_raw_rep, obs_raw_rep, (i,), (j,))
            e2 = evaluate_internal_subblock_transition(std_raw_rep, obs_raw_rep, (i,), (j,), matched_weights_by_h=w_tier2_rep)
            e3 = evaluate_internal_subblock_transition(std_pc10_rep, obs_pc10_rep, (i,), (j,))
            edge_counts_t1[e1["status"]] += 1
            edge_counts_t2[e2["status"]] += 1
            edge_counts_t3[e3["status"]] += 1
            if (
                e2["status"] in ("DE_NOVO_INTERNAL_FUSION", "INTERNAL_INTENSIFICATION", "INTERNAL_DISSOLUTION", "INTERNAL_WEAKENING")
                or e3["status"] in ("DE_NOVO_INTERNAL_FUSION", "INTERNAL_INTENSIFICATION", "INTERNAL_DISSOLUTION")
            ):
                top_edges.append({
                    "chrom_a": int(parent["chroms"][i]),
                    "pid_a": parent["pattern_ids"][i],
                    "chrom_b": int(parent["chroms"][j]),
                    "pid_b": parent["pattern_ids"][j],
                    "tier1_full": e1,
                    "tier2_fixed_geo": e2,
                    "tier3_pc10": e3,
                })

    top_edges.sort(key=lambda x: (-round(abs(x["tier2_fixed_geo"]["z_diff"] or 0.0), 6), x["chrom_a"], x["pid_a"], x["chrom_b"], x["pid_b"]))
    return {
        "scope": scope,
        "mode": mode,
        "parent_id": parent["node_id"],
        "breadth_l": l_n,
        "split_reports": split_reports,
        "edge_census": {
            "n_pairs": l_n * (l_n - 1) // 2,
            "tier1_full": dict(sorted(edge_counts_t1.items())),
            "tier2_fixed_geo": dict(sorted(edge_counts_t2.items())),
            "tier3_pc10": dict(sorted(edge_counts_t3.items())),
            "top_transition_edges": top_edges[:12],
        },
    }


# ---------------------------------------------------------------------------
# Module H3 worker: single-chromosome (cis) pattern-vs-relationship age audit
# ---------------------------------------------------------------------------

def _cis_chrom_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Audit all local_combination chains & proximal 0.5-5 cM rare_pair cis pairs on one chromosome."""
    hs = _HSTATE
    assert hs is not None
    st: RealAtlasState = hs["st"]
    chrom: int = int(task["chrom"])
    n_perms: int = int(task["n_perms"])
    packed = hs["packed"]
    all_rows = hs["all_rows"]
    positions = hs["positions"]
    cat_idx = np.where(st.is_cat)[0]
    sld_entries = hs["sld_by_chrom"][chrom]
    lc_entries = hs["lc_by_chrom"][chrom]

    # Fit all short_ld windows needed by local_combination chains on this chromosome strictly on catalog
    needed_vids = {pv for lc in lc_entries for pv in lc["parts"]}
    sld_vid_to_part: dict[str, dict[str, Any]] = {}
    for entry in sld_entries:
        if not any(v in needed_vids for v in entry["vids"]):
            continue
        cols = entry["cols"]
        s_bp = int(positions[int(cols[0])])
        e_bp = int(positions[int(cols[-1])])
        if _in_masked_region(chrom, s_bp, e_bp):
            continue
        dos = unpack_dosage(packed, all_rows, cols)
        draws = single_draws(dos)
        mod = fit_short_ld_two_copy(draws[cat_idx], entry["seq"], entry["p_ref"])
        post = two_copy_carrier_posterior(draws, mod, mode="pseudohaploid")
        obs = (draws >= 0).any(axis=1)
        cf = (draws >= 0).mean(axis=1).astype(np.float32)
        for rnk, vid in enumerate(entry["vids"]):
            if vid in needed_vids and rnk < post.shape[1]:
                sld_vid_to_part[vid] = {
                    "vid": vid,
                    "start_cm": float(entry["start_cm"]),
                    "end_cm": float(entry["end_cm"]),
                    "start_bp": s_bp,
                    "end_bp": e_bp,
                    "n_markers": int(len(cols)),
                    "model": mod,
                    "draws": draws,
                    "target_state": rnk + 1,
                    "p": post[:, rnk].astype(np.float64),
                    "obs": obs,
                    "cf": cf.astype(np.float64),
                }

    cov10_c = st.cov10_by_chrom[chrom]
    strata_c = st.perm_strata_by_chrom[chrom]

    def _residualize_part(
        p_vec: np.ndarray,
        o_vec: np.ndarray,
        cf_vec: np.ndarray,
        cat_r: np.ndarray,
        eval_r: np.ndarray,
        *,
        adjust_pc10: bool,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Compute raw or catalog-fitted LOCO PC1..PC10 logistic residual for one cis part."""
        o_e = o_vec[eval_r]
        p_e = np.where(o_e, p_vec[eval_r], 0.0)
        o_c = o_vec[cat_r]
        if int(o_c.sum()) < 20:
            return np.zeros(len(eval_r), dtype=np.float64), np.zeros(len(eval_r), dtype=bool)
        if not adjust_pc10:
            mu = float(p_vec[cat_r][o_c].mean())
            return np.where(o_e, p_e - mu, 0.0), o_e
        x_c = np.column_stack([np.ones(len(cat_r), dtype=np.float64), cov10_c[cat_r], cf_vec[cat_r]])
        x_e = np.column_stack([np.ones(len(eval_r), dtype=np.float64), cov10_c[eval_r], cf_vec[eval_r]])
        rdiag = np.full(x_c.shape[1], 2.0, dtype=np.float64)
        rdiag[0] = 1e-4
        beta = _fit_ridge_logistic_irls(x_c[o_c], p_vec[cat_r][o_c], rdiag)
        z_e = np.clip(x_e @ beta, -14.0, 14.0)
        pred_e = 1.0 / (1.0 + np.exp(-z_e))
        return np.where(o_e, p_e - pred_e, 0.0), o_e

    def _eval_cis_pair_by_scope(
        pa: np.ndarray, oa: np.ndarray, cfa: np.ndarray,
        pb: np.ndarray, ob: np.ndarray, cfb: np.ndarray,
        scope: str,
        *,
        pair_token: str,
        adjust_pc10: bool,
        run_perms: bool = True,
    ) -> dict[str, Any]:
        scope_m = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
        cat_all = np.where(scope_m & st.is_cat)[0]
        rep_all = np.where(scope_m & st.is_held_all)[0]
        fit_all = np.where(scope_m & st.is_fit_only)[0]

        # Residualize globally on catalog -> heldout_all & fit_only (keeps early/late comparable & enables clean horizon perm)
        ra_rep, oa_rep = _residualize_part(pa, oa, cfa, cat_all, rep_all, adjust_pc10=adjust_pc10)
        rb_rep, ob_rep = _residualize_part(pb, ob, cfb, cat_all, rep_all, adjust_pc10=adjust_pc10)
        ra_fit, oa_fit = _residualize_part(pa, oa, cfa, cat_all, fit_all, adjust_pc10=adjust_pc10)
        rb_fit, ob_fit = _residualize_part(pb, ob, cfb, cat_all, fit_all, adjust_pc10=adjust_pc10)

        h_rep = st.horizon_id[rep_all]
        h_fit = st.horizon_id[fit_all]

        def _score_h(ra: np.ndarray, oa_: np.ndarray, rb: np.ndarray, ob_: np.ndarray, h_vec: np.ndarray) -> dict[str, Any]:
            stds, obss = [], []
            for h in range(N_HORIZONS):
                mh = (h_vec == h)
                rmat = np.column_stack([ra[mh], rb[mh]])
                omat = np.column_stack([oa_[mh], ob_[mh]])
                stds.append(_std_resid_matrix(rmat, omat))
                obss.append(omat)
            return evaluate_internal_subblock_transition(stds, obss, (0,), (1,))

        res_rep = _score_h(ra_rep, oa_rep, rb_rep, ob_rep, h_rep)
        res_fit = _score_h(ra_fit, oa_fit, rb_fit, ob_fit, h_fit)

        # Stratified horizon permutation null (19 reps) strictly when edge is powered in both periods
        perm_z_diffs: list[float] = []
        if run_perms and res_rep["early_powered"] and res_rep["late_powered"]:
            for p_i in range(n_perms):
                ph = _permute_horizons_within_strata(
                    st.horizon_id, strata_c, rep_all,
                    f"cis-perm|{scope}|{pair_token}|{'pc' if adjust_pc10 else 'raw'}|p{p_i}",
                )
                rp = _score_h(ra_rep, oa_rep, rb_rep, ob_rep, ph)
                if rp["z_diff"] is not None:
                    perm_z_diffs.append(float(rp["z_diff"]))

        return {
            "heldout": res_rep,
            "fit_only": res_fit,
            "perm_z_diffs": perm_z_diffs,
        }

    # 1. All local_combination chains on this chromosome (edges + 3+-part triplet edge asymmetry + chain mean_dll)
    lc_edge_records: list[dict[str, Any]] = []
    triplet_records: list[dict[str, Any]] = []
    for lc in lc_entries:
        p_vids = lc["parts"]
        if len(p_vids) < 2 or not all(v in sld_vid_to_part for v in p_vids):
            continue
        parts = [sld_vid_to_part[v] for v in p_vids]
        # Fit two-copy chain model strictly on catalog to measure per-horizon chain coupling gain mean_dll(t)
        gaps = [max(0.05, parts[i + 1]["start_cm"] - parts[i]["end_cm"]) for i in range(len(parts) - 1)]
        ch_mod: ChainModel = fit_chain_model(
            [p["draws"][cat_idx] for p in parts],
            [p["model"] for p in parts],
            gaps,
        )
        # Compute heldout_all WestEurasia chain dll per horizon (exact two-copy log_marginal - sum indep log_marginals)
        we_rep = np.where((st.region_id == 0) & st.is_held_all)[0]
        lm_joint = chain_log_marginal([p["draws"][we_rep] for p in parts], ch_mod, mode="pseudohaploid")
        lm_indep = sum(
            two_copy_log_marginal(p["draws"][we_rep], p["model"], p["model"], mode="pseudohaploid")
            for p in parts
        )
        dll_vec = lm_joint - lm_indep
        dll_by_h = []
        for h in range(N_HORIZONS):
            mh = (st.horizon_id[we_rep] == h) & np.isfinite(dll_vec)
            dll_by_h.append(round(float(dll_vec[mh].mean()), 5) if int(mh.sum()) >= 10 else None)

        # Evaluate every adjacent edge (i, i+1) inside the chain on WestEurasia and Global (raw + PC10)
        adj_res_we_pc: list[dict[str, Any]] = []
        for ei in range(len(parts) - 1):
            pa, pb = parts[ei], parts[ei + 1]
            dist_cm = round(max(0.0, pb["start_cm"] - pa["end_cm"]), 4)
            tok = f"{lc['vid']}:e{ei}"
            we_raw = _eval_cis_pair_by_scope(pa["p"], pa["obs"], pa["cf"], pb["p"], pb["obs"], pb["cf"], "WestEurasia", pair_token=tok, adjust_pc10=False)
            we_pc = _eval_cis_pair_by_scope(pa["p"], pa["obs"], pa["cf"], pb["p"], pb["obs"], pb["cf"], "WestEurasia", pair_token=tok, adjust_pc10=True)
            gl_raw = _eval_cis_pair_by_scope(pa["p"], pa["obs"], pa["cf"], pb["p"], pb["obs"], pb["cf"], "Global", pair_token=tok, adjust_pc10=False)
            gl_pc = _eval_cis_pair_by_scope(pa["p"], pa["obs"], pa["cf"], pb["p"], pb["obs"], pb["cf"], "Global", pair_token=tok, adjust_pc10=True)
            adj_res_we_pc.append(we_pc["heldout"])
            lc_edge_records.append({
                "chrom": chrom,
                "lc_vid": lc["vid"],
                "n_parts": len(parts),
                "edge_idx": ei,
                "part_a": pa["vid"],
                "part_b": pb["vid"],
                "start_mb": round(pa["start_bp"] / 1e6, 3),
                "end_mb": round(pb["end_bp"] / 1e6, 3),
                "gap_cm": dist_cm,
                "we_chain_mean_dll_by_h": dll_by_h,
                "we_raw": we_raw,
                "we_pc10": we_pc,
                "gl_raw": gl_raw,
                "gl_pc10": gl_pc,
            })

        # Triplet-level edge asymmetry for 3+-part chains (A-X, X-C, and outer A-C)
        if len(parts) >= 3:
            p0, p_last = parts[0], parts[-1]
            outer_we_pc = _eval_cis_pair_by_scope(
                p0["p"], p0["obs"], p0["cf"], p_last["p"], p_last["obs"], p_last["cf"],
                "WestEurasia", pair_token=f"{lc['vid']}:outer", adjust_pc10=True, run_perms=False,
            )
            triplet_records.append({
                "chrom": chrom,
                "lc_vid": lc["vid"],
                "n_parts": len(parts),
                "span_cm": round(p_last["end_cm"] - p0["start_cm"], 4),
                "start_mb": round(p0["start_bp"] / 1e6, 3),
                "end_mb": round(p_last["end_bp"] / 1e6, 3),
                "we_chain_mean_dll_by_h": dll_by_h,
                "adj_statuses_we_pc10": [r["status"] for r in adj_res_we_pc],
                "adj_z_diffs_we_pc10": [r["z_diff"] for r in adj_res_we_pc],
                "outer_we_pc10": outer_we_pc["heldout"],
            })

    # 2. Proximal 0.5-5 cM same-chromosome rare_pair cluster pairs (catalog-coupled z_disc >= 2.5)
    rp_cols = [
        p.idx for p in st.patterns
        if p.chrom == chrom and p.tier == "rare_pair"
    ]
    rp_pair_records: list[dict[str, Any]] = []
    if len(rp_cols) >= 2:
        we_cat = np.where((st.region_id == 0) & st.is_cat)[0]
        gl_cat = np.where(st.is_cat)[0]
        # Pre-check candidate proximal pairs (0.5 <= gap <= 5.0 cM) strictly on catalog
        for i in range(len(rp_cols)):
            ci = rp_cols[i]
            mi = st.patterns[ci]
            mid_i = 0.5 * (mi.start_cm + mi.end_cm)
            for j in range(i + 1, len(rp_cols)):
                cj = rp_cols[j]
                mj = st.patterns[cj]
                mid_j = 0.5 * (mj.start_cm + mj.end_cm)
                dist_cm = abs(mid_j - mid_i)
                if dist_cm < 0.5 or dist_cm > 5.0:
                    continue
                # Quick catalog coupling filter (global or WestEurasia) so we only test genuinely linked cis pairs
                pi_c = st.p_mat[gl_cat, ci].astype(np.float64)
                pj_c = st.p_mat[gl_cat, cj].astype(np.float64)
                om = st.o_mat[gl_cat, ci] & st.o_mat[gl_cat, cj]
                if int(om.sum()) < 50:
                    continue
                x = pi_c[om] - pi_c[om].mean()
                y = pj_c[om] - pj_c[om].mean()
                vx, vy = float(x @ x), float(y @ y)
                if vx < 1e-6 or vy < 1e-6:
                    continue
                r_cat = float(np.clip((x @ y) / math.sqrt(vx * vy), -0.995, 0.995))
                z_cat = math.atanh(r_cat) * math.sqrt(max(int(om.sum()) - 3, 1))
                if z_cat < 3.0:
                    continue
                pa = st.p_mat[:, ci].astype(np.float64)
                oa = st.o_mat[:, ci]
                cfa = st.cf_mat[:, ci].astype(np.float64)
                pb = st.p_mat[:, cj].astype(np.float64)
                ob = st.o_mat[:, cj]
                cfb = st.cf_mat[:, cj].astype(np.float64)
                tok = f"rp:{mi.pattern_id}|{mj.pattern_id}"
                we_pc = _eval_cis_pair_by_scope(pa, oa, cfa, pb, ob, cfb, "WestEurasia", pair_token=tok, adjust_pc10=True)
                gl_pc = _eval_cis_pair_by_scope(pa, oa, cfa, pb, ob, cfb, "Global", pair_token=tok, adjust_pc10=True)
                gl_raw = _eval_cis_pair_by_scope(pa, oa, cfa, pb, ob, cfb, "Global", pair_token=tok, adjust_pc10=False)
                rp_pair_records.append({
                    "chrom": chrom,
                    "pid_a": mi.pattern_id,
                    "pid_b": mj.pattern_id,
                    "dist_cm": round(dist_cm, 4),
                    "cat_z_raw": round(z_cat, 3),
                    "we_pc10": we_pc,
                    "gl_pc10": gl_pc,
                    "gl_raw": gl_raw,
                })

    return {
        "chrom": chrom,
        "lc_edges": lc_edge_records,
        "triplets": triplet_records,
        "rp_pairs": rp_pair_records,
    }


def _summarize_cis_edges(
    records: list[dict[str, Any]],
    key: str,
    n_perms: int,
) -> dict[str, Any]:
    """Summarize cis edge transition counts vs. empirical 19-permutation horizon null."""
    status_cnt: Counter[str] = Counter()
    powered = 0
    obs_emerge = 0       # DE_NOVO_INTERNAL_FUSION + INTERNAL_INTENSIFICATION (z_diff >= +2.5)
    obs_denovo = 0
    obs_dissolve = 0     # INTERNAL_DISSOLUTION + INTERNAL_WEAKENING (z_diff <= -2.5)
    obs_fit_emerge = 0
    obs_fit_dissolve = 0
    perm_emerge = [0] * n_perms
    perm_dissolve = [0] * n_perms
    z_diffs_obs: list[float] = []

    for r in records:
        blk = r[key]
        h = blk["heldout"]
        f = blk["fit_only"]
        st_lbl = h["status"]
        status_cnt[st_lbl] += 1
        if h["early_powered"] and h["late_powered"]:
            powered += 1
            if h["z_diff"] is not None:
                z_diffs_obs.append(float(h["z_diff"]))
            if st_lbl in ("DE_NOVO_INTERNAL_FUSION", "INTERNAL_INTENSIFICATION"):
                obs_emerge += 1
                if st_lbl == "DE_NOVO_INTERNAL_FUSION":
                    obs_denovo += 1
                if f["z_diff"] is not None and f["z_diff"] > 0.0:
                    obs_fit_emerge += 1
            elif st_lbl in ("INTERNAL_DISSOLUTION", "INTERNAL_WEAKENING"):
                obs_dissolve += 1
                if f["z_diff"] is not None and f["z_diff"] < 0.0:
                    obs_fit_dissolve += 1
            pzs = blk.get("perm_z_diffs") or []
            for pi in range(min(n_perms, len(pzs))):
                if pzs[pi] >= 2.5:
                    perm_emerge[pi] += 1
                elif pzs[pi] <= -2.5:
                    perm_dissolve[pi] += 1

    return {
        "n_total": len(records),
        "n_both_powered": powered,
        "status_counts": dict(sorted(status_cnt.items())),
        "obs_strengthen_ge2p5": obs_emerge,
        "obs_denovo_fusion": obs_denovo,
        "obs_strengthen_fit_same_sign": obs_fit_emerge,
        "perm_strengthen_med_max": [round(float(np.median(perm_emerge)), 1), int(max(perm_emerge))] if n_perms else [0, 0],
        "perm_strengthen_p": round((1 + sum(v >= obs_emerge for v in perm_emerge)) / (n_perms + 1), 4) if n_perms else None,
        "obs_dissolve_le_m2p5": obs_dissolve,
        "obs_dissolve_fit_same_sign": obs_fit_dissolve,
        "perm_dissolve_med_max": [round(float(np.median(perm_dissolve)), 1), int(max(perm_dissolve))] if n_perms else [0, 0],
        "perm_dissolve_p": round((1 + sum(v >= obs_dissolve for v in perm_dissolve)) / (n_perms + 1), 4) if n_perms else None,
        "median_z_diff": round(float(np.median(z_diffs_obs)), 3) if z_diffs_obs else None,
    }


def run_hierarchical_audit(args: argparse.Namespace) -> dict[str, Any]:
    global _HSTATE
    t_start = time.time()
    st = _load_real_state(args)
    t_loaded = time.time()

    # Load close_unit family IDs for catalog two-way split + store/panel references for Module H3
    store = AtlasStore.load(args.store, load_profiles=True, load_incidences=False)
    plan, _ = build_catalog_partition(
        release_dir=args.release_dir,
        roster_path=args.panel_dir / "panel.tsv",
        markers_path=args.panel_dir / "markers.snp",
        chroms=CHROMS,
        expected_collection=COLLECTION,
        review_policy="catalog_with_udg_damage",
    )
    packed, _, _ = load_packed_panel(args.panel_dir)
    positions, _ = physical_regions(args.panel_dir / "markers.snp")
    roles = plan["roles"]
    all_entries = roles["catalog"] + roles["reference"] + roles["fit"]
    all_rows = np.array([r[0] for r in all_entries], dtype=np.int64)
    cat_entries = roles["catalog"]
    cat_fams = [str(r[8]) for r in cat_entries]
    cat_tr_rel, cat_va_rel = split_catalog_families_two_way(
        cat_fams,
        st.horizon_id[:len(cat_entries)],
        st.region_id[:len(cat_entries)],
        seed_token="hier-v1",
    )
    cat_tr_mask = np.zeros(st.n_all, dtype=bool)
    cat_va_mask = np.zeros(st.n_all, dtype=bool)
    cat_tr_mask[cat_tr_rel] = True
    cat_va_mask[cat_va_rel] = True
    # Hard invariant: zero overlap between catalog_train, catalog_valid, and heldout_all
    assert not np.any(cat_tr_mask & cat_va_mask)
    assert not np.any(cat_tr_mask & st.is_held_all)
    assert not np.any(cat_va_mask & st.is_held_all)

    # Continuous geographic masks (Tier 2 anti-ascertainment control: panels in Global, countries in WestEurasia)
    cont_panel_masks: dict[str, np.ndarray] = {}
    cont_group_ids: dict[str, np.ndarray] = {}
    cont_panel_lists: dict[str, list[str]] = {}
    for sc in ("Global", "WestEurasia"):
        pm, gid_arr, plist = _compute_continuous_geo_mask(st, sc)
        cont_panel_masks[sc] = pm
        cont_group_ids[sc] = gid_arr
        cont_panel_lists[sc] = plist

    # Prepare short_ld and local_combination definitions per chromosome for Module H3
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
    del store

    # Load catalog-nominated Phase 2 reference seeds from audits/evolution.json (pattern_ids only, no heldout info)
    evo_json_path = Path(args.evo_json) if args.evo_json else (Path(__file__).resolve().parent / "evolution.json")
    phase2_seeds: dict[tuple[str, str], list[tuple[str, list[str]]]] = defaultdict(list)
    if evo_json_path.exists():
        evo_prev = json.loads(evo_json_path.read_text())
        tb_doss = evo_prev.get("module_e4_worked_dossiers", {}).get("track_b", {})
        # WestEurasia Carpathian triad (shares exact 6 constituents) + Global worked seeds
        for cell_k, target_idxs in (
            ("WestEurasia_PoolM", (8, 5, 24)),
            ("WestEurasia_PoolR", (2, 3, 1, 5)),
            ("Global_PoolM", (3, 5, 6, 7, 8)),
            ("Global_PoolR", (8, 10, 11, 7)),
        ):
            sc, pl_tok = cell_k.split("_")
            pl = pl_tok[-1]
            rows_src = list(tb_doss.get(cell_k, [])) + list(
                evo_prev.get("module_e3_track_b_ancestry_inclusive", {}).get(cell_k, {}).get("called_constellations", [])
            )
            seen_i: set[int] = set()
            for r in rows_src:
                ci = int(r["cand_idx"])
                if ci in target_idxs and ci not in seen_i:
                    seen_i.add(ci)
                    phase2_seeds[(sc, pl)].append((f"seed_{cell_k}_{ci}", list(r["pattern_ids"])))
            # Also inject PoolR[2] into WestEurasia_PoolM so WE_M[8], WE_M[5], WE_R[2] share one DAG
            if cell_k == "WestEurasia_PoolR":
                for r in rows_src:
                    if int(r["cand_idx"]) == 2:
                        phase2_seeds[("WestEurasia", "M")].append(("seed_WestEurasia_PoolR_2", list(r["pattern_ids"])))
                        break
            if cell_k == "Global_PoolR":
                for r in rows_src:
                    if int(r["cand_idx"]) == 8:
                        phase2_seeds[("Global", "M")].append(("seed_Global_PoolR_8", list(r["pattern_ids"])))
                        break

    _HSTATE = {
        "st": st,
        "cat_tr_mask": cat_tr_mask,
        "cat_va_mask": cat_va_mask,
        "cont_panel_masks": cont_panel_masks,
        "cont_group_ids": cont_group_ids,
        "packed": packed,
        "all_rows": all_rows,
        "positions": positions,
        "sld_by_chrom": sld_by_chrom,
        "lc_by_chrom": lc_by_chrom,
    }

    # Pilot mode (< 30s after load) for scaling verification across all 8 bidirectional DAGs
    if args.pilot:
        t_p0 = time.time()
        dag_tasks_p = []
        for sc in ("Global", "WestEurasia"):
            for pl in ("R", "M"):
                elig = _eligible_pattern_cols(st, sc, pl).tolist()
                for md in ("raw", "pc10"):
                    dag_tasks_p.append({
                        "scope": sc, "pool": pl, "mode": md,
                        "pat_cols": elig,
                        "seed_specs": phase2_seeds[(sc, pl)] if md == "raw" else [],
                    })
        dag_res_all = _parallel(_build_dag_cell_worker, dag_tasks_p, args.workers)
        t_dag = time.time() - t_p0
        cell_stats = {}
        tot_nodes = 0
        we_m_dag = None
        for dr in dag_res_all:
            ck = f"{dr['scope']}_Pool{dr['pool']}_{'TrackB' if dr['mode'] == 'raw' else 'TrackA'}"
            tot_nodes += len(dr["nodes"])
            if ck == "WestEurasia_PoolM_TrackB":
                we_m_dag = dr
            cell_stats[ck] = {
                "nodes": len(dr["nodes"]),
                "edges": len(dr["edges"]),
                "kinds": dict(sorted(Counter(n["kind"] for n in dr["nodes"].values()).items())),
                "rounds": dr["rounds"],
                "split_decisions": dict(sorted(Counter(t["decision"] for t in dr["trace"]).items())),
                "upward_decisions": dict(sorted(Counter(u["decision"] for u in dr["upward_trace"]).items())),
                "admitted_upward_modes": dict(sorted(Counter(u["mode"] for u in dr["upward_trace"] if u["decision"] == "admitted").items())),
                "admitted_splits_summary": [
                    {
                        "node_id": t["node_id"],
                        "kind": dr["nodes"][t["node_id"]]["kind"],
                        "round": t["round_idx"],
                        "loci": f"{t['n_loci']}->{t['left_n']}+{t['right_n']}",
                        "axis": t["axis_chosen"],
                        "gain": t["gain_valid"],
                    }
                    for t in dr["trace"] if t["decision"] == "split"
                ][:8],
            }
        assert we_m_dag is not None
        sample_nodes = list(we_m_dag["nodes"].values())[:6]
        t_ev0 = time.time()
        _parallel(_eval_dag_node_worker, [
            {"scope": "WestEurasia", "pool": "M", "mode": "raw", "node": n} for n in sample_nodes
        ], args.workers)
        t_ev = time.time() - t_ev0
        rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        we_6_id = pattern_node_id(
            (3, 6, 7, 9, 10, 16),
            (
                "lc:vtx_5603819e31b042f3", "lc:vtx_2c0dc155314df48c", "lc:vtx_583b5dd45732cac6",
                "lc:vtx_2094b73c11f6acd1", "lc:vtx_d60f50348732faba", "lc:vtx_c4f957bb64629ad9",
            ),
        )
        pilot_out = {
            "mode": "hierarchical_pilot",
            "workers": args.workers,
            "load_sec": round(t_loaded - t_start, 2),
            "all_8_dags_sec": round(t_dag, 2),
            "total_nodes_all_8_cells": tot_nodes,
            "eval_6_nodes_sec": round(t_ev, 2),
            "carpathian_6chr_promoted": we_6_id in we_m_dag["nodes"],
            "cells": cell_stats,
            "peak_rss_mib": round(rss_mb, 1),
        }
        print(json.dumps(pilot_out, indent=2), flush=True)
        _HSTATE = None
        return pilot_out

    n_perms = args.n_perms
    scopes = ("Global", "WestEurasia")

    # 1. Module H1: Build self-nesting DAGs strictly on (catalog_train, catalog_valid)
    print(f"[{time.time()-t_start:.1f}s] Module H1: Building validation-gated self-nesting DAGs across scopes & modes...", flush=True)
    dag_tasks = []
    for sc in scopes:
        for pl in ("R", "M"):
            elig = _eligible_pattern_cols(st, sc, pl).tolist()
            for md in ("raw", "pc10"):
                dag_tasks.append({
                    "scope": sc, "pool": pl, "mode": md,
                    "pat_cols": elig,
                    "seed_specs": phase2_seeds[(sc, pl)] if md == "raw" else [],
                })
    dag_results = _parallel(_build_dag_cell_worker, dag_tasks, args.workers)
    dags_by_cell = {(r["scope"], r["pool"], r["mode"]): r for r in dag_results}

    # Precompute unique per-constituent BaselineFit models once across all overlapping DAG nodes
    unique_cols_by_scope: dict[str, set[int]] = defaultdict(set)
    eval_node_tasks = []
    for key, dres in sorted(dags_by_cell.items()):
        sc, pl, md = key
        for nid in sorted(dres["nodes"]):
            node_d = dres["nodes"][nid]
            unique_cols_by_scope[sc].update(int(c) for c in node_d["pat_cols"])
            eval_node_tasks.append({
                "scope": sc, "pool": pl, "mode": md, "node": node_d,
            })

    pre_tasks = []
    for sc in sorted(unique_cols_by_scope):
        sc_cols = sorted(unique_cols_by_scope[sc])
        chunk = max(1, (len(sc_cols) + max(args.workers * 2, 1) - 1) // max(args.workers * 2, 1))
        for i in range(0, len(sc_cols), chunk):
            pre_tasks.append({"scope": sc, "cols": sc_cols[i : i + chunk]})
    n_uniq_scope_cols = sum(len(v) for v in unique_cols_by_scope.values())
    print(f"[{time.time()-t_start:.1f}s] Module H1: Precomputing cached baselines for {n_uniq_scope_cols} unique (scope, locus) pairs ({args.workers}w)...", flush=True)
    pre_res = _parallel(_precompute_baselines_worker, pre_tasks, args.workers)
    baseline_cache_by_scope: dict[str, dict[tuple[str, int, str, int, bool], BaselineFit]] = defaultdict(dict)
    for sc, part in pre_res:
        baseline_cache_by_scope[sc].update(part)
    _HSTATE["baseline_cache"] = dict(baseline_cache_by_scope)

    print(f"[{time.time()-t_start:.1f}s] Module H1: Evaluating {len(eval_node_tasks)} self-nested DAG nodes on untouched heldout_all & fit_only ({args.workers}w)...", flush=True)
    eval_node_rows = _parallel(_eval_dag_node_worker, eval_node_tasks, args.workers)
    _HSTATE.pop("baseline_cache", None)
    eval_by_cell_node: dict[tuple[str, str, str, str], dict[str, Any]] = {
        (r["scope"], r["pool"], r["mode"], r["node_id"]): r for r in eval_node_rows
    }

    # Summarize cross-scale divergence across every DAG edge (parent -> child / shared_core)
    module_h1: dict[str, Any] = {}
    h2_parent_tasks: list[dict[str, Any]] = []
    seen_h2_parents: set[tuple[str, str, str]] = set()
    for (sc, pl, md), dres in sorted(dags_by_cell.items()):
        cell_key = f"{sc}_Pool{pl}_{'TrackB' if md == 'raw' else 'TrackA'}"
        nodes_ev = [eval_by_cell_node[(sc, pl, md, nid)] for nid in sorted(dres["nodes"])]
        by_id = {r["node_id"]: r for r in nodes_ev}

        # Group validated subdivision pairs (parent -> left + right)
        sub_children_by_parent: dict[str, list[dict[str, Any]]] = defaultdict(list)
        edge_div_records: list[dict[str, Any]] = []
        n_span_div = 0
        n_hist_div = 0
        n_both_strong_ex = 0
        for e in dres["edges"]:
            p_rec = by_id[e["parent_id"]]
            c_rec = by_id[e["child_id"]]
            if e["relation"] == "subdivision":
                sub_children_by_parent[e["parent_id"]].append(c_rec)
            both_str = (p_rec["existence_state"] == "STRONG_EVIDENCE" and c_rec["existence_state"] == "STRONG_EVIDENCE")
            span_diff = bool(both_str and p_rec["temporal_span"] != c_rec["temporal_span"])
            hist_diff = bool(
                both_str and (
                    p_rec["history_call"] != c_rec["history_call"]
                    or p_rec["unresolved_reason"] != c_rec["unresolved_reason"]
                )
            )
            if both_str:
                n_both_strong_ex += 1
                if span_diff:
                    n_span_div += 1
                if hist_diff:
                    n_hist_div += 1
            edge_div_records.append({
                "parent_id": e["parent_id"],
                "child_id": e["child_id"],
                "relation": e["relation"],
                "split_axis": e["split_axis"],
                "validation_gain": e["validation_gain"],
                "parent_l": p_rec["breadth_l"],
                "child_l": c_rec["breadth_l"],
                "parent_span": p_rec["temporal_span"],
                "child_span": c_rec["temporal_span"],
                "parent_hist": f"{p_rec['history_call']}/{p_rec['history_state']}",
                "child_hist": f"{c_rec['history_call']}/{c_rec['history_state']}",
                "parent_unres": p_rec["unresolved_reason"],
                "child_unres": c_rec["unresolved_reason"],
                "span_diverges": span_diff,
                "history_diverges": hist_diff,
            })

        # Queue persistent enclosing parents (active in early H0-H1 AND late H2-H4, strong existence) for Module H2
        for pid, kids in sorted(sub_children_by_parent.items()):
            p_rec = by_id[pid]
            act_eps = set(p_rec["active_epochs"])
            is_persistent = (
                p_rec["existence_state"] == "STRONG_EVIDENCE"
                and bool(act_eps & {0, 1})
                and bool(act_eps & {2, 3, 4})
            )
            if not is_persistent:
                continue
            # Pair complementary subdivision children (disjoint chrom sets forming parent)
            child_splits = []
            for i in range(len(kids)):
                for j in range(i + 1, len(kids)):
                    ka, kb = kids[i], kids[j]
                    if set(ka["pat_cols"]).isdisjoint(set(kb["pat_cols"])) and (set(ka["pat_cols"]) | set(kb["pat_cols"])) == set(p_rec["pat_cols"]):
                        child_splits.append({
                            "left_id": ka["node_id"],
                            "right_id": kb["node_id"],
                            "left_pat_cols": ka["pat_cols"],
                            "right_pat_cols": kb["pat_cols"],
                            "left_chroms": ka["chroms"],
                            "right_chroms": kb["chroms"],
                            "split_axis": ka["split_axis"],
                            "validation_gain": ka["validation_gain"],
                        })
            h2_key = (sc, md, pid)
            if child_splits and h2_key not in seen_h2_parents:
                seen_h2_parents.add(h2_key)
                h2_parent_tasks.append({
                    "scope": sc, "mode": md, "parent": p_rec,
                    "child_splits": child_splits, "n_perms": n_perms,
                })

        kind_counts = dict(sorted(Counter(r["kind"] for r in nodes_ev).items()))
        trace_decisions = dict(sorted(Counter(t["decision"] for t in dres["trace"]).items()))
        split_axes = dict(sorted(Counter(t["axis_chosen"] for t in dres["trace"] if t["decision"] == "split").items()))
        upward_decisions = dict(sorted(Counter(u["decision"] for u in dres["upward_trace"]).items()))
        upward_modes = dict(sorted(Counter(u["mode"] for u in dres["upward_trace"] if u["decision"] == "admitted").items()))
        max_d = max((r["depth"] for r in nodes_ev), default=0)

        # Compact node ledger (omit full dossier payload except in Module H4)
        compact_nodes = [{k: v for k, v in r.items() if k != "dossier"} for r in nodes_ev]
        module_h1[cell_key] = {
            "summary": {
                "n_roots_nominated": dres["n_roots_nominated"],
                "n_nodes": len(nodes_ev),
                "node_kinds": kind_counts,
                "max_depth": max_d,
                "n_rounds": len(dres["rounds"]),
                "rounds": dres["rounds"],
                "n_edges": len(dres["edges"]),
                "trace_decisions": trace_decisions,
                "accepted_split_axes": split_axes,
                "upward_decisions": upward_decisions,
                "admitted_upward_modes": upward_modes,
                "edges_both_strong_existence": n_both_strong_ex,
                "edges_span_diverges": n_span_div,
                "edges_history_diverges": n_hist_div,
                "existence_strong_nodes": sum(r["existence_state"] == "STRONG_EVIDENCE" for r in nodes_ev),
                "history_state_counts": dict(sorted(Counter(r["history_state"] for r in nodes_ev).items())),
            },
            "edge_divergences": edge_div_records,
            "nodes": compact_nodes,
            "trace": dres["trace"],
            "upward_trace": dres["upward_trace"],
        }

    # 2. Module H2: Evaluate internal relationship evolution inside all persistent enclosing parents
    print(f"[{time.time()-t_start:.1f}s] Module H2: Evaluating internal transitions inside {len(h2_parent_tasks)} persistent enclosing patterns (+ {n_perms} perms)...", flush=True)
    h2_results = _parallel(_eval_internal_parent_worker, h2_parent_tasks, args.workers)
    h2_all_splits = [sp for r in h2_results for sp in r["split_reports"]]
    h2_summary = {
        "n_persistent_parents_tested": len(h2_results),
        "n_validated_splits_tested": len(h2_all_splits),
        "tier1_full_split_statuses": dict(sorted(Counter(s["tier1_full"]["status"] for s in h2_all_splits).items())),
        "tier2_fixed_geo_split_statuses": dict(sorted(Counter(s["tier2_fixed_geo"]["status"] for s in h2_all_splits).items())),
        "tier3_pc10_split_statuses": dict(sorted(Counter(s["tier3_pc10"]["status"] for s in h2_all_splits).items())),
        "tier1_edge_statuses": dict(sorted(sum((Counter(r["edge_census"]["tier1_full"]) for r in h2_results), Counter()).items())),
        "tier2_edge_statuses": dict(sorted(sum((Counter(r["edge_census"]["tier2_fixed_geo"]) for r in h2_results), Counter()).items())),
        "tier3_edge_statuses": dict(sorted(sum((Counter(r["edge_census"]["tier3_pc10"]) for r in h2_results), Counter()).items())),
    }

    # 3. Module H3: Single-chromosome (cis) hierarchical pattern-vs-relationship age audit
    print(f"[{time.time()-t_start:.1f}s] Module H3: Auditing 935 local_combination chains & proximal cis rare_pair pairs across 22 autosomes ({args.workers}w)...", flush=True)
    cis_chrom_res = _parallel(_cis_chrom_worker, [{"chrom": c, "n_perms": n_perms} for c in CHROMS], args.workers)
    all_lc_edges = [e for cr in cis_chrom_res for e in cr["lc_edges"]]
    all_triplets = [tr for cr in cis_chrom_res for tr in cr["triplets"]]
    all_rp_pairs = [rp for cr in cis_chrom_res for rp in cr["rp_pairs"]]

    # Triplet asymmetry summary (3+-part local_combination chains on WestEurasia PC10-adjusted)
    trip_both_pow = 0
    trip_asym_edge = 0
    trip_outer_weaker_dissolve = 0
    trip_outer_emerges = 0
    trip_examples: list[dict[str, Any]] = []
    for tr in all_triplets:
        asts = tr["adj_statuses_we_pc10"]
        ost = tr["outer_we_pc10"]["status"]
        pow_adj = [s for s in asts if not s.startswith("UNPOWERED")]
        if len(pow_adj) >= 2:
            trip_both_pow += 1
            if len(set(pow_adj)) >= 2:
                trip_asym_edge += 1
                trip_examples.append(tr)
            if all(s == "COEVAL_STABLE" for s in pow_adj) and ost in ("INTERNAL_DISSOLUTION", "INTERNAL_WEAKENING"):
                trip_outer_weaker_dissolve += 1
            if any(s == "COEVAL_STABLE" for s in pow_adj) and ost in ("DE_NOVO_INTERNAL_FUSION", "INTERNAL_INTENSIFICATION"):
                trip_outer_emerges += 1

    # Strip per-replicate perm arrays from exported top cis records to keep JSON compact
    def _strip_cis(r: dict[str, Any]) -> dict[str, Any]:
        out = {}
        for k, v in r.items():
            if isinstance(v, dict) and "perm_z_diffs" in v:
                pzs = v["perm_z_diffs"]
                hz = v["heldout"]["z_diff"]
                emp_p = round((1 + sum(abs(x) >= abs(hz) for x in pzs)) / (len(pzs) + 1), 4) if (hz is not None and pzs) else None
                out[k] = {"heldout": v["heldout"], "fit_only": v["fit_only"], "perm_p_two_sided": emp_p}
            else:
                out[k] = v
        return out

    lc_top_emerge_we_pc = sorted(
        [r for r in all_lc_edges if r["we_pc10"]["heldout"]["status"] in ("DE_NOVO_INTERNAL_FUSION", "INTERNAL_INTENSIFICATION")],
        key=lambda r: (-round(r["we_pc10"]["heldout"]["z_diff"] or 0.0, 6), r["chrom"], r["lc_vid"], r["edge_idx"]),
    )[:15]
    lc_top_dissolve_we_pc = sorted(
        [r for r in all_lc_edges if r["we_pc10"]["heldout"]["status"] in ("INTERNAL_DISSOLUTION", "INTERNAL_WEAKENING")],
        key=lambda r: (round(r["we_pc10"]["heldout"]["z_diff"] or 0.0, 6), r["chrom"], r["lc_vid"], r["edge_idx"]),
    )[:15]
    rp_top_emerge_gl_pc = sorted(
        [r for r in all_rp_pairs if r["gl_pc10"]["heldout"]["status"] in ("DE_NOVO_INTERNAL_FUSION", "INTERNAL_INTENSIFICATION")],
        key=lambda r: (-round(r["gl_pc10"]["heldout"]["z_diff"] or 0.0, 6), r["chrom"], r["pid_a"], r["pid_b"]),
    )[:15]
    rp_top_dissolve_gl_pc = sorted(
        [r for r in all_rp_pairs if r["gl_pc10"]["heldout"]["status"] in ("INTERNAL_DISSOLUTION", "INTERNAL_WEAKENING")],
        key=lambda r: (round(r["gl_pc10"]["heldout"]["z_diff"] or 0.0, 6), r["chrom"], r["pid_a"], r["pid_b"]),
    )[:15]

    module_h3 = {
        "local_combination_edges": {
            "WestEurasia_raw": _summarize_cis_edges(all_lc_edges, "we_raw", n_perms),
            "WestEurasia_pc10": _summarize_cis_edges(all_lc_edges, "we_pc10", n_perms),
            "Global_raw": _summarize_cis_edges(all_lc_edges, "gl_raw", n_perms),
            "Global_pc10": _summarize_cis_edges(all_lc_edges, "gl_pc10", n_perms),
            "top_strengthen_we_pc10": [_strip_cis(r) for r in lc_top_emerge_we_pc],
            "top_dissolve_we_pc10": [_strip_cis(r) for r in lc_top_dissolve_we_pc],
        },
        "triplet_asymmetry_we_pc10": {
            "n_triplets_total": len(all_triplets),
            "n_triplets_adj_powered": trip_both_pow,
            "n_triplets_adj_status_differs": trip_asym_edge,
            "n_triplets_stable_adj_dissolving_outer": trip_outer_weaker_dissolve,
            "n_triplets_stable_adj_strengthening_outer": trip_outer_emerges,
            "examples": sorted(
                trip_examples,
                key=lambda x: (-round(max((abs(z) for z in x["adj_z_diffs_we_pc10"] if z is not None), default=0.0), 6), x["chrom"], x["lc_vid"]),
            )[:12],
        },
        "proximal_rare_pair_cis_0p5_5cM": {
            "WestEurasia_pc10": _summarize_cis_edges(all_rp_pairs, "we_pc10", n_perms),
            "Global_pc10": _summarize_cis_edges(all_rp_pairs, "gl_pc10", n_perms),
            "Global_raw": _summarize_cis_edges(all_rp_pairs, "gl_raw", n_perms),
            "top_strengthen_gl_pc10": [_strip_cis(r) for r in rp_top_emerge_gl_pc],
            "top_dissolve_gl_pc10": [_strip_cis(r) for r in rp_top_dissolve_gl_pc],
        },
    }

    # 4. Module H4: Worked hierarchical dossiers (incl. 6-chrom West Eurasian shared core!)
    we_6_chrom_id = pattern_node_id(
        (3, 6, 7, 9, 10, 16),
        (
            "lc:vtx_5603819e31b042f3",
            "lc:vtx_2c0dc155314df48c",
            "lc:vtx_583b5dd45732cac6",
            "lc:vtx_2094b73c11f6acd1",
            "lc:vtx_d60f50348732faba",
            "lc:vtx_c4f957bb64629ad9",
        ),
    )
    we_m_nodes = {r["node_id"]: r for r in eval_node_rows if r["scope"] == "WestEurasia" and r["pool"] == "M" and r["mode"] == "raw"}
    # Explicitly score the 6-chrom core if not already promoted (though shared_core promotion should find it!)
    we_6_dossier = we_m_nodes.get(we_6_chrom_id)
    if we_6_dossier is None:
        pid_to_col = {p.pattern_id: p.idx for p in st.patterns}
        core6_pids = [
            "lc:vtx_5603819e31b042f3", "lc:vtx_2c0dc155314df48c", "lc:vtx_583b5dd45732cac6",
            "lc:vtx_2094b73c11f6acd1", "lc:vtx_d60f50348732faba", "lc:vtx_c4f957bb64629ad9",
        ]
        if all(p in pid_to_col for p in core6_pids):
            we_6_dossier = _eval_dag_node_worker({
                "scope": "WestEurasia", "pool": "M", "mode": "raw",
                "node": {
                    "node_id": we_6_chrom_id,
                    "pat_cols": [pid_to_col[p] for p in core6_pids],
                    "pattern_ids": core6_pids,
                    "chroms": [3, 6, 7, 9, 10, 16],
                    "kind": "shared_core",
                    "depth": 1,
                    "parent_ids": [],
                    "split_axis": None,
                    "validation_gain": None,
                    "cohesion_valid_z": None,
                    "source_tag": "explicit_carpathian_6chr_core",
                },
            })

    we_carpathian_family = {
        "core_6chr_node_id": we_6_chrom_id,
        "core_6chr_promoted_automatically": we_6_chrom_id in we_m_nodes,
        "core_6chr": we_6_dossier,
        "enclosing_and_related": sorted(
            [
                r for r in we_m_nodes.values()
                if r["source_tag"] in ("seed_WestEurasia_PoolM_8", "seed_WestEurasia_PoolM_5", "seed_WestEurasia_PoolM_24", "seed_WestEurasia_PoolR_2")
                or (we_6_dossier is not None and r["node_id"] in we_6_dossier.get("parent_ids", []))
            ],
            key=lambda r: (r["depth"], -r["breadth_l"], r["node_id"]),
        ),
    }

    # Top shared cores and upward extensions with strong held-out existence
    shared_core_dossiers = sorted(
        [r for r in eval_node_rows if r["kind"] == "shared_core" and r["existence_state"] == "STRONG_EVIDENCE"],
        key=lambda r: (-len(r["parent_ids"]), -round(r["sum_dll_adj"], 3), r["node_id"]),
    )[:10]
    upward_ext_dossiers = sorted(
        [r for r in eval_node_rows if r["kind"] == "upward_extension" and r["existence_state"] == "STRONG_EVIDENCE"],
        key=lambda r: (-round(r["validation_gain"] or 0.0, 5), -round(r["sum_dll_adj"], 3), r["node_id"]),
    )[:12]

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    payload = {
        "pins": {
            "package_version": __version__,
            "store_manifest_sha256": STORE_MANIFEST_PIN,
            "toolkit": TOOLKIT_PIN,
            "collection": COLLECTION,
            "calibrator_sha256": DEFAULT_EVIDENCE_CALIBRATOR.provenance["calibration_artifact_sha256"] if DEFAULT_EVIDENCE_CALIBRATOR else None,
        },
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": __version__,
            "n_perms": n_perms,
        },
        "splits_and_controls": {
            "n_catalog_train": int(cat_tr_mask.sum()),
            "n_catalog_valid": int(cat_va_mask.sum()),
            "n_heldout_all": int(st.is_held_all.sum()),
            "n_fit_only": int(st.is_fit_only.sum()),
            "continuous_panels_global": cont_panel_lists["Global"],
            "continuous_panels_westeurasia": cont_panel_lists["WestEurasia"],
            "min_branch_loci": MIN_BRANCH_LOCI,
            "max_depth": MAX_DEPTH,
            "min_validation_gain": MIN_VALIDATION_GAIN,
            "min_child_cohesion_z": MIN_CHILD_COHESION_Z,
        },
        "module_h1_self_nesting_dags": module_h1,
        "module_h2_internal_transitions": {
            "summary": h2_summary,
            "by_parent": h2_results,
        },
        "module_h3_cis_hierarchy": module_h3,
        "module_h4_worked_dossiers": {
            "westeurasia_6chr_carpathian_core": we_carpathian_family,
            "top_shared_cores": shared_core_dossiers,
            "top_upward_extensions": upward_ext_dossiers,
        },
    }

    _HSTATE = None
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    raw_txt = canonical_json(payload)
    out_path.write_text(raw_txt + "\n", encoding="utf-8")
    digest = sha256((raw_txt + "\n").encode("utf-8")).hexdigest()
    print(f"[{time.time()-t_start:.1f}s] Hierarchical audit complete (peak RSS {rss_mb:.1f} MiB).", flush=True)
    print(f"Wrote {out_path} ({len(raw_txt) + 1} bytes, sha256={digest})", flush=True)
    return payload


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Self-nesting pattern hierarchy and internal-relationship evolution audit")
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--evo-json", type=Path, default=None)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--n-perms", type=int, default=19)
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args(argv)
    run_hierarchical_audit(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
