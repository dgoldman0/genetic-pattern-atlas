"""Reusable numerical primitives for multi-scale genetic pattern persistence audits.

Pure array/graph primitives with zero study-layer or registry dependencies:
- Out-of-sample catalog-only ridge residualization (`fit_residualize_catalog`).
- Nested cross-constituent and same-constituent persistence correlations across
  disjoint relationship scales (`S0`..`S5`) with exact cluster-equalized weights,
  component-clustered block bootstraps, and within-stratum label permutations.
- Exact two-copy and chain diploid copy-count posteriors `(P(Z=0), P(Z=1), P(Z=2))`.
- Exact marker-level Mendelian gene-dropping down arbitrary directed pedigree DAGs
  under frozen `TwoCopyModel` and `ChainModel` pseudohaploid emission models.
- Distributed ancestor-subset recovery and continuous specificity tests (`Null 1`,
  `Null 2` matched unrelated k-groups, `Null 3a` random local spouses, `Null 3b`
  observed recorded spouses) plus pre-unblinding multi-generation power gates.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy import sparse

from .recognition import (
    ChainModel,
    TwoCopyModel,
    chain_log_marginal,
    chain_target_posterior,
    two_copy_carrier_posterior,
    two_copy_posterior,
)
from .sampling import deterministic_seed

_EPS = 1e-12


def fit_residualize_catalog(
    y: np.ndarray,
    x_cov: np.ndarray,
    train_mask: np.ndarray,
    *,
    lam: float = 10.0,
    clip_z: float = 10.0,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Standardize raw and catalog-fitted ridge-residualized carrier posteriors.

    `y`: (N,) float array (`NaN` where unobserved).
    `x_cov`: (N, D) covariate matrix (column 0 should be intercept or constant; intercept
    is unpenalized, remaining columns receive L2 penalty `lam`).
    `train_mask`: (N,) bool mask selecting catalog discovery rows.

    Returns `(z_raw, z_adj, mu_cat, sigma_cat)` where both `z` vectors have `NaN`
    wherever `y` is non-finite and are clipped to `[-clip_z, clip_z]`.
    """
    y_arr = np.asarray(y, dtype=np.float64)
    x_arr = np.asarray(x_cov, dtype=np.float64)
    tr = np.asarray(train_mask, dtype=bool) & np.isfinite(y_arr)
    n = len(y_arr)
    if tr.sum() < 5:
        nan_vec = np.full(n, np.nan, dtype=np.float64)
        return nan_vec, nan_vec.copy(), math.nan, math.nan

    y_tr = y_arr[tr]
    mu_cat = float(y_tr.mean())
    sd_cat = float(y_tr.std())
    if not math.isfinite(sd_cat) or sd_cat < 1e-6:
        nan_vec = np.full(n, np.nan, dtype=np.float64)
        return nan_vec, nan_vec.copy(), mu_cat, sd_cat

    obs = np.isfinite(y_arr)
    z_raw = np.full(n, np.nan, dtype=np.float64)
    z_raw[obs] = np.clip((y_arr[obs] - mu_cat) / sd_cat, -clip_z, clip_z)

    # Ridge regression strictly on catalog rows (standardize non-intercept covariates on train)
    if x_arr.ndim == 1:
        x_arr = x_arr[:, None]
    d = x_arr.shape[1]
    x_tr = x_arr[tr]
    xm = x_tr.mean(axis=0)
    xs = x_tr.std(axis=0)
    xs = np.where(xs > 1e-8, xs, 1.0)
    x_tr_s = (x_tr - xm) / xs
    x_all_s = (x_arr - xm) / xs

    design_tr = np.column_stack([np.ones(len(y_tr), dtype=np.float64), x_tr_s])
    design_all = np.column_stack([np.ones(n, dtype=np.float64), x_all_s])
    pen = np.diag([0.0] + [float(lam)] * d)
    beta = np.linalg.solve(design_tr.T @ design_tr + pen, design_tr.T @ y_tr)

    resid_tr = y_tr - design_tr @ beta
    sd_res = float(resid_tr.std())
    z_adj = np.full(n, np.nan, dtype=np.float64)
    if math.isfinite(sd_res) and sd_res >= 1e-6:
        resid_all = y_arr[obs] - design_all[obs] @ beta
        z_adj[obs] = np.clip(resid_all / sd_res, -clip_z, clip_z)
    return z_raw, z_adj, mu_cat, sd_cat


@dataclass(frozen=True)
class ScalePairSet:
    """Directed pair list `(idx_a, idx_b)` with cluster-equalized weights and bootstrap cluster IDs."""

    name: str
    idx_a: np.ndarray       # (E,) int32 person indices
    idx_b: np.ndarray       # (E,) int32 person indices
    weights: np.ndarray     # (E,) float64 cluster-equalized pair weights
    cluster_id: np.ndarray  # (E,) int32 independent cluster ID (component, site, or comp-pair)
    comp_a: np.ndarray      # (E,) int32 connected component ID of idx_a
    comp_b: np.ndarray      # (E,) int32 connected component ID of idx_b


def _pair_set_sparse_mats(
    pair_set: ScalePairSet,
    n_nodes: int,
    *,
    use_pair_uniform: bool = False,
) -> tuple[sparse.csr_matrix, sparse.csr_matrix, np.ndarray]:
    """Build sparse `(W, W_bin)` and per-node component map for exact O(E*M) pair algebra."""
    ia = pair_set.idx_a
    ib = pair_set.idx_b
    w_base = np.ones(len(ia), dtype=np.float64) if use_pair_uniform else pair_set.weights
    pos = w_base > 0.0
    ia_p = ia[pos]
    ib_p = ib[pos]
    w_p = w_base[pos]
    w_mat = sparse.csr_matrix((w_p, (ia_p, ib_p)), shape=(n_nodes, n_nodes), dtype=np.float64)
    w_bin = sparse.csr_matrix(
        (np.ones(len(ia_p), dtype=np.float64), (ia_p, ib_p)), shape=(n_nodes, n_nodes), dtype=np.float64
    )
    node_comp = np.full(n_nodes, -1, dtype=np.int64)
    node_comp[ia_p] = pair_set.comp_a[pos]
    node_comp[ib_p] = pair_set.comp_b[pos]
    return w_mat, w_bin, node_comp


def build_sparse_scale_cache(
    pair_sets: Mapping[str, ScalePairSet],
    n_nodes: int,
    *,
    use_pair_uniform: bool = False,
) -> dict[str, tuple[sparse.csr_matrix, sparse.csr_matrix, np.ndarray]]:
    """Precompute sparse `(W, W_bin, node_comp)` once per scale set for repeated fast scoring."""
    return {
        name: _pair_set_sparse_mats(ps, n_nodes, use_pair_uniform=use_pair_uniform)
        for name, ps in pair_sets.items()
    }


def build_cluster_equalized_weights(
    cluster_ids: np.ndarray,
    *,
    min_pairs_per_cluster: int = 1,
) -> tuple[np.ndarray, np.ndarray]:
    """Return `(valid_mask, weights)` assigning equal total weight `1.0` to every qualifying cluster."""
    cids = np.asarray(cluster_ids, dtype=np.int64)
    if len(cids) == 0:
        return np.zeros(0, dtype=bool), np.zeros(0, dtype=np.float64)
    uniq, inv, counts = np.unique(cids, return_inverse=True, return_counts=True)
    ok_cluster = counts >= min_pairs_per_cluster
    valid = ok_cluster[inv]
    w = np.zeros(len(cids), dtype=np.float64)
    w[valid] = 1.0 / counts[inv[valid]].astype(np.float64)
    return valid, w


def weighted_pair_correlation(
    z_a: np.ndarray,
    z_b: np.ndarray,
    idx_a: np.ndarray,
    idx_b: np.ndarray,
    weights: np.ndarray,
    *,
    min_effective_pairs: float = 2.0,
) -> tuple[float, float, int]:
    """Compute weighted uncentered cosine correlation between `z_a[idx_a]` and `z_b[idx_b]`.

    Returns `(corr, weight_sum, n_valid_pairs)`. Returns `(nan, 0.0, 0)` when insufficient
    jointly observed pairs exist or either variance denominator is degenerate.
    """
    if len(idx_a) == 0:
        return math.nan, 0.0, 0
    va = z_a[idx_a]
    vb = z_b[idx_b]
    ok = np.isfinite(va) & np.isfinite(vb) & (weights > 0.0)
    n_ok = int(ok.sum())
    if n_ok < 2:
        return math.nan, 0.0, n_ok
    w = weights[ok]
    w_sum = float(w.sum())
    if w_sum <= 0.0:
        return math.nan, 0.0, n_ok
    eff = (w_sum * w_sum) / max(float(np.dot(w, w)), _EPS)
    if eff < min_effective_pairs:
        return math.nan, w_sum, n_ok
    xa = va[ok]
    xb = vb[ok]
    s_xy = float(np.dot(w, xa * xb))
    s_xx = float(np.dot(w, xa * xa))
    s_yy = float(np.dot(w, xb * xb))
    denom = math.sqrt(max(s_xx, 0.0) * max(s_yy, 0.0))
    if denom < 1e-10:
        return math.nan, w_sum, n_ok
    return float(np.clip(s_xy / denom, -1.0, 1.0)), w_sum, n_ok


def cluster_sufficient_stats(
    z_mat: np.ndarray,
    pair_indices: Sequence[tuple[int, int]],
    pair_set: ScalePairSet,
    n_global_clusters: int,
    *,
    use_pair_uniform: bool = False,
    precomputed_sparse: tuple[sparse.csr_matrix, sparse.csr_matrix, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Accumulate exact per-cluster `(S_xy, S_xx, S_yy)` averaged across constituent pairs `(a, b)`.

    Uses exact sparse-matrix algebra (`W @ Z`, `W @ O`, `W @ Z^2`) so all constituent pairs
    `(a, b)` are evaluated simultaneously in `O(E * M)` instead of `O(E * M^2)`.
    Each edge `(i, j)` contributes `0.5` to `comp[i]` and `0.5` to `comp[j]` (which sums to
    `1.0` when `comp[i] == comp[j]`, keeping component-level block bootstraps strictly
    aligned across every scale `S0..S5`).
    """
    s_xy = np.zeros(n_global_clusters, dtype=np.float64)
    s_xx = np.zeros(n_global_clusters, dtype=np.float64)
    s_yy = np.zeros(n_global_clusters, dtype=np.float64)
    if len(pair_set.idx_a) == 0 or not pair_indices:
        return s_xy, s_xx, s_yy, 0

    n_nodes = z_mat.shape[0]
    used_cols = sorted({c for pair in pair_indices for c in pair})
    col_map = {c: i for i, c in enumerate(used_cols)}
    m = len(used_cols)

    sub = z_mat[:, used_cols]
    obs_bool = np.isfinite(sub)
    o_mat = obs_bool.astype(np.float64)
    z0 = np.where(obs_bool, sub, 0.0)
    z2 = z0 * z0

    if precomputed_sparse is not None:
        w_mat, w_bin, node_comp = precomputed_sparse
    else:
        w_mat, w_bin, node_comp = _pair_set_sparse_mats(pair_set, n_nodes, use_pair_uniform=use_pair_uniform)

    if w_mat.nnz == 0:
        return s_xy, s_xx, s_yy, 0

    # Exact (M, M) count and denominator matrices across all constituent pairs at once
    w_o = w_mat @ o_mat
    w_z2 = w_mat @ z2
    s_xx_tot = z2.T @ w_o
    s_yy_tot = o_mat.T @ w_z2
    n_ok_mat = o_mat.T @ (w_bin @ o_mat)

    inv_d = np.zeros((m, m), dtype=np.float64)
    n_valid_pairs = 0
    for ca, cb in pair_indices:
        la, lb = col_map[ca], col_map[cb]
        if n_ok_mat[la, lb] < 1.5:
            continue
        den = math.sqrt(max(float(s_xx_tot[la, lb]), 0.0) * max(float(s_yy_tot[la, lb]), 0.0))
        if den < 1e-10:
            continue
        inv_d[la, lb] += 1.0 / den
        n_valid_pairs += 1

    if n_valid_pairs == 0:
        return s_xy, s_xx, s_yy, 0
    inv_d /= float(n_valid_pairs)

    # Exact per-node contributions splitting each directed edge 50/50 across endpoints
    w_z = w_mat @ z0
    wt = w_mat.T.tocsr()
    wt_z = wt @ z0
    wt_o = wt @ o_mat
    wt_z2 = wt @ z2

    node_xy = 0.5 * ((z0 @ inv_d) * w_z).sum(axis=1) + 0.5 * ((z0 @ inv_d.T) * wt_z).sum(axis=1)
    node_xx = 0.5 * ((z2 @ inv_d) * w_o).sum(axis=1) + 0.5 * ((o_mat @ inv_d.T) * wt_z2).sum(axis=1)
    node_yy = 0.5 * ((o_mat @ inv_d) * w_z2).sum(axis=1) + 0.5 * ((z2 @ inv_d.T) * wt_o).sum(axis=1)

    valid_n = node_comp >= 0
    nc = node_comp[valid_n]
    s_xy += np.bincount(nc, weights=node_xy[valid_n], minlength=n_global_clusters)
    s_xx += np.bincount(nc, weights=node_xx[valid_n], minlength=n_global_clusters)
    s_yy += np.bincount(nc, weights=node_yy[valid_n], minlength=n_global_clusters)
    n_active = int(((s_xx > 0.0) | (s_yy > 0.0)).sum())
    return s_xy, s_xx, s_yy, n_active


def corr_from_sufficient(
    s_xy: np.ndarray, s_xx: np.ndarray, s_yy: np.ndarray,
) -> float:
    """Compute scalar correlation from cluster-level sufficient vectors."""
    den = math.sqrt(max(float(s_xx.sum()), 0.0) * max(float(s_yy.sum()), 0.0))
    if den < 1e-10:
        return math.nan
    return float(np.clip(float(s_xy.sum()) / den, -1.0, 1.0))


def bootstrap_scale_profile(
    scale_stats: Mapping[str, tuple[np.ndarray, np.ndarray, np.ndarray, int]],
    contrasts: Sequence[tuple[str, str]],
    *,
    n_boot: int = 1000,
    seed_key: str = "scale-boot",
) -> dict[str, Any]:
    """Component-clustered block bootstrap across all scales and step-down contrasts simultaneously.

    `scale_stats`: maps scale name -> `(s_xy, s_xx, s_yy, n_active_clusters)` where every
    array has the same global cluster dimension `G`.
    `contrasts`: list of `(scale_hi, scale_lo)` pairs testing `R(scale_hi) > R(scale_lo)`.
    """
    if not scale_stats:
        return {"scales": {}, "contrasts": {}}
    first = next(iter(scale_stats.values()))
    n_g = len(first[0])
    # Restrict block bootstrap to components active in at least one evaluated scale
    # (excludes catalog-only components outside the held-out sampling frame and speeds up 5-10x).
    active_mask = np.zeros(n_g, dtype=bool)
    for _, s_xx, s_yy, _ in scale_stats.values():
        active_mask |= (s_xx > 0.0) | (s_yy > 0.0)
    act_idx = np.flatnonzero(active_mask)
    n_act_all = len(act_idx)
    rng = np.random.default_rng(deterministic_seed(seed_key))
    if n_act_all >= 2:
        boot_w = rng.multinomial(
            n_act_all, np.full(n_act_all, 1.0 / n_act_all, dtype=np.float64), size=n_boot
        ).astype(np.float64)
    else:
        boot_w = np.zeros((n_boot, n_act_all), dtype=np.float64)

    boot_r: dict[str, np.ndarray] = {}
    point_r: dict[str, float] = {}
    scale_out: dict[str, dict[str, Any]] = {}
    for name, (s_xy, s_xx, s_yy, n_act) in scale_stats.items():
        r_obs = corr_from_sufficient(s_xy, s_xx, s_yy)
        point_r[name] = r_obs
        if not math.isfinite(r_obs) or n_act < 2 or n_act_all < 2:
            boot_r[name] = np.full(n_boot, np.nan, dtype=np.float64)
            scale_out[name] = {
                "r": None,
                "se": None,
                "ci95": [None, None],
                "p_gt_zero": None,
                "n_clusters": int(n_act),
            }
            continue
        b_xy = boot_w @ s_xy[act_idx]
        b_xx = boot_w @ s_xx[act_idx]
        b_yy = boot_w @ s_yy[act_idx]
        b_den = np.sqrt(np.maximum(b_xx, 0.0) * np.maximum(b_yy, 0.0))
        br = np.where(b_den > 1e-10, np.clip(b_xy / np.maximum(b_den, 1e-10), -1.0, 1.0), np.nan)
        boot_r[name] = br
        fin = br[np.isfinite(br)]
        if len(fin) < 10:
            scale_out[name] = {
                "r": float(r_obs),
                "se": None,
                "ci95": [None, None],
                "p_gt_zero": None,
                "n_clusters": int(n_act),
            }
        else:
            p_gt = float((int((fin <= 0.0).sum()) + 1) / (len(fin) + 1))
            scale_out[name] = {
                "r": float(r_obs),
                "se": float(fin.std(ddof=1)),
                "ci95": [float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5))],
                "p_gt_zero": p_gt,
                "n_clusters": int(n_act),
            }

    contrast_out: dict[str, dict[str, Any]] = {}
    for hi, lo in contrasts:
        key = f"{hi}_vs_{lo}"
        r_hi = point_r.get(hi, math.nan)
        r_lo = point_r.get(lo, math.nan)
        if not (math.isfinite(r_hi) and math.isfinite(r_lo)):
            contrast_out[key] = {"delta": None, "se": None, "ci95": [None, None], "p_boot_gt_zero": None}
            continue
        delta_obs = float(r_hi - r_lo)
        bd = boot_r[hi] - boot_r[lo]
        fin = bd[np.isfinite(bd)]
        if len(fin) < 10:
            contrast_out[key] = {"delta": delta_obs, "se": None, "ci95": [None, None], "p_boot_gt_zero": None}
        else:
            p_gt = float((int((fin <= 0.0).sum()) + 1) / (len(fin) + 1))
            contrast_out[key] = {
                "delta": delta_obs,
                "se": float(fin.std(ddof=1)),
                "ci95": [float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5))],
                "p_boot_gt_zero": p_gt,
            }

    return {"scales": scale_out, "contrasts": contrast_out}


def permute_within_strata_contrast(
    z_mat: np.ndarray,
    pair_indices: Sequence[tuple[int, int]],
    high_pairs: ScalePairSet,
    low_pairs: ScalePairSet,
    strata_labels: np.ndarray,
    unit_ids: np.ndarray,
    *,
    n_perm: int = 1000,
    seed_key: str = "scale-perm",
) -> dict[str, Any]:
    """Within-stratum permutation test of `R(high_pairs) - R(low_pairs)`.

    Permutes `z_mat` rows across individuals (when `unit_ids == arange(N)`, e.g. for
    `S2/S3 vs S4` within `(site, era_bin)`) or permutes whole connected components
    (when `unit_ids` assigns each person to their connected component, e.g. for
    `S4 vs S5` permuting components across sites within `(region, era_bin)`).
    """
    if len(high_pairs.idx_a) == 0 or len(low_pairs.idx_a) == 0 or not pair_indices:
        return {"obs_delta": None, "perm_median": None, "perm_p_gt": None, "n_perm": 0}

    n = z_mat.shape[0]
    strata = np.asarray(strata_labels)
    units = np.asarray(unit_ids, dtype=np.int64)

    # Group row indices by unit, and group units by stratum (using majority stratum of unit)
    unit_rows: dict[int, list[int]] = defaultdict(list)
    for idx in range(n):
        unit_rows[int(units[idx])].append(idx)

    # Check if every unit has size 1 (individual-level permutation) vs multi-person blocks
    individual_mode = all(len(v) == 1 for v in unit_rows.values())

    stratum_groups: dict[Any, list[int]] = defaultdict(list)
    if individual_mode:
        for idx in range(n):
            stratum_groups[strata[idx]].append(idx)
    else:
        # For component-level permutation (S4 vs S5), swap component site memberships
        # by permuting individuals ONLY among units of equal size, or permuting the
        # row-block indices of equal-sized components; more cleanly, when permuting
        # whole components across sites within a macro-region/era, map each component u
        # to a permuted target component slot ONLY when testing site labels directly.
        # Here we permute within (stratum, unit_size) so exact pair topology is preserved.
        for u, rows in unit_rows.items():
            st = strata[rows[0]]
            stratum_groups[(st, len(rows))].append(u)

    # Pre-collect only columns used in pair_indices and sparse weight matrices ONCE!
    used_cols = sorted({c for pair in pair_indices for c in pair})
    col_map = {c: i for i, c in enumerate(used_cols)}
    sub_z = z_mat[:, used_cols]
    obs_bool = np.isfinite(sub_z)
    o_base = obs_bool.astype(np.float64)
    z0_base = np.where(obs_bool, sub_z, 0.0)
    z2_base = z0_base * z0_base

    pair_mask = np.zeros((len(used_cols), len(used_cols)), dtype=bool)
    for a, b in pair_indices:
        pair_mask[col_map[a], col_map[b]] = True

    w_hi, wb_hi, _ = _pair_set_sparse_mats(high_pairs, n)
    w_lo, wb_lo, _ = _pair_set_sparse_mats(low_pairs, n)
    if w_hi.nnz == 0 or w_lo.nnz == 0:
        return {"obs_delta": None, "perm_median": None, "perm_p_gt": None, "n_perm": 0}

    def _score_perm(perm: np.ndarray) -> float:
        z0 = z0_base[perm]
        z2 = z2_base[perm]
        om = o_base[perm]
        # Exact all-pairs correlation matrices via 3 sparse matmuls per scale (~2 ms total!)
        xy_h = z0.T @ (w_hi @ z0)
        xx_h = z2.T @ (w_hi @ om)
        yy_h = om.T @ (w_hi @ z2)
        den_h = np.sqrt(np.maximum(xx_h, 0.0) * np.maximum(yy_h, 0.0))

        xy_l = z0.T @ (w_lo @ z0)
        xx_l = z2.T @ (w_lo @ om)
        yy_l = om.T @ (w_lo @ z2)
        den_l = np.sqrt(np.maximum(xx_l, 0.0) * np.maximum(yy_l, 0.0))

        ok = pair_mask & (den_h > 1e-10) & (den_l > 1e-10)
        if not ok.any():
            return math.nan
        rh = np.clip(xy_h[ok] / den_h[ok], -1.0, 1.0)
        rl = np.clip(xy_l[ok] / den_l[ok], -1.0, 1.0)
        return float((rh - rl).mean())

    base_perm = np.arange(n, dtype=np.int64)
    obs = _score_perm(base_perm)
    if not math.isfinite(obs):
        return {"obs_delta": None, "perm_median": None, "perm_p_gt": None, "n_perm": 0}

    rng = np.random.default_rng(deterministic_seed(seed_key))
    # Pre-filter groups that actually have >= 2 swappable members
    active_groups = [np.asarray(g, dtype=np.int64) for g in stratum_groups.values() if len(g) >= 2]
    if not active_groups:
        return {"obs_delta": obs, "perm_median": None, "perm_p_gt": None, "n_perm": 0}

    null_vals = np.empty(n_perm, dtype=np.float64)
    for b in range(n_perm):
        perm = base_perm.copy()
        if individual_mode:
            for g in active_groups:
                perm[g] = rng.permutation(g)
        else:
            for g in active_groups:
                shuffled = rng.permutation(g)
                for u_dst, u_src in zip(g, shuffled):
                    r_dst = unit_rows[int(u_dst)]
                    r_src = unit_rows[int(u_src)]
                    perm[r_dst] = r_src
        null_vals[b] = _score_perm(perm)

    fin = null_vals[np.isfinite(null_vals)]
    if len(fin) == 0:
        return {"obs_delta": obs, "perm_median": None, "perm_p_gt": None, "n_perm": 0}
    p_gt = float((int((fin >= obs - 1e-12).sum()) + 1) / (len(fin) + 1))
    return {
        "obs_delta": float(obs),
        "perm_median": float(np.median(fin)),
        "perm_ci95": [float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5))],
        "perm_p_gt": p_gt,
        "n_perm": int(len(fin)),
    }


def permute_site_labels_s4_vs_s5(
    z_mat: np.ndarray,
    pair_indices: Sequence[tuple[int, int]],
    comp_ids: np.ndarray,
    site_ids: np.ndarray,
    region_era_strata: np.ndarray,
    mean_ce: np.ndarray,
    *,
    max_date_gap: float = 250.0,
    n_perm: int = 1000,
    seed_key: str = "s4-vs-s5-perm",
) -> dict[str, Any]:
    """Exact component-preserving site-label permutation testing `S4 (same site)` > `S5 (other site)`.

    Keeps every connected component intact (zero splitting of relatives) and permutes
    component-level site labels strictly within `(macro_region, era_bin)` strata,
    recomputing `R_cross(S4) - R_cross(S5)` across disjoint components.
    """
    n = z_mat.shape[0]
    if n < 4 or not pair_indices:
        return {"obs_delta": None, "perm_median": None, "perm_p_gt": None, "n_perm": 0}

    used_cols = sorted({c for pair in pair_indices for c in pair})
    col_map = {c: i for i, c in enumerate(used_cols)}
    sub_z = z_mat[:, used_cols]
    mapped_pairs = [(col_map[a], col_map[b]) for a, b in pair_indices]

    # Pre-build component-level mean standardized profiles (exact sufficient summary
    # for component-equalized cross-component pairs!) so 1,000 permutations run in milliseconds.
    comp_arr = np.asarray(comp_ids, dtype=np.int64)
    site_arr = np.asarray(site_ids)
    st_arr = np.asarray(region_era_strata)
    ce_arr = np.asarray(mean_ce, dtype=np.float64)

    uniq_comps = np.unique(comp_arr)
    g = len(uniq_comps)
    if g < 4:
        return {"obs_delta": None, "perm_median": None, "perm_p_gt": None, "n_perm": 0}

    comp_z = np.full((g, len(used_cols)), np.nan, dtype=np.float64)
    comp_site = np.empty(g, dtype=object)
    comp_stratum = np.empty(g, dtype=object)
    comp_ce = np.empty(g, dtype=np.float64)
    for gi, cid in enumerate(uniq_comps):
        rows = np.where(comp_arr == cid)[0]
        vals = sub_z[rows]
        ok_v = np.isfinite(vals)
        cnt_v = ok_v.sum(axis=0)
        comp_z[gi] = np.where(cnt_v > 0, np.where(ok_v, vals, 0.0).sum(axis=0) / np.maximum(cnt_v, 1), np.nan)
        comp_site[gi] = site_arr[rows[0]]
        comp_stratum[gi] = st_arr[rows[0]]
        comp_ce[gi] = float(np.mean(ce_arr[rows]))

    # Pre-enumerate all eligible disjoint component pairs within the same region/date window
    stratum_indices: dict[Any, list[int]] = defaultdict(list)
    for gi in range(g):
        if comp_site[gi] is not None and str(comp_site[gi]) != "":
            stratum_indices[comp_stratum[gi]].append(gi)

    pair_a_list: list[int] = []
    pair_b_list: list[int] = []
    for st, idxs in stratum_indices.items():
        if len(idxs) < 2:
            continue
        for p1 in range(len(idxs)):
            u = idxs[p1]
            for p2 in range(p1 + 1, len(idxs)):
                v = idxs[p2]
                if abs(comp_ce[u] - comp_ce[v]) <= max_date_gap:
                    pair_a_list.extend([u, v])
                    pair_b_list.extend([v, u])
    if len(pair_a_list) < 4:
        return {"obs_delta": None, "perm_median": None, "perm_p_gt": None, "n_perm": 0}

    pa = np.asarray(pair_a_list, dtype=np.int64)
    pb = np.asarray(pair_b_list, dtype=np.int64)

    # Exact sparse-matrix W_all - W_s4 formulation across all constituent pairs simultaneously
    obs_c = np.isfinite(comp_z)
    o_c = obs_c.astype(np.float64)
    z0_c = np.where(obs_c, comp_z, 0.0)
    z2_c = z0_c * z0_c
    m_c = len(used_cols)
    pair_mask = np.zeros((m_c, m_c), dtype=bool)
    for ca, cb in mapped_pairs:
        pair_mask[ca, cb] = True

    w_all = sparse.csr_matrix((np.ones(len(pa), dtype=np.float64), (pa, pb)), shape=(g, g))
    xy_all = z0_c.T @ (w_all @ z0_c)
    xx_all = z2_c.T @ (w_all @ o_c)
    yy_all = o_c.T @ (w_all @ z2_c)
    n_all = o_c.T @ (w_all @ o_c)

    # Map site strings to contiguous integer codes for fast vectorized equality checks
    uniq_sites = {s: idx for idx, s in enumerate(sorted({str(x) for x in comp_site}))}
    comp_site_int = np.array([uniq_sites[str(x)] for x in comp_site], dtype=np.int32)

    def _eval_site_assignment(s_codes: np.ndarray) -> float:
        same_s = s_codes[pa] == s_codes[pb]
        n_s4 = int(same_s.sum())
        if n_s4 < 2 or (len(pa) - n_s4) < 2:
            return math.nan
        pa4, pb4 = pa[same_s], pb[same_s]
        w4 = sparse.csr_matrix((np.ones(n_s4, dtype=np.float64), (pa4, pb4)), shape=(g, g))
        xy4 = z0_c.T @ (w4 @ z0_c)
        xx4 = z2_c.T @ (w4 @ o_c)
        yy4 = o_c.T @ (w4 @ z2_c)
        n4 = o_c.T @ (w4 @ o_c)

        xy5 = xy_all - xy4
        xx5 = np.maximum(xx_all - xx4, 0.0)
        yy5 = np.maximum(yy_all - yy4, 0.0)
        n5 = n_all - n4

        d4 = np.sqrt(np.maximum(xx4, 0.0) * np.maximum(yy4, 0.0))
        d5 = np.sqrt(xx5 * yy5)
        ok = pair_mask & (n4 >= 1.5) & (n5 >= 1.5) & (d4 > 1e-10) & (d5 > 1e-10)
        if not ok.any():
            return math.nan
        r4 = np.clip(xy4[ok] / d4[ok], -1.0, 1.0)
        r5 = np.clip(xy5[ok] / d5[ok], -1.0, 1.0)
        return float((r4 - r5).mean())

    obs = _eval_site_assignment(comp_site_int)
    if not math.isfinite(obs):
        return {"obs_delta": None, "perm_median": None, "perm_p_gt": None, "n_perm": 0}

    rng = np.random.default_rng(deterministic_seed(seed_key))
    perm_groups = [np.asarray(idxs, dtype=np.int64) for idxs in stratum_indices.values() if len(idxs) >= 2]
    null_vals = np.empty(n_perm, dtype=np.float64)
    for b in range(n_perm):
        s_perm = comp_site_int.copy()
        for grp in perm_groups:
            s_perm[grp] = rng.permutation(s_perm[grp])
        null_vals[b] = _eval_site_assignment(s_perm)

    fin = null_vals[np.isfinite(null_vals)]
    if len(fin) == 0:
        return {"obs_delta": obs, "perm_median": None, "perm_p_gt": None, "n_perm": 0}
    p_gt = float((int((fin >= obs - 1e-12).sum()) + 1) / (len(fin) + 1))
    return {
        "obs_delta": float(obs),
        "perm_median": float(np.median(fin)),
        "perm_ci95": [float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5))],
        "perm_p_gt": p_gt,
        "n_perm": int(len(fin)),
    }


def classify_characteristic_scale(
    scale_boot: Mapping[str, Any],
    *,
    is_cis: bool,
    alpha: float = 0.01,
    min_clusters: int = 5,
    s0_perm_p: float | None = None,
) -> dict[str, Any]:
    """Apply pre-registered characteristic scale rules from Module A outputs."""
    scales = scale_boot.get("scales", {})
    contrasts = scale_boot.get("contrasts", {})

    def _sig_pos(s_name: str) -> bool:
        rec = scales.get(s_name)
        if not rec or rec.get("r") is None or rec.get("p_gt_zero") is None:
            return False
        return rec["n_clusters"] >= min_clusters and rec["r"] > 0.0 and rec["p_gt_zero"] <= alpha

    def _sig_step(hi: str, lo: str) -> bool:
        rec = contrasts.get(f"{hi}_vs_{lo}")
        if not rec or rec.get("delta") is None or rec.get("p_boot_gt_zero") is None:
            return False
        r_hi = scales.get(hi, {})
        r_lo = scales.get(lo, {})
        if r_hi.get("n_clusters", 0) < min_clusters or r_lo.get("n_clusters", 0) < min_clusters:
            return False
        return rec["delta"] > 0.0 and rec["p_boot_gt_zero"] <= alpha

    if is_cis:
        ibd_beats = _sig_step("S0_ibd", "S0_non_ibd") and (s0_perm_p is None or s0_perm_p <= alpha)
        if _sig_pos("S0_self") and ibd_beats:
            return {"primary_scale": "S0_copy", "finest_excess": "S0_copy", "coherence_floor": _coherence_floor(scales, alpha, min_clusters)}

    ladder = ("S1", "S2", "S3", "S4", "S5")
    finest_excess = None
    for hi, lo in zip(ladder[:-1], ladder[1:]):
        if _sig_step(hi, lo):
            finest_excess = hi
            break
    floor = _coherence_floor(scales, alpha, min_clusters)

    if finest_excess == "S1" and not _sig_step("S2", "S4"):
        primary = "S1_individual"
    elif _sig_step("S2", "S3") and _sig_step("S2", "S4"):
        primary = "S2_nuclear"
    elif _sig_step("S3", "S4"):
        primary = "S3_network"
    elif _sig_step("S4", "S5"):
        primary = "S4_community"
    elif _sig_pos("S5"):
        primary = "S5_population"
    elif finest_excess is not None:
        primary = f"{finest_excess}_excess"
    elif floor is not None:
        primary = f"{floor}_floor"
    else:
        primary = "UNRESOLVED_OR_NULL"

    return {
        "primary_scale": primary,
        "finest_excess": finest_excess,
        "coherence_floor": floor,
    }


def _coherence_floor(scales: Mapping[str, Any], alpha: float, min_clusters: int) -> str | None:
    floor = None
    for s_name in ("S0_self", "S1", "S2", "S3", "S4", "S5"):
        rec = scales.get(s_name)
        if rec and rec.get("r") is not None and rec.get("p_gt_zero") is not None:
            if rec["n_clusters"] >= min_clusters and rec["r"] > 0.0 and rec["p_gt_zero"] <= alpha:
                floor = s_name
    return floor


# ---------------------------------------------------------------------------
# Exact diploid posteriors & marker-level Mendelian pedigree gene-dropping
# ---------------------------------------------------------------------------

def two_copy_diploid_posteriors(
    obs: np.ndarray,
    model: TwoCopyModel,
    state_idx: int,
    *,
    mode: str = "pseudohaploid",
) -> np.ndarray:
    """Return exact `(N, 3)` diploid dosage posteriors `[P(Z=0), P(Z=1), P(Z=2)]` for `state_idx`."""
    gamma, _ = two_copy_posterior(obs, model, model, mode=mode)
    p2 = np.clip(gamma[:, state_idx, state_idx], 0.0, 1.0)
    p_carry = np.clip(
        gamma[:, state_idx, :].sum(axis=1) + gamma[:, :, state_idx].sum(axis=1) - p2,
        0.0,
        1.0,
    )
    p1 = np.clip(p_carry - p2, 0.0, 1.0)
    p0 = np.clip(1.0 - p1 - p2, 0.0, 1.0)
    out = np.column_stack([p0, p1, p2])
    tot = np.maximum(out.sum(axis=1, keepdims=True), _EPS)
    out /= tot
    if mode == "pseudohaploid":
        unobs = ~(obs >= 0).any(axis=1)
    else:
        unobs = ~((obs >= 0) & (obs <= 2)).any(axis=1)
    if unobs.any():
        pi_k = float(model.pi[state_idx])
        out[unobs] = np.array([(1.0 - pi_k) ** 2, 2.0 * pi_k * (1.0 - pi_k), pi_k * pi_k])
    return out


def chain_diploid_posteriors(
    part_obs: list[np.ndarray],
    chain: ChainModel,
    target_states: Sequence[int],
    *,
    mode: str = "pseudohaploid",
) -> np.ndarray:
    """Return exact `(N, 3)` diploid dosage posteriors `[P(Z=0), P(Z=1), P(Z=2)]` for `target_states`."""
    length = len(part_obs)
    n = part_obs[0].shape[0]
    log_p_path = math.log(max(float(chain.part_models[0].pi[target_states[0]]), 1e-300))
    for t in range(length - 1):
        log_p_path += math.log(max(float(chain.transitions[t][target_states[t], target_states[t + 1]]), 1e-300))
    p_path = math.exp(log_p_path)

    lm_all = chain_log_marginal(part_obs, chain, chain, mode=mode)
    fixed_parts = tuple(
        TwoCopyModel(theta=m.theta[s:s + 1], pi=np.array([1.0], dtype=np.float64), error=m.error)
        for m, s in zip(chain.part_models, target_states, strict=True)
    )
    fixed_chain = ChainModel(
        part_models=fixed_parts,
        transitions=tuple(np.ones((1, 1), dtype=np.float64) for _ in range(length - 1)),
        gaps_cm=chain.gaps_cm,
    )
    log_p_e1 = log_p_path + chain_log_marginal(part_obs, fixed_chain, chain, mode=mode)
    log_p_e12 = 2.0 * log_p_path + chain_log_marginal(part_obs, fixed_chain, fixed_chain, mode=mode)

    p2 = np.clip(np.exp(log_p_e12 - lm_all), 0.0, 1.0)
    p1 = np.clip(2.0 * np.exp(log_p_e1 - lm_all) - 2.0 * p2, 0.0, 1.0)
    p0 = np.clip(1.0 - p1 - p2, 0.0, 1.0)
    out = np.column_stack([p0, p1, p2])
    tot = np.maximum(out.sum(axis=1, keepdims=True), _EPS)
    out /= tot

    if mode == "pseudohaploid":
        any_obs = np.logical_or.reduce([(obs >= 0).any(axis=1) for obs in part_obs])
    else:
        any_obs = np.logical_or.reduce([((obs >= 0) & (obs <= 2)).any(axis=1) for obs in part_obs])
    if (~any_obs).any():
        out[~any_obs] = np.array([(1.0 - p_path) ** 2, 2.0 * p_path * (1.0 - p_path), p_path * p_path])
    return out


def _sample_diploid_from_probs(probs: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Sample integer dosages in {0, 1, 2} from row probabilities `(N, 3)`."""
    u = rng.random(len(probs))
    return (u >= probs[:, 0]).astype(np.int8) + (u >= (probs[:, 0] + probs[:, 1])).astype(np.int8)


def _transmit_gamete(z_parent: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Exact Mendelian gamete draw from parental diploid dosage `z_parent in {0, 1, 2}`."""
    p_trans = 0.5 * z_parent.astype(np.float64)
    return (rng.random(len(z_parent)) < p_trans).astype(np.int8)


def _non_target_emission(model: TwoCopyModel, state_idx: int) -> np.ndarray:
    """Weighted mean error-adjusted emission across all non-target states."""
    mu = model.mu()
    mask = np.ones(model.n_states, dtype=bool)
    mask[state_idx] = False
    w = model.pi[mask]
    w_sum = float(w.sum())
    if w_sum <= 1e-12:
        return mu[0].copy()
    return (w[:, None] * mu[mask]).sum(axis=0) / w_sum


def simulate_mendelian_twocopy(
    founder_probs: np.ndarray,
    spouse_local_q: float,
    edges_topo: Sequence[tuple[int, int, int]],
    obs_masks: np.ndarray,
    model: TwoCopyModel,
    state_idx: int,
    *,
    observed_spouse_probs: Mapping[int, np.ndarray] | None = None,
    n_rep: int = 1000,
    seed_key: str = "gdrop-twocopy",
    score_nodes: Sequence[int] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Simulate exact marker-level Mendelian gene-dropping under a frozen `TwoCopyModel`.

    `founder_probs`: `(N_nodes, 3)` diploid dosage posteriors `[P(Z=0), P(Z=1), P(Z=2)]`
    for every node in a local pedigree subgraph (indexed `0..N_nodes-1`).
    `edges_topo`: topologically ordered list of `(child_idx, parent1_idx, parent2_idx)`
    where `parent2_idx == -1` denotes an unsampled or randomized local co-parent drawn
    from HWE with allele frequency `spouse_local_q`.
    `obs_masks`: `(N_nodes, M)` boolean array of actually observed markers per person.
    `observed_spouse_probs`: if supplied, maps `child_idx -> (3,)` co-parent diploid
    posterior when simulating Null 3b (`parent2_idx >= 0` uses `founder_probs[parent2_idx]`).
    `score_nodes`: subset of node indices to score and return (defaults to all `child_idx`
    in `edges_topo`).

    Returns `(sim_post, sim_minor_cnt)` each of shape `(n_rep, len(score_nodes))`.
    """
    n_nodes, m = obs_masks.shape
    targets = list(score_nodes) if score_nodes is not None else [c for c, _, _ in edges_topo]
    n_t = len(targets)
    if n_t == 0 or m == 0:
        return np.zeros((n_rep, n_t), dtype=np.float32), np.zeros((n_rep, n_t), dtype=np.int16)

    rng = np.random.default_rng(deterministic_seed(seed_key))
    mu_target = model.mu()[state_idx]
    mu_other = _non_target_emission(model, state_idx)
    q_by_z = np.vstack([
        mu_other,
        0.5 * (mu_target + mu_other),
        mu_target,
    ])  # (3, M)

    q_loc = float(np.clip(spouse_local_q, 0.0, 1.0))
    hwe_spouse = np.array([(1.0 - q_loc) ** 2, 2.0 * q_loc * (1.0 - q_loc), q_loc * q_loc], dtype=np.float64)

    # Identify founders (nodes never appearing as child_idx)
    child_set = {c for c, _, _ in edges_topo}
    z_mat = np.zeros((n_rep, n_nodes), dtype=np.int8)
    for node in range(n_nodes):
        if node not in child_set:
            probs = np.broadcast_to(founder_probs[node][None, :], (n_rep, 3))
            z_mat[:, node] = _sample_diploid_from_probs(probs, rng)

    for c_idx, p1_idx, p2_idx in edges_topo:
        g1 = _transmit_gamete(z_mat[:, p1_idx], rng)
        if p2_idx >= 0:
            g2 = _transmit_gamete(z_mat[:, p2_idx], rng)
        elif observed_spouse_probs is not None and c_idx in observed_spouse_probs:
            sp = np.broadcast_to(observed_spouse_probs[c_idx][None, :], (n_rep, 3))
            g2 = _transmit_gamete(_sample_diploid_from_probs(sp, rng), rng)
        else:
            sp = np.broadcast_to(hwe_spouse[None, :], (n_rep, 3))
            g2 = _transmit_gamete(_sample_diploid_from_probs(sp, rng), rng)
        z_mat[:, c_idx] = g1 + g2

    # Vectorized marker emission and scoring across all n_rep * n_t simulated children
    t_arr = np.asarray(targets, dtype=np.int64)
    z_flat = z_mat[:, t_arr].reshape(-1)  # (n_rep * n_t,)
    mask_rep = np.broadcast_to(obs_masks[t_arr][None, :, :], (n_rep, n_t, m)).reshape(-1, m)
    q_emit = q_by_z[z_flat]  # (n_rep * n_t, m)
    u = rng.random(q_emit.shape)
    sim_draws = np.where(mask_rep, (u < q_emit).astype(np.int8), np.int8(-1))

    post_flat = two_copy_carrier_posterior(sim_draws, model, mode="pseudohaploid")[:, state_idx - 1]
    minor_flat = (sim_draws == 1).sum(axis=1).astype(np.int16)
    return (
        post_flat.reshape(n_rep, n_t).astype(np.float32),
        minor_flat.reshape(n_rep, n_t),
    )


def simulate_mendelian_chain(
    founder_probs: np.ndarray,
    spouse_local_q: float,
    edges_topo: Sequence[tuple[int, int, int]],
    part_obs_masks: Sequence[np.ndarray],
    chain: ChainModel,
    target_states: Sequence[int],
    *,
    observed_spouse_probs: Mapping[int, np.ndarray] | None = None,
    n_rep: int = 1000,
    seed_key: str = "gdrop-chain",
    score_nodes: Sequence[int] | None = None,
    batch_reps: int = 200,
) -> np.ndarray:
    """Simulate exact marker-level Mendelian gene-dropping under a frozen `ChainModel`.

    Includes exact Haldane inter-part recombination `r_t = 0.5 * (1 - exp(-2 * gap_cm / 100))`
    along each transmitted chromosome copy between ordered parts of a `local_combination`,
    draws synthetic pseudohaploid calls strictly on each descendant's actual observed marker
    masks, and re-scores through `chain_target_posterior`.

    Returns `sim_post` of shape `(n_rep, len(score_nodes))` float32.
    """
    n_parts = len(part_obs_masks)
    n_nodes = part_obs_masks[0].shape[0]
    targets = list(score_nodes) if score_nodes is not None else [c for c, _, _ in edges_topo]
    n_t = len(targets)
    if n_t == 0:
        return np.zeros((n_rep, 0), dtype=np.float32)

    rng = np.random.default_rng(deterministic_seed(seed_key))
    recomb_r = [0.5 * (1.0 - math.exp(-2.0 * max(float(g), 0.0) / 100.0)) for g in chain.gaps_cm]

    q_by_z_part: list[np.ndarray] = []
    for m_part, s_tgt in zip(chain.part_models, target_states, strict=True):
        mu_t = m_part.mu()[s_tgt]
        mu_o = _non_target_emission(m_part, s_tgt)
        q_by_z_part.append(np.vstack([mu_o, 0.5 * (mu_t + mu_o), mu_t]))

    q_loc = float(np.clip(spouse_local_q, 0.0, 1.0))
    hwe_spouse = np.array([(1.0 - q_loc) ** 2, 2.0 * q_loc * (1.0 - q_loc), q_loc * q_loc], dtype=np.float64)
    child_set = {c for c, _, _ in edges_topo}

    # Represent each node's two chromosome copies across L parts as binary target-indicators
    # of shape (n_rep, n_nodes, 2, n_parts) in {0, 1}.
    hap = np.zeros((n_rep, n_nodes, 2, n_parts), dtype=np.int8)
    for node in range(n_nodes):
        if node not in child_set:
            probs = np.broadcast_to(founder_probs[node][None, :], (n_rep, 3))
            z = _sample_diploid_from_probs(probs, rng)
            hap[:, node, 0, :] = (z >= 1)[:, None]
            hap[:, node, 1, :] = (z == 2)[:, None]

    def _meiosis_copy(parent_haps: np.ndarray) -> np.ndarray:
        """Draw one recombinant gamete across `n_parts` from parent's two copies `(n_rep, 2, n_parts)`."""
        choose = (rng.random(n_rep) < 0.5).astype(np.int8)  # starting copy index 0 or 1
        out = np.empty((n_rep, n_parts), dtype=np.int8)
        ar = np.arange(n_rep)
        out[:, 0] = parent_haps[ar, choose, 0]
        for t in range(1, n_parts):
            flip = rng.random(n_rep) < recomb_r[t - 1]
            choose = np.where(flip, 1 - choose, choose)
            out[:, t] = parent_haps[ar, choose, t]
        return out

    for c_idx, p1_idx, p2_idx in edges_topo:
        hap[:, c_idx, 0, :] = _meiosis_copy(hap[:, p1_idx])
        if p2_idx >= 0:
            hap[:, c_idx, 1, :] = _meiosis_copy(hap[:, p2_idx])
        else:
            if observed_spouse_probs is not None and c_idx in observed_spouse_probs:
                sp = np.broadcast_to(observed_spouse_probs[c_idx][None, :], (n_rep, 3))
            else:
                sp = np.broadcast_to(hwe_spouse[None, :], (n_rep, 3))
            z2 = _sample_diploid_from_probs(sp, rng)
            sp_haps = np.zeros((n_rep, 2, n_parts), dtype=np.int8)
            sp_haps[:, 0, :] = (z2 >= 1)[:, None]
            sp_haps[:, 1, :] = (z2 == 2)[:, None]
            hap[:, c_idx, 1, :] = _meiosis_copy(sp_haps)

    # Emit pseudohaploid calls per part and score in bounded batches to keep RAM tiny
    t_arr = np.asarray(targets, dtype=np.int64)
    z_parts = hap[:, t_arr, 0, :] + hap[:, t_arr, 1, :]  # (n_rep, n_t, n_parts) in {0, 1, 2}
    out_post = np.empty((n_rep, n_t), dtype=np.float32)

    for start in range(0, n_rep, batch_reps):
        stop = min(n_rep, start + batch_reps)
        b_len = stop - start
        sim_parts: list[np.ndarray] = []
        for pt in range(n_parts):
            m_p = part_obs_masks[pt].shape[1]
            zf = z_parts[start:stop, :, pt].reshape(-1)
            mask_p = np.broadcast_to(part_obs_masks[pt][t_arr][None, :, :], (b_len, n_t, m_p)).reshape(-1, m_p)
            q_emit = q_by_z_part[pt][zf]
            u = rng.random(q_emit.shape)
            sim_parts.append(np.where(mask_p, (u < q_emit).astype(np.int8), np.int8(-1)))
        scored = chain_target_posterior(sim_parts, chain, target_states, mode="pseudohaploid")
        out_post[start:stop] = scored.reshape(b_len, n_t).astype(np.float32)

    return out_post


# ---------------------------------------------------------------------------
# Distributed subset recovery, specificity, matched controls & power gate
# ---------------------------------------------------------------------------

def distributed_case_metrics(
    child_post: np.ndarray,
    child_flag: np.ndarray,
    carried_mask: np.ndarray,
    child_excess: np.ndarray | None = None,
) -> dict[str, float]:
    """Compute binary & continuous distributed recovery metrics for one `(parent, pattern)` case.

    `child_post`: `(k, M_pat)` float posterior (`NaN` where unobserved) across `k` children.
    `child_flag`: `(k, M_pat)` bool carrier flag (`p >= 0.80` or `>= 2` minor calls).
    `carried_mask`: `(M_pat,)` bool indicating constituents carried by the focal parent (`M_u`).
    `child_excess`: optional `(k, M_pat)` `PC10`-residualized excess carrier posterior.
    """
    k = child_post.shape[0]
    cm = np.asarray(carried_mask, dtype=bool)
    ncm = ~cm
    if k == 0 or int(cm.sum()) < 2:
        return {
            "s_single": math.nan,
            "s_union": math.nan,
            "delta_dist": math.nan,
            "spec_raw": math.nan,
            "spec_single": math.nan,
            "spec_adj": math.nan,
        }

    # Binary >= 2 carried constituents recovered in single child vs sibship union
    per_child_hits = child_flag[:, cm].sum(axis=1)
    s_single = float((per_child_hits >= 2).mean())
    union_hits = int(child_flag[:, cm].any(axis=0).sum())
    s_union = 1.0 if union_hits >= 2 else 0.0
    delta_dist = s_union - s_single

    # Soft-union carrier probability per constituent: 1 - prod_c (1 - p_{c,a}) over observed children
    obs_cp = np.isfinite(child_post)
    p_clean = np.where(obs_cp, np.clip(child_post, 0.0, 1.0), 0.0)
    obs_cnt = obs_cp.sum(axis=0)
    obs_any = obs_cnt > 0
    soft_u = np.where(obs_any, 1.0 - np.prod(1.0 - p_clean, axis=0), np.nan)
    single_mean = np.where(obs_any, np.where(obs_cp, child_post, 0.0).sum(axis=0) / np.maximum(obs_cnt, 1), np.nan)

    spec_raw = math.nan
    spec_single = math.nan
    if int(ncm.sum()) >= 1:
        u_car = soft_u[cm]
        u_non = soft_u[ncm]
        if np.isfinite(u_car).any() and np.isfinite(u_non).any():
            spec_raw = float(u_car[np.isfinite(u_car)].mean() - u_non[np.isfinite(u_non)].mean())
        s_car = single_mean[cm]
        s_non = single_mean[ncm]
        if np.isfinite(s_car).any() and np.isfinite(s_non).any():
            spec_single = float(s_car[np.isfinite(s_car)].mean() - s_non[np.isfinite(s_non)].mean())

    spec_adj = math.nan
    if child_excess is not None and int(ncm.sum()) >= 1:
        # Sibship max residualized excess across children (bounded, captures distributed preservation
        # of parent-carried constituents above PC10/assay/coverage expectation vs uncarried ones)
        obs_ex = np.isfinite(child_excess)
        any_ex = obs_ex.any(axis=0)
        max_exc = np.where(any_ex, np.where(obs_ex, child_excess, -np.inf).max(axis=0), np.nan)
        e_car = max_exc[cm]
        e_non = max_exc[ncm]
        if np.isfinite(e_car).any() and np.isfinite(e_non).any():
            spec_adj = float(e_car[np.isfinite(e_car)].mean() - e_non[np.isfinite(e_non)].mean())

    return {
        "s_single": s_single,
        "s_union": s_union,
        "delta_dist": delta_dist,
        "spec_raw": spec_raw,
        "spec_single": spec_single,
        "spec_adj": spec_adj,
    }


def sample_matched_unrelated_groups(
    target_indices: Sequence[int],
    candidate_pool: np.ndarray,
    features: np.ndarray,
    *,
    n_rep: int = 1000,
    top_pool: int = 12,
    seed_key: str = "null2-match",
) -> np.ndarray:
    """Draw `n_rep` matched unrelated k-groups from `candidate_pool` without replacement per draw.

    `target_indices`: length-`k` sequence of real children indices.
    `candidate_pool`: 1D int array of disjoint held-out unrelated candidate indices.
    `features`: `(N, F)` standardized matching features (call fraction + `LOCO PC1..PC10`).

    Returns `(n_rep, k)` int64 matrix of matched unrelated individual indices.
    """
    k = len(target_indices)
    pool = np.asarray(candidate_pool, dtype=np.int64)
    if k == 0 or len(pool) < k:
        return np.empty((0, k), dtype=np.int64)

    rng = np.random.default_rng(deterministic_seed(seed_key))
    # Compute L2 distance from each target child to every candidate in pool
    t_feat = features[np.asarray(target_indices, dtype=np.int64)]  # (k, F)
    p_feat = features[pool]                                        # (P, F)
    dists = np.sqrt(((t_feat[:, None, :] - p_feat[None, :, :]) ** 2).sum(axis=2))  # (k, P)

    # Order nearest candidates per target child and sample from nearest neighborhood
    order = np.argsort(dists, axis=1)
    m_near = min(len(pool), max(top_pool, k + 4))
    out = np.empty((n_rep, k), dtype=np.int64)
    for b in range(n_rep):
        used: set[int] = set()
        for ci in range(k):
            near_cands = [int(pool[j]) for j in order[ci, :m_near] if int(pool[j]) not in used]
            if not near_cands:
                near_cands = [int(pool[j]) for j in order[ci] if int(pool[j]) not in used]
            pick = near_cands[int(rng.integers(0, len(near_cands)))]
            used.add(pick)
            out[b, ci] = pick
    return out


def aggregate_weighted_cases(
    values: np.ndarray,
    comp_ids: np.ndarray,
    *,
    equalize_components: bool = True,
) -> float:
    """Average finite case values with optional exact equal weight per connected component."""
    v = np.asarray(values, dtype=np.float64)
    c = np.asarray(comp_ids, dtype=np.int64)
    ok = np.isfinite(v)
    if not ok.any():
        return math.nan
    v_ok = v[ok]
    if not equalize_components:
        return float(v_ok.mean())
    c_ok = c[ok]
    uniq, inv, counts = np.unique(c_ok, return_inverse=True, return_counts=True)
    w = 1.0 / counts[inv].astype(np.float64)
    return float(np.dot(w, v_ok) / w.sum())


def component_bootstrap_mean(
    values: np.ndarray,
    comp_ids: np.ndarray,
    *,
    equalize_components: bool = True,
    n_boot: int = 1000,
    seed_key: str = "case-boot",
) -> dict[str, Any]:
    """Component-clustered block bootstrap for a vector of case-level values."""
    v = np.asarray(values, dtype=np.float64)
    c = np.asarray(comp_ids, dtype=np.int64)
    ok = np.isfinite(v)
    if int(ok.sum()) == 0:
        return {"mean": None, "se": None, "ci95": [None, None], "n_cases": 0, "n_components": 0}
    v_ok = v[ok]
    c_ok = c[ok]
    uniq, inv = np.unique(c_ok, return_inverse=True)
    g = len(uniq)
    comp_sums = np.bincount(inv, weights=v_ok, minlength=g)
    comp_cnts = np.bincount(inv, minlength=g).astype(np.float64)
    if equalize_components:
        comp_means = comp_sums / comp_cnts
        obs = float(comp_means.mean())
    else:
        obs = float(v_ok.mean())

    if g < 2:
        return {"mean": obs, "se": None, "ci95": [None, None], "n_cases": int(len(v_ok)), "n_components": int(g)}

    rng = np.random.default_rng(deterministic_seed(seed_key))
    bw = rng.multinomial(g, np.full(g, 1.0 / g, dtype=np.float64), size=n_boot).astype(np.float64)
    if equalize_components:
        bm = (bw @ comp_means) / float(g)
    else:
        bm = (bw @ comp_sums) / np.maximum(bw @ comp_cnts, _EPS)
    return {
        "mean": obs,
        "se": float(bm.std(ddof=1)),
        "ci95": [float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))],
        "n_cases": int(len(v_ok)),
        "n_components": int(g),
    }


def evaluate_multigen_power_gate(
    chains3: Sequence[tuple[int, int, int, int]],
    g0_carrier_counts: Sequence[int],
    p_detect_per_copy: float,
    local_q: float,
    *,
    odds_multipliers: Sequence[float] = (2.0, 3.0),
    n_trials: int = 1000,
    alpha: float = 0.05,
    seed_key: str = "multigen-power-gate",
) -> dict[str, Any]:
    """Pre-unblinding synthetic power gate for `3+`-generation reassembly (`G0>=2 -> G1<2 -> G2>=2`).

    `chains3`: list of `(comp_id, g0_idx, g1_idx, g2_idx)` for all real 3-generation chains.
    `g0_carrier_counts`: number of constituents `m0 >= 2` carried by `G0` in each qualifying
    `(chain, pattern)` transition (e.g. from observed `G0` carrier counts before looking at `G1`/`G2`!).
    `p_detect_per_copy`: empirical pseudohaploid detection probability per transmitted copy (~0.32).
    `local_q`: baseline local allele frequency of each constituent in random in-marrying spouses.

    Simulates null (random local spouses, multiplier = 1.0) vs. planted assortative spouse
    enrichment (`odds_multipliers = 2.0, 3.0`), evaluating one-sided component-equalized
    reassembly rate power at `alpha`.
    """
    n_cases = len(g0_carrier_counts)
    if n_cases == 0 or not chains3:
        return {"n_chains": len(chains3), "n_cases": 0, "n_components": 0, "passed_80pct": False, "power_by_mult": {}}

    rng = np.random.default_rng(deterministic_seed(seed_key))
    # Map each case to its chain's component ID (cycle cleanly if len differs)
    comp_arr = np.array([chains3[i % len(chains3)][0] for i in range(n_cases)], dtype=np.int64)
    uniq_c, inv_c, cnt_c = np.unique(comp_arr, return_inverse=True, return_counts=True)
    w_case = 1.0 / cnt_c[inv_c].astype(np.float64)
    w_case /= w_case.sum()
    m0_arr = np.asarray(g0_carrier_counts, dtype=np.int64)

    def _sim_rates(mult: float) -> np.ndarray:
        # Adjusted spouse carrier frequency under odds multiplier `mult`
        q0 = float(np.clip(local_q, 1e-4, 0.99))
        odds_s = mult * (q0 / (1.0 - q0))
        q_s = odds_s / (1.0 + odds_s)
        rates = np.empty(n_trials, dtype=np.float64)
        for t in range(n_trials):
            reasm = np.zeros(n_cases, dtype=np.float64)
            for i, m0 in enumerate(m0_arr):
                if m0 < 2:
                    continue
                # G0 heterozygous for m0 constituents; transmits each to G1 w.p. 0.5
                # G1 spouse 1 contributes each w.p. q_s; G1 detected if carries & sampled
                g1_from_g0 = rng.random(m0) < 0.5
                g1_from_sp1 = rng.random(m0) < q_s
                g1_has = g1_from_g0 | g1_from_sp1
                g1_det = g1_has & (rng.random(m0) < p_detect_per_copy)
                if int(g1_det.sum()) >= 2:
                    continue  # did not dissolve in G1
                # G1 transmits carried allele to G2 w.p. 0.5 (or 1.0 if homozygote)
                g1_z = g1_from_g0.astype(np.int8) + g1_from_sp1.astype(np.int8)
                g2_from_g1 = rng.random(m0) < (0.5 * g1_z)
                g2_from_sp2 = rng.random(m0) < q_s
                g2_has = g2_from_g1 | g2_from_sp2
                g2_det = g2_has & (rng.random(m0) < p_detect_per_copy)
                if int(g2_det.sum()) >= 2:
                    reasm[i] = 1.0
            rates[t] = float(np.dot(w_case, reasm))
        return rates

    null_rates = _sim_rates(1.0)
    crit = float(np.quantile(null_rates, 1.0 - alpha))
    power_by_mult: dict[str, dict[str, float]] = {}
    max_power = 0.0
    for mult in odds_multipliers:
        alt_rates = _sim_rates(float(mult))
        # Strict ">" ensures conservative power when discrete distribution has ties at crit
        pw = float((alt_rates > crit + 1e-12).mean())
        max_power = max(max_power, pw)
        power_by_mult[f"{mult:.1f}x"] = {
            "null_mean": float(null_rates.mean()),
            "crit_alpha": crit,
            "alt_mean": float(alt_rates.mean()),
            "power": pw,
        }

    return {
        "n_chains": len(chains3),
        "n_cases": int(n_cases),
        "n_components": int(len(uniq_c)),
        "alpha": float(alpha),
        "n_trials": int(n_trials),
        "passed_80pct": bool(max_power >= 0.80),
        "max_power": float(max_power),
        "power_by_mult": power_by_mult,
    }
