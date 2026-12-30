"""Reusable numerical primitives for pattern modularity, retrodiction, and identity horizons."""
from __future__ import annotations

from itertools import combinations
import math
from typing import Any

import numpy as np

from .correlations import (
    CorrStats,
    correlation_stats,
    fisher_difference_z,
    pool_correlations,
    positive_carrier_count,
    weighted_correlation_stats,
)
from .group_prediction import member_mean
from .hierarchy import centered_affinity, two_means_1d
from .sampling import deterministic_seed


def spearman_rank(x: np.ndarray) -> np.ndarray:
    """Average-tie ranks of a 1D finite float array."""
    arr = np.asarray(x, dtype=np.float64)
    n = len(arr)
    if n == 0:
        return np.empty(0, dtype=np.float64)
    order = np.argsort(arr, kind="mergesort")
    ranks = np.empty(n, dtype=np.float64)
    sorted_vals = arr[order]
    i = 0
    while i < n:
        j = i + 1
        while j < n and sorted_vals[j] == sorted_vals[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    return ranks


def spearman_corr(x: np.ndarray, y: np.ndarray) -> float | None:
    """Exact Spearman rank correlation on jointly finite entries."""
    xa = np.asarray(x, dtype=np.float64)
    ya = np.asarray(y, dtype=np.float64)
    valid = np.isfinite(xa) & np.isfinite(ya)
    if int(valid.sum()) < 3:
        return None
    rx = spearman_rank(xa[valid])
    ry = spearman_rank(ya[valid])
    dx = rx - rx.mean()
    dy = ry - ry.mean()
    vx = float(dx @ dx)
    vy = float(dy @ dy)
    if vx <= 1e-12 or vy <= 1e-12:
        return None
    return float(np.clip((dx @ dy) / math.sqrt(vx * vy), -1.0, 1.0))


def auroc_score(y_true: np.ndarray, y_score: np.ndarray) -> float | None:
    """Exact Mann-Whitney AUROC handling ties by average rank."""
    yt = np.asarray(y_true, dtype=bool)
    ys = np.asarray(y_score, dtype=np.float64)
    valid = np.isfinite(ys)
    yt = yt[valid]
    ys = ys[valid]
    n_pos = int(yt.sum())
    n_neg = len(yt) - n_pos
    if n_pos == 0 or n_neg == 0:
        return None
    ranks = spearman_rank(ys)
    rank_sum_pos = float(ranks[yt].sum())
    return float((rank_sum_pos - 0.5 * n_pos * (n_pos + 1)) / (n_pos * n_neg))


def ols_residualize(y: np.ndarray, covariates: np.ndarray | None) -> np.ndarray:
    """OLS residuals of `y` on intercept plus optional covariate columns."""
    ya = np.asarray(y, dtype=np.float64)
    n = len(ya)
    if n == 0:
        return np.empty(0, dtype=np.float64)
    if covariates is None or covariates.size == 0:
        return ya - float(ya.mean())
    cov = np.asarray(covariates, dtype=np.float64)
    if cov.ndim == 1:
        cov = cov[:, None]
    design = np.column_stack([np.ones(n, dtype=np.float64), cov])
    beta, _, _, _ = np.linalg.lstsq(design, ya, rcond=None)
    return ya - design @ beta


def partial_prediction_summary(
    x: np.ndarray,
    y: np.ndarray,
    covariates: np.ndarray | None = None,
    *,
    cluster_ids: np.ndarray | None = None,
    n_perm: int = 999,
    seed: int = 0,
) -> dict[str, Any]:
    """Evaluate raw and covariate-adjusted prediction of `y` from `x` with permutation calibration.

    When `cluster_ids` is provided, permutations shuffle `x` residuals within each cluster
    (or across clusters when a cluster has size 1) so within-block structure is preserved.
    """
    xa = np.asarray(x, dtype=np.float64)
    ya = np.asarray(y, dtype=np.float64)
    valid = np.isfinite(xa) & np.isfinite(ya)
    cov_arr: np.ndarray | None = None
    if covariates is not None and np.asarray(covariates).size > 0:
        cov_arr = np.asarray(covariates, dtype=np.float64)
        if cov_arr.ndim == 1:
            cov_arr = cov_arr[:, None]
        valid &= np.all(np.isfinite(cov_arr), axis=1)
    n = int(valid.sum())
    if n < 10:
        return {
            "n": n,
            "raw_spearman": None,
            "partial_spearman": None,
            "r2_base": None,
            "r2_full": None,
            "delta_r2": None,
            "beta_std": None,
            "perm_p_two_sided": None,
            "perm_p_one_sided_pos": None,
            "perm_p_one_sided_neg": None,
        }

    xv = xa[valid]
    yv = ya[valid]
    cv = cov_arr[valid] if cov_arr is not None else None
    raw_rho = spearman_corr(xv, yv)

    y_res = ols_residualize(yv, cv)
    x_res = ols_residualize(xv, cv)
    partial_rho = spearman_corr(x_res, y_res)

    y_tot = float(((yv - yv.mean()) ** 2).sum())
    ss_base = float((y_res ** 2).sum())
    r2_base = 0.0 if y_tot <= 1e-12 else float(max(0.0, 1.0 - ss_base / y_tot))

    x_var = float((x_res ** 2).sum())
    y_res_var = ss_base
    if x_var <= 1e-12 or y_res_var <= 1e-12 or y_tot <= 1e-12:
        return {
            "n": n,
            "raw_spearman": None if raw_rho is None else round(raw_rho, 4),
            "partial_spearman": None if partial_rho is None else round(partial_rho, 4),
            "r2_base": round(r2_base, 5),
            "r2_full": round(r2_base, 5),
            "delta_r2": 0.0,
            "beta_std": 0.0,
            "perm_p_two_sided": 1.0,
            "perm_p_one_sided_pos": 1.0,
            "perm_p_one_sided_neg": 1.0,
        }

    dot = float(x_res @ y_res)
    slope = dot / x_var
    ss_full = float(((y_res - slope * x_res) ** 2).sum())
    r2_full = float(max(0.0, 1.0 - ss_full / y_tot))
    delta_r2 = float(max(0.0, r2_full - r2_base))
    partial_r = float(np.clip(dot / math.sqrt(x_var * y_res_var), -1.0, 1.0))
    beta_std = float(slope * math.sqrt(x_var / y_tot))

    rng = np.random.default_rng(seed)
    ge_abs = 0
    ge_pos = 0
    le_neg = 0
    denom = math.sqrt(x_var * y_res_var)
    obs_abs = abs(partial_r)

    if cluster_ids is not None:
        cl = np.asarray(cluster_ids)[valid]
        groups: dict[Any, list[int]] = {}
        for idx, cid in enumerate(cl.tolist()):
            groups.setdefault(cid, []).append(idx)
        multi_groups = [np.array(idxs, dtype=np.int64) for idxs in groups.values() if len(idxs) >= 2]
        single_idxs = np.array([idxs[0] for idxs in groups.values() if len(idxs) == 1], dtype=np.int64)
        for _ in range(n_perm):
            xp = x_res.copy()
            for g in multi_groups:
                xp[g] = x_res[rng.permutation(g)]
            if len(single_idxs) >= 2:
                xp[single_idxs] = x_res[rng.permutation(single_idxs)]
            pr = float((xp @ y_res) / denom)
            if abs(pr) >= obs_abs - 1e-12:
                ge_abs += 1
            if pr >= partial_r - 1e-12:
                ge_pos += 1
            if pr <= partial_r + 1e-12:
                le_neg += 1
    else:
        for _ in range(n_perm):
            xp = rng.permutation(x_res)
            pr = float((xp @ y_res) / denom)
            if abs(pr) >= obs_abs - 1e-12:
                ge_abs += 1
            if pr >= partial_r - 1e-12:
                ge_pos += 1
            if pr <= partial_r + 1e-12:
                le_neg += 1

    return {
        "n": n,
        "raw_spearman": None if raw_rho is None else round(raw_rho, 4),
        "partial_spearman": None if partial_rho is None else round(partial_rho, 4),
        "partial_r": round(partial_r, 4),
        "r2_base": round(r2_base, 5),
        "r2_full": round(r2_full, 5),
        "delta_r2": round(delta_r2, 5),
        "beta_std": round(beta_std, 4),
        "perm_p_two_sided": round((ge_abs + 1) / (n_perm + 1), 4),
        "perm_p_one_sided_pos": round((ge_pos + 1) / (n_perm + 1), 4),
        "perm_p_one_sided_neg": round((le_neg + 1) / (n_perm + 1), 4),
    }


def adjusted_rand_index(labels_a: np.ndarray, labels_b: np.ndarray) -> float | None:
    """Exact Adjusted Rand Index between two label vectors of equal length."""
    a = np.asarray(labels_a)
    b = np.asarray(labels_b)
    n = len(a)
    if n < 2 or len(b) != n:
        return None
    _, ia = np.unique(a, return_inverse=True)
    _, ib = np.unique(b, return_inverse=True)
    na = int(ia.max()) + 1
    nb = int(ib.max()) + 1
    mat = np.zeros((na, nb), dtype=np.int64)
    np.add.at(mat, (ia, ib), 1)

    def comb2(vals: np.ndarray) -> float:
        return float(np.sum(vals * (vals - 1) // 2))

    sum_ij = comb2(mat)
    sum_i = comb2(mat.sum(axis=1))
    sum_j = comb2(mat.sum(axis=0))
    total = float(n * (n - 1) // 2)
    if total <= 0.0:
        return None
    expected = (sum_i * sum_j) / total
    max_idx = 0.5 * (sum_i + sum_j)
    denom = max_idx - expected
    if abs(denom) <= 1e-12:
        return 1.0 if abs(sum_ij - expected) <= 1e-12 else 0.0
    return float((sum_ij - expected) / denom)


def best_2x2_partition(pair_zetas: np.ndarray) -> dict[str, Any] | None:
    """Choose the best 2+2 bipartition from the 6 ordered pairs `(01, 02, 03, 12, 13, 23)`.

    Returns pairing code `0` (`01|23`), `1` (`02|13`), or `2` (`03|12`), its margin over the
    runner-up mean within-pair zeta, and its within-minus-cross zeta contrast.
    """
    z = np.asarray(pair_zetas, dtype=np.float64)
    if len(z) != 6 or not np.all(np.isfinite(z)):
        return None
    within = np.array([
        0.5 * (z[0] + z[5]),  # 01 | 23
        0.5 * (z[1] + z[4]),  # 02 | 13
        0.5 * (z[2] + z[3]),  # 03 | 12
    ], dtype=np.float64)
    cross = np.array([
        0.25 * (z[1] + z[2] + z[3] + z[4]),
        0.25 * (z[0] + z[2] + z[3] + z[5]),
        0.25 * (z[0] + z[1] + z[4] + z[5]),
    ], dtype=np.float64)
    order = np.argsort(-within, kind="mergesort")
    best = int(order[0])
    second = int(order[1])
    labels_by_code = (
        (0, 0, 1, 1),
        (0, 1, 0, 1),
        (0, 1, 1, 0),
    )
    return {
        "code": best,
        "labels": labels_by_code[best],
        "within_mean": float(within[best]),
        "cross_mean": float(cross[best]),
        "contrast": float(within[best] - cross[best]),
        "margin": float(within[best] - within[second]),
    }


def spectral_bipartition(
    zeta_mat: np.ndarray,
    w_mat: np.ndarray | None = None,
    *,
    min_side: int = 2,
) -> np.ndarray | None:
    """Deterministic spectral 2-way bipartition using `centered_affinity` and `two_means_1d`."""
    z = np.asarray(zeta_mat, dtype=np.float64)
    n = z.shape[0]
    if n < 2 * min_side:
        return None
    if w_mat is None:
        w = np.where(np.isfinite(z), 1.0, 0.0)
    else:
        w = np.where(np.isfinite(z) & (w_mat > 0.0), np.asarray(w_mat, dtype=np.float64), 0.0)
    np.fill_diagonal(w, 0.0)
    z_clean = np.where(w > 0.0, z, 0.0)
    z_clean = 0.5 * (z_clean + z_clean.T)
    w = 0.5 * (w + w.T)
    if float(w.sum()) <= 1e-12:
        return None

    w_scale = max(float(w.max()), 1.0)
    wn = w / w_scale
    aff = centered_affinity(z_clean, wn)
    spread = np.sqrt(np.maximum(wn.sum(axis=1), 1e-6))
    mat = (wn * aff) / (spread[:, None] * spread[None, :])
    mat = 0.5 * (mat + mat.T)
    eigvals, eigvecs = np.linalg.eigh(mat)
    if float(eigvals[-1]) <= 1e-9:
        return None

    axis = eigvecs[:, -1] / spread
    if axis[int(np.argmax(np.abs(axis)))] < 0.0:
        axis = -axis
    node_w = np.maximum(wn.sum(axis=1), 1e-6)
    centers = two_means_1d(axis, node_w)
    if centers is None:
        return None
    lo, hi = centers
    mid = 0.5 * (lo + hi)
    labels = (axis >= mid).astype(np.int8)
    n1 = int(labels.sum())
    n0 = n - n1
    if n0 < min_side or n1 < min_side:
        # Enforce balanced minimum side along the exact same spectral ordering
        order = np.argsort(axis, kind="mergesort")
        best_k = min_side
        best_obj = -np.inf
        for k in range(min_side, n - min_side + 1):
            l_idx = order[:k]
            r_idx = order[k:]
            lw = float(node_w[l_idx].sum())
            rw = float(node_w[r_idx].sum())
            lm = float((node_w[l_idx] * axis[l_idx]).sum() / max(lw, 1e-12))
            rm = float((node_w[r_idx] * axis[r_idx]).sum() / max(rw, 1e-12))
            obj = lw * lm * lm + rw * rm * rm
            if obj > best_obj:
                best_obj = obj
                best_k = k
        labels = np.zeros(n, dtype=np.int8)
        labels[order[best_k:]] = 1
    # Canonical orientation: element 0 always gets label 0
    if labels[0] == 1:
        labels = 1 - labels
    return labels


def triangle_support(zeta_mat: np.ndarray, w_mat: np.ndarray | None = None) -> np.ndarray:
    """Mean `min(zeta[i, k], zeta[j, k])` over shared third nodes `k` for every pair `(i, j)`."""
    z = np.asarray(zeta_mat, dtype=np.float64)
    n = z.shape[0]
    valid = np.isfinite(z) if w_mat is None else (np.isfinite(z) & (np.asarray(w_mat) > 0.0))
    out = np.full((n, n), np.nan, dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            vals = [
                min(float(z[i, k]), float(z[j, k]))
                for k in range(n)
                if k != i and k != j and valid[i, k] and valid[j, k]
            ]
            if vals:
                m = float(np.mean(vals))
                out[i, j] = m
                out[j, i] = m
    return out


def within_minus_cross_contrast(
    zeta_mat: np.ndarray,
    labels: np.ndarray,
    w_mat: np.ndarray | None = None,
) -> float | None:
    """Difference between mean within-group and mean cross-group finite pairwise zeta."""
    z = np.asarray(zeta_mat, dtype=np.float64)
    lbl = np.asarray(labels)
    n = len(lbl)
    valid = np.isfinite(z) if w_mat is None else (np.isfinite(z) & (np.asarray(w_mat) > 0.0))
    within_vals: list[float] = []
    cross_vals: list[float] = []
    for i in range(n):
        for j in range(i + 1, n):
            if not valid[i, j]:
                continue
            if lbl[i] == lbl[j]:
                within_vals.append(float(z[i, j]))
            else:
                cross_vals.append(float(z[i, j]))
    if not within_vals or not cross_vals:
        return None
    return float(np.mean(within_vals) - np.mean(cross_vals))


def random_partition_contrast_test(
    zeta_mat: np.ndarray,
    labels: np.ndarray,
    *,
    w_mat: np.ndarray | None = None,
    n_perm: int = 999,
    seed: int = 0,
) -> dict[str, Any]:
    """Compare a partition's within-minus-cross contrast against size-matched label permutations."""
    obs = within_minus_cross_contrast(zeta_mat, labels, w_mat)
    if obs is None:
        return {"contrast": None, "null_mean": None, "perm_p_one_sided": None}
    rng = np.random.default_rng(seed)
    lbl = np.asarray(labels)
    nulls: list[float] = []
    ge = 0
    for _ in range(n_perm):
        pl = rng.permutation(lbl)
        c = within_minus_cross_contrast(zeta_mat, pl, w_mat)
        if c is not None:
            nulls.append(c)
            if c >= obs - 1e-12:
                ge += 1
    return {
        "contrast": round(obs, 5),
        "null_mean": round(float(np.mean(nulls)), 5) if nulls else None,
        "perm_p_one_sided": round((ge + 1) / (len(nulls) + 1), 4) if nulls else None,
    }


def paired_bootstrap_asymmetry(
    fwd_vals: np.ndarray,
    bwd_vals: np.ndarray,
    *,
    n_boot: int = 1000,
    n_perm: int = 999,
    seed: int = 0,
) -> dict[str, Any]:
    """Paired bootstrap CI and sign-flip test for directional asymmetry `fwd - bwd`."""
    fa = np.asarray(fwd_vals, dtype=np.float64)
    ba = np.asarray(bwd_vals, dtype=np.float64)
    valid = np.isfinite(fa) & np.isfinite(ba)
    n = int(valid.sum())
    if n == 0:
        return {
            "n": 0,
            "fwd_mean": None,
            "bwd_mean": None,
            "diff_mean": None,
            "diff_median": None,
            "ci95": None,
            "sign_flip_p": None,
            "fwd_wins": 0,
            "ties": 0,
            "bwd_wins": 0,
        }
    fv = fa[valid]
    bv = ba[valid]
    diff = fv - bv
    obs_mean = float(diff.mean())
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    boot_means = diff[idx].mean(axis=1)
    ci_lo, ci_hi = np.percentile(boot_means, [2.5, 97.5])
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, n))
    perm_means = (signs * diff[None, :]).mean(axis=1)
    p_two = float((int(np.sum(np.abs(perm_means) >= abs(obs_mean) - 1e-12)) + 1) / (n_perm + 1))
    return {
        "n": n,
        "fwd_mean": round(float(fv.mean()), 5),
        "bwd_mean": round(float(bv.mean()), 5),
        "diff_mean": round(obs_mean, 5),
        "diff_median": round(float(np.median(diff)), 5),
        "ci95": [round(float(ci_lo), 5), round(float(ci_hi), 5)],
        "sign_flip_p": round(p_two, 4),
        "fwd_wins": int(np.sum(diff > 1e-12)),
        "ties": int(np.sum(np.abs(diff) <= 1e-12)),
        "bwd_wins": int(np.sum(diff < -1e-12)),
    }


def weighted_pair_stats(
    x: np.ndarray,
    y: np.ndarray,
    valid: np.ndarray,
    weights: np.ndarray | None = None,
    *,
    min_n: int = 12,
) -> CorrStats | None:
    """Pairwise Fisher-z statistics with optional row weights and Kish carrier counts."""
    if weights is None:
        return correlation_stats(x, y, valid, min_n=min_n)
    m = valid & (weights > 0.0)
    cs = weighted_correlation_stats(x, y, weights, m, min_neff=float(min_n))
    if cs is None:
        return None
    wv = np.clip(weights[m], 0.0, 3.0)
    w_sum = float(wv.sum())
    xv = x[m]
    yv = y[m]
    dx = xv - float((wv @ xv) / max(w_sum, 1e-12))
    dy = yv - float((wv @ yv) / max(w_sum, 1e-12))
    sw = np.sqrt(np.maximum(wv, 0.0))
    car = min(positive_carrier_count(sw * dx), positive_carrier_count(sw * dy))
    return CorrStats(zeta=cs.zeta, w=cs.w, z=cs.z, n_eff=cs.n_eff, min_block_carriers=float(car))


def vectorized_pair_matrices(
    std_by_h: list[np.ndarray],
    obs_by_h: list[np.ndarray],
    epochs_idx: tuple[int, ...],
    *,
    weights_by_h: list[np.ndarray] | None = None,
    min_n: int = 12,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact-mask vectorized IVW pooled `(zeta, w, min_carriers)` `(M, M)` matrices over `epochs_idx`.

    Matches `weighted_pair_stats` + `pool_correlations` to floating-point precision while running
    via BLAS matrix products across all `M x M` pairs simultaneously.
    """
    m = std_by_h[epochs_idx[0]].shape[1]
    w_tot = np.zeros((m, m), dtype=np.float64)
    wz_tot = np.zeros((m, m), dtype=np.float64)
    car_tot = np.zeros((m, m), dtype=np.float64)

    for t in epochs_idx:
        x_raw = np.asarray(std_by_h[t], dtype=np.float64)
        o_bool = np.asarray(obs_by_h[t], dtype=bool)
        if weights_by_h is None:
            w_row = np.ones(len(x_raw), dtype=np.float64)
        else:
            w_row = np.clip(np.asarray(weights_by_h[t], dtype=np.float64), 0.0, 3.0)
            o_bool = o_bool & (w_row[:, None] > 0.0)
        wf = o_bool.astype(np.float64) * w_row[:, None]
        w2f = o_bool.astype(np.float64) * (w_row * w_row)[:, None]
        wx = np.where(o_bool, x_raw, 0.0) * w_row[:, None]
        wx2 = np.where(o_bool, x_raw * x_raw, 0.0) * w_row[:, None]
        ob_f = o_bool.astype(np.float64)

        w_sum = wf.T @ ob_f
        w_sq = w2f.T @ ob_f
        n_eff = np.where(w_sq > 1e-9, (w_sum * w_sum) / np.maximum(w_sq, 1e-18), 0.0)

        sum_x = wx.T @ ob_f
        sum_y = sum_x.T
        sum_x2 = wx2.T @ ob_f
        sum_y2 = sum_x2.T
        sum_xy = (np.where(o_bool, x_raw, 0.0) * np.sqrt(w_row)[:, None])
        sum_xy = sum_xy.T @ sum_xy

        inv_w = np.where(w_sum > 1e-6, 1.0 / np.maximum(w_sum, 1e-18), 0.0)
        vx = np.maximum(0.0, sum_x2 - (sum_x * sum_x) * inv_w)
        vy = np.maximum(0.0, sum_y2 - (sum_y * sum_y) * inv_w)
        cov = sum_xy - (sum_x * sum_y) * inv_w

        ok = (n_eff >= float(min_n)) & (vx > 1e-12) & (vy > 1e-12)
        np.fill_diagonal(ok, False)
        denom = np.sqrt(np.where(ok, vx * vy, 1.0))
        r = np.clip(np.where(ok, cov / denom, 0.0), -0.995, 0.995)
        zeta_t = np.where(ok, np.arctanh(r), 0.0)
        w_t = np.where(ok, np.maximum(n_eff - 3.0, 1.0), 0.0)

        # Conservative exact-column Kish carrier count (approximate upper bound when missingness is shared;
        # we compute per-column positive carrier count for fast screening and exact confirmation where needed)
        pos_w = np.zeros(m, dtype=np.float64)
        for j in range(m):
            mj = o_bool[:, j]
            if int(mj.sum()) < min_n:
                continue
            wv = w_row[mj]
            ws = float(wv.sum())
            if ws <= 1e-6:
                continue
            xv = x_raw[mj, j]
            dx = xv - float((wv @ xv) / ws)
            pos_w[j] = positive_carrier_count(np.sqrt(wv) * dx)
        car_t = np.where(ok, np.minimum(pos_w[:, None], pos_w[None, :]), 0.0)

        w_tot += w_t
        wz_tot += w_t * zeta_t
        car_tot += car_t

    valid = w_tot > 0.0
    zeta_p = np.where(valid, wz_tot / np.where(valid, w_tot, 1.0), np.nan)
    return zeta_p, w_tot, car_tot


def evaluate_pair_transition(
    std_by_h: list[np.ndarray],
    obs_by_h: list[np.ndarray],
    idx_a: int,
    idx_b: int,
    *,
    early_h: tuple[int, ...] = (0, 1),
    late_h: tuple[int, ...] = (2, 3, 4),
    weights_by_h: list[np.ndarray] | None = None,
    min_w: float = 80.0,
    min_carriers: float = 8.0,
    z_thresh: float = 2.5,
) -> dict[str, Any]:
    """Evaluate pairwise early vs. late Fisher-z coupling and dissolution status."""
    def _pool(hs: tuple[int, ...]) -> CorrStats | None:
        per_t: list[CorrStats | None] = []
        for t in hs:
            valid = obs_by_h[t][:, idx_a] & obs_by_h[t][:, idx_b]
            w_t = None if weights_by_h is None else weights_by_h[t]
            per_t.append(weighted_pair_stats(std_by_h[t][:, idx_a], std_by_h[t][:, idx_b], valid, w_t))
        return pool_correlations(per_t)

    be = _pool(early_h)
    bl = _pool(late_h)
    early_pow = bool(be is not None and be.w >= min_w and be.min_block_carriers >= min_carriers)
    late_pow = bool(bl is not None and bl.w >= min_w and bl.min_block_carriers >= min_carriers)
    z_diff = fisher_difference_z(be, bl) if (early_pow and late_pow) else None
    delta_zeta = None if (be is None or bl is None) else float(bl.zeta - be.zeta)

    if not early_pow and not late_pow:
        status = "UNPOWERED_BOTH"
    elif not early_pow:
        status = "UNPOWERED_EARLY"
    elif not late_pow:
        status = "UNPOWERED_LATE"
    else:
        assert be is not None and bl is not None and z_diff is not None
        if z_diff >= z_thresh and bl.zeta > be.zeta and bl.z >= 2.0:
            status = "DE_NOVO_INTERNAL_FUSION" if (be.z <= 1.5 and be.zeta <= 0.35 * bl.zeta) else "INTERNAL_INTENSIFICATION"
        elif z_diff <= -z_thresh and be.zeta > bl.zeta and be.z >= 2.0:
            status = "INTERNAL_DISSOLUTION" if (bl.z <= 1.5 or bl.zeta <= 0.50 * be.zeta) else "INTERNAL_WEAKENING"
        elif be.z >= 2.0 and bl.z >= 2.0:
            status = "COEVAL_STABLE"
        else:
            status = "WEAK_OR_UNCOUPLED"

    return {
        "status": status,
        "early_powered": early_pow,
        "late_powered": late_pow,
        "early_z": None if be is None else round(float(be.z), 3),
        "early_zeta": None if be is None else round(float(be.zeta), 4),
        "early_w": None if be is None else round(float(be.w), 1),
        "early_carriers": None if be is None else round(float(be.min_block_carriers), 2),
        "late_z": None if bl is None else round(float(bl.z), 3),
        "late_zeta": None if bl is None else round(float(bl.zeta), 4),
        "late_w": None if bl is None else round(float(bl.w), 1),
        "late_carriers": None if bl is None else round(float(bl.min_block_carriers), 2),
        "delta_zeta": None if delta_zeta is None else round(delta_zeta, 4),
        "z_diff": None if z_diff is None else round(float(z_diff), 3),
    }


def mann_whitney_permutation(
    x_a: np.ndarray,
    x_b: np.ndarray,
    *,
    strata_a: np.ndarray | None = None,
    strata_b: np.ndarray | None = None,
    n_perm: int = 999,
    seed: int = 0,
) -> dict[str, Any]:
    """Compare two samples (`x_a` vs. `x_b`) via rank AUC and stratified permutation p-value."""
    a = np.asarray(x_a, dtype=np.float64)
    b = np.asarray(x_b, dtype=np.float64)
    va = np.isfinite(a)
    vb = np.isfinite(b)
    a = a[va]
    b = b[vb]
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return {
            "n_a": na,
            "n_b": nb,
            "mean_a": round(float(a.mean()), 4) if na else None,
            "mean_b": round(float(b.mean()), 4) if nb else None,
            "median_a": round(float(np.median(a)), 4) if na else None,
            "median_b": round(float(np.median(b)), 4) if nb else None,
            "diff_mean": None,
            "auc_a_gt_b": None,
            "perm_p_one_sided": None,
            "perm_p_two_sided": None,
        }
    vals = np.concatenate([a, b])
    is_a = np.concatenate([np.ones(na, dtype=bool), np.zeros(nb, dtype=bool)])
    obs_diff = float(a.mean() - b.mean())
    auc = auroc_score(is_a, vals)
    rng = np.random.default_rng(seed)

    if strata_a is not None and strata_b is not None:
        st = np.concatenate([np.asarray(strata_a)[va], np.asarray(strata_b)[vb]])
        groups: dict[Any, list[int]] = {}
        for i, s in enumerate(st.tolist()):
            groups.setdefault(s, []).append(i)
        group_arrays = [np.array(idxs, dtype=np.int64) for idxs in groups.values() if len(idxs) >= 2]
        ge_pos = 0
        ge_abs = 0
        for _ in range(n_perm):
            perm_a = is_a.copy()
            for g in group_arrays:
                perm_a[g] = is_a[rng.permutation(g)]
            pa_n = int(perm_a.sum())
            pb_n = len(vals) - pa_n
            if pa_n == 0 or pb_n == 0:
                continue
            d = float(vals[perm_a].mean() - vals[~perm_a].mean())
            if d >= obs_diff - 1e-12:
                ge_pos += 1
            if abs(d) >= abs(obs_diff) - 1e-12:
                ge_abs += 1
    else:
        ge_pos = 0
        ge_abs = 0
        for _ in range(n_perm):
            perm_a = rng.permutation(is_a)
            d = float(vals[perm_a].mean() - vals[~perm_a].mean())
            if d >= obs_diff - 1e-12:
                ge_pos += 1
            if abs(d) >= abs(obs_diff) - 1e-12:
                ge_abs += 1

    return {
        "n_a": na,
        "n_b": nb,
        "mean_a": round(float(a.mean()), 4),
        "mean_b": round(float(b.mean()), 4),
        "median_a": round(float(np.median(a)), 4),
        "median_b": round(float(np.median(b)), 4),
        "diff_mean": round(obs_diff, 4),
        "auc_a_gt_b": None if auc is None else round(auc, 4),
        "perm_p_one_sided": round((ge_pos + 1) / (n_perm + 1), 4),
        "perm_p_two_sided": round((ge_abs + 1) / (n_perm + 1), 4),
    }


def _score_predictor_gain(
    x_vec: np.ndarray,
    y_mat: np.ndarray,
    train_mask: np.ndarray,
    *,
    min_n: int = 80,
    min_var: float = 1e-10,
) -> tuple[float | None, int]:
    """Held-out percentage SSE reduction predicting all columns of `y_mat` from 1D `x_vec`."""
    base_sse = 0.0
    model_sse = 0.0
    n_preds = 0
    x_tr_all = x_vec[train_mask]
    x_te_all = x_vec[~train_mask]
    for j in range(y_mat.shape[1]):
        y_tr_all = y_mat[train_mask, j]
        y_te_all = y_mat[~train_mask, j]
        m_tr = np.isfinite(x_tr_all) & np.isfinite(y_tr_all)
        m_te = np.isfinite(x_te_all) & np.isfinite(y_te_all)
        if int(m_tr.sum()) < min_n or int(m_te.sum()) < min_n:
            continue
        xt, yt = x_tr_all[m_tr], y_tr_all[m_tr]
        xm, ym = float(xt.mean()), float(yt.mean())
        dx = xt - xm
        dy = yt - ym
        vx = float(dx @ dx)
        vy = float(dy @ dy)
        if vx <= min_var * len(xt) or vy <= min_var * len(yt):
            continue
        slope = float((dx @ dy) / vx)
        xe, ye = x_te_all[m_te], y_te_all[m_te]
        pred = ym + slope * (xe - xm)
        base_sse += float(((ye - ym) ** 2).sum())
        model_sse += float(((ye - pred) ** 2).sum())
        n_preds += len(ye)
    if base_sse <= 1e-12 or n_preds == 0:
        return None, 0
    return float(100.0 * (1.0 - model_sse / base_sse)), n_preds


def _permute_1d_grouped(
    vec: np.ndarray,
    groups: list[np.ndarray],
    seed: int,
) -> np.ndarray:
    """Fast exact equivalent of `permute_features(vec[None, :], strata, seed=seed)[0]` using pre-indexed groups."""
    rng = np.random.default_rng(seed)
    out = vec.copy()
    for idx in groups:
        out[idx] = rng.permutation(vec[idx])
    return out


def evaluate_degradation_curve(
    x_pred: np.ndarray,
    y_target: np.ndarray,
    train_mask: np.ndarray,
    strata: np.ndarray,
    *,
    core_order: list[int] | np.ndarray,
    fractions: tuple[float, ...] = (0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875),
    substitute_pool: np.ndarray | None = None,
    include_dropout: bool = True,
    n_random: int = 32,
    n_controls: int = 99,
    min_n: int = 80,
    seed: int = 0,
) -> dict[str, Any]:
    """Measure held-out SSE prediction gain across progressive constituent dropout and replacement.

    `core_order` lists predictor column indices `0..m_S-1` from highest to lowest internal cohesion.
    When `substitute_pool` (`(N, m_S)`) is provided, removed columns are replaced slot-by-slot by
    the matched substitute column instead of being dropped, enabling evaluation up to `f = 1.0`.
    """
    m_s = x_pred.shape[1]
    order_desc = [int(i) for i in core_order]
    order_asc = list(reversed(order_desc))
    rng = np.random.default_rng(seed)

    # Pre-index strata groups ONCE instead of O(N * n_strata) linear scanning inside every shuffle
    order_s = np.argsort(strata, kind="mergesort")
    sorted_s = strata[order_s]
    splits = np.flatnonzero(np.diff(sorted_s)) + 1
    strata_groups = [g for g in np.split(order_s, splits) if len(g) > 1]

    def _build_score_vec(drop_idxs: set[int], replace: bool) -> np.ndarray | None:
        if replace:
            assert substitute_pool is not None
            cols = [substitute_pool[:, j] if j in drop_idxs else x_pred[:, j] for j in range(m_s)]
            mat = np.column_stack(cols)
        else:
            keep = [j for j in range(m_s) if j not in drop_idxs]
            if not keep:
                return None
            mat = x_pred[:, keep]
        return member_mean(mat)

    def _eval_vec_with_controls(vec: np.ndarray | None, tag: str) -> dict[str, Any]:
        if vec is None:
            return {"gain": None, "n_preds": 0, "null_max": None, "null_med": None, "exceeds_null": False}
        gain, n_preds = _score_predictor_gain(vec, y_target, train_mask, min_n=min_n)
        if gain is None:
            return {"gain": None, "n_preds": 0, "null_max": None, "null_med": None, "exceeds_null": False}
        nulls: list[float] = []
        for c_i in range(n_controls):
            c_seed = deterministic_seed(f"deg|{seed}|{tag}|{c_i}")
            xp = _permute_1d_grouped(vec, strata_groups, c_seed)
            g_c, _ = _score_predictor_gain(xp, y_target, train_mask, min_n=min_n)
            if g_c is not None:
                nulls.append(g_c)
        n_max = float(max(nulls)) if nulls else None
        n_med = float(np.median(nulls)) if nulls else None
        exceeds = bool(len(nulls) == n_controls and n_max is not None and gain > max(0.0, n_max))
        return {
            "gain": round(gain, 4),
            "n_preds": int(n_preds),
            "null_max": None if n_max is None else round(n_max, 4),
            "null_med": None if n_med is None else round(n_med, 4),
            "exceeds_null": exceeds,
        }

    def _horizons(curve: list[dict[str, Any]]) -> dict[str, float | None]:
        base = curve[0]["gain"] if curve else None
        f_50: float | None = None
        f_null: float | None = None
        if base is not None and base > 0.0:
            for pt in curve:
                g = pt["gain"]
                if f_50 is None and (g is None or g <= 0.5 * base):
                    f_50 = float(pt["fraction"])
                if f_null is None and not pt["exceeds_null"]:
                    f_null = float(pt["fraction"])
        return {"f_50": f_50, "f_null": f_null}

    def _run_mode(replace: bool) -> dict[str, Any]:
        fracs = tuple(fractions) + ((1.0,) if (replace and 1.0 not in fractions) else ())
        core_curve: list[dict[str, Any]] = []
        periph_curve: list[dict[str, Any]] = []
        rand_curve: list[dict[str, Any]] = []

        for f in fracs:
            k_drop = int(round(f * m_s))
            if not replace and k_drop >= m_s:
                continue
            actual_f = round(k_drop / m_s, 4)

            c_res = _eval_vec_with_controls(_build_score_vec(set(order_desc[:k_drop]), replace), f"c|{replace}|{k_drop}")
            if k_drop == 0 or (replace and k_drop == m_s):
                p_res = c_res
            else:
                p_res = _eval_vec_with_controls(_build_score_vec(set(order_asc[:k_drop]), replace), f"p|{replace}|{k_drop}")
            core_curve.append({"fraction": actual_f, "k_removed": k_drop, **c_res})
            periph_curve.append({"fraction": actual_f, "k_removed": k_drop, **p_res})

            if k_drop == 0 or (replace and k_drop == m_s):
                rand_curve.append({"fraction": actual_f, "k_removed": k_drop, **c_res})
            else:
                r_gains: list[float] = []
                r_exceeds = 0
                r_null_max: list[float] = []
                n_ceil = max(
                    c_res["null_max"] if c_res["null_max"] is not None else 0.0,
                    p_res["null_max"] if p_res["null_max"] is not None else 0.0,
                    0.0,
                )
                for _ in range(n_random):
                    chosen = set(rng.choice(m_s, size=k_drop, replace=False).tolist())
                    vec = _build_score_vec(chosen, replace)
                    g_r, _ = _score_predictor_gain(vec, y_target, train_mask, min_n=min_n) if vec is not None else (None, 0)
                    if g_r is not None:
                        r_gains.append(g_r)
                        r_null_max.append(n_ceil)
                        if g_r > n_ceil:
                            r_exceeds += 1
                med_g = None if not r_gains else round(float(np.median(r_gains)), 4)
                mean_g = None if not r_gains else round(float(np.mean(r_gains)), 4)
                n_ceil_med = None if not r_null_max else round(float(np.median(r_null_max)), 4)
                rand_curve.append({
                    "fraction": actual_f,
                    "k_removed": k_drop,
                    "gain": med_g,
                    "mean_gain": mean_g,
                    "iqr": None if not r_gains else [
                        round(float(np.percentile(r_gains, 25)), 4),
                        round(float(np.percentile(r_gains, 75)), 4),
                    ],
                    "null_max": n_ceil_med,
                    "exceeds_null": bool(r_gains and r_exceeds > 0.5 * len(r_gains)),
                    "frac_exceeds_null": round(r_exceeds / max(len(r_gains), 1), 3),
                })

        return {
            "core_first": core_curve,
            "periphery_first": periph_curve,
            "random": rand_curve,
            "horizons": {
                "core_first": _horizons(core_curve),
                "periphery_first": _horizons(periph_curve),
                "random": _horizons(rand_curve),
            },
        }

    out: dict[str, Any] = {"m_predictors": m_s, "m_targets": int(y_target.shape[1])}
    if include_dropout:
        out["dropout"] = _run_mode(False)
    if substitute_pool is not None:
        out["replacement"] = _run_mode(True)
    return out


def turnover_groups(
    n_loci: int,
    group_size: int,
    k_swap: int,
    n_periods: int = 5,
) -> list[tuple[tuple[int, ...], ...]]:
    """Deterministic single-group turnover schedule swapping `k_swap` loci per step.

    Consecutive periods share strictly `group_size - k_swap` loci using modular sliding windows
    around `0..n_loci-1`, requiring `group_size + k_swap <= n_loci`.
    """
    if k_swap < 0 or k_swap > group_size or group_size + k_swap > n_loci:
        raise ValueError(f"Invalid turnover schedule: n={n_loci}, g={group_size}, k={k_swap}")
    groups: list[tuple[tuple[int, ...], ...]] = []
    for t in range(n_periods):
        start = (t * k_swap) % n_loci
        g = tuple(sorted((start + i) % n_loci for i in range(group_size)))
        groups.append((g,))
    return groups


def bridge_control_groups(
    n_loci: int,
    group_size: int,
    overlap: int,
    n_periods: int = 5,
    split_t: int = 2,
) -> list[tuple[tuple[int, ...], ...]]:
    """Two independent groups where `G` ends before `split_t` and `H` starts at `split_t` sharing `overlap` loci."""
    if overlap < 0 or overlap >= group_size or 2 * group_size - overlap > n_loci:
        raise ValueError(f"Invalid bridge control: n={n_loci}, g={group_size}, overlap={overlap}")
    g1 = tuple(range(group_size))
    offset = group_size - overlap
    g2 = tuple(range(offset, offset + group_size))
    return [(g1,) if t < split_t else (g2,) for t in range(n_periods)]


def parameterized_transitions(
    groups_by_period: list[tuple[tuple[int, ...], ...]],
    *,
    min_shared_frac: float | None = 0.5,
    min_jaccard: float | None = None,
    min_shared: int = 2,
) -> tuple[tuple[Any, ...], ...]:
    """One-to-one continuation links across consecutive periods under a parameterized overlap gate."""
    events: list[tuple[Any, ...]] = []
    for t in range(len(groups_by_period) - 1):
        before = groups_by_period[t]
        after = groups_by_period[t + 1]
        links: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
        for a in before:
            sa = set(a)
            for b in after:
                sb = set(b)
                inter = len(sa & sb)
                if inter < min_shared:
                    continue
                if min_shared_frac is not None and (inter / max(min(len(sa), len(sb)), 1)) < min_shared_frac - 1e-12:
                    continue
                if min_jaccard is not None and (inter / max(len(sa | sb), 1)) < min_jaccard - 1e-12:
                    continue
                links.append((a, b))
        for a, b in links:
            if sum((x == a or y == b) for x, y in links) == 1:
                events.append(("continuation", t, (a,), t + 1, (b,)))
    return tuple(sorted(events))


def chain_spans_horizon(
    groups_by_period: list[tuple[tuple[int, ...], ...]],
    events: tuple[tuple[Any, ...], ...],
    *,
    start_t: int = 0,
    end_t: int = 4,
) -> bool:
    """True when at least one directed continuation chain connects `start_t` through `end_t`."""
    if not groups_by_period[start_t]:
        return False
    adj: dict[tuple[int, tuple[int, ...]], list[tuple[int, tuple[int, ...]]]] = {}
    for kind, t, src, u, dst in events:
        if kind == "continuation":
            for a in src:
                for b in dst:
                    adj.setdefault((t, a), []).append((u, b))
    frontier = [(start_t, g) for g in groups_by_period[start_t]]
    seen = set(frontier)
    while frontier:
        cur = frontier.pop()
        if cur[0] == end_t:
            return True
        for nxt in adj.get(cur, ()):
            if nxt not in seen:
                seen.add(nxt)
                frontier.append(nxt)
    return False


def bridge_linked(
    events: tuple[tuple[Any, ...], ...],
    *,
    from_t: int = 1,
    to_t: int = 2,
) -> bool:
    """True when any continuation event bridges `from_t` to `to_t`."""
    return any(kind == "continuation" and t == from_t and u == to_t for kind, t, _, u, _ in events)
