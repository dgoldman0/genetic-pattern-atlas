"""Masked cross-chromosome correlations and their effective carrier counts."""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np


@dataclass(frozen=True)
class CorrStats:
    """Exact-mask Fisher-z correlation sufficient statistics (`None` when underpowered)."""

    zeta: float     # atanh(r), sample-size-invariant correlation effect size
    w: float        # inverse variance = n_eff - 3 (> 0)
    z: float        # zeta * sqrt(w)
    n_eff: float    # observed joint count n_v or Kish effective carrier count
    min_block_carriers: float = 0.0  # min Kish effective positive-carrier count across the two signals


def positive_carrier_count(centered: np.ndarray) -> float:
    """Kish effective count of positive-residual carriers (exact k for binary k-of-N rare indicators)."""
    pos = np.maximum(centered, 0.0)
    s = float(pos.sum())
    sq = float((pos * pos).sum())
    return float((s * s) / sq) if (s > 1e-9 and sq > 1e-12) else 0.0


def correlation_stats(
    x: np.ndarray,
    y: np.ndarray,
    valid: np.ndarray,
    *,
    min_n: int = 12,
) -> CorrStats | None:
    """Exact-mask Fisher-z correlation sufficient statistics; returns `None` when underpowered."""
    n_v = int(valid.sum())
    if n_v < min_n:
        return None
    xv = x[valid]
    yv = y[valid]
    dx = xv - xv.mean()
    dy = yv - yv.mean()
    vx = float(dx @ dx)
    vy = float(dy @ dy)
    if vx < 1e-12 or vy < 1e-12:
        return None
    r_raw = float(dx @ dy) / math.sqrt(vx * vy)
    r = -0.995 if r_raw < -0.995 else (0.995 if r_raw > 0.995 else r_raw)
    zeta = float(math.atanh(r))
    w = float(max(n_v - 3, 1))
    min_car = min(positive_carrier_count(dx), positive_carrier_count(dy))
    return CorrStats(
        zeta=zeta,
        w=w,
        z=float(zeta * math.sqrt(w)),
        n_eff=float(n_v),
        min_block_carriers=float(min_car),
    )


def weighted_correlation_stats(
    x: np.ndarray,
    y: np.ndarray,
    weights: np.ndarray,
    valid: np.ndarray,
    *,
    min_neff: float = 10.0,
) -> CorrStats | None:
    """Carrier-weighted Fisher-z stats with Kish effective sample size; returns `None` when underpowered."""
    wv = np.where(valid, np.clip(weights, 0.0, 3.0), 0.0)
    w_sum = float(wv.sum())
    w_sq = float((wv * wv).sum())
    if w_sum < 1e-6 or w_sq < 1e-9:
        return None
    n_eff = (w_sum * w_sum) / w_sq
    if n_eff < min_neff:
        return None
    mx = float((wv @ x) / w_sum)
    my = float((wv @ y) / w_sum)
    dx = x - mx
    dy = y - my
    vx = float(wv @ (dx * dx))
    vy = float(wv @ (dy * dy))
    if vx < 1e-12 or vy < 1e-12:
        return None
    r_raw = float(wv @ (dx * dy)) / math.sqrt(vx * vy)
    r = -0.995 if r_raw < -0.995 else (0.995 if r_raw > 0.995 else r_raw)
    zeta = float(math.atanh(r))
    w = float(max(n_eff - 3.0, 1.0))
    return CorrStats(zeta=zeta, w=w, z=float(zeta * math.sqrt(w)), n_eff=float(n_eff))


def pool_correlations(per_t: list[CorrStats | None]) -> CorrStats | None:
    """Inverse-variance-weighted pooled Fisher-z effect size across observed epochs."""
    vals = [s for s in per_t if s is not None and s.w > 0.0]
    if not vals:
        return None
    w_tot = float(sum(s.w for s in vals))
    if w_tot <= 0.0:
        return None
    zeta_p = float(sum(s.w * s.zeta for s in vals) / w_tot)
    n_eff_tot = float(sum(s.n_eff for s in vals))
    car_tot = float(sum(s.min_block_carriers for s in vals))
    return CorrStats(
        zeta=zeta_p,
        w=w_tot,
        z=float(zeta_p * math.sqrt(w_tot)),
        n_eff=n_eff_tot,
        min_block_carriers=car_tot,
    )


def fisher_difference_z(early: CorrStats | None, late: CorrStats | None) -> float | None:
    """Two-sample Fisher-z test of effect-size change `(zeta_late - zeta_early) / SE`."""
    if early is None or late is None or early.w <= 0.0 or late.w <= 0.0:
        return None
    se = math.sqrt((1.0 / early.w) + (1.0 / late.w))
    return float((late.zeta - early.zeta) / se)


def standardize_residuals(
    resid: np.ndarray,
    obs: np.ndarray,
    *,
    min_sd: float = 0.02,
    min_max_abs: float = 0.15,
    min_pos_count: int = 3,
    min_pos_val: float = 0.10,
) -> np.ndarray:
    """Standardize each observed state residual column with genuine carrier variation.

    Columns lacking actual carrier variance (e.g., 0-carrier rare loci whose tiny residual
    spread `sd ~ 0.002` reflects only sequencing-depth prior shrinkage) are left at `0.0`
    so missingness depth cannot be inflated into unit-variance spurious correlations.
    """
    out = np.zeros_like(resid, dtype=np.float64)
    for j in range(resid.shape[1]):
        m = obs[:, j]
        if int(m.sum()) < 10:
            continue
        col = resid[m, j]
        centered = col - float(col.mean())
        sd = float(centered.std())
        if (
            sd >= min_sd
            and float(np.abs(centered).max()) >= min_max_abs
            and int((centered >= min_pos_val).sum()) >= min_pos_count
        ):
            out[m, j] = centered / sd
    return out


def epoch_pair_correlations(
    std_r: np.ndarray,
    obs: np.ndarray,
    chroms: np.ndarray,
    *,
    min_n: int = 12,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact-mask vectorized cross-chromosome pairwise `(zeta, w, z)` matrices `(U, U)`.

    Preserves exact pairwise missing-data masks (`obs[:, i] & obs[:, j]`) via BLAS
    matrix products (`M^T M`, `X^T M`, `X2^T M`, `X^T X`) with zero within-chrom entries.
    """
    u = std_r.shape[1]
    if u == 0:
        empty = np.zeros((0, 0), dtype=np.float64)
        return empty, empty, empty
    m_f = obs.astype(np.float64, copy=False)
    x = np.where(obs, std_r, 0.0)
    x2 = x * x

    n_ij = m_f.T @ m_f
    sx = x.T @ m_f
    sy = sx.T
    sxx = x2.T @ m_f
    syy = sxx.T
    sxy = x.T @ x

    n_safe = np.maximum(n_ij, 1.0)
    vx = sxx - (sx * sx) / n_safe
    vy = syy - (sy * sy) / n_safe
    cov = sxy - (sx * sy) / n_safe
    diff_chr = chroms[:, None] != chroms[None, :]
    valid = diff_chr & (n_ij >= float(min_n)) & (vx > 1e-12) & (vy > 1e-12)

    denom = np.sqrt(np.where(valid, vx * vy, 1.0))
    r = np.where(valid, np.clip(cov / denom, -0.995, 0.995), 0.0)
    zeta = np.where(valid, np.arctanh(r), 0.0)
    w = np.where(valid, np.maximum(n_ij - 3.0, 1.0), 0.0)
    z = zeta * np.sqrt(w)
    # Enforce exact symmetry and zero diagonal
    zeta = 0.5 * (zeta + zeta.T)
    w = 0.5 * (w + w.T)
    z = 0.5 * (z + z.T)
    np.fill_diagonal(zeta, 0.0)
    np.fill_diagonal(w, 0.0)
    np.fill_diagonal(z, 0.0)
    return zeta, w, z


def block_signal(std_r: np.ndarray, obs: np.ndarray, cols: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    """Composite standardized residual sum strictly over carrier-active columns.

    Zeroed columns (lacking genuine carrier variance in `standardize_residuals`) are excluded
    from both the signal sum and the observation mask so non-carrier observations at
    inactive rare loci cannot fabricate powered zero-correlation cuts. Multi-locus blocks
    require at least half of their constituent loci to be active in the epoch.
    """
    n = std_r.shape[0]
    act_cols = [c for c in cols if bool(np.any(std_r[:, c] != 0.0))]
    min_active = 1 if len(cols) <= 1 else max(1, (len(cols) + 1) // 2)
    if len(act_cols) < min_active:
        return np.zeros(n, dtype=np.float64), np.zeros(n, dtype=bool)
    if len(act_cols) == 1:
        c = act_cols[0]
        return std_r[:, c], obs[:, c]
    sub_r = std_r[:, act_cols]
    sub_o = obs[:, act_cols]
    return sub_r.sum(axis=1), sub_o.any(axis=1)


def between_block_correlations(
    std_rs: list[np.ndarray],
    obs_list: list[np.ndarray],
    epochs_idx: tuple[int, ...],
    s1: tuple[int, ...],
    s2: tuple[int, ...],
) -> tuple[CorrStats | None, list[CorrStats | None]]:
    """Exact-mask within-epoch IVW pooled block-to-block correlation stats across `epochs_idx`."""
    per_t: list[CorrStats | None] = []
    for t in epochs_idx:
        u1, m1 = block_signal(std_rs[t], obs_list[t], s1)
        u2, m2 = block_signal(std_rs[t], obs_list[t], s2)
        per_t.append(correlation_stats(u1, u2, m1 & m2))
    return pool_correlations(per_t), per_t
