"""Autosomal pattern-coherence forensics: fast exact LOO scoring and 3-copy vs. 2-copy LLR.

Operates strictly on supplied NumPy arrays and frozen `TwoCopyModel` parameters so that
pattern-coherence QC can run identically across ancient cohorts, synthetic controls, and
unit tests without touching registry or panel files.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

from .recognition import TwoCopyModel

_EPS = 1e-6


@dataclass(frozen=True)
class LooAccumulator:
    """Per-person running sums for exact leave-one-marker-out two-copy coherence."""

    calls: np.ndarray            # (N,) int64 scored masked targets
    obs_loss: np.ndarray         # (N,) float64 sum of -log P_LOO(y_j)
    exp_loss: np.ndarray         # (N,) float64 sum of binary entropy H(p_j)
    var_loss: np.ndarray         # (N,) float64 sum of Var(-log P(Y_j) | p_j)
    marg_loss: np.ndarray        # (N,) float64 sum of marginal baseline -log P_marg(y_j)
    hi_calls: np.ndarray         # (N,) int64 targets with max(p_j, 1-p_j) >= 0.90
    hi_errs: np.ndarray          # (N,) int64 mismatches among high-confidence targets
    car_calls: np.ndarray        # (N,) int64 targets where P(carrier | y_{-j}) >= 0.50
    car_obs_loss: np.ndarray     # (N,) float64 observed loss on carrier-context targets
    car_exp_loss: np.ndarray     # (N,) float64 expected entropy on carrier-context targets
    car_var_loss: np.ndarray     # (N,) float64 conditional variance on carrier-context targets

    @classmethod
    def zeros(cls, n: int) -> "LooAccumulator":
        return cls(
            calls=np.zeros(n, dtype=np.int64),
            obs_loss=np.zeros(n, dtype=np.float64),
            exp_loss=np.zeros(n, dtype=np.float64),
            var_loss=np.zeros(n, dtype=np.float64),
            marg_loss=np.zeros(n, dtype=np.float64),
            hi_calls=np.zeros(n, dtype=np.int64),
            hi_errs=np.zeros(n, dtype=np.int64),
            car_calls=np.zeros(n, dtype=np.int64),
            car_obs_loss=np.zeros(n, dtype=np.float64),
            car_exp_loss=np.zeros(n, dtype=np.float64),
            car_var_loss=np.zeros(n, dtype=np.float64),
        )

    def add_inplace(self, other: "LooAccumulator") -> None:
        self.calls[:] += other.calls
        self.obs_loss[:] += other.obs_loss
        self.exp_loss[:] += other.exp_loss
        self.var_loss[:] += other.var_loss
        self.marg_loss[:] += other.marg_loss
        self.hi_calls[:] += other.hi_calls
        self.hi_errs[:] += other.hi_errs
        self.car_calls[:] += other.car_calls
        self.car_obs_loss[:] += other.car_obs_loss
        self.car_exp_loss[:] += other.car_exp_loss
        self.car_var_loss[:] += other.car_var_loss


def project_model(model: TwoCopyModel, indices: np.ndarray) -> TwoCopyModel:
    """Restrict a frozen TwoCopyModel to an ordered subset of marker columns."""
    idx = np.asarray(indices, dtype=np.int64)
    return TwoCopyModel(theta=model.theta[:, idx].copy(), pi=model.pi.copy(), error=model.error)


def two_copy_loo_probs(draws: np.ndarray, model: TwoCopyModel) -> tuple[np.ndarray, np.ndarray]:
    """Exact leave-one-marker-out P(y_ij = 1 | y_{i,-j}) and P(carrier | y_{i,-j}).

    `draws` has shape (N, M) in {-1, 0, 1}. Positions with fewer than two observed markers
    in row `i`, or where `draws[i, j] < 0`, return NaN.
    """
    obs = np.asarray(draws, dtype=np.int8)
    n, m = obs.shape
    mu = model.mu()  # (S, M)
    s = mu.shape[0]
    if m < 2 or n == 0:
        nan = np.full((n, m), np.nan, dtype=np.float64)
        return nan, nan.copy()

    # Pair emission probability q[pair, j] = 0.5 * (mu[c1, j] + mu[c2, j])
    q = np.clip(0.5 * (mu[:, None, :] + mu[None, :, :]), _EPS, 1.0 - _EPS).reshape(s * s, m)
    log_q1 = np.log(q)          # (P, M)
    log_q0 = np.log1p(-q)       # (P, M)
    lp = np.log(np.clip(model.pi, 1e-12, 1.0))
    log_prior = (lp[:, None] + lp[None, :]).reshape(s * s)  # (P,)

    # Indicator for carrier pair: at least one copy != state 0 (index 0 is (0, 0))
    is_carrier = np.ones(s * s, dtype=np.float64)
    is_carrier[0] = 0.0

    # Full per-person log-joint across all M markers: (N, P)
    ones = (obs == 1).astype(np.float64)
    zeros = (obs == 0).astype(np.float64)
    n_obs = (obs >= 0).sum(axis=1)
    full_joint = ones @ log_q1.T + zeros @ log_q0.T + log_prior[None, :]

    p_loo = np.full((n, m), np.nan, dtype=np.float64)
    p_car = np.full((n, m), np.nan, dtype=np.float64)

    for j in range(m):
        y = obs[:, j]
        valid = (y >= 0) & (n_obs >= 2)
        if not valid.any():
            continue
        idx = np.flatnonzero(valid)
        yj = y[idx]
        # Subtract marker j's single-site log-emission to obtain exact LOO joint log-likelihood
        sub = np.where(yj[:, None] == 1, log_q1[:, j][None, :], log_q0[:, j][None, :])
        loo_joint = full_joint[idx] - sub
        mx = loo_joint.max(axis=1, keepdims=True)
        w = np.exp(loo_joint - mx)
        w /= w.sum(axis=1, keepdims=True)
        # Marginal predictive P(y_j = 1 | y_{-j}) = sum_{c1,c2} w[c1,c2] * q[c1,c2,j]
        p_loo[idx, j] = np.clip(w @ q[:, j], _EPS, 1.0 - _EPS)
        p_car[idx, j] = np.clip(w @ is_carrier, 0.0, 1.0)
    return p_loo, p_car


def accumulate_loo(
    acc: LooAccumulator,
    draws: np.ndarray,
    model: TwoCopyModel,
    *,
    hi_conf: float = 0.90,
    car_thresh: float = 0.50,
) -> None:
    """Update `acc` in place with exact LOO log-loss, entropy, variance, and lift."""
    obs = np.asarray(draws, dtype=np.int8)
    n, m = obs.shape
    if m < 2 or n == 0:
        return
    p_loo, p_car = two_copy_loo_probs(obs, model)
    # Marginal model allele probability per marker: p_marg[j] = sum_s pi[s] * mu[s, j]
    p_marg = np.clip(model.pi @ model.mu(), _EPS, 1.0 - _EPS)  # (M,)

    for j in range(m):
        pj = p_loo[:, j]
        ok = np.isfinite(pj)
        if not ok.any():
            continue
        idx = np.flatnonzero(ok)
        y = obs[idx, j]
        p = pj[idx]
        pc = p_car[idx, j]

        loss = np.where(y == 1, -np.log(p), -np.log1p(-p))
        ent = -(p * np.log(p) + (1.0 - p) * np.log1p(-p))
        logit = np.log(p / (1.0 - p))
        var = p * (1.0 - p) * (logit * logit)
        pm = p_marg[j]
        mloss = np.where(y == 1, -math.log(pm), -math.log1p(-pm))

        acc.calls[idx] += 1
        acc.obs_loss[idx] += loss
        acc.exp_loss[idx] += ent
        acc.var_loss[idx] += var
        acc.marg_loss[idx] += mloss

        hi = np.maximum(p, 1.0 - p) >= hi_conf
        if hi.any():
            hidx = idx[hi]
            pred = (p[hi] >= 0.5).astype(np.int8)
            acc.hi_calls[hidx] += 1
            acc.hi_errs[hidx] += (pred != y[hi]).astype(np.int64)

        car = pc >= car_thresh
        if car.any():
            cidx = idx[car]
            acc.car_calls[cidx] += 1
            acc.car_obs_loss[cidx] += loss[car]
            acc.car_exp_loss[cidx] += ent[car]
            acc.car_var_loss[cidx] += var[car]


def three_vs_two_copy_llr(
    draws: np.ndarray,
    model: TwoCopyModel,
    *,
    min_obs: int = 4,
) -> np.ndarray:
    """Profile log-likelihood ratio: best 3 DISTINCT states (a<b<c) minus best 2 states (i<=j).

    Restricting the 3-copy alternative to strictly three distinct templates (excluding
    degenerate 2-template mixtures like (a, a, b)) prevents 2-copy heterozygous admixture
    from mimicking 3-copy contamination. Take `np.maximum(0.0, llr)` to accumulate genuine
    3-template incompatibilities per individual without penalizing homozygous windows.

    Returns shape (N,) float64 with NaN for individuals having fewer than `min_obs` calls.
    """
    obs = np.asarray(draws, dtype=np.int8)
    n, m = obs.shape
    out = np.full(n, np.nan, dtype=np.float64)
    mu = model.mu()
    s = mu.shape[0]
    if n == 0 or m < min_obs or s < 4:
        return out

    valid = (obs >= 0).sum(axis=1) >= min_obs
    if not valid.any():
        return out
    sub = obs[valid]
    ones = (sub == 1).astype(np.float64)
    zeros = (sub == 0).astype(np.float64)

    # Best unordered 2-copy pair (i <= j)
    i2, j2 = np.triu_indices(s)
    q2 = np.clip(0.5 * (mu[i2] + mu[j2]), _EPS, 1.0 - _EPS)
    max2 = (ones @ np.log(q2).T + zeros @ np.log1p(-q2).T).max(axis=1)

    # Best strictly 3-distinct-template triple (a < b < c)
    triples = [(a, b, c) for a in range(s) for b in range(a + 1, s) for c in range(b + 1, s)]
    ta = np.array([t[0] for t in triples], dtype=np.int64)
    tb = np.array([t[1] for t in triples], dtype=np.int64)
    tc = np.array([t[2] for t in triples], dtype=np.int64)
    q3 = np.clip((mu[ta] + mu[tb] + mu[tc]) / 3.0, _EPS, 1.0 - _EPS)
    max3 = (ones @ np.log(q3).T + zeros @ np.log1p(-q3).T).max(axis=1)

    out[valid] = max3 - max2
    return out


def summarize_loo(acc: LooAccumulator) -> dict[str, np.ndarray]:
    """Convert accumulated sums into per-person coherence metrics."""
    calls = acc.calls.astype(np.float64)
    valid = acc.calls > 0
    z = np.where(acc.var_loss > 0, (acc.obs_loss - acc.exp_loss) / np.sqrt(np.maximum(acc.var_loss, 1e-12)), np.nan)
    mean_excess = np.where(valid, (acc.obs_loss - acc.exp_loss) / np.maximum(calls, 1.0), np.nan)
    lift = np.where(valid, (acc.marg_loss - acc.obs_loss) / np.maximum(calls, 1.0), np.nan)
    hi_err = np.where(acc.hi_calls > 0, acc.hi_errs / np.maximum(acc.hi_calls.astype(np.float64), 1.0), np.nan)
    car_z = np.where(
        acc.car_var_loss > 0,
        (acc.car_obs_loss - acc.car_exp_loss) / np.sqrt(np.maximum(acc.car_var_loss, 1e-12)),
        np.nan,
    )
    car_excess = np.where(
        acc.car_calls > 0,
        (acc.car_obs_loss - acc.car_exp_loss) / np.maximum(acc.car_calls.astype(np.float64), 1.0),
        np.nan,
    )
    return {
        "z": z,
        "mean_excess": mean_excess,
        "lift": lift,
        "hi_err": hi_err,
        "car_z": car_z,
        "car_excess": car_excess,
    }


def fit_ridge_residualizer(
    x_train: np.ndarray,
    y_train: np.ndarray,
    *,
    ridge: float = 10.0,
) -> tuple[np.ndarray, float, float]:
    """Fit unpenalized intercept + ridge slope on clean training profiles and return robust scale.

    Returns (beta, med_resid, mad_scale) where `mad_scale = max(1.4826 * MAD, std, 1e-9)`.
    """
    x = np.asarray(x_train, dtype=np.float64)
    y = np.asarray(y_train, dtype=np.float64)
    ok = np.isfinite(y) & np.isfinite(x).all(axis=1)
    if int(ok.sum()) < 20:
        raise ValueError("Insufficient finite rows for ridge residualization")
    xo = x[ok]
    yo = y[ok]
    d = xo.shape[1]
    design = np.column_stack([np.ones(len(xo), dtype=np.float64), xo])
    pen = np.diag([0.0] + [ridge] * d)
    beta = np.linalg.solve(design.T @ design + pen, design.T @ yo)
    resid = yo - design @ beta
    med = float(np.median(resid))
    mad = 1.4826 * float(np.median(np.abs(resid - med)))
    scale = max(mad, float(np.std(resid)) * 0.25, 1e-9)
    return beta, med, scale


def apply_ridge_residualizer(
    x: np.ndarray,
    y: np.ndarray,
    beta: np.ndarray,
    med: float,
    scale: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (raw_residual, robust_z) under a frozen residualization fit."""
    xa = np.asarray(x, dtype=np.float64)
    ya = np.asarray(y, dtype=np.float64)
    design = np.column_stack([np.ones(len(xa), dtype=np.float64), xa])
    resid = ya - design @ beta
    return resid, (resid - med) / scale


def robust_stratum_z(values: np.ndarray, strata: np.ndarray, *, min_stratum: int = 25) -> np.ndarray:
    """Compute within-stratum robust Z-scores (fallback to pooled scale for tiny strata)."""
    vals = np.asarray(values, dtype=np.float64)
    g = np.asarray(strata)
    out = np.full(len(vals), np.nan, dtype=np.float64)
    fin = np.isfinite(vals)
    if not fin.any():
        return out
    g_med = float(np.median(vals[fin]))
    g_mad = max(1.4826 * float(np.median(np.abs(vals[fin] - g_med))), 1e-9)
    for label in np.unique(g):
        idx = np.flatnonzero((g == label) & fin)
        if len(idx) >= min_stratum:
            med = float(np.median(vals[idx]))
            mad = max(1.4826 * float(np.median(np.abs(vals[idx] - med))), 0.25 * g_mad, 1e-9)
            out[idx] = (vals[idx] - med) / mad
        elif len(idx) > 0:
            out[idx] = (vals[idx] - g_med) / g_mad
    return out


def bh_fdr(p_values: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted q-values, keeping NaNs as 1.0."""
    p = np.asarray(p_values, dtype=np.float64)
    n = len(p)
    q = np.ones(n, dtype=np.float64)
    valid = np.flatnonzero(np.isfinite(p))
    m = len(valid)
    if m == 0:
        return q
    pv = np.clip(p[valid], 0.0, 1.0)
    order = np.argsort(pv)
    ranked = pv[order] * (m / np.arange(1, m + 1, dtype=np.float64))
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    q[valid[order]] = np.clip(adj, 0.0, 1.0)
    return q
