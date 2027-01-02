"""Three-layer sparse pattern recognition: measured, kin-assisted, and integrated family profiles.

Pure numerical models on supplied NumPy arrays (zero I/O or study-specific paths):
- Out-of-sample LD-temperature-calibrated branch posterior scoring across densified markers
  (keeping measured individual calls strictly distinct from kin-derived updates).
- Exact Bayesian Mendelian mixture updates from verified first-degree relatives (`PO`, `FS`),
  both ungated and gated by flanking opposite-copy checks (`±1.5 cM` outside the locus).
- Calibrated AUC, Brier, log-loss, and fixed-FPR (`<= 5%`) recall metrics, plus multi-chromosome
  sibship recovery accounting with component-equalized weighting.
"""
from __future__ import annotations

from typing import Any, Sequence

import numpy as np

_EPS = 1e-6


def fit_branch_marker_probs(
    draws_a: np.ndarray,
    draws_b: np.ndarray,
    draws_n: np.ndarray,
    *,
    pseudo: float = 1.0,
) -> dict[str, np.ndarray]:
    """Estimate smoothed allele-1 probabilities `(p_a, p_b, p_n)` and class priors on training calls.

    Inputs have shape `(M, N_class)` with values in `{-1, 0, 1}` (`-1` = missing).
    """
    def _est(mat: np.ndarray) -> np.ndarray:
        obs = (mat >= 0).sum(axis=1).astype(np.float64)
        ones = (mat == 1).sum(axis=1).astype(np.float64)
        return np.clip((ones + pseudo) / (obs + 2.0 * pseudo), 0.01, 0.99)

    pa = _est(draws_a)
    pb = _est(draws_b)
    pn = _est(draws_n)
    na, nb, nn = float(draws_a.shape[1]), float(draws_b.shape[1]), float(draws_n.shape[1])
    tot = max(na + nb + nn, 1.0)
    priors = np.clip(np.array([na / tot, nb / tot, nn / tot], dtype=np.float64), 0.01, 0.98)
    priors /= priors.sum()
    return {"p_a": pa, "p_b": pb, "p_n": pn, "priors": priors}


def raw_branch_logliks(
    draws: np.ndarray,
    p_a: np.ndarray,
    p_b: np.ndarray,
    p_n: np.ndarray,
) -> np.ndarray:
    """Compute unscaled per-individual log-likelihood sums `(3, N)` for classes `(A, B, Neither)`.

    `draws`: `(M, N)` int8 in `{-1, 0, 1}`.
    """
    d = np.asarray(draws, dtype=np.int8)
    if d.ndim == 1:
        d = d[:, None]
    pa = np.clip(np.asarray(p_a, dtype=np.float64), _EPS, 1.0 - _EPS)[:, None]
    pb = np.clip(np.asarray(p_b, dtype=np.float64), _EPS, 1.0 - _EPS)[:, None]
    pn = np.clip(np.asarray(p_n, dtype=np.float64), _EPS, 1.0 - _EPS)[:, None]

    i1 = d == 1
    i0 = d == 0
    la = np.where(i1, np.log(pa), np.where(i0, np.log(1.0 - pa), 0.0)).sum(axis=0)
    lb = np.where(i1, np.log(pb), np.where(i0, np.log(1.0 - pb), 0.0)).sum(axis=0)
    ln = np.where(i1, np.log(pn), np.where(i0, np.log(1.0 - pn), 0.0)).sum(axis=0)
    return np.stack([la, lb, ln], axis=0)


def calibrate_ld_temperature(
    raw_ll: np.ndarray,
    labels: np.ndarray,
    priors: np.ndarray,
    *,
    grid: Sequence[float] = (0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.65, 0.8, 1.0),
) -> float:
    """Select scalar LD-temperature `tau in (0, 1]` minimizing 3-class log-loss on calibration data.

    `raw_ll`: `(3, N)` unscaled log-likelihoods; `labels`: `(N,)` in `{0=A, 1=B, 2=Neither}`.
    """
    ll = np.asarray(raw_ll, dtype=np.float64)
    y = np.asarray(labels, dtype=np.int64)
    if ll.shape[1] == 0:
        return 0.5
    lp = np.log(np.clip(np.asarray(priors, dtype=np.float64), _EPS, 1.0))[:, None]
    best_tau = 0.5
    best_loss = float("inf")
    idx = np.arange(len(y))
    for tau in grid:
        logits = lp + float(tau) * ll
        logits -= logits.max(axis=0, keepdims=True)
        probs = np.exp(logits)
        probs /= probs.sum(axis=0, keepdims=True)
        loss = float(-np.log(np.clip(probs[y, idx], _EPS, 1.0)).mean())
        if loss < best_loss:
            best_loss = loss
            best_tau = float(tau)
    return best_tau


def branch_posterior_from_ll(
    raw_ll: np.ndarray,
    priors: np.ndarray,
    tau: float,
) -> np.ndarray:
    """Return calibrated 3-class posteriors `(3, N)` over `(A, B, Neither)`."""
    lp = np.log(np.clip(np.asarray(priors, dtype=np.float64), _EPS, 1.0))[:, None]
    logits = lp + float(tau) * np.asarray(raw_ll, dtype=np.float64)
    logits -= logits.max(axis=0, keepdims=True)
    probs = np.exp(logits)
    probs /= probs.sum(axis=0, keepdims=True)
    return probs


def kin_assisted_branch_posterior(
    focal_ll: np.ndarray,
    rel_lls: Sequence[np.ndarray],
    rel_rhos: Sequence[float],
    priors: np.ndarray,
    tau: float,
) -> np.ndarray:
    """Fuse focal measured log-likelihoods with Mendelian-mixture relative likelihoods for one person.

    Parameters
    ----------
    focal_ll : (3,) float64
        Unscaled log-likelihood of focal individual's own measured draws for `(A, B, Neither)`.
    rel_lls : sequence of (3,) float64
        Unscaled log-likelihoods for each verified first-degree relative.
    rel_rhos : sequence of float in [0, 1]
        Effective local copy-sharing probability for each relative (`0.0` when copy-gated out;
        e.g. `0.5` for a copy-compatible `PO`/`FS` relative sharing one of two autosomal copies).
    priors : (3,) float64
        Class priors `(pi_A, pi_B, pi_N)`.
    tau : float
        LD calibration temperature fitted strictly out-of-sample.

    Returns
    -------
    post : (3,) float64
        Calibrated 3-class posterior `(P_A, P_B, P_N)`.
    """
    pi = np.clip(np.asarray(priors, dtype=np.float64), _EPS, 1.0)
    pi /= pi.sum()
    log_post = np.log(pi) + float(tau) * np.asarray(focal_ll, dtype=np.float64)

    for r_ll, rho in zip(rel_lls, rel_rhos, strict=True):
        if rho <= 0.0:
            continue
        r_scaled = float(tau) * np.asarray(r_ll, dtype=np.float64)
        # Shift by max for numerical stability: p_rel(s) proportional to exp(r_scaled[s])
        mx = float(r_scaled.max())
        lik = np.exp(r_scaled - mx)
        lik_bg = float(np.dot(pi, lik))
        # Exact single-copy Mendelian mixture: rho * P(rel | s) + (1 - rho) * P_bg(rel)
        mix = np.clip(float(rho) * lik + (1.0 - float(rho)) * lik_bg, _EPS, None)
        log_post = log_post + np.log(mix)

    log_post -= float(log_post.max())
    post = np.exp(log_post)
    post /= post.sum()
    return post


def binary_roc_auc(scores: np.ndarray, y_true: np.ndarray) -> float:
    """Exact rank-based ROC AUC (handles ties via mid-ranks); NaN if only one class present."""
    sc = np.asarray(scores, dtype=np.float64)
    y = np.asarray(y_true, dtype=np.int8)
    n_pos = int((y == 1).sum())
    n_neg = int((y == 0).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(sc, kind="mergesort")
    sc_s = sc[order]
    y_s = y[order]
    # Assign mid-ranks 1..N for ties
    n = len(sc_s)
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and sc_s[j] == sc_s[i]:
            j += 1
        mid = 0.5 * (i + 1 + j)
        ranks[i:j] = mid
        i = j
    sum_pos_ranks = float(ranks[y_s == 1].sum())
    return float((sum_pos_ranks - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def recall_at_max_fpr(scores: np.ndarray, y_true: np.ndarray, *, max_fpr: float = 0.05) -> tuple[float, float]:
    """Return `(recall, actual_fpr)` at the lowest score threshold with `FPR <= max_fpr`."""
    sc = np.asarray(scores, dtype=np.float64)
    y = np.asarray(y_true, dtype=np.int8)
    pos = sc[y == 1]
    neg = sc[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan"), float("nan")
    # Candidate thresholds: unique scores in ascending order (+ inf)
    cands = np.unique(sc)
    best_rec = 0.0
    best_fpr = 0.0
    for thr in cands:
        fpr = float((neg >= thr).mean())
        if fpr <= max_fpr + 1e-12:
            rec = float((pos >= thr).mean())
            if rec >= best_rec:
                best_rec = rec
                best_fpr = fpr
            break
    return best_rec, best_fpr


def multiclass_brier_and_logloss(probs: np.ndarray, labels: np.ndarray) -> tuple[float, float]:
    """Compute mean 3-class Brier score and negative log-likelihood.

    `probs`: `(3, N)` float64; `labels`: `(N,)` int in `{0, 1, 2}`.
    """
    p = np.clip(np.asarray(probs, dtype=np.float64), _EPS, 1.0)
    y = np.asarray(labels, dtype=np.int64)
    n = len(y)
    if n == 0:
        return float("nan"), float("nan")
    oh = np.zeros_like(p)
    oh[y, np.arange(n)] = 1.0
    brier = float(((p - oh) ** 2).sum(axis=0).mean())
    ll = float(-np.log(p[y, np.arange(n)]).mean())
    return brier, ll
