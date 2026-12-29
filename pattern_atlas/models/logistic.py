"""Ridge logistic models with either diagonal penalties or a reference-frequency prior."""
from __future__ import annotations

import math

import numpy as np

from .short_ld import ERROR_RATE


def fit_ridge_logistic_irls(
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


def sigmoid(x: np.ndarray) -> np.ndarray:
    """Apply the logistic function after clipping the linear predictor to [-30, 30]."""
    x_c = np.clip(x, -30.0, 30.0)
    return 1.0 / (1.0 + np.exp(-x_c))


def fit_ridge_logistic_prior(
    X: np.ndarray,
    y: np.ndarray,
    prior_p: float,
    *,
    lam_coef: float = 5.0,
    lam_intercept: float = 0.5,
    max_iter: int = 20,
    tol: float = 1e-6,
) -> tuple[float, np.ndarray]:
    """Fit L2-regularized logistic regression with intercept shrunk toward logit(prior_p).

    `X`: (N, D) float64 feature matrix (no intercept column).
    `y`: (N,) float64 binary targets in {0.0, 1.0}.
    Returns `(intercept, coef)` where `coef` has shape `(D,)`.
    """
    p0 = float(np.clip(prior_p, 1e-4, 1.0 - 1e-4))
    b0_prior = math.log(p0 / (1.0 - p0))
    n, d = X.shape
    if n == 0:
        return b0_prior, np.zeros(d, dtype=np.float64)
    # Shrink the intercept alone if the sample cannot support a slope.
    y_sum = float(y.sum())
    if d == 0 or n < 4 or y_sum == 0.0 or y_sum == float(n):
        p_hat = (y_sum + 1.0 * p0) / (n + 1.0)
        p_hat = float(np.clip(p_hat, 1e-4, 1.0 - 1e-4))
        return math.log(p_hat / (1.0 - p_hat)), np.zeros(d, dtype=np.float64)

    # Augment X with column of ones at index 0
    Xa = np.empty((n, d + 1), dtype=np.float64)
    Xa[:, 0] = 1.0
    Xa[:, 1:] = X
    beta = np.zeros(d + 1, dtype=np.float64)
    beta[0] = b0_prior
    pen = np.empty(d + 1, dtype=np.float64)
    pen[0] = lam_intercept
    pen[1:] = lam_coef
    b_prior = np.zeros(d + 1, dtype=np.float64)
    b_prior[0] = b0_prior

    def _obj(b: np.ndarray) -> float:
        eta = np.clip(Xa @ b, -30.0, 30.0)
        # log(1 + exp(eta)) - y * eta stable form:
        nll = float(np.sum(np.logaddexp(0.0, eta) - y * eta))
        diff = b - b_prior
        return nll + 0.5 * float(np.sum(pen * diff * diff))

    cur_obj = _obj(beta)
    for _ in range(max_iter):
        eta = np.clip(Xa @ beta, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-eta))
        w = np.maximum(p * (1.0 - p), 1e-6)
        grad = Xa.T @ (p - y) + pen * (beta - b_prior)
        H = (Xa.T * w) @ Xa
        H[np.arange(d + 1), np.arange(d + 1)] += pen
        try:
            step = np.linalg.solve(H, grad)
        except np.linalg.LinAlgError:
            H[np.arange(d + 1), np.arange(d + 1)] += 1e-3
            step = np.linalg.solve(H, grad)
        # Monotone backtracking line search
        alpha = 1.0
        accepted = False
        for _ in range(10):
            cand = beta - alpha * step
            c_obj = _obj(cand)
            if c_obj <= cur_obj + 1e-12:
                beta = cand
                accepted = True
                delta = cur_obj - c_obj
                cur_obj = c_obj
                break
            alpha *= 0.5
        if not accepted or delta < tol:
            break
    return float(beta[0]), beta[1:].copy()


def predict_ridge_logistic(
    X: np.ndarray,
    intercept: float,
    coef: np.ndarray,
    *,
    error: float = ERROR_RATE,
) -> np.ndarray:
    """Predict error-bounded Bernoulli probabilities in [error, 1 - error]."""
    if X.shape[0] == 0:
        return np.empty(0, dtype=np.float64)
    eta = intercept + (X @ coef if len(coef) > 0 else 0.0)
    p = sigmoid(eta)
    return np.clip(p, error, 1.0 - error)
