"""Fit Atlas-specific ancestry controls to discovery rows and apply to held-out rows."""
from __future__ import annotations

from collections import defaultdict
import math
from typing import TYPE_CHECKING

import numpy as np

from ..models.correlations import standardize_residuals

if TYPE_CHECKING:
    from .evolution import EvolutionState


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


def compute_horizon_residuals(
    st: EvolutionState,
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
    if mode not in ("raw", "pc10", "pc20p"):
        raise ValueError(f"Unknown ancestry control {mode!r}")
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
                beta = fit_ridge_logistic_irls(xd, yd_o, ridge_diag)
                mu_d = 1.0 / (1.0 + np.exp(-np.clip(xd @ beta, -14.0, 14.0)))
                res_d[od, local_j] = yd_o - mu_d
                if int(or_.sum()) > 0:
                    xr = np.column_stack([x_base_r[or_], cfr[or_]])
                    mu_r = 1.0 / (1.0 + np.exp(-np.clip(xr @ beta, -14.0, 14.0)))
                    res_r[or_, local_j] = yr[or_] - mu_r

    return standardize_residuals(res_d, obs_d), obs_d, standardize_residuals(res_r, obs_r), obs_r
