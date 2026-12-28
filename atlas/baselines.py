"""Out-of-chromosome ancestry PCs (chr1-19), regularized predictors, and PC-stratified controls."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from records_io import PCA_CHROMS, PCA_COMPONENTS, require, unpack_dosage


@dataclass
class PCAModel:
    cols: np.ndarray        # (M,) global marker indices on chr1-19
    mu: np.ndarray          # (M,) reference allele-1 frequency
    sd: np.ndarray          # (M,) reference binomial std sqrt(mu*(1-mu))
    V: np.ndarray           # (M, K) right singular vectors
    singular_values: np.ndarray  # (K,)
    variance_explained: np.ndarray  # (K,)


def _dosage_to_allele_frac(raw: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Map packed dosages (0, 1, 2, 3=missing) to allele-1 fraction (0, 0.5, 1) and observed mask."""
    obs = raw != 3
    g = np.where(raw == 2, 1.0, np.where(raw == 1, 0.5, 0.0))
    return g, obs


def fit_out_of_chrom_pca(
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    ref_rows: np.ndarray,
    n_components: int = PCA_COMPONENTS,
    bin_cm: float = 0.25,
    min_cover: float = 0.40,
    min_maf: float = 0.05,
) -> PCAModel:
    """Fit top K ancestry PCs strictly on chr1-19 transversions using only reference rows."""
    ref_rows = np.asarray(ref_rows, dtype=np.int64)
    selected_cols: list[int] = []
    selected_mu: list[float] = []

    for c in PCA_CHROMS:
        if c not in tv_map:
            continue
        cm, cols = tv_map[c]
        if len(cols) == 0:
            continue
        raw = unpack_dosage(packed, ref_rows, cols)
        g, obs = _dosage_to_allele_frac(raw)
        n_obs = obs.sum(axis=0)
        cover = n_obs / max(1, len(ref_rows))
        mu = (g * obs).sum(axis=0) / np.maximum(n_obs, 1)
        maf = np.minimum(mu, 1.0 - mu)
        elig = (cover >= min_cover) & (maf >= min_maf)
        if not np.any(elig):
            continue
        e_idx = np.flatnonzero(elig)
        bins = np.floor(cm[e_idx] / bin_cm).astype(np.int64)
        # Pick 1 highest-callability eligible marker per 0.25 cM bin, tie-breaking by map order
        best_by_bin: dict[int, tuple[float, int, int]] = {}
        for j in e_idx:
            b = int(np.floor(cm[j] / bin_cm))
            cand = (float(cover[j]), -int(cols[j]), int(j))
            prev = best_by_bin.get(b)
            if prev is None or cand > prev:
                best_by_bin[b] = cand
        for b in sorted(best_by_bin):
            j = best_by_bin[b][2]
            selected_cols.append(int(cols[j]))
            selected_mu.append(float(mu[j]))

    require(len(selected_cols) >= n_components * 10, f"Too few chr1-19 PCA markers: {len(selected_cols)}")
    pca_cols = np.array(selected_cols, dtype=np.int64)
    mu_arr = np.array(selected_mu, dtype=np.float64)
    sd_arr = np.sqrt(np.clip(mu_arr * (1.0 - mu_arr), 1e-6, None))

    raw_ref = unpack_dosage(packed, ref_rows, pca_cols)
    g_ref, obs_ref = _dosage_to_allele_frac(raw_ref)
    Z = np.where(obs_ref, (g_ref - mu_arr[None, :]) / sd_arr[None, :], 0.0)
    # Center columns on reference rows after zero-imputing missing entries
    Z -= Z.mean(axis=0, keepdims=True)
    _, s, vt = np.linalg.svd(Z, full_matrices=False)
    k = min(n_components, vt.shape[0])
    V = vt[:k].T.copy()
    # Deterministic sign convention: largest-magnitude loading per PC is positive
    for j in range(k):
        idx = int(np.argmax(np.abs(V[:, j])))
        if V[idx, j] < 0.0:
            V[:, j] = -V[:, j]
    total_var = float((s ** 2).sum())
    var_exp = (s[:k] ** 2) / max(total_var, 1e-12)
    return PCAModel(
        cols=pca_cols,
        mu=mu_arr,
        sd=sd_arr,
        V=V,
        singular_values=s[:k].copy(),
        variance_explained=var_exp,
    )


def project_pca_ridge(
    packed: np.ndarray,
    rows: np.ndarray,
    model: PCAModel,
    lam: float = 0.01,
    chunk_size: int = 256,
) -> tuple[np.ndarray, np.ndarray]:
    """Observed-marker ridge projection onto chr1-19 PCs, avoiding low-coverage origin shrinkage."""
    rows = np.asarray(rows, dtype=np.int64)
    n = len(rows)
    k = model.V.shape[1]
    scores = np.zeros((n, k), dtype=np.float64)
    coverage = np.zeros(n, dtype=np.float64)
    V = model.V
    VV = (V[:, :, None] * V[:, None, :]).reshape(V.shape[0], k * k)
    eye = lam * np.eye(k, dtype=np.float64)[None, :, :]

    for start in range(0, n, chunk_size):
        end = min(n, start + chunk_size)
        raw = unpack_dosage(packed, rows[start:end], model.cols)
        g, obs = _dosage_to_allele_frac(raw)
        obs_f = obs.astype(np.float64)
        coverage[start:end] = obs_f.mean(axis=1)
        Z = np.where(obs, (g - model.mu[None, :]) / model.sd[None, :], 0.0)
        A = (obs_f @ VV).reshape(end - start, k, k) + eye
        rhs = Z @ V
        scores[start:end] = np.linalg.solve(A, rhs[:, :, None])[:, :, 0]
    return scores, coverage


def tech_design_matrix(pcs: np.ndarray, assay: np.ndarray, coverage: np.ndarray) -> np.ndarray:
    """Build [PC1..PC10, assay_shotgun, assay_other, coverage] covariate matrix."""
    assay = np.asarray(assay, dtype=np.int64)
    cov = np.asarray(coverage, dtype=np.float64)
    a1 = (assay == 1).astype(np.float64)[:, None]
    a2 = (assay == 2).astype(np.float64)[:, None]
    return np.hstack([np.asarray(pcs, dtype=np.float64), a1, a2, cov[:, None]])


def _sigmoid(x: np.ndarray) -> np.ndarray:
    x_clip = np.clip(x, -35.0, 35.0)
    return 1.0 / (1.0 + np.exp(-x_clip))


def expected_binary_brier(y: np.ndarray, p: np.ndarray, w: np.ndarray | None = None) -> float:
    """Weighted expected binary Brier loss y*(1-p)^2 + (1-y)*p^2."""
    y = np.asarray(y, dtype=np.float64)
    p = np.clip(np.asarray(p, dtype=np.float64), 1e-12, 1.0 - 1e-12)
    loss = y * (1.0 - p) ** 2 + (1.0 - y) * (p ** 2)
    if w is None:
        return float(loss.mean()) if len(loss) else float("nan")
    w = np.asarray(w, dtype=np.float64)
    denom = float(w.sum())
    return float((w * loss).sum() / denom) if denom > 0 else float("nan")


def expected_binary_logloss(y: np.ndarray, p: np.ndarray, w: np.ndarray | None = None) -> float:
    """Weighted binary cross-entropy loss."""
    y = np.asarray(y, dtype=np.float64)
    p = np.clip(np.asarray(p, dtype=np.float64), 1e-12, 1.0 - 1e-12)
    loss = -(y * np.log(p) + (1.0 - y) * np.log(1.0 - p))
    if w is None:
        return float(loss.mean()) if len(loss) else float("nan")
    w = np.asarray(w, dtype=np.float64)
    denom = float(w.sum())
    return float((w * loss).sum() / denom) if denom > 0 else float("nan")


@dataclass
class LogisticModel:
    beta: np.ndarray        # (1 + D,) intercept + standardized feature coefficients
    mean: np.ndarray        # (D,)
    scale: np.ndarray       # (D,)
    deviance: float

    def predict(self, X: np.ndarray) -> np.ndarray:
        X = np.asarray(X, dtype=np.float64)
        if X.ndim == 1:
            X = X[:, None]
        if X.shape[1] == 0:
            eta = np.full(X.shape[0], self.beta[0], dtype=np.float64)
        else:
            Xs = (X - self.mean[None, :]) / self.scale[None, :]
            eta = self.beta[0] + Xs @ self.beta[1:]
        return _sigmoid(eta)


def fit_logistic_ridge(
    X: np.ndarray,
    y: np.ndarray,
    w: np.ndarray | None = None,
    lam: float = 1.0,
    max_iter: int = 25,
) -> LogisticModel:
    """Deterministic L2-regularized logistic regression (IRLS) for y in [0, 1]."""
    X = np.asarray(X, dtype=np.float64)
    if X.ndim == 1:
        X = X[:, None]
    y = np.clip(np.asarray(y, dtype=np.float64), 0.0, 1.0)
    n, d = X.shape
    w_arr = np.ones(n, dtype=np.float64) if w is None else np.asarray(w, dtype=np.float64)
    w_sum = max(float(w_arr.sum()), 1e-12)

    if d == 0:
        p0 = float(np.clip(((w_arr * y).sum() + 0.5) / (w_sum + 1.0), 1e-6, 1.0 - 1e-6))
        beta = np.array([np.log(p0 / (1.0 - p0))], dtype=np.float64)
        p_hat = np.full(n, p0, dtype=np.float64)
        dev = 2.0 * float((w_arr * -(y * np.log(p_hat) + (1.0 - y) * np.log(1.0 - p_hat))).sum())
        return LogisticModel(beta=beta, mean=np.zeros(0), scale=np.ones(0), deviance=dev)

    mean = (w_arr[:, None] * X).sum(axis=0) / w_sum
    var = (w_arr[:, None] * (X - mean[None, :]) ** 2).sum(axis=0) / w_sum
    scale = np.where(var > 1e-12, np.sqrt(var), 1.0)
    Xs = (X - mean[None, :]) / scale[None, :]
    Xd = np.column_stack([np.ones(n, dtype=np.float64), Xs])

    p0 = float(np.clip(((w_arr * y).sum() + 0.5) / (w_sum + 1.0), 1e-6, 1.0 - 1e-6))
    beta = np.zeros(d + 1, dtype=np.float64)
    beta[0] = np.log(p0 / (1.0 - p0))
    pen_diag = np.r_[1e-8, np.full(d, lam, dtype=np.float64)]
    pen = np.diag(pen_diag)

    def objective(b_vec: np.ndarray) -> float:
        eta = np.clip(Xd @ b_vec, -35.0, 35.0)
        # Numerically stable softplus cross-entropy: log(1 + exp(eta)) - y * eta
        ce = np.logaddexp(0.0, eta) - y * eta
        return float((w_arr * ce).sum()) + 0.5 * float((pen_diag * (b_vec ** 2)).sum())

    cur_obj = objective(beta)
    for _ in range(max_iter):
        p = _sigmoid(Xd @ beta)
        wt = np.maximum(w_arr * p * (1.0 - p), 1e-9)
        grad = Xd.T @ (w_arr * (p - y)) + pen_diag * beta
        hess = (Xd.T * wt[None, :]) @ Xd + pen
        try:
            direction = -np.linalg.solve(hess, grad)
        except np.linalg.LinAlgError:
            break
        slope = float(grad @ direction)
        if slope >= -1e-12:
            break
        alpha = 1.0
        accepted = False
        for _ in range(20):
            cand = beta + alpha * direction
            cand_obj = objective(cand)
            if cand_obj <= cur_obj + 1e-4 * alpha * slope:
                beta = cand
                cur_obj = cand_obj
                accepted = True
                break
            alpha *= 0.5
        if not accepted or float(np.max(np.abs(alpha * direction))) < 1e-7:
            break

    eta_hat = np.clip(Xd @ beta, -35.0, 35.0)
    dev = 2.0 * float((w_arr * (np.logaddexp(0.0, eta_hat) - y * eta_hat)).sum())
    return LogisticModel(beta=beta, mean=mean, scale=scale, deviance=dev)


def auc_score(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact tie-aware Mann-Whitney ROC AUC."""
    y = np.asarray(y_true, dtype=bool)
    s = np.asarray(scores, dtype=np.float64)
    n_pos = int(y.sum())
    n_neg = int((~y).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(s, kind="mergesort")
    s_sorted = s[order]
    y_sorted = y[order]
    ranks = np.empty(len(s), dtype=np.float64)
    i = 0
    while i < len(s):
        j = i + 1
        while j < len(s) and s_sorted[j] == s_sorted[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[i:j] = avg_rank
        i = j
    rank_sum_pos = float(ranks[y_sorted].sum())
    return float((rank_sum_pos - 0.5 * n_pos * (n_pos + 1)) / (n_pos * n_neg))


def clustered_bootstrap_gain_ci(
    y: np.ndarray,
    p_comp: np.ndarray,
    p_model: np.ndarray,
    cluster_ids: np.ndarray,
    w: np.ndarray | None = None,
    n_boot: int = 400,
    seed: int = 94006,
) -> tuple[float, float, float]:
    """Clustered bootstrap 95% CI for Brier gain loss(p_comp) - loss(p_model)."""
    y = np.asarray(y, dtype=np.float64)
    p_comp = np.clip(np.asarray(p_comp, dtype=np.float64), 1e-12, 1.0 - 1e-12)
    p_model = np.clip(np.asarray(p_model, dtype=np.float64), 1e-12, 1.0 - 1e-12)
    w_arr = np.ones(len(y), dtype=np.float64) if w is None else np.asarray(w, dtype=np.float64)
    loss_c = y * (1.0 - p_comp) ** 2 + (1.0 - y) * (p_comp ** 2)
    loss_m = y * (1.0 - p_model) ** 2 + (1.0 - y) * (p_model ** 2)
    diff = w_arr * (loss_c - loss_m)
    point = float(diff.sum() / max(float(w_arr.sum()), 1e-12))

    _, inv = np.unique(np.asarray(cluster_ids), return_inverse=True)
    n_clust = int(inv.max()) + 1 if len(inv) else 0
    if n_clust < 2:
        return point, point, point
    c_diff = np.bincount(inv, weights=diff, minlength=n_clust)
    c_w = np.bincount(inv, weights=w_arr, minlength=n_clust)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_clust, size=(n_boot, n_clust))
    gains = c_diff[idx].sum(axis=1) / np.maximum(c_w[idx].sum(axis=1), 1e-12)
    lo, hi = np.quantile(gains, [0.025, 0.975])
    return point, float(lo), float(hi)


def build_pc_strata(
    pcs: np.ndarray,
    assay: np.ndarray,
    coverage: np.ndarray,
    target_size: int = 16,
    n_pc_dims: int = 4,
) -> tuple[np.ndarray, int]:
    """Deterministic PC-stratified k-d tree within (assay, coverage_tertile)."""
    n = len(pcs)
    assay = np.asarray(assay, dtype=np.int64)
    cov = np.asarray(coverage, dtype=np.float64)
    labels = np.empty(n, dtype=np.int64)
    next_label = 0

    def split_bucket(indices: np.ndarray, depth: int) -> None:
        nonlocal next_label
        if len(indices) < 2 * target_size:
            labels[indices] = next_label
            next_label += 1
            return
        dim = depth % min(n_pc_dims, pcs.shape[1])
        order = indices[np.argsort(pcs[indices, dim], kind="mergesort")]
        mid = len(order) // 2
        split_bucket(order[:mid], depth + 1)
        split_bucket(order[mid:], depth + 1)

    for a_val in sorted(set(assay.tolist())):
        a_idx = np.flatnonzero(assay == a_val)
        if len(a_idx) < 2 * target_size:
            split_bucket(a_idx, 0)
            continue
        # Coverage tertiles within assay class
        order = a_idx[np.argsort(cov[a_idx], kind="mergesort")]
        n_groups = 3 if len(order) >= 3 * target_size else 2
        for g in range(n_groups):
            lo = (g * len(order)) // n_groups
            hi = ((g + 1) * len(order)) // n_groups
            split_bucket(order[lo:hi], 0)

    counts = np.bincount(labels)
    exchangeable = int(counts[counts > 1].sum())
    return labels, exchangeable


def permute_within_strata(rng: np.random.Generator, labels: np.ndarray) -> np.ndarray:
    """Permute indices strictly within each stratum."""
    labels = np.asarray(labels, dtype=np.int64)
    ordered = np.argsort(labels, kind="mergesort")
    out = np.empty(len(labels), dtype=np.int64)
    out[ordered] = ordered[np.lexsort((rng.random(len(labels)), labels[ordered]))]
    return out
