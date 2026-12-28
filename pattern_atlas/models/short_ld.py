"""Short-LD 0.5 cM multi-marker local haplotype mixture model (K = 1..4 templates + background)."""
from __future__ import annotations

import math
from typing import Any

import numpy as np

WINDOW_CM = 0.5
MIN_WINDOW_MARKERS = 12
MIN_REF_COVER = 0.30
MIN_REF_FREQ = 0.03
MAX_REF_FREQ = 0.97
MIN_OBS_WINDOW = 6
MIN_TEMPLATE_MASS = 10.0
MIN_BIC_GAIN = 10.0
MIN_TEMPLATE_DIFF = 0.08
MAX_TEMPLATES = 4
ERROR_RATE = 0.005


def single_draws(raw: np.ndarray) -> np.ndarray:
    """Map packed dosages (0, 1=het, 2, 3=missing) to unambiguous single draws (0, -1, 1, -1)."""
    return np.array([0, -1, 1, -1], dtype=np.int8)[raw]


def evidence_probs(p: np.ndarray, e: float = ERROR_RATE) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    s = 1.0 - 2.0 * e
    bg = e + s * p
    lo = e + s * 0.5 * p
    hi = e + s * 0.5 * (1.0 + p)
    return np.clip(bg, 1e-6, 1.0 - 1e-6), np.clip(lo, 1e-6, 1.0 - 1e-6), np.clip(hi, 1e-6, 1.0 - 1e-6)


def project_templates(
    data: np.ndarray,
    p: np.ndarray,
    templates: np.ndarray,
    prior: np.ndarray,
    min_obs: int = MIN_OBS_WINDOW,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Project observations onto K templates + background. Returns (resp (K, N), valid (N,), n_obs (N,))."""
    zeros = (data == 0).astype(np.float64)
    ones = (data == 1).astype(np.float64)
    n_obs = (data >= 0).sum(axis=1)
    valid = n_obs >= min_obs
    bg, lo, hi = evidence_probs(p)
    q = np.clip(lo[None, :] + (hi - lo)[None, :] * templates, 1e-6, 1.0 - 1e-6)
    ll = zeros @ np.log((1.0 - q) / (1.0 - bg[None, :])).T + ones @ np.log(q / bg[None, :]).T
    log_w = np.column_stack([np.zeros(len(data), dtype=np.float64), ll]) + np.log(np.clip(prior, 1e-12, 1.0))[None, :]
    log_w -= log_w.max(axis=1, keepdims=True)
    w = np.exp(log_w)
    w /= w.sum(axis=1, keepdims=True)
    resp = w[:, 1:].T
    resp[:, ~valid] = np.nan
    return resp, valid, n_obs


def _kmeans_init(emb: np.ndarray, k: int) -> np.ndarray:
    n = len(emb)
    norms = (emb ** 2).sum(axis=1)
    centers = [emb[int(np.argmax(norms))].copy()]
    for _ in range(1, k):
        d2 = np.min([((emb - c[None, :]) ** 2).sum(axis=1) for c in centers], axis=0)
        centers.append(emb[int(np.argmax(d2))].copy())
    C = np.stack(centers, axis=0)
    labels = np.zeros(n, dtype=np.int64)
    for _ in range(10):
        d2 = ((emb[:, None, :] - C[None, :, :]) ** 2).sum(axis=2)
        new_l = np.argmin(d2, axis=1)
        if np.array_equal(new_l, labels):
            break
        labels = new_l
        for j in range(k):
            mask = labels == j
            if np.any(mask):
                C[j] = emb[mask].mean(axis=0)
    return labels


def fit_local_templates(
    data: np.ndarray,
    p: np.ndarray,
    *,
    init_method: str = "gram",
) -> dict[str, Any] | None:
    """Fit K in {1..4} multi-marker local haplotypes + background via integrated-evidence EM."""
    n_obs = (data >= 0).sum(axis=1)
    valid = n_obs >= MIN_OBS_WINDOW
    n_valid = int(valid.sum())
    if n_valid < 25 or len(p) < MIN_WINDOW_MARKERS:
        return None
    zeros = (data == 0).astype(np.float64)
    ones = (data == 1).astype(np.float64)
    bg, lo, hi = evidence_probs(p)
    zero_ll = zeros * np.log((1.0 - lo) / (1.0 - bg)) + ones * np.log(lo / bg)
    one_ll = zeros * np.log((1.0 - hi) / (1.0 - bg)) + ones * np.log(hi / bg)

    v_idx = np.flatnonzero(valid)
    g_std = (ones[v_idx] - (zeros[v_idx] + ones[v_idx]) * bg[None, :]) / np.sqrt(bg * (1.0 - bg))[None, :]
    if init_method == "gram":
        kernel = g_std @ g_std.T
        np.fill_diagonal(kernel, 0.0)
        degree = kernel.sum(axis=1)
        centered = kernel - kernel.mean(axis=1, keepdims=True)
        centered -= centered.mean(axis=0, keepdims=True)
        _, eigvecs = np.linalg.eigh(centered)
        top_d = min(4, eigvecs.shape[1])
        emb = eigvecs[:, -top_d:][:, ::-1]
    elif init_method == "svd":
        # Linear-time O(N M^2) embedding for large non-IBD catalogs (M << N).
        col_sums = g_std.sum(axis=0)
        diag = (g_std ** 2).sum(axis=1)
        degree = g_std @ col_sums - diag
        x = g_std - g_std.mean(axis=0, keepdims=True)
        xtx = x.T @ x
        _, eigvecs_m = np.linalg.eigh(xtx)
        top_d = min(4, eigvecs_m.shape[1])
        v_top = eigvecs_m[:, -top_d:][:, ::-1]
        emb = x @ v_top
        for j in range(top_d):
            col = emb[:, j]
            pivot = int(np.argmax(np.abs(col)))
            if col[pivot] < 0.0:
                emb[:, j] = -col
    else:
        raise ValueError(f"Unknown init_method {init_method!r}; expected 'gram' or 'svd'")

    best_obj = MIN_BIC_GAIN
    best_model: dict[str, Any] | None = None

    for k in range(1, MAX_TEMPLATES + 1):
        weights = np.zeros((k, len(data)), dtype=np.float64)
        if k == 1:
            med = float(np.median(degree))
            weights[0, v_idx] = np.where(degree >= med, 0.92, 0.25)
        else:
            labs = _kmeans_init(emb[:, : min(k, top_d)], k)
            for j in range(k):
                weights[j, v_idx[labs == j]] = 0.90
        for step in range(10):
            mass = weights.sum(axis=1)
            bg_mass = max(0.0, float(n_valid) - float(mass.sum()))
            pi = np.r_[bg_mass, mass] + 1.0
            pi /= pi.sum()
            z0 = np.log(np.clip(1.0 - p, 1e-12, 1.0))[None, :] + weights @ zero_ll
            z1 = np.log(np.clip(p, 1e-12, 1.0))[None, :] + weights @ one_ll
            norm = np.logaddexp(z0, z1)
            seq = np.exp(z1 - norm)
            if step < 9:
                resp, _, _ = project_templates(data, p, seq, pi, min_obs=MIN_OBS_WINDOW)
                weights = np.nan_to_num(resp, nan=0.0)
        mass = weights.sum(axis=1)
        if float(mass.min()) < MIN_TEMPLATE_MASS:
            continue
        distinct = True
        for a in range(k):
            for b in range(a + 1, k):
                if float(np.abs(seq[a] - seq[b]).mean()) < MIN_TEMPLATE_DIFF:
                    distinct = False
                    break
            if not distinct:
                break
        if not distinct:
            continue
        alloc = np.vstack([np.maximum(0.0, 1.0 - weights.sum(axis=0)), weights])[:, valid]
        penalty = float((alloc * np.log(np.maximum(alloc, 1e-30) / pi[:, None])).sum())
        obj = float(norm.sum()) - penalty - 0.5 * k * math.log(n_valid)
        if obj > best_obj:
            best_obj = obj
            order = np.argsort(-mass, kind="mergesort")
            pi_ord = np.r_[pi[0], pi[1:][order]]
            best_model = {"seq": seq[order], "prior": pi_ord, "mass": mass[order], "obj": obj, "k": k}
    return best_model
