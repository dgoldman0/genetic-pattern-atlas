"""Reusable primitives for cis-hitchhiking, selective-sweep, and confound-calibrated pattern audits."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.stats import t as student_t

from .hypergraph import fit_single_locus_marginal_logistic, posterior_to_llr
from .sampling import deterministic_seed

# Exact 4-state binary basis for two disjoint cis sub-blocks (g_A, g_B) in {0, 1}^2.
STATES_2 = np.array([[0, 0], [0, 1], [1, 0], [1, 1]], dtype=np.float64)
PHI_2 = np.column_stack([STATES_2[:, 0], STATES_2[:, 1], STATES_2[:, 0] * STATES_2[:, 1]])


def _sigmoid(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -30.0, 30.0)))


def _logsumexp_rows(a: np.ndarray) -> np.ndarray:
    mx = a.max(axis=1, keepdims=True)
    return mx[:, 0] + np.log(np.exp(a - mx).sum(axis=1))


def _pair_prior_logprobs(eta_a: np.ndarray, eta_b: np.ndarray, theta: np.ndarray) -> np.ndarray:
    base = eta_a[:, None] * STATES_2[None, :, 0] + eta_b[:, None] * STATES_2[None, :, 1]
    logits = base + (PHI_2 @ theta)[None, :]
    return logits - _logsumexp_rows(logits)[:, None]


def _pair_obs_ll(llr_a: np.ndarray, llr_b: np.ndarray) -> np.ndarray:
    return llr_a[:, None] * STATES_2[None, :, 0] + llr_b[:, None] * STATES_2[None, :, 1]


def fit_pair_loglinear(
    llr_a: np.ndarray,
    llr_b: np.ndarray,
    eta_a: np.ndarray,
    eta_b: np.ndarray,
    *,
    weights: np.ndarray | None = None,
    lam: float = 1.0,
    max_iter: int = 35,
    tol: float = 1e-8,
    fix_j_zero: bool = False,
) -> dict[str, Any]:
    """Fit exact 4-state latent binary cis-coupling model (delta_A, delta_B, J_AB).

    When `fix_j_zero=True`, fits only `(delta_A, delta_B)` with `J_AB = 0` (the nested
    independent baseline `M_0` calibrated to the same subset).
    """
    la = np.asarray(llr_a, dtype=np.float64)
    lb = np.asarray(llr_b, dtype=np.float64)
    ea = np.asarray(eta_a, dtype=np.float64)
    eb = np.asarray(eta_b, dtype=np.float64)
    n = len(la)
    if n == 0:
        return {"theta": np.zeros(3, dtype=np.float64), "ll": 0.0, "se_j": math.nan, "converged": False}
    w = np.ones(n, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)

    phi = PHI_2[:, :2] if fix_j_zero else PHI_2
    k = phi.shape[1]
    theta = np.zeros(k, dtype=np.float64)
    obs_ll = _pair_obs_ll(la, lb)
    base = ea[:, None] * STATES_2[None, :, 0] + eb[:, None] * STATES_2[None, :, 1]

    def eval_obj(th: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
        logits = base + (phi @ th)[None, :]
        lse_p = _logsumexp_rows(logits)
        q = np.exp(logits - lse_p[:, None])
        joint = logits - lse_p[:, None] + obs_ll
        lse_j = _logsumexp_rows(joint)
        p_post = np.exp(joint - lse_j[:, None])
        ll = float(np.dot(w, lse_j))
        obj = ll - 0.5 * lam * float(np.dot(th, th))
        return obj, p_post, q, lse_j

    obj, p_post, q, _ = eval_obj(theta)
    converged = False
    for _ in range(max_iter):
        e_post = p_post @ phi          # (N, k)
        e_prior = q @ phi              # (N, k)
        grad = (w[:, None] * (e_post - e_prior)).sum(axis=0) - lam * theta

        # Exact negative Hessian: sum_i w_i [Cov_prior(phi) - Cov_post(phi)] + lam I.
        # Use Gauss-Newton / prior-covariance Fisher majorizer when indefinite so Newton stays ascent.
        wp = w[:, None] * q
        cov_prior = np.einsum("ns,sa,sb->ab", wp, phi, phi) - (w[:, None] * e_prior).T @ e_prior
        wj = w[:, None] * p_post
        cov_post = np.einsum("ns,sa,sb->ab", wj, phi, phi) - (w[:, None] * e_post).T @ e_post
        neg_h = cov_prior - cov_post + lam * np.eye(k)
        eigvals = np.linalg.eigvalsh(neg_h)
        if eigvals.min() <= 1e-6:
            neg_h = cov_prior + lam * np.eye(k)
        try:
            step = np.linalg.solve(neg_h, grad)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(neg_h + 1e-4 * np.eye(k), grad, rcond=None)[0]
        if float(np.dot(grad, step)) <= 0.0:
            step = np.linalg.solve(cov_prior + (lam + 1e-3) * np.eye(k), grad)
        snorm = float(np.linalg.norm(step))
        if snorm > 3.0:
            step = step * (3.0 / snorm)

        alpha = 1.0
        accepted = False
        for _ in range(12):
            cand = theta + alpha * step
            cand_obj, cand_p, cand_q, _ = eval_obj(cand)
            if cand_obj >= obj - 1e-12:
                theta, obj, p_post, q = cand, cand_obj, cand_p, cand_q
                accepted = True
                break
            alpha *= 0.5
        if not accepted or float(np.max(np.abs(alpha * step))) < tol:
            converged = True
            break

    full_theta = np.zeros(3, dtype=np.float64)
    full_theta[:k] = theta
    ll_final = float(np.dot(w, _logsumexp_rows(_pair_prior_logprobs(ea, eb, full_theta) + obs_ll)))

    se_j = math.nan
    if not fix_j_zero:
        wp = w[:, None] * q
        cov_prior = np.einsum("ns,sa,sb->ab", wp, PHI_2, PHI_2) - (w[:, None] * (q @ PHI_2)).T @ (q @ PHI_2)
        wj = w[:, None] * p_post
        cov_post = np.einsum("ns,sa,sb->ab", wj, PHI_2, PHI_2) - (w[:, None] * (p_post @ PHI_2)).T @ (p_post @ PHI_2)
        info = cov_prior - cov_post + lam * np.eye(3)
        if np.linalg.eigvalsh(info).min() <= 1e-6:
            info = cov_prior + lam * np.eye(3)
        try:
            cov_th = np.linalg.inv(info)
            if cov_th[2, 2] > 0.0:
                se_j = float(math.sqrt(cov_th[2, 2]))
        except np.linalg.LinAlgError:
            pass

    return {
        "theta": full_theta,
        "j_ab": float(full_theta[2]),
        "se_j": se_j,
        "ll": ll_final,
        "converged": converged,
    }


def score_pair_loglinear(
    llr_a: np.ndarray,
    llr_b: np.ndarray,
    eta_a: np.ndarray,
    eta_b: np.ndarray,
    theta: np.ndarray,
    *,
    theta_null: np.ndarray | None = None,
) -> dict[str, Any]:
    """Evaluate exact per-individual and total held-out log-likelihood gain `M_pair - M_0`."""
    la = np.asarray(llr_a, dtype=np.float64)
    lb = np.asarray(llr_b, dtype=np.float64)
    ea = np.asarray(eta_a, dtype=np.float64)
    eb = np.asarray(eta_b, dtype=np.float64)
    if len(la) == 0:
        return {"ll_pair": 0.0, "ll_0": 0.0, "dll": 0.0, "mean_dll": 0.0, "dll_vec": np.zeros(0)}
    obs_ll = _pair_obs_ll(la, lb)
    ll_pair_vec = _logsumexp_rows(_pair_prior_logprobs(ea, eb, np.asarray(theta, dtype=np.float64)) + obs_ll)
    th0 = np.zeros(3, dtype=np.float64) if theta_null is None else np.asarray(theta_null, dtype=np.float64)
    ll_0_vec = _logsumexp_rows(_pair_prior_logprobs(ea, eb, th0) + obs_ll)
    dll_vec = ll_pair_vec - ll_0_vec
    return {
        "ll_pair": float(ll_pair_vec.sum()),
        "ll_0": float(ll_0_vec.sum()),
        "dll": float(dll_vec.sum()),
        "mean_dll": float(dll_vec.mean()),
        "dll_vec": dll_vec,
    }


def heldout_pair_score_test(
    llr_a: np.ndarray,
    llr_b: np.ndarray,
    eta_a: np.ndarray,
    eta_b: np.ndarray,
    *,
    lam: float = 1.0,
) -> dict[str, float]:
    """Fit `M_0` (`J=0`) and `M_pair` on held-out observations and return `z_J_held` and `J_held`."""
    la = np.asarray(llr_a, dtype=np.float64)
    lb = np.asarray(llr_b, dtype=np.float64)
    ea = np.asarray(eta_a, dtype=np.float64)
    eb = np.asarray(eta_b, dtype=np.float64)
    if len(la) < 10:
        return {"j_held": 0.0, "se_j_held": math.nan, "z_j_held": 0.0, "lrt_dll": 0.0}
    fit0 = fit_pair_loglinear(la, lb, ea, eb, lam=lam, fix_j_zero=True)
    fit1 = fit_pair_loglinear(la, lb, ea, eb, lam=lam, fix_j_zero=False)

    # Exact score statistic at J = 0 using observed Fisher information on (delta_A, delta_B, J)
    obs_ll = _pair_obs_ll(la, lb)
    log_q0 = _pair_prior_logprobs(ea, eb, fit0["theta"])
    q0 = np.exp(log_q0)
    joint0 = log_q0 + obs_ll
    p0 = np.exp(joint0 - _logsumexp_rows(joint0)[:, None])
    score_vec = (p0 @ PHI_2) - (q0 @ PHI_2)  # (N, 3)
    u_j = float(score_vec[:, 2].sum())
    # Empirical score covariance (Louis / sandwich variance of score at J=0)
    s_centered = score_vec - score_vec.mean(axis=0, keepdims=True)
    info = s_centered.T @ s_centered + 1e-6 * np.eye(3)
    try:
        v_j = float(info[2, 2] - info[2, :2] @ np.linalg.solve(info[:2, :2], info[:2, 2]))
    except np.linalg.LinAlgError:
        v_j = float(info[2, 2])
    z_score = u_j / math.sqrt(max(v_j, 1e-9))
    return {
        "j_held": float(fit1["j_ab"]),
        "se_j_held": float(fit1["se_j"]),
        "z_j_held": float(z_score),
        "lrt_dll": float(max(0.0, fit1["ll"] - fit0["ll"])),
    }


def partial_ols_slope(
    y: np.ndarray,
    x: np.ndarray,
    cov_z: np.ndarray | None = None,
) -> dict[str, float | int]:
    """Exact Frisch-Waugh-Lovell partial slope, t-stat, two-sided p-value, and partial R^2."""
    yv = np.asarray(y, dtype=np.float64)
    xv = np.asarray(x, dtype=np.float64)
    n = len(yv)
    if cov_z is None or cov_z.size == 0:
        z = np.ones((n, 1), dtype=np.float64)
    else:
        zc = np.asarray(cov_z, dtype=np.float64)
        z = np.column_stack([np.ones(n, dtype=np.float64), zc])
    p = z.shape[1]
    df = n - p - 1
    if df < 15:
        return {"n": n, "beta": 0.0, "se": math.nan, "t": 0.0, "p": 1.0, "partial_r2": 0.0}
    q, _ = np.linalg.qr(z, mode="reduced")
    yr = yv - q @ (q.T @ yv)
    xr = xv - q @ (q.T @ xv)
    sxx = float(np.dot(xr, xr))
    syy = float(np.dot(yr, yr))
    if sxx <= 1e-12 or syy <= 1e-12:
        return {"n": n, "beta": 0.0, "se": math.nan, "t": 0.0, "p": 1.0, "partial_r2": 0.0}
    sxy = float(np.dot(xr, yr))
    beta = sxy / sxx
    resid = yr - beta * xr
    rss = float(np.dot(resid, resid))
    s2 = rss / df
    se = math.sqrt(max(s2 / sxx, 0.0))
    if se <= 1e-15:
        return {"n": n, "beta": float(beta), "se": 0.0, "t": 0.0, "p": 1.0, "partial_r2": 0.0}
    t_val = beta / se
    p_val = float(2.0 * student_t.sf(abs(t_val), df))
    r2 = max(0.0, min(1.0, (sxy * sxy) / (sxx * syy)))
    return {
        "n": int(n),
        "beta": float(beta),
        "se": float(se),
        "t": float(t_val),
        "p": p_val,
        "partial_r2": float(r2),
    }


def residualize_vector(y: np.ndarray, cov_z: np.ndarray | None) -> np.ndarray:
    """Project `y` orthogonally to `[1, cov_z]`."""
    yv = np.asarray(y, dtype=np.float64)
    n = len(yv)
    if n == 0:
        return yv.copy()
    if cov_z is None or cov_z.size == 0:
        return yv - yv.mean()
    z = np.column_stack([np.ones(n, dtype=np.float64), np.asarray(cov_z, dtype=np.float64)])
    q, _ = np.linalg.qr(z, mode="reduced")
    return yv - q @ (q.T @ yv)


@dataclass(frozen=True)
class AdditiveSnpTimeModel:
    """Catalog-fitted additive constituent-SNP linear predictor of ancestry-residualized time."""

    means: np.ndarray
    weights: np.ndarray
    sign_cat: float
    t_cat: float


def _centered_imputed_matrix(draws: np.ndarray, means: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    obs = draws >= 0
    cf = obs.mean(axis=1).astype(np.float64)
    mat = np.where(obs, draws.astype(np.float64) - means[None, :], 0.0)
    return mat, cf


def fit_additive_snp_time_model(
    draws_cat: np.ndarray,
    time_cat: np.ndarray,
    cov_cat: np.ndarray,
    *,
    lam: float = 10.0,
) -> AdditiveSnpTimeModel:
    """Fit ridge regression of ancestry-residualized time on centered constituent SNP draws."""
    obs = draws_cat >= 0
    counts = obs.sum(axis=0).astype(np.float64)
    ones = (draws_cat == 1).sum(axis=0).astype(np.float64)
    means = np.where(counts > 0.0, ones / np.maximum(counts, 1.0), 0.0)
    x_snp, cf = _centered_imputed_matrix(draws_cat, means)
    cov_full = np.column_stack([cov_cat, cf])
    t_res = residualize_vector(time_cat, cov_full)
    # Residualize SNP columns on covariates so weights target time strictly beyond PC1..10 + assay + cf
    z = np.column_stack([np.ones(len(time_cat), dtype=np.float64), cov_full])
    q, _ = np.linalg.qr(z, mode="reduced")
    x_res = x_snp - q @ (q.T @ x_snp)
    m = x_res.shape[1]
    a_mat = x_res.T @ x_res + lam * np.eye(m, dtype=np.float64)
    rhs = x_res.T @ t_res
    w = np.linalg.solve(a_mat, rhs)
    score_cat = x_snp @ w
    stats_cat = partial_ols_slope(score_cat, time_cat, cov_full)
    t_cat = float(stats_cat["t"])
    sign_cat = 1.0 if t_cat >= 0.0 else -1.0
    return AdditiveSnpTimeModel(means=means, weights=w, sign_cat=sign_cat, t_cat=t_cat)


def score_additive_snp_time_model(
    draws_eval: np.ndarray,
    time_eval: np.ndarray,
    cov_eval: np.ndarray,
    model: AdditiveSnpTimeModel,
) -> dict[str, float | int]:
    """Evaluate a catalog-fitted additive constituent-SNP predictor on held-out individuals."""
    x_snp, cf = _centered_imputed_matrix(draws_eval, model.means)
    score = x_snp @ model.weights
    valid = (draws_eval >= 0).any(axis=1)
    if int(valid.sum()) < 25:
        return {"n": int(valid.sum()), "beta": 0.0, "se": math.nan, "t": 0.0, "p": 1.0, "partial_r2": 0.0}
    cov_full = np.column_stack([cov_eval[valid], cf[valid]])
    return partial_ols_slope(score[valid], time_eval[valid], cov_full)


def ols_confound_residualize(y: np.ndarray, x_cov: np.ndarray) -> dict[str, Any]:
    """Regress `y` on `[1, x_cov]` returning R^2, standardized betas, t-stats, and z-residuals."""
    yv = np.asarray(y, dtype=np.float64)
    xm = np.asarray(x_cov, dtype=np.float64)
    if xm.ndim == 1:
        xm = xm[:, None]
    n, p = xm.shape
    if n <= p + 2:
        zeros = np.zeros(n, dtype=np.float64)
        return {
            "n": n, "r2": 0.0, "adj_r2": 0.0, "betas": [0.0] * p,
            "std_betas": [0.0] * p, "t_stats": [0.0] * p,
            "residuals": zeros, "z_residuals": zeros,
        }
    x_design = np.column_stack([np.ones(n, dtype=np.float64), xm])
    coef, _, _, _ = np.linalg.lstsq(x_design, yv, rcond=None)
    pred = x_design @ coef
    resid = yv - pred
    rss = float(np.dot(resid, resid))
    tss = float(np.dot(yv - yv.mean(), yv - yv.mean()))
    r2 = 0.0 if tss <= 1e-12 else max(0.0, 1.0 - rss / tss)
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / max(1, n - p - 1)
    s2 = rss / max(1, n - p - 1)
    xtx_inv = np.linalg.pinv(x_design.T @ x_design)
    se = np.sqrt(np.maximum(np.diag(xtx_inv) * s2, 1e-18))
    t_stats = (coef[1:] / se[1:]).tolist()
    y_sd = float(np.std(yv))
    x_sd = np.std(xm, axis=0)
    std_betas = [
        0.0 if (y_sd <= 1e-12 or x_sd[j] <= 1e-12) else float(coef[j + 1] * x_sd[j] / y_sd)
        for j in range(p)
    ]
    r_sd = float(np.std(resid))
    z_resid = np.zeros_like(resid) if r_sd <= 1e-12 else resid / r_sd
    return {
        "n": int(n),
        "r2": float(r2),
        "adj_r2": float(adj_r2),
        "intercept": float(coef[0]),
        "betas": [float(b) for b in coef[1:]],
        "std_betas": std_betas,
        "t_stats": [float(tv) for tv in t_stats],
        "residuals": resid,
        "z_residuals": z_resid,
    }


def stratified_enrichment_test(
    strata: np.ndarray,
    target_mask: np.ndarray,
    background_mask: np.ndarray,
    metrics: Mapping[str, np.ndarray],
    *,
    n_draws: int = 999,
    seed_token: str = "stratified_enrichment",
) -> dict[str, Any]:
    """Compare target-bin metric means against `n_draws` stratum-matched draws from `background_mask`."""
    st = np.asarray(strata)
    t_idx = np.where(np.asarray(target_mask, dtype=bool))[0]
    bg_mask = np.asarray(background_mask, dtype=bool)
    if len(t_idx) == 0:
        return {"n_target": 0, "n_matched": 0, "n_unmatched": 0, "metrics": {}}

    bg_by_stratum: dict[Any, np.ndarray] = {}
    for s_val in np.unique(st[bg_mask]):
        bg_by_stratum[s_val] = np.where(bg_mask & (st == s_val))[0]

    # Group target indices by stratum; keep strata with at least 1 background bin
    t_by_stratum: dict[Any, list[int]] = defaultdict(list)
    matched_target: list[int] = []
    unmatched = 0
    for idx in t_idx.tolist():
        sv = st[idx]
        if sv in bg_by_stratum and len(bg_by_stratum[sv]) > 0:
            t_by_stratum[sv].append(idx)
            matched_target.append(idx)
        else:
            unmatched += 1
    if not matched_target:
        return {"n_target": int(len(t_idx)), "n_matched": 0, "n_unmatched": int(unmatched), "metrics": {}}

    matched_arr = np.array(matched_target, dtype=np.int64)
    rng = np.random.default_rng(deterministic_seed(seed_token))
    ordered_strata = sorted(t_by_stratum.keys(), key=lambda x: str(x))
    draw_indices = np.empty((n_draws, len(matched_arr)), dtype=np.int64)
    for d in range(n_draws):
        pos = 0
        for sv in ordered_strata:
            k_need = len(t_by_stratum[sv])
            pool = bg_by_stratum[sv]
            replace = len(pool) < k_need
            chosen = rng.choice(pool, size=k_need, replace=replace)
            draw_indices[d, pos:pos + k_need] = chosen
            pos += k_need

    out_metrics: dict[str, dict[str, float]] = {}
    for m_name, arr in metrics.items():
        vals = np.asarray(arr, dtype=np.float64)
        obs_vals = vals[matched_arr]
        obs_fin = np.isfinite(obs_vals)
        if not obs_fin.any():
            continue
        obs_mean = float(obs_vals[obs_fin].mean())
        null_vals = vals[draw_indices]  # (n_draws, n_matched)
        null_fin = np.isfinite(null_vals)
        counts = null_fin.sum(axis=1)
        has_any = counts > 0
        if not has_any.any():
            continue
        null_sums = np.where(null_fin, null_vals, 0.0).sum(axis=1)
        valid_null = null_sums[has_any] / counts[has_any]
        if len(valid_null) == 0 or not math.isfinite(obs_mean):
            continue
        null_mean = float(valid_null.mean())
        null_sd = float(valid_null.std())
        p_upper = float((1 + int((valid_null >= obs_mean - 1e-12).sum())) / (len(valid_null) + 1))
        fold = float(obs_mean / null_mean) if abs(null_mean) > 1e-12 else math.nan
        out_metrics[m_name] = {
            "observed": round(obs_mean, 6),
            "null_mean": round(null_mean, 6),
            "null_sd": round(null_sd, 6),
            "null_p05": round(float(np.quantile(valid_null, 0.05)), 6),
            "null_p95": round(float(np.quantile(valid_null, 0.95)), 6),
            "diff": round(obs_mean - null_mean, 6),
            "fold": round(fold, 4) if math.isfinite(fold) else None,
            "z": round((obs_mean - null_mean) / null_sd, 3) if null_sd > 1e-12 else 0.0,
            "p_upper": round(p_upper, 6),
        }
    return {
        "n_target": int(len(t_idx)),
        "n_matched": int(len(matched_arr)),
        "n_unmatched": int(unmatched),
        "n_draws": int(n_draws),
        "metrics": out_metrics,
    }


def block_sign_flip_test(
    diffs: np.ndarray,
    blocks: np.ndarray,
    *,
    n_perm: int = 999,
    seed_token: str = "block_sign_flip",
) -> dict[str, float | int]:
    """One-sided upper-tail block-clustered sign-flip permutation test on paired differences."""
    d = np.asarray(diffs, dtype=np.float64)
    b = np.asarray(blocks)
    valid = np.isfinite(d)
    d = d[valid]
    b = b[valid]
    n = len(d)
    if n == 0:
        return {"n": 0, "n_blocks": 0, "mean": 0.0, "median": 0.0, "p_upper": 1.0, "p_two": 1.0}
    by_blk: dict[Any, float] = defaultdict(float)
    for val, blk in zip(d.tolist(), b.tolist()):
        by_blk[blk] += val
    blk_sums = np.array([by_blk[k] for k in sorted(by_blk.keys(), key=str)], dtype=np.float64)
    obs = float(blk_sums.sum() / n)
    rng = np.random.default_rng(deterministic_seed(seed_token))
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, len(blk_sums)))
    perm_means = (signs @ blk_sums) / n
    p_upper = float((1 + int((perm_means >= obs - 1e-12).sum())) / (n_perm + 1))
    p_two = float((1 + int((np.abs(perm_means) >= abs(obs) - 1e-12).sum())) / (n_perm + 1))
    return {
        "n": int(n),
        "n_blocks": int(len(blk_sums)),
        "mean": round(obs, 6),
        "median": round(float(np.median(d)), 6),
        "p_upper": round(p_upper, 6),
        "p_two": round(p_two, 6),
    }


def find_disjoint_subblocks(
    bps: Sequence[int],
    *,
    min_gap_bp: int = 20_000,
    min_side: int = 2,
) -> tuple[np.ndarray, np.ndarray, int] | None:
    """Split sorted marker coordinates into two disjoint sub-blocks separated by `>= min_gap_bp`.

    Maximizes `min(n_left, n_right)`, breaking ties by largest inter-block physical gap.
    """
    arr = np.asarray(bps, dtype=np.int64)
    m = len(arr)
    if m < 2 * min_side:
        return None
    best_key: tuple[int, int] | None = None
    best_split: tuple[int, int] | None = None
    for cut in range(min_side, m - min_side + 1):
        gap = int(arr[cut] - arr[cut - 1])
        if gap < min_gap_bp:
            continue
        balance = min(cut, m - cut)
        key = (balance, gap)
        if best_key is None or key > best_key:
            best_key = key
            best_split = (cut, gap)
    if best_split is None:
        return None
    cut, gap = best_split
    return np.arange(0, cut, dtype=np.int64), np.arange(cut, m, dtype=np.int64), gap


def dosage_phase_pinning_stats(
    p_z0: np.ndarray,
    p_z1: np.ndarray,
    p_z2: np.ndarray,
    right_vals: np.ndarray,
    obs_right: np.ndarray,
    *,
    thresh: float = 0.80,
) -> dict[str, Any]:
    """Compare Right-block values across Left-block diploid dosage states (Z=0, 1, 2).

    Reports both strict hard-thresholded (`P(Z=k) >= thresh`) means and exact
    posterior-weighted means (`sum P(Z=k) r_R / sum P(Z=k)`), which remain powered
    on 4-6 marker pseudohaploid blocks where the Bayes factor caps `P(Z=2)`.
    """
    obs = np.asarray(obs_right, dtype=bool)
    rv = np.asarray(right_vals, dtype=np.float64)
    z0 = np.asarray(p_z0, dtype=np.float64)
    z1 = np.asarray(p_z1, dtype=np.float64)
    z2 = np.asarray(p_z2, dtype=np.float64)

    # Hard-thresholded confident states
    m0 = obs & (z0 >= thresh)
    m1 = obs & (z1 >= thresh)
    m2 = obs & (z2 >= thresh)
    n0, n1, n2 = int(m0.sum()), int(m1.sum()), int(m2.sum())
    mu0 = float(rv[m0].mean()) if n0 > 0 else math.nan
    mu1 = float(rv[m1].mean()) if n1 > 0 else math.nan
    mu2 = float(rv[m2].mean()) if n2 > 0 else math.nan
    d21 = float(mu2 - mu1) if (n2 > 0 and n1 > 0) else math.nan
    d10 = float(mu1 - mu0) if (n1 > 0 and n0 > 0) else math.nan
    d20 = float(mu2 - mu0) if (n2 > 0 and n0 > 0) else math.nan

    # Exact posterior-weighted dosage expectations over observed individuals
    w0 = float(z0[obs].sum())
    w1 = float(z1[obs].sum())
    w2 = float(z2[obs].sum())
    wmu0 = float(np.dot(z0[obs], rv[obs]) / w0) if w0 > 1e-6 else math.nan
    wmu1 = float(np.dot(z1[obs], rv[obs]) / w1) if w1 > 1e-6 else math.nan
    wmu2 = float(np.dot(z2[obs], rv[obs]) / w2) if w2 > 1e-6 else math.nan
    wd21 = float(wmu2 - wmu1) if (math.isfinite(wmu2) and math.isfinite(wmu1)) else math.nan
    wd10 = float(wmu1 - wmu0) if (math.isfinite(wmu1) and math.isfinite(wmu0)) else math.nan
    wd20 = float(wmu2 - wmu0) if (math.isfinite(wmu2) and math.isfinite(wmu0)) else math.nan

    return {
        "n_z0": n0,
        "n_z1": n1,
        "n_z2": n2,
        "mean_z0": round(mu0, 6) if math.isfinite(mu0) else None,
        "mean_z1": round(mu1, 6) if math.isfinite(mu1) else None,
        "mean_z2": round(mu2, 6) if math.isfinite(mu2) else None,
        "delta_2_vs_1": round(d21, 6) if math.isfinite(d21) else None,
        "delta_1_vs_0": round(d10, 6) if math.isfinite(d10) else None,
        "delta_2_vs_0": round(d20, 6) if math.isfinite(d20) else None,
        "monotonic": bool(n0 > 0 and n1 > 0 and n2 > 0 and (mu2 > mu1 > mu0)),
        "mass_z0": round(w0, 3),
        "mass_z1": round(w1, 3),
        "mass_z2": round(w2, 3),
        "wmean_z0": round(wmu0, 6) if math.isfinite(wmu0) else None,
        "wmean_z1": round(wmu1, 6) if math.isfinite(wmu1) else None,
        "wmean_z2": round(wmu2, 6) if math.isfinite(wmu2) else None,
        "wdelta_2_vs_1": round(wd21, 6) if math.isfinite(wd21) else None,
        "wdelta_1_vs_0": round(wd10, 6) if math.isfinite(wd10) else None,
        "wdelta_2_vs_0": round(wd20, 6) if math.isfinite(wd20) else None,
        "w_monotonic": bool(w0 >= 10.0 and w1 >= 5.0 and w2 >= 2.0 and math.isfinite(wmu2) and (wmu2 > wmu1 > wmu0)),
    }


def k2_exclusivity_stats(
    gamma: np.ndarray,
    r_h1: np.ndarray,
    r_h2: np.ndarray,
    obs: np.ndarray,
    regions: np.ndarray,
    *,
    carrier_thresh: float = 0.80,
) -> dict[str, Any]:
    """Classify a `K = 2` bridged rare cluster on held-out representatives."""
    om = np.asarray(obs, dtype=bool)
    n_obs = int(om.sum())
    if n_obs < 20 or gamma.shape[1] < 3:
        return {"n_obs": n_obs, "class": "sparse_unpowered"}
    g = np.asarray(gamma[om], dtype=np.float64)
    p_h1 = 1.0 - (1.0 - (g[:, 1, :].sum(axis=1) + g[:, :, 1].sum(axis=1) - g[:, 1, 1]))
    # Exact carrier probabilities P(Z_h >= 1) directly from 3x3 joint posterior
    p_c1 = np.clip(g[:, 1, :].sum(axis=1) + g[:, :, 1].sum(axis=1) - g[:, 1, 1], 0.0, 1.0)
    p_c2 = np.clip(g[:, 2, :].sum(axis=1) + g[:, :, 2].sum(axis=1) - g[:, 2, 2], 0.0, 1.0)
    p_both = np.clip(g[:, 1, 2] + g[:, 2, 1], 0.0, 1.0)

    pi1 = float(0.5 * (g[:, 1, :].sum() + g[:, :, 1].sum()) / n_obs)
    pi2 = float(0.5 * (g[:, 2, :].sum() + g[:, :, 2].sum()) / n_obs)
    exp_both = 2.0 * pi1 * pi2 * n_obs
    obs_both = float(p_both.sum())
    both_ratio = float(obs_both / exp_both) if exp_both > 0.25 else math.nan

    n_c1 = int((p_c1 >= carrier_thresh).sum())
    n_c2 = int((p_c2 >= carrier_thresh).sum())
    n_overlap = int(((p_c1 >= carrier_thresh) & (p_c2 >= carrier_thresh)).sum())

    r1 = np.asarray(r_h1[om], dtype=np.float64)
    r2 = np.asarray(r_h2[om], dtype=np.float64)
    sd1, sd2 = float(r1.std()), float(r2.std())
    r_pc10 = float(np.dot(r1 - r1.mean(), r2 - r2.mean()) / (n_obs * sd1 * sd2)) if (sd1 > 1e-12 and sd2 > 1e-12) else 0.0

    # Peak macro-region for each haplotype among observed individuals
    reg_obs = np.asarray(regions[om], dtype=np.int64)
    peak1, peak2 = -1, -1
    best1, best2 = -1.0, -1.0
    for rg in np.unique(reg_obs).tolist():
        rm = reg_obs == rg
        if int(rm.sum()) < 5:
            continue
        m1 = float(p_c1[rm].mean())
        m2 = float(p_c2[rm].mean())
        if m1 > best1:
            best1, peak1 = m1, int(rg)
        if m2 > best2:
            best2, peak2 = m2, int(rg)

    distinct_peaks = (peak1 >= 0 and peak2 >= 0 and peak1 != peak2)
    overlap_frac = float(n_overlap / max(1, min(n_c1, n_c2))) if min(n_c1, n_c2) > 0 else 0.0

    if min(n_c1, n_c2) < 3:
        label = "sparse_unpowered"
    elif r_pc10 > 0.15:
        label = "nested_or_cooccurring"
    elif r_pc10 < 0.0 or (distinct_peaks and overlap_frac < 0.10):
        label = "divergent_exclusive"
    else:
        label = "neutral_coexisting"

    return {
        "n_obs": n_obs,
        "n_conf_h1": n_c1,
        "n_conf_h2": n_c2,
        "n_conf_both": n_overlap,
        "pi_h1": round(pi1, 5),
        "pi_h2": round(pi2, 5),
        "obs_compound_het": round(obs_both, 3),
        "exp_compound_het": round(exp_both, 3),
        "compound_het_ratio": round(both_ratio, 4) if math.isfinite(both_ratio) else None,
        "r_pc10": round(r_pc10, 4),
        "peak_region_h1": peak1,
        "peak_region_h2": peak2,
        "distinct_peak_regions": distinct_peaks,
        "class": label,
    }


def fit_cis_block_marginals(
    llr_a: np.ndarray,
    llr_b: np.ndarray,
    obs_a: np.ndarray,
    obs_b: np.ndarray,
    cov_mat: np.ndarray,
    fit_mask: np.ndarray,
    *,
    lam: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit 1-locus marginal-likelihood covariate priors `(eta_A, eta_B)` on `fit_mask`."""
    n = len(llr_a)
    cov = np.asarray(cov_mat, dtype=np.float64)
    x_all = np.column_stack([np.ones(n, dtype=np.float64), cov])
    etas = []
    for llr, obs in ((llr_a, obs_a), (llr_b, obs_b)):
        dm = np.asarray(fit_mask, dtype=bool) & np.asarray(obs, dtype=bool)
        if int(dm.sum()) < 25:
            beta = np.zeros(x_all.shape[1], dtype=np.float64)
            beta[0] = -2.5
        else:
            beta = fit_single_locus_marginal_logistic(
                np.asarray(llr, dtype=np.float64)[dm], cov[dm], lam=lam,
            )
        etas.append(np.clip(x_all @ beta, -12.0, 12.0))
    return etas[0], etas[1]


def simulate_cis_pair_from_j(
    n: int,
    p_a: float,
    p_b: float,
    j_ab: float,
    *,
    m_markers: int = 8,
    call_rate: float = 0.70,
    error: float = 0.005,
    seed: int = 1,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Simulate two disjoint cis blocks with exact binary coupling `J_AB` and pseudohaploid reads.

    Returns `(llr_a, llr_b, post_a, post_b)` computed from exact known emission parameters so
    unit tests can verify exact `J_AB` invariance across marginal frequency shifts.
    """
    rng = np.random.default_rng(seed)
    # Solve for (alpha_a, alpha_b) producing exact target marginals (p_a, p_b) at fixed J_AB
    a_lo, b_lo = math.log(p_a / (1.0 - p_a)), math.log(p_b / (1.0 - p_b))
    aa, bb = a_lo, b_lo
    for _ in range(30):
        lg = np.array([0.0, bb, aa, aa + bb + j_ab])
        lg -= lg.max()
        pr = np.exp(lg)
        pr /= pr.sum()
        pa_cur = pr[2] + pr[3]
        pb_cur = pr[1] + pr[3]
        aa += (p_a - pa_cur) / max(pa_cur * (1.0 - pa_cur), 1e-4)
        bb += (p_b - pb_cur) / max(pb_cur * (1.0 - pb_cur), 1e-4)
    lg = np.array([0.0, bb, aa, aa + bb + j_ab])
    lg -= lg.max()
    pr = np.exp(lg)
    pr /= pr.sum()
    states = rng.choice(4, size=n, p=pr)
    ga = STATES_2[states, 0].astype(np.int8)
    gb = STATES_2[states, 1].astype(np.int8)

    # Emit pseudohaploid draws on two independent blocks (carrier theta=0.45, bg theta=0.04)
    th_car = 0.45 * (1.0 - error) + 0.55 * error
    th_bg = 0.04 * (1.0 - error) + 0.96 * error

    def emit(g: np.ndarray, p_prior: float) -> tuple[np.ndarray, np.ndarray]:
        obs_m = rng.random((n, m_markers)) < call_rate
        p1 = np.where(g[:, None] == 1, th_car, th_bg)
        x = (rng.random((n, m_markers)) < p1).astype(np.float64)
        ll1 = np.where(obs_m, x * math.log(th_car) + (1.0 - x) * math.log(1.0 - th_car), 0.0).sum(axis=1)
        ll0 = np.where(obs_m, x * math.log(th_bg) + (1.0 - x) * math.log(1.0 - th_bg), 0.0).sum(axis=1)
        llr = ll1 - ll0
        logit_post = math.log(p_prior / (1.0 - p_prior)) + llr
        post = _sigmoid(logit_post)
        return llr, post

    llr_a, post_a = emit(ga, p_a)
    llr_b, post_b = emit(gb, p_b)
    return llr_a, llr_b, post_a, post_b
