"""Weighted hypergraph morphology and exact 8-state latent binary triple log-linear models."""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from .modularity import spectral_bipartition
from .sampling import deterministic_seed

# Canonical enumeration of g = (g_A, g_B, g_C) in {0, 1}^3 (shape 8 x 3)
STATES_3 = np.array(
    [
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 1.0, 0.0],
        [0.0, 1.0, 1.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 0.0],
        [1.0, 1.0, 1.0],
    ],
    dtype=np.float64,
)

# Exact exponential-family sufficient statistics:
# [g_A, g_B, g_C, g_A*g_B, g_B*g_C, g_A*g_C, g_A*g_B*g_C] (shape 8 x 7)
PHI_3 = np.column_stack(
    [
        STATES_3[:, 0],
        STATES_3[:, 1],
        STATES_3[:, 2],
        STATES_3[:, 0] * STATES_3[:, 1],
        STATES_3[:, 1] * STATES_3[:, 2],
        STATES_3[:, 0] * STATES_3[:, 2],
        STATES_3[:, 0] * STATES_3[:, 1] * STATES_3[:, 2],
    ]
)
PHI_PAIR = PHI_3[:, :6]


def _sigmoid(x: np.ndarray) -> np.ndarray:
    xc = np.clip(x, -30.0, 30.0)
    return 1.0 / (1.0 + np.exp(-xc))


def _logit(p: np.ndarray | float) -> np.ndarray:
    arr = np.asarray(p, dtype=np.float64)
    return np.log(arr / (1.0 - arr))


def _softmax_logsumexp(mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    m = np.max(mat, axis=1, keepdims=True)
    e = np.exp(mat - m)
    s = np.sum(e, axis=1, keepdims=True)
    return m[:, 0] + np.log(s[:, 0]), e / s


def posterior_to_llr(
    p: np.ndarray,
    obs: np.ndarray,
    pi_uncond: float,
    *,
    p_eps: float = 1e-5,
    pi_eps: float = 1e-4,
) -> np.ndarray:
    """Recover per-individual observation log-likelihood ratios from two-copy posteriors.

    Unobserved individuals (`obs == False` or non-finite `p`) receive exact LLR `0.0`.
    """
    pa = np.asarray(p, dtype=np.float64)
    oa = np.asarray(obs, dtype=bool) & np.isfinite(pa)
    pi_c = float(np.clip(pi_uncond, pi_eps, 1.0 - pi_eps))
    logit_pi = float(math.log(pi_c / (1.0 - pi_c)))
    out = np.zeros(len(pa), dtype=np.float64)
    if np.any(oa):
        pc = np.clip(pa[oa], p_eps, 1.0 - p_eps)
        out[oa] = np.log(pc / (1.0 - pc)) - logit_pi
    return out


def fit_single_locus_marginal_logistic(
    llr: np.ndarray,
    covariates: np.ndarray | None = None,
    weights: np.ndarray | None = None,
    *,
    lam: float = 1.0,
    max_iter: int = 35,
    tol: float = 1e-7,
) -> np.ndarray:
    """Fit 1-locus baseline prior `eta = beta_0 + X @ beta_cov` via exact marginal likelihood.

    Maximizes `sum_i w_i [softplus(eta_i + llr_i) - softplus(eta_i)] - 0.5 * lam * ||beta_cov||^2`,
    which integrates exactly over uncertain ancient-DNA carrier status without low-coverage bias.
    """
    la = np.asarray(llr, dtype=np.float64)
    n = len(la)
    if covariates is None or np.asarray(covariates).size == 0:
        x = np.ones((n, 1), dtype=np.float64)
    else:
        cov = np.asarray(covariates, dtype=np.float64)
        if cov.ndim == 1:
            cov = cov[:, None]
        x = np.column_stack([np.ones(n, dtype=np.float64), cov])
    p_dim = x.shape[1]
    w = np.ones(n, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)
    ridge = np.full(p_dim, float(lam), dtype=np.float64)
    ridge[0] = 0.0

    # Initialize intercept from marginal expectation at zero covariates
    w_sum = float(w.sum())
    if w_sum <= 1e-12:
        return np.zeros(p_dim, dtype=np.float64)
    p0_init = float(np.clip(np.sum(w * _sigmoid(la)) / w_sum, 1e-4, 1.0 - 1e-4))
    beta = np.zeros(p_dim, dtype=np.float64)
    beta[0] = math.log(p0_init / (1.0 - p0_init))

    def _obj(b: np.ndarray) -> float:
        eta = np.clip(x @ b, -20.0, 20.0)
        ll = np.logaddexp(0.0, eta + la) - np.logaddexp(0.0, eta)
        return float(w @ ll - 0.5 * np.sum(ridge * b * b))

    cur_obj = _obj(beta)
    eye = np.eye(p_dim, dtype=np.float64)
    for _ in range(max_iter):
        eta = np.clip(x @ beta, -20.0, 20.0)
        q1 = _sigmoid(eta)
        p1 = _sigmoid(eta + la)
        grad = x.T @ (w * (p1 - q1)) - ridge * beta
        if float(np.max(np.abs(grad))) < tol:
            break
        # Negative exact Hessian (fallback to EM surrogate curvature when non-PD)
        v_obs = w * (q1 * (1.0 - q1) - p1 * (1.0 - p1))
        neg_h = (x.T * v_obs) @ x + np.diag(ridge)
        neg_h = 0.5 * (neg_h + neg_h.T)
        try:
            eig_min = float(np.linalg.eigvalsh(neg_h)[0])
        except np.linalg.LinAlgError:
            eig_min = -1.0
        if eig_min <= 1e-6:
            v_em = w * q1 * (1.0 - q1)
            neg_h = (x.T * v_em) @ x + np.diag(ridge) + 1e-5 * eye
        try:
            step = np.linalg.solve(neg_h, grad)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(neg_h, grad, rcond=None)[0]
        if float(step @ grad) <= 0.0:
            v_em = w * q1 * (1.0 - q1)
            neg_h = (x.T * v_em) @ x + np.diag(ridge) + 1e-5 * eye
            step = np.linalg.lstsq(neg_h, grad, rcond=None)[0]
        # Cap huge steps for stability
        max_step = float(np.max(np.abs(step)))
        if max_step > 5.0:
            step = step * (5.0 / max_step)
        alpha = 1.0
        improved = False
        for _ in range(16):
            cand = beta + alpha * step
            cand_obj = _obj(cand)
            if cand_obj >= cur_obj - 1e-12:
                beta = cand
                cur_obj = cand_obj
                improved = True
                break
            alpha *= 0.5
        if not improved or float(np.max(np.abs(alpha * step))) < tol:
            break
    return beta


def predict_single_locus_eta(beta: np.ndarray, covariates: np.ndarray | None, n_rows: int) -> np.ndarray:
    """Evaluate baseline prior log-odds `eta = beta_0 + X @ beta_cov`."""
    if covariates is None or np.asarray(covariates).size == 0:
        return np.full(n_rows, float(beta[0]), dtype=np.float64)
    cov = np.asarray(covariates, dtype=np.float64)
    if cov.ndim == 1:
        cov = cov[:, None]
    return np.clip(float(beta[0]) + cov @ beta[1:], -20.0, 20.0)


def _triple_eval_core(
    eta_log: np.ndarray,
    lik_log: np.ndarray,
    phi_sub: np.ndarray,
    theta: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute per-individual `(ll_i, q_i, p_i)` over the 8 latent states."""
    shift = phi_sub @ theta
    u_prior = eta_log + shift[None, :]
    log_z_prior, q = _softmax_logsumexp(u_prior)
    log_z_post, p = _softmax_logsumexp(u_prior + lik_log)
    return log_z_post - log_z_prior, q, p


def _fit_triple_subset(
    eta_log: np.ndarray,
    lik_log: np.ndarray,
    w: np.ndarray,
    phi_sub: np.ndarray,
    *,
    lam: float = 1.0,
    init: np.ndarray | None = None,
    max_iter: int = 35,
    tol: float = 1e-7,
) -> tuple[np.ndarray, float, bool]:
    """Fit penalized 8-state log-linear model (`d=6` pairwise or `d=7` with 3-way hyperedge)."""
    d = phi_sub.shape[1]
    theta = np.zeros(d, dtype=np.float64) if init is None else np.asarray(init, dtype=np.float64).copy()
    eye = np.eye(d, dtype=np.float64)

    def _eval(th: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        ll_i, q_m, p_m = _triple_eval_core(eta_log, lik_log, phi_sub, th)
        return float(w @ ll_i - 0.5 * lam * float(th @ th)), q_m, p_m

    cur_obj, q, p = _eval(theta)
    converged = False
    for _ in range(max_iter):
        ep = p @ phi_sub
        eq = q @ phi_sub
        grad = w @ (ep - eq) - lam * theta
        if float(np.max(np.abs(grad))) < tol:
            converged = True
            break

        # Exact negative Hessian: Cov_q - Cov_p + lam * I
        sw_diff = w @ (q - p)  # (8,)
        sec_diff = (phi_sub.T * sw_diff) @ phi_sub
        mean_q = (eq * w[:, None]).T @ eq
        mean_p = (ep * w[:, None]).T @ ep
        neg_h = sec_diff - (mean_q - mean_p) + lam * eye
        neg_h = 0.5 * (neg_h + neg_h.T)

        try:
            eig_min = float(np.linalg.eigvalsh(neg_h)[0])
        except np.linalg.LinAlgError:
            eig_min = -1.0
        if eig_min <= 1e-6:
            # Strict PD EM surrogate curvature: Cov_q + lam * I
            sw_q = w @ q
            neg_h = (phi_sub.T * sw_q) @ phi_sub - mean_q + (lam + 1e-5) * eye
            neg_h = 0.5 * (neg_h + neg_h.T)
        try:
            step = np.linalg.solve(neg_h, grad)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(neg_h, grad, rcond=None)[0]
        if float(step @ grad) <= 0.0:
            sw_q = w @ q
            neg_h = (phi_sub.T * sw_q) @ phi_sub - mean_q + (lam + 1e-5) * eye
            step = np.linalg.lstsq(neg_h, grad, rcond=None)[0]

        max_step = float(np.max(np.abs(step)))
        if max_step > 4.0:
            step = step * (4.0 / max_step)
        alpha = 1.0
        improved = False
        for _ in range(16):
            cand = theta + alpha * step
            cand_obj, cand_q, cand_p = _eval(cand)
            if cand_obj >= cur_obj - 1e-12:
                theta = cand
                cur_obj, q, p = cand_obj, cand_q, cand_p
                improved = True
                break
            alpha *= 0.5
        if not improved:
            break
        if float(np.max(np.abs(alpha * step))) < tol:
            converged = True
            break
    return theta, cur_obj, converged


def fit_triple_loglinear(
    llr_3: np.ndarray,
    eta_3: np.ndarray,
    weights: np.ndarray | None = None,
    *,
    lam: float = 1.0,
) -> dict[str, Any]:
    """Fit nested `M_pair` (`K=0`) and `M_tri` (`K` free) 8-state models on `(N, 3)` inputs."""
    la = np.asarray(llr_3, dtype=np.float64)
    ea = np.asarray(eta_3, dtype=np.float64)
    if la.ndim != 2 or la.shape[1] != 3 or ea.shape != la.shape:
        raise ValueError("Expected (N, 3) arrays for llr_3 and eta_3")
    n = la.shape[0]
    w = np.ones(n, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)
    eta_log = ea @ STATES_3.T
    lik_log = la @ STATES_3.T

    theta_pair, obj_pair, conv_pair = _fit_triple_subset(eta_log, lik_log, w, PHI_PAIR, lam=lam)
    init_tri = np.zeros(7, dtype=np.float64)
    init_tri[:6] = theta_pair
    theta_tri, obj_tri, conv_tri = _fit_triple_subset(eta_log, lik_log, w, PHI_3, lam=lam, init=init_tri)

    ll0, _, _ = _triple_eval_core(eta_log, lik_log, PHI_PAIR, np.zeros(6, dtype=np.float64))
    llp, _, _ = _triple_eval_core(eta_log, lik_log, PHI_PAIR, theta_pair)
    llt, _, _ = _triple_eval_core(eta_log, lik_log, PHI_3, theta_tri)

    return {
        "theta_pair": theta_pair,
        "theta_tri": theta_tri,
        "j_pair": theta_pair[3:6].copy(),
        "j_tri": theta_tri[3:6].copy(),
        "k_tri": float(theta_tri[6]),
        "converged": bool(conv_pair and conv_tri),
        "train_delta_ll_pair": float(w @ (llp - ll0)),
        "train_delta_ll_tri": float(w @ (llt - llp)),
        "obj_pair": obj_pair,
        "obj_tri": obj_tri,
    }


def score_triple_loglinear(
    llr_3: np.ndarray,
    eta_3: np.ndarray,
    fit: dict[str, Any],
    weights: np.ndarray | None = None,
    *,
    return_per_row: bool = False,
) -> dict[str, Any]:
    """Evaluate frozen `catalog`-fit `M_0`, `M_pair`, and `M_tri` on held-out individuals."""
    la = np.asarray(llr_3, dtype=np.float64)
    ea = np.asarray(eta_3, dtype=np.float64)
    n = la.shape[0]
    w = np.ones(n, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)
    w_sum = float(w.sum())
    if n == 0 or w_sum <= 1e-12:
        out: dict[str, Any] = {
            "n": n,
            "w_sum": 0.0,
            "delta_ll_pair": 0.0,
            "delta_ll_tri": 0.0,
            "delta_ll_pair_per_w": 0.0,
            "delta_ll_tri_per_w": 0.0,
            "ho_share": None,
        }
        if return_per_row:
            out["per_row_delta_tri"] = np.empty(0, dtype=np.float64)
        return out

    eta_log = ea @ STATES_3.T
    lik_log = la @ STATES_3.T
    ll0, _, _ = _triple_eval_core(eta_log, lik_log, PHI_PAIR, np.zeros(6, dtype=np.float64))
    llp, _, _ = _triple_eval_core(eta_log, lik_log, PHI_PAIR, fit["theta_pair"])
    llt, _, _ = _triple_eval_core(eta_log, lik_log, PHI_3, fit["theta_tri"])

    d_pair_row = llp - ll0
    d_tri_row = llt - llp
    d_pair = float(w @ d_pair_row)
    d_tri = float(w @ d_tri_row)
    tot = d_pair + d_tri
    ho_share = float(d_tri / tot) if tot > 1e-9 else None
    out = {
        "n": n,
        "w_sum": w_sum,
        "delta_ll_pair": d_pair,
        "delta_ll_tri": d_tri,
        "delta_ll_pair_per_w": d_pair / w_sum,
        "delta_ll_tri_per_w": d_tri / w_sum,
        "ho_share": ho_share,
    }
    if return_per_row:
        out["per_row_delta_tri"] = d_tri_row
    return out


def heldout_triple_score_test(
    llr_3: np.ndarray,
    eta_3: np.ndarray,
    weights: np.ndarray | None = None,
    *,
    lam: float = 1.0,
) -> dict[str, Any]:
    """Compute held-out efficient sandwich score `z_K_held` and refit `K_held` at frozen `eta_3`."""
    la = np.asarray(llr_3, dtype=np.float64)
    ea = np.asarray(eta_3, dtype=np.float64)
    n = la.shape[0]
    w = np.ones(n, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)
    if n < 20 or float(w.sum()) <= 1e-12:
        return {"z_k": None, "k_held": None, "j_held": [None, None, None], "converged": False}

    eta_log = ea @ STATES_3.T
    lik_log = la @ STATES_3.T
    theta_pair, _, conv_p = _fit_triple_subset(eta_log, lik_log, w, PHI_PAIR, lam=lam)
    theta_ext = np.zeros(7, dtype=np.float64)
    theta_ext[:6] = theta_pair

    # Per-individual 7-vector score at K = 0
    _, q, p = _triple_eval_core(eta_log, lik_log, PHI_3, theta_ext)
    ep = p @ PHI_3
    eq = q @ PHI_3
    u_row = ep - eq  # (N, 7)

    # Observed information matrix (fallback to EM surrogate Cov_q if non-PD on nuisance block)
    sw_diff = w @ (q - p)
    info = (PHI_3.T * sw_diff) @ PHI_3 - ((eq * w[:, None]).T @ eq - (ep * w[:, None]).T @ ep)
    info = 0.5 * (info + info.T)
    info_nuis = info[:6, :6] + lam * np.eye(6, dtype=np.float64)
    try:
        eig_min = float(np.linalg.eigvalsh(info_nuis)[0])
    except np.linalg.LinAlgError:
        eig_min = -1.0
    if eig_min <= 1e-6:
        sw_q = w @ q
        info = (PHI_3.T * sw_q) @ PHI_3 - (eq * w[:, None]).T @ eq
        info = 0.5 * (info + info.T)
        info_nuis = info[:6, :6] + (lam + 1e-5) * np.eye(6, dtype=np.float64)

    proj = np.linalg.lstsq(info_nuis, info[:6, 6], rcond=None)[0]
    eff_score_row = u_row[:, 6] - u_row[:, :6] @ proj
    num = float(w @ eff_score_row)
    var_sand = float(np.sum((w * eff_score_row) ** 2))
    z_k = float(num / math.sqrt(var_sand)) if var_sand > 1e-12 else 0.0

    # Also compute penalized held-out K_held for out-of-sample sign concordance
    theta_tri, _, conv_t = _fit_triple_subset(eta_log, lik_log, w, PHI_3, lam=lam, init=theta_ext)
    return {
        "z_k": z_k,
        "k_held": float(theta_tri[6]),
        "j_held": [float(v) for v in theta_pair[3:6]],
        "converged": bool(conv_p and conv_t),
    }


def weighted_hypergraph_morphology(
    coupling_mat: np.ndarray,
    *,
    is_zeta: bool = True,
    k_values: np.ndarray | None = None,
) -> dict[str, Any]:
    """Compute scale-aware weighted hypergraph morphology metrics on an `m x m` coupling matrix.

    - `cohesion`: mean positive pairwise coupling `max(0, c_ij)` across finite upper pairs.
    - `modularity_q`: Newman-Girvan weighted modularity of the spectral bipartition on `W_ij = max(0, c_ij)`.
    - `centralization`: scale-invariant normalized Gini concentration of node strengths in `[0, 1]`.
    - `effective_rank`: normalized spectral effective rank `exp(H(lambda)) / m` of the PSD correlation matrix.
    - `synergy_k_pos`, `hollow_k_neg`, `abs_k_mean`: signed 3-way hyperedge summaries when `k_values` is given.
    """
    c = np.asarray(coupling_mat, dtype=np.float64)
    m = c.shape[0]
    if c.ndim != 2 or c.shape[1] != m or m < 3:
        raise ValueError("Expected square coupling matrix with m >= 3")

    valid_off = np.isfinite(c)
    np.fill_diagonal(valid_off, False)
    w_pos = np.where(valid_off, np.maximum(c, 0.0), 0.0)
    w_pos = 0.5 * (w_pos + w_pos.T)
    np.fill_diagonal(w_pos, 0.0)

    iu = np.triu_indices(m, k=1)
    valid_pairs = valid_off[iu]
    n_valid = int(valid_pairs.sum())
    cohesion = float(w_pos[iu][valid_pairs].mean()) if n_valid > 0 else 0.0

    deg = w_pos.sum(axis=1)
    two_m = float(deg.sum())
    if two_m <= 1e-12:
        modularity_q = 0.0
        centralization = 0.0
    else:
        labels = spectral_bipartition(w_pos, valid_off.astype(np.float64), min_side=max(1, min(2, m // 2)))
        if labels is None:
            modularity_q = 0.0
        else:
            same = (labels[:, None] == labels[None, :]).astype(np.float64)
            expected = np.outer(deg, deg) / two_m
            modularity_q = float(np.sum((w_pos - expected) * same) / two_m)
        # Scale-invariant Gini normalized by (m - 1) / m so pure hub -> 1.0, uniform -> 0.0
        diff_sum = float(np.abs(deg[:, None] - deg[None, :]).sum())
        gini = diff_sum / (2.0 * m * two_m)
        centralization = float(np.clip(gini * m / max(m - 1, 1), 0.0, 1.0))

    # Effective spectral rank of PSD correlation matrix (1/m = monolithic single block, 1 = uncoupled)
    if is_zeta:
        r_mat = np.where(valid_off, np.tanh(np.clip(c, -6.0, 6.0)), 0.0)
    else:
        # Map positive/signed J couplings smoothly into (-1, 1) correlation proxy
        r_mat = np.where(valid_off, np.tanh(np.clip(c / 2.0, -6.0, 6.0)), 0.0)
    r_mat = 0.5 * (r_mat + r_mat.T)
    np.fill_diagonal(r_mat, 1.0)
    eigvals = np.maximum(np.linalg.eigvalsh(r_mat), 0.0)
    eig_sum = float(eigvals.sum())
    if eig_sum <= 1e-12:
        eff_rank = 1.0
    else:
        probs = eigvals / eig_sum
        nz = probs[probs > 1e-15]
        ent = -float(np.sum(nz * np.log(nz)))
        eff_rank = float(np.clip(math.exp(ent) / m, 1.0 / m, 1.0))

    out: dict[str, Any] = {
        "n_nodes": m,
        "n_valid_pairs": n_valid,
        "cohesion": cohesion,
        "modularity_q": modularity_q,
        "centralization": centralization,
        "effective_rank": eff_rank,
    }
    if k_values is not None:
        kv = np.asarray(k_values, dtype=np.float64)
        kv = kv[np.isfinite(kv)]
        if len(kv) > 0:
            out["n_triples"] = int(len(kv))
            out["synergy_k_pos"] = float(np.mean(np.maximum(kv, 0.0)))
            out["hollow_k_neg"] = float(np.mean(np.maximum(-kv, 0.0)))
            out["abs_k_mean"] = float(np.mean(np.abs(kv)))
            out["mean_k"] = float(np.mean(kv))
        else:
            out["n_triples"] = 0
            out["synergy_k_pos"] = None
            out["hollow_k_neg"] = None
            out["abs_k_mean"] = None
            out["mean_k"] = None
    return out


def clustered_sign_flip_test(
    values: np.ndarray,
    cluster_ids: np.ndarray | None = None,
    *,
    n_perm: int = 999,
    seed_token: str = "hypergraph-signflip",
) -> dict[str, Any]:
    """Exact clustered sign-flip permutation test on sums/means across independent units."""
    va = np.asarray(values, dtype=np.float64)
    valid = np.isfinite(va)
    va = va[valid]
    if len(va) == 0:
        return {
            "n_items": 0,
            "n_clusters": 0,
            "total": 0.0,
            "mean": None,
            "p_one_sided_pos": None,
            "p_two_sided": None,
            "ci95_low": None,
            "ci95_high": None,
        }
    if cluster_ids is None:
        sums = va
    else:
        cl = np.asarray(cluster_ids)[valid]
        grouped: dict[Any, float] = {}
        for cid, val in zip(cl.tolist(), va.tolist()):
            grouped[cid] = grouped.get(cid, 0.0) + val
        sums = np.array(list(grouped.values()), dtype=np.float64)

    n_cl = len(sums)
    obs_total = float(sums.sum())
    obs_abs = abs(obs_total)
    rng = np.random.default_rng(deterministic_seed(seed_token))
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, n_cl))
    perm_totals = signs @ sums
    p_pos = float((int(np.sum(perm_totals >= obs_total - 1e-12)) + 1) / (n_perm + 1))
    p_two = float((int(np.sum(np.abs(perm_totals) >= obs_abs - 1e-12)) + 1) / (n_perm + 1))

    # Cluster bootstrap 95% CI on total
    b_idx = rng.integers(0, n_cl, size=(n_perm, n_cl))
    boot_totals = sums[b_idx].sum(axis=1)
    ci_lo, ci_hi = np.quantile(boot_totals, [0.025, 0.975])
    return {
        "n_items": int(len(va)),
        "n_clusters": int(n_cl),
        "total": obs_total,
        "mean": float(obs_total / len(va)),
        "p_one_sided_pos": round(p_pos, 4),
        "p_two_sided": round(p_two, 4),
        "ci95_low": float(ci_lo),
        "ci95_high": float(ci_hi),
    }


def naive_standardized_coskewness(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> float | None:
    """Raw standardized third cumulant E[z_x z_y z_z] (diagnostic reference, sensitive to skew)."""
    xa, ya, za = (np.asarray(v, dtype=np.float64) for v in (x, y, z))
    m = np.isfinite(xa) & np.isfinite(ya) & np.isfinite(za)
    if int(m.sum()) < 10:
        return None
    vals = []
    for arr in (xa[m], ya[m], za[m]):
        c = arr - float(arr.mean())
        sd = float(c.std())
        if sd <= 1e-12:
            return None
        vals.append(c / sd)
    return float(np.mean(vals[0] * vals[1] * vals[2]))
