"""Exact joint (x_m, p_m) quadrature multi-contributor haplotype reconstruction and pairwise baselines.

Frozen calibration (odd-chromosome 1000 Genomes EUR+EAS tuning, held-out even SAS+EUR validation):
  - Frequency model: integrated Jeffreys Beta(1/2, 1/2), error=0.005, drift=0.015, minor_profiles >= 2
  - Block reduction: 1 cM blocks, rare marker LLR capped at +-2.0, block tempering 0.25x, block clip +-6.0
  - Pattern EM: 20-point Gauss-Legendre angle quadrature on p = sin^2(theta), 4 iterations,
    2-state HMM contributor smoothing with stay=0.90, prior=0.92
  - Scoring contenders:
      max_pair      - strongest single contributor pairwise score (Discovery pairwise baseline)
      mean_pair     - unweighted mean of k pairwise contributor scores
      weighted_pair - EM block-weighted mean of k pairwise contributor scores (no haplotype inference)
      pattern_sum   - reconstructed haploid allele posterior W(x_m, p_m), summed block LLR
      pattern_hmm   - reconstructed haploid allele posterior W(x_m, p_m), exact 3-state log-space
                      full-interval sharing log-odds (partial-match guard)
"""
import numpy as np

ERROR = 0.005
DRIFT = 0.015
TEMPER = 0.25
MARKER_CAP = 2.0
BLOCK_CLIP = 6.0
EM_PRIOR = 0.92
HMM_STAY = 0.90
HMM_CAND_PRIOR = 0.50
N_EM = 4
N_QUAD = 20
METHODS = ("max_pair", "mean_pair", "weighted_pair", "pattern_sum", "pattern_hmm")

_GL_X, _GL_W = np.polynomial.legendre.leggauss(N_QUAD)
_THETA = 0.25 * np.pi * (_GL_X + 1.0)
_P_GRID = np.sin(_THETA) ** 2
_LOG_P = np.log(_P_GRID)
_LOG_1MP = np.log(1.0 - _P_GRID)
_LOG_JAC = np.log(0.5 * np.pi * _GL_W * np.sin(_THETA) * np.cos(_THETA))


def beta_quadrature(mu, var):
    """Moment-matched Beta(a, b) weights on the 20-point sin^2(theta) Gauss-Legendre grid."""
    mu_c = np.clip(mu, 1e-5, 1.0 - 1e-5)
    v_c = np.clip(var, 1e-7, mu_c * (1.0 - mu_c) * 0.99)
    m_eff = np.clip(mu_c * (1.0 - mu_c) / v_c - 1.0, 0.5, 5000.0)
    a = m_eff * mu_c
    b = m_eff * (1.0 - mu_c)
    log_pi = (a[:, None] - 1.0) * _LOG_P[None, :] + (b[:, None] - 1.0) * _LOG_1MP[None, :] + _LOG_JAC[None, :]
    log_pi -= log_pi.max(axis=1, keepdims=True)
    pi = np.exp(log_pi)
    pi /= pi.sum(axis=1, keepdims=True)
    return _P_GRID, pi


def block_reduce(llrs, block, n_blocks, is_rare=None, cap=MARKER_CAP):
    """Sum marker LLRs into n_blocks 1 cM blocks, cap rare markers, apply tempering and block clip."""
    if cap is not None and is_rare is not None and np.any(is_rare):
        llrs = np.array(llrs, dtype=np.float64, copy=True)
        llrs[..., is_rare] = np.clip(llrs[..., is_rare], -cap, cap)
    out = np.zeros(llrs.shape[:-1] + (n_blocks,), dtype=np.float64)
    if block.size:
        starts = np.r_[0, np.flatnonzero(block[1:] != block[:-1]) + 1]
        sums = np.add.reduceat(llrs, starts, axis=-1)
        out[..., block[starts]] = sums
    return np.clip(out * TEMPER, -BLOCK_CLIP, BLOCK_CLIP)


def hmm_smooth_2state(block_llr, stay=HMM_STAY, prior=HMM_CAND_PRIOR):
    """2-state HMM forward-backward posteriors and exact log-space full-interval sharing log-odds.

    Uses a 3-state exact log-space DP (off / pure-on / impure-on) to compute
    log P(all blocks state 1, data) - log P(not all blocks state 1, data) without
    floating-point cancellation even at extreme positive log-odds.
    """
    llr = np.asarray(block_llr, dtype=np.float64)
    B = llr.shape[-1]
    lead = llr.shape[:-1]
    t11 = stay + (1.0 - stay) * prior
    t10 = (1.0 - stay) * (1.0 - prior)
    t01 = (1.0 - stay) * prior
    t00 = stay + (1.0 - stay) * (1.0 - prior)
    T = np.array([[t00, t01], [t10, t11]])

    # Standard scaled forward-backward for per-block marginal posterior P(state_b = 1 | data)
    ev = np.stack([np.zeros_like(llr), llr], axis=-1)
    m = ev.max(axis=-1, keepdims=True)
    lik = np.exp(ev - m)
    fwd = np.empty_like(lik)
    p0 = np.array([1.0 - prior, prior])
    for b in range(B):
        pred = p0 if b == 0 else fwd[..., b - 1, :] @ T
        unnorm = pred * lik[..., b, :]
        fwd[..., b, :] = unnorm / unnorm.sum(axis=-1, keepdims=True)
    post = fwd.copy()
    bwd = np.ones(lead + (2,), dtype=np.float64)
    for b in range(B - 2, -1, -1):
        w = lik[..., b + 1, :] * bwd
        bwd = w @ T.T
        bwd /= bwd.sum(axis=-1, keepdims=True)
        post[..., b, :] *= bwd
        post[..., b, :] /= post[..., b, :].sum(axis=-1, keepdims=True)

    # Exact 3-state log-space DP for full-interval log-odds (zero cancellation)
    lt11, lt10, lt01, lt00 = np.log(t11), np.log(t10), np.log(t01), np.log(t00)
    s_pure = np.log(prior) + llr[..., 0]
    s_off = np.full(lead, np.log(1.0 - prior), dtype=np.float64)
    s_imp = np.full(lead, -np.inf, dtype=np.float64)
    for b in range(1, B):
        s_on_prev = np.logaddexp(s_pure, s_imp)
        next_pure = s_pure + lt11 + llr[..., b]
        next_off = np.logaddexp(s_off + lt00, s_on_prev + lt10)
        next_imp = np.logaddexp(s_off + lt01, s_imp + lt11) + llr[..., b]
        s_pure, s_off, s_imp = next_pure, next_off, next_imp
    log_not_all1 = np.logaddexp(s_off, s_imp)
    full_logodds = s_pure - log_not_all1
    return post[..., 1], full_logodds


def pair_llr_matrix(a_dos, b_dos, mu, var, e=ERROR):
    """Exact pairwise LLR for sharing 1 copy vs. 0 copies under local frequency moments (mu, var).

    Dosages follow packed AADR encoding: 0 (ref hom / draw 0), 1 (het, treated uninformative),
    2 (alt hom / draw 1), 3 (missing).
    """
    e00 = np.maximum(0.0, (1.0 - mu) ** 2 + var)
    e01 = np.maximum(0.0, mu * (1.0 - mu) - var)
    e11 = np.maximum(0.0, mu ** 2 + var)

    def apply_err(p00, p01, p11):
        a = 1.0 - e
        q11 = a * a * p11 + 2.0 * a * e * p01 + e * e * p00
        q00 = a * a * p00 + 2.0 * a * e * p01 + e * e * p11
        q01 = (a * a + e * e) * p01 + a * e * (p11 + p00)
        return np.clip(q00, 1e-12, 1.0), np.clip(q01, 1e-12, 1.0), np.clip(q11, 1e-12, 1.0)

    q00_0, q01_0, q11_0 = apply_err(e00, e01, e11)
    q00_1, q01_1, q11_1 = apply_err(
        0.25 * (1.0 - mu) + 0.75 * e00,
        0.75 * e01,
        0.25 * mu + 0.75 * e11,
    )
    l00 = np.log(q00_1 / q00_0)
    l01 = np.log(q01_1 / q01_0)
    l11 = np.log(q11_1 / q11_0)

    a0 = a_dos == 0
    a2 = a_dos == 2
    b0 = b_dos == 0
    b2 = b_dos == 2
    return (
        (a0[:, None, :] & b0[None, :, :]) * l00[None, None, :]
        + (a2[:, None, :] & b2[None, :, :]) * l11[None, None, :]
        + ((a0[:, None, :] & b2[None, :, :]) | (a2[:, None, :] & b0[None, :, :])) * l01[None, None, :]
    )


def score_locus(c_dos, t_dos, block, n_blocks, mu, var, is_rare, e=ERROR):
    """Score N candidate rows t_dos against K contributor rows c_dos across n_blocks 1 cM blocks.

    Returns (scores_dict, diagnostics_dict).
    """
    K, _ = c_dos.shape
    p_grid, pi = beta_quadrature(mu, var)
    R = len(p_grid)
    s1 = 1.0 - 2.0 * e

    cc_m = pair_llr_matrix(c_dos, c_dos, mu, var, e)
    cc_b = block_reduce(cc_m, block, n_blocks, is_rare=is_rare)
    ct_m = pair_llr_matrix(c_dos, t_dos, mu, var, e)
    ct_b = block_reduce(ct_m, block, n_blocks, is_rare=is_rare)
    pair_totals = ct_b.sum(axis=-1)
    max_pair = pair_totals.max(axis=0)
    mean_pair = pair_totals.mean(axis=0)

    q1_r = np.clip(e + s1 * 0.5 * (1.0 + p_grid), 1e-12, 1.0 - 1e-12)
    q0_r = np.clip(e + s1 * 0.5 * p_grid, 1e-12, 1.0 - 1e-12)
    qu_r = np.clip(e + s1 * p_grid, 1e-12, 1.0 - 1e-12)
    L1 = np.array([1.0 - q1_r, np.ones(R), q1_r, np.ones(R)])
    L0 = np.array([1.0 - q0_r, np.ones(R), q0_r, np.ones(R)])
    Lu = np.array([1.0 - qu_r, np.ones(R), qu_r, np.ones(R)])
    c_L1, c_L0, c_Lu = L1[c_dos], L0[c_dos], Lu[c_dos]

    log_pi1 = np.log(np.clip(pi * p_grid[None, :], 1e-300, 1.0))
    log_pi0 = np.log(np.clip(pi * (1.0 - p_grid[None, :]), 1e-300, 1.0))

    pair_cc_tot = cc_b.sum(axis=-1)
    np.fill_diagonal(pair_cc_tot, 0.0)
    mean_cc = pair_cc_tot.sum(axis=1) / max(1, K - 1)
    w_init = np.clip(0.88 + 0.10 * np.tanh(mean_cc / 2.0), 0.78, 0.98)
    w = np.repeat(w_init[:, None], n_blocks, axis=1)

    for _ in range(N_EM):
        wm = w[:, block, None]
        log_p1 = np.log(np.clip(wm * c_L1 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
        log_p0 = np.log(np.clip(wm * c_L0 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
        sum1 = log_pi1 + log_p1.sum(axis=0)
        sum0 = log_pi0 + log_p0.sum(axis=0)
        loo1 = sum1[None, :, :] - log_p1
        loo0 = sum0[None, :, :] - log_p0
        mmax = np.maximum(loo1.max(axis=-1, keepdims=True), loo0.max(axis=-1, keepdims=True))
        w1 = np.exp(loo1 - mmax)
        w0 = np.exp(loo0 - mmax)
        lik_h1 = (w1 * c_L1 + w0 * c_L0).sum(axis=-1)
        lik_h0 = ((w1 + w0) * c_Lu).sum(axis=-1)
        llr_k = np.log(np.clip(lik_h1, 1e-300, None) / np.clip(lik_h0, 1e-300, None))
        blk_k = block_reduce(llr_k, block, n_blocks, is_rare=is_rare)
        w, _ = hmm_smooth_2state(blk_k, stay=HMM_STAY, prior=EM_PRIOR)

    wm = w[:, block, None]
    log_p1 = np.log(np.clip(wm * c_L1 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
    log_p0 = np.log(np.clip(wm * c_L0 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
    fin1 = log_pi1 + log_p1.sum(axis=0)
    fin0 = log_pi0 + log_p0.sum(axis=0)
    fmax = np.maximum(fin1.max(axis=-1, keepdims=True), fin0.max(axis=-1, keepdims=True))
    W1 = np.exp(fin1 - fmax)
    W0 = np.exp(fin0 - fmax)
    Z = (W1 + W0).sum(axis=-1, keepdims=True)
    W1 /= Z
    W0 /= Z

    p2_h1 = np.clip(W1 @ q1_r + W0 @ q0_r, 1e-12, 1.0 - 1e-12)
    p2_h0 = np.clip((W1 + W0) @ qu_r, 1e-12, 1.0 - 1e-12)
    ll2 = np.log(p2_h1 / p2_h0)
    ll0 = np.log((1.0 - p2_h1) / (1.0 - p2_h0))

    m_llr = np.where(t_dos == 2, ll2[None, :], np.where(t_dos == 0, ll0[None, :], 0.0))
    b_llr = block_reduce(m_llr, block, n_blocks, is_rare=is_rare)
    _, full_lo = hmm_smooth_2state(b_llr, stay=HMM_STAY, prior=HMM_CAND_PRIOR)

    w_norm = np.maximum(w.sum(axis=0), 1e-6)
    weighted_pair = ((w[:, None, :] * ct_b).sum(axis=0) / w_norm[None, :]).sum(axis=-1)

    scores = dict(
        max_pair=max_pair,
        mean_pair=mean_pair,
        weighted_pair=weighted_pair,
        pattern_sum=b_llr.sum(axis=-1),
        pattern_hmm=full_lo,
    )
    diag = dict(
        mean_w=float(w.mean()),
        min_contrib_w=float(w.mean(axis=1).min()),
    )
    return scores, diag
