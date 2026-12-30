"""Probabilistic copy-aware pattern recognition over frozen AtlasStore local patterns.

Separates pattern recognition in sparse genomes from pattern discovery:
- Connected rare-allele clusters (`rare_pair` components): exact two-copy haplotype
  mixture fitting and marginal likelihood scoring (pseudohaploid and diploid),
  preserving single-allele partial evidence and preventing within-cluster LD double-counting.
- Local `short_ld` windows: unordered two-copy mixture likelihood without a hard
  minimum-marker abstention floor.
- Ordered `local_combination` chains: two-copy Markov chain forward-backward scoring
  that bridges unobserved parts and rewards coherent cross-window persistence.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

import numpy as np

from ..components import rare_components
from .short_ld import ERROR_RATE

_EPS = 1e-6


@dataclass(frozen=True)
class RareCluster:
    """Connected component of `rare_pair` vertices sharing marker columns."""
    cluster_id: str
    chrom: int
    cols: np.ndarray          # (M,) int64 global marker columns, sorted by (bp, col)
    bps: np.ndarray           # (M,) int64 GRCh37 base-pair coordinates
    cms: np.ndarray           # (M,) float64 genetic coordinates (cM)
    minor_draws: np.ndarray   # (M,) int8 stored minor allele draw (0 or 1)
    p_ref_minor: np.ndarray   # (M,) float64 smoothed reference minor frequency
    vertex_ids: tuple[str, ...]
    pair_local_indices: tuple[tuple[int, int], ...]

    @property
    def n_markers(self) -> int:
        return int(len(self.cols))

    @property
    def start_cm(self) -> float:
        return float(self.cms.min())

    @property
    def end_cm(self) -> float:
        return float(self.cms.max())

    @property
    def span_cm(self) -> float:
        return float(self.cms.max() - self.cms.min())


@dataclass(frozen=True)
class TwoCopyModel:
    """Chromosome-level allele profiles `theta` (S, M) and weights `pi` (S,)."""
    theta: np.ndarray         # (S, M) allele probabilities in [0, 1]; row 0 is background
    pi: np.ndarray            # (S,) chromosome-level state weights summing to 1
    error: float = ERROR_RATE

    @property
    def n_states(self) -> int:
        return int(self.theta.shape[0])

    @property
    def n_markers(self) -> int:
        return int(self.theta.shape[1])

    def mu(self) -> np.ndarray:
        return error_adjusted(self.theta, self.error)


@dataclass(frozen=True)
class ChainModel:
    """Two-copy Markov chain across ordered local parts."""
    part_models: tuple[TwoCopyModel, ...]
    transitions: tuple[np.ndarray, ...]  # length L-1; T[t] has shape (S_t, S_{t+1}), rows sum to 1
    gaps_cm: tuple[float, ...]


def error_adjusted(theta: np.ndarray, error: float = ERROR_RATE) -> np.ndarray:
    """Apply symmetric genotyping error to chromosome-level allele probabilities."""
    arr = np.asarray(theta, dtype=np.float64)
    return np.clip(error + (1.0 - 2.0 * error) * arr, _EPS, 1.0 - _EPS)


def polarize_minor_draws(draws: np.ndarray, minor_draws: np.ndarray) -> np.ndarray:
    """Map raw single draws (-1, 0, 1) to minor-allele indicators (-1, 0, 1)."""
    out = np.full(draws.shape, -1, dtype=np.int8)
    valid = draws >= 0
    minor = np.asarray(minor_draws, dtype=np.int8)[None, :]
    out[valid] = (draws[valid] == np.broadcast_to(minor, draws.shape)[valid]).astype(np.int8)
    return out


def polarize_minor_diploid(dosages: np.ndarray, minor_draws: np.ndarray) -> np.ndarray:
    """Map raw diploid dosages (-1, 0, 1, 2) to minor-allele counts (-1, 0, 1, 2)."""
    out = np.full(dosages.shape, -1, dtype=np.int8)
    valid = (dosages >= 0) & (dosages <= 2)
    minor = np.asarray(minor_draws, dtype=np.int8)[None, :]
    b_minor = np.broadcast_to(minor, dosages.shape)
    out[valid] = np.where(b_minor[valid] == 1, dosages[valid], 2 - dosages[valid]).astype(np.int8)
    return out


def extract_rare_clusters(store: Any) -> list[RareCluster]:
    """Assemble connected components of `rare_pair` vertices from an AtlasStore."""
    return [
        RareCluster(
            cluster_id=c.cluster_id, chrom=c.chrom,
            cols=np.asarray(c.cols, dtype=np.int64),
            bps=np.asarray(c.bps, dtype=np.int64),
            cms=np.asarray(c.cms, dtype=np.float64),
            minor_draws=np.asarray(c.minor_draws, dtype=np.int8),
            p_ref_minor=np.asarray(c.p_ref_minor, dtype=np.float64),
            vertex_ids=c.vertex_ids, pair_local_indices=c.pair_local_indices,
        )
        for c in rare_components(store)
    ]


def _pseudohaploid_ll(
    zeros: np.ndarray, ones: np.ndarray, mu1: np.ndarray, mu2: np.ndarray,
) -> np.ndarray:
    """Return log likelihoods for all ordered state pairs using fixed observation masks."""
    q = 0.5 * (mu1[:, None, :] + mu2[None, :, :])
    q = np.clip(q, _EPS, 1.0 - _EPS).reshape(len(mu1) * len(mu2), zeros.shape[1])
    return zeros @ np.log(1.0 - q).T + ones @ np.log(q).T


def two_copy_emission_ll(
    obs: np.ndarray,
    mu1: np.ndarray,
    mu2: np.ndarray | None = None,
    *,
    mode: str = "pseudohaploid",
) -> np.ndarray:
    """Compute exact per-individual two-copy emission log-likelihoods of shape (N, S1, S2).

    `obs` is shape (N, M):
    - mode="pseudohaploid": values in {-1 (missing), 0, 1}
    - mode="diploid": values in {-1 (missing), 0, 1, 2}
    Missing entries contribute 0.0 log-likelihood (exact marginalization).
    """
    if mu2 is None:
        mu2 = mu1
    mu1 = np.clip(np.asarray(mu1, dtype=np.float64), _EPS, 1.0 - _EPS)
    mu2 = np.clip(np.asarray(mu2, dtype=np.float64), _EPS, 1.0 - _EPS)
    s1, m = mu1.shape
    s2, m2 = mu2.shape
    if m != m2 or obs.shape[1] != m:
        raise ValueError(f"Shape mismatch: obs={obs.shape}, mu1={mu1.shape}, mu2={mu2.shape}")
    n = obs.shape[0]
    if m == 0:
        return np.zeros((n, s1, s2), dtype=np.float64)

    if mode == "pseudohaploid":
        zeros = (obs == 0).astype(np.float64)
        ones = (obs == 1).astype(np.float64)
        ll = _pseudohaploid_ll(zeros, ones, mu1, mu2)
    elif mode == "diploid":
        u = mu1[:, None, :]   # (S1, 1, M)
        v = mu2[None, :, :]   # (1, S2, M)
        p0 = np.clip((1.0 - u) * (1.0 - v), _EPS, 1.0 - _EPS).reshape(s1 * s2, m)
        p1 = np.clip(u * (1.0 - v) + (1.0 - u) * v, _EPS, 1.0 - _EPS).reshape(s1 * s2, m)
        p2 = np.clip(u * v, _EPS, 1.0 - _EPS).reshape(s1 * s2, m)
        g0 = (obs == 0).astype(np.float64)
        g1 = (obs == 1).astype(np.float64)
        g2 = (obs == 2).astype(np.float64)
        ll = g0 @ np.log(p0).T + g1 @ np.log(p1).T + g2 @ np.log(p2).T
    else:
        raise ValueError(f"Unknown observation mode {mode!r}")
    return ll.reshape(n, s1, s2)


def two_copy_log_marginal(
    obs: np.ndarray,
    model1: TwoCopyModel,
    model2: TwoCopyModel | None = None,
    *,
    mode: str = "pseudohaploid",
) -> np.ndarray:
    """Exact marginal log-likelihood log P(obs | copy1 ~ model1, copy2 ~ model2) of shape (N,)."""
    if model2 is None:
        model2 = model1
    ll = two_copy_emission_ll(obs, model1.mu(), model2.mu(), mode=mode)
    log_prior = (
        np.log(np.clip(model1.pi, 1e-12, 1.0))[:, None]
        + np.log(np.clip(model2.pi, 1e-12, 1.0))[None, :]
    )
    joint = ll + log_prior[None, :, :]
    flat = joint.reshape(obs.shape[0], -1)
    mx = flat.max(axis=1)
    return mx + np.log(np.exp(flat - mx[:, None]).sum(axis=1))


def two_copy_posterior(
    obs: np.ndarray,
    model1: TwoCopyModel,
    model2: TwoCopyModel | None = None,
    *,
    mode: str = "pseudohaploid",
) -> tuple[np.ndarray, np.ndarray]:
    """Return (posterior (N, S1, S2), log_marginal (N,))."""
    if model2 is None:
        model2 = model1
    ll = two_copy_emission_ll(obs, model1.mu(), model2.mu(), mode=mode)
    log_prior = (
        np.log(np.clip(model1.pi, 1e-12, 1.0))[:, None]
        + np.log(np.clip(model2.pi, 1e-12, 1.0))[None, :]
    )
    joint = ll + log_prior[None, :, :]
    return _normalize_joint(joint)


def _normalize_joint(joint: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n, s1, s2 = joint.shape
    flat = joint.reshape(n, s1 * s2)
    mx = flat.max(axis=1, keepdims=True)
    w = np.exp(flat - mx)
    z = w.sum(axis=1, keepdims=True)
    log_marg = mx[:, 0] + np.log(z[:, 0])
    return (w / z).reshape(n, s1, s2), log_marg


def fit_two_copy_em(
    draws: np.ndarray,
    theta_init: np.ndarray,
    pi_init: np.ndarray,
    p_bg_prior: np.ndarray,
    *,
    error: float = ERROR_RATE,
    n_iter: int = 20,
    update_theta: bool = True,
    update_bg: bool = True,
    alpha_bg: float = 2.0,
    alpha_hap: float = 0.5,
    pi_prior: np.ndarray | None = None,
    alpha_pi: float = 2.0,
) -> tuple[TwoCopyModel, float, np.ndarray]:
    """Fit a two-copy mixture by expectation maximization on pseudohaploid draws.

    Rows containing only missing draws contribute neither likelihood nor mass.
    Return the fitted model, its log likelihood and expected counts of chromosome
    copies per state. The draw masks are constant across all iterations.
    """
    _, m = draws.shape
    valid_person = (draws >= 0).any(axis=1)
    if not valid_person.any():
        theta = np.clip(theta_init.astype(np.float64), 0.0, 1.0)
        pi = np.asarray(pi_init, dtype=np.float64)
        pi = pi / pi.sum()
        return TwoCopyModel(theta=theta, pi=pi, error=error), 0.0, np.zeros(len(pi), dtype=np.float64)

    if theta_init.shape[1] != m:
        raise ValueError(f"Shape mismatch: draws={draws.shape}, theta={theta_init.shape}")
    sub = draws[valid_person]
    zeros = (sub == 0).astype(np.float64)
    ones = (sub == 1).astype(np.float64)
    n_eff = float(sub.shape[0])

    theta = np.clip(theta_init.astype(np.float64).copy(), 0.0, 1.0)
    pi = np.clip(np.asarray(pi_init, dtype=np.float64).copy(), 1e-8, 1.0)
    pi /= pi.sum()
    s = theta.shape[0]
    p_bg_prior = np.clip(np.asarray(p_bg_prior, dtype=np.float64), 1e-4, 1.0 - 1e-4)
    if pi_prior is None:
        pi_prior_vec = np.full(s, 1.0 / s, dtype=np.float64)
    else:
        pi_prior_vec = np.clip(np.asarray(pi_prior, dtype=np.float64), 1e-8, 1.0)
        pi_prior_vec /= pi_prior_vec.sum()

    def expectation(th: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        # Only the state probabilities change between iterations.
        mu = error_adjusted(th, error)
        ll = _pseudohaploid_ll(zeros, ones, mu, mu)
        lp = np.log(np.clip(weights, 1e-12, 1.0))
        joint = ll.reshape(len(sub), s, s) + (lp[:, None] + lp[None, :])
        gamma, lm = _normalize_joint(joint)
        return gamma, lm, mu

    a0 = alpha_bg * p_bg_prior
    b0 = alpha_bg * (1.0 - p_bg_prior)
    log_lik = -math.inf
    inv_span = 1.0 / (1.0 - 2.0 * error)

    for _ in range(n_iter):
        gamma, lm, mu = expectation(theta, pi)
        new_ll = float(lm.sum())
        # Expected chromosome count in each state across the 2*n_eff chromosomes
        chrom_mass = gamma.sum(axis=(0, 2)) + gamma.sum(axis=(0, 1))
        pi = (chrom_mass + alpha_pi * pi_prior_vec) / (2.0 * n_eff + alpha_pi)

        if update_theta or update_bg:
            g_flat = gamma.reshape(sub.shape[0], s * s)
            # (M, S, S): expected number of 1-draws / 0-draws in joint state (c1, c2)
            cnt1 = (ones.T @ g_flat).reshape(m, s, s)
            cnt0 = (zeros.T @ g_flat).reshape(m, s, s)
            # Conditional attribution of a draw to copy 1 (and by symmetry copy 2)
            mu_m = mu.T  # (M, S)
            r1 = mu_m[:, :, None] / np.maximum(mu_m[:, :, None] + mu_m[:, None, :], 1e-12)
            r0 = (1.0 - mu_m[:, :, None]) / np.maximum(
                (1.0 - mu_m[:, :, None]) + (1.0 - mu_m[:, None, :]), 1e-12
            )
            # Copy 1 receives r1 * cnt1; copy 2 receives r1.transpose(0,2,1) * cnt1 -> symmetry!
            e_ones = ((cnt1 + cnt1.transpose(0, 2, 1)) * r1).sum(axis=2).T   # (S, M)
            e_zeros = ((cnt0 + cnt0.transpose(0, 2, 1)) * r0).sum(axis=2).T  # (S, M)

            if update_bg:
                mu0_hat = (e_ones[0] + a0) / np.maximum(e_ones[0] + e_zeros[0] + a0 + b0, 1e-12)
                theta[0] = np.clip((mu0_hat - error) * inv_span, 1e-4, 0.49)
            if update_theta and s > 1:
                muh_hat = (e_ones[1:] + alpha_hap) / np.maximum(
                    e_ones[1:] + e_zeros[1:] + 2.0 * alpha_hap, 1e-12
                )
                theta[1:] = np.clip((muh_hat - error) * inv_span, 0.0, 1.0)

        if abs(new_ll - log_lik) < 1e-5:
            log_lik = new_ll
            break
        log_lik = new_ll

    gamma, lm, _ = expectation(theta, pi)
    chrom_mass = gamma.sum(axis=(0, 2)) + gamma.sum(axis=(0, 1))
    return TwoCopyModel(theta=theta, pi=pi, error=error), float(lm.sum()), chrom_mass


def fit_hidden_profiles_two_copy(
    hid_draws: np.ndarray,
    gamma: np.ndarray,
    p_bg_mat: np.ndarray,
    prior_phi: np.ndarray,
    *,
    alpha_prior: float = 1.0,
    error: float = ERROR_RATE,
    n_iter: int = 12,
) -> np.ndarray:
    """Estimate hidden-marker chromosome profiles phi[1..S-1, M_hid] given fixed two-copy gamma.

    `hid_draws`: (N, M_hid) int8 in {-1, 0, 1}.
    `gamma`: (N, S, S) float64 visible-data two-copy state posterior (row 0 = background).
    `p_bg_mat`: (N, M_hid) individual background allele probabilities.
    `prior_phi`: (S-1, M_hid) shrinkage targets, or one shared (M_hid,) target.
    """
    n, mh = hid_draws.shape
    s = gamma.shape[1]
    k_states = s - 1
    phi = np.clip(np.asarray(prior_phi, dtype=np.float64).copy(), 1e-4, 1.0 - 1e-4)
    if phi.ndim == 1:
        phi = np.tile(phi[None, :], (k_states, 1))
    if n == 0 or mh == 0:
        return phi

    zeros = (hid_draws == 0).astype(np.float64)   # (N, M_hid)
    ones = (hid_draws == 1).astype(np.float64)    # (N, M_hid)
    inv_span = 1.0 / (1.0 - 2.0 * error)

    # Background frequencies vary by individual. The shrinkage target stays fixed.
    a_pr = alpha_prior * prior_phi
    b_pr = alpha_prior * (1.0 - prior_phi)
    mu_bg = np.clip(p_bg_mat, error, 1.0 - error)  # (N, M_hid)

    for _ in range(n_iter):
        mu_h = error_adjusted(phi, error)          # (K, M_hid)
        # Expected 1-reads and 0-reads attributed to each haplotype state c in 1..K across all individuals
        e_ones = np.zeros((k_states, mh), dtype=np.float64)
        e_zeros = np.zeros((k_states, mh), dtype=np.float64)

        for c1 in range(1, s):
            mh1 = mu_h[c1 - 1][None, :]            # (1, M_hid)
            # Partner c2 = 0 (background)
            g_pair = gamma[:, c1, 0] + gamma[:, 0, c1]   # (N,)
            r1 = mh1 / np.maximum(mh1 + mu_bg, 1e-12)
            r0 = (1.0 - mh1) / np.maximum((1.0 - mh1) + (1.0 - mu_bg), 1e-12)
            e_ones[c1 - 1] += (g_pair[:, None] * ones * r1).sum(axis=0)
            e_zeros[c1 - 1] += (g_pair[:, None] * zeros * r0).sum(axis=0)
            # Partner c2 >= 1 (other haplotype state, including homozygote c2 == c1)
            for c2 in range(1, s):
                mh2 = mu_h[c2 - 1][None, :]
                g_pair2 = (2.0 * gamma[:, c1, c1]) if c2 == c1 else (gamma[:, c1, c2] + gamma[:, c2, c1])
                r1_2 = mh1 / np.maximum(mh1 + mh2, 1e-12)
                r0_2 = (1.0 - mh1) / np.maximum((1.0 - mh1) + (1.0 - mh2), 1e-12)
                e_ones[c1 - 1] += (g_pair2[:, None] * ones * r1_2).sum(axis=0)
                e_zeros[c1 - 1] += (g_pair2[:, None] * zeros * r0_2).sum(axis=0)

        mu_hat = (e_ones + a_pr) / np.maximum(e_ones + e_zeros + a_pr + b_pr, 1e-12)
        new_phi = np.clip((mu_hat - error) * inv_span, 1e-4, 1.0 - 1e-4)
        if float(np.max(np.abs(new_phi - phi))) < 1e-5:
            phi = new_phi
            break
        phi = new_phi
    return phi


def two_copy_hidden_probs(
    gamma: np.ndarray,
    p_bg_mat: np.ndarray,
    phi_haps: np.ndarray,
    *,
    error: float = ERROR_RATE,
) -> np.ndarray:
    """Compute exact two-copy marginal P(x_hid_{i,j} = 1 | gamma_i, p_bg_{i,j}, phi_haps)."""
    mu_bg = np.clip(p_bg_mat, error, 1.0 - error)
    mu_h = error_adjusted(phi_haps, error)         # (S-1, M_hid)
    # Either copy supplies a draw with equal probability. Marginalize both axes.
    copy_marg = 0.5 * (gamma.sum(axis=2) + gamma.sum(axis=1))  # (N, S), rows sum to 1
    out = copy_marg[:, 0:1] * mu_bg + copy_marg[:, 1:] @ mu_h
    return np.clip(out, error, 1.0 - error)


def fit_rare_cluster(
    minor_draws: np.ndarray,
    p_ref_minor: np.ndarray,
    *,
    max_k: int = 2,
    error: float = ERROR_RATE,
    min_bic_gain: float = 6.0,
    min_hap_chroms: float = 6.0,
    min_hap_diff: float = 0.20,
) -> TwoCopyModel:
    """Fit an unsupervised 1- or 2-haplotype rare cluster model on `catalog` single draws.

    `minor_draws` has shape (N, M) polarized so 1 = minor allele, 0 = major, -1 = missing.
    """
    n, m = minor_draws.shape
    p0 = np.clip(np.asarray(p_ref_minor, dtype=np.float64), 1e-4, 0.25)

    # K = 1 model: background + 1 coupled rare haplotype
    theta1_init = np.vstack([p0, np.full(m, 0.90, dtype=np.float64)])
    pi1_init = np.array([0.95, 0.05], dtype=np.float64)
    best_model, best_ll, _ = fit_two_copy_em(
        minor_draws, theta1_init, pi1_init, p0,
        error=error, n_iter=20, update_theta=True, update_bg=True,
        alpha_bg=2.0, alpha_hap=0.5, pi_prior=pi1_init, alpha_pi=2.0,
    )

    # Attempt K = 2 only for multi-marker clusters (m >= 4) that may bridge two sub-haplotypes
    n_valid = int((minor_draws >= 0).any(axis=1).sum())
    if max_k >= 2 and m >= 4 and n_valid >= 32:
        carriers = (minor_draws == 1).any(axis=1)
        if int(carriers.sum()) >= 8:
            sub_c = minor_draws[carriers]
            x = np.where(sub_c == 1, 1.0, 0.0) - np.where(sub_c >= 0, p0[None, :], 0.0)
            x -= x.mean(axis=0, keepdims=True)
            xtx = x.T @ x
            _, evecs = np.linalg.eigh(xtx)
            proj = x @ evecs[:, -1]
            pivot = int(np.argmax(np.abs(proj)))
            if proj[pivot] < 0.0:
                proj = -proj
            g_hi = proj >= float(np.median(proj))
            g_lo = ~g_hi
            if int(g_hi.sum()) >= 3 and int(g_lo.sum()) >= 3:
                def _group_profile(mask: np.ndarray) -> np.ndarray:
                    s_obs = sub_c[mask]
                    c1 = (s_obs == 1).sum(axis=0).astype(np.float64)
                    cn = (s_obs >= 0).sum(axis=0).astype(np.float64)
                    return np.clip((c1 + 0.5) / (cn + 1.0), 0.05, 0.98)

                h_a = _group_profile(g_hi)
                h_b = _group_profile(g_lo)
                if float(np.abs(h_a - h_b).mean()) >= 0.08:
                    theta2_init = np.vstack([p0, h_a, h_b])
                    pi2_init = np.array([0.92, 0.04, 0.04], dtype=np.float64)
                    cand_model, cand_ll, chrom_mass = fit_two_copy_em(
                        minor_draws, theta2_init, pi2_init, p0,
                        error=error, n_iter=25, update_theta=True, update_bg=True,
                        alpha_bg=2.0, alpha_hap=0.5, pi_prior=pi2_init, alpha_pi=2.0,
                    )
                    # Effective complexity penalty scaled to the informative carrier count
                    n_car = int(carriers.sum())
                    pen_per_param = max(2.0, 0.5 * math.log(max(n_car, 2)))
                    bic_gain = 2.0 * (cand_ll - best_ll) - (m + 1) * pen_per_param
                    h1, h2 = cand_model.theta[1], cand_model.theta[2]
                    if (
                        bic_gain >= min_bic_gain
                        and float(chrom_mass[1:].min()) >= min_hap_chroms
                        and float(np.abs(h1 - h2).mean()) >= min_hap_diff
                        and float(h1.max()) >= 0.45
                        and float(h2.max()) >= 0.45
                    ):
                        # Canonical deterministic order by descending chromosome weight
                        if cand_model.pi[2] > cand_model.pi[1]:
                            order = [0, 2, 1]
                            cand_model = TwoCopyModel(
                                theta=cand_model.theta[order],
                                pi=cand_model.pi[order],
                                error=error,
                            )
                        best_model = cand_model
    return best_model


def fit_cohort_two_copy(
    draws: np.ndarray,
    base_model: TwoCopyModel,
    p_bg_prior: np.ndarray | None = None,
    *,
    update_bg: bool = True,
    alpha_bg: float = 2.0,
    alpha_pi: float = 2.0,
    n_iter: int = 15,
    pi_prior: np.ndarray | None = None,
) -> TwoCopyModel:
    """Adapt chromosome state weights (and optionally residual background) to a training cohort.

    Keeps the unsupervised pattern haplotype profiles `theta[1:]` strictly frozen.
    """
    prior_bg = base_model.theta[0] if p_bg_prior is None else np.asarray(p_bg_prior, dtype=np.float64)
    prior_pi = base_model.pi if pi_prior is None else np.asarray(pi_prior, dtype=np.float64)
    adapted, _, _ = fit_two_copy_em(
        draws,
        theta_init=base_model.theta,
        pi_init=prior_pi,
        p_bg_prior=prior_bg,
        error=base_model.error,
        n_iter=n_iter,
        update_theta=False,
        update_bg=update_bg,
        alpha_bg=alpha_bg,
        pi_prior=prior_pi,
        alpha_pi=alpha_pi,
    )
    return adapted


def fit_contrast_two_copy(
    draws_a: np.ndarray,
    draws_b: np.ndarray,
    base_model: TwoCopyModel,
    *,
    update_bg: bool = True,
    alpha_bg: float = 2.0,
    alpha_pi: float = 2.0,
    n_iter: int = 15,
    floor: float = 1e-4,
) -> tuple[TwoCopyModel, TwoCopyModel]:
    """Fit balanced-prior two-copy models for a two-cohort contrast (A vs. B).

    Uses the equal-weighted empirical pooled state weights and background rates across A and B
    as the shared Dirichlet/Beta prior so cohorts with unequal sample sizes yield zero drift
    on markers or clusters absent from both cohorts.
    """
    # Exact tie when neither cohort observes any minor allele in a rare cluster
    if update_bg and not (draws_a == 1).any() and not (draws_b == 1).any():
        s = base_model.n_states
        pi_zero = np.full(s, floor, dtype=np.float64)
        pi_zero[0] = max(floor, 1.0 - floor * (s - 1))
        pi_zero /= pi_zero.sum()
        theta_zero = base_model.theta.copy()
        theta_zero[0] = floor
        tied = TwoCopyModel(theta=theta_zero, pi=pi_zero, error=base_model.error)
        return tied, tied
    raw_a = fit_cohort_two_copy(
        draws_a, base_model, update_bg=update_bg, alpha_bg=0.05, alpha_pi=0.05, n_iter=n_iter,
    )
    raw_b = fit_cohort_two_copy(
        draws_b, base_model, update_bg=update_bg, alpha_bg=0.05, alpha_pi=0.05, n_iter=n_iter,
    )
    pi_pool = np.clip(0.5 * (raw_a.pi + raw_b.pi), floor, 1.0)
    pi_pool /= pi_pool.sum()
    bg_pool = np.clip(0.5 * (raw_a.theta[0] + raw_b.theta[0]), floor, 0.49) if update_bg else base_model.theta[0]
    mod_a = fit_cohort_two_copy(
        draws_a, base_model, p_bg_prior=bg_pool, pi_prior=pi_pool,
        update_bg=update_bg, alpha_bg=alpha_bg, alpha_pi=alpha_pi, n_iter=n_iter,
    )
    mod_b = fit_cohort_two_copy(
        draws_b, base_model, p_bg_prior=bg_pool, pi_prior=pi_pool,
        update_bg=update_bg, alpha_bg=alpha_bg, alpha_pi=alpha_pi, n_iter=n_iter,
    )
    # Clamp tiny symmetric floor on absent alleles/states
    for mod in (mod_a, mod_b):
        if update_bg:
            mod.theta[0] = np.clip(mod.theta[0], floor, 0.49)
    return mod_a, mod_b


def estimate_contrast_frequencies(
    draws_a: np.ndarray,
    draws_b: np.ndarray,
    *,
    alpha: float = 2.0,
    floor: float = 1e-4,
) -> tuple[np.ndarray, np.ndarray]:
    """Contrast-pooled empirical-Bayes allele frequencies for single-SNP scoring (A vs. B)."""
    na = (draws_a >= 0).sum(axis=0).astype(np.float64)
    ka = (draws_a == 1).sum(axis=0).astype(np.float64)
    nb = (draws_b >= 0).sum(axis=0).astype(np.float64)
    kb = (draws_b == 1).sum(axis=0).astype(np.float64)
    raw_a = np.where(na > 0, ka / np.maximum(na, 1.0), 0.0)
    raw_b = np.where(nb > 0, kb / np.maximum(nb, 1.0), 0.0)
    pool = np.clip(0.5 * (raw_a + raw_b), floor, 1.0 - floor)
    pa = np.clip((ka + alpha * pool) / (na + alpha), floor, 1.0 - floor)
    pb = np.clip((kb + alpha * pool) / (nb + alpha), floor, 1.0 - floor)
    # Exact tie when both cohorts have zero minor calls (or both all-1)
    both_zero = (ka == 0) & (kb == 0)
    both_one = (ka == na) & (kb == nb) & (na > 0) & (nb > 0)
    pa = np.where(both_zero, floor, np.where(both_one, 1.0 - floor, pa))
    pb = np.where(both_zero, floor, np.where(both_one, 1.0 - floor, pb))
    return pa, pb


def fit_short_ld_two_copy(
    draws: np.ndarray,
    seq: np.ndarray,
    p_ref: np.ndarray,
    *,
    error: float = ERROR_RATE,
    alpha_pi: float = 2.0,
    n_iter: int = 15,
) -> TwoCopyModel:
    """Build a two-copy model for a frozen `short_ld` window by estimating chromosome weights."""
    theta = np.vstack([np.asarray(p_ref, dtype=np.float64), np.asarray(seq, dtype=np.float64)])
    s = theta.shape[0]
    pi_init = np.full(s, 1.0 / s, dtype=np.float64)
    model, _, _ = fit_two_copy_em(
        draws,
        theta_init=theta,
        pi_init=pi_init,
        p_bg_prior=p_ref,
        error=error,
        n_iter=n_iter,
        update_theta=False,
        update_bg=False,
        pi_prior=pi_init,
        alpha_pi=alpha_pi,
    )
    return model


def _recomb_prob(gap_cm: float) -> float:
    d = max(0.0, float(gap_cm))
    return float(np.clip(0.5 * (1.0 - math.exp(-2.0 * d / 100.0)), 1e-4, 0.5))


def _chain_forward_backward(
    emissions: list[np.ndarray],
    pi1: np.ndarray,
    trans1: list[np.ndarray],
    pi2: np.ndarray | None = None,
    trans2: list[np.ndarray] | None = None,
    *,
    return_posteriors: bool = False,
) -> tuple[np.ndarray, list[np.ndarray] | None, list[np.ndarray] | None]:
    """Scaled exact two-copy chain forward-backward algorithm.

    `emissions[t]` has shape (N, S_t, S_t): log-likelihood of part t given (c1, c2).
    Copy 1 evolves via (pi1, trans1); copy 2 evolves independently via (pi2, trans2).
    """
    if pi2 is None:
        pi2 = pi1
    if trans2 is None:
        trans2 = trans1
    length = len(emissions)
    n = emissions[0].shape[0]

    alphas: list[np.ndarray] = []
    log_scales = np.zeros(n, dtype=np.float64)

    # Step 0
    e0 = emissions[0]
    m0 = e0.max(axis=(1, 2))
    w0 = np.exp(e0 - m0[:, None, None]) * (pi1[:, None] * pi2[None, :])[None, :, :]
    z0 = np.maximum(w0.sum(axis=(1, 2)), 1e-300)
    alpha = w0 / z0[:, None, None]
    log_scales += m0 + np.log(z0)
    alphas.append(alpha)

    preds: list[np.ndarray] = []
    em_scaled: list[np.ndarray] = [np.exp(e0 - m0[:, None, None])]

    for t in range(1, length):
        et = emissions[t]
        mt = et.max(axis=(1, 2))
        ex = np.exp(et - mt[:, None, None])
        pred = np.einsum("nij,ik,jl->nkl", alpha, trans1[t - 1], trans2[t - 1])
        wt = pred * ex
        zt = np.maximum(wt.sum(axis=(1, 2)), 1e-300)
        alpha = wt / zt[:, None, None]
        log_scales += mt + np.log(zt)
        alphas.append(alpha)
        preds.append(pred)
        em_scaled.append(ex)

    if not return_posteriors:
        return log_scales, None, None

    # Backward pass (scaled to prevent underflow)
    betas: list[np.ndarray] = [np.empty(0)] * length
    beta = np.ones_like(alphas[-1])
    betas[-1] = beta
    for t in range(length - 2, -1, -1):
        bw = em_scaled[t + 1] * beta
        beta = np.einsum("nkl,ik,jl->nij", bw, trans1[t], trans2[t])
        bmax = np.maximum(beta.max(axis=(1, 2)), 1e-300)
        beta = beta / bmax[:, None, None]
        betas[t] = beta

    # Per-part marginal state posteriors (N, S_t, S_t) and per-copy transition counts
    gammas: list[np.ndarray] = []
    for t in range(length):
        g = alphas[t] * betas[t]
        g /= np.maximum(g.sum(axis=(1, 2), keepdims=True), 1e-300)
        gammas.append(g)

    # Expected per-copy transition count matrix summed over N and both copies: (S_t, S_{t+1})
    xi_counts: list[np.ndarray] = []
    for t in range(length - 1):
        # Joint (n, c1, c2, c1', c2') proportional to
        # alpha_t[n, c1, c2] * T1[c1, c1'] * T2[c2, c2'] * ex_{t+1}[n, c1', c2'] * beta_{t+1}[n, c1', c2']
        # Normalize per individual n cleanly using exact factorization:
        bw = em_scaled[t + 1] * betas[t + 1]  # (N, S_{t+1}, S_{t+1})
        # Normalization constant per n: sum_{k,l} pred[n,k,l] * bw[n,k,l]
        norm = np.maximum((preds[t] * bw).sum(axis=(1, 2)), 1e-300)
        bw_n = bw / norm[:, None, None]
        # Copy 1 marginal transition: sum_{n, c2, c2'} alpha[n, c1, c2] * T2[c2, c2'] * bw_n[n, c1', c2'] * T1[c1, c1']
        a_t2 = np.einsum("nij,jl->nil", alphas[t], trans2[t])  # (N, S_t, S_{t+1})
        xi1 = np.einsum("nil,nkl->ik", a_t2, bw_n) * trans1[t]
        # Copy 2 marginal transition:
        a_t1 = np.einsum("nij,ik->nkj", alphas[t], trans1[t])  # (N, S_{t+1}, S_t)
        xi2 = np.einsum("nkj,nkl->jl", a_t1, bw_n) * trans2[t]
        xi_counts.append(xi1 + xi2)

    return log_scales, gammas, xi_counts


def fit_chain_model(
    part_draws: list[np.ndarray],
    part_models: list[TwoCopyModel],
    gaps_cm: list[float],
    *,
    prior_transitions: list[np.ndarray] | None = None,
    alpha_trans: float = 4.0,
    n_iter: int = 10,
) -> ChainModel:
    """Fit chromosome-level transition matrices along an ordered chain of local patterns."""
    length = len(part_draws)
    if length < 2 or len(part_models) != length or len(gaps_cm) != length - 1:
        raise ValueError("Expected >= 2 aligned parts and L-1 gaps")

    # Filter to individuals with at least one call in any part
    any_obs = np.logical_or.reduce([(d >= 0).any(axis=1) for d in part_draws])
    emissions = [
        two_copy_emission_ll(d[any_obs], m.mu(), m.mu(), mode="pseudohaploid")
        for d, m in zip(part_draws, part_models)
    ]

    # Build regularized independent baseline transitions
    transitions: list[np.ndarray] = []
    priors: list[np.ndarray] = []
    for t in range(length - 1):
        s_a, s_b = part_models[t].n_states, part_models[t + 1].n_states
        pi_b = np.clip(part_models[t + 1].pi, 1e-8, 1.0)
        pi_b = pi_b / pi_b.sum()
        indep = np.tile(pi_b[None, :], (s_a, 1))
        if prior_transitions is not None:
            r = _recomb_prob(gaps_cm[t])
            base_t = (1.0 - r) * prior_transitions[t] + r * indep
        else:
            base_t = indep.copy()
        base_t = np.clip(base_t, 1e-8, 1.0)
        base_t /= base_t.sum(axis=1, keepdims=True)
        priors.append(base_t)
        transitions.append(base_t.copy())

    if not any_obs.any():
        return ChainModel(
            part_models=tuple(part_models),
            transitions=tuple(transitions),
            gaps_cm=tuple(float(g) for g in gaps_cm),
        )

    pi0 = np.clip(part_models[0].pi, 1e-8, 1.0)
    pi0 = pi0 / pi0.sum()
    prev_ll = -math.inf
    for _ in range(n_iter):
        lm, _, xi_counts = _chain_forward_backward(
            emissions, pi0, transitions, pi0, transitions, return_posteriors=True
        )
        assert xi_counts is not None
        new_ll = float(lm.sum())
        for t in range(length - 1):
            num = xi_counts[t] + alpha_trans * priors[t]
            transitions[t] = num / np.maximum(num.sum(axis=1, keepdims=True), 1e-12)
        if abs(new_ll - prev_ll) < 1e-5:
            break
        prev_ll = new_ll

    return ChainModel(
        part_models=tuple(part_models),
        transitions=tuple(transitions),
        gaps_cm=tuple(float(g) for g in gaps_cm),
    )


def chain_log_marginal(
    part_obs: list[np.ndarray],
    chain1: ChainModel,
    chain2: ChainModel | None = None,
    *,
    mode: str = "pseudohaploid",
) -> np.ndarray:
    """Exact two-copy chain marginal log-likelihood log P(obs | copy1 ~ chain1, copy2 ~ chain2)."""
    if chain2 is None:
        chain2 = chain1
    emissions = [
        two_copy_emission_ll(obs, m1.mu(), m2.mu(), mode=mode)
        for obs, m1, m2 in zip(part_obs, chain1.part_models, chain2.part_models, strict=True)
    ]
    lm, _, _ = _chain_forward_backward(
        emissions,
        chain1.part_models[0].pi,
        list(chain1.transitions),
        chain2.part_models[0].pi,
        list(chain2.transitions),
        return_posteriors=False,
    )
    return lm


def chain_target_posterior(
    part_obs: list[np.ndarray],
    chain: ChainModel,
    target_states: tuple[int, ...] | list[int],
    *,
    mode: str = "pseudohaploid",
) -> np.ndarray:
    """Exact posterior probability that at least one chromosome copy follows `target_states`.

    Uses exact inclusion-exclusion over symmetric copies:
    P(E1 or E2 | x) = (2 * P(x, copy1 = target) - P(x, copy1 = target, copy2 = target)) / P(x).
    Individuals with zero observed markers across all parts receive NaN.
    """
    length = len(part_obs)
    if len(target_states) != length or len(chain.part_models) != length:
        raise ValueError("target_states length must match chain length")
    n = part_obs[0].shape[0]
    if mode == "pseudohaploid":
        any_obs = np.logical_or.reduce([(obs >= 0).any(axis=1) for obs in part_obs])
    else:
        any_obs = np.logical_or.reduce([((obs >= 0) & (obs <= 2)).any(axis=1) for obs in part_obs])

    # Prior probability of a single chromosome traversing `target_states`
    log_p_path = math.log(max(float(chain.part_models[0].pi[target_states[0]]), 1e-300))
    for t in range(length - 1):
        log_p_path += math.log(max(float(chain.transitions[t][target_states[t], target_states[t + 1]]), 1e-300))

    lm_all = chain_log_marginal(part_obs, chain, chain, mode=mode)

    # Fix copy 1 to the single deterministic path `target_states`; copy 2 runs full `chain`
    fixed_parts = tuple(
        TwoCopyModel(
            theta=m.theta[s:s + 1],
            pi=np.array([1.0], dtype=np.float64),
            error=m.error,
        )
        for m, s in zip(chain.part_models, target_states, strict=True)
    )
    fixed_chain = ChainModel(
        part_models=fixed_parts,
        transitions=tuple(np.ones((1, 1), dtype=np.float64) for _ in range(length - 1)),
        gaps_cm=chain.gaps_cm,
    )
    log_p_e1 = log_p_path + chain_log_marginal(part_obs, fixed_chain, chain, mode=mode)
    log_p_e12 = 2.0 * log_p_path + chain_log_marginal(part_obs, fixed_chain, fixed_chain, mode=mode)

    p_carry = np.clip(2.0 * np.exp(log_p_e1 - lm_all) - np.exp(log_p_e12 - lm_all), 0.0, 1.0)
    out = np.full(n, np.nan, dtype=np.float64)
    out[any_obs] = p_carry[any_obs]
    return out


def two_copy_carrier_posterior(
    obs: np.ndarray,
    model: TwoCopyModel,
    *,
    mode: str = "pseudohaploid",
) -> np.ndarray:
    """Posterior probability P(at least one copy in state k | obs) for k = 1..S-1, shape (N, S-1).

    Individuals with zero observed markers receive NaN.
    """
    gamma, _ = two_copy_posterior(obs, model, model, mode=mode)
    s = model.n_states
    if mode == "pseudohaploid":
        has_obs = (obs >= 0).any(axis=1)
    else:
        has_obs = ((obs >= 0) & (obs <= 2)).any(axis=1)
    out = np.full((obs.shape[0], s - 1), np.nan, dtype=np.float64)
    for k in range(1, s):
        pk = gamma[:, k, :].sum(axis=1) + gamma[:, :, k].sum(axis=1) - gamma[:, k, k]
        out[has_obs, k - 1] = np.clip(pk[has_obs], 0.0, 1.0)
    return out


def em_frequency_subset(
    draws: np.ndarray,
    base_model: TwoCopyModel,
    *,
    alpha_pi: float = 0.25,
    n_iter: int = 15,
) -> np.ndarray:
    """Estimate coverage-unbiased haplotype chromosome frequencies on any subset via frozen-theta EM.

    Holds `base_model.theta` (both background and fitted haplotype profiles) fixed and updates
    only the state frequency vector `pi` under a weak Dirichlet prior (`alpha_pi` toward `1e-4`
    per non-background state) so empty subsets stay near zero while observed subsets avoid
    quadratic missingness bias. Returns shape `(S - 1,)`.
    """
    s = base_model.n_states
    if len(draws) == 0 or not (draws >= 0).any():
        return np.zeros(s - 1, dtype=np.float64)
    prior_pi = np.full(s, 1e-4, dtype=np.float64)
    prior_pi[0] = 1.0 - 1e-4 * (s - 1)
    init_pi = np.full(s, 0.05 / max(s - 1, 1), dtype=np.float64)
    init_pi[0] = 0.95
    mod, _, _ = fit_two_copy_em(
        draws,
        theta_init=base_model.theta,
        pi_init=init_pi,
        p_bg_prior=base_model.theta[0],
        error=base_model.error,
        n_iter=n_iter,
        update_theta=False,
        update_bg=False,
        pi_prior=prior_pi,
        alpha_pi=alpha_pi,
    )
    return mod.pi[1:]


def leave_one_marker_out_predictions(
    draws: np.ndarray,
    model: TwoCopyModel,
) -> tuple[np.ndarray, np.ndarray]:
    """Predict each observed marker j from the remaining M-1 markers under the two-copy model.

    Returns (pred_prob (N, M), valid_mask (N, M)) where pred_prob[i, j] = P(draw_{i,j} = 1 | x_{i,-j}).
    """
    n, m = draws.shape
    mu = model.mu()  # (S, M)
    s = mu.shape[0]
    q = np.clip(0.5 * (mu[:, None, :] + mu[None, :, :]), _EPS, 1.0 - _EPS).reshape(s * s, m)
    log_prior = (
        np.log(np.clip(model.pi, 1e-12, 1.0))[:, None]
        + np.log(np.clip(model.pi, 1e-12, 1.0))[None, :]
    ).reshape(1, s * s)

    zeros = (draws == 0).astype(np.float64)
    ones = (draws == 1).astype(np.float64)
    valid = draws >= 0

    log_q = np.log(q)          # (S^2, M)
    log_1mq = np.log(1.0 - q)  # (S^2, M)
    # Full log-joint across all M markers: (N, S^2)
    full_ll = zeros @ log_1mq.T + ones @ log_q.T + log_prior

    pred = np.full((n, m), np.nan, dtype=np.float64)
    for j in range(m):
        vj = valid[:, j]
        if not vj.any():
            continue
        # Subtract marker j's contribution cleanly for leave-one-marker-out posterior
        ll_minus = full_ll[vj].copy()
        is1 = draws[vj, j] == 1
        ll_minus[is1] -= log_q[:, j][None, :]
        ll_minus[~is1] -= log_1mq[:, j][None, :]
        ll_minus -= ll_minus.max(axis=1, keepdims=True)
        w = np.exp(ll_minus)
        w /= w.sum(axis=1, keepdims=True)
        pred[vj, j] = w @ q[:, j]
    return pred, valid


def single_snp_llr_matrix(
    obs: np.ndarray,
    p_a: np.ndarray,
    p_b: np.ndarray,
    *,
    copy_mode: str = "het",
    obs_mode: str = "pseudohaploid",
    error: float = ERROR_RATE,
) -> np.ndarray:
    """Per-marker single-SNP LLR matrix (N, M) for (A, B) vs (B, B) or (A, A) vs (B, B).

    `copy_mode="het"` models 1 copy from A + 1 copy from B vs. 2 copies from B.
    `copy_mode="hom"` models 2 copies from A vs. 2 copies from B.
    """
    mu_a = error_adjusted(p_a, error)
    mu_b = error_adjusted(p_b, error)
    if obs_mode == "pseudohaploid":
        q1 = np.clip(0.5 * (mu_a + mu_b) if copy_mode == "het" else mu_a, _EPS, 1.0 - _EPS)
        q0 = np.clip(mu_b, _EPS, 1.0 - _EPS)
        l1 = np.log(q1 / q0)
        l0 = np.log((1.0 - q1) / (1.0 - q0))
        return np.where(obs == 1, l1[None, :], np.where(obs == 0, l0[None, :], 0.0))
    if obs_mode == "diploid":
        if copy_mode == "het":
            p1_0 = (1.0 - mu_a) * (1.0 - mu_b)
            p1_1 = mu_a * (1.0 - mu_b) + (1.0 - mu_a) * mu_b
            p1_2 = mu_a * mu_b
        else:
            p1_0 = (1.0 - mu_a) ** 2
            p1_1 = 2.0 * mu_a * (1.0 - mu_a)
            p1_2 = mu_a ** 2
        p0_0 = (1.0 - mu_b) ** 2
        p0_1 = 2.0 * mu_b * (1.0 - mu_b)
        p0_2 = mu_b ** 2
        l0 = np.log(np.clip(p1_0, _EPS, 1.0) / np.clip(p0_0, _EPS, 1.0))
        l1 = np.log(np.clip(p1_1, _EPS, 1.0) / np.clip(p0_1, _EPS, 1.0))
        l2 = np.log(np.clip(p1_2, _EPS, 1.0) / np.clip(p0_2, _EPS, 1.0))
        return np.where(
            obs == 0, l0[None, :],
            np.where(obs == 1, l1[None, :], np.where(obs == 2, l2[None, :], 0.0)),
        )
    raise ValueError(f"Unknown obs_mode {obs_mode!r}")


def masked_carrier_posterior(spec, rows, training=None):
    """Score catalog members using all markers or disjoint contiguous blocks.

    Rows index the supplied draw matrices. A boolean per selected row retains
    the first half for training and the second for testing, across the entire
    chain. Return posterior, fraction called within the block and total width.
    """
    if training is not None:
        training = np.asarray(training)
        if training.dtype != np.bool_ or training.shape != (len(rows),):
            raise ValueError("Expected one boolean split per selected row")
    chain = spec["kind"] == "binary"
    parts = spec["part_draws"] if chain else [spec["draws"]]
    blocks = [x[rows].copy() for x in parts]
    n = sum(x.shape[1] for x in blocks)
    if n < 2:
        raise ValueError("Cannot partition a single marker")
    if training is not None:
        offset = 0
        for x in blocks:
            first = np.arange(offset, offset+x.shape[1]) < n//2
            x[training[:, None] != first] = -1
            offset += x.shape[1]
    if chain:
        posterior = chain_target_posterior(blocks, spec["chain"], spec["target_states"], mode="pseudohaploid")
    else:
        posterior = two_copy_carrier_posterior(blocks[0], spec["model"])[:, spec["state_idx"]-1]
    called = sum((x >= 0).sum(axis=1) for x in blocks)
    if not np.array_equal(np.isfinite(posterior), called > 0):
        raise ValueError("Unobserved posterior")
    width = n if training is None else np.where(training, n//2, n-n//2)
    return posterior.astype(np.float32), (called/width).astype(np.float32), n
