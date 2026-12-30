"""Two-copy branch discovery, early-calibration 5-model prediction, cross-fold/rotation
alignment, site-weighted paired scoring, and 7-scenario synthetic simulator.

Implements the statistical methodology frozen for `audits/AUTOSOMAL_BRANCHES_DESIGN.md`:
- Visible-marker LD pre-screen + exact two-copy EM (`K = 1` vs. `K = 2` + background)
  and BIC nomination on `W_start` discovery data (zero hidden-allele access).
- Early-calibration (`W_start` calibration only) mapping to hidden targets across five
  competing models using identical markers and calibration data:
    * `M0`: ancestry (LOCO PCs) + geography + assay + coverage + reference frequencies
    * `M1`: shared core alone (`K = 1` two-copy model) + background
    * `M2`: regularized local pairwise visible-to-hidden associations without branches
    * `M3_recomb`: map-rate Haldane recombination decay of branches toward shared core
    * `M3_reassembly`: ancestry x core repeated-assembly interaction model
    * `M_branch`: fixed two-branch (`C+A`, `C+B`) two-copy mixture with window-updated pi(W)
- Exact cross-fold and cross-rotation marker alignment allowing label swaps, requiring
  >= 2 compatible rotations with common diagnostic markers.
- Site-equalized, visible-probability branch-weighted paired log-probability scoring,
  Kish effective counts (`sum(p) >= 8`, `N_eff >= 8`, `>= 2` sites), and site-cluster
  bootstrap.
- Realistic 7-scenario synthetic generator at observed map distances, frequencies,
  missingness, site clustering, and date spans.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import math
from typing import Any, Sequence

import numpy as np

from .branches import (
    MIN_BRANCH_EFF_FAMILIES,
    MIN_BRANCH_SITES,
    MIN_BRANCH_SUM_PROB,
)
from .logistic import fit_ridge_logistic_prior, predict_ridge_logistic, sigmoid
from .markers import marker_pair_counts, prescreen_visible_components
from .recognition import (
    TwoCopyModel,
    error_adjusted,
    fit_cohort_two_copy,
    fit_hidden_profiles_two_copy,
    fit_two_copy_em,
    two_copy_hidden_probs,
    two_copy_posterior,
)
from .sampling import deterministic_seed, kish_effective_count, site_equalized_gain
from .short_ld import ERROR_RATE

_EPS = 1e-6
GEN_YEARS = 29.0


# ---------------------------------------------------------------------------
# Visible-marker LD pre-screen and two-copy K=1 vs K=2 branch nomination
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class BranchNomination:
    """One nominated two-branch split discovered strictly on visible markers in W_start."""

    comp_local_indices: tuple[int, ...]   # indices into interval's visible marker array
    comp_cols: tuple[int, ...]            # global marker column IDs in component
    core_cols: tuple[int, ...]            # visible cols with h1 >= 0.8 and h2 >= 0.8
    ext_a_cols: tuple[int, ...]           # visible cols with h1 >= 0.8 and h2 <= 0.2
    ext_b_cols: tuple[int, ...]           # visible cols with h2 >= 0.8 and h1 <= 0.2
    model_k1: TwoCopyModel                # frozen K=1 (background + shared core) on comp_cols
    model_k2: TwoCopyModel                # frozen K=2 (background + C+A + C+B) on comp_cols
    bic_gain: float
    ll_k1: float
    ll_k2: float
    disc_mass_a: float
    disc_mass_b: float
    ext_a_cms: tuple[float, ...]
    ext_b_cms: tuple[float, ...]


def _fit_k2_two_inits(
    draws: np.ndarray,
    p0: np.ndarray,
    *,
    error: float = ERROR_RATE,
    n_iter: int = 35,
    alpha_hap: float = 0.2,
    alpha_bg: float = 5.0,
) -> tuple[TwoCopyModel, float, np.ndarray] | None:
    """Fit K=2 + background two-copy EM from two deterministic initializations (PCA + branch-seed)."""
    n, m = draws.shape
    minor_cnt = (draws == 1).sum(axis=1)
    # Prefer carriers with >= 2 minor calls so single-SNP noise doesn't dominate PCA; fall back to >= 1
    carriers = minor_cnt >= 2
    if int(carriers.sum()) < 8:
        carriers = minor_cnt >= 1
    if int(carriers.sum()) < 6:
        return None

    sub_c = draws[carriers]
    candidates: list[tuple[np.ndarray, np.ndarray]] = []

    def _group_profile(mask: np.ndarray) -> np.ndarray:
        s_obs = sub_c[mask]
        c1 = (s_obs == 1).sum(axis=0).astype(np.float64)
        cn = (s_obs >= 0).sum(axis=0).astype(np.float64)
        return np.clip((c1 + 0.5) / (cn + 1.0), 0.05, 0.98)

    # Init 1: PCA on minor carriers (matching recognition.py)
    x = np.where(sub_c == 1, 1.0, 0.0) - np.where(sub_c >= 0, p0[None, :], 0.0)
    x -= x.mean(axis=0, keepdims=True)
    _, evecs = np.linalg.eigh(x.T @ x)
    # Try top 2 eigenvectors (PC1 sometimes captures core depth, PC2 captures A-vs-B branch contrast!)
    for ev_col in (-1, -2) if m >= 4 else (-1,):
        proj = x @ evecs[:, ev_col]
        pivot = int(np.argmax(np.abs(proj)))
        if proj[pivot] < 0.0:
            proj = -proj
        med = float(np.median(proj))
        g_hi = proj >= med
        g_lo = ~g_hi
        if int(g_hi.sum()) >= 3 and int(g_lo.sum()) >= 3:
            ha, hb = _group_profile(g_hi), _group_profile(g_lo)
            if float(np.abs(ha - hb).mean()) >= 0.05:
                candidates.append((ha, hb))

    # Init 2: Mutually exclusive extension-pair seed among high-frequency carrier markers
    c_obs = (sub_c >= 0).astype(np.float64)
    c_y = (sub_c == 1).astype(np.float64)
    c_rate = (c_y.sum(axis=0) + 0.5) / (c_obs.sum(axis=0) + 1.0)
    ext_cands = np.flatnonzero((c_rate >= 0.08) & (c_rate <= 0.85))
    if len(ext_cands) >= 2:
        jointly_called, joint_minor, first_minor = marker_pair_counts(sub_c[:, ext_cands])
        # The upper triangle visits candidate pairs in the original lexicographic
        # order. The first minimum therefore wins ties even when counts repeat.
        i, j = np.triu_indices(len(ext_cands), k=1)
        n11 = joint_minor[i, j]
        n10 = first_minor[i, j] - n11
        n01 = first_minor[j, i] - n11
        valid = (jointly_called[i, j] >= 6) & (n10 >= 2) & (n01 >= 2)
        if valid.any():
            scores = (n11[valid] + 0.5) / np.sqrt(n10[valid] * n01[valid])
            best = np.flatnonzero(valid)[np.argmin(scores)]
            a, b = ext_cands[i[best]], ext_cands[j[best]]
            ga = (sub_c[:, a] == 1) & (sub_c[:, b] != 1)
            gb = (sub_c[:, b] == 1) & (sub_c[:, a] != 1)
            if int(ga.sum()) >= 2 and int(gb.sum()) >= 2:
                candidates.append((_group_profile(ga), _group_profile(gb)))

    best_res: tuple[TwoCopyModel, float, np.ndarray] | None = None
    pi2_init = np.array([0.90, 0.05, 0.05], dtype=np.float64)
    for ha, hb in candidates:
        theta2_init = np.vstack([p0, ha, hb])
        mod, ll, mass = fit_two_copy_em(
            draws, theta2_init, pi2_init, p0,
            error=error, n_iter=n_iter, update_theta=True, update_bg=True,
            alpha_bg=alpha_bg, alpha_hap=alpha_hap, pi_prior=pi2_init, alpha_pi=1.0,
        )
        if best_res is None or ll > best_res[1] + 1e-9:
            best_res = (mod, ll, mass)
    return best_res


def discover_two_branch_splits(
    vis_draws: np.ndarray,
    vis_cols: Sequence[int],
    vis_cms: Sequence[float],
    vis_p_ref: Sequence[float],
    *,
    z_pair_min: float = 2.5,
    min_bic_gain: float = 0.0,
    min_branch_chroms: float = 4.0,
    core_prob_min: float = 0.80,
    ext_high_min: float = 0.80,
    ext_low_max: float = 0.20,
    alpha_hap: float = 0.2,
    alpha_bg: float = 5.0,
    error: float = ERROR_RATE,
    skip_prescreen: bool = False,
    precomputed_comps: Sequence[tuple[int, ...]] | None = None,
) -> list[BranchNomination]:
    """Discover all qualifying two-branch splits (C+A vs C+B) strictly on visible markers.

    Follows AUTOSOMAL_BRANCHES_DESIGN.md:
    - Compare K=1 and K=2 rare/intermediate profiles + background via two-copy EM and BIC.
    - Require >= 2 visible core markers with h1 >= 0.8 and h2 >= 0.8.
    - Require >= 1 visible A-ext marker (h1 >= 0.8, h2 <= 0.2) and >= 1 visible B-ext
      marker (h2 >= 0.8, h1 <= 0.2).
    - Keep all component markers (including ambiguous ones) in the two-copy likelihood.
    """
    n, m = vis_draws.shape
    if m < 4 or n < 16:
        return []
    if precomputed_comps is not None:
        comps = list(precomputed_comps)
    elif skip_prescreen:
        comps = [tuple(range(m))]
    else:
        comps = prescreen_visible_components(vis_draws, z_pair_min=z_pair_min)
    if not comps:
        return []

    p_ref_arr = np.clip(np.asarray(vis_p_ref, dtype=np.float64), 1e-4, 0.45)
    noms: list[BranchNomination] = []

    for comp in comps:
        idx_arr = np.array(comp, dtype=np.int64)
        sub = vis_draws[:, idx_arr]
        p0 = p_ref_arr[idx_arr]
        mc = len(comp)

        # K = 1 fit (background + shared core)
        theta1_init = np.vstack([p0, np.full(mc, 0.90, dtype=np.float64)])
        pi1_init = np.array([0.92, 0.08], dtype=np.float64)
        mod1, ll1, _ = fit_two_copy_em(
            sub, theta1_init, pi1_init, p0,
            error=error, n_iter=30, update_theta=True, update_bg=True,
            alpha_bg=alpha_bg, alpha_hap=alpha_hap, pi_prior=pi1_init, alpha_pi=1.0,
        )

        # K = 2 fit (background + two proposed variants)
        res2 = _fit_k2_two_inits(sub, p0, error=error, n_iter=35, alpha_hap=alpha_hap, alpha_bg=alpha_bg)
        if res2 is None:
            continue
        mod2, ll2, mass2 = res2

        n_car = int((sub == 1).any(axis=1).sum())
        pen_per_param = max(2.0, 0.5 * math.log(max(n_car, 2)))
        bic_gain = 2.0 * (ll2 - ll1) - (mc + 1) * pen_per_param
        if bic_gain < min_bic_gain:
            continue
        if float(min(mass2[1], mass2[2])) < min_branch_chroms:
            continue

        h1 = mod2.theta[1]
        h2 = mod2.theta[2]
        core_loc = [j for j in range(mc) if h1[j] >= core_prob_min and h2[j] >= core_prob_min]
        ext1_loc = [j for j in range(mc) if h1[j] >= ext_high_min and h2[j] <= ext_low_max]
        ext2_loc = [j for j in range(mc) if h2[j] >= ext_high_min and h1[j] <= ext_low_max]
        if len(core_loc) < 2 or len(ext1_loc) < 1 or len(ext2_loc) < 1:
            continue

        comp_cols = tuple(int(vis_cols[i]) for i in comp)
        core_cols = tuple(comp_cols[j] for j in core_loc)
        ext1_cols = tuple(comp_cols[j] for j in ext1_loc)
        ext2_cols = tuple(comp_cols[j] for j in ext2_loc)

        # Canonicalize (A, B) deterministically so ext_a starts with the smaller marker col
        if ext2_cols[0] < ext1_cols[0]:
            order = [0, 2, 1]
            mod2 = TwoCopyModel(theta=mod2.theta[order], pi=mod2.pi[order], error=error)
            ext1_cols, ext2_cols = ext2_cols, ext1_cols
            ext1_loc, ext2_loc = ext2_loc, ext1_loc
            m_a, m_b = float(mass2[2]), float(mass2[1])
        else:
            m_a, m_b = float(mass2[1]), float(mass2[2])

        noms.append(BranchNomination(
            comp_local_indices=comp,
            comp_cols=comp_cols,
            core_cols=core_cols,
            ext_a_cols=ext1_cols,
            ext_b_cols=ext2_cols,
            model_k1=mod1,
            model_k2=mod2,
            bic_gain=float(bic_gain),
            ll_k1=float(ll1),
            ll_k2=float(ll2),
            disc_mass_a=m_a,
            disc_mass_b=m_b,
            ext_a_cms=tuple(float(vis_cms[comp[j]]) for j in ext1_loc),
            ext_b_cms=tuple(float(vis_cms[comp[j]]) for j in ext2_loc),
        ))
    return noms


# ---------------------------------------------------------------------------
# Early-calibration 5-model fitting & target-window evaluation
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class CalibratedFiveModels:
    """All 5 competing models fitted strictly on W_start calibration hidden targets."""

    # M0: background ridge logistic per hidden marker j
    m0_intercept: np.ndarray            # (M_hid,)
    m0_coef: np.ndarray                 # (M_hid, D_cov)
    # M1: shared core hidden-allele chromosome profile phi_core
    phi_core: np.ndarray                # (M_hid,)
    # M_branch: fixed branch hidden-allele chromosome profiles (phi_a, phi_b)
    phi_a: np.ndarray                   # (M_hid,)
    phi_b: np.ndarray                   # (M_hid,)
    # M2: pairwise ridge logistic on [Z, centered_vis] per hidden marker j
    m2_intercept: np.ndarray            # (M_hid,)
    m2_coef: np.ndarray                 # (M_hid, D_cov + M_comp)
    vis_means_cal: np.ndarray           # (M_comp,) for centering M2 visible features
    # M3_reassembly: ridge logistic on [Z, p_core, p_core * Z_anc] per hidden marker j
    m3r_intercept: np.ndarray           # (M_hid,)
    m3r_coef: np.ndarray                # (M_hid, D_cov + 1 + D_anc)
    n_anc_cols: int
    # Genetic distance (cM) from each hidden marker to nearest visible extension marker (for M3_recomb)
    hid_ext_dist_cm: np.ndarray         # (M_hid,)
    error: float = ERROR_RATE


def fit_early_calibration_models(
    nom: BranchNomination,
    vis_draws_cal: np.ndarray,
    hid_draws_cal: np.ndarray,
    cov_cal: np.ndarray,
    p_ref_hid: np.ndarray,
    hid_cms: np.ndarray,
    *,
    n_anc_cols: int = 10,
    lam_cov: float = 5.0,
    lam_vis: float = 5.0,
    alpha_core: float = 1.5,
    alpha_branch: float = 2.0,
    cross_chrom: bool = False,
    error: float = ERROR_RATE,
) -> CalibratedFiveModels:
    """Fit M0, M1, M2, M3_reassembly, and M_branch strictly on W_start calibration data."""
    n_cal, mh = hid_draws_cal.shape
    d_cov = cov_cal.shape[1]
    d_anc = min(n_anc_cols, d_cov)
    comp_idx = np.array(nom.comp_local_indices, dtype=np.int64)
    sub_vis_cal = vis_draws_cal[:, comp_idx]
    mc = sub_vis_cal.shape[1]

    # 1. Fit M0 (background ridge logistic per hidden marker)
    m0_int = np.zeros(mh, dtype=np.float64)
    m0_coef = np.zeros((mh, d_cov), dtype=np.float64)
    p_bg_cal = np.empty((n_cal, mh), dtype=np.float64)
    for j in range(mh):
        ok = hid_draws_cal[:, j] >= 0
        b0, bc = fit_ridge_logistic_prior(
            cov_cal[ok], hid_draws_cal[ok, j].astype(np.float64),
            float(p_ref_hid[j]), lam_coef=lam_cov,
        )
        m0_int[j] = b0
        m0_coef[j] = bc
        p_bg_cal[:, j] = predict_ridge_logistic(cov_cal, b0, bc, error=error)

    # 2. Update K=1 and K=2 prevalence on calibration visible markers (frozen theta!)
    mod1_cal = fit_cohort_two_copy(sub_vis_cal, nom.model_k1, update_bg=False, alpha_pi=1.0, n_iter=15)
    mod2_cal = fit_cohort_two_copy(sub_vis_cal, nom.model_k2, update_bg=False, alpha_pi=1.0, n_iter=15)
    gamma1_cal, _ = two_copy_posterior(sub_vis_cal, mod1_cal, mod1_cal, mode="pseudohaploid")
    gamma2_cal, _ = two_copy_posterior(sub_vis_cal, mod2_cal, mod2_cal, mode="pseudohaploid")

    # 3. Fit M1 (shared core hidden profile) & M_branch (A, B hidden profiles shrunk toward core)
    phi_core = fit_hidden_profiles_two_copy(
        hid_draws_cal, gamma1_cal, p_bg_cal, np.asarray(p_ref_hid, dtype=np.float64)[None, :],
        alpha_prior=alpha_core, error=error,
    )[0]
    phi_ab = fit_hidden_profiles_two_copy(
        hid_draws_cal, gamma2_cal, p_bg_cal, np.vstack([phi_core, phi_core]),
        alpha_prior=alpha_branch, error=error,
    )

    # 4. Fit M2 (pairwise ridge logistic on [cov, centered visible markers], no branch assignment)
    vis_means = np.zeros(mc, dtype=np.float64)
    X_vis_feat = np.zeros((n_cal, mc), dtype=np.float64)
    for k in range(mc):
        ok_k = sub_vis_cal[:, k] >= 0
        mu_k = float((sub_vis_cal[ok_k, k] == 1).mean()) if ok_k.any() else float(nom.model_k1.theta[0, k])
        vis_means[k] = mu_k
        X_vis_feat[ok_k, k] = sub_vis_cal[ok_k, k].astype(np.float64) - mu_k
    X_m2_cal = np.hstack([cov_cal, X_vis_feat])
    m2_int = np.zeros(mh, dtype=np.float64)
    m2_coef = np.zeros((mh, d_cov + mc), dtype=np.float64)
    for j in range(mh):
        ok = hid_draws_cal[:, j] >= 0
        b0, bc = fit_ridge_logistic_prior(
            X_m2_cal[ok], hid_draws_cal[ok, j].astype(np.float64),
            float(p_ref_hid[j]), lam_coef=lam_vis,
        )
        m2_int[j] = b0
        m2_coef[j] = bc

    # 5. Fit M3_reassembly (ancestry x core repeated assembly model)
    p_core_cal = np.clip(1.0 - gamma1_cal[:, 0, 0], 0.0, 1.0)
    X_m3r_cal = np.hstack([cov_cal, p_core_cal[:, None], p_core_cal[:, None] * cov_cal[:, :d_anc]])
    m3r_int = np.zeros(mh, dtype=np.float64)
    m3r_coef = np.zeros((mh, d_cov + 1 + d_anc), dtype=np.float64)
    for j in range(mh):
        ok = hid_draws_cal[:, j] >= 0
        b0, bc = fit_ridge_logistic_prior(
            X_m3r_cal[ok], hid_draws_cal[ok, j].astype(np.float64),
            float(p_ref_hid[j]), lam_coef=lam_cov,
        )
        m3r_int[j] = b0
        m3r_coef[j] = bc

    # Distance from each hidden marker to nearest visible extension marker (for M3_recomb)
    ext_cms = np.array(list(nom.ext_a_cms) + list(nom.ext_b_cms), dtype=np.float64)
    if cross_chrom or len(ext_cms) == 0:
        hid_dist = np.full(mh, 1e6, dtype=np.float64)  # unlinked chromosomes -> r = 0.5 per gen
    else:
        hid_dist = np.maximum(np.min(np.abs(hid_cms[:, None] - ext_cms[None, :]), axis=1), 0.02)

    return CalibratedFiveModels(
        m0_intercept=m0_int,
        m0_coef=m0_coef,
        phi_core=phi_core,
        phi_a=phi_ab[0],
        phi_b=phi_ab[1],
        m2_intercept=m2_int,
        m2_coef=m2_coef,
        vis_means_cal=vis_means,
        m3r_intercept=m3r_int,
        m3r_coef=m3r_coef,
        n_anc_cols=d_anc,
        hid_ext_dist_cm=hid_dist,
        error=error,
    )


def predict_window_five_models(
    nom: BranchNomination,
    cal: CalibratedFiveModels,
    vis_draws_nontest_w: np.ndarray,
    vis_draws_test_w: np.ndarray,
    cov_test_w: np.ndarray,
    elapsed_yr: float,
) -> dict[str, np.ndarray]:
    """Predict hidden-marker probabilities in window W for all competing models + branch posteriors.

    Updates chromosome prevalences `pi(W)` strictly from visible markers of `vis_draws_nontest_w`,
    keeping branch profiles `theta` and early-calibrated `(phi_a, phi_b)` strictly fixed.
    """
    comp_idx = np.array(nom.comp_local_indices, dtype=np.int64)
    sub_nt = vis_draws_nontest_w[:, comp_idx]
    sub_te = vis_draws_test_w[:, comp_idx]
    n_te = sub_te.shape[0]
    mh = len(cal.phi_core)

    # Update prevalences pi(W) from non-test visible markers ONLY
    mod1_w = fit_cohort_two_copy(sub_nt, nom.model_k1, update_bg=False, alpha_pi=1.0, n_iter=15) if len(sub_nt) > 0 else nom.model_k1
    mod2_w = fit_cohort_two_copy(sub_nt, nom.model_k2, update_bg=False, alpha_pi=1.0, n_iter=15) if len(sub_nt) > 0 else nom.model_k2

    gamma1_te, _ = two_copy_posterior(sub_te, mod1_w, mod1_w, mode="pseudohaploid")
    gamma2_te, _ = two_copy_posterior(sub_te, mod2_w, mod2_w, mode="pseudohaploid")

    # Visible-data branch carrier probabilities: P(>= 1 copy of state 1), P(>= 1 copy of state 2)
    p_a_vis = np.clip(gamma2_te[:, 1, :].sum(axis=1) + gamma2_te[:, :, 1].sum(axis=1) - gamma2_te[:, 1, 1], 0.0, 1.0)
    p_b_vis = np.clip(gamma2_te[:, 2, :].sum(axis=1) + gamma2_te[:, :, 2].sum(axis=1) - gamma2_te[:, 2, 2], 0.0, 1.0)
    p_core_vis = np.clip(1.0 - gamma1_te[:, 0, 0], 0.0, 1.0)
    # Compound-heterozygote opposite-copy probability P({1, 2})
    p_opp_copy = np.clip(gamma2_te[:, 1, 2] + gamma2_te[:, 2, 1], 0.0, 1.0)

    # M0: background (vectorized across all hidden markers)
    p_m0 = np.clip(sigmoid(cal.m0_intercept[None, :] + cov_test_w @ cal.m0_coef.T), cal.error, 1.0 - cal.error) if n_te > 0 else np.empty((0, mh), dtype=np.float64)

    # M1: shared core alone
    p_m1 = two_copy_hidden_probs(gamma1_te, p_m0, cal.phi_core[None, :], error=cal.error)

    # M_branch: fixed branches
    p_br = two_copy_hidden_probs(gamma2_te, p_m0, np.vstack([cal.phi_a, cal.phi_b]), error=cal.error)

    # M2: local pairwise without branches (vectorized)
    mc = sub_te.shape[1]
    X_vis_te = np.where(sub_te >= 0, sub_te.astype(np.float64) - cal.vis_means_cal[None, :], 0.0)
    X_m2_te = np.hstack([cov_test_w, X_vis_te])
    p_m2 = np.clip(sigmoid(cal.m2_intercept[None, :] + X_m2_te @ cal.m2_coef.T), cal.error, 1.0 - cal.error) if n_te > 0 else np.empty((0, mh), dtype=np.float64)

    # M3_recomb (flank recombination / partner-exchange alternative):
    # Under partner exchange on the same core, hidden alleles swap or decouple between branches
    # (phi_A <-> phi_B mixed toward core at the elapsed recombination rate), whereas intact persistence
    # retains fixed (phi_A, phi_B). Active only when elapsed_yr > 0.
    if elapsed_yr > 0.0:
        gens = float(elapsed_yr) / GEN_YEARS
        # Expected fraction of chromosomes experiencing recombination/exchange over `gens`
        recomb_frac = 1.0 - np.exp(-2.0 * gens * cal.hid_ext_dist_cm / 100.0)
        # Partner-exchange alternative: exchanged chromosomes carry the core-average/swapped hidden allele
        # while even tight-LD partner exchange tests >= 50% swap toward the opposite branch/core.
        swap_w = np.maximum(0.5, recomb_frac)
        phi_a_exch = (1.0 - swap_w) * cal.phi_core + swap_w * cal.phi_b
        phi_b_exch = (1.0 - swap_w) * cal.phi_core + swap_w * cal.phi_a
        p_m3_rec = two_copy_hidden_probs(gamma2_te, p_m0, np.vstack([phi_a_exch, phi_b_exch]), error=cal.error)
    else:
        p_m3_rec = None

    # M3_reassembly: ancestry x core interaction (vectorized)
    X_m3r_te = np.hstack([cov_test_w, p_core_vis[:, None], p_core_vis[:, None] * cov_test_w[:, : cal.n_anc_cols]])
    p_m3_rea = np.clip(sigmoid(cal.m3r_intercept[None, :] + X_m3r_te @ cal.m3r_coef.T), cal.error, 1.0 - cal.error) if n_te > 0 else np.empty((0, mh), dtype=np.float64)

    return {
        "M0": p_m0,
        "M1": p_m1,
        "M2": p_m2,
        "M3_recomb": p_m3_rec,
        "M3_reassembly": p_m3_rea,
        "M_branch": p_br,
        "p_a_vis": p_a_vis,
        "p_b_vis": p_b_vis,
        "p_core_vis": p_core_vis,
        "p_opp_copy": p_opp_copy,
        "pi_w_a": np.array([float(mod2_w.pi[1])]),
        "pi_w_b": np.array([float(mod2_w.pi[2])]),
    }


# ---------------------------------------------------------------------------
# Cross-fold and cross-rotation marker alignment
# ---------------------------------------------------------------------------

def align_nomination_pair(
    ref_nom: BranchNomination,
    other_nom: BranchNomination,
    *,
    require_common_ext: bool = True,
) -> tuple[bool, bool]:
    """Check compatibility of two nominations using visible marker identities, allowing label swap.

    Returns `(compatible, swap_other)`.
    - Requires >= 1 shared core marker.
    - Compares direct overlap `|A1 & A2| + |B1 & B2|` vs swapped `|A1 & B2| + |B1 & A2|`.
    - When `require_common_ext` is True, requires strictly winning orientation with >= 1
      common diagnostic extension marker and zero contradictory orientation on shared markers.
    """
    c_ref = set(ref_nom.core_cols)
    c_oth = set(other_nom.core_cols)
    if len(c_ref & c_oth) < 1:
        return False, False

    a_r, b_r = set(ref_nom.ext_a_cols), set(ref_nom.ext_b_cols)
    a_o, b_o = set(other_nom.ext_a_cols), set(other_nom.ext_b_cols)

    direct = len(a_r & a_o) + len(b_r & b_o)
    swapped = len(a_r & b_o) + len(b_r & a_o)

    if require_common_ext:
        if direct > swapped and direct >= 1 and swapped == 0:
            return True, False
        if swapped > direct and swapped >= 1 and direct == 0:
            return True, True
        return False, False
    else:
        if direct > swapped:
            return True, False
        if swapped > direct:
            return True, True
        return False, False


# ---------------------------------------------------------------------------
# Site-equalized, branch-weighted paired scoring & site-cluster bootstrap
# ---------------------------------------------------------------------------

ALT_MODEL_NAMES: tuple[str, ...] = ("M0", "M1", "M2", "M3_recomb", "M3_reassembly")


def per_family_log_probs(
    hid_draws: np.ndarray,
    preds: dict[str, np.ndarray],
) -> tuple[dict[str, np.ndarray], np.ndarray]:
    """Compute within-family mean log-probability per directly observed hidden allele.

    Missing hidden calls (`hid_draws < 0`) are strictly unscored.
    Returns `(fam_ll_by_model, n_obs_hid)` where each array has shape `(N_fam,)`.
    """
    obs = hid_draws >= 0
    n_obs = obs.sum(axis=1)
    y1 = hid_draws == 1
    y0 = hid_draws == 0
    out: dict[str, np.ndarray] = {}
    for name in (*ALT_MODEL_NAMES, "M_branch"):
        if preds.get(name) is None:
            continue
        p = np.clip(preds[name], _EPS, 1.0 - _EPS)
        ll = np.where(y1, np.log(p), np.where(y0, np.log(1.0 - p), 0.0))
        out[name] = np.where(n_obs > 0, ll.sum(axis=1) / np.maximum(n_obs, 1), np.nan)
    return out, n_obs


def score_window_branch_gains(
    site_ids: np.ndarray,
    fam_ll: dict[str, np.ndarray],
    n_obs_hid: np.ndarray,
    p_a_vis: np.ndarray,
    p_b_vis: np.ndarray,
    p_core_vis: np.ndarray,
    *,
    n_boot: int = 400,
    boot_seed_token: str = "boot",
) -> dict[str, Any]:
    """Compute adequacy counts, paired gains vs best alternative, and site-cluster bootstrap CIs."""
    valid = n_obs_hid > 0
    s_v = site_ids[valid]
    pa_v = p_a_vis[valid]
    pb_v = p_b_vis[valid]
    pc_v = p_core_vis[valid]

    sum_a, neff_a = kish_effective_count(pa_v)
    sum_b, neff_b = kish_effective_count(pb_v)

    def _sites_with_branch(p_arr: np.ndarray) -> int:
        if len(s_v) == 0:
            return 0
        _, inv = np.unique(s_v, return_inverse=True)
        site_sums = np.bincount(inv, weights=p_arr)
        return int((site_sums >= 0.5).sum())

    sites_a = _sites_with_branch(pa_v)
    sites_b = _sites_with_branch(pb_v)
    adequate = (
        sum_a >= MIN_BRANCH_SUM_PROB
        and neff_a >= MIN_BRANCH_EFF_FAMILIES
        and sites_a >= MIN_BRANCH_SITES
        and sum_b >= MIN_BRANCH_SUM_PROB
        and neff_b >= MIN_BRANCH_EFF_FAMILIES
        and sites_b >= MIN_BRANCH_SITES
    )

    # Core gain over ancestry background (weighted by visible core probability)
    d_core = fam_ll["M1"][valid] - fam_ll["M0"][valid]
    core_gain = site_equalized_gain(s_v, pc_v, d_core)

    # Branch gains vs every active alternative and vs best alternative
    active_alts = tuple(a for a in ALT_MODEL_NAMES if a in fam_ll)
    gains_a: dict[str, float] = {}
    gains_b: dict[str, float] = {}
    for alt in active_alts:
        diff = fam_ll["M_branch"][valid] - fam_ll[alt][valid]
        gains_a[alt] = site_equalized_gain(s_v, pa_v, diff)
        gains_b[alt] = site_equalized_gain(s_v, pb_v, diff)

    best_alt_a = min(active_alts, key=lambda a: gains_a[a] if math.isfinite(gains_a[a]) else -math.inf)
    best_alt_b = min(active_alts, key=lambda a: gains_b[a] if math.isfinite(gains_b[a]) else -math.inf)
    gain_a_best = gains_a[best_alt_a]
    gain_b_best = gains_b[best_alt_b]
    weaker_gain = min(gain_a_best, gain_b_best) if (math.isfinite(gain_a_best) and math.isfinite(gain_b_best)) else float("-inf")

    # Site-cluster bootstrap (resampling sites with families intact) for lower 95% bounds
    ci_lo_a, ci_lo_b = float("nan"), float("nan")
    if n_boot > 0 and len(s_v) > 0:
        uniq_s, inv = np.unique(s_v, return_inverse=True)
        ns = len(uniq_s)
        if ns >= 2:
            counts = np.bincount(inv, minlength=ns).astype(np.float64)
            # Precompute site-averaged numerator & denominator per site for every active alternative!
            den_a_s = np.bincount(inv, weights=pa_v, minlength=ns) / counts
            den_b_s = np.bincount(inv, weights=pb_v, minlength=ns) / counts
            num_a_s = np.vstack([
                np.bincount(inv, weights=pa_v * (fam_ll["M_branch"][valid] - fam_ll[alt][valid]), minlength=ns) / counts
                for alt in active_alts
            ])
            num_b_s = np.vstack([
                np.bincount(inv, weights=pb_v * (fam_ll["M_branch"][valid] - fam_ll[alt][valid]), minlength=ns) / counts
                for alt in active_alts
            ])
            rng = np.random.default_rng(deterministic_seed(boot_seed_token))
            idx_boot = rng.integers(0, ns, size=(n_boot, ns))
            # Vectorized bootstrap across all B resamples!
            # Using bincount/take: sum over resampled site indices
            da_b = den_a_s[idx_boot].sum(axis=1)  # (B,)
            db_b = den_b_s[idx_boot].sum(axis=1)  # (B,)
            # (5, B)
            ga_all = np.where(
                da_b[None, :] > 1e-12,
                num_a_s[:, idx_boot].sum(axis=2) / np.maximum(da_b[None, :], 1e-12),
                np.nan,
            )
            gb_all = np.where(
                db_b[None, :] > 1e-12,
                num_b_s[:, idx_boot].sum(axis=2) / np.maximum(db_b[None, :], 1e-12),
                np.nan,
            )
            ga_min = np.nanmin(ga_all, axis=0)
            gb_min = np.nanmin(gb_all, axis=0)
            valid_a = ga_min[np.isfinite(ga_min)]
            valid_b = gb_min[np.isfinite(gb_min)]
            if len(valid_a) >= 20:
                ci_lo_a = float(np.quantile(valid_a, 0.025))
            if len(valid_b) >= 20:
                ci_lo_b = float(np.quantile(valid_b, 0.025))

    return {
        "n_valid_families": int(valid.sum()),
        "sum_p_a": round(sum_a, 3),
        "neff_a": round(neff_a, 3),
        "sites_a": sites_a,
        "sum_p_b": round(sum_b, 3),
        "neff_b": round(neff_b, 3),
        "sites_b": sites_b,
        "adequate": bool(adequate),
        "core_gain": round(core_gain, 6) if math.isfinite(core_gain) else None,
        "gain_a_best": round(gain_a_best, 6) if math.isfinite(gain_a_best) else None,
        "gain_b_best": round(gain_b_best, 6) if math.isfinite(gain_b_best) else None,
        "weaker_gain": round(weaker_gain, 6) if math.isfinite(weaker_gain) else None,
        "best_alt_a": best_alt_a,
        "best_alt_b": best_alt_b,
        "gains_a_by_alt": {k: (round(v, 6) if math.isfinite(v) else None) for k, v in gains_a.items()},
        "gains_b_by_alt": {k: (round(v, 6) if math.isfinite(v) else None) for k, v in gains_b.items()},
        "ci_lo_95_a": round(ci_lo_a, 6) if math.isfinite(ci_lo_a) else None,
        "ci_lo_95_b": round(ci_lo_b, 6) if math.isfinite(ci_lo_b) else None,
    }


# ---------------------------------------------------------------------------
# End-to-end 5-fold, 3-rotation interval evaluator (shared by real & synthetic runs)
# ---------------------------------------------------------------------------

def evaluate_interval_comparison(
    draws_all: np.ndarray,                 # (N_all, M) int8 polarized {-1, 0, 1}
    cols: Sequence[int],
    cms: Sequence[float],
    p_ref_minor: Sequence[float],
    blocks: tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]],
    cov_all: np.ndarray,                   # (N_all, D_cov) float64
    site_ids_all: np.ndarray,              # (N_all,) int64
    fold_disc_start: Sequence[np.ndarray], # length 5: discovery indices in W_start
    fold_cal_start: Sequence[np.ndarray],  # length 5: calibration indices in W_start
    fold_nt_by_win: Sequence[dict[str, np.ndarray]],   # length 5: non-test catalog indices per req win ("start", "iv_0", ..., "end")
    fold_test_by_win: Sequence[dict[str, np.ndarray]], # length 5: test family indices per req win
    win_elapsed_yr: dict[str, float],      # elapsed yr from W_start midpoint for each req win
    *,
    z_pair_min: float = 2.5,
    min_bic_gain: float = 0.0,
    min_branch_chroms: float = 4.0,
    min_aligned_folds: int = 4,
    n_boot: int = 400,
    cross_chrom: bool = False,
    seed_prefix: str = "eval",
    skip_prescreen: bool = False,
    run_late_exchange_diag: bool = True,
    return_end_payload: bool = False,
) -> dict[str, Any]:
    """Run the full 5-fold, 3-rotation blind discovery + transfer scoring for one interval/comparison.

    Strictly hides `blocks[rot]` from discovery, branch assignment, and visible predictors.
    Aligns variants across folds and rotations by visible marker identity, requires >= 2
    compatible rotations with common diagnostic markers, and pools out-of-fold predictions
    counting each observed target once per family and candidate.
    """
    m = len(cols)
    n_folds = len(fold_disc_start)
    req_wins = list(win_elapsed_yr.keys())

    # Step 1: Discover and align across folds independently for each of the 3 rotations
    rot_fold_noms: dict[int, dict[int, BranchNomination]] = {}
    rot_canonical_nom: dict[int, BranchNomination] = {}
    rot_fold_swaps: dict[int, dict[int, bool]] = {}
    incompat_folds_total = 0

    for rot in range(3):
        # Exact early exit: need >= 2 nominated rotations out of 3
        if (3 - rot) + len(rot_canonical_nom) < 2:
            break
        hid_idx = blocks[rot]
        vis_idx = tuple(i for i in range(m) if i not in hid_idx)
        if len(vis_idx) < 4 or len(hid_idx) < 1:
            continue
        vis_cols = [int(cols[i]) for i in vis_idx]
        vis_cms = [float(cms[i]) for i in vis_idx]
        vis_pref = [float(p_ref_minor[i]) for i in vis_idx]

        fold_best: dict[int, BranchNomination] = {}
        max_misses = n_folds - min_aligned_folds
        misses = 0
        for f in range(n_folds):
            d_rows = fold_disc_start[f]
            if len(d_rows) < 16:
                misses += 1
                if misses > max_misses:
                    break
                continue
            vis_d = draws_all[np.ix_(d_rows, vis_idx)]
            noms = discover_two_branch_splits(
                vis_d, vis_cols, vis_cms, vis_pref,
                z_pair_min=z_pair_min,
                min_bic_gain=min_bic_gain,
                min_branch_chroms=min_branch_chroms,
                skip_prescreen=skip_prescreen,
            )
            if noms:
                # Pick highest BIC-gain qualifying split in this interval-rotation-fold
                fold_best[f] = max(noms, key=lambda x: (x.bic_gain, len(x.comp_cols)))
            else:
                misses += 1
                if misses > max_misses:
                    break

        if len(fold_best) < min_aligned_folds:
            continue

        # Align folds against canonical reference fold (lowest fold index present)
        ref_f = min(fold_best)
        ref_n = fold_best[ref_f]
        aligned: dict[int, BranchNomination] = {ref_f: ref_n}
        swaps: dict[int, bool] = {ref_f: False}
        for f, nm in fold_best.items():
            if f == ref_f:
                continue
            ok, sw = align_nomination_pair(ref_n, nm, require_common_ext=True)
            if ok:
                aligned[f] = nm
                swaps[f] = sw
            else:
                incompat_folds_total += 1
        if len(aligned) >= min_aligned_folds:
            rot_fold_noms[rot] = aligned
            rot_canonical_nom[rot] = ref_n
            rot_fold_swaps[rot] = swaps

    if len(rot_canonical_nom) < 2:
        return {
            "status": "no_nominated_split",
            "n_rotations_nominated": len(rot_canonical_nom),
            "incompat_folds": incompat_folds_total,
            "weaker_gain_last": float("-inf"),
        }

    # Step 2: Align across the 3 rotations requiring >= 2 compatible rotations with common diagnostic markers
    rots = sorted(rot_canonical_nom)
    best_group: list[tuple[int, bool]] = []
    for r_anchor in rots:
        grp = [(r_anchor, False)]
        for r_other in rots:
            if r_other == r_anchor:
                continue
            ok, sw = align_nomination_pair(rot_canonical_nom[r_anchor], rot_canonical_nom[r_other], require_common_ext=True)
            if ok:
                grp.append((r_other, sw))
        if len(grp) > len(best_group):
            best_group = grp

    if len(best_group) < 2:
        return {
            "status": "unalignable_rotations",
            "n_rotations_nominated": len(rot_canonical_nom),
            "incompat_folds": incompat_folds_total,
            "weaker_gain_last": float("-inf"),
        }

    # Step 3: Score out-of-fold across aligned rotations, counting each observed hidden marker ONCE per family!
    # Because rotations hide DISJOINT marker blocks `blocks[rot]`, pooling across aligned rotations
    # naturally scores each hidden marker column at most once per test family!
    win_scores: dict[str, Any] = {}
    p_ref_arr = np.asarray(p_ref_minor, dtype=np.float64)
    cms_arr = np.asarray(cms, dtype=np.float64)

    # Pre-fit early calibration models per (rot, fold) once across all required windows!
    cal_models: dict[tuple[int, int], CalibratedFiveModels] = {}
    for rot, _ in best_group:
        hid_idx = blocks[rot]
        vis_idx = tuple(i for i in range(m) if i not in hid_idx)
        for f, nm in rot_fold_noms[rot].items():
            c_rows = fold_cal_start[f]
            cal_models[(rot, f)] = fit_early_calibration_models(
                nm,
                draws_all[np.ix_(c_rows, vis_idx)],
                draws_all[np.ix_(c_rows, hid_idx)],
                cov_all[c_rows],
                p_ref_arr[list(hid_idx)],
                cms_arr[list(hid_idx)],
                cross_chrom=cross_chrom,
            )

    end_payload: dict[str, Any] | None = None
    incompat_audit_end: dict[str, Any] | None = None

    for wname in req_wins:
        elapsed = win_elapsed_yr[wname]
        # Collect per-family accumulated log-probs & allele counts across disjoint hidden blocks
        fam_rows_list = [fold_test_by_win[f][wname] for f in range(n_folds) if len(fold_test_by_win[f][wname]) > 0]
        if not fam_rows_list:
            win_scores[wname] = {"adequate": False, "weaker_gain": None, "n_valid_families": 0}
            continue
        all_test_rows = np.concatenate(fam_rows_list)
        n_te_tot = len(all_test_rows)
        row_pos = {int(r): i for i, r in enumerate(all_test_rows.tolist())}

        active_models_w = tuple(
            nm_m for nm_m in (*ALT_MODEL_NAMES, "M_branch") if not (nm_m == "M3_recomb" and elapsed <= 0.0)
        )
        ll_sum = {nm_m: np.zeros(n_te_tot, dtype=np.float64) for nm_m in active_models_w}
        obs_tot = np.zeros(n_te_tot, dtype=np.int64)
        pa_acc = np.zeros(n_te_tot, dtype=np.float64)
        pb_acc = np.zeros(n_te_tot, dtype=np.float64)
        pc_acc = np.zeros(n_te_tot, dtype=np.float64)
        popp_acc = np.zeros(n_te_tot, dtype=np.float64)
        rot_cnt = np.zeros(n_te_tot, dtype=np.int64)

        # Optional dense pooled hidden-block arrays for end-window 999-null calibration & robustness
        collect_ep = bool(return_end_payload and wname == "end")
        if collect_ep:
            rot_offsets: dict[int, tuple[int, int]] = {}
            off_cur = 0
            for rot_c, _ in best_group:
                blen = len(blocks[rot_c])
                rot_offsets[rot_c] = (off_cur, off_cur + blen)
                off_cur += blen
            ep_hid = np.full((n_te_tot, off_cur), -1, dtype=np.int8)
            ep_preds = {nm_m: np.full((n_te_tot, off_cur), 0.5, dtype=np.float32) for nm_m in active_models_w}

        for rot, rot_swap in best_group:
            hid_idx = blocks[rot]
            vis_idx = tuple(i for i in range(m) if i not in hid_idx)
            for f, nm in rot_fold_noms[rot].items():
                t_rows = fold_test_by_win[f][wname]
                if len(t_rows) == 0:
                    continue
                nt_rows = fold_nt_by_win[f][wname]
                preds = predict_window_five_models(
                    nm,
                    cal_models[(rot, f)],
                    draws_all[np.ix_(nt_rows, vis_idx)] if len(nt_rows) > 0 else np.empty((0, len(vis_idx)), dtype=np.int8),
                    draws_all[np.ix_(t_rows, vis_idx)],
                    cov_all[t_rows],
                    elapsed_yr=elapsed,
                )
                hid_t = draws_all[np.ix_(t_rows, hid_idx)]
                f_ll, f_nobs = per_family_log_probs(hid_t, preds)
                # Total swap = XOR(fold_swap, rot_swap)
                sw = bool(rot_fold_swaps[rot][f]) ^ bool(rot_swap)
                pa_f = preds["p_b_vis"] if sw else preds["p_a_vis"]
                pb_f = preds["p_a_vis"] if sw else preds["p_b_vis"]
                pc_f = preds["p_core_vis"]
                popp_f = preds["p_opp_copy"]

                g_idxs = np.array([row_pos[int(r_id)] for r_id in t_rows.tolist()], dtype=np.int64)
                pa_acc[g_idxs] += pa_f
                pb_acc[g_idxs] += pb_f
                pc_acc[g_idxs] += pc_f
                popp_acc[g_idxs] += popp_f
                rot_cnt[g_idxs] += 1
                pos_m = f_nobs > 0
                if pos_m.any():
                    gp = g_idxs[pos_m]
                    obs_tot[gp] += f_nobs[pos_m]
                    for nm_m in ll_sum:
                        ll_sum[nm_m][gp] += f_ll[nm_m][pos_m] * f_nobs[pos_m]
                if collect_ep:
                    c0, c1 = rot_offsets[rot]
                    ep_hid[g_idxs, c0:c1] = hid_t
                    for nm_m in active_models_w:
                        ep_preds[nm_m][g_idxs, c0:c1] = preds[nm_m].astype(np.float32)

        fam_ll_pooled = {
            nm_m: np.where(obs_tot > 0, ll_sum[nm_m] / np.maximum(obs_tot, 1), np.nan)
            for nm_m in ll_sum
        }
        pa_mean = np.where(rot_cnt > 0, pa_acc / np.maximum(rot_cnt, 1), 0.0)
        pb_mean = np.where(rot_cnt > 0, pb_acc / np.maximum(rot_cnt, 1), 0.0)
        pc_mean = np.where(rot_cnt > 0, pc_acc / np.maximum(rot_cnt, 1), 0.0)
        popp_mean = np.where(rot_cnt > 0, popp_acc / np.maximum(rot_cnt, 1), 0.0)

        win_scores[wname] = score_window_branch_gains(
            site_ids_all[all_test_rows],
            fam_ll_pooled,
            obs_tot,
            pa_mean,
            pb_mean,
            pc_mean,
            n_boot=n_boot if wname == "end" else 0,
            boot_seed_token=f"{seed_prefix}|{wname}",
        )
        if wname == "end":
            anchor_r = best_group[0][0]
            anchor_n = rot_canonical_nom[anchor_r]
            col_to_m = {int(c): idx for idx, c in enumerate(cols)}
            ea_loc = [col_to_m[c] for c in anchor_n.ext_a_cols if c in col_to_m]
            eb_loc = [col_to_m[c] for c in anchor_n.ext_b_cols if c in col_to_m]
            incompat_audit_end = audit_incompatible_combinations(
                draws_all[all_test_rows], ea_loc, eb_loc, popp_mean, pa_mean, pb_mean,
            )
            if collect_ep:
                end_payload = {
                    "end_rows": all_test_rows,
                    "site_ids": site_ids_all[all_test_rows],
                    "hid_draws": ep_hid,
                    "preds": ep_preds,
                    "p_a_vis": pa_mean,
                    "p_b_vis": pb_mean,
                    "p_core_vis": pc_mean,
                    "fam_ll": fam_ll_pooled,
                    "n_obs_hid": obs_tot,
                }

    all_adequate = all(bool(win_scores[w].get("adequate", False)) for w in req_wins)
    end_s = win_scores["end"]
    weaker_last = float(end_s["weaker_gain"]) if (all_adequate and end_s.get("weaker_gain") is not None) else float("-inf")
    all_windows_positive = all_adequate and all(
        (win_scores[w].get("core_gain") or -1.0) > 0.0
        and (win_scores[w].get("weaker_gain") or -1.0) > 0.0
        for w in req_wins
    )
    boot_positive = (
        all_adequate
        and (end_s.get("ci_lo_95_a") or -1.0) > 0.0
        and (end_s.get("ci_lo_95_b") or -1.0) > 0.0
    )

    # Mechanism diagnostic on W_end: matched-N late-window partner-exchange refit
    # Compares frozen W_start (phi_a, phi_b) against a matched-sample-size refit on W_end non-test
    # catalog data, diagnosing whether W_end favors *different* hidden partners over fixed branches.
    late_exchange_diag: dict[str, Any] | None = None
    if all_adequate and run_late_exchange_diag:
        end_rows_list = [fold_test_by_win[f]["end"] for f in range(n_folds) if len(fold_test_by_win[f]["end"]) > 0]
        if end_rows_list:
            all_end_rows = np.concatenate(end_rows_list)
            n_end_tot = len(all_end_rows)
            end_pos = {int(r): i for i, r in enumerate(all_end_rows.tolist())}
            ll_fixed_sum = np.zeros(n_end_tot, dtype=np.float64)
            ll_late_sum = np.zeros(n_end_tot, dtype=np.float64)
            obs_end_tot = np.zeros(n_end_tot, dtype=np.int64)
            pa_e_acc = np.zeros(n_end_tot, dtype=np.float64)
            pb_e_acc = np.zeros(n_end_tot, dtype=np.float64)
            rc_e = np.zeros(n_end_tot, dtype=np.int64)
            rng_diag = np.random.default_rng(deterministic_seed(f"{seed_prefix}|late_exch"))
            for rot, rot_swap in best_group:
                hid_idx = blocks[rot]
                vis_idx = tuple(i for i in range(m) if i not in hid_idx)
                for f, nm in rot_fold_noms[rot].items():
                    t_rows = fold_test_by_win[f]["end"]
                    nt_end = fold_nt_by_win[f]["end"]
                    n_match = min(len(nt_end), len(fold_cal_start[f]))
                    if len(t_rows) == 0 or n_match < 16:
                        continue
                    sub_late_cal = np.sort(rng_diag.choice(nt_end, size=n_match, replace=False)) if len(nt_end) > n_match else nt_end
                    cal_late = fit_early_calibration_models(
                        nm,
                        draws_all[np.ix_(sub_late_cal, vis_idx)],
                        draws_all[np.ix_(sub_late_cal, hid_idx)],
                        cov_all[sub_late_cal],
                        p_ref_arr[list(hid_idx)],
                        cms_arr[list(hid_idx)],
                        cross_chrom=cross_chrom,
                    )
                    pr_fix = predict_window_five_models(
                        nm, cal_models[(rot, f)], draws_all[np.ix_(nt_end, vis_idx)],
                        draws_all[np.ix_(t_rows, vis_idx)], cov_all[t_rows], elapsed_yr=win_elapsed_yr["end"],
                    )
                    pr_lat = predict_window_five_models(
                        nm, cal_late, draws_all[np.ix_(nt_end, vis_idx)],
                        draws_all[np.ix_(t_rows, vis_idx)], cov_all[t_rows], elapsed_yr=0.0,
                    )
                    hid_t = draws_all[np.ix_(t_rows, hid_idx)]
                    f_fix, n_o = per_family_log_probs(hid_t, pr_fix)
                    f_lat, _ = per_family_log_probs(hid_t, pr_lat)
                    sw = bool(rot_fold_swaps[rot][f]) ^ bool(rot_swap)
                    pa_f = pr_fix["p_b_vis"] if sw else pr_fix["p_a_vis"]
                    pb_f = pr_fix["p_a_vis"] if sw else pr_fix["p_b_vis"]
                    for loc_i, r_id in enumerate(t_rows.tolist()):
                        g_i = end_pos[r_id]
                        pa_e_acc[g_i] += pa_f[loc_i]
                        pb_e_acc[g_i] += pb_f[loc_i]
                        rc_e[g_i] += 1
                        no = int(n_o[loc_i])
                        if no > 0:
                            obs_end_tot[g_i] += no
                            ll_fixed_sum[g_i] += f_fix["M_branch"][loc_i] * no
                            ll_late_sum[g_i] += f_lat["M_branch"][loc_i] * no
            if (obs_end_tot > 0).any():
                valid_e = obs_end_tot > 0
                d_fix_vs_lat = np.where(valid_e, (ll_fixed_sum - ll_late_sum) / np.maximum(obs_end_tot, 1), np.nan)
                pa_em = np.where(rc_e > 0, pa_e_acc / np.maximum(rc_e, 1), 0.0)
                pb_em = np.where(rc_e > 0, pb_e_acc / np.maximum(rc_e, 1), 0.0)
                ga_fl = site_equalized_gain(site_ids_all[all_end_rows][valid_e], pa_em[valid_e], d_fix_vs_lat[valid_e])
                gb_fl = site_equalized_gain(site_ids_all[all_end_rows][valid_e], pb_em[valid_e], d_fix_vs_lat[valid_e])
                late_exchange_diag = {
                    "fixed_minus_late_refit_a": round(ga_fl, 6) if math.isfinite(ga_fl) else None,
                    "fixed_minus_late_refit_b": round(gb_fl, 6) if math.isfinite(gb_fl) else None,
                    "partner_change_favored": bool((math.isfinite(ga_fl) and ga_fl < -0.005) or (math.isfinite(gb_fl) and gb_fl < -0.005)),
                }

    anchor_rot = best_group[0][0]
    anchor_nom = rot_canonical_nom[anchor_rot]
    out_dict: dict[str, Any] = {
        "status": "scored" if all_adequate else "underpowered_branches",
        "n_rotations_aligned": len(best_group),
        "aligned_rotations": [r for r, _ in best_group],
        "incompat_folds": incompat_folds_total,
        "core_cols": list(anchor_nom.core_cols),
        "ext_a_cols": list(anchor_nom.ext_a_cols),
        "ext_b_cols": list(anchor_nom.ext_b_cols),
        "n_comp_cols": len(anchor_nom.comp_cols),
        "bic_gain_anchor": round(anchor_nom.bic_gain, 3),
        "all_adequate": all_adequate,
        "all_windows_positive": all_windows_positive,
        "boot_positive": boot_positive,
        "weaker_gain_last": weaker_last if math.isfinite(weaker_last) else float("-inf"),
        "windows": win_scores,
        "late_exchange_diag": late_exchange_diag,
        "incompat_audit_end": incompat_audit_end,
    }
    if return_end_payload:
        out_dict["end_payload"] = end_payload
    return out_dict


# ---------------------------------------------------------------------------
# Realistic 7-scenario synthetic history generator (for calibration & power)
# ---------------------------------------------------------------------------

SYNTHETIC_SCENARIOS: tuple[str, ...] = (
    "POS_PERSISTENT",
    "NULL_STABLE_CORE",
    "NULL_RECOMB_EXCHANGE",
    "NULL_INDEP_ASSEMBLY",
    "NULL_ANCESTRY_SHIFT",
    "NULL_SITE_ASSAY_TURNOVER",
    "NULL_OPPOSITE_COPY",
)


def simulate_synthetic_interval(
    scenario: str,
    seed: int,
    *,
    n_test_by_win: dict[str, int] | None = None,
    n_disc_start: int = 310,
    n_cal_start: int = 162,
    n_nt_by_win: dict[str, int] | None = None,
    n_sites_by_win: dict[str, int] | None = None,
    m_markers: int = 15,
    span_cm: float = 0.85,
    pi_a: float = 0.10,
    pi_b: float = 0.10,
    bg_maf: float = 0.02,
    call_rate_by_win: dict[str, float] | None = None,
    elapsed_by_win: dict[str, float] | None = None,
    error: float = ERROR_RATE,
) -> dict[str, Any]:
    """Generate one realistic synthetic 0.9 cM interval matching empirical window geometry.

    Default window sizes match the primary WestEurasia fit_only D=1000 comparison
    `[-500, 0) -> [0, 1000) -> [1000, 1500)` (`86 / 535 / 162` test families, `310` disc, `162` cal).
    Markers are placed in map order across 3 contiguous blocks so every rotation hides both
    core-diagnostic and branch-diagnostic markers in `POS_PERSISTENT`!
    """
    if scenario not in SYNTHETIC_SCENARIOS:
        raise ValueError(f"Unknown synthetic scenario {scenario!r}")
    rng = np.random.default_rng(seed)

    if n_test_by_win is None:
        n_test_by_win = {"start": 86, "iv_0": 535, "end": 162}
    if n_nt_by_win is None:
        n_nt_by_win = {"start": n_disc_start + n_cal_start, "iv_0": 1500, "end": 700}
    if n_sites_by_win is None:
        n_sites_by_win = {"start": 33, "iv_0": 94, "end": 35}
    if call_rate_by_win is None:
        call_rate_by_win = {"start": 0.50, "iv_0": 0.48, "end": 0.42}
    if elapsed_by_win is None:
        elapsed_by_win = {"start": 0.0, "iv_0": 750.0, "end": 1500.0}

    req_wins = list(n_test_by_win.keys())
    cms = np.linspace(0.0, span_cm, m_markers)
    cols = list(range(1000, 1000 + m_markers))
    # Partition into 3 contiguous blocks
    q, rem = divmod(m_markers, 3)
    bs = [q + (1 if b < rem else 0) for b in range(3)]
    blocks = (
        tuple(range(0, bs[0])),
        tuple(range(bs[0], bs[0] + bs[1])),
        tuple(range(bs[0] + bs[1], m_markers)),
    )

    # Assign marker roles cyclically across each block (leaving ~1 background noise marker per block):
    # ensures every rotation retains core, extA, and extB markers proportional to interval density.
    core_m, exta_m, extb_m = [], [], []
    for b in blocks:
        n_sig = max(0, len(b) - 1) if len(b) >= 4 else len(b)
        for pos in range(n_sig):
            role = pos % 3
            if role == 0:
                core_m.append(b[pos])
            elif role == 1:
                exta_m.append(b[pos])
            else:
                extb_m.append(b[pos])

    p_bg = np.full(m_markers, bg_maf, dtype=np.float64)
    # Build haplotype profiles per window
    def _window_profiles(wname: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return (theta_haps (S, M), pi (S,), anc_shift_vec (M,))."""
        h0 = p_bg.copy()
        h1 = p_bg.copy()
        h2 = p_bg.copy()
        anc_delta = np.zeros(m_markers, dtype=np.float64)

        if scenario == "POS_PERSISTENT":
            h1[core_m] = 0.96
            h2[core_m] = 0.96
            h1[exta_m] = 0.95
            h2[exta_m] = 0.02
            h2[extb_m] = 0.95
            h1[extb_m] = 0.02
            return np.vstack([h0, h1, h2]), np.array([1.0 - pi_a - pi_b, pi_a, pi_b]), anc_delta

        if scenario == "NULL_STABLE_CORE":
            # Core persists across all windows with NO true branches (only 1 profile!)
            h1[core_m] = 0.96
            return np.vstack([h0, h1]), np.array([1.0 - (pi_a + pi_b), pi_a + pi_b]), anc_delta

        if scenario == "NULL_RECOMB_EXCHANGE":
            # In W_start, C+A and C+B exist; by iv_0 / end, recombination exchanges/scrambles
            # extensions across blocks (each block recombines independently onto the core!)
            h1[core_m] = 0.96
            h2[core_m] = 0.96
            if wname == "start":
                h1[exta_m] = 0.95
                h2[exta_m] = 0.02
                h2[extb_m] = 0.95
                h1[extb_m] = 0.02
                return np.vstack([h0, h1, h2]), np.array([1.0 - pi_a - pi_b, pi_a, pi_b]), anc_delta
            # Late windows: block 2 swaps partner relative to blocks 0 & 1 (partner exchange!)
            h1[exta_m] = 0.50
            h2[exta_m] = 0.50
            h1[extb_m] = 0.50
            h2[extb_m] = 0.50
            # Keep visible within-block LD in block 0, swap block 2 completely:
            for j in exta_m:
                if j in blocks[0]:
                    h1[j], h2[j] = 0.95, 0.02
                elif j in blocks[2]:
                    h1[j], h2[j] = 0.02, 0.95  # exchanged partner!
            for j in extb_m:
                if j in blocks[0]:
                    h2[j], h1[j] = 0.95, 0.02
                elif j in blocks[2]:
                    h2[j], h1[j] = 0.02, 0.95  # exchanged partner!
            return np.vstack([h0, h1, h2]), np.array([1.0 - pi_a - pi_b, pi_a, pi_b]), anc_delta

        if scenario == "NULL_INDEP_ASSEMBLY":
            # Core, extA, and extB alleles occur independently at elevated frequencies (zero multi-marker branch!)
            h0[core_m] = max(bg_maf, pi_a + pi_b)
            h0[exta_m] = max(bg_maf, pi_a)
            h0[extb_m] = max(bg_maf, pi_b)
            return h0[None, :], np.array([1.0]), anc_delta

        if scenario == "NULL_ANCESTRY_SHIFT":
            # Two genome-wide ancestry streams (captured by PC1!) have different marker frequencies;
            # mixture shifts across time, with ZERO local branch LD conditional on PC1!
            anc_delta[core_m] = 0.18
            anc_delta[exta_m] = 0.15
            anc_delta[extb_m] = -0.10
            return h0[None, :], np.array([1.0]), anc_delta

        if scenario == "NULL_SITE_ASSAY_TURNOVER":
            # Pure stable core + site/assay-specific call rate & error shift (no branches)
            h1[core_m] = 0.94
            return np.vstack([h0, h1]), np.array([1.0 - (pi_a + pi_b), pi_a + pi_b]), anc_delta

        if scenario == "NULL_OPPOSITE_COPY":
            # Core+extA in block 0/1 and Core+extB in block 2 are on INDEPENDENT haplotypes that
            # never share hidden-block identity (opposite copies carry unrelated markers).
            h1[core_m] = 0.95
            h2[core_m] = 0.95
            # Only block 0 has A vs B distinction; blocks 1 & 2 carry NO branch difference (pure core)!
            for j in exta_m:
                if j in blocks[0]:
                    h1[j], h2[j] = 0.95, 0.02
                else:
                    h1[j], h2[j] = 0.15, 0.15
            for j in extb_m:
                if j in blocks[0]:
                    h2[j], h1[j] = 0.95, 0.02
                else:
                    h2[j], h1[j] = 0.15, 0.15
            return np.vstack([h0, h1, h2]), np.array([1.0 - pi_a - pi_b, pi_a, pi_b]), anc_delta

        raise AssertionError(scenario)

    # Build synthetic individuals across 5 folds + non-test catalog in each window
    d_cov = 13  # 10 PCs + 3 assay indicators
    all_draws: list[np.ndarray] = []
    all_covs: list[np.ndarray] = []
    all_sites: list[int] = []

    fold_disc_start: list[np.ndarray] = []
    fold_cal_start: list[np.ndarray] = []
    fold_nt_by_win: list[dict[str, np.ndarray]] = [{} for _ in range(5)]
    fold_test_by_win: list[dict[str, np.ndarray]] = [{} for _ in range(5)]

    cursor = 0
    site_cursor = 10

    def _gen_block(wname: str, n_ppl: int, n_sites: int) -> tuple[np.ndarray, int]:
        nonlocal cursor, site_cursor
        theta, pi, anc_delta = _window_profiles(wname)
        s = theta.shape[0]
        # Generate site IDs (slightly unbalanced like ancient cemeteries)
        site_probs = rng.dirichlet(np.full(max(n_sites, 1), 1.5))
        s_ids = site_cursor + rng.choice(max(n_sites, 1), size=n_ppl, p=site_probs)
        site_cursor += max(n_sites, 1) + 5

        cov = np.zeros((n_ppl, d_cov), dtype=np.float64)
        # Ancestry PC1 shifts over time in NULL_ANCESTRY_SHIFT
        pc1_shift = {"start": -0.6, "iv_0": 0.0, "end": 0.7}.get(wname, 0.0)
        cov[:, 0] = rng.normal(pc1_shift, 1.0, size=n_ppl)
        cov[:, 1:10] = rng.normal(0.0, 1.0, size=(n_ppl, 9))
        # Assay turnover across windows
        if scenario == "NULL_SITE_ASSAY_TURNOVER":
            p_shotgun = 0.15 if wname == "start" else 0.70
        else:
            p_shotgun = 0.25 if wname == "start" else 0.35
        is_sg = rng.random(n_ppl) < p_shotgun
        cov[:, 10] = is_sg.astype(np.float64)
        cov[:, 11] = (rng.random(n_ppl) < 0.10).astype(np.float64)

        # Sample two chromosome copies per individual
        c1 = rng.choice(s, size=n_ppl, p=pi)
        c2 = rng.choice(s, size=n_ppl, p=pi)
        # Per-individual marker allele probability with error + optional ancestry shift
        if np.any(anc_delta != 0.0):
            # Logit-linear ancestry shift on background
            z_pc1 = np.clip(cov[:, 0], -2.5, 2.5)[:, None]
            base_p = np.clip(theta[0][None, :] + 0.35 * (z_pc1 + 1.0) * anc_delta[None, :], 0.005, 0.90)
            q = error + (1.0 - 2.0 * error) * base_p
        else:
            mu = error_adjusted(theta, error)
            q = 0.5 * (mu[c1] + mu[c2])

        # Sample pseudohaploid draws + window-specific missingness
        cr = call_rate_by_win[wname]
        if scenario == "NULL_SITE_ASSAY_TURNOVER":
            cr_ind = np.where(is_sg, min(0.95, cr + 0.25), max(0.20, cr - 0.15))[:, None]
        else:
            cr_ind = np.clip(rng.normal(cr, 0.12, size=(n_ppl, 1)), 0.15, 0.95)
        called = rng.random((n_ppl, m_markers)) < cr_ind
        alleles = (rng.random((n_ppl, m_markers)) < q).astype(np.int8)
        draws = np.where(called, alleles, np.int8(-1))

        idxs = np.arange(cursor, cursor + n_ppl, dtype=np.int64)
        cursor += n_ppl
        all_draws.append(draws)
        all_covs.append(cov)
        all_sites.append(s_ids)
        return idxs, n_ppl

    # Generate catalog pool per window (shared across folds with independent 2:1 split per fold!)
    cat_by_win: dict[str, np.ndarray] = {}
    for w in req_wins:
        idxs, _ = _gen_block(w, n_nt_by_win[w], max(20, n_sites_by_win[w] * 2))
        cat_by_win[w] = idxs

    # Split W_start catalog into 5 fold-specific 2:1 discovery:calibration partitions
    start_cat = cat_by_win["start"]
    n_sc = len(start_cat)
    for f in range(5):
        perm = rng.permutation(n_sc)
        n_d = min(n_disc_start, int(round(2 * n_sc / 3)))
        fold_disc_start.append(np.sort(start_cat[perm[:n_d]]))
        fold_cal_start.append(np.sort(start_cat[perm[n_d:]]))
        for w in req_wins:
            fold_nt_by_win[f][w] = cat_by_win[w]

    # Generate strictly disjoint test families split across 5 site-disjoint folds
    for w in req_wins:
        idxs_t, _ = _gen_block(w, n_test_by_win[w], n_sites_by_win[w])
        # Assign test sites into 5 disjoint folds
        s_t = all_sites[-1]
        uniq_s = np.unique(s_t)
        s_to_f = {int(sv): i % 5 for i, sv in enumerate(uniq_s.tolist())}
        for f in range(5):
            mask_f = np.array([s_to_f[int(sv)] == f for sv in s_t], dtype=bool)
            fold_test_by_win[f][w] = idxs_t[mask_f]

    draws_mat = np.vstack(all_draws)
    cov_mat = np.vstack(all_covs)
    site_vec = np.concatenate(all_sites)

    # Reference minor frequencies (slightly noisy estimate as from N=2069 reference)
    p_ref = np.clip(p_bg + (pi_a + pi_b) * 0.5 * np.isin(np.arange(m_markers), core_m), 0.005, 0.24)

    return {
        "scenario": scenario,
        "draws_all": draws_mat,
        "cols": cols,
        "cms": cms,
        "p_ref_minor": p_ref,
        "blocks": blocks,
        "cov_all": cov_mat,
        "site_ids_all": site_vec,
        "fold_disc_start": fold_disc_start,
        "fold_cal_start": fold_cal_start,
        "fold_nt_by_win": fold_nt_by_win,
        "fold_test_by_win": fold_test_by_win,
        "win_elapsed_yr": elapsed_by_win,
    }


# ---------------------------------------------------------------------------
# Secondary diagnostics: incompatible combinations, sub-branching, earlier core
# ---------------------------------------------------------------------------

def audit_incompatible_combinations(
    vis_draws: np.ndarray,
    ext_a_local: Sequence[int],
    ext_b_local: Sequence[int],
    p_opp_copy: np.ndarray,
    p_a_vis: np.ndarray,
    p_b_vis: np.ndarray,
    *,
    error: float = ERROR_RATE,
) -> dict[str, Any]:
    """Compare observed incompatible (A_ext=1 and B_ext=1) calls vs error + opposite-copy expectation.

    Under a clean bifurcating tree without recombination, seeing at least one A-extension minor
    allele AND at least one B-extension minor allele in the same pseudohaploid individual occurs
    only via (1) compound heterozygotes carrying C+A on one copy and C+B on the opposite copy
    (`p_opp_copy`), or (2) genotyping error / background allele on a single-branch or non-carrier.
    """
    if len(ext_a_local) == 0 or len(ext_b_local) == 0 or vis_draws.shape[0] == 0:
        return {"n_callable": 0, "n_obs_both": 0, "expected_opp_plus_err": 0.0, "excess_ratio": None}

    sub_a = vis_draws[:, list(ext_a_local)]
    sub_b = vis_draws[:, list(ext_b_local)]
    cal_a = (sub_a >= 0).sum(axis=1)
    cal_b = (sub_b >= 0).sum(axis=1)
    callable_both = (cal_a >= 1) & (cal_b >= 1)
    if not callable_both.any():
        return {"n_callable": 0, "n_obs_both": 0, "expected_opp_plus_err": 0.0, "excess_ratio": None}

    has_a = (sub_a == 1).any(axis=1)
    has_b = (sub_b == 1).any(axis=1)
    n_obs_both = int((callable_both & has_a & has_b).sum())

    # Exact per-individual expectation given called marker counts (na, nb) and two-copy posteriors:
    na = cal_a[callable_both].astype(np.float64)
    nb = cal_b[callable_both].astype(np.float64)
    p_opp = np.clip(p_opp_copy[callable_both], 0.0, 1.0)
    p_a_only = np.clip(p_a_vis[callable_both] - p_opp, 0.0, 1.0)
    p_b_only = np.clip(p_b_vis[callable_both] - p_opp, 0.0, 1.0)
    p_neither = np.clip(1.0 - p_opp - p_a_only - p_b_only, 0.0, 1.0)

    # In opposite-copy (1, 2): each A marker draws 1 w.p. ~0.5, each B marker draws 1 w.p. ~0.5
    prob_both_opp = (1.0 - np.power(0.5, na)) * (1.0 - np.power(0.5, nb))
    # In single-branch (0, 1): A draws 1 w.p. ~0.5, B draws 1 only via error/background (~0.02)
    p_err_bg = max(error, 0.02)
    prob_both_a = (1.0 - np.power(0.5, na)) * (1.0 - np.power(1.0 - p_err_bg, nb))
    prob_both_b = (1.0 - np.power(1.0 - p_err_bg, na)) * (1.0 - np.power(0.5, nb))
    prob_both_bg = (1.0 - np.power(1.0 - p_err_bg, na)) * (1.0 - np.power(1.0 - p_err_bg, nb))

    exp_tot = float((p_opp * prob_both_opp + p_a_only * prob_both_a + p_b_only * prob_both_b + p_neither * prob_both_bg).sum())
    exp_opp = float((p_opp * prob_both_opp).sum())
    return {
        "n_callable": int(callable_both.sum()),
        "n_obs_both": n_obs_both,
        "expected_opp_copy": round(exp_opp, 3),
        "expected_opp_plus_err": round(exp_tot, 3),
        "excess_ratio": round(n_obs_both / max(exp_tot, 0.1), 3),
    }


def check_sub_branching(
    vis_draws_disc: np.ndarray,
    vis_cols: Sequence[int],
    vis_cms: Sequence[float],
    vis_p_ref: Sequence[float],
    p_branch_disc: np.ndarray,
    *,
    carrier_threshold: float = 0.65,
    min_carriers: int = 24,
) -> dict[str, Any]:
    """Exploratory test for one further subdivision within carriers of a single branch."""
    mask = np.isfinite(p_branch_disc) & (p_branch_disc >= carrier_threshold)
    n_car = int(mask.sum())
    if n_car < min_carriers:
        return {"evaluable": False, "n_carriers": n_car, "n_sub_splits": 0}
    sub_noms = discover_two_branch_splits(
        vis_draws_disc[mask], vis_cols, vis_cms, vis_p_ref,
        z_pair_min=2.5, min_bic_gain=0.0, min_branch_chroms=4.0,
    )
    if not sub_noms:
        return {"evaluable": True, "n_carriers": n_car, "n_sub_splits": 0}
    best = max(sub_noms, key=lambda x: x.bic_gain)
    return {
        "evaluable": True,
        "n_carriers": n_car,
        "n_sub_splits": len(sub_noms),
        "best_bic_gain": round(best.bic_gain, 3),
        "sub_core_cols": list(best.core_cols),
        "sub_ext_a_cols": list(best.ext_a_cols),
        "sub_ext_b_cols": list(best.ext_b_cols),
    }


def calibrate_empirical_null_999(
    candidate_payloads: Sequence[dict[str, Any]],
    coarse_strata_by_row: np.ndarray,
    *,
    n_perms: int = 999,
    min_cell_size: int = 8,
    seed_token: str = "emp-null-999",
) -> dict[str, Any]:
    """Compute 999 complete-search null maxima via well-populated within-stratum hidden permutations.

    Each entry in `candidate_payloads` carries end-window test rows, site IDs, observed
    hidden draws `hid_draws` (N_end, M_hid), visible branch weights `(p_a, p_b, p_core)`,
    and per-model predicted probabilities `(M_branch, M0, M1, M2, M3_recomb, M3_reassembly)`.

    Stratifies test individuals by `(coarse_stratum, core_carrier_tier)` and adaptively merges
    any cell with `< min_cell_size` individuals into `(core_carrier_tier,)` (and finally all
    rows if needed) so zero singletons freeze the permutation. Preserves core-to-hidden
    association, allele frequencies, missingness, and site structure while breaking branch-specific
    (A vs B) hidden linkage.
    """
    if not candidate_payloads:
        return {
            "n_perms": n_perms,
            "n_candidates": 0,
            "mean_shuffled_fraction": 0.0,
            "maxima_summary": {"n_finite": 0, "median": None, "q95": None, "max": None},
            "maxima": [],
        }

    precomp = []
    shuf_fracs: list[float] = []
    for cp in candidate_payloads:
        er = cp["end_rows"]
        site_ids = cp["site_ids"]
        uniq_s, inv = np.unique(site_ids, return_inverse=True)
        ns = len(uniq_s)
        s_cnt = np.bincount(inv, minlength=ns).astype(np.float64)
        pa = cp["p_a_vis"]
        pb = cp["p_b_vis"]
        den_a = float((np.bincount(inv, weights=pa, minlength=ns) / s_cnt).sum())
        den_b = float((np.bincount(inv, weights=pb, minlength=ns) / s_cnt).sum())
        wa = (pa / s_cnt[inv]) / max(den_a, 1e-12)
        wb = (pb / s_cnt[inv]) / max(den_b, 1e-12)

        p_br = np.clip(cp["preds"]["M_branch"], _EPS, 1.0 - _EPS)
        l1_br = np.log(p_br)
        l0_br = np.log(1.0 - p_br)
        alts = [a for a in ALT_MODEL_NAMES if a in cp["preds"] and cp["preds"][a] is not None]
        d1_list, d0_list = [], []
        for a in alts:
            pa_m = np.clip(cp["preds"][a], _EPS, 1.0 - _EPS)
            d1_list.append(l1_br - np.log(pa_m))
            d0_list.append(l0_br - np.log(1.0 - pa_m))
        d1 = np.stack(d1_list, axis=0)
        d0 = np.stack(d0_list, axis=0)

        hid = cp["hid_draws"]
        n_rows = len(er)
        loc_st = coarse_strata_by_row[er]
        ctiers = (cp["p_core_vis"] >= 0.5).astype(np.int64) if "p_core_vis" in cp else np.zeros(n_rows, dtype=np.int64)

        # Build well-populated permutation cells: keep (stratum, ctier) if >= min_cell_size,
        # otherwise pool small cells within the same ctier (and merge into all rows if ctier < 4).
        lby: dict[tuple[int, int], list[int]] = defaultdict(list)
        for li in range(n_rows):
            lby[(int(loc_st[li]), int(ctiers[li]))].append(li)
        loc_groups: list[np.ndarray] = []
        leftover_by_ct: dict[int, list[int]] = defaultdict(list)
        for (sv, ct), idxs in sorted(lby.items()):
            if len(idxs) >= min_cell_size:
                loc_groups.append(np.array(idxs, dtype=np.int64))
            else:
                leftover_by_ct[ct].extend(idxs)
        rem_all: list[int] = []
        for ct in sorted(leftover_by_ct):
            if len(leftover_by_ct[ct]) >= 4:
                loc_groups.append(np.array(sorted(leftover_by_ct[ct]), dtype=np.int64))
            else:
                rem_all.extend(leftover_by_ct[ct])
        if len(rem_all) >= 2:
            loc_groups.append(np.array(sorted(rem_all), dtype=np.int64))
        elif len(rem_all) == 1 and loc_groups:
            loc_groups[-1] = np.sort(np.append(loc_groups[-1], rem_all[0]))

        n_shuf = sum(len(g) for g in loc_groups if len(g) >= 2)
        shuf_fracs.append(n_shuf / max(n_rows, 1))

        precomp.append({
            "wa": wa,
            "wb": wb,
            "d1": d1,
            "d0": d0,
            "y1": (hid == 1),
            "y0": (hid == 0),
            "n_obs": (hid >= 0).sum(axis=1),
            "loc_groups": loc_groups,
            "n_rows": n_rows,
        })

    rng = np.random.default_rng(deterministic_seed(seed_token))
    maxima = np.full(n_perms, -math.inf, dtype=np.float64)

    for r in range(n_perms):
        best_r = -math.inf
        for pc in precomp:
            perm = np.arange(pc["n_rows"], dtype=np.int64)
            for grp in pc["loc_groups"]:
                perm[grp] = grp[rng.permutation(len(grp))]
            y1p = pc["y1"][perm]
            y0p = pc["y0"][perm]
            nob = pc["n_obs"][perm]
            valid = nob > 0
            if not valid.any():
                continue
            inv_n = np.where(valid, 1.0 / np.maximum(nob, 1), 0.0)
            fam_d = (np.einsum("anm,nm->an", pc["d1"], y1p) + np.einsum("anm,nm->an", pc["d0"], y0p)) * inv_n[None, :]
            wa_v = np.where(valid, pc["wa"], 0.0)
            wb_v = np.where(valid, pc["wb"], 0.0)
            sa, sb = float(wa_v.sum()), float(wb_v.sum())
            if sa <= 1e-12 or sb <= 1e-12:
                continue
            ga = float((fam_d @ wa_v).min() / sa)
            gb = float((fam_d @ wb_v).min() / sb)
            wg = min(ga, gb)
            if wg > best_r:
                best_r = wg
        maxima[r] = best_r

    fin = maxima[np.isfinite(maxima)]
    return {
        "n_perms": n_perms,
        "n_candidates": len(candidate_payloads),
        "mean_shuffled_fraction": round(float(np.mean(shuf_fracs)), 4) if shuf_fracs else 0.0,
        "maxima_summary": {
            "n_finite": int(len(fin)),
            "median": round(float(np.median(fin)), 6) if len(fin) else None,
            "q95": round(float(np.quantile(fin, 0.95)), 6) if len(fin) else None,
            "max": round(float(fin.max()), 6) if len(fin) else None,
        },
        "maxima": [round(float(x), 6) if math.isfinite(x) else None for x in maxima.tolist()],
    }


# ---------------------------------------------------------------------------
# Complete multi-locus, multi-start-date synthetic null search (error budget)
# ---------------------------------------------------------------------------

def _scenario_locus_profiles(
    scenario: str,
    m_markers: int,
    blocks: tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]],
    bg_maf: float,
    pi_a: float,
    pi_b: float,
    is_start: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return `(theta, pi, anc_delta, p_ref)` for one synthetic locus at start vs later windows."""
    core_m, exta_m, extb_m = [], [], []
    for b in blocks:
        n_sig = max(0, len(b) - 1) if len(b) >= 4 else len(b)
        for pos in range(n_sig):
            role = pos % 3
            if role == 0:
                core_m.append(b[pos])
            elif role == 1:
                exta_m.append(b[pos])
            else:
                extb_m.append(b[pos])
    p_bg = np.full(m_markers, bg_maf, dtype=np.float64)
    p_ref = np.clip(p_bg + (pi_a + pi_b) * 0.5 * np.isin(np.arange(m_markers), core_m), 0.005, 0.24)
    h0 = p_bg.copy()
    h1 = p_bg.copy()
    h2 = p_bg.copy()
    anc_delta = np.zeros(m_markers, dtype=np.float64)

    if scenario == "POS_PERSISTENT":
        h1[core_m] = 0.96
        h2[core_m] = 0.96
        h1[exta_m] = 0.95
        h2[exta_m] = 0.02
        h2[extb_m] = 0.95
        h1[extb_m] = 0.02
        return np.vstack([h0, h1, h2]), np.array([1.0 - pi_a - pi_b, pi_a, pi_b]), anc_delta, p_ref

    if scenario in ("NULL_STABLE_CORE", "NULL_SITE_ASSAY_TURNOVER"):
        h1[core_m] = 0.96 if scenario == "NULL_STABLE_CORE" else 0.94
        return np.vstack([h0, h1]), np.array([1.0 - (pi_a + pi_b), pi_a + pi_b]), anc_delta, p_ref

    if scenario == "NULL_RECOMB_EXCHANGE":
        h1[core_m] = 0.96
        h2[core_m] = 0.96
        if is_start:
            h1[exta_m] = 0.95
            h2[exta_m] = 0.02
            h2[extb_m] = 0.95
            h1[extb_m] = 0.02
        else:
            h1[exta_m] = 0.50
            h2[exta_m] = 0.50
            h1[extb_m] = 0.50
            h2[extb_m] = 0.50
            for j in exta_m:
                if j in blocks[0]:
                    h1[j], h2[j] = 0.95, 0.02
                elif j in blocks[2]:
                    h1[j], h2[j] = 0.02, 0.95
            for j in extb_m:
                if j in blocks[0]:
                    h2[j], h1[j] = 0.95, 0.02
                elif j in blocks[2]:
                    h2[j], h1[j] = 0.02, 0.95
        return np.vstack([h0, h1, h2]), np.array([1.0 - pi_a - pi_b, pi_a, pi_b]), anc_delta, p_ref

    if scenario == "NULL_INDEP_ASSEMBLY":
        h0[core_m] = max(bg_maf, pi_a + pi_b)
        h0[exta_m] = max(bg_maf, pi_a)
        h0[extb_m] = max(bg_maf, pi_b)
        return h0[None, :], np.array([1.0]), anc_delta, p_ref

    if scenario == "NULL_ANCESTRY_SHIFT":
        anc_delta[core_m] = 0.18
        anc_delta[exta_m] = 0.15
        anc_delta[extb_m] = -0.10
        return h0[None, :], np.array([1.0]), anc_delta, p_ref

    if scenario == "NULL_OPPOSITE_COPY":
        h1[core_m] = 0.95
        h2[core_m] = 0.95
        for j in exta_m:
            if j in blocks[0]:
                h1[j], h2[j] = 0.95, 0.02
            else:
                h1[j], h2[j] = 0.15, 0.15
        for j in extb_m:
            if j in blocks[0]:
                h2[j], h1[j] = 0.95, 0.02
            else:
                h2[j], h1[j] = 0.15, 0.15
        return np.vstack([h0, h1, h2]), np.array([1.0 - pi_a - pi_b, pi_a, pi_b]), anc_delta, p_ref

    raise ValueError(f"Unknown synthetic scenario {scenario!r}")


def _draw_synthetic_block_genotypes(
    rng: np.random.Generator,
    cov: np.ndarray,
    theta: np.ndarray,
    pi: np.ndarray,
    anc_delta: np.ndarray,
    call_rate: float,
    *,
    assay_turnover: bool = False,
    error: float = ERROR_RATE,
) -> np.ndarray:
    """Draw pseudohaploid `(N, M)` int8 genotypes given covariates and locus profile."""
    n_ppl = cov.shape[0]
    m_markers = theta.shape[1]
    s = theta.shape[0]
    if np.any(anc_delta != 0.0):
        z_pc1 = np.clip(cov[:, 0], -2.5, 2.5)[:, None]
        base_p = np.clip(theta[0][None, :] + 0.35 * (z_pc1 + 1.0) * anc_delta[None, :], 0.005, 0.90)
        q = error + (1.0 - 2.0 * error) * base_p
    else:
        c1 = rng.choice(s, size=n_ppl, p=pi)
        c2 = rng.choice(s, size=n_ppl, p=pi)
        mu = error_adjusted(theta, error)
        q = 0.5 * (mu[c1] + mu[c2])

    if assay_turnover:
        is_sg = cov[:, 10] > 0.5
        cr_ind = np.where(is_sg, min(0.95, call_rate + 0.25), max(0.20, call_rate - 0.15))[:, None]
    else:
        cr_ind = np.clip(rng.normal(call_rate, 0.12, size=(n_ppl, 1)), 0.15, 0.95)
    called = rng.random((n_ppl, m_markers)) < cr_ind
    alleles = (rng.random((n_ppl, m_markers)) < q).astype(np.int8)
    return np.where(called, alleles, np.int8(-1))


def simulate_complete_null_search(
    scenario: str,
    search_seed: int,
    *,
    n_loci: int = 100,
    n_bg_loci: int = 0,
    start_window_specs: Sequence[dict[str, Any]] | None = None,
    m_markers: int = 24,
    span_cm: float = 0.85,
    pi_a: float = 0.15,
    pi_b: float = 0.15,
    bg_maf: float = 0.02,
    n_boot_if_allpos: int = 200,
    error: float = ERROR_RATE,
) -> dict[str, Any]:
    """Run ONE independent complete multi-locus, multi-start-date search under `scenario`.

    Faithfully executes the complete discovery -> 3-rotation -> 5-fold alignment -> early
    calibration -> multi-window scoring procedure across all `n_loci + n_bg_loci` loci and
    all `start_window_specs`, returning `-inf` when no split qualifies.

    To avoid wasted work with ZERO statistical approximation, each search draws a shared
    realistic multi-window cohort (`cov`, `site_ids`, 5-fold partitions) once, then for each
    locus draws `W_start` catalog genotypes first and runs the exact discovery + alignment
    gates; `W_start` test, intervening, and `W_end` genotypes are drawn ONLY for loci that
    pass discovery & cross-rotation alignment (exact distribution equivalence since discovery
    never reads test or post-start windows).
    """
    if scenario not in SYNTHETIC_SCENARIOS:
        raise ValueError(f"Unknown synthetic scenario {scenario!r}")
    if start_window_specs is None:
        start_window_specs = (
            {
                "name": "D1000_-500_to_1000",
                "n_disc": 310,
                "n_cal": 162,
                "n_test_by_win": {"start": 86, "iv_0": 535, "end": 162},
                "n_nt_by_win": {"start": 472, "iv_0": 1500, "end": 700},
                "n_sites_by_win": {"start": 33, "iv_0": 94, "end": 35},
                "call_rate_by_win": {"start": 0.50, "iv_0": 0.48, "end": 0.42},
                "elapsed_by_win": {"start": 0.0, "iv_0": 750.0, "end": 1500.0},
            },
        )

    rng_cohort = np.random.default_rng(search_seed)
    d_cov = 13
    assay_turn = (scenario == "NULL_SITE_ASSAY_TURNOVER")

    # Pre-generate the demographic cohort structure once per complete search for each start spec
    cohorts = []
    for sp in start_window_specs:
        req_wins = list(sp["n_test_by_win"].keys())
        n_nt_w = sp["n_nt_by_win"]
        n_te_w = sp["n_test_by_win"]
        n_si_w = sp["n_sites_by_win"]
        cr_w = sp["call_rate_by_win"]
        el_w = sp["elapsed_by_win"]
        n_disc = int(sp["n_disc"])

        def _make_cov_sites(wname: str, n_ppl: int, n_sites: int, offset: int) -> tuple[np.ndarray, np.ndarray]:
            probs = rng_cohort.dirichlet(np.full(max(n_sites, 1), 1.5))
            s_ids = offset + rng_cohort.choice(max(n_sites, 1), size=n_ppl, p=probs)
            cov = np.zeros((n_ppl, d_cov), dtype=np.float64)
            pc1_shift = {"start": -0.6, "iv_0": 0.0, "end": 0.7}.get(wname, 0.0)
            cov[:, 0] = rng_cohort.normal(pc1_shift, 1.0, size=n_ppl)
            cov[:, 1:10] = rng_cohort.normal(0.0, 1.0, size=(n_ppl, 9))
            p_sg = (0.15 if wname == "start" else 0.70) if assay_turn else (0.25 if wname == "start" else 0.35)
            cov[:, 10] = (rng_cohort.random(n_ppl) < p_sg).astype(np.float64)
            cov[:, 11] = (rng_cohort.random(n_ppl) < 0.10).astype(np.float64)
            return cov, s_ids

        # W_start catalog pool (rows 0..n_sc-1)
        n_sc = int(n_nt_w["start"])
        cov_sc, sites_sc = _make_cov_sites("start", n_sc, max(20, int(n_si_w["start"]) * 2), 10)
        fold_disc_start: list[np.ndarray] = []
        fold_cal_start: list[np.ndarray] = []
        for _ in range(5):
            perm = rng_cohort.permutation(n_sc)
            n_d = min(n_disc, int(round(2 * n_sc / 3)))
            fold_disc_start.append(np.sort(perm[:n_d]))
            fold_cal_start.append(np.sort(perm[n_d:]))

        # Remaining blocks (non-start catalog + all test windows), indexed after 0..n_sc-1
        other_blocks: list[tuple[str, str, int, np.ndarray, np.ndarray, float]] = []
        cursor = n_sc
        site_off = 1000
        fold_nt_by_win: list[dict[str, np.ndarray]] = [{"start": np.arange(n_sc, dtype=np.int64)} for _ in range(5)]
        fold_test_by_win: list[dict[str, np.ndarray]] = [{} for _ in range(5)]

        for w in req_wins:
            if w != "start":
                n_w = int(n_nt_w[w])
                cw, sw = _make_cov_sites(w, n_w, max(20, int(n_si_w[w]) * 2), site_off)
                site_off += max(20, int(n_si_w[w]) * 2) + 5
                idxs = np.arange(cursor, cursor + n_w, dtype=np.int64)
                cursor += n_w
                other_blocks.append((w, "nt", n_w, cw, sw, float(cr_w[w])))
                for f in range(5):
                    fold_nt_by_win[f][w] = idxs

        for w in req_wins:
            n_w = int(n_te_w[w])
            cw, sw = _make_cov_sites(w, n_w, int(n_si_w[w]), site_off)
            site_off += int(n_si_w[w]) + 5
            idxs = np.arange(cursor, cursor + n_w, dtype=np.int64)
            cursor += n_w
            other_blocks.append((w, "test", n_w, cw, sw, float(cr_w[w])))
            uniq_s = np.unique(sw)
            s_to_f = {int(sv): i % 5 for i, sv in enumerate(uniq_s.tolist())}
            for f in range(5):
                m_f = np.array([s_to_f[int(sv)] == f for sv in sw], dtype=bool)
                fold_test_by_win[f][w] = idxs[m_f]

        cov_full = np.vstack([cov_sc] + [b[3] for b in other_blocks])
        sites_full = np.concatenate([sites_sc] + [b[4] for b in other_blocks])
        cohorts.append({
            "name": sp["name"],
            "cov_sc": cov_sc,
            "cr_start": float(cr_w["start"]),
            "other_blocks": other_blocks,
            "cov_full": cov_full,
            "sites_full": sites_full,
            "fold_disc_start": fold_disc_start,
            "fold_cal_start": fold_cal_start,
            "fold_nt_by_win": fold_nt_by_win,
            "fold_test_by_win": fold_test_by_win,
            "win_elapsed_yr": el_w,
        })

    q, rem = divmod(m_markers, 3)
    bs = [q + (1 if b < rem else 0) for b in range(3)]
    blocks = (
        tuple(range(0, bs[0])),
        tuple(range(bs[0], bs[0] + bs[1])),
        tuple(range(bs[0] + bs[1], m_markers)),
    )
    cms = np.linspace(0.0, span_cm, m_markers)
    cols = list(range(1000, 1000 + m_markers))

    th_st_main, pi_st_main, ad_st_main, pref_main = _scenario_locus_profiles(
        scenario, m_markers, blocks, bg_maf, pi_a, pi_b, is_start=True,
    )
    th_la_main, pi_la_main, ad_la_main, _ = _scenario_locus_profiles(
        scenario, m_markers, blocks, bg_maf, pi_a, pi_b, is_start=False,
    )
    th_bg, pi_bg, ad_bg, pref_bg = _scenario_locus_profiles(
        "NULL_INDEP_ASSEMBLY", m_markers, blocks, bg_maf, 0.01, 0.01, is_start=True,
    )

    max_wg_adeq = -math.inf
    max_wg_allpos = -math.inf
    max_wg_full = -math.inf
    n_prescr = 0
    n_nom = 0
    n_adeq = 0
    n_allpos = 0
    n_bootpos = 0
    total_loci = int(n_loci) + int(n_bg_loci)

    for loc_i in range(total_loci):
        is_bg = loc_i >= n_loci
        th_st, pi_st, ad_st, p_ref = (th_bg, pi_bg, ad_bg, pref_bg) if is_bg else (th_st_main, pi_st_main, ad_st_main, pref_main)
        th_la, pi_la, ad_la = (th_bg, pi_bg, ad_bg) if is_bg else (th_la_main, pi_la_main, ad_la_main)

        for sp_i, coh in enumerate(cohorts):
            rng_loc = np.random.default_rng(deterministic_seed(f"cs|{scenario}|{search_seed}|{loc_i}|{sp_i}"))
            # Stage 1: draw ONLY W_start catalog genotypes and run exact 3-rotation x 5-fold discovery!
            draws_sc = _draw_synthetic_block_genotypes(
                rng_loc, coh["cov_sc"], th_st, pi_st, ad_st, coh["cr_start"],
                assay_turnover=assay_turn, error=error,
            )
            rot_fold_noms: dict[int, dict[int, BranchNomination]] = {}
            rot_canonical_nom: dict[int, BranchNomination] = {}
            rot_fold_swaps: dict[int, dict[int, bool]] = {}
            prescr_any = False
            max_misses = 1  # min_aligned_folds = 4 of 5

            for rot in range(3):
                if (3 - rot) + len(rot_canonical_nom) < 2:
                    break
                hid_idx = blocks[rot]
                vis_idx = tuple(i for i in range(m_markers) if i not in hid_idx)
                vis_cols = [cols[i] for i in vis_idx]
                vis_cms = [float(cms[i]) for i in vis_idx]
                vis_pref = [float(p_ref[i]) for i in vis_idx]

                fold_best: dict[int, BranchNomination] = {}
                misses = 0
                for f in range(5):
                    vis_d = draws_sc[np.ix_(coh["fold_disc_start"][f], vis_idx)]
                    comps = prescreen_visible_components(vis_d, z_pair_min=2.5)
                    if not comps:
                        misses += 1
                        if misses > max_misses:
                            break
                        continue
                    prescr_any = True
                    noms = discover_two_branch_splits(
                        vis_d, vis_cols, vis_cms, vis_pref,
                        z_pair_min=2.5, min_bic_gain=0.0, min_branch_chroms=4.0,
                        precomputed_comps=comps,
                    )
                    if noms:
                        fold_best[f] = max(noms, key=lambda x: (x.bic_gain, len(x.comp_cols)))
                    else:
                        misses += 1
                        if misses > max_misses:
                            break
                if len(fold_best) < 4:
                    continue
                ref_f = min(fold_best)
                ref_n = fold_best[ref_f]
                aligned = {ref_f: ref_n}
                swaps = {ref_f: False}
                for f, nm in fold_best.items():
                    if f == ref_f:
                        continue
                    ok, sw = align_nomination_pair(ref_n, nm, require_common_ext=True)
                    if ok:
                        aligned[f] = nm
                        swaps[f] = sw
                if len(aligned) >= 4:
                    rot_fold_noms[rot] = aligned
                    rot_canonical_nom[rot] = ref_n
                    rot_fold_swaps[rot] = swaps

            if prescr_any:
                n_prescr += 1
            if len(rot_canonical_nom) < 2:
                continue

            rots = sorted(rot_canonical_nom)
            best_group: list[tuple[int, bool]] = []
            for r_anc in rots:
                grp = [(r_anc, False)]
                for r_oth in rots:
                    if r_oth == r_anc:
                        continue
                    ok, sw = align_nomination_pair(rot_canonical_nom[r_anc], rot_canonical_nom[r_oth], require_common_ext=True)
                    if ok:
                        grp.append((r_oth, sw))
                if len(grp) > len(best_group):
                    best_group = grp
            if len(best_group) < 2:
                continue
            n_nom += 1

            # Stage 2 (only reached by aligned nominations): draw remaining blocks & evaluate all 5 models!
            other_draws = []
            for wname, _, _, cw, _, crw in coh["other_blocks"]:
                use_st = (wname == "start")
                d_blk = _draw_synthetic_block_genotypes(
                    rng_loc, cw,
                    th_st if use_st else th_la,
                    pi_st if use_st else pi_la,
                    ad_st if use_st else ad_la,
                    crw, assay_turnover=assay_turn, error=error,
                )
                other_draws.append(d_blk)
            draws_full = np.vstack([draws_sc] + other_draws)

            # Fit early calibration models strictly on W_start calibration rows
            cal_models: dict[tuple[int, int], CalibratedFiveModels] = {}
            for rot, _ in best_group:
                hid_idx = blocks[rot]
                vis_idx = tuple(i for i in range(m_markers) if i not in hid_idx)
                for f, nm in rot_fold_noms[rot].items():
                    c_rows = coh["fold_cal_start"][f]
                    cal_models[(rot, f)] = fit_early_calibration_models(
                        nm,
                        draws_full[np.ix_(c_rows, vis_idx)],
                        draws_full[np.ix_(c_rows, hid_idx)],
                        coh["cov_full"][c_rows],
                        p_ref[list(hid_idx)],
                        cms[list(hid_idx)],
                    )

            req_wins = list(coh["win_elapsed_yr"].keys())
            win_scores: dict[str, Any] = {}
            end_cache: tuple[np.ndarray, dict[str, np.ndarray], np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None = None
            for wname in req_wins:
                elapsed = float(coh["win_elapsed_yr"][wname])
                fam_rows_list = [coh["fold_test_by_win"][f][wname] for f in range(5) if len(coh["fold_test_by_win"][f][wname]) > 0]
                if not fam_rows_list:
                    win_scores[wname] = {"adequate": False, "weaker_gain": None}
                    continue
                all_test_rows = np.concatenate(fam_rows_list)
                n_te = len(all_test_rows)
                row_pos = {int(r): i for i, r in enumerate(all_test_rows.tolist())}
                active_m = tuple(nm_m for nm_m in (*ALT_MODEL_NAMES, "M_branch") if not (nm_m == "M3_recomb" and elapsed <= 0.0))
                ll_sum = {nm_m: np.zeros(n_te, dtype=np.float64) for nm_m in active_m}
                obs_tot = np.zeros(n_te, dtype=np.int64)
                pa_acc = np.zeros(n_te, dtype=np.float64)
                pb_acc = np.zeros(n_te, dtype=np.float64)
                pc_acc = np.zeros(n_te, dtype=np.float64)
                rot_cnt = np.zeros(n_te, dtype=np.int64)

                for rot, rot_swap in best_group:
                    hid_idx = blocks[rot]
                    vis_idx = tuple(i for i in range(m_markers) if i not in hid_idx)
                    for f, nm in rot_fold_noms[rot].items():
                        t_rows = coh["fold_test_by_win"][f][wname]
                        if len(t_rows) == 0:
                            continue
                        nt_rows = coh["fold_nt_by_win"][f][wname]
                        preds = predict_window_five_models(
                            nm, cal_models[(rot, f)],
                            draws_full[np.ix_(nt_rows, vis_idx)],
                            draws_full[np.ix_(t_rows, vis_idx)],
                            coh["cov_full"][t_rows], elapsed_yr=elapsed,
                        )
                        f_ll, f_nobs = per_family_log_probs(draws_full[np.ix_(t_rows, hid_idx)], preds)
                        sw = bool(rot_fold_swaps[rot][f]) ^ bool(rot_swap)
                        g_idxs = np.array([row_pos[int(r_id)] for r_id in t_rows.tolist()], dtype=np.int64)
                        pa_acc[g_idxs] += preds["p_b_vis"] if sw else preds["p_a_vis"]
                        pb_acc[g_idxs] += preds["p_a_vis"] if sw else preds["p_b_vis"]
                        pc_acc[g_idxs] += preds["p_core_vis"]
                        rot_cnt[g_idxs] += 1
                        pos_m = f_nobs > 0
                        if pos_m.any():
                            gp = g_idxs[pos_m]
                            obs_tot[gp] += f_nobs[pos_m]
                            for nm_m in ll_sum:
                                ll_sum[nm_m][gp] += f_ll[nm_m][pos_m] * f_nobs[pos_m]

                fam_ll_pooled = {nm_m: np.where(obs_tot > 0, ll_sum[nm_m] / np.maximum(obs_tot, 1), np.nan) for nm_m in ll_sum}
                pa_m = np.where(rot_cnt > 0, pa_acc / np.maximum(rot_cnt, 1), 0.0)
                pb_m = np.where(rot_cnt > 0, pb_acc / np.maximum(rot_cnt, 1), 0.0)
                pc_m = np.where(rot_cnt > 0, pc_acc / np.maximum(rot_cnt, 1), 0.0)
                sids_w = coh["sites_full"][all_test_rows]
                win_scores[wname] = score_window_branch_gains(sids_w, fam_ll_pooled, obs_tot, pa_m, pb_m, pc_m, n_boot=0)
                if wname == "end":
                    end_cache = (sids_w, fam_ll_pooled, obs_tot, pa_m, pb_m, pc_m)

            all_adeq = all(bool(win_scores[w].get("adequate", False)) for w in req_wins)
            if not all_adeq:
                continue
            n_adeq += 1
            wg = float(win_scores["end"]["weaker_gain"])
            if wg > max_wg_adeq:
                max_wg_adeq = wg

            all_pos = all(
                (win_scores[w].get("core_gain") or -1.0) > 0.0
                and (win_scores[w].get("weaker_gain") or -1.0) > 0.0
                for w in req_wins
            )
            if all_pos:
                n_allpos += 1
                if wg > max_wg_allpos:
                    max_wg_allpos = wg
                if n_boot_if_allpos > 0 and end_cache is not None:
                    sc_b = score_window_branch_gains(
                        *end_cache, n_boot=n_boot_if_allpos,
                        boot_seed_token=f"csboot|{scenario}|{search_seed}|{loc_i}|{sp_i}",
                    )
                    if (sc_b.get("ci_lo_95_a") or -1.0) > 0.0 and (sc_b.get("ci_lo_95_b") or -1.0) > 0.0:
                        n_bootpos += 1
                        if wg > max_wg_full:
                            max_wg_full = wg

    return {
        "scenario": scenario,
        "search_seed": search_seed,
        "n_loci_evaluated": total_loci,
        "n_start_dates": len(cohorts),
        "n_prescreen_hits": n_prescr,
        "n_nominated": n_nom,
        "n_adequate": n_adeq,
        "n_all_windows_positive": n_allpos,
        "n_boot_positive": n_bootpos,
        "max_weaker_gain_adequate": round(max_wg_adeq, 6) if math.isfinite(max_wg_adeq) else None,
        "max_weaker_gain_allpos": round(max_wg_allpos, 6) if math.isfinite(max_wg_allpos) else None,
        "max_weaker_gain_full": round(max_wg_full, 6) if math.isfinite(max_wg_full) else None,
    }


def discover_cross_chrom_communities(
    carrier_draws: np.ndarray,
    chroms: np.ndarray,
    mid_cms: np.ndarray | None = None,
    *,
    z_pair_min: float = 3.5,
    min_joint: int = 3,
    min_callable: int = 16,
    min_chroms: int = 2,
    min_loci: int = 5,
    max_loci: int = 24,
    min_same_chrom_cm: float = 10.0,
    min_within_deg: int = 2,
    jaccard_dedup: float = 0.85,
    max_communities: int | None = None,
) -> list[tuple[int, ...]]:
    """Extract overlapping multiple-membership 2-core cross-chromosome candidate sets from `W_start`.

    `carrier_draws`: `(N, P)` int8 in `{-1, 0, 1}` (unobserved, non-carrier, carrier).
    `chroms`: `(P,)` int64 chromosome index per pattern column.
    `mid_cms`: optional `(P,)` float64 genetic map midpoint (cM) per pattern column.

    Allows `>= min_chroms` (`2..22`) distinct chromosomes AND multiple genetically distant
    loci (`>= min_same_chrom_cm` cM apart) on the same chromosome alongside other chromosomes,
    while forbidding short-range intra-chromosomal linkage from forming communities. Applies
    exact `min_within_deg`-core pruning (`deg_within >= 2` by default): because every genuine
    `C+A` / `C+B` split has `>= 2` core loci, every core and extension locus is coupled to at
    least two other members of the community (forming triangles), whereas random pairwise spikes
    across thousands of loci form degree-1 star leaves that prune cleanly to empty.
    """
    n, p = carrier_draws.shape
    if p < min_loci or n < min_callable:
        return []
    n_pair, k_pair, k_i = marker_pair_counts(carrier_draws)
    k_j = k_i.T
    denom = np.maximum(n_pair, 1.0)
    exp_pair = (k_i * k_j) / denom
    var_pair = exp_pair * np.maximum(n_pair - k_i, 0.0) * np.maximum(n_pair - k_j, 0.0) / np.maximum(
        n_pair * (n_pair - 1.0), 1.0
    )
    z_pair = np.where(var_pair > 1e-12, (k_pair - exp_pair) / np.sqrt(np.maximum(var_pair, 1e-12)), 0.0)
    np.fill_diagonal(z_pair, 0.0)

    diff_chr = chroms[:, None] != chroms[None, :]
    if mid_cms is not None:
        far_same_chr = (~diff_chr) & (np.abs(mid_cms[:, None] - mid_cms[None, :]) >= min_same_chrom_cm)
        unlinked = diff_chr | far_same_chr
    else:
        unlinked = diff_chr

    adj = unlinked & (n_pair >= min_callable) & (k_pair >= min_joint) & (z_pair >= z_pair_min)
    if not adj.any():
        return []

    # Fast global k-core peel before hub enumeration: removes all degree-1 noise leaves in O(E)!
    active = np.ones(p, dtype=bool)
    if min_within_deg >= 2:
        while True:
            deg = (adj & active[:, None] & active[None, :]).sum(axis=1)
            drop = active & (deg < min_within_deg)
            if not drop.any():
                break
            active[drop] = False
        if int(active.sum()) < min_loci:
            return []
        adj = adj & active[:, None] & active[None, :]

    def _can_add(chosen: list[int], v: int) -> bool:
        cv = int(chroms[v])
        if mid_cms is None:
            return all(int(chroms[u]) != cv for u in chosen)
        cm_v = float(mid_cms[v])
        for u in chosen:
            if int(chroms[u]) == cv and abs(float(mid_cms[u]) - cm_v) < min_same_chrom_cm:
                return False
        return True

    def _prune_kcore(nodes: list[int]) -> list[int]:
        cur = list(nodes)
        if min_within_deg < 2:
            return cur
        while len(cur) >= min_loci:
            sub = adj[np.ix_(cur, cur)]
            degs = sub.sum(axis=1)
            if int(degs.min()) >= min_within_deg:
                return cur
            cur = [u for u, d in zip(cur, degs.tolist()) if d >= min_within_deg]
        return []

    def _is_feasible(chosen: Sequence[int]) -> bool:
        if len(chosen) < min_loci:
            return False
        chr_counts: dict[int, int] = defaultdict(int)
        for u in chosen:
            chr_counts[int(chroms[u])] += 1
        if len(chr_counts) < min_chroms:
            return False
        tot = len(chosen)
        n_rot_ok = sum(1 for cnt in chr_counts.values() if tot - cnt >= 4)
        return n_rot_ok >= 2

    def _jaccard_ok(cand_set: set[int], kept_sets: list[set[int]]) -> bool:
        for ks in kept_sets:
            inter = len(cand_set & ks)
            union = len(cand_set | ks)
            if union > 0 and (inter / union) >= jaccard_dedup:
                return False
        return True

    raw_candidates: list[tuple[float, tuple[int, ...]]] = []

    # 1. Compact connected components of the k-core graph
    visited = [False] * p
    for start in np.flatnonzero(active).tolist():
        if visited[start] or not adj[start].any():
            continue
        stack = [start]
        comp: list[int] = []
        while stack:
            u = stack.pop()
            if visited[u]:
                continue
            visited[u] = True
            comp.append(u)
            for v in np.flatnonzero(adj[u]).tolist():
                if not visited[v]:
                    stack.append(v)
        if min_loci <= len(comp) <= max_loci * 2:
            sub_z = np.maximum(z_pair[np.ix_(comp, comp)], 0.0).sum(axis=1)
            order = sorted(range(len(comp)), key=lambda idx: (-float(sub_z[idx]), comp[idx]))
            chosen: list[int] = []
            for idx in order:
                if len(chosen) >= max_loci:
                    break
                v = comp[idx]
                if _can_add(chosen, v):
                    chosen.append(v)
            chosen = _prune_kcore(chosen)
            if _is_feasible(chosen):
                sc_c = float(z_pair[np.ix_(chosen, chosen)].sum())
                raw_candidates.append((sc_c, tuple(sorted(chosen))))

    # 2. Overlapping triangle-supported hub ego neighborhoods (multiple memberships)
    xchrom_adj = adj & diff_chr
    hub_scores: list[tuple[int, float, int, int]] = []
    for u in np.flatnonzero(active).tolist():
        if not xchrom_adj[u].any():
            continue
        nbrs = np.flatnonzero(adj[u])
        if len(nbrs) < min_loci - 1:
            continue
        n_chr_nbr = len({int(chroms[u]), *(int(chroms[v]) for v in nbrs.tolist())})
        if n_chr_nbr < min_chroms:
            continue
        hub_scores.append((n_chr_nbr, float(z_pair[u, nbrs].sum()), -u, u))
    hub_scores.sort(reverse=True)

    for _, _, _, hub in hub_scores:
        nbrs = np.flatnonzero(adj[hub])
        # Prioritize neighbors that also share edges with other neighbors of `hub` (triangles!)
        tri_cnt = adj[np.ix_(nbrs, nbrs)].sum(axis=1)
        tri_nbrs = [int(nbrs[i]) for i in range(len(nbrs)) if int(tri_cnt[i]) >= 1] if min_within_deg >= 2 else nbrs.tolist()
        if len(tri_nbrs) < min_loci - 1:
            continue
        ranked_nbrs = sorted(tri_nbrs, key=lambda v: (-float(z_pair[hub, v]), v))
        chosen = [hub]
        for v in ranked_nbrs:
            if len(chosen) >= max_loci:
                break
            if _can_add(chosen, v):
                chosen.append(v)
        chosen = _prune_kcore(chosen)
        if _is_feasible(chosen):
            sc_h = float(z_pair[np.ix_(chosen, chosen)].sum())
            raw_candidates.append((sc_h, tuple(sorted(chosen))))

    raw_candidates.sort(key=lambda item: (-round(item[0], 6), item[1]))
    communities: list[tuple[int, ...]] = []
    kept_sets: list[set[int]] = []
    for _, comm in raw_candidates:
        if max_communities is not None and len(communities) >= max_communities:
            break
        cset = set(comm)
        if _jaccard_ok(cset, kept_sets):
            communities.append(comm)
            kept_sets.append(cset)
    return communities


# ---------------------------------------------------------------------------
# Scale 3 end-to-end blind discovery synthetic calibration
# ---------------------------------------------------------------------------

SCALE3_SYNTH_REGIMES: tuple[str, ...] = (
    "POS_S3_2chr_8loci",
    "POS_S3_3chr_9loci",
    "POS_S3_4chr_6loci",
    "POS_S3_6chr_6loci",
    "POS_S3_12chr_12loci",
    "NULL_S3_indep_assort",
    "NULL_S3_stable_core_xchrom",
    "NULL_S3_ancestry_shift_xchrom",
)


def align_rotations_by_discovery_carriers(
    carrier_disc: np.ndarray,
    vis_cols_a: Sequence[int],
    nom_a: BranchNomination,
    vis_cols_b: Sequence[int],
    nom_b: BranchNomination,
    *,
    min_corr: float = 0.40,
) -> tuple[bool, bool]:
    """Align two hidden-chromosome rotations with disjoint visible markers (2-chrom case) via W_start discovery.

    Uses ONLY `W_start` discovery carrier calls (zero test or hidden-target access). Computes
    visible-data branch posteriors `(p_a, p_b)` under `nom_a` and `nom_b` on the same discovery
    individuals and checks whether direct pairing `(A1-A2, B1-B2)` or swapped pairing `(A1-B2, B1-A2)`
    both exceed `min_corr` and beat the opposite orientation by >= 0.25.
    """
    col_a_pos = {int(c): i for i, c in enumerate(vis_cols_a)}
    col_b_pos = {int(c): i for i, c in enumerate(vis_cols_b)}
    idx_a = [col_a_pos[c] for c in nom_a.comp_cols if c in col_a_pos]
    idx_b = [col_b_pos[c] for c in nom_b.comp_cols if c in col_b_pos]
    if len(idx_a) != len(nom_a.comp_cols) or len(idx_b) != len(nom_b.comp_cols):
        return False, False
    sub_a = carrier_disc[:, [int(vis_cols_a[i]) for i in idx_a]]
    sub_b = carrier_disc[:, [int(vis_cols_b[i]) for i in idx_b]]
    ga, _ = two_copy_posterior(sub_a, nom_a.model_k2, nom_a.model_k2, mode="pseudohaploid")
    gb, _ = two_copy_posterior(sub_b, nom_b.model_k2, nom_b.model_k2, mode="pseudohaploid")
    pa1 = np.clip(ga[:, 1, :].sum(axis=1) + ga[:, :, 1].sum(axis=1) - ga[:, 1, 1], 0.0, 1.0)
    pb1 = np.clip(ga[:, 2, :].sum(axis=1) + ga[:, :, 2].sum(axis=1) - ga[:, 2, 2], 0.0, 1.0)
    pa2 = np.clip(gb[:, 1, :].sum(axis=1) + gb[:, :, 1].sum(axis=1) - gb[:, 1, 1], 0.0, 1.0)
    pb2 = np.clip(gb[:, 2, :].sum(axis=1) + gb[:, :, 2].sum(axis=1) - gb[:, 2, 2], 0.0, 1.0)

    def _corr(u: np.ndarray, v: np.ndarray) -> float:
        su, sv = float(u.std()), float(v.std())
        if su < 1e-8 or sv < 1e-8:
            return 0.0
        return float(np.corrcoef(u, v)[0, 1])

    dir_a, dir_b = _corr(pa1, pa2), _corr(pb1, pb2)
    swp_a, swp_b = _corr(pa1, pb2), _corr(pb1, pa2)
    dir_min, swp_min = min(dir_a, dir_b), min(swp_a, swp_b)
    if dir_min >= min_corr and dir_min >= swp_min + 0.25:
        return True, False
    if swp_min >= min_corr and swp_min >= dir_min + 0.25:
        return True, True
    return False, False


def simulate_scale3_end_to_end(
    regime: str,
    seed: int,
    *,
    n_distractors: int = 380,
    m_snps_per_locus: int = 6,
    pi_a: float = 0.15,
    pi_b: float = 0.15,
    n_boot: int = 100,
    error: float = ERROR_RATE,
) -> dict[str, Any]:
    """End-to-end blind Scale 3 discovery + calibration benchmark inside a noisy multi-chrom pool.

    Plants a cross-chromosome branched pattern (covering 2-4 chroms with multi-locus distant
    regions, 6-chrom core+extensions, and 12-chrom constellations) — or a matched null — inside
    a realistic `~400`-pattern multi-chromosome distractor pool at observed missingness and
    calendar sizes, then runs the ENTIRE blind per-fold community discovery -> whole-chromosome
    hiding -> cross-fold/rotation alignment -> early-calibration -> hidden-allele scoring pipeline
    from scratch with zero knowledge of planted column indices.
    """
    if regime not in SCALE3_SYNTH_REGIMES:
        raise ValueError(f"Unknown Scale 3 regime {regime!r}")
    rng = np.random.default_rng(seed)

    # Planted topology: list of (chrom, mid_cm, role in {"core", "ext_a", "ext_b"})
    planted_spec: list[tuple[int, float, str]]
    if regime == "POS_S3_2chr_8loci":
        planted_spec = [
            (1, 10.0, "core"), (1, 30.0, "core"), (1, 50.0, "ext_a"), (1, 70.0, "ext_b"),
            (2, 10.0, "core"), (2, 30.0, "core"), (2, 50.0, "ext_a"), (2, 70.0, "ext_b"),
        ]
    elif regime == "POS_S3_3chr_9loci":
        planted_spec = [
            (1, 15.0, "core"), (1, 45.0, "ext_a"), (1, 75.0, "ext_b"),
            (2, 15.0, "core"), (2, 45.0, "ext_a"), (2, 75.0, "ext_b"),
            (3, 15.0, "core"), (3, 45.0, "ext_a"), (3, 75.0, "ext_b"),
        ]
    elif regime == "POS_S3_4chr_6loci":
        planted_spec = [
            (1, 15.0, "core"), (1, 45.0, "ext_a"),
            (2, 15.0, "core"), (2, 45.0, "ext_b"),
            (3, 25.0, "ext_a"),
            (4, 25.0, "ext_b"),
        ]
    elif regime == "POS_S3_6chr_6loci":
        planted_spec = [
            (1, 20.0, "core"), (2, 20.0, "core"),
            (3, 20.0, "ext_a"), (4, 20.0, "ext_a"),
            (5, 20.0, "ext_b"), (6, 20.0, "ext_b"),
        ]
    elif regime == "POS_S3_12chr_12loci":
        planted_spec = [
            (1, 20.0, "core"), (2, 20.0, "core"), (3, 20.0, "core"), (4, 20.0, "core"),
            (5, 20.0, "ext_a"), (6, 20.0, "ext_a"), (7, 20.0, "ext_a"), (8, 20.0, "ext_a"),
            (9, 20.0, "ext_b"), (10, 20.0, "ext_b"), (11, 20.0, "ext_b"), (12, 20.0, "ext_b"),
        ]
    elif regime == "NULL_S3_stable_core_xchrom":
        planted_spec = [(c, 20.0, "core") for c in range(1, 7)]
    elif regime == "NULL_S3_ancestry_shift_xchrom":
        planted_spec = [(c, 20.0, "anc") for c in range(1, 13)]
    else:  # NULL_S3_indep_assort
        planted_spec = []

    n_planted = len(planted_spec)
    p_tot = n_planted + n_distractors

    # Build chromosome & genetic-map coordinates for all P patterns (planted + distractors)
    chroms = np.empty(p_tot, dtype=np.int64)
    mid_cms = np.empty(p_tot, dtype=np.float64)
    priors = np.full(p_tot, 0.04, dtype=np.float64)
    for i, (c, cm, _) in enumerate(planted_spec):
        chroms[i] = c
        mid_cms[i] = cm
        priors[i] = pi_a + pi_b if planted_spec[i][2] == "core" else pi_a
    for i in range(n_planted, p_tot):
        chroms[i] = int(rng.integers(1, 23))
        mid_cms[i] = float(rng.uniform(0.0, 140.0))
        priors[i] = float(rng.uniform(0.02, 0.12))

    # Shuffle column order so discovery has ZERO positional hint!
    col_perm = rng.permutation(p_tot)
    inv_perm = np.argsort(col_perm)
    chroms = chroms[col_perm]
    mid_cms = mid_cms[col_perm]
    priors = priors[col_perm]
    planted_cols = set(int(inv_perm[i]) for i in range(n_planted))
    role_by_col = {int(inv_perm[i]): planted_spec[i][2] for i in range(n_planted)}

    # Cohort geometry matching WestEurasia fit_only D=1000
    n_test_w = {"start": 86, "iv_0": 535, "end": 162}
    n_nt_w = {"start": 472, "iv_0": 1500, "end": 700}
    n_sites_w = {"start": 33, "iv_0": 94, "end": 35}
    cr_w = {"start": 0.72, "iv_0": 0.70, "end": 0.65}
    el_w = {"start": 0.0, "iv_0": 750.0, "end": 1500.0}
    req_wins = ("start", "iv_0", "end")
    d_cov = 13

    all_carrier_draws: list[np.ndarray] = []
    all_covs: list[np.ndarray] = []
    all_sites: list[np.ndarray] = []
    all_latent_z: list[np.ndarray] = []  # latent branch state (0=bg, 1=A, 2=B) per person

    cursor = 0
    site_off = 10
    cat_by_w: dict[str, np.ndarray] = {}
    fold_test_by_win: list[dict[str, np.ndarray]] = [{} for _ in range(5)]

    def _sim_pop(wname: str, n_ppl: int, n_sites: int) -> np.ndarray:
        nonlocal cursor, site_off
        probs = rng.dirichlet(np.full(max(n_sites, 1), 1.5))
        s_ids = site_off + rng.choice(max(n_sites, 1), size=n_ppl, p=probs)
        site_off += max(n_sites, 1) + 5
        cov = np.zeros((n_ppl, d_cov), dtype=np.float64)
        pc1_shift = {"start": -0.6, "iv_0": 0.0, "end": 0.7}[wname]
        cov[:, 0] = rng.normal(pc1_shift, 1.0, size=n_ppl)
        cov[:, 1:10] = rng.normal(0.0, 1.0, size=(n_ppl, 9))
        cov[:, 10] = (rng.random(n_ppl) < 0.30).astype(np.float64)
        cov[:, 11] = (rng.random(n_ppl) < 0.10).astype(np.float64)

        # Latent two-copy state per individual (0=bg, 1=C+A, 2=C+B)
        if regime.startswith("POS_"):
            p_st = np.array([1.0 - pi_a - pi_b, pi_a, pi_b], dtype=np.float64)
        elif regime == "NULL_S3_stable_core_xchrom":
            p_st = np.array([1.0 - (pi_a + pi_b), pi_a + pi_b, 0.0], dtype=np.float64)
        else:
            p_st = np.array([1.0, 0.0, 0.0], dtype=np.float64)
        c1 = rng.choice(3, size=n_ppl, p=p_st)
        c2 = rng.choice(3, size=n_ppl, p=p_st)
        has_a = (c1 == 1) | (c2 == 1)
        has_b = (c1 == 2) | (c2 == 2)
        has_core = has_a | has_b
        lat_z = np.where(has_a & has_b, 3, np.where(has_a, 1, np.where(has_b, 2, 0))).astype(np.int8)

        # Draw carrier matrix (N, P)
        base_q = np.broadcast_to(priors[None, :], (n_ppl, p_tot)).copy()
        # Add modest PC1-driven background drift to distractors (realistic population structure)
        dist_pc_slope = rng.normal(0.0, 0.015, size=p_tot)
        base_q = np.clip(base_q + cov[:, 0:1] * dist_pc_slope[None, :], 0.005, 0.45)

        for col_idx, role in role_by_col.items():
            if role == "core":
                base_q[:, col_idx] = np.where(has_core, 0.94, 0.02)
            elif role == "ext_a":
                base_q[:, col_idx] = np.where(has_a, 0.94, 0.02)
            elif role == "ext_b":
                base_q[:, col_idx] = np.where(has_b, 0.94, 0.02)
            elif role == "anc":
                base_q[:, col_idx] = np.clip(0.05 + 0.14 * np.clip(cov[:, 0] + 1.0, 0.0, 3.0), 0.01, 0.85)

        called = rng.random((n_ppl, p_tot)) < cr_w[wname]
        alleles = (rng.random((n_ppl, p_tot)) < base_q).astype(np.int8)
        draws = np.where(called, alleles, np.int8(-1))

        idxs = np.arange(cursor, cursor + n_ppl, dtype=np.int64)
        cursor += n_ppl
        all_carrier_draws.append(draws)
        all_covs.append(cov)
        all_sites.append(s_ids)
        all_latent_z.append(lat_z)
        return idxs

    for w in req_wins:
        cat_by_w[w] = _sim_pop(w, n_nt_w[w], max(20, n_sites_w[w] * 2))
    for w in req_wins:
        idxs_t = _sim_pop(w, n_test_w[w], n_sites_w[w])
        st_arr = all_sites[-1]
        uniq_s = np.unique(st_arr)
        s_to_f = {int(sv): i % 5 for i, sv in enumerate(uniq_s.tolist())}
        for f in range(5):
            mf = np.array([s_to_f[int(sv)] == f for sv in st_arr], dtype=bool)
            fold_test_by_win[f][w] = idxs_t[mf]

    carrier_all = np.vstack(all_carrier_draws)
    cov_all = np.vstack(all_covs)
    sites_all = np.concatenate(all_sites)
    lat_z_all = np.concatenate(all_latent_z)
    n_all = carrier_all.shape[0]

    # 5 fold-specific 2:1 catalog discovery:calibration splits on W_start
    start_cat = cat_by_w["start"]
    fold_disc_start: list[np.ndarray] = []
    fold_cal_start: list[np.ndarray] = []
    fold_nt_by_win: list[dict[str, np.ndarray]] = [dict(cat_by_w) for _ in range(5)]
    for _ in range(5):
        pm = rng.permutation(len(start_cat))
        nd = int(round(2 * len(start_cat) / 3))
        fold_disc_start.append(np.sort(start_cat[pm[:nd]]))
        fold_cal_start.append(np.sort(start_cat[pm[nd:]]))

    # Step 1 (BLIND PER-FOLD DISCOVERY): run discover_cross_chrom_communities inside EACH fold f!
    # Collect per-fold nominated splits keyed by hidden chromosome `c_hid`
    fold_noms_by_chid: dict[int, list[tuple[int, tuple[int, ...], BranchNomination]]] = defaultdict(list)
    planted_in_any_comm = False
    n_comms_tot = 0

    for f in range(5):
        d_rows = fold_disc_start[f]
        comms_f = discover_cross_chrom_communities(
            carrier_all[d_rows], chroms, mid_cms,
            z_pair_min=3.5, min_chroms=2, min_loci=5, max_loci=24, min_same_chrom_cm=10.0,
        )
        n_comms_tot += len(comms_f)
        for comm in comms_f:
            if planted_cols and len(planted_cols & set(comm)) >= min(len(planted_cols), 5):
                planted_in_any_comm = True
            # Full-community K=2 pre-gate strictly on W_start discovery fold f (preserves 100% recall
            # while avoiding ~15x wasted per-chrom rotations on unsplit ancestry blobs).
            full_d = carrier_all[np.ix_(d_rows, comm)]
            full_cmps = prescreen_visible_components(full_d, z_pair_min=2.5)
            if not full_cmps:
                continue
            full_noms = discover_two_branch_splits(
                full_d, list(comm), [float(mid_cms[u]) for u in comm], [float(priors[u]) for u in comm],
                z_pair_min=2.5, min_bic_gain=0.0, min_branch_chroms=4.0,
                precomputed_comps=full_cmps,
            )
            if not full_noms:
                continue
            comm_chroms = sorted({int(chroms[u]) for u in comm})
            for c_hid in comm_chroms:
                vis_cols = [u for u in comm if int(chroms[u]) != c_hid]
                if len(vis_cols) < 4:
                    continue
                vis_d = carrier_all[np.ix_(d_rows, vis_cols)]
                vis_cms = [float(mid_cms[u]) for u in vis_cols]
                vis_pf = [float(priors[u]) for u in vis_cols]
                cmps = prescreen_visible_components(vis_d, z_pair_min=2.5)
                if not cmps:
                    continue
                noms = discover_two_branch_splits(
                    vis_d, vis_cols, vis_cms, vis_pf,
                    z_pair_min=2.5, min_bic_gain=0.0, min_branch_chroms=4.0,
                    precomputed_comps=cmps,
                )
                if noms:
                    best_n = max(noms, key=lambda x: (x.bic_gain, len(x.comp_cols)))
                    fold_noms_by_chid[c_hid].append((f, comm, best_n))

    # Step 2: Align across >= 4/5 folds per hidden chrom, then across >= 2 hidden chroms!
    rot_fold_noms: dict[int, dict[int, tuple[tuple[int, ...], BranchNomination]]] = {}
    rot_canonical: dict[int, BranchNomination] = {}
    rot_fold_swaps: dict[int, dict[int, bool]] = {}

    for c_hid, entries in sorted(fold_noms_by_chid.items()):
        # Group best nomination per fold for this hidden chrom
        best_per_f: dict[int, tuple[tuple[int, ...], BranchNomination]] = {}
        for f, comm, nm in entries:
            if f not in best_per_f or nm.bic_gain > best_per_f[f][1].bic_gain:
                best_per_f[f] = (comm, nm)
        if len(best_per_f) < 4:
            continue
        rf = min(best_per_f)
        rn = best_per_f[rf][1]
        al = {rf: best_per_f[rf]}
        sws = {rf: False}
        for f, (comm, nm) in best_per_f.items():
            if f == rf:
                continue
            ok, sw = align_nomination_pair(rn, nm, require_common_ext=True)
            if ok:
                al[f] = (comm, nm)
                sws[f] = sw
        if len(al) >= 4:
            rot_fold_noms[c_hid] = al
            rot_canonical[c_hid] = rn
            rot_fold_swaps[c_hid] = sws

    best_group: list[tuple[int, bool]] = []
    alignment_mode = "shared_markers"
    for c_anc in sorted(rot_canonical):
        grp = [(c_anc, False)]
        for c_oth in sorted(rot_canonical):
            if c_oth != c_anc:
                ok, sw = align_nomination_pair(rot_canonical[c_anc], rot_canonical[c_oth], require_common_ext=True)
                if ok:
                    grp.append((c_oth, sw))
        if len(grp) > len(best_group):
            best_group = grp

    # 2-chromosome whole-chrom-hiding fallback: align disjoint visible chromosome sets strictly on W_start discovery
    if len(best_group) < 2 and len(rot_canonical) >= 2:
        c_list = sorted(rot_canonical)
        for i_a, c_anc in enumerate(c_list):
            grp = [(c_anc, False)]
            for c_oth in c_list[i_a + 1 :]:
                # Require compatible orientation across >= 4/5 discovery folds on W_start!
                common_fs = sorted(set(rot_fold_noms[c_anc]) & set(rot_fold_noms[c_oth]))
                if len(common_fs) < 4:
                    continue
                votes: list[bool] = []
                for f_v in common_fs:
                    comm_a, nm_a = rot_fold_noms[c_anc][f_v]
                    comm_b, nm_b = rot_fold_noms[c_oth][f_v]
                    vc_a = [u for u in comm_a if int(chroms[u]) != c_anc]
                    vc_b = [u for u in comm_b if int(chroms[u]) != c_oth]
                    ok_c, sw_c = align_rotations_by_discovery_carriers(
                        carrier_all[fold_disc_start[f_v]], vc_a, nm_a, vc_b, nm_b,
                    )
                    if ok_c:
                        votes.append(sw_c ^ bool(rot_fold_swaps[c_anc][f_v]) ^ bool(rot_fold_swaps[c_oth][f_v]))
                if len(votes) >= 4 and (sum(votes) == 0 or sum(votes) == len(votes)):
                    grp.append((c_oth, bool(votes[0])))
            if len(grp) > len(best_group):
                best_group = grp
                alignment_mode = "discovery_carrier_overlap_2chr"

    if len(best_group) < 2:
        return {
            "regime": regime,
            "seed": seed,
            "n_communities_proposed_5folds": n_comms_tot,
            "planted_in_any_community": planted_in_any_comm,
            "nominated_aligned": False,
            "planted_recovered": False,
            "all_adequate": False,
            "all_windows_positive": False,
            "boot_positive": False,
            "weaker_gain_last": None,
        }

    # Check if recovered split aligns with planted columns
    anc_nom = rot_canonical[best_group[0][0]]
    rec_cols = set(anc_nom.core_cols) | set(anc_nom.ext_a_cols) | set(anc_nom.ext_b_cols)
    planted_recovered = bool(planted_cols and len(rec_cols & planted_cols) >= 4)

    # Step 3: Generate directly observed hidden-chromosome SNP draws (`m_snps_per_locus` per hidden locus)
    # ONLY for hidden chromosomes in `best_group`!
    hid_snp_by_chid: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for c_hid, _ in best_group:
        # Find all loci on c_hid participating in the aligned community
        comm_rep = next(iter(rot_fold_noms[c_hid].values()))[0]
        hid_loci = [u for u in comm_rep if int(chroms[u]) == c_hid]
        mats = []
        pfs = []
        for u in hid_loci:
            role = role_by_col.get(u, "bg")
            q_mat = np.full((n_all, m_snps_per_locus), priors[u], dtype=np.float64)
            if role == "core":
                q_mat = np.where((lat_z_all >= 1)[:, None], 0.94, 0.02)
            elif role == "ext_a":
                q_mat = np.where(((lat_z_all == 1) | (lat_z_all == 3))[:, None], 0.94, 0.02)
            elif role == "ext_b":
                q_mat = np.where(((lat_z_all == 2) | (lat_z_all == 3))[:, None], 0.94, 0.02)
            elif role == "anc":
                q_mat = np.clip(0.05 + 0.14 * np.clip(cov_all[:, 0:1] + 1.0, 0.0, 3.0), 0.01, 0.85)
            cal_m = rng.random((n_all, m_snps_per_locus)) < 0.55
            al_m = (rng.random((n_all, m_snps_per_locus)) < (error + (1.0 - 2.0 * error) * q_mat)).astype(np.int8)
            mats.append(np.where(cal_m, al_m, np.int8(-1)))
            pfs.extend([float(priors[u])] * m_snps_per_locus)
        hid_snp_by_chid[c_hid] = (np.hstack(mats), np.array(pfs, dtype=np.float64))

    # Step 4: Early calibration & multi-window transfer across start, iv_0, end!
    cal_models: dict[tuple[int, int], CalibratedFiveModels] = {}
    for c_hid, _ in best_group:
        hd, hpf = hid_snp_by_chid[c_hid]
        hcms = np.full(hd.shape[1], 100.0, dtype=np.float64)
        for f, (comm, nm) in rot_fold_noms[c_hid].items():
            vis_cols = [u for u in comm if int(chroms[u]) != c_hid]
            cr = fold_cal_start[f]
            cal_models[(c_hid, f)] = fit_early_calibration_models(
                nm, carrier_all[np.ix_(cr, vis_cols)], hd[cr], cov_all[cr], hpf, hcms, cross_chrom=True,
            )

    win_scores: dict[str, Any] = {}
    for wname in req_wins:
        el = el_w[wname]
        frl = [fold_test_by_win[f][wname] for f in range(5) if len(fold_test_by_win[f][wname]) > 0]
        atr = np.concatenate(frl)
        rp = {int(r): i for i, r in enumerate(atr.tolist())}
        act_m = tuple(nm_m for nm_m in (*ALT_MODEL_NAMES, "M_branch") if not (nm_m == "M3_recomb" and el <= 0.0))
        lls = {nm_m: np.zeros(len(atr), dtype=np.float64) for nm_m in act_m}
        ob = np.zeros(len(atr), dtype=np.int64)
        pa = np.zeros(len(atr), dtype=np.float64)
        pb = np.zeros(len(atr), dtype=np.float64)
        pc = np.zeros(len(atr), dtype=np.float64)
        rc = np.zeros(len(atr), dtype=np.int64)

        for c_hid, rsw in best_group:
            hd, _ = hid_snp_by_chid[c_hid]
            for f, (comm, nm) in rot_fold_noms[c_hid].items():
                vis_cols = [u for u in comm if int(chroms[u]) != c_hid]
                tr = fold_test_by_win[f][wname]
                if len(tr) == 0:
                    continue
                ntr = fold_nt_by_win[f][wname]
                pr = predict_window_five_models(
                    nm, cal_models[(c_hid, f)],
                    carrier_all[np.ix_(ntr, vis_cols)],
                    carrier_all[np.ix_(tr, vis_cols)],
                    cov_all[tr], elapsed_yr=el,
                )
                fll, fno = per_family_log_probs(hd[tr], pr)
                sw = bool(rot_fold_swaps[c_hid][f]) ^ bool(rsw)
                gi = np.array([rp[int(x)] for x in tr.tolist()], dtype=np.int64)
                pa[gi] += pr["p_b_vis"] if sw else pr["p_a_vis"]
                pb[gi] += pr["p_a_vis"] if sw else pr["p_b_vis"]
                pc[gi] += pr["p_core_vis"]
                rc[gi] += 1
                pm = fno > 0
                if pm.any():
                    ob[gi[pm]] += fno[pm]
                    for nm_m in act_m:
                        lls[nm_m][gi[pm]] += fll[nm_m][pm] * fno[pm]
        flp = {nm_m: np.where(ob > 0, lls[nm_m] / np.maximum(ob, 1), np.nan) for nm_m in act_m}
        win_scores[wname] = score_window_branch_gains(
            sites_all[atr], flp, ob,
            np.where(rc > 0, pa / np.maximum(rc, 1), 0.0),
            np.where(rc > 0, pb / np.maximum(rc, 1), 0.0),
            np.where(rc > 0, pc / np.maximum(rc, 1), 0.0),
            n_boot=n_boot if wname == "end" else 0,
            boot_seed_token=f"s3e2e|{regime}|{seed}|{wname}",
        )

    all_ad = all(bool(win_scores[w].get("adequate")) for w in req_wins)
    all_pos = all_ad and all(
        (win_scores[w].get("core_gain") or -1.0) > 0.0 and (win_scores[w].get("weaker_gain") or -1.0) > 0.0
        for w in req_wins
    )
    en = win_scores["end"]
    boot_pos = all_ad and (en.get("ci_lo_95_a") or -1.0) > 0.0 and (en.get("ci_lo_95_b") or -1.0) > 0.0
    wg = en.get("weaker_gain") if all_ad else None
    return {
        "regime": regime,
        "seed": seed,
        "alignment_mode": alignment_mode,
        "n_communities_proposed_5folds": n_comms_tot,
        "planted_in_any_community": planted_in_any_comm,
        "nominated_aligned": True,
        "planted_recovered": planted_recovered,
        "all_adequate": all_ad,
        "all_windows_positive": all_pos,
        "boot_positive": boot_pos,
        "weaker_gain_last": wg,
    }
