"""Pure numerical models for single-chromosome close-kin sparsity repair (Module C).

Operates strictly on supplied NumPy arrays with zero I/O or study-specific pins:
- Exact diploid Mendelian Bayes for parental allele reconstruction from multiple sparse
  children (exchangeable, sibling-copy-state ordered, and co-parent-conditioned).
- Blind child-child copy-compatibility classification and flanking opposite-copy checks.
- Bayesian fusion of single-chromosome focal two-copy EM posteriors with close-kin draws.
- Component-clustered block bootstrap inference for paired model comparisons.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from .sampling import deterministic_seed

_EPS = 1e-6


def bernoulli_brier(pred: np.ndarray, truth: np.ndarray) -> np.ndarray:
    """Elementwise squared error for binary targets."""
    p = np.asarray(pred, dtype=np.float64)
    y = np.asarray(truth, dtype=np.float64)
    return (p - y) ** 2


def bernoulli_logloss(pred: np.ndarray, truth: np.ndarray, *, eps: float = _EPS) -> np.ndarray:
    """Elementwise negative log-likelihood for binary targets."""
    p = np.clip(np.asarray(pred, dtype=np.float64), eps, 1.0 - eps)
    y = np.asarray(truth, dtype=np.float64)
    return -(y * np.log(p) + (1.0 - y) * np.log(1.0 - p))


def exchangeable_parent_posterior(
    child_draws: np.ndarray,
    p_ref: np.ndarray,
    *,
    error: float = 0.005,
) -> tuple[np.ndarray, np.ndarray]:
    """Infer diploid parent genotype Z in {0, 1, 2} from exchangeable child single draws.

    Parameters
    ----------
    child_draws : (K, M) int8 array in {-1, 0, 1}
        Single-allele draws for K children across M markers (-1 = missing).
    p_ref : (M,) float64 array in (0, 1)
        Reference allele-1 frequencies.
    error : float
        Symmetric single-read genotyping error rate.

    Returns
    -------
    pred_draw : (M,) float64
        Posterior probability that a random pseudohaploid read from the parent equals 1.
    post_z : (3, M) float64
        Posterior over parental diploid genotype Z in {0, 1, 2}.
    """
    dr = np.asarray(child_draws, dtype=np.int8)
    if dr.ndim == 1:
        dr = dr[None, :]
    pf = np.clip(np.asarray(p_ref, dtype=np.float64), _EPS, 1.0 - _EPS)
    s = 1.0 - 2.0 * float(error)

    lp0 = 2.0 * np.log(1.0 - pf)
    lp1 = np.log(2.0) + np.log(pf) + np.log(1.0 - pf)
    lp2 = 2.0 * np.log(pf)

    # P(child draw = 1 | parent Z = z, random co-parent ~ pf)
    q0 = np.clip(error + s * (0.5 * pf), _EPS, 1.0 - _EPS)
    q1 = np.clip(error + s * (0.25 + 0.5 * pf), _EPS, 1.0 - _EPS)
    q2 = np.clip(error + s * (0.50 + 0.5 * pf), _EPS, 1.0 - _EPS)

    for k in range(dr.shape[0]):
        row = dr[k]
        i1 = row == 1
        i0 = row == 0
        lp0 = np.where(i1, lp0 + np.log(q0), np.where(i0, lp0 + np.log(1.0 - q0), lp0))
        lp1 = np.where(i1, lp1 + np.log(q1), np.where(i0, lp1 + np.log(1.0 - q1), lp1))
        lp2 = np.where(i1, lp2 + np.log(q2), np.where(i0, lp2 + np.log(1.0 - q2), lp2))

    stacked = np.stack([lp0, lp1, lp2], axis=0)
    stacked -= stacked.max(axis=0, keepdims=True)
    w = np.exp(stacked)
    w /= w.sum(axis=0, keepdims=True)
    # Expected single-draw probability from parent with symmetric read error
    raw_allele = 0.5 * w[1] + w[2]
    pred_draw = np.clip(error + s * raw_allele, _EPS, 1.0 - _EPS)
    return pred_draw, w


def classify_sibling_copy_groups(
    child_draws: np.ndarray,
    p_ref: np.ndarray,
    best_idx: int,
    *,
    min_shared: int = 5,
    compat_ratio: float = 0.65,
    coparent_draw: np.ndarray | None = None,
) -> list[str]:
    """Classify each child relative to `best_idx` strictly from child-child shared sites.

    Returns one label per child in `{"best", "same_copy", "opp_copy", "unknown"}`.
    When `coparent_draw` is supplied, sites where the co-parent is observed are included
    with standard IBS weighting; no focal-parent observations ever enter this check.
    """
    dr = np.asarray(child_draws, dtype=np.int8)
    pf = np.clip(np.asarray(p_ref, dtype=np.float64), _EPS, 1.0 - _EPS)
    k = dr.shape[0]
    best_row = dr[best_idx]
    best_ob = best_row >= 0
    labels: list[str] = []
    for j in range(k):
        if j == best_idx:
            labels.append("best")
            continue
        both = best_ob & (dr[j] >= 0)
        # If co-parent is observed, restrict to sites where sibling mismatch is most
        # informative when enough sites exist; otherwise use all shared sites.
        if coparent_draw is not None:
            cp = np.asarray(coparent_draw, dtype=np.int8)
            both_cp = both & (cp >= 0)
            if int(both_cp.sum()) >= max(min_shared, 10):
                # Under same focal-parent copy, siblings share >=1 allele and also share
                # the co-parent background; compare observed mismatch to HWE expectation.
                both_use = both
            else:
                both_use = both
        else:
            both_use = both
        if int(both_use.sum()) < min_shared:
            labels.append("unknown")
            continue
        obs_mm = float((best_row[both_use] != dr[j, both_use]).mean())
        exp_unrel = float((2.0 * pf[both_use] * (1.0 - pf[both_use])).mean())
        if obs_mm <= compat_ratio * max(exp_unrel, 0.05):
            labels.append("same_copy")
        else:
            labels.append("opp_copy")
    return labels


def copy_state_parent_posterior(
    child_draws: np.ndarray,
    copy_groups: list[str],
    p_ref: np.ndarray,
    *,
    error: float = 0.005,
    switch_prob: float = 0.15,
) -> tuple[np.ndarray, np.ndarray]:
    """Ordered parental chromosome-copy model (gA, gB) in {0, 1}^2 with soft copy assignment.

    Children labeled `"best"` or `"same_copy"` probe `gA` with probability `1 - switch_prob`;
    children labeled `"opp_copy"` probe `gB` with probability `1 - switch_prob`; `"unknown"`
    probes `gA` and `gB` equally.
    """
    dr = np.asarray(child_draws, dtype=np.int8)
    pf = np.clip(np.asarray(p_ref, dtype=np.float64), _EPS, 1.0 - _EPS)
    s = 1.0 - 2.0 * float(error)
    sp = float(switch_prob)
    kp = 1.0 - sp

    p0 = np.clip(error + s * (0.5 * pf), _EPS, 1.0 - _EPS)
    p1 = np.clip(error + s * (0.5 + 0.5 * pf), _EPS, 1.0 - _EPS)
    pu = np.clip(error + s * (0.25 + 0.5 * pf), _EPS, 1.0 - _EPS)

    # States: 0=(0,0), 1=(0,1), 2=(1,0), 3=(1,1)
    lp = np.stack([
        2.0 * np.log(1.0 - pf),
        np.log(1.0 - pf) + np.log(pf),
        np.log(pf) + np.log(1.0 - pf),
        2.0 * np.log(pf),
    ], axis=0)

    q_same = np.stack([p0, kp * p0 + sp * p1, kp * p1 + sp * p0, p1], axis=0)
    q_opp = np.stack([p0, kp * p1 + sp * p0, kp * p0 + sp * p1, p1], axis=0)
    q_unk = np.stack([p0, pu, pu, p1], axis=0)

    for j, grp in enumerate(copy_groups):
        row = dr[j]
        i1 = row == 1
        i0 = row == 0
        q = q_same if grp in ("best", "same_copy") else (q_opp if grp == "opp_copy" else q_unk)
        lp = np.where(i1[None, :], lp + np.log(q), np.where(i0[None, :], lp + np.log(1.0 - q), lp))

    lp -= lp.max(axis=0, keepdims=True)
    w = np.exp(lp)
    w /= w.sum(axis=0, keepdims=True)
    post_z = np.stack([w[0], w[1] + w[2], w[3]], axis=0)
    pred_draw = np.clip(error + s * (0.5 * post_z[1] + post_z[2]), _EPS, 1.0 - _EPS)
    return pred_draw, post_z


def coparent_conditioned_parent_posterior(
    child_draws: np.ndarray,
    coparent_draw: np.ndarray,
    p_ref: np.ndarray,
    *,
    copy_groups: list[str] | None = None,
    error: float = 0.005,
    switch_prob: float = 0.15,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact Mendelian diploid Bayes for focal parent conditioning on a recorded co-parent.

    Jointly tracks focal parent ordered copies `(gA, gB) in {0,1}^2` (4 states) and co-parent
    diploid genotype `Zv in {0,1,2}` (3 states) across all 12 joint states, updating with the
    co-parent's observed single draw and every child's observed draw. When `copy_groups` is
    None, all children are treated exchangeably (50/50 `gA`/`gB`).
    """
    dr = np.asarray(child_draws, dtype=np.int8)
    if dr.ndim == 1:
        dr = dr[None, :]
    cp = np.asarray(coparent_draw, dtype=np.int8)
    pf = np.clip(np.asarray(p_ref, dtype=np.float64), _EPS, 1.0 - _EPS)
    s = 1.0 - 2.0 * float(error)
    sp = float(switch_prob)
    kp = 1.0 - sp
    m = len(pf)

    # Prior over focal ordered copies (4, M) and co-parent diploid Zv (3, M)
    lp_u = np.stack([
        2.0 * np.log(1.0 - pf),
        np.log(1.0 - pf) + np.log(pf),
        np.log(pf) + np.log(1.0 - pf),
        2.0 * np.log(pf),
    ], axis=0)
    lp_v = np.stack([
        2.0 * np.log(1.0 - pf),
        np.log(2.0) + np.log(pf) + np.log(1.0 - pf),
        2.0 * np.log(pf),
    ], axis=0)

    # Update co-parent prior using co-parent's observed single draw
    q_cp = np.array([
        np.clip(error, _EPS, 1.0 - _EPS),
        0.5,
        np.clip(1.0 - error, _EPS, 1.0 - _EPS),
    ], dtype=np.float64)[:, None]
    cp1 = cp == 1
    cp0 = cp == 0
    lp_v = np.where(cp1[None, :], lp_v + np.log(q_cp), np.where(cp0[None, :], lp_v + np.log(1.0 - q_cp), lp_v))

    # Joint log-prior shape (4, 3, M)
    lp = lp_u[:, None, :] + lp_v[None, :, :]

    # Child allele-1 draw probability given focal allele g in {0, 1} and co-parent Zv in {0, 1, 2}:
    # P(c = 1 | g, zv) = error + s * (0.5*g + 0.25*zv)
    zv_vals = np.array([0.0, 1.0, 2.0], dtype=np.float64)
    p_g0 = np.clip(error + s * (0.25 * zv_vals), _EPS, 1.0 - _EPS)         # (3,)
    p_g1 = np.clip(error + s * (0.50 + 0.25 * zv_vals), _EPS, 1.0 - _EPS)  # (3,)
    p_gu = np.clip(error + s * (0.25 + 0.25 * zv_vals), _EPS, 1.0 - _EPS)  # (3,)

    # Emission tables shape (4, 3) for same_copy, opp_copy, and unknown/exchangeable
    q_same = np.stack([p_g0, kp * p_g0 + sp * p_g1, kp * p_g1 + sp * p_g0, p_g1], axis=0)
    q_opp = np.stack([p_g0, kp * p_g1 + sp * p_g0, kp * p_g0 + sp * p_g1, p_g1], axis=0)
    q_unk = np.stack([p_g0, p_gu, p_gu, p_g1], axis=0)

    groups = copy_groups if copy_groups is not None else ["unknown"] * dr.shape[0]
    for j, grp in enumerate(groups):
        row = dr[j]
        i1 = row == 1
        i0 = row == 0
        q = q_same if grp in ("best", "same_copy") else (q_opp if grp == "opp_copy" else q_unk)
        lq1 = np.log(q)[:, :, None]
        lq0 = np.log(1.0 - q)[:, :, None]
        lp = np.where(i1[None, None, :], lp + lq1, np.where(i0[None, None, :], lp + lq0, lp))

    flat = lp.reshape(12, m)
    flat -= flat.max(axis=0, keepdims=True)
    w = np.exp(flat)
    w /= w.sum(axis=0, keepdims=True)
    w_u = w.reshape(4, 3, m).sum(axis=1)  # marginalize co-parent Zv -> (4, M)
    post_z = np.stack([w_u[0], w_u[1] + w_u[2], w_u[3]], axis=0)
    pred_draw = np.clip(error + s * (0.5 * post_z[1] + post_z[2]), _EPS, 1.0 - _EPS)
    return pred_draw, post_z


def ordered_two_copy_parent_posterior(
    child_draws: np.ndarray,
    copy_groups: list[str] | None,
    p_ref: np.ndarray,
    *,
    coparent_draw: np.ndarray | None = None,
    error: float = 0.005,
    switch_prob: float = 0.05,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact Mendelian posterior over ordered parental copies `(gA, gB)` in `{0, 1}^2`.

    Returns `(pred_draw, post_z, post_ordered)` where `post_z` has shape `(3, M)` over
    diploid genotypes `Z in {0, 1, 2}` and `post_ordered` has shape `(4, M)` over
    `[(0,0), (0,1), (1,0), (1,1)]`. Anchor child (`"best"`) defines copy `gA` (`sp = 0`);
    `"same_copy"` and `"opp_copy"` siblings update `(gA, gB)` with block-level copy-switch
    allowance `switch_prob`. When `copy_groups` is None, all children are exchangeable so
    `(0,1)` and `(1,0)` remain symmetric (`phi = 0.5`).
    """
    dr = np.asarray(child_draws, dtype=np.int8)
    if dr.ndim == 1:
        dr = dr[None, :]
    pf = np.clip(np.asarray(p_ref, dtype=np.float64), _EPS, 1.0 - _EPS)
    s = 1.0 - 2.0 * float(error)
    sp = float(switch_prob)
    kp = 1.0 - sp
    m = len(pf)
    groups = copy_groups if copy_groups is not None else ["unknown"] * dr.shape[0]

    lp_u = np.stack([
        2.0 * np.log(1.0 - pf),
        np.log(1.0 - pf) + np.log(pf),
        np.log(pf) + np.log(1.0 - pf),
        2.0 * np.log(pf),
    ], axis=0)

    if coparent_draw is None:
        p0 = np.clip(error + s * (0.5 * pf), _EPS, 1.0 - _EPS)
        p1 = np.clip(error + s * (0.5 + 0.5 * pf), _EPS, 1.0 - _EPS)
        pu = np.clip(error + s * (0.25 + 0.5 * pf), _EPS, 1.0 - _EPS)
        q_best = np.stack([p0, p0, p1, p1], axis=0)
        q_same = np.stack([p0, kp * p0 + sp * p1, kp * p1 + sp * p0, p1], axis=0)
        q_opp = np.stack([p0, kp * p1 + sp * p0, kp * p0 + sp * p1, p1], axis=0)
        q_unk = np.stack([p0, pu, pu, p1], axis=0)
        lp = lp_u.copy()
        for j, grp in enumerate(groups):
            row = dr[j]
            i1 = row == 1
            i0 = row == 0
            q = q_best if grp == "best" else (q_same if grp == "same_copy" else (q_opp if grp == "opp_copy" else q_unk))
            lp = np.where(i1[None, :], lp + np.log(q), np.where(i0[None, :], lp + np.log(1.0 - q), lp))
        lp -= lp.max(axis=0, keepdims=True)
        w_u = np.exp(lp)
        w_u /= w_u.sum(axis=0, keepdims=True)
    else:
        cp = np.asarray(coparent_draw, dtype=np.int8)
        lp_v = np.stack([
            2.0 * np.log(1.0 - pf),
            np.log(2.0) + np.log(pf) + np.log(1.0 - pf),
            2.0 * np.log(pf),
        ], axis=0)
        q_cp = np.array([
            np.clip(error, _EPS, 1.0 - _EPS),
            0.5,
            np.clip(1.0 - error, _EPS, 1.0 - _EPS),
        ], dtype=np.float64)[:, None]
        cp1 = cp == 1
        cp0 = cp == 0
        lp_v = np.where(cp1[None, :], lp_v + np.log(q_cp), np.where(cp0[None, :], lp_v + np.log(1.0 - q_cp), lp_v))
        lp = lp_u[:, None, :] + lp_v[None, :, :]
        zv_vals = np.array([0.0, 1.0, 2.0], dtype=np.float64)
        p_g0 = np.clip(error + s * (0.25 * zv_vals), _EPS, 1.0 - _EPS)
        p_g1 = np.clip(error + s * (0.50 + 0.25 * zv_vals), _EPS, 1.0 - _EPS)
        p_gu = np.clip(error + s * (0.25 + 0.25 * zv_vals), _EPS, 1.0 - _EPS)
        q_best = np.stack([p_g0, p_g0, p_g1, p_g1], axis=0)
        q_same = np.stack([p_g0, kp * p_g0 + sp * p_g1, kp * p_g1 + sp * p_g0, p_g1], axis=0)
        q_opp = np.stack([p_g0, kp * p_g1 + sp * p_g0, kp * p_g0 + sp * p_g1, p_g1], axis=0)
        q_unk = np.stack([p_g0, p_gu, p_gu, p_g1], axis=0)
        for j, grp in enumerate(groups):
            row = dr[j]
            i1 = row == 1
            i0 = row == 0
            q = q_best if grp == "best" else (q_same if grp == "same_copy" else (q_opp if grp == "opp_copy" else q_unk))
            lq1 = np.log(q)[:, :, None]
            lq0 = np.log(1.0 - q)[:, :, None]
            lp = np.where(i1[None, None, :], lp + lq1, np.where(i0[None, None, :], lp + lq0, lp))
        flat = lp.reshape(12, m)
        flat -= flat.max(axis=0, keepdims=True)
        w = np.exp(flat)
        w /= w.sum(axis=0, keepdims=True)
        w_u = w.reshape(4, 3, m).sum(axis=1)

    post_z = np.stack([w_u[0], w_u[1] + w_u[2], w_u[3]], axis=0)
    pred_draw = np.clip(error + s * (0.5 * post_z[1] + post_z[2]), _EPS, 1.0 - _EPS)
    return pred_draw, post_z, w_u


def diploid_genotype_brier_3state(post_z: np.ndarray, true_dosage: np.ndarray) -> np.ndarray:
    """Multiclass Brier score across diploid genotype states `Z in {0, 1, 2}`."""
    pz = np.asarray(post_z, dtype=np.float64)
    y = np.asarray(true_dosage, dtype=np.int8)
    oh = np.stack([(y == 0).astype(np.float64), (y == 1).astype(np.float64), (y == 2).astype(np.float64)], axis=0)
    return ((pz - oh) ** 2).sum(axis=0)


def diploid_genotype_logloss_3state(post_z: np.ndarray, true_dosage: np.ndarray) -> np.ndarray:
    """Multiclass negative log-likelihood across diploid genotype states `Z in {0, 1, 2}`."""
    pz = np.clip(np.asarray(post_z, dtype=np.float64), _EPS, 1.0)
    y = np.asarray(true_dosage, dtype=np.int64)
    return -np.log(pz[y, np.arange(len(y))])


def diploid_het_brier(post_z: np.ndarray, true_dosage: np.ndarray) -> np.ndarray:
    """Binary Brier score for recovering parental heterozygotes (`Z == 1`)."""
    p_het = np.clip(np.asarray(post_z[1], dtype=np.float64), _EPS, 1.0 - _EPS)
    y_het = (np.asarray(true_dosage, dtype=np.int8) == 1).astype(np.float64)
    return (p_het - y_het) ** 2


def block_het_pair_phase_concordance(
    post_ordered: np.ndarray,
    true_g_a: np.ndarray,
    *,
    min_conf: float = 0.05,
) -> tuple[int, int]:
    """Label-invariant pairwise cis/trans phase concordance across true parental heterozygotes.

    Given `post_ordered` of shape `(4, H)` over `[(0,0), (0,1), (1,0), (1,1)]` restricted to
    `H` true parental heterozygous sites with known ordered ground-truth copy-A allele
    `true_g_a in {0, 1}`, computes `phi = P(1,0) / (P(0,1) + P(1,0))`, retains sites with
    `|phi - 0.5| >= min_conf`, and returns `(n_concordant_pairs, n_total_pairs)` checking
    whether `(phi[i] > 0.5) == (phi[j] > 0.5)` matches `true_g_a[i] == true_g_a[j]`.
    """
    po = np.asarray(post_ordered, dtype=np.float64)
    ga = np.asarray(true_g_a, dtype=np.int8)
    denom = np.maximum(po[1] + po[2], 1e-12)
    phi = po[2] / denom
    keep = np.abs(phi - 0.5) >= float(min_conf)
    n_k = int(keep.sum())
    if n_k < 2:
        return 0, 0
    pred_bit = (phi[keep] > 0.5).astype(np.int8)
    true_bit = ga[keep]
    # Concordant pair iff (pred_i == pred_j) == (true_i == true_j), equivalent to
    # (pred_i ^ true_i) == (pred_j ^ true_j) — computable in O(H) time!
    match_flag = int((pred_bit == true_bit).sum())
    mismatch_flag = n_k - match_flag
    n_total = n_k * (n_k - 1) // 2
    n_conc = match_flag * (match_flag - 1) // 2 + mismatch_flag * (mismatch_flag - 1) // 2
    return int(n_conc), int(n_total)


def flank_opposite_copy_check(
    focal_flank: np.ndarray,
    rel_flank: np.ndarray,
    p_flank: np.ndarray,
    *,
    min_shared: int = 10,
    max_mismatch_ratio: float = 0.75,
) -> dict[str, Any]:
    """Screen flanking transversions for excess mismatches indicating an opposite chromosome copy.

    Under single-copy IBD sharing (`k1 = 1`), expected single-draw mismatch between two relatives
    is `0.5 * 2 * p * (1 - p) = p * (1 - p)`, i.e. 50% of the unrelated expectation `2p(1-p)`.
    When observed mismatch exceeds `max_mismatch_ratio * expected_unrelated`, flag a conflict
    so copy-gated transfer abstains.
    """
    ff = np.asarray(focal_flank, dtype=np.int8)
    rf = np.asarray(rel_flank, dtype=np.int8)
    pf = np.clip(np.asarray(p_flank, dtype=np.float64), _EPS, 1.0 - _EPS)
    both = (ff >= 0) & (rf >= 0)
    n_shared = int(both.sum())
    if n_shared < min_shared:
        return {
            "compatible": True,
            "abstained": False,
            "tested": False,
            "n_shared": n_shared,
            "obs_mismatch": None,
            "exp_unrel_mismatch": None,
        }
    obs_mm = float((ff[both] != rf[both]).mean())
    exp_u = float((2.0 * pf[both] * (1.0 - pf[both])).mean())
    conflict = obs_mm > max_mismatch_ratio * max(exp_u, 0.05)
    return {
        "compatible": not conflict,
        "abstained": conflict,
        "tested": True,
        "n_shared": n_shared,
        "obs_mismatch": round(obs_mm, 5),
        "exp_unrel_mismatch": round(exp_u, 5),
    }


def combine_focal_em_and_kin(
    focal_site_prob: float,
    rel_draws: list[int] | np.ndarray,
    p_site: float,
    *,
    sharing_prob: float = 1.0,
    error: float = 0.005,
) -> float:
    """Combine a focal person's masked-site EM allele probability with close-kin single draws.

    Parameters
    ----------
    focal_site_prob : float
        Posterior probability P(focal random allele = 1) from the focal person's own remaining
        core markers under the frozen catalog two-copy model.
    rel_draws : sequence of int in {0, 1}
        Observed minor-allele single draws from one or more relatives at the masked site.
    p_site : float
        Reference minor-allele frequency at the masked site.
    sharing_prob : float
        Probability that the relative shares 1 chromosome copy with the focal individual at
        this locus (`1.0` for confirmed IBD-spanning or parent-child; `0.5` for unverified sib).
    """
    pf_s = float(np.clip(focal_site_prob, 1e-5, 1.0 - 1e-5))
    pj = float(np.clip(p_site, 1e-5, 1.0 - 1e-5))
    sh = float(np.clip(sharing_prob, 0.0, 1.0))
    s = 1.0 - 2.0 * float(error)

    l0 = 2.0 * np.log(1.0 - pf_s)
    l1 = np.log(2.0 * pf_s * (1.0 - pf_s))
    l2 = 2.0 * np.log(pf_s)

    # P(rel draw = 1 | focal Z = z) = sh * (z/4 + pj/2) + (1 - sh) * pj
    q0 = float(np.clip(error + s * (sh * (0.5 * pj) + (1.0 - sh) * pj), _EPS, 1.0 - _EPS))
    q1 = float(np.clip(error + s * (sh * (0.25 + 0.5 * pj) + (1.0 - sh) * pj), _EPS, 1.0 - _EPS))
    q2 = float(np.clip(error + s * (sh * (0.50 + 0.5 * pj) + (1.0 - sh) * pj), _EPS, 1.0 - _EPS))

    for rv in rel_draws:
        r = int(rv)
        if r == 1:
            l0 += np.log(q0)
            l1 += np.log(q1)
            l2 += np.log(q2)
        elif r == 0:
            l0 += np.log(1.0 - q0)
            l1 += np.log(1.0 - q1)
            l2 += np.log(1.0 - q2)

    mx = max(l0, l1, l2)
    w0, w1, w2 = np.exp(l0 - mx), np.exp(l1 - mx), np.exp(l2 - mx)
    raw = (0.5 * w1 + w2) / (w0 + w1 + w2)
    return float(np.clip(error + s * raw, _EPS, 1.0 - _EPS))


def component_cluster_bootstrap_diff(
    comp_stats: dict[int, tuple[float, float, int]],
    *,
    n_boot: int = 1000,
    seed_label: str = "kin_repair_boot",
) -> dict[str, Any]:
    """Component-equalized block bootstrap on paired loss differences `loss_A - loss_B`.

    `comp_stats` maps `comp_id -> (sum_loss_A, sum_loss_B, n_obs)` for components with
    `n_obs > 0`. Negative `diff` means model A has lower (better) loss than model B.
    """
    valid = [(cid, sa / n, sb / n, sa, sb, n) for cid, (sa, sb, n) in sorted(comp_stats.items()) if n > 0]
    g = len(valid)
    if g == 0:
        return {
            "n_components": 0,
            "n_obs_total": 0,
            "comp_eq_a": None,
            "comp_eq_b": None,
            "comp_eq_diff": None,
            "pooled_a": None,
            "pooled_b": None,
            "pooled_diff": None,
            "p_a_lt_b": None,
            "ci95": [None, None],
            "comp_wins_a": 0,
            "comp_losses_a": 0,
            "comp_ties": 0,
        }
    ma = np.array([x[1] for x in valid], dtype=np.float64)
    mb = np.array([x[2] for x in valid], dtype=np.float64)
    diffs = ma - mb
    obs_a = float(ma.mean())
    obs_b = float(mb.mean())
    obs_diff = float(diffs.mean())

    tot_n = int(sum(x[5] for x in valid))
    pool_a = float(sum(x[3] for x in valid) / tot_n)
    pool_b = float(sum(x[4] for x in valid) / tot_n)

    rng = np.random.default_rng(deterministic_seed(f"kin_repair_boot:{seed_label}"))
    idx = rng.integers(0, g, size=(n_boot, g))
    boot_diffs = diffs[idx].mean(axis=1)
    p_lt = float((1 + int((boot_diffs >= 0.0).sum())) / (n_boot + 1))
    lo, hi = np.percentile(boot_diffs, [2.5, 97.5])

    wins = int((diffs < -1e-12).sum())
    losses = int((diffs > 1e-12).sum())
    ties = g - wins - losses
    return {
        "n_components": g,
        "n_obs_total": tot_n,
        "comp_eq_a": round(obs_a, 6),
        "comp_eq_b": round(obs_b, 6),
        "comp_eq_diff": round(obs_diff, 6),
        "comp_eq_rel_pct": round(100.0 * obs_diff / max(obs_b, 1e-12), 3),
        "pooled_a": round(pool_a, 6),
        "pooled_b": round(pool_b, 6),
        "pooled_diff": round(pool_a - pool_b, 6),
        "pooled_rel_pct": round(100.0 * (pool_a - pool_b) / max(pool_b, 1e-12), 3),
        "p_a_lt_b": round(p_lt, 5),
        "ci95": [round(float(lo), 6), round(float(hi), 6)],
        "comp_wins_a": wins,
        "comp_losses_a": losses,
        "comp_ties": ties,
        "comp_win_frac": round(wins / g, 4),
    }
