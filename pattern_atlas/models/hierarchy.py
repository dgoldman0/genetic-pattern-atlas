"""Bidirectional, validation-gated fixed-point self-nesting hierarchy for multi-chromosome patterns.

Adapts Adaptive Kinship's recursive cross-validated subdivision principle into a symmetric
fixed-point DAG engine over multi-horizon pattern graphs. Each round alternates three
validation-gated operators strictly on `(catalog_train, catalog_valid)` until convergence:

1. Downward recursive subdivision (`subdivision`): proposes structural (pooled coupling) and
   temporal (early-to-late coupling change) splits on `catalog_train` via symmetrically
   normalized spectral projection + optimal weighted 1D two-means, admitting a split only when
   its rank-1 block contrast explains positive residual variance on independent `catalog_valid`
   nuclear families (`gain_valid >= min_gain`) and both children maintain internal cohesion on
   `catalog_valid`. Operates on roots, subdivision children, promoted shared cores, and
   upward-extended super-patterns alike.
2. Closed shared-core promotion (`shared_core`): computes Formal Concept Analysis (FCA) closed
   intersections (`|K| >= min_branch_loci`) shared by `>= 2` non-nested nodes, deduplicated
   across size tiers (large, medium, small) so intermediate splittable cores are not crowded
   out by small high-degree sets, and feeds promoted cores back into subsequent rounds.
3. Upward validated extension (`upward_extension`): from discovered subpatterns (subdivision
   children, shared cores, and compact roots), proposes competing-flank and horizon-specific
   enclosing super-patterns `S = K U F` on `catalog_train`, admitting `S` only when `F` is
   internally cohesive, couples strongly to `K`, and achieves positive out-of-sample predictive
   variance explained (`gain_valid >= min_gain`) on `catalog_valid`.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
import math
from typing import Any

import numpy as np

from .correlations import (
    CorrStats,
    block_signal,
    fisher_difference_z,
    between_block_correlations,
    pool_correlations,
    positive_carrier_count,
    weighted_correlation_stats,
)


MIN_BRANCH_LOCI = 4
MAX_DEPTH = 4
MAX_ROUNDS = 4
MIN_VALIDATION_GAIN = 0.05
MIN_CHILD_COHESION_Z = 1.5
MIN_UPWARD_FLANK_LOCI = 3
MIN_UPWARD_CROSS_Z = 2.0


@dataclass(frozen=True)
class PatternNode:
    """One independently addressable multi-chromosome pattern node in a self-nesting DAG."""

    node_id: str
    pat_cols: tuple[int, ...]
    pattern_ids: tuple[str, ...]
    chroms: tuple[int, ...]
    kind: str                         # "root" | "reference_seed" | "subdivision" | "shared_core" | "upward_extension"
    depth: int
    parent_ids: tuple[str, ...]
    split_axis: str | None = None     # "structural" | "temporal" | "competing_flank" | "horizon_H*" | None
    validation_gain: float | None = None
    cohesion_valid_z: float | None = None
    source_tag: str = ""
    discovery_round: int = 0


@dataclass(frozen=True)
class PatternHierarchyEdge:
    """Directed enclosing -> enclosed edge in the self-nesting pattern DAG."""

    parent_id: str
    child_id: str
    relation: str                     # "subdivision" | "shared_core_in" | "upward_extension"
    split_axis: str | None = None
    validation_gain: float | None = None
    discovery_round: int = 0


@dataclass(frozen=True)
class SplitTraceEntry:
    """Audit record for every attempted recursive downward split in the DAG."""

    node_id: str
    depth: int
    n_loci: int
    decision: str
    axis_chosen: str
    left_n: int
    right_n: int
    gain_valid: float
    left_cohesion_z: float
    right_cohesion_z: float
    round_idx: int = 0


@dataclass(frozen=True)
class UpwardTraceEntry:
    """Audit record for every attempted upward extension from a subpattern."""

    seed_node_id: str
    round_idx: int
    mode: str                         # "competing_flank" | "horizon_H0".."horizon_H4"
    decision: str
    core_n: int
    flank_n: int
    gain_valid: float
    cross_z_valid: float
    flank_z_valid: float
    admitted_node_id: str | None = None


@dataclass(frozen=True)
class RoundSummary:
    """Per-round convergence summary for the bidirectional fixed-point loop."""

    round_idx: int
    downward_splits: int
    shared_cores_promoted: int
    upward_extensions_admitted: int
    nodes_after: int
    edges_after: int


@dataclass(frozen=True)
class PatternHierarchyDAG:
    """Complete bidirectional self-nesting pattern DAG with provenance traces."""

    nodes: dict[str, PatternNode]
    edges: tuple[PatternHierarchyEdge, ...]
    trace: tuple[SplitTraceEntry, ...]
    upward_trace: tuple[UpwardTraceEntry, ...] = ()
    rounds: tuple[RoundSummary, ...] = ()


def pattern_node_id(chroms: tuple[int, ...], pattern_ids: tuple[str, ...]) -> str:
    """Deterministic content-addressed identifier for a distinct-chromosome pattern set."""
    canon = sorted(zip(chroms, pattern_ids, strict=True))
    payload = "|".join(f"{c}:{pid}" for c, pid in canon).encode("utf-8")
    return f"hpat_{sha256(payload).hexdigest()[:12]}"


def split_catalog_families_two_way(
    family_units: list[str],
    horizons: np.ndarray,
    regions: np.ndarray,
    *,
    seed_token: str = "hier-v1",
) -> tuple[np.ndarray, np.ndarray]:
    """Deterministically partition `catalog` rows 50/50 by `family_unit` with zero family overlap.

    Stratifies nuclear families by `(primary_horizon, primary_region)` so both `catalog_train`
    and `catalog_valid` receive balanced chronological and geographic coverage.
    """
    fam_to_rows: dict[str, list[int]] = {}
    for i, fu in enumerate(family_units):
        fam_to_rows.setdefault(fu, []).append(i)

    strata: dict[tuple[int, int], list[str]] = {}
    for fu, rows in fam_to_rows.items():
        h_key = int(min(horizons[r] for r in rows))
        r_key = int(regions[rows[0]])
        strata.setdefault((h_key, r_key), []).append(fu)

    train_rows: list[int] = []
    valid_rows: list[int] = []
    for skey in sorted(strata):
        fams = strata[skey]
        fams.sort(key=lambda fu: sha256(f"{seed_token}|{skey[0]}|{skey[1]}|{fu}".encode("utf-8")).hexdigest())
        for pos, fu in enumerate(fams):
            if pos % 2 == 0:
                train_rows.extend(fam_to_rows[fu])
            else:
                valid_rows.extend(fam_to_rows[fu])
    train_rows.sort()
    valid_rows.sort()
    return np.array(train_rows, dtype=np.int64), np.array(valid_rows, dtype=np.int64)


def two_means_1d(x: np.ndarray, w: np.ndarray) -> tuple[float, float] | None:
    """Optimal weighted 1D two-means with deterministic stable ordering (from Adaptive Kinship)."""
    order = np.argsort(x, kind="stable")
    xs = x[order]
    ws = w[order]
    a = np.cumsum(ws)
    b = np.cumsum(xs * ws)
    usable = np.diff(xs) > 1e-10
    if not np.any(usable):
        return None
    rem_a = np.maximum(a[-1] - a[:-1], 1e-10)
    loss_red = (b[:-1] ** 2) / np.maximum(a[:-1], 1e-10) + ((b[-1] - b[:-1]) ** 2) / rem_a
    k = int(np.argmax(np.where(usable, loss_red, -np.inf)))
    lo = float(b[k] / max(a[k], 1e-10))
    hi = float((b[-1] - b[k]) / max(a[-1] - a[k], 1e-10))
    return (lo, hi) if lo <= hi else (hi, lo)


def centered_affinity(value: np.ndarray, weight: np.ndarray, *, steps: int = 8) -> np.ndarray:
    """Remove symmetric additive row/column degree effects from a pairwise coupling matrix.

    Leaves zero diagonal and preserves positive excess coupling within blocks vs. negative
    deficit coupling between blocks, mirroring `adaptive_kinship.hierarchy._affinity`.
    """
    n = value.shape[0]
    w = np.array(weight, dtype=np.float64, copy=True)
    np.fill_diagonal(w, 0.0)
    w_tot = float(w.sum())
    if n < 2 or w_tot <= 1e-12:
        return np.zeros((n, n), dtype=np.float64)
    val = np.array(value, dtype=np.float64, copy=True)
    np.fill_diagonal(val, 0.0)
    den = np.maximum(w.sum(axis=1), 1e-12)
    base = np.full((n, n), float((w * val).sum() / w_tot), dtype=np.float64)
    for _ in range(steps):
        res = (val - base) * w
        offset = res.sum(axis=1) / den
        base += 0.65 * (offset[:, None] + offset[None, :])
    aff = val - base
    aff = 0.5 * (aff + aff.T)
    np.fill_diagonal(aff, 0.0)
    return aff


def ivw_pooled_matrices(
    zeta_mats: list[np.ndarray],
    w_mats: list[np.ndarray],
    epochs_idx: tuple[int, ...],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pool `(zeta, w)` matrices across `epochs_idx` via exact inverse-variance weighting."""
    w_sum = sum(w_mats[t] for t in epochs_idx)
    wz_sum = sum(w_mats[t] * zeta_mats[t] for t in epochs_idx)
    valid = w_sum > 0.0
    zeta_p = np.where(valid, wz_sum / np.where(valid, w_sum, 1.0), 0.0)
    z_p = np.where(valid, zeta_p * np.sqrt(np.where(valid, w_sum, 0.0)), 0.0)
    return zeta_p, w_sum, z_p


def mean_within_z(zeta: np.ndarray, w: np.ndarray, idxs: list[int] | tuple[int, ...]) -> float:
    """Mean cross-pair IVW Fisher-z score inside `idxs` (0.0 if < 2 items or unobserved)."""
    if len(idxs) < 2:
        return 0.0
    zs: list[float] = []
    for a, b in combinations(idxs, 2):
        wab = float(w[a, b])
        if wab > 0.0:
            zs.append(float(zeta[a, b]) * math.sqrt(wab))
    return float(np.mean(zs)) if zs else 0.0


def mean_cross_z(
    zeta: np.ndarray,
    w: np.ndarray,
    idxs_a: list[int] | tuple[int, ...],
    idxs_b: list[int] | tuple[int, ...],
) -> float:
    """Mean pairwise IVW Fisher-z score across two disjoint index sets."""
    if not idxs_a or not idxs_b:
        return 0.0
    zs: list[float] = []
    for a in idxs_a:
        for b in idxs_b:
            wab = float(w[a, b])
            if wab > 0.0:
                zs.append(float(zeta[a, b]) * math.sqrt(wab))
    return float(np.mean(zs)) if zs else 0.0


def _evaluate_axis_split(
    sub: np.ndarray,
    val_tr: np.ndarray,
    w_tr: np.ndarray,
    val_va: np.ndarray,
    w_va: np.ndarray,
    zeta_va_all: np.ndarray,
    w_va_all: np.ndarray,
    *,
    min_branch_loci: int,
    min_gain: float,
    min_child_z: float,
) -> tuple[str, tuple[list[int], list[int]] | None, float, float, float]:
    """Propose one spectral + 1D two-means split on train and validate on independent fold."""
    m = len(sub)
    ix = np.ix_(sub, sub)
    wt = np.array(w_tr[ix], dtype=np.float64, copy=True)
    qv = np.array(w_va[ix], dtype=np.float64, copy=True)
    np.fill_diagonal(wt, 0.0)
    np.fill_diagonal(qv, 0.0)
    if np.count_nonzero(wt > 0.0) < 2 * min_branch_loci or np.count_nonzero(qv > 0.0) < 2 * min_branch_loci:
        return "insufficient_validation", None, 0.0, 0.0, 0.0

    wt_scale = max(float(wt.max()), 1.0)
    qv_scale = max(float(qv.max()), 1.0)
    wt_n = wt / wt_scale
    qv_n = qv / qv_scale

    aff_tr = centered_affinity(val_tr[ix], wt_n)
    spread = np.sqrt(np.maximum(wt_n.sum(axis=1), 1e-6))
    mat = (wt_n * aff_tr) / (spread[:, None] * spread[None, :])
    mat = 0.5 * (mat + mat.T)
    eigvals, eigvecs = np.linalg.eigh(mat)
    top_eig = float(eigvals[-1])
    if top_eig <= 1e-9:
        return "no_signal", None, 0.0, 0.0, 0.0

    axis = eigvecs[:, -1] / spread
    if axis[int(np.argmax(np.abs(axis)))] < 0.0:
        axis = -axis
    node_w = np.maximum(wt_n.sum(axis=1), 1e-6)
    axis_var = float(np.average(axis * axis, weights=node_w))
    if axis_var <= 1e-12:
        return "no_contrast", None, 0.0, 0.0, 0.0
    axis = axis / math.sqrt(axis_var)

    centers = two_means_1d(axis, node_w)
    if centers is None:
        return "no_contrast", None, 0.0, 0.0, 0.0
    lo, hi = centers
    if hi - lo <= 1e-9:
        return "no_contrast", None, 0.0, 0.0, 0.0

    right_mask = axis >= 0.5 * (lo + hi)
    n_right = int(right_mask.sum())
    n_left = m - n_right
    if min(n_left, n_right) < min_branch_loci:
        return "small_branch", None, 0.0, 0.0, 0.0

    score = np.clip((axis - lo) / (hi - lo), 0.0, 1.0)
    centered_sc = score - float(np.average(score, weights=node_w))
    contrast = np.outer(centered_sc, centered_sc)
    np.fill_diagonal(contrast, 0.0)
    denom_amp = float((wt_n * contrast * contrast).sum())
    if denom_amp <= 1e-12:
        return "no_contrast", None, 0.0, 0.0, 0.0
    amplitude = max(0.0, float((wt_n * aff_tr * contrast).sum()) / denom_amp)
    if amplitude <= 1e-12:
        return "no_signal", None, 0.0, 0.0, 0.0

    target_va = centered_affinity(val_va[ix], qv_n)
    loss_null = float((qv_n * target_va * target_va).sum())
    if loss_null <= 1e-12:
        return "insufficient_validation", None, 0.0, 0.0, 0.0
    pred_va = amplitude * contrast
    loss_pred = float((qv_n * ((pred_va - target_va) ** 2)).sum())
    gain = 1.0 - loss_pred / loss_null

    left_nodes = [int(sub[i]) for i in range(m) if not right_mask[i]]
    right_nodes = [int(sub[i]) for i in range(m) if right_mask[i]]
    left_z = mean_within_z(zeta_va_all, w_va_all, left_nodes)
    right_z = mean_within_z(zeta_va_all, w_va_all, right_nodes)

    if gain < min_gain:
        return "no_validation_gain", None, float(gain), left_z, right_z
    if min(left_z, right_z) < min_child_z:
        return "weak_child_cohesion", None, float(gain), left_z, right_z
    return "split", (left_nodes, right_nodes), float(gain), left_z, right_z


def _propose_and_validate_upward_extension(
    core_idxs: tuple[int, ...],
    pat_chroms: np.ndarray,
    zeta_tr: np.ndarray,
    w_tr: np.ndarray,
    z_tr: np.ndarray,
    zeta_va: np.ndarray,
    w_va: np.ndarray,
    *,
    parent_flank_groups: list[tuple[int, ...]],
    existing_sets: list[set[int]],
    min_flank_loci: int,
    max_total_loci: int,
    min_attach_z: float,
    min_gain: float,
    min_flank_z: float,
    min_cross_z: float,
    jaccard_dedup: float,
    max_parent_flank_ratio: float = 0.60,
    require_branch_separation: bool = True,
) -> tuple[str, list[int] | None, float, float, float]:
    """Propose an upward enclosing extension `S = K U F` on `catalog_train` and gate on `catalog_valid`.

    Validation is symmetric with downward splitting: on `catalog_train`, fit a rank-1 step
    predictor distinguishing attached flank loci `F` from well-observed background loci across all
    unused chromosomes, then compute out-of-sample variance explained (`R^2`) on `catalog_valid`'s
    core-to-external coupling vector. When `parent_flank_groups` is non-empty and
    `require_branch_separation` is True, requires `F` to represent a genuinely distinct enclosing
    lineage rather than a correlated proxy-swap of an existing parent flank (`zeta_va(F, F_P) <=
    max_parent_flank_ratio * zeta_va(K, F)` for every existing parent flank `F_P`).
    """
    m_all = len(pat_chroms)
    core_set = set(core_idxs)
    core_chroms = {int(pat_chroms[i]) for i in core_idxs}
    core_arr = np.array(core_idxs, dtype=np.int64)
    excluded_idxs: set[int] = set()
    for grp in parent_flank_groups:
        excluded_idxs.update(grp)

    # Precompute IVW core-to-external coupling vectors on train (one slice sum)
    w_tr_k = w_tr[core_arr].sum(axis=0)
    wz_tr_k = (w_tr[core_arr] * zeta_tr[core_arr]).sum(axis=0)
    ok_tr = w_tr_k > 0.0
    zeta_tr_k = np.where(ok_tr, wz_tr_k / np.where(ok_tr, w_tr_k, 1.0), 0.0)
    mean_z_tr_k = z_tr[core_arr].mean(axis=0)

    # If branching away from existing parents, also compute train coupling to each existing parent flank
    blocked_cline = np.zeros(m_all, dtype=bool)
    if require_branch_separation and parent_flank_groups:
        for grp in parent_flank_groups:
            if not grp:
                continue
            g_arr = np.array(grp, dtype=np.int64)
            wg = w_tr[g_arr].sum(axis=0)
            okg = wg > 0.0
            zg_zeta = np.where(okg, (w_tr[g_arr] * zeta_tr[g_arr]).sum(axis=0) / np.where(okg, wg, 1.0), 0.0)
            # Block loci riding the same carrier cline as an existing parent flank
            blocked_cline |= (zeta_tr_k > 0.0) & (zg_zeta > max_parent_flank_ratio * zeta_tr_k)

    # Greedily attach unused chromosomes strictly on catalog_train
    cur = list(core_idxs)
    used_c = set(core_chroms)
    flank: list[int] = []
    while len(cur) < max_total_loci:
        mz_cur = z_tr[cur].mean(axis=0)
        best_j = -1
        best_val = -1e9
        for j in np.argsort(-mz_cur, kind="stable").tolist():
            if j in core_set or j in excluded_idxs or blocked_cline[j]:
                continue
            if int(pat_chroms[j]) in used_c:
                continue
            if float(mean_z_tr_k[j]) < min_attach_z:
                continue
            best_j = j
            best_val = float(mz_cur[j])
            break
        if best_j < 0 or best_val < min_attach_z:
            break
        cur.append(best_j)
        flank.append(best_j)
        used_c.add(int(pat_chroms[best_j]))

    if len(flank) < min_flank_loci:
        return "small_flank", None, 0.0, 0.0, 0.0

    cand_set = set(cur)
    if any(len(cand_set & ex) / max(len(cand_set | ex), 1) >= jaccard_dedup for ex in existing_sets):
        return "duplicate_existing", None, 0.0, 0.0, 0.0

    # Build deterministic comparison pool U = F U B strictly from catalog_train
    flank_set = set(flank)
    by_unused_chr: dict[int, list[int]] = {}
    for j in range(m_all):
        ch = int(pat_chroms[j])
        if ch in core_chroms or j in flank_set or j in excluded_idxs or blocked_cline[j]:
            continue
        if float(w_tr_k[j]) > 0.0:
            by_unused_chr.setdefault(ch, []).append(j)
    bg: list[int] = []
    for ch in sorted(by_unused_chr):
        cands_c = by_unused_chr[ch]
        cands_c.sort(key=lambda j: (-round(float(w_tr_k[j]), 6), j))
        bg.extend(cands_c[:2])
    if len(bg) < 2:
        for j in range(m_all):
            ch = int(pat_chroms[j])
            if ch not in core_chroms and j not in flank_set and float(w_tr_k[j]) > 0.0 and j not in bg:
                bg.append(j)
        bg.sort(key=lambda j: (-round(float(w_tr_k[j]), 6), j))
        bg = bg[:32]
    if len(bg) < 2:
        return "insufficient_validation", None, 0.0, 0.0, 0.0

    u_idxs = np.array(sorted(flank) + bg, dtype=np.int64)
    u_is_flank = np.array([1.0 if int(j) in flank_set else 0.0 for j in u_idxs], dtype=np.float64)

    # Fit rank-1 step predictor strictly on catalog_train
    wt_u = w_tr_k[u_idxs]
    yt_u = zeta_tr_k[u_idxs]
    if float(wt_u.sum()) <= 1e-12:
        return "insufficient_validation", None, 0.0, 0.0, 0.0
    wt_n = wt_u / max(float(wt_u.max()), 1.0)
    u_mean_tr = float(np.average(u_is_flank, weights=wt_n))
    u_ctr_tr = u_is_flank - u_mean_tr
    y_ctr_tr = yt_u - float(np.average(yt_u, weights=wt_n))
    denom_tr = float((wt_n * u_ctr_tr * u_ctr_tr).sum())
    if denom_tr <= 1e-12:
        return "insufficient_validation", None, 0.0, 0.0, 0.0
    amp_tr = max(0.0, float((wt_n * y_ctr_tr * u_ctr_tr).sum()) / denom_tr)
    if amp_tr <= 1e-12:
        return "no_validation_gain", None, 0.0, 0.0, 0.0

    # Score out-of-sample variance explained strictly on catalog_valid
    w_va_k = w_va[core_arr].sum(axis=0)
    wz_va_k = (w_va[core_arr] * zeta_va[core_arr]).sum(axis=0)
    wv_u = w_va_k[u_idxs]
    if int((wv_u > 0.0).sum()) < (min_flank_loci + 2):
        return "insufficient_validation", None, 0.0, 0.0, 0.0
    yv_u = np.where(wv_u > 0.0, wz_va_k[u_idxs] / np.where(wv_u > 0.0, wv_u, 1.0), 0.0)
    wv_n = wv_u / max(float(wv_u.max()), 1.0)
    y_ctr_va = yv_u - float(np.average(yv_u, weights=wv_n))
    u_ctr_va = u_is_flank - float(np.average(u_is_flank, weights=wv_n))
    loss_null = float((wv_n * y_ctr_va * y_ctr_va).sum())
    if loss_null <= 1e-12:
        return "insufficient_validation", None, 0.0, 0.0, 0.0
    pred_va = amp_tr * u_ctr_va
    loss_pred = float((wv_n * ((pred_va - y_ctr_va) ** 2)).sum())
    gain = 1.0 - loss_pred / loss_null

    flank_z_va = mean_within_z(zeta_va, w_va, flank)
    cross_z_va = mean_cross_z(zeta_va, w_va, core_idxs, flank)

    if cross_z_va < min_cross_z:
        return "weak_cross_coupling", None, float(gain), float(cross_z_va), float(flank_z_va)
    if flank_z_va < min_flank_z:
        return "weak_flank_cohesion", None, float(gain), float(cross_z_va), float(flank_z_va)
    if gain < min_gain:
        return "no_validation_gain", None, float(gain), float(cross_z_va), float(flank_z_va)

    # Branch separation check on catalog_valid: reject proxy-swap clones of existing parent flanks
    if require_branch_separation and parent_flank_groups:
        flank_arr = np.array(flank, dtype=np.int64)
        wkf = w_va[np.ix_(core_arr, flank_arr)]
        w_kf_sum = float(wkf.sum())
        zeta_kf_va = float((wkf * zeta_va[np.ix_(core_arr, flank_arr)]).sum()) / max(w_kf_sum, 1e-12)
        for grp in parent_flank_groups:
            if not grp:
                continue
            g_arr = np.array(grp, dtype=np.int64)
            wgf = w_va[np.ix_(g_arr, flank_arr)]
            w_gf_sum = float(wgf.sum())
            if w_gf_sum <= 0.0:
                continue
            zeta_gf_va = float((wgf * zeta_va[np.ix_(g_arr, flank_arr)]).sum()) / w_gf_sum
            if zeta_kf_va > 0.0 and zeta_gf_va > max_parent_flank_ratio * zeta_kf_va:
                return "redundant_parent_cline", None, float(gain), float(cross_z_va), float(flank_z_va)

    return "admitted", sorted(cur), float(gain), float(cross_z_va), float(flank_z_va)


def nominate_unbounded_roots(
    pat_cols: np.ndarray,
    pat_chroms: np.ndarray,
    z_mats_tr: list[np.ndarray],
    *,
    min_root_loci: int = 4,
    max_root_loci: int = 22,
    min_attach_z: float = 2.0,
    max_per_horizon: int = 4,
    max_pooled: int = 6,
    jaccard_dedup: float = 0.85,
) -> list[tuple[str, list[int]]]:
    """Nominate distinct-chromosome root super-patterns up to 22 autosomes on `catalog_train`.

    Unlike fixed-C (`C = 12/16`) baskets, each community grows up to all 22 autosomes as long
    as the next highest-coupled unused chromosome maintains mean `z >= min_attach_z`.
    """
    m = len(pat_cols)
    if m < min_root_loci:
        return []
    z_max_all = np.maximum.reduce(z_mats_tr)
    z_mean_all = sum(z_mats_tr) / float(len(z_mats_tr))

    def _grow(z_mat: np.ndarray, start_node: int) -> tuple[list[int], float]:
        clq = [start_node]
        used_c = {int(pat_chroms[start_node])}
        while len(clq) < max_root_loci:
            mz = z_mat[clq].mean(axis=0)
            best_j = -1
            best_val = -1e9
            for j in np.argsort(-mz, kind="stable").tolist():
                if int(pat_chroms[j]) in used_c:
                    continue
                best_j = j
                best_val = float(mz[j])
                break
            if best_j < 0 or best_val < min_attach_z:
                break
            clq.append(best_j)
            used_c.add(int(pat_chroms[best_j]))
        if len(clq) < min_root_loci:
            return clq, 0.0
        sub = z_mat[np.ix_(clq, clq)]
        iu = np.triu_indices(len(clq), k=1)
        return clq, float(sub[iu].mean())

    raw: list[tuple[float, str, list[int]]] = []
    deg_pool = np.maximum(0.0, z_mean_all - min_attach_z).sum(axis=1)
    used_p: set[int] = set()
    got_p = 0
    for u in np.argsort(-deg_pool, kind="stable").tolist()[:80]:
        if u in used_p or float(deg_pool[u]) < min_attach_z:
            continue
        clq, sc = _grow(z_mean_all, u)
        if len(clq) >= min_root_loci:
            used_p.update(clq[:4])
            raw.append((sc + 0.5, "root_pooled", clq))
            got_p += 1
        if got_p >= max_pooled:
            break

    for t, zt in enumerate(z_mats_tr):
        deg = np.maximum(0.0, zt - min_attach_z).sum(axis=1)
        used_t: set[int] = set()
        got_t = 0
        for u in np.argsort(-deg, kind="stable").tolist()[:80]:
            if u in used_t or float(deg[u]) < min_attach_z:
                continue
            clq, sc = _grow(zt, u)
            if len(clq) >= min_root_loci:
                used_t.update(clq[:4])
                clq_ext = list(clq)
                used_c = {int(pat_chroms[i]) for i in clq_ext}
                while len(clq_ext) < max_root_loci:
                    mz_all = z_max_all[clq_ext].mean(axis=0)
                    best_j = -1
                    best_v = -1e9
                    for j in np.argsort(-mz_all, kind="stable").tolist():
                        if int(pat_chroms[j]) in used_c:
                            continue
                        best_j = j
                        best_v = float(mz_all[j])
                        break
                    if best_j < 0 or best_v < (min_attach_z + 0.5):
                        break
                    clq_ext.append(best_j)
                    used_c.add(int(pat_chroms[best_j]))
                raw.append((sc, f"root_H{t}", clq_ext))
                got_t += 1
            if got_t >= max_per_horizon:
                break

    raw.sort(key=lambda x: (-round(x[0], 6), x[1], tuple(sorted(x[2]))))
    kept: list[tuple[str, list[int]]] = []
    kept_sets: list[set[int]] = []
    for _, tag, local_idxs in raw:
        s = set(local_idxs)
        if any(len(s & prev) / max(len(s | prev), 1) >= jaccard_dedup for prev in kept_sets):
            continue
        kept_sets.append(s)
        kept.append((tag, sorted(local_idxs)))
    return kept


def build_self_nesting_dag(
    pat_cols: np.ndarray,
    pattern_ids: list[str],
    pat_chroms: np.ndarray,
    zeta_tr_by_h: list[np.ndarray],
    w_tr_by_h: list[np.ndarray],
    zeta_va_by_h: list[np.ndarray],
    w_va_by_h: list[np.ndarray],
    root_specs: list[tuple[str, list[int]]],
    *,
    min_branch_loci: int = MIN_BRANCH_LOCI,
    max_depth: int = MAX_DEPTH,
    max_rounds: int = MAX_ROUNDS,
    min_gain: float = MIN_VALIDATION_GAIN,
    min_child_z: float = MIN_CHILD_COHESION_Z,
    promote_shared_cores: bool = True,
    max_shared_cores: int = 32,
    max_shared_cores_per_round: int = 12,
    enable_upward_extension: bool = True,
    max_upward_extensions: int = 24,
    max_upward_per_round: int = 12,
    min_upward_flank_loci: int = MIN_UPWARD_FLANK_LOCI,
    min_upward_attach_z: float = 2.0,
    min_upward_cross_z: float = MIN_UPWARD_CROSS_Z,
    jaccard_dedup: float = 0.85,
) -> PatternHierarchyDAG:
    """Build a bidirectional fixed-point self-nesting DAG strictly from `(catalog_train, catalog_valid)`.

    Alternates three validation-gated operators across rounds until fixed-point convergence
    (zero new nodes admitted) or `max_rounds`:
      1. Downward recursive subdivision on all unexpanded nodes (including promoted shared cores
         and newly discovered upward extensions).
      2. FCA-closed, size-stratified shared-core promotion across all non-nested DAG nodes,
         feeding promoted cores back into subsequent rounds.
      3. Upward validated extension (`competing_flank` and horizon-specific) from discovered
         subpatterns, feeding admitted enclosing super-patterns back into subsequent rounds.
    """
    n_h = len(zeta_tr_by_h)
    all_h = tuple(range(n_h))
    early_h = (0, 1)
    late_h = tuple(range(2, n_h))

    zeta_tr_all, w_tr_all, z_tr_all = ivw_pooled_matrices(zeta_tr_by_h, w_tr_by_h, all_h)
    zeta_va_all, w_va_all, _ = ivw_pooled_matrices(zeta_va_by_h, w_va_by_h, all_h)
    z_tr_by_h = [
        np.where(w_tr_by_h[t] > 0.0, zeta_tr_by_h[t] * np.sqrt(np.maximum(w_tr_by_h[t], 0.0)), 0.0)
        for t in range(n_h)
    ]
    zeta_tr_e, w_tr_e, _ = ivw_pooled_matrices(zeta_tr_by_h, w_tr_by_h, early_h)
    zeta_tr_l, w_tr_l, _ = ivw_pooled_matrices(zeta_tr_by_h, w_tr_by_h, late_h)
    zeta_va_e, w_va_e, _ = ivw_pooled_matrices(zeta_va_by_h, w_va_by_h, early_h)
    zeta_va_l, w_va_l, _ = ivw_pooled_matrices(zeta_va_by_h, w_va_by_h, late_h)

    ok_tr_t = (w_tr_e > 0.0) & (w_tr_l > 0.0)
    w_tr_diff = np.where(ok_tr_t, (w_tr_e * w_tr_l) / np.where(ok_tr_t, w_tr_e + w_tr_l, 1.0), 0.0)
    d_tr_temp = np.where(ok_tr_t, zeta_tr_l - zeta_tr_e, 0.0)

    ok_va_t = (w_va_e > 0.0) & (w_va_l > 0.0)
    w_va_diff = np.where(ok_va_t, (w_va_e * w_va_l) / np.where(ok_va_t, w_va_e + w_va_l, 1.0), 0.0)
    d_va_temp = np.where(ok_va_t, zeta_va_l - zeta_va_e, 0.0)

    nodes: dict[str, PatternNode] = {}
    node_local_idxs: dict[str, tuple[int, ...]] = {}
    edges_set: set[tuple[str, str, str]] = set()
    edges: list[PatternHierarchyEdge] = []
    trace: list[SplitTraceEntry] = []
    upward_trace: list[UpwardTraceEntry] = []
    rounds: list[RoundSummary] = []

    def _add_parent_link(child_id: str, parent_id: str) -> None:
        if parent_id == child_id or parent_id in nodes[child_id].parent_ids:
            return
        old = nodes[child_id]
        nodes[child_id] = PatternNode(
            node_id=old.node_id,
            pat_cols=old.pat_cols,
            pattern_ids=old.pattern_ids,
            chroms=old.chroms,
            kind=old.kind,
            depth=old.depth,
            parent_ids=tuple(sorted(set(old.parent_ids) | {parent_id})),
            split_axis=old.split_axis,
            validation_gain=old.validation_gain,
            cohesion_valid_z=old.cohesion_valid_z,
            source_tag=old.source_tag,
            discovery_round=old.discovery_round,
        )

    def _register_node(
        local_idxs: list[int] | tuple[int, ...],
        *,
        kind: str,
        depth: int,
        parent_id: str | None = None,
        split_axis: str | None = None,
        val_gain: float | None = None,
        source_tag: str = "",
        discovery_round: int = 0,
    ) -> tuple[str, bool]:
        ordered = tuple(sorted(set(int(i) for i in local_idxs), key=lambda i: (int(pat_chroms[i]), pattern_ids[i])))
        pcols = tuple(int(pat_cols[i]) for i in ordered)
        pids = tuple(pattern_ids[i] for i in ordered)
        chs = tuple(int(pat_chroms[i]) for i in ordered)
        nid = pattern_node_id(chs, pids)
        is_new = nid not in nodes
        if is_new:
            coh_v = round(mean_within_z(zeta_va_all, w_va_all, ordered), 4)
            nodes[nid] = PatternNode(
                node_id=nid,
                pat_cols=pcols,
                pattern_ids=pids,
                chroms=chs,
                kind=kind,
                depth=depth,
                parent_ids=(parent_id,) if parent_id is not None else (),
                split_axis=split_axis,
                validation_gain=None if val_gain is None else round(float(val_gain), 5),
                cohesion_valid_z=coh_v,
                source_tag=source_tag,
                discovery_round=discovery_round,
            )
            node_local_idxs[nid] = ordered
        elif parent_id is not None:
            _add_parent_link(nid, parent_id)
        return nid, is_new

    def _add_edge(
        parent_id: str,
        child_id: str,
        relation: str,
        split_axis: str | None = None,
        val_gain: float | None = None,
        discovery_round: int = 0,
    ) -> None:
        if parent_id == child_id:
            return
        ek = (parent_id, child_id, relation)
        if ek not in edges_set:
            edges_set.add(ek)
            edges.append(PatternHierarchyEdge(
                parent_id, child_id, relation, split_axis,
                None if val_gain is None else round(float(val_gain), 5),
                discovery_round,
            ))
        _add_parent_link(child_id, parent_id)

    pending_down: list[str] = []
    downward_expanded: set[str] = set()
    upward_expanded: set[str] = set()
    total_cores_promoted = 0
    total_upward_admitted = 0

    for tag, local_idxs in root_specs:
        kind = "reference_seed" if tag.startswith("seed_") else "root"
        nid, is_new = _register_node(local_idxs, kind=kind, depth=0, source_tag=tag, discovery_round=0)
        if is_new:
            pending_down.append(nid)

    # Fixed-point bidirectional discovery loop
    for round_idx in range(max_rounds):
        r_splits = 0
        r_cores = 0
        r_upward = 0

        # Operator 1: Downward recursive subdivision across all currently unexpanded nodes
        while pending_down:
            nid = pending_down.pop(0)
            if nid in downward_expanded:
                continue
            downward_expanded.add(nid)
            node = nodes[nid]
            sub = np.array(node_local_idxs[nid], dtype=np.int64)
            m = len(sub)
            if node.depth >= max_depth:
                trace.append(SplitTraceEntry(nid, node.depth, m, "depth_limit", "none", 0, 0, 0.0, 0.0, 0.0, round_idx))
                continue
            if m < 2 * min_branch_loci:
                trace.append(SplitTraceEntry(nid, node.depth, m, "insufficient_loci", "none", 0, 0, 0.0, 0.0, 0.0, round_idx))
                continue

            res_struct = _evaluate_axis_split(
                sub, zeta_tr_all, w_tr_all, zeta_va_all, w_va_all, zeta_va_all, w_va_all,
                min_branch_loci=min_branch_loci, min_gain=min_gain, min_child_z=min_child_z,
            )
            res_temp = _evaluate_axis_split(
                sub, d_tr_temp, w_tr_diff, d_va_temp, w_va_diff, zeta_va_all, w_va_all,
                min_branch_loci=min_branch_loci, min_gain=min_gain, min_child_z=min_child_z,
            )

            cands = [("structural", res_struct), ("temporal", res_temp)]
            valid_splits = [(ax, r) for ax, r in cands if r[0] == "split" and r[1] is not None]
            if valid_splits:
                valid_splits.sort(key=lambda x: (-round(x[1][2], 6), 0 if x[0] == "structural" else 1))
                chosen_ax, (_, split_pair, gain_v, lz, rz) = valid_splits[0]
                assert split_pair is not None
                left_l, right_l = split_pair
                r_splits += 1
                trace.append(SplitTraceEntry(
                    nid, node.depth, m, "split", chosen_ax, len(left_l), len(right_l),
                    round(gain_v, 5), round(lz, 3), round(rz, 3), round_idx,
                ))
                for side_tag, child_idxs in (("L", left_l), ("R", right_l)):
                    cid, c_new = _register_node(
                        child_idxs,
                        kind="subdivision",
                        depth=node.depth + 1,
                        parent_id=nid,
                        split_axis=chosen_ax,
                        val_gain=gain_v,
                        source_tag=f"{nid}:{chosen_ax}:{side_tag}",
                        discovery_round=round_idx,
                    )
                    _add_edge(nid, cid, "subdivision", chosen_ax, gain_v, round_idx)
                    if c_new:
                        pending_down.append(cid)
            else:
                best_fail = max(cands, key=lambda x: x[1][2])
                ax_f, (dec_f, _, gain_f, lz_f, rz_f) = best_fail
                trace.append(SplitTraceEntry(
                    nid, node.depth, m, dec_f, ax_f, 0, 0,
                    round(gain_f, 5), round(lz_f, 3), round(rz_f, 3), round_idx,
                ))

        # Operator 2: FCA-closed, size-stratified shared-core promotion
        if promote_shared_cores and len(nodes) >= 2:
            existing_ids = sorted(nodes.keys())
            node_sets = {nid: set(node_local_idxs[nid]) for nid in existing_ids}
            set_to_nid = {frozenset(s): nid for nid, s in node_sets.items()}

            raw_inters: set[frozenset[int]] = set()
            for i in range(len(existing_ids)):
                sa = node_sets[existing_ids[i]]
                for j in range(i + 1, len(existing_ids)):
                    sb = node_sets[existing_ids[j]]
                    if sa <= sb or sb <= sa:
                        continue
                    inter = sa & sb
                    if len(inter) >= min_branch_loci:
                        raw_inters.add(frozenset(inter))

            # Compute exact FCA closures: maximal intersection of every strict enclosing parent set
            closed_map: dict[tuple[int, ...], list[str]] = {}
            for inter in sorted(raw_inters, key=lambda s: (-len(s), tuple(sorted(s)))):
                enclosing = sorted(nid for nid in existing_ids if inter < node_sets[nid])
                if len(enclosing) < 2:
                    continue
                closed_set = set.intersection(*(node_sets[p] for p in enclosing))
                if len(closed_set) < min_branch_loci:
                    continue
                c_tuple = tuple(sorted(closed_set))
                if c_tuple not in closed_map:
                    closed_map[c_tuple] = enclosing

            # Back-link already-registered nodes & collect genuinely new closed-core candidates
            # Partition new closed cores by size tier so intermediate splittable cores are never starved
            strata_buckets: dict[str, list[tuple[float, int, float, tuple[int, ...], list[str]]]] = {
                "large": [],   # |K| >= 12 (splittable super-cores)
                "medium": [],  # 8 <= |K| <= 11 (splittable intermediate cores)
                "small": [],   # 4 <= |K| <= 7 (compact shared cores)
            }
            def _is_redundant_core(c_set: set[int], c_enclosing_n: int, existing_items: list[tuple[set[int], str, int]]) -> bool:
                """Deduplicate non-nested near-clones at Jaccard >= jaccard_dedup, while preserving
                strictly nested FCA closed cores that gain enclosing parents (e.g., 6-chr 4-parent
                core nested inside a 7-chr 3-parent core)."""
                for ex_set, ex_kind, ex_encl_n in existing_items:
                    if c_set == ex_set:
                        return True
                    if c_set < ex_set or ex_set < c_set:
                        # Strictly nested: prevent 1-locus staircasing at large L, but allow compact
                        # multi-parent closed cores (|K| <= 10) that strictly add enclosing parents!
                        diff = abs(len(c_set) - len(ex_set))
                        if diff >= 2:
                            continue
                        if ex_kind == "shared_core" and c_set < ex_set and len(c_set) <= 10 and c_enclosing_n > ex_encl_n:
                            continue
                        if ex_kind == "shared_core" and ex_set < c_set and len(ex_set) <= 10 and ex_encl_n > c_enclosing_n:
                            continue
                        return True
                    if len(c_set & ex_set) / max(len(c_set | ex_set), 1) >= jaccard_dedup:
                        return True
                return False

            existing_items_core: list[tuple[set[int], str, int]] = [
                (
                    node_sets[nid],
                    nodes[nid].kind,
                    sum(1 for other in existing_ids if node_sets[nid] < node_sets[other]),
                )
                for nid in existing_ids
            ]
            for c_tuple, enclosing in sorted(closed_map.items()):
                c_fset = frozenset(c_tuple)
                if c_fset in set_to_nid:
                    cid_ex = set_to_nid[c_fset]
                    for pid in enclosing:
                        if (pid, cid_ex, "subdivision") not in edges_set and (pid, cid_ex, "upward_extension") not in edges_set:
                            _add_edge(pid, cid_ex, "shared_core_in", None, None, round_idx)
                    continue
                if total_cores_promoted >= max_shared_cores:
                    continue
                c_set = set(c_tuple)
                # Require genuine contraction (>= 2 loci dropped from >= 2 enclosing parents)
                n_contract = sum(1 for p in enclosing if (len(node_sets[p]) - len(c_set)) >= 2)
                if n_contract < 2:
                    continue
                if _is_redundant_core(c_set, len(enclosing), existing_items_core):
                    continue
                cz = mean_within_z(zeta_va_all, w_va_all, c_tuple)
                if cz < min_child_z:
                    continue
                score = cz * math.log2(1.0 + len(enclosing))
                tier = "large" if len(c_tuple) >= 12 else ("medium" if len(c_tuple) >= 8 else "small")
                strata_buckets[tier].append((score, len(enclosing), cz, c_tuple, enclosing))

            for tier in strata_buckets:
                strata_buckets[tier].sort(key=lambda x: (-round(x[0], 6), -x[1], -len(x[3]), x[3]))

            # Round-robin across (medium, small, large) to balance splittable and compact cores
            accepted_items = list(existing_items_core)
            tier_order = ("medium", "small", "large")
            tier_pos = {t: 0 for t in tier_order}
            while r_cores < max_shared_cores_per_round and total_cores_promoted < max_shared_cores:
                progressed = False
                for tier in tier_order:
                    if r_cores >= max_shared_cores_per_round or total_cores_promoted >= max_shared_cores:
                        break
                    bkt = strata_buckets[tier]
                    while tier_pos[tier] < len(bkt):
                        _, encl_n, cz, c_tuple, enclosing = bkt[tier_pos[tier]]
                        tier_pos[tier] += 1
                        c_set = set(c_tuple)
                        if _is_redundant_core(c_set, encl_n, accepted_items):
                            continue
                        cid, is_new = _register_node(
                            c_tuple,
                            kind="shared_core",
                            depth=min(max_depth, max(nodes[p].depth for p in enclosing) + 1),
                            source_tag=f"shared_core({len(enclosing)}_parents,r{round_idx})",
                            discovery_round=round_idx,
                        )
                        for pid in enclosing:
                            _add_edge(pid, cid, "shared_core_in", None, None, round_idx)
                        if is_new:
                            accepted_items.append((c_set, "shared_core", encl_n))
                            r_cores += 1
                            total_cores_promoted += 1
                            # Feed newly promoted core back into downward & upward discovery!
                            pending_down.append(cid)
                            progressed = True
                            break
                if not progressed:
                    break

        # Operator 3: True upward validated extension from discovered subpatterns
        if enable_upward_extension and total_upward_admitted < max_upward_extensions:
            existing_ids = sorted(nodes.keys())
            node_sets = {nid: set(node_local_idxs[nid]) for nid in existing_ids}
            existing_set_list = list(node_sets.values())

            # Candidate seeds: any unexpanded node with 4 <= L <= 16 (subdivisions, shared cores, compact roots)
            seed_nids = [
                nid for nid in existing_ids
                if nid not in upward_expanded and min_branch_loci <= len(node_local_idxs[nid]) <= 16
            ]
            # Collect validated extension proposals across seeds, then admit top non-redundant ones
            up_proposals: list[tuple[float, float, str, str, list[int], float, float, float]] = []
            for seed_nid in seed_nids:
                upward_expanded.add(seed_nid)
                core_idxs = node_local_idxs[seed_nid]
                core_set = node_sets[seed_nid]
                # Distinct parent flank groups of every strict superset enclosing this node
                parent_flank_groups: list[tuple[int, ...]] = [
                    tuple(sorted(other_set - core_set))
                    for other_id, other_set in sorted(node_sets.items())
                    if core_set < other_set and len(other_set - core_set) > 0
                ]

                # (a) Competing-flank pooled extension (must separate from existing parent clines!)
                dec_cf, ext_cf, g_cf, cz_cf, fz_cf = _propose_and_validate_upward_extension(
                    core_idxs, pat_chroms,
                    zeta_tr_all, w_tr_all, z_tr_all, zeta_va_all, w_va_all,
                    parent_flank_groups=parent_flank_groups,
                    existing_sets=existing_set_list,
                    min_flank_loci=min_upward_flank_loci,
                    max_total_loci=22,
                    min_attach_z=min_upward_attach_z,
                    min_gain=min_gain,
                    min_flank_z=min_child_z,
                    min_cross_z=min_upward_cross_z,
                    jaccard_dedup=jaccard_dedup,
                    require_branch_separation=True,
                )
                if dec_cf == "admitted" and ext_cf is not None:
                    up_proposals.append((g_cf, cz_cf, seed_nid, "competing_flank", ext_cf, g_cf, cz_cf, fz_cf))
                else:
                    upward_trace.append(UpwardTraceEntry(
                        seed_nid, round_idx, "competing_flank", dec_cf,
                        len(core_idxs), 0 if ext_cf is None else (len(ext_cf) - len(core_idxs)),
                        round(g_cf, 5), round(cz_cf, 3), round(fz_cf, 3), None,
                    ))

                # (b) Horizon-specific extensions (testing if core couples to distinct super-patterns per horizon)
                best_h_prop: tuple[float, float, str, str, list[int], float, float, float] | None = None
                best_h_fail: tuple[float, str, str, float, float, float] | None = None
                for h in range(n_h):
                    if mean_within_z(zeta_tr_by_h[h], w_tr_by_h[h], core_idxs) < min_child_z:
                        continue
                    dec_h, ext_h, g_h, cz_h, fz_h = _propose_and_validate_upward_extension(
                        core_idxs, pat_chroms,
                        zeta_tr_by_h[h], w_tr_by_h[h], z_tr_by_h[h], zeta_va_by_h[h], w_va_by_h[h],
                        parent_flank_groups=parent_flank_groups,
                        existing_sets=existing_set_list,
                        min_flank_loci=min_upward_flank_loci,
                        max_total_loci=22,
                        min_attach_z=min_upward_attach_z + 0.5,
                        min_gain=min_gain,
                        min_flank_z=max(min_child_z, 2.0),
                        min_cross_z=max(min_upward_cross_z, 2.5),
                        jaccard_dedup=jaccard_dedup,
                        require_branch_separation=True,
                    )
                    mode_h = f"horizon_H{h}"
                    if dec_h == "admitted" and ext_h is not None:
                        cand_h = (g_h, cz_h, seed_nid, mode_h, ext_h, g_h, cz_h, fz_h)
                        if best_h_prop is None or (round(g_h, 6), round(cz_h, 6)) > (round(best_h_prop[0], 6), round(best_h_prop[1], 6)):
                            best_h_prop = cand_h
                    else:
                        if best_h_fail is None or g_h > best_h_fail[0]:
                            best_h_fail = (g_h, mode_h, dec_h, g_h, cz_h, fz_h)
                if best_h_prop is not None:
                    up_proposals.append(best_h_prop)
                elif best_h_fail is not None:
                    _, mh, dh, gh, czh, fzh = best_h_fail
                    upward_trace.append(UpwardTraceEntry(
                        seed_nid, round_idx, mh, dh, len(core_idxs), 0,
                        round(gh, 5), round(czh, 3), round(fzh, 3), None,
                    ))

            up_proposals.sort(key=lambda x: (-round(x[0], 6), -round(x[1], 6), x[2], x[3], tuple(x[4])))
            accepted_up_sets = list(existing_set_list)
            for _, _, seed_nid, mode_u, ext_idxs, g_u, cz_u, fz_u in up_proposals:
                if r_upward >= max_upward_per_round or total_upward_admitted >= max_upward_extensions:
                    break
                ext_set = set(ext_idxs)
                if any(len(ext_set & ex) / max(len(ext_set | ex), 1) >= jaccard_dedup for ex in accepted_up_sets):
                    upward_trace.append(UpwardTraceEntry(
                        seed_nid, round_idx, mode_u, "duplicate_existing",
                        len(node_local_idxs[seed_nid]), len(ext_idxs) - len(node_local_idxs[seed_nid]),
                        round(g_u, 5), round(cz_u, 3), round(fz_u, 3), None,
                    ))
                    continue
                sup_id, is_new = _register_node(
                    ext_idxs,
                    kind="upward_extension",
                    depth=max(0, nodes[seed_nid].depth - 1),
                    split_axis=mode_u,
                    val_gain=g_u,
                    source_tag=f"{seed_nid}:up:{mode_u}:r{round_idx}",
                    discovery_round=round_idx,
                )
                _add_edge(sup_id, seed_nid, "upward_extension", mode_u, g_u, round_idx)
                # Also connect this new super-pattern down to any other existing node strictly inside it
                for other_id in sorted(nodes.keys()):
                    if other_id != sup_id and other_id != seed_nid:
                        if set(node_local_idxs[other_id]) < ext_set:
                            _add_edge(sup_id, other_id, "shared_core_in", None, None, round_idx)
                upward_trace.append(UpwardTraceEntry(
                    seed_nid, round_idx, mode_u, "admitted",
                    len(node_local_idxs[seed_nid]), len(ext_idxs) - len(node_local_idxs[seed_nid]),
                    round(g_u, 5), round(cz_u, 3), round(fz_u, 3), sup_id,
                ))
                if is_new:
                    accepted_up_sets.append(ext_set)
                    r_upward += 1
                    total_upward_admitted += 1
                    # Feed newly admitted super-pattern back into next round's downward splitting!
                    pending_down.append(sup_id)

        rounds.append(RoundSummary(
            round_idx=round_idx,
            downward_splits=r_splits,
            shared_cores_promoted=r_cores,
            upward_extensions_admitted=r_upward,
            nodes_after=len(nodes),
            edges_after=len(edges),
        ))

        # Fixed-point convergence check: stop when no new structure was discovered in this round
        if r_splits == 0 and r_cores == 0 and r_upward == 0:
            break

    return PatternHierarchyDAG(
        nodes=nodes,
        edges=tuple(sorted(edges, key=lambda e: (e.parent_id, e.child_id, e.relation))),
        trace=tuple(trace),
        upward_trace=tuple(upward_trace),
        rounds=tuple(rounds),
    )


def _weighted_between_blocks_matched(
    std_rs: list[np.ndarray],
    obs_list: list[np.ndarray],
    row_weights: list[np.ndarray],
    epochs_idx: tuple[int, ...],
    s1: tuple[int, ...],
    s2: tuple[int, ...],
) -> CorrStats | None:
    """Exact-mask region-composition-weighted IVW between-block correlation across `epochs_idx`."""
    per_t: list[CorrStats | None] = []
    for t in epochs_idx:
        u1, m1 = block_signal(std_rs[t], obs_list[t], s1)
        u2, m2 = block_signal(std_rs[t], obs_list[t], s2)
        valid = m1 & m2 & (row_weights[t] > 0.0)
        cs = weighted_correlation_stats(u1, u2, row_weights[t], valid, min_neff=12.0)
        if cs is None:
            per_t.append(None)
            continue
        wv = row_weights[t][valid]
        w_sum = float(wv.sum())
        u1v = u1[valid]
        u2v = u2[valid]
        d1 = u1v - float((wv @ u1v) / max(w_sum, 1e-12))
        d2 = u2v - float((wv @ u2v) / max(w_sum, 1e-12))
        c1 = positive_carrier_count(np.sqrt(np.maximum(wv, 0.0)) * d1)
        c2 = positive_carrier_count(np.sqrt(np.maximum(wv, 0.0)) * d2)
        per_t.append(CorrStats(
            zeta=cs.zeta, w=cs.w, z=cs.z, n_eff=cs.n_eff,
            min_block_carriers=min(c1, c2),
        ))
    return pool_correlations(per_t)


def compute_region_matched_weights(
    panel_masks_by_h: list[np.ndarray],
    regions_by_h: list[np.ndarray],
    *,
    early_epochs: tuple[int, ...] = (0, 1),
    late_epochs: tuple[int, ...] = (2, 3, 4),
) -> list[np.ndarray]:
    """Compute per-row inverse-proportion weights equalizing macro-region shares across early vs. late.

    Restricts strictly to rows where `panel_masks_by_h[t]` is True (panels present in BOTH
    early and late horizons) and rescales each macro-region's weight inside early and late so
    both periods share the exact same target macro-region distribution (`sqrt(p_early * p_late)`
    normalized).
    """
    n_h = len(panel_masks_by_h)
    e_counts: dict[int, int] = {}
    l_counts: dict[int, int] = {}
    for t in early_epochs:
        regs = regions_by_h[t][panel_masks_by_h[t]]
        for r in np.unique(regs).tolist():
            e_counts[int(r)] = e_counts.get(int(r), 0) + int((regs == r).sum())
    for t in late_epochs:
        regs = regions_by_h[t][panel_masks_by_h[t]]
        for r in np.unique(regs).tolist():
            l_counts[int(r)] = l_counts.get(int(r), 0) + int((regs == r).sum())

    shared_regs = sorted(r for r in set(e_counts) & set(l_counts) if e_counts[r] >= 5 and l_counts[r] >= 5)
    if not shared_regs:
        return [np.zeros(len(m), dtype=np.float64) for m in panel_masks_by_h]

    tot_e = float(sum(e_counts[r] for r in shared_regs))
    tot_l = float(sum(l_counts[r] for r in shared_regs))
    raw_tgt = {r: math.sqrt((e_counts[r] / tot_e) * (l_counts[r] / tot_l)) for r in shared_regs}
    tgt_sum = sum(raw_tgt.values())
    tgt = {r: raw_tgt[r] / max(tgt_sum, 1e-12) for r in shared_regs}

    raw_we = {r: tgt[r] / (e_counts[r] / tot_e) for r in shared_regs}
    raw_wl = {r: tgt[r] / (l_counts[r] / tot_l) for r in shared_regs}
    scale_e = 2.5 / max(max(raw_we.values()), 1e-12)
    scale_l = 2.5 / max(max(raw_wl.values()), 1e-12)
    w_e_map = {r: float(np.clip(v * scale_e, 0.02, 2.5)) for r, v in raw_we.items()}
    w_l_map = {r: float(np.clip(v * scale_l, 0.02, 2.5)) for r, v in raw_wl.items()}

    out: list[np.ndarray] = []
    for t in range(n_h):
        w_map = w_e_map if t in early_epochs else w_l_map
        wt = np.zeros(len(panel_masks_by_h[t]), dtype=np.float64)
        mask = panel_masks_by_h[t]
        regs = regions_by_h[t]
        for r, rv in w_map.items():
            wt[mask & (regs == r)] = rv
        out.append(wt)
    return out


def evaluate_internal_subblock_transition(
    std_by_h: list[np.ndarray],
    obs_by_h: list[np.ndarray],
    s1: tuple[int, ...],
    s2: tuple[int, ...],
    *,
    matched_weights_by_h: list[np.ndarray] | None = None,
    min_pair_w: float = 80.0,
    min_cut_carriers: float = 8.0,
    z_shift_thresh: float = 2.5,
) -> dict[str, Any]:
    """Evaluate internal early (`H0-H1`) vs. late (`H2-H4`) coupling between `s1` and `s2`.

    Explicitly separates carrier-power failure (`UNPOWERED_EARLY` / `UNPOWERED_LATE`) from
    genuine internal late fusion (`DE_NOVO_INTERNAL_FUSION`), internal coupling intensification
    (`INTERNAL_INTENSIFICATION`), internal dissolution (`INTERNAL_DISSOLUTION`), and stable
    coeval coupling (`COEVAL_STABLE`).
    """
    early_h = (0, 1)
    late_h = tuple(range(2, len(std_by_h)))
    if matched_weights_by_h is None:
        be, _ = between_block_correlations(std_by_h, obs_by_h, early_h, s1, s2)
        bl, _ = between_block_correlations(std_by_h, obs_by_h, late_h, s1, s2)
    else:
        be = _weighted_between_blocks_matched(std_by_h, obs_by_h, matched_weights_by_h, early_h, s1, s2)
        bl = _weighted_between_blocks_matched(std_by_h, obs_by_h, matched_weights_by_h, late_h, s1, s2)

    early_pow = bool(be is not None and be.w >= min_pair_w and be.min_block_carriers >= min_cut_carriers)
    late_pow = bool(bl is not None and bl.w >= min_pair_w and bl.min_block_carriers >= min_cut_carriers)
    z_diff = fisher_difference_z(be, bl) if (early_pow and late_pow) else None

    if not early_pow and not late_pow:
        status = "UNPOWERED_BOTH"
    elif not early_pow:
        status = "UNPOWERED_EARLY"
    elif not late_pow:
        status = "UNPOWERED_LATE"
    else:
        assert be is not None and bl is not None and z_diff is not None
        if z_diff >= z_shift_thresh and bl.zeta > be.zeta and bl.z >= 2.0:
            if be.z <= 1.5 and be.zeta <= 0.35 * bl.zeta:
                status = "DE_NOVO_INTERNAL_FUSION"
            else:
                status = "INTERNAL_INTENSIFICATION"
        elif z_diff <= -z_shift_thresh and be.zeta > bl.zeta and be.z >= 2.0:
            if bl.z <= 1.5 or bl.zeta <= 0.50 * be.zeta:
                status = "INTERNAL_DISSOLUTION"
            else:
                status = "INTERNAL_WEAKENING"
        elif be.z >= 2.0 and bl.z >= 2.0:
            status = "COEVAL_STABLE"
        else:
            status = "WEAK_OR_UNCOUPLED"

    return {
        "status": status,
        "early_powered": early_pow,
        "late_powered": late_pow,
        "early_z": None if be is None else round(float(be.z), 3),
        "early_zeta": None if be is None else round(float(be.zeta), 4),
        "early_w": None if be is None else round(float(be.w), 1),
        "early_carriers": None if be is None else round(float(be.min_block_carriers), 2),
        "late_z": None if bl is None else round(float(bl.z), 3),
        "late_zeta": None if bl is None else round(float(bl.zeta), 4),
        "late_w": None if bl is None else round(float(bl.w), 1),
        "late_carriers": None if bl is None else round(float(bl.min_block_carriers), 2),
        "z_diff": None if z_diff is None else round(float(z_diff), 3),
    }
