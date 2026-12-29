"""Bidirectional, validation-gated self-nesting hierarchy for multi-chromosome genetic patterns.

Adapts Adaptive Kinship's recursive cross-validated subdivision principle to multi-horizon
pattern graphs:
1. Downward recursive subdivision: proposes structural (pooled coupling) and temporal
   (early-to-late coupling change) splits strictly on `catalog_train` via symmetrically
   normalized spectral projection + optimal weighted 1D two-means, admitting a split only
   when its rank-1 block contrast explains positive residual variance on independent
   `catalog_valid` nuclear families (`gain_valid >= min_gain`) and both children maintain
   independent internal cohesion on `catalog_valid`.
2. Upward and lateral shared-core promotion: promotes validated multi-pattern intersections
   (`>= min_branch_loci` distinct chromosomes) as independently addressable DAG nodes linked
   to all enclosing super-patterns.
3. Carrier-powered internal relationship testing: evaluates early (`H0-H1`) vs. late
   (`H2-H4`) coupling between validated subpatterns under full-cohort, fixed-geography /
   region-composition-matched, and PC-adjusted controls.
"""
from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
import math
from typing import Any

import numpy as np

from .evolution import (
    CorrStats,
    _block_signal,
    _corr_stats,
    _fisher_diff_z,
    _ivw_between_blocks,
    _ivw_pool,
    _neff_positive,
    _weighted_corr_stats,
)


MIN_BRANCH_LOCI = 4
MAX_DEPTH = 4
MIN_VALIDATION_GAIN = 0.05
MIN_CHILD_COHESION_Z = 1.5


@dataclass(frozen=True)
class PatternNode:
    """One independently addressable multi-chromosome pattern node in a self-nesting DAG."""

    node_id: str
    pat_cols: tuple[int, ...]
    pattern_ids: tuple[str, ...]
    chroms: tuple[int, ...]
    kind: str                         # "root" | "subdivision" | "shared_core" | "reference_seed"
    depth: int
    parent_ids: tuple[str, ...]
    split_axis: str | None = None     # "structural" | "temporal" | None
    validation_gain: float | None = None
    cohesion_valid_z: float | None = None
    source_tag: str = ""


@dataclass(frozen=True)
class PatternHierarchyEdge:
    """Directed containment/subdivision edge in the self-nesting pattern DAG."""

    parent_id: str
    child_id: str
    relation: str                     # "subdivision" | "shared_core_in"
    split_axis: str | None = None
    validation_gain: float | None = None


@dataclass(frozen=True)
class SplitTraceEntry:
    """Audit record for every attempted recursive split in the DAG."""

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


@dataclass(frozen=True)
class PatternHierarchyDAG:
    """Complete self-nesting pattern DAG with provenance trace."""

    nodes: dict[str, PatternNode]
    edges: tuple[PatternHierarchyEdge, ...]
    trace: tuple[SplitTraceEntry, ...]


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

    # Normalize weights to [0, 1] scale for numerical stability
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

    # Fit rank-1 contrast strictly on train and evaluate variance explained on independent validation fold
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
    # Pooled multi-horizon roots (captures whole-genome persistent super-structures)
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

    # Horizon-seeded roots (captures horizon-localized and multi-horizon structures)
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
                # Also attach cross-horizon partners up to max_root_loci if strongly linked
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
    min_gain: float = MIN_VALIDATION_GAIN,
    min_child_z: float = MIN_CHILD_COHESION_Z,
    promote_shared_cores: bool = True,
    max_shared_cores: int = 24,
) -> PatternHierarchyDAG:
    """Build a bidirectional self-nesting pattern DAG strictly from `(catalog_train, catalog_valid)`.

    1. Registers root constellations (local index lists into `pat_cols`).
    2. Recursively subdivides any node with `L >= 2 * min_branch_loci` whenever a structural
       or temporal contrast learned on `catalog_train` explains `>= min_gain` residual affinity
       variance on `catalog_valid` and both children stay cohesive (`>= min_child_z`).
    3. Promotes overlapping shared cores (`|K| >= min_branch_loci`) across non-nested nodes
       as independently addressable `shared_core` nodes linked upward to all enclosing nodes.
    """
    n_h = len(zeta_tr_by_h)
    all_h = tuple(range(n_h))
    early_h = (0, 1)
    late_h = tuple(range(2, n_h))

    zeta_tr_all, w_tr_all, _ = ivw_pooled_matrices(zeta_tr_by_h, w_tr_by_h, all_h)
    zeta_va_all, w_va_all, _ = ivw_pooled_matrices(zeta_va_by_h, w_va_by_h, all_h)
    zeta_tr_e, w_tr_e, _ = ivw_pooled_matrices(zeta_tr_by_h, w_tr_by_h, early_h)
    zeta_tr_l, w_tr_l, _ = ivw_pooled_matrices(zeta_tr_by_h, w_tr_by_h, late_h)
    zeta_va_e, w_va_e, _ = ivw_pooled_matrices(zeta_va_by_h, w_va_by_h, early_h)
    zeta_va_l, w_va_l, _ = ivw_pooled_matrices(zeta_va_by_h, w_va_by_h, late_h)

    # Temporal coupling-change matrices: delta_zeta = zeta_late - zeta_early weighted by harmonic W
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

    def _register_node(
        local_idxs: list[int] | tuple[int, ...],
        *,
        kind: str,
        depth: int,
        parent_id: str | None = None,
        split_axis: str | None = None,
        val_gain: float | None = None,
        source_tag: str = "",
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
            )
            node_local_idxs[nid] = ordered
        elif parent_id is not None and parent_id not in nodes[nid].parent_ids:
            old = nodes[nid]
            nodes[nid] = PatternNode(
                node_id=old.node_id,
                pat_cols=old.pat_cols,
                pattern_ids=old.pattern_ids,
                chroms=old.chroms,
                kind=old.kind,
                depth=min(old.depth, depth),
                parent_ids=tuple(sorted(set(old.parent_ids) | {parent_id})),
                split_axis=old.split_axis,
                validation_gain=old.validation_gain,
                cohesion_valid_z=old.cohesion_valid_z,
                source_tag=old.source_tag,
            )
        return nid, is_new

    pending: list[str] = []
    expanded: set[str] = set()
    for tag, local_idxs in root_specs:
        kind = "reference_seed" if tag.startswith("seed_") else "root"
        nid, is_new = _register_node(local_idxs, kind=kind, depth=0, source_tag=tag)
        if is_new:
            pending.append(nid)

    # 1. Downward recursive subdivision
    while pending:
        nid = pending.pop(0)
        if nid in expanded:
            continue
        expanded.add(nid)
        node = nodes[nid]
        sub = np.array(node_local_idxs[nid], dtype=np.int64)
        m = len(sub)
        if node.depth >= max_depth:
            trace.append(SplitTraceEntry(nid, node.depth, m, "depth_limit", "none", 0, 0, 0.0, 0.0, 0.0))
            continue
        if m < 2 * min_branch_loci:
            trace.append(SplitTraceEntry(nid, node.depth, m, "insufficient_loci", "none", 0, 0, 0.0, 0.0, 0.0))
            continue

        # Test both structural (overall coupling) and temporal (early-to-late shift) axes
        res_struct = _evaluate_axis_split(
            sub, zeta_tr_all, w_tr_all, zeta_va_all, w_va_all, zeta_va_all, w_va_all,
            min_branch_loci=min_branch_loci, min_gain=min_gain, min_child_z=min_child_z,
        )
        res_temp = _evaluate_axis_split(
            sub, d_tr_temp, w_tr_diff, d_va_temp, w_va_diff, zeta_va_all, w_va_all,
            min_branch_loci=min_branch_loci, min_gain=min_gain, min_child_z=min_child_z,
        )

        # Pick valid split with highest validation gain (prefer structural on exact tie)
        cands = [("structural", res_struct), ("temporal", res_temp)]
        valid_splits = [(ax, r) for ax, r in cands if r[0] == "split" and r[1] is not None]
        if valid_splits:
            valid_splits.sort(key=lambda x: (-round(x[1][2], 6), 0 if x[0] == "structural" else 1))
            chosen_ax, (dec, split_pair, gain_v, lz, rz) = valid_splits[0]
            assert split_pair is not None
            left_l, right_l = split_pair
            trace.append(SplitTraceEntry(
                nid, node.depth, m, "split", chosen_ax, len(left_l), len(right_l),
                round(gain_v, 5), round(lz, 3), round(rz, 3),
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
                )
                ek = (nid, cid, "subdivision")
                if ek not in edges_set:
                    edges_set.add(ek)
                    edges.append(PatternHierarchyEdge(nid, cid, "subdivision", chosen_ax, round(gain_v, 5)))
                if c_new:
                    pending.append(cid)
        else:
            # Record the best attempted stopping diagnostic
            best_fail = max(cands, key=lambda x: x[1][2])
            ax_f, (dec_f, _, gain_f, lz_f, rz_f) = best_fail
            trace.append(SplitTraceEntry(
                nid, node.depth, m, dec_f, ax_f, 0, 0,
                round(gain_f, 5), round(lz_f, 3), round(rz_f, 3),
            ))

    # 2. Upward / lateral overlapping shared-core synthesis
    if promote_shared_cores and len(nodes) >= 2:
        existing_ids = sorted(nodes.keys())
        node_sets = {nid: set(node_local_idxs[nid]) for nid in existing_ids}
        core_cands: dict[tuple[int, ...], set[str]] = {}

        # Pairwise and 3-way intersections of non-nested nodes
        for i in range(len(existing_ids)):
            a = existing_ids[i]
            sa = node_sets[a]
            for j in range(i + 1, len(existing_ids)):
                b = existing_ids[j]
                sb = node_sets[b]
                if sa <= sb or sb <= sa:
                    continue
                inter = sa & sb
                if len(inter) >= min_branch_loci:
                    key = tuple(sorted(inter))
                    core_cands.setdefault(key, set()).update((a, b))
                    # Also check triple intersections with a third overlapping node
                    for k in range(j + 1, len(existing_ids)):
                        c = existing_ids[k]
                        sc = node_sets[c]
                        if inter <= sc or sc <= inter:
                            continue
                        inter3 = inter & sc
                        if len(inter3) >= min_branch_loci:
                            key3 = tuple(sorted(inter3))
                            core_cands.setdefault(key3, set()).update((a, b, c))

        scored_cores: list[tuple[int, float, tuple[int, ...], list[str]]] = []
        for c_tuple, _ in core_cands.items():
            c_set = set(c_tuple)
            # Find ALL enclosing nodes strictly containing this shared core
            enclosing = sorted(nid for nid in existing_ids if c_set < node_sets[nid])
            if len(enclosing) < 2:
                continue
            cz = mean_within_z(zeta_va_all, w_va_all, c_tuple)
            if cz >= min_child_z:
                scored_cores.append((len(enclosing), cz, c_tuple, enclosing))

        # Prioritize cores shared by the most super-patterns, then highest validation cohesion
        scored_cores.sort(key=lambda x: (-x[0], -round(x[1], 6), x[2]))
        promoted = 0
        for _, cz, c_tuple, enclosing in scored_cores:
            if promoted >= max_shared_cores:
                break
            cid, is_new = _register_node(
                c_tuple,
                kind="shared_core",
                depth=max(nodes[p].depth for p in enclosing) + 1,
                source_tag=f"shared_core({len(enclosing)}_parents)",
            )
            for pid in enclosing:
                ek = (pid, cid, "shared_core_in")
                if ek not in edges_set:
                    edges_set.add(ek)
                    edges.append(PatternHierarchyEdge(pid, cid, "shared_core_in", None, None))
                # Ensure parent link recorded on shared_core node
                if pid not in nodes[cid].parent_ids:
                    old = nodes[cid]
                    nodes[cid] = PatternNode(
                        node_id=old.node_id,
                        pat_cols=old.pat_cols,
                        pattern_ids=old.pattern_ids,
                        chroms=old.chroms,
                        kind=old.kind,
                        depth=old.depth,
                        parent_ids=tuple(sorted(set(old.parent_ids) | {pid})),
                        split_axis=old.split_axis,
                        validation_gain=old.validation_gain,
                        cohesion_valid_z=old.cohesion_valid_z,
                        source_tag=old.source_tag,
                    )
            if is_new:
                promoted += 1

    return PatternHierarchyDAG(
        nodes=nodes,
        edges=tuple(sorted(edges, key=lambda e: (e.parent_id, e.child_id, e.relation))),
        trace=tuple(trace),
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
        u1, m1 = _block_signal(std_rs[t], obs_list[t], s1)
        u2, m2 = _block_signal(std_rs[t], obs_list[t], s2)
        valid = m1 & m2 & (row_weights[t] > 0.0)
        cs = _weighted_corr_stats(u1, u2, row_weights[t], valid, min_neff=12.0)
        if cs is None:
            per_t.append(None)
            continue
        # Compute weighted effective positive carriers for both blocks on valid rows
        wv = row_weights[t][valid]
        w_sum = float(wv.sum())
        u1v = u1[valid]
        u2v = u2[valid]
        d1 = u1v - float((wv @ u1v) / max(w_sum, 1e-12))
        d2 = u2v - float((wv @ u2v) / max(w_sum, 1e-12))
        c1 = _neff_positive(np.sqrt(np.maximum(wv, 0.0)) * d1)
        c2 = _neff_positive(np.sqrt(np.maximum(wv, 0.0)) * d2)
        per_t.append(CorrStats(
            zeta=cs.zeta, w=cs.w, z=cs.z, n_eff=cs.n_eff,
            min_block_carriers=min(c1, c2),
        ))
    return _ivw_pool(per_t)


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
    both periods share the exact same target macro-region distribution (`min(p_early, p_late)`
    normalized). This prevents growing regional sampling shares (e.g., Americas or East Asia
    expanding from H0 to H4) from inflating correlation `r` through variance scaling alone.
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
    # Target distribution: geometric mean of early and late proportions (keeps Kish n_eff high!)
    raw_tgt = {r: math.sqrt((e_counts[r] / tot_e) * (l_counts[r] / tot_l)) for r in shared_regs}
    tgt_sum = sum(raw_tgt.values())
    tgt = {r: raw_tgt[r] / max(tgt_sum, 1e-12) for r in shared_regs}

    # Weight per row in early/late: tgt[r] / p[r], scaled so max weight <= 2.5
    # (correlation & Kish n_eff are invariant to positive scaling, avoiding the [0, 3.0] clip in _weighted_corr_stats)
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
        be, _ = _ivw_between_blocks(std_by_h, obs_by_h, early_h, s1, s2)
        bl, _ = _ivw_between_blocks(std_by_h, obs_by_h, late_h, s1, s2)
    else:
        be = _weighted_between_blocks_matched(std_by_h, obs_by_h, matched_weights_by_h, early_h, s1, s2)
        bl = _weighted_between_blocks_matched(std_by_h, obs_by_h, matched_weights_by_h, late_h, s1, s2)

    early_pow = bool(be is not None and be.w >= min_pair_w and be.min_block_carriers >= min_cut_carriers)
    late_pow = bool(bl is not None and bl.w >= min_pair_w and bl.min_block_carriers >= min_cut_carriers)
    z_diff = _fisher_diff_z(be, bl) if (early_pow and late_pow) else None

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
