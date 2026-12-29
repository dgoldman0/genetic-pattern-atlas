"""Reproducible family and site splits, effective counts and weighted comparisons."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
import math
from typing import Any, Iterable, Sequence

import numpy as np

from .dating import N_GRID_WINDOWS


def deterministic_seed(token: str) -> int:
    """Return a deterministic 64-bit unsigned integer seed from an arbitrary string token."""
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def deterministic_hex(token: str) -> str:
    """Return a deterministic SHA-256 hex digest for canonical sorting/tie-breaking."""
    return sha256(token.encode("utf-8")).hexdigest()


def _connected_components_pairs(pairs: Iterable[tuple[Any, Any]]) -> dict[Any, Any]:
    parent: dict[Any, Any] = {}

    def find(x: Any) -> Any:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb
    return {x: find(x) for x in list(parent)}


@dataclass(frozen=True)
class FoldAssignment:
    """Site and family assignments and the catalog rows available to each fold."""

    n_folds: int
    seed_tag: str
    # Map test family_unit -> fold index 0..n_folds-1
    test_family_to_fold: dict[str, int]
    # Per fold: excluded site IDs (union over ALL fit members in that fold's components)
    fold_excluded_sites: tuple[frozenset[int], ...]
    # These are panel row numbers, including all members of each retained unit.
    fold_catalog_discovery_rows: tuple[tuple[int, ...], ...]
    fold_catalog_calibration_rows: tuple[tuple[int, ...], ...]
    fold_catalog_excluded_rows: tuple[tuple[int, ...], ...]
    assignment_digest: str


def build_site_family_folds(
    fit_all_entries: Sequence[Sequence[Any]],
    fit_rep_entries: Sequence[Sequence[Any]],
    catalog_entries: Sequence[Sequence[Any]],
    region_by_row: dict[int, int],
    assay_by_row: dict[int, int],
    window_by_row: dict[int, int],
    *,
    n_folds: int = 5,
    priority_region: int = 0,
    n_windows: int = N_GRID_WINDOWS,
    seed_tag: str = "branches-folds-v1",
) -> FoldAssignment:
    """Assign whole connected groups of sites and families to test folds.

    Entries follow the catalog partition layout, with panel row, site and family
    at positions 0, 1 and 8. All members link sites to families. Representatives
    determine the counts to balance by priority region, total and time window.
    Window indices -1 and n_windows hold dates outside the grid.

    In each fold, exclude catalog groups that overlap any test family or any
    site held out in that fold. Within each region, assay and window stratum,
    allocate whole groups toward a two-to-one discovery to calibration ratio.
    """
    if n_folds < 1 or n_windows < 1:
        raise ValueError("The fold count and time grid size must be positive")
    # 1. Build site-family connected components across ALL fit members
    edges: list[tuple[tuple[str, str], tuple[str, str]]] = []
    fit_fam_set: set[str] = set()
    for r in fit_all_entries:
        s_node = ("S", f"{int(r[1]):08d}")
        f_node = ("F", str(r[8]))
        edges.append((s_node, f_node))
        fit_fam_set.add(str(r[8]))
    cc = _connected_components_pairs(edges)

    comp_sites: dict[Any, set[int]] = defaultdict(set)
    comp_fams: dict[Any, set[str]] = defaultdict(set)
    for r in fit_all_entries:
        s_node = ("S", f"{int(r[1]):08d}")
        root = cc[s_node]
        comp_sites[root].add(int(r[1]))
        comp_fams[root].add(str(r[8]))

    # Count test representatives in each component.
    comp_reps: dict[Any, list[Sequence[Any]]] = defaultdict(list)
    for r in fit_rep_entries:
        f_node = ("F", str(r[8]))
        root = cc[f_node]
        comp_reps[root].append(r)

    comp_items = []
    for root in sorted(comp_fams):
        reps = comp_reps[root]
        n_tot = len(reps)
        n_priority = sum(1 for r in reps if region_by_row[int(r[0])] == priority_region)
        win_vec = np.zeros(n_windows + 2, dtype=np.int64)
        for r in reps:
            w = window_by_row[int(r[0])]
            if not -1 <= w <= n_windows:
                raise ValueError(f"Window {w} outside the supplied grid")
            win_vec[w + 1] += 1
        key_hash = deterministic_hex(f"{seed_tag}|fit_comp|{root}")
        comp_items.append((root, n_priority, n_tot, win_vec, key_hash))

    # Sort descending by (n_priority, n_tot) then deterministic hash for balanced greedy LPT assignment
    comp_items.sort(key=lambda x: (-x[1], -x[2], x[4]))

    fold_priority = np.zeros(n_folds, dtype=np.int64)
    fold_tot = np.zeros(n_folds, dtype=np.int64)
    fold_win = np.zeros((n_folds, n_windows + 2), dtype=np.int64)
    comp_to_fold: dict[Any, int] = {}

    for root, n_priority, n_tot, win_vec, _ in comp_items:
        best_f = 0
        best_score = (math.inf, math.inf, math.inf, 0)
        for f in range(n_folds):
            priority_after = fold_priority.copy()
            priority_after[f] += n_priority
            tot_after = fold_tot.copy()
            tot_after[f] += n_tot
            win_after = fold_win.copy()
            win_after[f] += win_vec
            sc = (
                float(np.var(priority_after)) if n_priority > 0 else 0.0,
                float(np.var(tot_after)),
                float(np.var(win_after, axis=0).sum()),
                f,
            )
            if sc < best_score:
                best_score = sc
                best_f = f
        comp_to_fold[root] = best_f
        fold_priority[best_f] += n_priority
        fold_tot[best_f] += n_tot
        fold_win[best_f] += win_vec

    test_family_to_fold: dict[str, int] = {}
    fold_excl_sites_sets: list[set[int]] = [set() for _ in range(n_folds)]
    for root, f in comp_to_fold.items():
        for fam in comp_fams[root]:
            test_family_to_fold[fam] = f
        fold_excl_sites_sets[f].update(comp_sites[root])

    # A site can occur in only one test fold.
    for f1 in range(n_folds):
        for f2 in range(f1 + 1, n_folds):
            if fold_excl_sites_sets[f1] & fold_excl_sites_sets[f2]:
                raise RuntimeError("Site leakage detected across test folds")

    # 2. For each fold, exclude overlapping catalog sites/families and split remaining 2:1
    cat_edges = [(("S", f"{int(r[1]):08d}"), ("F", str(r[8]))) for r in catalog_entries]
    cat_cc = _connected_components_pairs(cat_edges)
    cat_comp_rows: dict[Any, list[Sequence[Any]]] = defaultdict(list)
    cat_comp_sites: dict[Any, set[int]] = defaultdict(set)
    cat_comp_fams: dict[Any, set[str]] = defaultdict(set)
    for r in catalog_entries:
        root = cat_cc[("S", f"{int(r[1]):08d}")]
        cat_comp_rows[root].append(r)
        cat_comp_sites[root].add(int(r[1]))
        cat_comp_fams[root].add(str(r[8]))

    disc_per_fold: list[tuple[int, ...]] = []
    cal_per_fold: list[tuple[int, ...]] = []
    excl_per_fold: list[tuple[int, ...]] = []

    for f in range(n_folds):
        ex_sites = fold_excl_sites_sets[f]
        excluded_rows: list[int] = []
        # Group remaining catalog site-components by stratum (dominant_region, dominant_assay, dominant_window)
        by_stratum: dict[tuple[int, int, int], list[tuple[int, str, list[int]]]] = defaultdict(list)
        for root in sorted(cat_comp_rows):
            rows_r = cat_comp_rows[root]
            if (cat_comp_sites[root] & ex_sites) or (cat_comp_fams[root] & fit_fam_set):
                excluded_rows.extend(int(r[0]) for r in rows_r)
                continue
            r_ids = sorted(int(r[0]) for r in rows_r)
            dom_reg = Counter(region_by_row[i] for i in r_ids).most_common(1)[0][0]
            dom_asy = Counter(assay_by_row[i] for i in r_ids).most_common(1)[0][0]
            dom_win = Counter(window_by_row[i] for i in r_ids).most_common(1)[0][0]
            h = deterministic_hex(f"{seed_tag}|cat_fold{f}|{root}")
            by_stratum[(dom_reg, dom_asy, dom_win)].append((len(r_ids), h, r_ids))

        disc_rows: list[int] = []
        cal_rows: list[int] = []
        # Break ties within a stratum according to the overall allocation.
        tot_disc, tot_cal = 0, 0
        for st_key in sorted(by_stratum):
            items = by_stratum[st_key]
            # Sort descending by group size, deterministic hash tiebreak
            items.sort(key=lambda x: (-x[0], x[1]))
            st_disc, st_cal = 0, 0
            for sz, _, r_ids in items:
                # Target ratio disc : cal = 2 : 1 -> compare st_disc vs 2 * st_cal,
                # breaking ties with global tot_disc vs 2 * tot_cal.
                if st_disc < 2 * st_cal:
                    go_disc = True
                elif st_disc > 2 * st_cal:
                    go_disc = False
                else:
                    go_disc = tot_disc <= 2 * tot_cal
                if go_disc:
                    disc_rows.extend(r_ids)
                    st_disc += sz
                    tot_disc += sz
                else:
                    cal_rows.extend(r_ids)
                    st_cal += sz
                    tot_cal += sz

        disc_per_fold.append(tuple(sorted(disc_rows)))
        cal_per_fold.append(tuple(sorted(cal_rows)))
        excl_per_fold.append(tuple(sorted(excluded_rows)))

    # Canonical digest pinning all fold & catalog assignments
    payload = {
        "n_folds": n_folds,
        "seed_tag": seed_tag,
        "test_family_to_fold": sorted(test_family_to_fold.items()),
        "fold_excluded_sites": [sorted(s) for s in fold_excl_sites_sets],
        "fold_catalog_discovery_rows": [list(x) for x in disc_per_fold],
        "fold_catalog_calibration_rows": [list(x) for x in cal_per_fold],
    }
    dig = sha256(json.dumps(payload, separators=(",", ":"), sort_keys=True).encode("utf-8")).hexdigest()

    return FoldAssignment(
        n_folds=n_folds,
        seed_tag=seed_tag,
        test_family_to_fold=test_family_to_fold,
        fold_excluded_sites=tuple(frozenset(s) for s in fold_excl_sites_sets),
        fold_catalog_discovery_rows=tuple(disc_per_fold),
        fold_catalog_calibration_rows=tuple(cal_per_fold),
        fold_catalog_excluded_rows=tuple(excl_per_fold),
        assignment_digest=dig,
    )


def kish_effective_count(probs: np.ndarray) -> tuple[float, float]:
    """Return `(sum_p, n_eff)` where `n_eff = (sum p)^2 / sum(p^2)` (0.0 if empty)."""
    p = np.asarray(probs, dtype=np.float64)
    p = p[np.isfinite(p) & (p > 0.0)]
    if len(p) == 0:
        return 0.0, 0.0
    s1 = float(p.sum())
    s2 = float((p * p).sum())
    if s2 <= 0.0:
        return s1, 0.0
    return s1, (s1 * s1) / s2


def binomial_tail_ge_k(n: int, p: float, k: int = 8) -> float:
    """Compute P(Binomial(n, p) >= k) by subtracting the lower tail from one."""
    if k <= 0:
        return 1.0
    if n < k or p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    # Compute 1 - sum_{j=0}^{k-1} C(n, j) p^j (1-p)^{n-j}
    log_p = math.log(p)
    log_q = math.log(1.0 - p)
    cdf = 0.0
    for j in range(k):
        log_term = math.lgamma(n + 1) - math.lgamma(j + 1) - math.lgamma(n - j + 1) + j * log_p + (n - j) * log_q
        cdf += math.exp(log_term)
    return float(max(0.0, min(1.0, 1.0 - cdf)))


def site_equalized_gain(
    site_ids: np.ndarray,
    weights: np.ndarray,
    differences: np.ndarray,
) -> float:
    """Compute the ratio of site-mean weighted differences to site-mean weights."""
    ok = np.isfinite(differences) & np.isfinite(weights)
    if not ok.any():
        return float("nan")
    s_arr = site_ids[ok]
    p_arr = weights[ok]
    d_arr = differences[ok]
    uniq_s, inv = np.unique(s_arr, return_inverse=True)
    n_sites = len(uniq_s)
    counts = np.bincount(inv, minlength=n_sites).astype(np.float64)
    num_site = np.bincount(inv, weights=p_arr * d_arr, minlength=n_sites) / counts
    den_site = np.bincount(inv, weights=p_arr, minlength=n_sites) / counts
    den_tot = float(den_site.sum())
    if den_tot <= 1e-12:
        return float("nan")
    return float(num_site.sum() / den_tot)
