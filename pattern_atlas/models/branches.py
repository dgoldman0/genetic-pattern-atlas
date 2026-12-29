"""Core data structures, date-distribution handling, anti-leakage site-family folds,
dual-grid 0.9 cM marker tiling, and capacity census utilities for autosomal branch longevity.

Follows `audits/AUTOSOMAL_BRANCHES_DESIGN.md`. All functions are deterministic (SHA-256
seeded), read-only with respect to upstream stores/panels, and strictly separate
marker/site/family reservation from hidden-allele evaluation.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
import math
import re
from typing import Any, Iterable, Sequence

import numpy as np

# Fixed calendar grid from 8000 BCE to 2000 CE in 500-year steps, upper endpoint excluded.
GRID_START_CE: int = -8000
GRID_END_CE: int = 2000
WINDOW_WIDTH_YR: int = 500
N_GRID_WINDOWS: int = (GRID_END_CE - GRID_START_CE) // WINDOW_WIDTH_YR  # 20 windows: [-8000,-7500)..[1500,2000)

DURATIONS_YR: tuple[int, ...] = (500, 1000, 2000, 4000, 8000)
PRIMARY_DURATION_YR: int = 1000
MAX_INTERVENING_BLOCK_YR: int = 1000

LOCAL_INTERVAL_CM: float = 0.9
LOCAL_HALF_OFFSET_CM: float = 0.45
LONGER_MAX_SPAN_CM: float = 2.5

# Pre-registered adequacy floor per branch per required window
MIN_BRANCH_EFF_FAMILIES: float = 8.0
MIN_BRANCH_SUM_PROB: float = 8.0
MIN_BRANCH_SITES: int = 2

# Masked regions matching evolution / catalog design
MASKED_BP_WINDOWS: dict[int, tuple[int, int]] = {
    6: (25_000_000, 35_000_000),
    8: (7_000_000, 13_000_000),
}


def deterministic_seed(token: str) -> int:
    """Return a deterministic 64-bit unsigned integer seed from an arbitrary string token."""
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def deterministic_hex(token: str) -> str:
    """Return a deterministic SHA-256 hex digest for canonical sorting/tie-breaking."""
    return sha256(token.encode("utf-8")).hexdigest()


# ---------------------------------------------------------------------------
# Calendar grid & dating uncertainty distributions
# ---------------------------------------------------------------------------

def grid_window_index(year_ce: float) -> int:
    """Map a calendar year (atlas CE coordinates) to fixed 500-year grid index 0..19.

    Returns -1 for years < -8000 (earlier context) and 20 for years >= 2000.
    Upper endpoint is excluded: window w covers [-8000 + 500*w, -7500 + 500*w).
    """
    if year_ce < GRID_START_CE:
        return -1
    if year_ce >= GRID_END_CE:
        return N_GRID_WINDOWS
    return int(math.floor((year_ce - GRID_START_CE) / WINDOW_WIDTH_YR))


def grid_window_bounds(w: int) -> tuple[int, int]:
    """Return [start_ce, end_ce) bounds for fixed 500-year grid window index 0..19."""
    if not 0 <= w < N_GRID_WINDOWS:
        raise ValueError(f"Window index {w} out of range 0..{N_GRID_WINDOWS - 1}")
    lo = GRID_START_CE + w * WINDOW_WIDTH_YR
    return lo, lo + WINDOW_WIDTH_YR


def grid_window_label(w: int) -> str:
    if w == -1:
        return f"<{GRID_START_CE}"
    if w == N_GRID_WINDOWS:
        return f">={GRID_END_CE}"
    lo, hi = grid_window_bounds(w)
    return f"[{lo},{hi})"


@dataclass(frozen=True)
class DatingDistribution:
    """Parsed dating interval(s) for one ancient individual."""

    mean_ce: float
    segments: tuple[tuple[float, float], ...]  # one or more (lo_ce, hi_ce) intervals, lo <= hi
    source: str                                # provenance tag of parse rule

    @property
    def lo_ce(self) -> float:
        return min(s[0] for s in self.segments)

    @property
    def hi_ce(self) -> float:
        return max(s[1] for s in self.segments)

    @property
    def span_yr(self) -> float:
        return self.hi_ce - self.lo_ce

    @property
    def point_window(self) -> int:
        return grid_window_index(self.mean_ce)

    @property
    def is_boundary_uncertain(self) -> bool:
        """True if any portion of the dating interval crosses a 500-year grid boundary."""
        # Upper endpoint excluded; treat exact lo == hi point dates as certain.
        if self.hi_ce <= self.lo_ce:
            return False
        # Subtract tiny epsilon from hi_ce when hi_ce lands exactly on a grid boundary
        # only if lo_ce < hi_ce, because a continuous interval [lo, hi] where hi = -500
        # stays inside [-1000, -500) almost surely; if hi > -500 it crosses into [-500, 0).
        w_lo = grid_window_index(self.lo_ce)
        w_hi = grid_window_index(math.nextafter(self.hi_ce, -math.inf))
        return w_lo != w_hi

    def sample(self, rng: np.random.Generator) -> float:
        """Draw one calendar year uniformly across the parsed dating segment(s)."""
        if len(self.segments) == 1:
            lo, hi = self.segments[0]
            if hi <= lo:
                return float(lo)
            return float(rng.uniform(lo, hi))
        lengths = np.array([max(0.0, hi - lo) for lo, hi in self.segments], dtype=np.float64)
        tot = float(lengths.sum())
        if tot <= 0.0:
            idx = int(rng.integers(0, len(self.segments)))
            return float(self.segments[idx][0])
        probs = lengths / tot
        idx = int(rng.choice(len(self.segments), p=probs))
        lo, hi = self.segments[idx]
        return float(rng.uniform(lo, hi))


_RE_SAME_ERA = re.compile(
    r"^(?:c\.?\s*)?(\d+(?:\.\d+)?)\s*[-–]\s*(\d+(?:\.\d+)?)\s*(?:cal\s*)?(BCE|CE)\b",
    re.I,
)
_RE_CROSS_ERA = re.compile(
    r"^(?:c\.?\s*)?(\d+(?:\.\d+)?)\s*(?:cal\s*)?BCE\s*[-–]\s*(\d+(?:\.\d+)?)\s*(?:cal\s*)?CE\b",
    re.I,
)
_RE_DOTDOT = re.compile(
    r"^(-?\d+(?:\.\d+)?)\s*\.\.\s*(-?\d+(?:\.\d+)?)\s*(?:cal\s*)?(BCE|CE)\b",
    re.I,
)
_RE_SIGNED_DASH = re.compile(
    r"^(-\d+(?:\.\d+)?)\s*[-–]\s*(-?\d+(?:\.\d+)?)\s*(?:cal\s*)?(CE)\b",
    re.I,
)
_RE_MULTI_SEMI = re.compile(
    r"^((?:-?\d+(?:\.\d+)?\s*[-–]\s*-?\d+(?:\.\d+)?\s*;\s*)+(?:-?\d+(?:\.\d+)?\s*[-–]\s*-?\d+(?:\.\d+)?))\s*(?:cal\s*)?(BCE|CE)\b",
    re.I,
)
_RE_SINGLE = re.compile(
    r"^(?:c\.?\s*)?(-?\d+(?:\.\d+)?)\s*(?:cal\s*)?(BCE|CE)\b",
    re.I,
)


def parse_dating_distribution(
    mean_ce: float,
    panel_early: str | None = None,
    panel_late: str | None = None,
    date_str: str | None = None,
) -> DatingDistribution:
    """Parse exact calendar dating bounds/segments from panel.tsv and merged.jsonl metadata."""
    mean_f = float(mean_ce)
    es = (panel_early or "").strip()
    ls = (panel_late or "").strip()
    if es and ls:
        try:
            lo, hi = float(es), float(ls)
            if lo > hi:
                lo, hi = hi, lo
            return DatingDistribution(mean_ce=mean_f, segments=((lo, hi),), source="panel_early_late")
        except ValueError:
            pass

    ds = (date_str or "").strip()
    if ds:
        m = _RE_MULTI_SEMI.match(ds)
        if m:
            raw_list, era = m.group(1), m.group(2).upper()
            segs: list[tuple[float, float]] = []
            for part in raw_list.split(";"):
                pm = re.match(r"^\s*(-?\d+(?:\.\d+)?)\s*[-–]\s*(-?\d+(?:\.\d+)?)\s*$", part)
                if pm:
                    a, b = float(pm.group(1)), float(pm.group(2))
                    if era == "BCE":
                        lo, hi = -max(a, b), -min(a, b)
                    else:
                        lo, hi = min(a, b), max(a, b)
                    segs.append((lo, hi))
            if segs:
                segs.sort()
                return DatingDistribution(mean_ce=mean_f, segments=tuple(segs), source="date_str_multi_c14")

        m = _RE_DOTDOT.match(ds)
        if m:
            a, b, era = float(m.group(1)), float(m.group(2)), m.group(3).upper()
            if era == "BCE" and a >= 0 and b >= 0:
                lo, hi = -max(a, b), -min(a, b)
            else:
                lo, hi = min(a, b), max(a, b)
            return DatingDistribution(mean_ce=mean_f, segments=((lo, hi),), source="date_str_dotdot")

        m = _RE_SIGNED_DASH.match(ds)
        if m:
            a, b = float(m.group(1)), float(m.group(2))
            lo, hi = min(a, b), max(a, b)
            return DatingDistribution(mean_ce=mean_f, segments=((lo, hi),), source="date_str_signed_ce")

        m = _RE_CROSS_ERA.match(ds)
        if m:
            a, b = float(m.group(1)), float(m.group(2))
            return DatingDistribution(mean_ce=mean_f, segments=((-a, b),), source="date_str_cross")

        m = _RE_SAME_ERA.match(ds)
        if m:
            a, b, era = float(m.group(1)), float(m.group(2)), m.group(3).upper()
            if era == "BCE":
                lo, hi = -max(a, b), -min(a, b)
                return DatingDistribution(mean_ce=mean_f, segments=((lo, hi),), source="date_str_bce")
            lo, hi = min(a, b), max(a, b)
            return DatingDistribution(mean_ce=mean_f, segments=((lo, hi),), source="date_str_ce")

        m = _RE_SINGLE.match(ds)
        if m:
            a, era = float(m.group(1)), m.group(2).upper()
            c = -a if (era == "BCE" and a > 0) else a
            return DatingDistribution(mean_ce=mean_f, segments=((c, c),), source="date_str_single")

    return DatingDistribution(mean_ce=mean_f, segments=((mean_f, mean_f),), source="mean_ce_fallback")


@dataclass(frozen=True)
class DurationComparisonSpec:
    """One endpoint pair (start_window, end_window) and its <=1000-yr intervening blocks."""

    duration_yr: int
    start_win: int                                  # index 0..19
    end_win: int                                    # index 0..19
    start_bounds: tuple[int, int]                   # [s0, s1)
    end_bounds: tuple[int, int]                     # [e0, e1), with e0 - s1 == duration_yr
    intervening_blocks: tuple[tuple[int, int], ...] # contiguous blocks of width <= 1000 yr covering [s1, e0)
    intervening_win_groups: tuple[tuple[int, ...], ...]  # grid window indices inside each intervening block

    @property
    def comparison_id(self) -> str:
        return f"D{self.duration_yr}_{self.start_bounds[0]}_to_{self.end_bounds[0]}"


def enumerate_duration_comparisons(
    durations: Sequence[int] = DURATIONS_YR,
) -> dict[int, list[DurationComparisonSpec]]:
    """Enumerate all valid endpoint-window pairs on the fixed 500-year calendar grid.

    For separation D between end of first window (s1) and start of last window (e0):
    e0 - s1 == D, so end_win = start_win + 1 + D // 500.
    Intervening span [s1, e0) is partitioned into contiguous blocks of width <= 1000 yr.
    """
    out: dict[int, list[DurationComparisonSpec]] = {}
    for dur in durations:
        if dur <= 0 or dur % WINDOW_WIDTH_YR != 0:
            raise ValueError(f"Duration {dur} must be a positive multiple of {WINDOW_WIDTH_YR}")
        gap_wins = dur // WINDOW_WIDTH_YR
        specs: list[DurationComparisonSpec] = []
        for sw in range(N_GRID_WINDOWS):
            ew = sw + 1 + gap_wins
            if ew >= N_GRID_WINDOWS:
                break
            sb = grid_window_bounds(sw)
            eb = grid_window_bounds(ew)
            assert eb[0] - sb[1] == dur
            # Partition intervening grid windows [sw+1 .. ew-1] into blocks of at most 2 windows (1000 yr)
            iv_blocks: list[tuple[int, int]] = []
            iv_groups: list[tuple[int, ...]] = []
            cur = sw + 1
            while cur < ew:
                nxt = min(ew, cur + (MAX_INTERVENING_BLOCK_YR // WINDOW_WIDTH_YR))
                grp = tuple(range(cur, nxt))
                iv_groups.append(grp)
                iv_blocks.append((grid_window_bounds(grp[0])[0], grid_window_bounds(grp[-1])[1]))
                cur = nxt
            specs.append(DurationComparisonSpec(
                duration_yr=dur,
                start_win=sw,
                end_win=ew,
                start_bounds=sb,
                end_bounds=eb,
                intervening_blocks=tuple(iv_blocks),
                intervening_win_groups=tuple(iv_groups),
            ))
        out[dur] = specs
    return out


def enumerate_1000yr_comparisons(
    durations: Sequence[int] = DURATIONS_YR,
) -> dict[int, list[DurationComparisonSpec]]:
    """Enumerate Option C 1,000-yr endpoint windows stepping by 500 yr on the fixed grid.

    Endpoint windows cover two consecutive 500-yr grid bins: [sw, sw+1] and [ew, ew+1],
    with separation D = end_start - start_end = (ew - (sw + 2)) * 500, so ew = sw + 2 + D // 500.
    Intervening span [sw+2 .. ew-1] is partitioned into blocks of at most 2 grid bins (1000 yr).
    """
    out: dict[int, list[DurationComparisonSpec]] = {}
    for dur in durations:
        if dur <= 0 or dur % WINDOW_WIDTH_YR != 0:
            raise ValueError(f"Duration {dur} must be a positive multiple of {WINDOW_WIDTH_YR}")
        gap_wins = dur // WINDOW_WIDTH_YR
        specs: list[DurationComparisonSpec] = []
        for sw in range(N_GRID_WINDOWS - 1):
            ew = sw + 2 + gap_wins
            if ew + 1 >= N_GRID_WINDOWS:
                break
            sb = (grid_window_bounds(sw)[0], grid_window_bounds(sw + 1)[1])
            eb = (grid_window_bounds(ew)[0], grid_window_bounds(ew + 1)[1])
            assert eb[0] - sb[1] == dur
            iv_blocks: list[tuple[int, int]] = []
            iv_groups: list[tuple[int, ...]] = []
            cur = sw + 2
            while cur < ew:
                nxt = min(ew, cur + (MAX_INTERVENING_BLOCK_YR // WINDOW_WIDTH_YR))
                grp = tuple(range(cur, nxt))
                iv_groups.append(grp)
                iv_blocks.append((grid_window_bounds(grp[0])[0], grid_window_bounds(grp[-1])[1]))
                cur = nxt
            specs.append(DurationComparisonSpec(
                duration_yr=dur,
                start_win=sw,
                end_win=ew,
                start_bounds=sb,
                end_bounds=eb,
                intervening_blocks=tuple(iv_blocks),
                intervening_win_groups=tuple(iv_groups),
            ))
        out[dur] = specs
    return out


# ---------------------------------------------------------------------------
# Anti-leakage 5-fold site-family test split & per-fold 2:1 catalog split
# ---------------------------------------------------------------------------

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
    """Complete deterministic 5-fold site-family test split and per-fold catalog allocation."""

    n_folds: int
    seed_tag: str
    # Map test family_unit -> fold index 0..n_folds-1
    test_family_to_fold: dict[str, int]
    # Per fold: excluded site IDs (union over ALL fit members in that fold's components)
    fold_excluded_sites: tuple[frozenset[int], ...]
    # Per fold: catalog master_id lists for discovery (2/3) and calibration (1/3)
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
    seed_tag: str = "branches-folds-v1",
) -> FoldAssignment:
    """Divide test sites into `n_folds` folds keeping related families and sites atomic.

    Each entry follows `partition.py` row layout:
      [row, site_id, net_idx, assay, millennium, master_id, genetic_id, in_ibd, close_unit]

    1. Form connected components over ALL `fit` individuals' `(site_id, close_unit)` links so
       neither a site nor a multi-site nuclear family can ever be split across folds.
    2. Assign components greedily (largest first, deterministic SHA-256 tie-break) to balance
       `(WestEurasia test families, total test families, per-window test families)` across folds.
    3. For each fold f, remove from `catalog` every observation whose `site_id` appears in ANY
       `fit` individual belonging to fold f (or whose `close_unit` matches any test family).
    4. Group remaining `catalog` observations by `(site_id, close_unit)` connected components
       and allocate them in a 2:1 `discovery : calibration` ratio balanced across
       `(region, dominant_assay, dominant_window)`.
    """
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

    # Count test representatives per component (by WestEurasia + window vector)
    comp_reps: dict[Any, list[Sequence[Any]]] = defaultdict(list)
    for r in fit_rep_entries:
        f_node = ("F", str(r[8]))
        root = cc[f_node]
        comp_reps[root].append(r)

    comp_items = []
    for root in sorted(comp_fams):
        reps = comp_reps[root]
        n_tot = len(reps)
        n_we = sum(1 for r in reps if region_by_row[int(r[0])] == 0)
        win_vec = np.zeros(N_GRID_WINDOWS + 2, dtype=np.int64)
        for r in reps:
            w = window_by_row[int(r[0])]
            win_vec[w + 1] += 1
        key_hash = deterministic_hex(f"{seed_tag}|fit_comp|{root}")
        comp_items.append((root, n_we, n_tot, win_vec, key_hash))

    # Sort descending by (n_we, n_tot) then deterministic hash for balanced greedy LPT assignment
    comp_items.sort(key=lambda x: (-x[1], -x[2], x[4]))

    fold_we = np.zeros(n_folds, dtype=np.int64)
    fold_tot = np.zeros(n_folds, dtype=np.int64)
    fold_win = np.zeros((n_folds, N_GRID_WINDOWS + 2), dtype=np.int64)
    comp_to_fold: dict[Any, int] = {}

    for root, n_we, n_tot, win_vec, _ in comp_items:
        # Choose fold minimizing squared imbalance on (WestEurasia total, global total, window counts)
        best_f = 0
        best_score = (math.inf, math.inf, math.inf, 0)
        for f in range(n_folds):
            # Primary balance: WestEurasia count if component has WE samples, else global total
            we_after = fold_we.copy()
            we_after[f] += n_we
            tot_after = fold_tot.copy()
            tot_after[f] += n_tot
            win_after = fold_win.copy()
            win_after[f] += win_vec
            sc = (
                float(np.var(we_after)) if n_we > 0 else 0.0,
                float(np.var(tot_after)),
                float(np.var(win_after, axis=0).sum()),
                f,
            )
            if sc < best_score:
                best_score = sc
                best_f = f
        comp_to_fold[root] = best_f
        fold_we[best_f] += n_we
        fold_tot[best_f] += n_tot
        fold_win[best_f] += win_vec

    test_family_to_fold: dict[str, int] = {}
    fold_excl_sites_sets: list[set[int]] = [set() for _ in range(n_folds)]
    for root, f in comp_to_fold.items():
        for fam in comp_fams[root]:
            test_family_to_fold[fam] = f
        fold_excl_sites_sets[f].update(comp_sites[root])

    # Sanity check: zero site overlap across folds!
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
        # Maintain exact 2:1 balance globally AND within each stratum (reg, assay, win)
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
    import json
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


# ---------------------------------------------------------------------------
# Dual-grid 0.9 cM interval tiling and 3-block contiguous marker partitioning
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class TiledInterval:
    """One 0.9 cM interval on either primary (grid=0) or half-offset (grid=1) tiling."""

    interval_id: str
    chrom: int
    grid: int                            # 0 = [0, 0.9), ... ; 1 = [0.45, 1.35), ...
    bin_index: int
    region_side: int                     # 0 or 1 around masked chr6/chr8 windows (0 elsewhere)
    start_cm: float
    end_cm: float
    cols: tuple[int, ...]                # global marker columns sorted in map order (cm, bp, col)
    bps: tuple[int, ...]
    cms: tuple[float, ...]
    p_ref_minor: tuple[float, ...]
    minor_draws: tuple[int, ...]
    blocks: tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]]  # local indices 0..M-1 into cols

    @property
    def n_markers(self) -> int:
        return len(self.cols)

    def n_rotations_with_min_visible(self, min_visible: int = 4, min_hidden: int = 1) -> int:
        """Count how many of the 3 rotations yield >= min_visible and >= min_hidden markers."""
        tot = self.n_markers
        cnt = 0
        for b in self.blocks:
            nh = len(b)
            nv = tot - nh
            if nv >= min_visible and nh >= min_hidden:
                cnt += 1
        return cnt


def partition_three_blocks(n_markers: int) -> tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]]:
    """Partition 0..n_markers-1 in map order into 3 contiguous blocks of nearly equal size."""
    q, rem = divmod(n_markers, 3)
    sizes = [q + (1 if b < rem else 0) for b in range(3)]
    b0 = tuple(range(0, sizes[0]))
    b1 = tuple(range(sizes[0], sizes[0] + sizes[1]))
    b2 = tuple(range(sizes[0] + sizes[1], n_markers))
    return (b0, b1, b2)


def tile_intervals_dual_grid(
    chrom: int,
    cols: Sequence[int],
    bps: Sequence[int],
    cms: Sequence[float],
    p_ref_minor: Sequence[float],
    minor_draws: Sequence[int],
    region_sides: Sequence[int],
    *,
    width_cm: float = LOCAL_INTERVAL_CM,
    offset_cm: float = LOCAL_HALF_OFFSET_CM,
) -> list[TiledInterval]:
    """Tile one chromosome's eligible markers into 0.9 cM intervals on primary & offset grids.

    Intervals never cross masked-region sides (`region_sides`). Markers within each interval
    are sorted strictly by `(cm, bp, col)` and partitioned into 3 contiguous equal-count blocks.
    """
    n = len(cols)
    if n == 0:
        return []
    # Sort markers in canonical map order
    order = sorted(range(n), key=lambda i: (float(cms[i]), int(bps[i]), int(cols[i])))
    out: list[TiledInterval] = []
    for grid, off in ((0, 0.0), (1, offset_cm)):
        buckets: dict[tuple[int, int], list[int]] = defaultdict(list)
        for idx in order:
            cm_val = float(cms[idx])
            if cm_val < off:
                continue
            b_idx = int(math.floor((cm_val - off) / width_cm))
            side = int(region_sides[idx])
            buckets[(side, b_idx)].append(idx)
        for (side, b_idx) in sorted(buckets):
            idxs = buckets[(side, b_idx)]
            s_cm = round(off + b_idx * width_cm, 6)
            e_cm = round(s_cm + width_cm, 6)
            iv_cols = tuple(int(cols[i]) for i in idxs)
            iv_bps = tuple(int(bps[i]) for i in idxs)
            iv_cms = tuple(float(cms[i]) for i in idxs)
            iv_pref = tuple(float(p_ref_minor[i]) for i in idxs)
            iv_md = tuple(int(minor_draws[i]) for i in idxs)
            blocks = partition_three_blocks(len(idxs))
            iid = f"iv_c{chrom:02d}_g{grid}_s{side}_b{b_idx:04d}"
            out.append(TiledInterval(
                interval_id=iid,
                chrom=chrom,
                grid=grid,
                bin_index=b_idx,
                region_side=side,
                start_cm=s_cm,
                end_cm=e_cm,
                cols=iv_cols,
                bps=iv_bps,
                cms=iv_cms,
                p_ref_minor=iv_pref,
                minor_draws=iv_md,
                blocks=blocks,
            ))
    return out


# ---------------------------------------------------------------------------
# Effective sample size & perfect-recognition capacity helpers
# ---------------------------------------------------------------------------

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
    """Exact P(Binomial(n, p) >= k) computed cleanly without numerical underflow."""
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


def perfect_recognition_window_feasible(
    n_callable_families: int,
    n_callable_sites: int,
    branch_carrier_rate: float,
    *,
    min_eff: float = MIN_BRANCH_EFF_FAMILIES,
    min_sites: int = MIN_BRANCH_SITES,
) -> dict[str, Any]:
    """Evaluate whether a single window could support BOTH variants under perfect recognition.

    Under perfect recognition (p_i in {0, 1} for true carriers), each branch has
    sum(p) == n_eff == count of callable carrier families for that branch.
    We evaluate both:
    - `expected_ge_floor`: E[carriers per branch] = n_callable_families * branch_carrier_rate >= min_eff
      AND hard demographic floor n_callable_families >= 2 * min_eff (or >= min_eff) and n_callable_sites >= min_sites.
    - `prob_both_ge_floor`: approximate probability that TWO disjoint rare branches each with
      carrier rate `r` both reach >= ceil(min_eff) families in this window (upper-bounded by
      P(Bin(n, r) >= k)^2 via negative association of multinomial counts).
    """
    k_req = int(math.ceil(min_eff))
    if n_callable_sites < min_sites or n_callable_families < k_req:
        return {
            "demographic_hard_ok": False,
            "expected_per_branch": 0.0,
            "expected_ok": False,
            "prob_both_ok_upper": 0.0,
        }
    demog_ok = (n_callable_families >= 2 * k_req) and (n_callable_sites >= min_sites)
    exp_b = float(n_callable_families) * float(branch_carrier_rate)
    p_one = binomial_tail_ge_k(n_callable_families, min(1.0, branch_carrier_rate), k_req)
    # By negative association of Multinomial(n; r, r, 1-2r), P(X_A >= k and X_B >= k) <= P(X_A >= k) * P(X_B >= k)
    p_both_upper = (p_one * p_one) if (2.0 * branch_carrier_rate <= 1.0 + 1e-12 and demog_ok) else 0.0
    return {
        "demographic_hard_ok": bool(demog_ok),
        "expected_per_branch": round(exp_b, 3),
        "expected_ok": bool(demog_ok and exp_b >= min_eff),
        "prob_both_ok_upper": round(p_both_upper, 5),
    }
