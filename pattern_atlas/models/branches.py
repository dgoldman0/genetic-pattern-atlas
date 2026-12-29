"""Duration comparisons and perfect-recognition capacity for autosomal branches."""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any, Sequence

# Retain the original public names for callers of the branch API.
from .dating import (
    GRID_END_CE, GRID_START_CE, N_GRID_WINDOWS, WINDOW_WIDTH_YR, DatingDistribution,
    grid_window_bounds, grid_window_index, grid_window_label, parse_dating_distribution,
)
from .markers import (
    LOCAL_HALF_OFFSET_CM, LOCAL_INTERVAL_CM, MASKED_BP as MASKED_BP_WINDOWS,
    TiledInterval, partition_three_blocks, tile_intervals_dual_grid,
)
from .sampling import (
    FoldAssignment, binomial_tail_ge_k, build_site_family_folds, deterministic_hex,
    deterministic_seed, kish_effective_count,
)

DURATIONS_YR: tuple[int, ...] = (500, 1000, 2000, 4000, 8000)
PRIMARY_DURATION_YR: int = 1000
MAX_INTERVENING_BLOCK_YR: int = 1000

LONGER_MAX_SPAN_CM: float = 2.5

# Pre-registered adequacy floor per branch per required window
MIN_BRANCH_EFF_FAMILIES: float = 8.0
MIN_BRANCH_SUM_PROB: float = 8.0
MIN_BRANCH_SITES: int = 2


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
