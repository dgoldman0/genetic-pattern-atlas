"""Calendar dates, uncertainty intervals and the Atlas 500-year time grid."""
from __future__ import annotations

from dataclasses import dataclass
import math
import re

import numpy as np

# Fixed calendar grid from 8000 BCE to 2000 CE in 500-year steps, upper endpoint excluded.
GRID_START_CE: int = -8000
GRID_END_CE: int = 2000
WINDOW_WIDTH_YR: int = 500
N_GRID_WINDOWS: int = (GRID_END_CE - GRID_START_CE) // WINDOW_WIDTH_YR  # 20 windows: [-8000,-7500)..[1500,2000)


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
    """Parse exact calendar dating bounds/segments from numeric bounds or a registry date string."""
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
