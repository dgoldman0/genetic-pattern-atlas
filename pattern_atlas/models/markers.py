"""Atlas exclusion regions, marker intervals and visible-marker co-occurrence."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import math
from typing import Sequence

import numpy as np

LOCAL_INTERVAL_CM: float = 0.9
LOCAL_HALF_OFFSET_CM: float = 0.45
MASKED_BP = {6: (25_000_000, 35_000_000), 8: (7_000_000, 13_000_000)}


def in_masked_region(chrom: int, start_bp: float, end_bp: float) -> bool:
    """Test inclusive overlap with a structural exclusion on the catalog marker map."""
    bounds = MASKED_BP.get(chrom)
    return bounds is not None and start_bp <= bounds[1] and end_bp >= bounds[0]


@dataclass(frozen=True)
class TiledInterval:
    """A map interval on the primary (grid=0) or offset (grid=1) tiling."""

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
    """Tile a chromosome on primary and offset grids, with a default width of 0.9 cM.

    Intervals never cross masked-region sides (`region_sides`). Markers within each interval
    are sorted strictly by `(cm, bp, col)` and partitioned into 3 contiguous equal-count blocks.
    """
    n = len(cols)
    if any(len(values) != n for values in (bps, cms, p_ref_minor, minor_draws, region_sides)):
        raise ValueError("Marker arrays must have the same length")
    if not math.isfinite(width_cm) or width_cm <= 0 or not math.isfinite(offset_cm):
        raise ValueError("Tiling requires a positive finite width and a finite offset")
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


def marker_pair_counts(draws: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Count jointly observed draws, joint minor calls and minor calls at the first marker.

    The input contains -1 for missing draws and 0 or 1 for observed draws. At
    (i, j) the third matrix counts minor calls at i among rows observed at both
    markers. Its transpose gives the corresponding count at j.
    """
    obs = (draws >= 0).astype(np.float64)
    minor = (draws == 1).astype(np.float64)
    return obs.T @ obs, minor.T @ minor, minor.T @ obs


def prescreen_visible_components(
    minor_draws: np.ndarray,
    *,
    z_pair_min: float = 2.5,
    min_joint: int = 3,
    min_callable: int = 16,
    min_comp_size: int = 4,
    max_comp_size: int = 24,
) -> list[tuple[int, ...]]:
    """Fast vectorized pairwise co-occurrence screen extracting coupled visible components.

    `minor_draws`: (N, M) int8 in {-1, 0, 1}. Uses BLAS matmuls (~40 us for N=320, M=30).
    Returns sorted list of tuples of local marker indices with size >= `min_comp_size`.
    """
    n, m = minor_draws.shape
    if m < min_comp_size or n < min_callable:
        return []
    n_pair, k_pair, k_i = marker_pair_counts(minor_draws)
    k_j = k_i.T
    denom = np.maximum(n_pair, 1.0)
    exp_pair = (k_i * k_j) / denom
    var_pair = exp_pair * np.maximum(n_pair - k_i, 0.0) * np.maximum(n_pair - k_j, 0.0) / np.maximum(
        n_pair * (n_pair - 1.0), 1.0
    )
    z_pair = np.where(var_pair > 1e-12, (k_pair - exp_pair) / np.sqrt(np.maximum(var_pair, 1e-12)), 0.0)
    np.fill_diagonal(z_pair, 0.0)

    adj = (n_pair >= min_callable) & (k_pair >= min_joint) & (z_pair >= z_pair_min)
    if not adj.any():
        return []

    visited = [False] * m
    comps: list[tuple[int, ...]] = []
    for start in range(m):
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
        if len(comp) >= min_comp_size:
            if len(comp) > max_comp_size:
                # Deterministically retain highest total positive-z degree markers
                sub_z = np.maximum(z_pair[np.ix_(comp, comp)], 0.0).sum(axis=1)
                order = sorted(range(len(comp)), key=lambda idx: (-float(sub_z[idx]), comp[idx]))
                comp = sorted(comp[idx] for idx in order[:max_comp_size])
            else:
                comp.sort()
            comps.append(tuple(comp))
    comps.sort()
    return comps
