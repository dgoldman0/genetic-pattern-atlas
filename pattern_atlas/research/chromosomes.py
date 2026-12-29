"""Reference-only marker selection and reusable projections for a fixed set of rows."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Callable, Iterable, TypeVar

import numpy as np

from ..adapters.discovery import reference_statistics, unpack_dosage
from ..models.baselines import PCAModel, project_pca_ridge
from ..models.markers import TiledInterval, tile_intervals_dual_grid
from ..models.recognition import polarize_minor_draws
from ..models.short_ld import single_draws

Projection = tuple[np.ndarray, np.ndarray]
_T = TypeVar("_T")


def _by_chromosome(
    chroms: Iterable[int], fn: Callable[[int], _T], workers: int,
) -> dict[int, _T]:
    # Share the packed panel in memory. Finish all threads before forking scan workers.
    keys = tuple(dict.fromkeys(chroms))
    if workers <= 1 or len(keys) < 2:
        return {c: fn(c) for c in keys}
    with ThreadPoolExecutor(max_workers=min(len(keys), workers)) as pool:
        return dict(zip(keys, pool.map(fn, keys)))


def project_chromosomes(
    packed: np.ndarray, rows: np.ndarray, suite: dict[int, PCAModel], *, workers: int = 1,
) -> dict[int, Projection]:
    """Project rows once per fitted exclusion model, retaining scores and coverage.

    The result belongs to this panel, this row order and these fits. Standardization
    and any separate joint-chromosome exclusion remain with the caller.
    """
    def project(chrom: int) -> Projection:
        pcs, coverage = project_pca_ridge(packed, rows, suite[chrom])
        pcs.setflags(write=False)
        coverage.setflags(write=False)
        return pcs, coverage

    return _by_chromosome(suite, project, workers)


@dataclass(frozen=True, slots=True)
class ReferenceMarker:
    col: int
    bp: int
    cm: float
    maf: float
    minor_draw: int
    side: int


def reference_markers(
    packed: np.ndarray,
    ref_rows: np.ndarray,
    axis: tuple[np.ndarray, np.ndarray],
    positions: dict[int, int],
    regions: dict[int, int],
) -> tuple[ReferenceMarker, ...]:
    """Use reference rows alone for eligibility, smoothed frequency and polarity."""
    cms, cols = axis
    markers = []
    for begin in range(0, len(cols), 512):
        batch = cols[begin:begin + 512]
        stats = reference_statistics(unpack_dosage(packed, ref_rows, batch))
        for j in np.flatnonzero(stats.eligible):
            col = int(batch[j])
            if col in positions:
                freq = float(stats.smoothed[j])
                markers.append(ReferenceMarker(
                    col, int(positions[col]), float(cms[begin + j]), min(freq, 1.0 - freq),
                    int(freq < 0.5), int(regions.get(col, 0)),
                ))
    return tuple(markers)


def chromosome_markers(
    packed: np.ndarray,
    ref_rows: np.ndarray,
    axes: dict[int, tuple[np.ndarray, np.ndarray]],
    positions: dict[int, int],
    regions: dict[int, int],
    *,
    workers: int = 1,
) -> dict[int, tuple[ReferenceMarker, ...]]:
    """Prepare one reference table per chromosome before splitting its work."""
    def select(c: int) -> tuple[ReferenceMarker, ...]:
        return reference_markers(packed, ref_rows, axes[c], positions, regions)

    return _by_chromosome(axes, select, workers)


def tile_reference_markers(
    chrom: int, markers: Iterable[ReferenceMarker], *, width_cm: float, offset_cm: float,
) -> list[TiledInterval]:
    """Tile an already selected subset without changing marker polarity or map order."""
    selected = tuple(markers)
    return tile_intervals_dual_grid(
        chrom, [m.col for m in selected], [m.bp for m in selected], [m.cm for m in selected],
        [m.maf for m in selected], [m.minor_draw for m in selected], [m.side for m in selected],
        width_cm=width_cm, offset_cm=offset_cm,
    )


def minor_draw_matrix(
    packed: np.ndarray, rows: np.ndarray, markers: Iterable[ReferenceMarker],
) -> tuple[dict[int, int], np.ndarray]:
    """Unpack only requested markers, returning their column index and polarized draws."""
    selected = tuple(markers)
    cols = np.array([m.col for m in selected], dtype=np.int64)
    minor = np.array([m.minor_draw for m in selected], dtype=np.int8)
    draws = np.empty((len(rows), len(cols)), dtype=np.int8)
    for begin in range(0, len(cols), 512):
        block = slice(begin, begin + 512)
        raw = single_draws(unpack_dosage(packed, rows, cols[block]))
        draws[:, block] = polarize_minor_draws(raw, minor[block])
    return {m.col: i for i, m in enumerate(selected)}, draws
