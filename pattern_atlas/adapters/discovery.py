"""Read-only boundary between the pattern builders and the three Discovery packages."""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from adaptive_kinship import baselines
from adaptive_kinship.packed import load_packed_panel, load_tv_map, unpack_dosage
from adaptive_kinship.panels import digest as file_sha256, read as read_tsv
from genetic_kinship.reconstruction import FrequencyModel, haplotype, prepare
from genetic_kinship.reference import reference_counts
from genetic_network.intervals import IntervalRelease


def estimate_reference_frequencies(
    ref_dos: np.ndarray,
    error: float = 0.005,
    drift: float = 0.015,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Apply the atlas marker eligibility rule to the integrated reference model."""
    counts = reference_counts(ref_dos)
    model = FrequencyModel(error=error, reference_error=error, drift=drift)
    ref = prepare(counts, mode="integrated", model=model)
    eligible = ref.eligible & (ref.common | (counts.minor_profiles >= 2))
    return eligible, ref.mean, ref.variance, ~ref.common


MARKER_MAP = "grch37_1240k_std"


def read_intervals(release_dir: Path, expected_collection: str | None) -> IntervalRelease:
    """Bind the build to the historical graph and its separate review inventory."""
    collection = expected_collection
    if collection is None:
        collection = file_sha256(release_dir / "checksums.tsv")
    source = IntervalRelease(release_dir, collection=collection)
    if source.panel.build != "GRCh37":
        raise ValueError(f"Expected GRCh37 build, got {source.panel.build}")
    return source


def load_screened_release(
    release_dir: Path,
    roster_path: Path,
    expected_collection: str | None = None,
) -> dict[str, Any]:
    """Keep the original primary, unflagged roster and regional-only nominations."""
    source = read_intervals(release_dir, expected_collection)
    roster = read_tsv(roster_path)
    index, _ = source.screen(roster, reviews=("none",))
    if any(row["map_id"] != MARKER_MAP for row in source.regional_records):
        raise ValueError("Regional candidates must use the atlas marker map")
    # The complete graph constrains splits. Only screened endpoints can
    # contribute observations or nominate cores in the partitioner.
    return {
        "collection": source.registry.collection,
        "release": source.registry.release,
        "panel": source.panel,
        "roster": roster,
        "index": index,
        "relationships": source.relationships,
        "regional_records": list(source.regional(index, map_id=MARKER_MAP)),
        "links": [(link.a, link.b) for link in source.panel.links],
    }
