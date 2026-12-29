"""Load the pinned descriptive catalog and its public observations once per study."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from .. import AtlasStore
from ..adapters.discovery import (
    CATALOG_REVIEW_PRESETS, file_sha256, load_packed_panel, physical_regions,
    read_intervals, screen_catalog_release, toolkit_versions,
)
from ..builders.inputs import CHROMS, COLLECTION, GRID, PINS, VERSIONS
from ..builders.partition import check_partition, partition_catalog_release
from .cohorts import Cohort, assemble_cohort

STORE_MANIFEST_PIN = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
TOOLKIT_PIN = VERSIONS
REVIEW_POLICY = "catalog_with_udg_damage"


@dataclass(frozen=True)
class CatalogInputs:
    """Verified read-only source data. Study-specific splits and fits belong to callers."""

    store: AtlasStore
    plan: dict[str, Any]
    census: dict[str, Any]
    cohort: Cohort
    packed: np.ndarray
    tv: dict[int, tuple[np.ndarray, np.ndarray]]
    positions: dict[int, int]
    regions: dict[int, int]
    versions: dict[str, str]


def verify_catalog_inputs(store_dir: Path, panel_dir: Path, release_dir: Path) -> dict[str, str]:
    """Reject mixed catalog, benchmark, or registry inputs before loading arrays."""
    versions = toolkit_versions()
    if versions != TOOLKIT_PIN:
        raise ValueError(f"Expected pinned Discovery toolkit {TOOLKIT_PIN}, got {versions}")
    if file_sha256(store_dir / "manifest.json") != STORE_MANIFEST_PIN:
        raise ValueError("Store manifest digest mismatch")
    if file_sha256(release_dir / "checksums.tsv") != COLLECTION:
        raise ValueError("Genetic Networks collection mismatch")
    for name in ("merge_manifest.tsv", "panel.tsv", "panel.npz", "markers.snp"):
        expected = GRID if name == "markers.snp" else PINS["catalog"][name]
        if file_sha256(panel_dir / name) != expected:
            raise ValueError(f"Panel input mismatch: {name}")
    return versions


def load_catalog(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
    *,
    load_incidences: bool = False,
) -> CatalogInputs:
    """Bind primary assays to the catalog's actual roles and nuclear families."""
    versions = verify_catalog_inputs(store_dir, panel_dir, release_dir)
    store = AtlasStore.load(store_dir, load_profiles=True, load_incidences=load_incidences)
    source = read_intervals(release_dir, COLLECTION)
    packed, roster, tv = load_packed_panel(panel_dir)
    markers = panel_dir / "markers.snp"
    release = screen_catalog_release(
        source, roster, markers, reviews=CATALOG_REVIEW_PRESETS[REVIEW_POLICY],
    )
    plan, census = partition_catalog_release(release, CHROMS, review_policy=REVIEW_POLICY)
    check_partition(store, plan)
    cohort = assemble_cohort(plan, roster, source.panel.people)
    positions, regions = physical_regions(markers)
    return CatalogInputs(store, plan, census, cohort, packed, tv, positions, regions, versions)


def catalog_pins() -> dict[str, str]:
    """Return source identities in the vocabulary of the completed audit reports."""
    return {
        "store_manifest": STORE_MANIFEST_PIN,
        "collection": COLLECTION,
        "merge_manifest": PINS["catalog"]["merge_manifest.tsv"],
        "markers_snp": GRID,
        "panel_tsv": PINS["catalog"]["panel.tsv"],
        "panel_npz": PINS["catalog"]["panel.npz"],
    }
