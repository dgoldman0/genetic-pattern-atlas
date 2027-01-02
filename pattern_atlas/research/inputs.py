"""Load the pinned descriptive catalog and its public observations once per study."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from .. import AtlasStore
from ..adapters.discovery import (
    CATALOG_REVIEW_PRESETS, file_sha256, load_packed_panel, physical_regions,
    read_intervals, reviewed_burials, screen_catalog_release, toolkit_versions,
)
from ..builders.inputs import (
    AKBARI_BUNDLE_PINS, AKBARI_COLLECTION, AKBARI_GRAPH, CHROMS, COLLECTION, GRID,
    PINS, REFIT_COLLECTION, REFIT_GRAPH, VERSIONS,
)
from ..builders.partition import check_partition, partition_catalog_release
from .cohorts import Cohort, assemble_cohort
from .pins import AKBARI_MANIFEST, REFIT_MANIFEST, STORE_MANIFEST_PIN

# The archived catalog records its own toolkit even when new builds use newer wheels.
TOOLKIT_PIN = {"adaptive_kinship": "0.4.1", "genetic_network": "0.8.5", "genetic_kinship": "0.2.5"}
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


def verify_catalog_inputs(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
    *,
    strict_toolkit_pin: bool = False,
    collection: str = COLLECTION,
) -> dict[str, str]:
    """Reject mixed catalog, benchmark, or registry data inputs before loading arrays.

    Always verifies every data SHA-256 pin (`manifest.json`, `checksums.tsv`, and the four
    genotype bundle files) and returns the live imported Discovery toolkit versions. Set
    `strict_toolkit_pin=True` to require the toolkit versions associated with the selected catalog.
    """
    versions = toolkit_versions()
    pins = catalog_pins(collection)
    toolkit = VERSIONS if collection in (REFIT_COLLECTION, AKBARI_COLLECTION) else TOOLKIT_PIN
    if strict_toolkit_pin and versions != toolkit:
        raise ValueError(f"Expected pinned Discovery toolkit {toolkit}, got {versions}")
    if file_sha256(store_dir / "manifest.json") != pins["store_manifest"]:
        raise ValueError("Store manifest digest mismatch")
    if file_sha256(release_dir / "checksums.tsv") != collection:
        raise ValueError("Genetic Networks collection mismatch")
    bundle = AKBARI_BUNDLE_PINS if collection == AKBARI_COLLECTION else PINS["catalog"]
    for name in ("merge_manifest.tsv", "panel.tsv", "panel.npz", "markers.snp"):
        expected = GRID if name == "markers.snp" else bundle[name]
        if file_sha256(panel_dir / name) != expected:
            raise ValueError(f"Panel input mismatch: {name}")
    return versions


def load_catalog(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
    *,
    load_incidences: bool = False,
    strict_toolkit_pin: bool = False,
    collection: str = COLLECTION,
) -> CatalogInputs:
    """Keep archived analyses on their original fit unless a new collection is requested."""
    versions = verify_catalog_inputs(
        store_dir, panel_dir, release_dir, strict_toolkit_pin=strict_toolkit_pin, collection=collection,
    )
    store = AtlasStore.load(store_dir, load_profiles=True, load_incidences=load_incidences)
    source = read_intervals(release_dir, collection)
    corrections = {}
    if collection == REFIT_COLLECTION:
        if source.registry.release != REFIT_GRAPH:
            raise ValueError("Wrong graph for the refit")
        corrections = reviewed_burials(source)
    elif collection == AKBARI_COLLECTION:
        if source.registry.release != AKBARI_GRAPH:
            raise ValueError("Wrong graph for the Akbari catalog")
        corrections = reviewed_burials(source)
    packed, roster, tv = load_packed_panel(panel_dir)
    markers = panel_dir / "markers.snp"
    release = screen_catalog_release(
        source, roster, markers, reviews=CATALOG_REVIEW_PRESETS[REVIEW_POLICY],
    )
    plan, census = partition_catalog_release(release, CHROMS, review_policy=REVIEW_POLICY)
    check_partition(store, plan)
    # Slot four is auxiliary dating metadata. It plays no part in fitting or family splits.
    # Suppress the raw millennium when the reviewed range crosses the boundary.
    for entries in plan["roles"].values():
        for entry in entries:
            if entry[6] in corrections:
                early, late = corrections[entry[6]]
                entry[4] = early // 1000 if early // 1000 == late // 1000 else None
    cohort = assemble_cohort(plan, roster, source.panel.people, reviewed_burials=corrections)
    positions, regions = physical_regions(markers)
    return CatalogInputs(store, plan, census, cohort, packed, tv, positions, regions, versions)


def catalog_pins(collection: str = COLLECTION) -> dict[str, str]:
    """Return source identities in the vocabulary of the completed audit reports."""
    if collection == COLLECTION:
        manifest, bundle = STORE_MANIFEST_PIN, PINS["catalog"]
    elif collection == REFIT_COLLECTION:
        manifest, bundle = REFIT_MANIFEST, PINS["catalog"]
    elif collection == AKBARI_COLLECTION:
        manifest, bundle = AKBARI_MANIFEST, AKBARI_BUNDLE_PINS
    else:
        raise ValueError("Unknown catalog collection")
    return {
        "store_manifest": manifest,
        "collection": collection,
        "merge_manifest": bundle["merge_manifest.tsv"],
        "markers_snp": GRID,
        "panel_tsv": bundle["panel.tsv"],
        "panel_npz": bundle["panel.npz"],
    }
