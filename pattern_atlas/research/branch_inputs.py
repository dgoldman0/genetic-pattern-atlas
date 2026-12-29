"""Bind the branch reports to the verified catalog and its dated family partition."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ..adapters.discovery import file_sha256
from ..builders.partition import representative_rows
from ..models.dating import DatingDistribution, parse_dating_distribution
from ..models.sampling import FoldAssignment, build_site_family_folds
from .inputs import CatalogInputs, catalog_pins, load_catalog

BIOGRAPHIES_JSON_PIN = "e047ea7d69f3f4c062f26f483cb6ae1d0d4fcb5c3e25474b6078aace79003ff7"
HIERARCHICAL_JSON_PIN = "c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168"


@dataclass(frozen=True)
class DatedPartition:
    """Panel rows are in original panel order. Metadata keys are panel row numbers."""

    all_entries: list[list[Any]]
    panel_rows: np.ndarray
    row_to_idx: dict[int, int]
    fit_all: list[list[Any]]
    ref_all: list[list[Any]]
    cat_all: list[list[Any]]
    fit_reps: list[list[Any]]
    held_reps: list[list[Any]]
    region_by_row: dict[int, int]
    assay_by_row: dict[int, int]
    window_by_row: dict[int, int]
    dating_by_row: dict[int, DatingDistribution]
    site_by_row: dict[int, int]
    country_by_row: dict[int, str]
    parse_sources: dict[str, int]
    folds: FoldAssignment


def dated_partition(data: CatalogInputs, *, n_folds: int, seed_tag: str) -> DatedPartition:
    """Use panel geography and keep the pooled representatives in combined family order."""
    roles = data.plan["roles"]
    fit, ref, cat = roles["fit"], roles["reference"], roles["catalog"]
    fit_reps = representative_rows(fit)
    entries = sorted(ref + cat + fit, key=lambda row: int(row[0]))
    rows = np.array([int(r[0]) for r in entries], dtype=np.int64)
    members = data.cohort.members
    regions = {m.panel_row: m.region(prefer_registry=False) for m in members}
    assays = {m.panel_row: m.assay for m in members}
    dates = {
        m.panel_row: parse_dating_distribution(
            mean_ce=float(m.registry["mean_ce"]),
            panel_early=m.roster.get("early"),
            panel_late=m.roster.get("late"),
            date_str=m.registry.get("date"),
        )
        for m in members
    }
    windows = {row: date.point_window for row, date in dates.items()}
    sources = Counter(date.source for date in dates.values())
    folds = build_site_family_folds(
        fit, fit_reps, cat, regions, assays, windows, n_folds=n_folds, seed_tag=seed_tag,
    )
    return DatedPartition(
        all_entries=entries, panel_rows=rows, row_to_idx={int(row): i for i, row in enumerate(rows)},
        fit_all=fit, ref_all=ref, cat_all=cat, fit_reps=fit_reps, held_reps=representative_rows(fit + ref),
        region_by_row=regions, assay_by_row=assays, window_by_row=windows, dating_by_row=dates,
        site_by_row={m.panel_row: m.site_id for m in members},
        country_by_row={m.panel_row: m.roster.get("country") or "Unknown" for m in members},
        parse_sources=dict(sorted(sources.items())), folds=folds,
    )


def load_branch_inputs(
    store_dir: Path,
    panel_dir: Path,
    release_dir: Path,
    *,
    biographies_json: Path | None = None,
    hierarchical_json: Path | None = None,
) -> tuple[CatalogInputs, DatedPartition, dict[str, str]]:
    """Check inherited reports and return the original digest keys used by both programs."""
    pins = catalog_pins()
    digests = {
        "catalog_manifest": pins["store_manifest"], "collection": pins["collection"],
        "merge_manifest.tsv": pins["merge_manifest"], "markers.snp": pins["markers_snp"],
        "panel.tsv": pins["panel_tsv"], "panel.npz": pins["panel_npz"],
    }
    for name, path, expected in (
        ("biographies.json", biographies_json, BIOGRAPHIES_JSON_PIN),
        ("hierarchical.json", hierarchical_json, HIERARCHICAL_JSON_PIN),
    ):
        if path is not None:
            if file_sha256(path) != expected:
                raise ValueError(f"{name} digest mismatch")
            digests[name] = expected
    data = load_catalog(store_dir, panel_dir, release_dir)
    return data, dated_partition(data, n_folds=5, seed_tag="branches-folds-v1"), digests
