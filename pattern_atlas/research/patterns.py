"""Chromosome indexes for short templates, rare clusters and local combinations."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from .. import AtlasStore
from ..builders.inputs import CHROMS, grouped_templates
from ..models.recognition import RareCluster, extract_rare_clusters


@dataclass(frozen=True)
class PatternIndex:
    clusters: dict[int, list[RareCluster]]
    windows: dict[int, list[dict[str, Any]]]
    combinations: dict[int, list[dict[str, Any]]]


def index_patterns(store: AtlasStore) -> PatternIndex:
    """Preserve template ranks, map order and the constituent order of each combination."""
    clusters = {c: [] for c in CHROMS}
    for cluster in extract_rare_clusters(store):
        clusters[cluster.chrom].append(cluster)

    groups = grouped_templates(store)
    windows = {c: [] for c in CHROMS}
    for chrom in CHROMS:
        for (start, end), group in sorted(groups[chrom].items()):
            ordered = sorted(group, key=lambda v: v.metadata["template_rank"])
            payloads = [store.profiles[v.profile_digest] for v in ordered]
            first = payloads[0]
            for data in payloads[1:]:
                if not all(np.array_equal(first[k], data[k]) for k in ("cols", "p_ref")):
                    raise ValueError(f"Template grid mismatch at chromosome {chrom}, {start}-{end} cM")
            windows[chrom].append({
                "vids": [v.vertex_id for v in ordered],
                "start_cm": float(start),
                "end_cm": float(end),
                "cols": first["cols"],
                "p_ref": first["p_ref"],
                "seq": np.stack([p["seq"] for p in payloads]),
            })

    combinations = {c: [] for c in CHROMS}
    for vid, v in sorted(store.vertices.items()):
        if v.builder == "local_combination":
            combinations[v.chrom].append({
                "vid": vid,
                "parts": list(v.metadata["parts"]),
                "search": v.metadata["support"]["search"],
            })
    return PatternIndex(clusters, windows, combinations)


def mapped_windows(
    patterns: PatternIndex, positions: dict[int, int], regions: dict[int, int],
) -> dict[int, list[dict[str, Any]]]:
    """Attach coordinates to ranked windows whose mapped markers share one region."""
    result: dict[int, list[dict[str, Any]]] = {chrom: [] for chrom in patterns.windows}
    for chrom, windows in patterns.windows.items():
        for window in windows:
            cols = [int(c) for c in window["cols"]]
            mapped = [c for c in cols if c in positions]
            sides = {regions.get(c, 0) for c in mapped}
            if len(sides) != 1 or min(sides) < 0:
                continue
            bps = [positions[c] for c in mapped]
            result[chrom].append({
                **window, "cols": cols, "start_bp": min(bps), "end_bp": max(bps),
                "side": next(iter(sides)), "n_templates": len(window["vids"]),
                "p_ref": np.asarray(window["p_ref"], dtype=np.float64),
            })
    return result
