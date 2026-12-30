"""Canonical component identities shared by catalog queries and numerical models."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
from typing import Any

from .format import content_id


def pattern_node_id(chroms: tuple[int, ...], pattern_ids: tuple[str, ...]) -> str:
    """Deterministic content-addressed identifier for a set of chromosome and pattern pairs."""
    canon = sorted(zip(chroms, pattern_ids, strict=True))
    payload = "|".join(f"{c}:{pid}" for c, pid in canon).encode("utf-8")
    return f"hpat_{sha256(payload).hexdigest()[:12]}"


@dataclass(frozen=True)
class RareComponent:
    """Marker and vertex identities before conversion to numerical arrays."""
    cluster_id: str
    chrom: int
    cols: tuple[int, ...]
    bps: tuple[int, ...]
    cms: tuple[float, ...]
    minor_draws: tuple[int, ...]
    p_ref_minor: tuple[float, ...]
    vertex_ids: tuple[str, ...]
    pair_local_indices: tuple[tuple[int, int], ...]


def rare_components(store: Any) -> list[RareComponent]:
    """Assemble connected components of `rare_pair` vertices from an AtlasStore."""
    rare_verts = {vid: v for vid, v in store.vertices.items() if v.builder == "rare_pair"}
    if not rare_verts:
        return []

    col_meta: dict[int, tuple[int, int, float, int, float]] = {}
    col_to_vids: dict[int, list[str]] = defaultdict(list)
    for vid, v in sorted(rare_verts.items()):
        markers = v.metadata.get("markers")
        if not markers or len(markers) != 2:
            raise ValueError(f"Expected 2 marker records on rare_pair vertex {vid}")
        for m in markers:
            col = int(m["col"])
            draw = int(m["draw"])
            p_ref = float(m["p_ref"])
            p_minor = p_ref if draw == 1 else (1.0 - p_ref)
            rec = (int(v.chrom), int(m["bp"]), float(m["cm"]), draw, float(p_minor))
            prev = col_meta.get(col)
            if prev is not None:
                if prev[0] != rec[0] or prev[1] != rec[1] or prev[3] != rec[3]:
                    raise ValueError(f"Conflicting marker metadata on column {col}: {prev} vs {rec}")
            else:
                col_meta[col] = rec
            col_to_vids[col].append(vid)

    adj: dict[str, set[str]] = defaultdict(set)
    for vids in col_to_vids.values():
        if len(vids) > 1:
            for a in vids:
                adj[a].update(vids)
                adj[a].discard(a)

    seen: set[str] = set()
    clusters: list[RareComponent] = []
    for vid in sorted(rare_verts):
        if vid in seen:
            continue
        stack = [vid]
        comp: list[str] = []
        while stack:
            cur = stack.pop()
            if cur in seen:
                continue
            seen.add(cur)
            comp.append(cur)
            stack.extend(sorted(adj[cur] - seen))
        comp.sort()
        cols_set = {int(m["col"]) for x in comp for m in rare_verts[x].metadata["markers"]}
        ordered = sorted(cols_set, key=lambda c: (col_meta[c][1], c))
        chrom = col_meta[ordered[0]][0]
        if any(col_meta[c][0] != chrom for c in ordered):
            raise ValueError(f"Cross-chromosome rare cluster containing {comp[0]}")
        local_idx = {c: i for i, c in enumerate(ordered)}
        pairs = []
        for x in comp:
            m0, m1 = rare_verts[x].metadata["markers"]
            i0, i1 = local_idx[int(m0["col"])], local_idx[int(m1["col"])]
            pairs.append((min(i0, i1), max(i0, i1)))
        clusters.append(RareComponent(
            cluster_id=content_id("rcl", [chrom, ordered]),
            chrom=chrom,
            cols=tuple(ordered),
            bps=tuple(col_meta[c][1] for c in ordered),
            cms=tuple(col_meta[c][2] for c in ordered),
            minor_draws=tuple(col_meta[c][3] for c in ordered),
            p_ref_minor=tuple(col_meta[c][4] for c in ordered),
            vertex_ids=tuple(comp),
            pair_local_indices=tuple(pairs),
        ))
    clusters.sort(key=lambda c: (c.chrom, int(c.bps[0]), int(c.cols[0])))
    return clusters


@dataclass(frozen=True)
class CatalogMember:
    chrom: int
    vertices: tuple[str, ...]


@dataclass(frozen=True)
class MarkerState:
    """An exact allele sequence on a physical marker grid, independent of catalog fits."""
    build: str
    chrom: int
    positions: tuple[int, ...]
    sequence: str
    grid_sha256: str
    cols: tuple[int, ...]
    first_allele: tuple[int, ...]
    source: str
    record: str

    @property
    def identifier(self) -> str:
        # Sample, window rank and allele coding can change without changing the state.
        return content_id("state", [self.build, self.chrom, self.positions, self.sequence])


def catalog_members(store: Any) -> dict[str, CatalogMember]:
    """Resolve study tokens to their locus and underlying catalog vertex IDs."""
    members = {}
    windows = defaultdict(list)
    for vid, vertex in store.vertices.items():
        if vertex.chrom is None:
            continue
        members[vid] = CatalogMember(vertex.chrom, (vid,))
        if vertex.builder == "local_combination":
            members[f"lc:{vid}"] = members[vid]
        elif vertex.builder == "short_ld" and "template_rank" in vertex.metadata:
            windows[vertex.chrom, vertex.start_cm, vertex.end_cm].append(vertex)
    # Evolution uses the first template's ID for the entire window. State sN
    # selects the Nth ranked template, which may be a different vertex.
    for group in windows.values():
        group.sort(key=lambda v: v.metadata["template_rank"])
        for rank, vertex in enumerate(group, 1):
            members[f"sld:{group[0].vertex_id}:s{rank}"] = members[vertex.vertex_id]
    for component in rare_components(store):
        # The recognition fit supplies the state. The store identifies its
        # marker component, which is shared by both possible fitted states.
        for state in (1, 2):
            members[f"{component.cluster_id}:h{state}"] = CatalogMember(
                component.chrom, component.vertex_ids,
            )
    return members
