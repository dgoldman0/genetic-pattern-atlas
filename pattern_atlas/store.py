"""Canonical schema: 1 AtlasStore with strict provenance, anti-leakage, and read-only queries.

Runs with Python 3.10+ standard library only. Binary NumPy allele profiles
(`profiles.npz`) are optional: `load(..., load_profiles=False)` verifies the
SHA-256 digest of `profiles.npz` without importing NumPy.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import io
import json
import math
import shutil
from pathlib import Path
from typing import Any, Iterable
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from .projections import Projections
from .format import (
    FIT_ONLY_ROLES,
    REVIEW_ORDER,
    REVIEW_RANK,
    SCHEMA_VERSION,
    VALID_COPY_RESOLUTIONS,
    VALID_EDGE_RELATIONS,
    VALID_SPLIT_ROLES,
    VALID_VERTEX_KINDS,
    EvidenceBlock,
    PatternEdge,
    PatternVertex,
    PersonPatternIncidence,
    PersonRecord,
    canonical_json,
)


class StoreInvariantError(ValueError):
    """Raised when a record violates provenance, anti-leakage, or accounting invariants."""


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise StoreInvariantError(message)


def _finite_prob(value: float | None, name: str) -> None:
    if value is None:
        return
    _require(math.isfinite(value) and -1e-9 <= value <= 1.0 + 1e-9, f"Invalid probability {name}={value}")


class AtlasStore:
    """In-memory and verifiable on-disk canonical schema: 1 pattern-graph store."""

    def __init__(self, name: str = "genetic-pattern-atlas", metadata: dict[str, Any] | None = None):
        self.name = str(name)
        self.metadata: dict[str, Any] = dict(metadata or {})
        self.blocks: dict[str, EvidenceBlock] = {}
        self.vertices: dict[str, PatternVertex] = {}
        self._incidences: dict[tuple[str, str, str, str, str], PersonPatternIncidence] = {}
        self.edges: dict[str, PatternEdge] = {}
        self.profiles: dict[str, dict[str, Any]] = {}

        self.projections: Projections | None = None
        self._profile_source: tuple[Path, dict[str, Any]] | None = None
        self._incidences_loaded = True
        self._person_role: dict[str, str] = {}
        self._person_unit: dict[str, str] = {}
        self._unit_role: dict[str, str] = {}
        self._fit_view_people: dict[str, set[str]] = defaultdict(set)

    @property
    def person_roles(self) -> dict[str, str]:
        return self._person_role.copy()

    def family_unit(self, person_id: str) -> str:
        return self._person_unit[person_id]

    @property
    def incidences(self) -> list[PersonPatternIncidence]:
        return [self._incidences[k] for k in sorted(self._incidences)]

    def register_person(
        self,
        person_id: str,
        split_role: str,
        family_unit: str | None = None,
        fit_view: str | None = None,
    ) -> None:
        """Bind a biological person and their atomic nuclear-family unit to one global split_role."""
        _require(split_role in VALID_SPLIT_ROLES, f"Unknown split_role {split_role!r}")
        unit = family_unit or person_id

        prev_role = self._person_role.get(person_id)
        if prev_role is not None:
            _require(
                prev_role == split_role,
                f"Split leakage: person {person_id!r} assigned to both {prev_role!r} and {split_role!r}",
            )
        else:
            self._person_role[person_id] = split_role

        prev_unit = self._person_unit.get(person_id)
        if prev_unit is not None:
            _require(prev_unit == unit, f"Conflicting family_unit for {person_id!r}: {prev_unit!r} vs {unit!r}")
        else:
            self._person_unit[person_id] = unit

        prev_u_role = self._unit_role.get(unit)
        if prev_u_role is not None:
            _require(
                prev_u_role == split_role,
                f"Nuclear-family split leakage: unit {unit!r} straddles {prev_u_role!r} and {split_role!r}",
            )
        else:
            self._unit_role[unit] = split_role

        if fit_view is not None:
            _require(
                split_role in FIT_ONLY_ROLES,
                f"Non-fit person {person_id!r} ({split_role!r}) cannot register in fit_view {fit_view!r}",
            )
            self._fit_view_people[fit_view].add(person_id)

    def add_block(self, block: EvidenceBlock) -> None:
        _require(block.split_role in VALID_SPLIT_ROLES, f"Invalid split_role {block.split_role!r}")
        _require(block.n_markers >= 0, f"Negative n_markers on {block.block_id}")
        _require(block.end_cm >= block.start_cm, f"Inverted interval on {block.block_id}")
        existing = self.blocks.get(block.block_id)
        if existing is not None:
            _require(existing == block, f"Conflicting duplicate block_id {block.block_id}")
            return
        self.blocks[block.block_id] = block

    def add_vertex(self, vertex: PatternVertex) -> None:
        _require(vertex.kind in VALID_VERTEX_KINDS, f"Invalid vertex kind {vertex.kind!r}")
        _require(vertex.copy_resolution in VALID_COPY_RESOLUTIONS, f"Invalid copy_resolution {vertex.copy_resolution!r}")
        _require(vertex.version >= 1, f"Invalid version {vertex.version}")
        _require(len(vertex.evidence_block_ids) > 0, f"Vertex {vertex.vertex_id} has no evidence_block_ids")
        for bid in vertex.evidence_block_ids:
            _require(bid in self.blocks, f"Vertex {vertex.vertex_id} references unknown block {bid}")
            blk = self.blocks[bid]
            _require(
                blk.split_role != "evaluation",
                f"Evaluation leakage into vertex {vertex.vertex_id} via block {bid}",
            )
            if vertex.kind in ("core_segment", "branch_extension", "local_haplotype", "observed_pair"):
                _require(
                    blk.split_role in FIT_ONLY_ROLES,
                    f"Atomic vertex {vertex.vertex_id} must fit only on {sorted(FIT_ONLY_ROLES)}, got {blk.split_role!r}",
                )
        if vertex.builder in ("local_combination", "rare_pair"):
            expected = "observed_pair" if vertex.builder == "rare_pair" else "compound_branch"
            _require(vertex.kind == expected and vertex.chrom is not None and vertex.chroms == (vertex.chrom,),
                     "Expected a single-chromosome local pattern")
            _require(vertex.copy_resolution == "unresolved_pseudohaploid", "Local phase must stay open")
            _require(all(self.blocks[b].split_role == "catalog" for b in vertex.evidence_block_ids),
                     "Local discovery requires catalog observations")
            field = "parts" if vertex.builder == "local_combination" else "markers"
            atoms = vertex.metadata.get(field, [])
            _require(len(atoms) >= 2 and sha256(canonical_json(atoms).encode()).hexdigest() == vertex.profile_digest,
                     "Invalid local pattern recipe")
        existing = self.vertices.get(vertex.vertex_id)
        if existing is not None:
            _require(existing == vertex, f"Conflicting duplicate vertex_id {vertex.vertex_id}")
            return
        self.vertices[vertex.vertex_id] = vertex

    def add_incidence(self, inc: PersonPatternIncidence, family_unit: str | None = None) -> None:
        _require(inc.split_role in VALID_SPLIT_ROLES, f"Invalid split_role {inc.split_role!r}")
        _require(inc.vertex_id in self.vertices, f"Incidence references unknown vertex {inc.vertex_id}")
        _require(inc.block_id in self.blocks, f"Incidence references unknown block {inc.block_id}")
        blk = self.blocks[inc.block_id]
        vtx = self.vertices[inc.vertex_id]
        _require(blk.view_name == inc.view_name, f"Incidence view {inc.view_name!r} != block view {blk.view_name!r}")
        _require(blk.split_role == inc.split_role, f"Incidence split_role {inc.split_role!r} != block {blk.split_role!r}")
        _require(inc.n_obs_markers >= 0, f"Negative n_obs_markers for {inc.person_id}")
        _require(math.isfinite(inc.llr), f"Non-finite LLR for {inc.person_id}")
        if inc.n_obs_markers == 0:
            _require(
                not inc.supported and inc.llr == 0.0 and inc.posterior_any is None,
                f"Zero-marker observation for {inc.person_id} must be unsupported with llr=0 and posterior_any=None",
            )
        if not inc.supported:
            _require(
                inc.posterior_any is None or abs(inc.llr) < 1e-12,
                f"Unsupported incidence for {inc.person_id} on {inc.vertex_id} carries nonzero support",
            )
        for name, val in (
            ("posterior_any", inc.posterior_any),
            ("posterior_copy0", inc.posterior_copy0),
            ("posterior_copy1", inc.posterior_copy1),
            ("posterior_both", inc.posterior_both),
            ("posterior_neither", inc.posterior_neither),
        ):
            _finite_prob(val, name)
        copy_probs = [inc.posterior_copy0, inc.posterior_copy1, inc.posterior_both, inc.posterior_neither]
        if any(p is not None for p in copy_probs):
            _require(all(p is not None for p in copy_probs), "Partial copy posterior tuple")
            total = sum(float(p) for p in copy_probs)
            _require(abs(total - 1.0) <= 1e-5, f"Copy posteriors sum to {total}, expected 1.0")

        if inc.split_role in ("discovery", "evaluation"):
            _require(
                inc.person_id not in self._fit_view_people.get(vtx.fit_view, set()),
                f"Cross-scale leakage: {inc.split_role} person {inc.person_id!r} appeared in fit_view {vtx.fit_view!r}",
            )
        self.register_person(
            inc.person_id,
            inc.split_role,
            family_unit=family_unit or self._person_unit.get(inc.person_id),
            fit_view=vtx.fit_view if (inc.split_role in FIT_ONLY_ROLES and inc.view_name == vtx.fit_view) else None,
        )
        key = (inc.view_name, inc.split_role, inc.person_id, inc.vertex_id, inc.block_id)
        existing = self._incidences.get(key)
        if existing is not None:
            _require(existing == inc, f"Conflicting duplicate incidence {key}")
            return
        self._incidences[key] = inc

    def add_edge(self, edge: PatternEdge) -> None:
        _require(edge.relation in VALID_EDGE_RELATIONS, f"Invalid edge relation {edge.relation!r}")
        _require(edge.split_role in VALID_SPLIT_ROLES, f"Invalid edge split_role {edge.split_role!r}")
        _require(edge.src_vertex_id in self.vertices, f"Edge {edge.edge_id} unknown src {edge.src_vertex_id}")
        _require(edge.dst_vertex_id in self.vertices, f"Edge {edge.edge_id} unknown dst {edge.dst_vertex_id}")
        _require(len(edge.evidence_block_ids) > 0, f"Edge {edge.edge_id} has no evidence_block_ids")
        for bid in edge.evidence_block_ids:
            _require(bid in self.blocks, f"Edge {edge.edge_id} references unknown block {bid}")
            blk = self.blocks[bid]
            if edge.split_role != "evaluation":
                _require(
                    blk.split_role != "evaluation",
                    f"Non-evaluation edge {edge.edge_id} references evaluation block {bid}",
                )
        _require(math.isfinite(edge.eff_mass_joint) and edge.eff_mass_joint >= 0.0, f"Invalid eff_mass_joint on {edge.edge_id}")
        _require(math.isfinite(edge.effect_size), f"Non-finite effect_size on {edge.edge_id}")
        if edge.relation == "local_cooccurrence":
            a, b = self.vertices[edge.src_vertex_id], self.vertices[edge.dst_vertex_id]
            _require(a.chrom is not None and a.chrom == b.chrom and a.end_cm <= b.start_cm
                     and all(self.blocks[bid].split_role == "catalog" for bid in edge.evidence_block_ids)
                     and a.builder in ("short_ld", "rare_pair") and b.builder in ("short_ld", "rare_pair")
                     and edge.split_role == "catalog" and edge.n_shared >= 8
                     and set(edge.evidence_block_ids) == set(a.evidence_block_ids + b.evidence_block_ids)
                     and not set(a.evidence_block_ids).intersection(b.evidence_block_ids),
                     "Local co-observation requires disjoint, ordered catalog patterns")
        if edge.builder == "rare_pair" and edge.relation == "overlaps":
            a, b = self.vertices[edge.src_vertex_id], self.vertices[edge.dst_vertex_id]
            _require(edge.split_role == "catalog" and a.builder == b.builder == "rare_pair" and a.chrom == b.chrom
                     and len(edge.evidence_block_ids) == 1
                     and set(edge.evidence_block_ids) == set(a.evidence_block_ids).intersection(b.evidence_block_ids)
                     and edge.metrics.get("joint_carriage_tested") is False
                     and edge.n_shared == edge.eff_mass_joint == edge.effect_size == 0,
                     "Expected an exact shared marker without a carriage claim")
        existing = self.edges.get(edge.edge_id)
        if existing is not None:
            _require(existing == edge, f"Conflicting duplicate edge_id {edge.edge_id}")
            return
        self.edges[edge.edge_id] = edge

    def set_profile(self, profile_digest: str, arrays: dict[str, Any]) -> None:
        """Attach binary array payload keyed by SHA-256 digest (requires NumPy on save)."""
        if profile_digest in self.profiles:
            previous = self.profiles[profile_digest]
            _require(previous.keys() == arrays.keys() and all(
                a.shape == previous[k].shape and a.dtype == previous[k].dtype
                and a.tobytes() == previous[k].tobytes() for k, a in arrays.items()
            ), f"Conflicting payloads for profile {profile_digest}")
            return
        self.profiles[profile_digest] = dict(arrays)

    def check_profile_columns(self, vertex: PatternVertex, cols: Any) -> None:
        """Match the stored grid to the original block before any numerical use."""
        block, = (self.blocks[b] for b in vertex.evidence_block_ids)
        _require(cols.shape == (block.n_markers,)
                 and sha256(cols.astype("<i8").tobytes()).hexdigest() == block.marker_digest,
                 f"Profile marker digest mismatch at {vertex.vertex_id}")

    # --- Read-only queries (stdlib only) ---

    def check_disjoint_evidence(self, vertex_ids: Iterable[str]) -> list[str]:
        """Return evidence_block_ids shared by two or more queried vertices."""
        counts: Counter[str] = Counter()
        for vid in vertex_ids:
            _require(vid in self.vertices, f"Unknown vertex_id {vid}")
            for bid in self.vertices[vid].evidence_block_ids:
                counts[bid] += 1
        return sorted(bid for bid, n in counts.items() if n > 1)

    def vertex_edges(self, vertex_id: str, relation: str | None = None) -> list[PatternEdge]:
        _require(vertex_id in self.vertices, f"Unknown vertex_id {vertex_id}")
        out = [
            e
            for e in self.edges.values()
            if (e.src_vertex_id == vertex_id or e.dst_vertex_id == vertex_id)
            and (relation is None or e.relation == relation)
        ]
        out.sort(key=lambda e: (-abs(e.effect_size), e.relation, e.edge_id))
        return out

    def competing_vertices(self, vertex_id: str) -> list[PatternVertex]:
        _require(vertex_id in self.vertices, f"Unknown vertex_id {vertex_id}")
        cset = self.vertices[vertex_id].competing_set_id
        out = [v for v in self.vertices.values() if v.competing_set_id == cset]
        out.sort(key=lambda v: (-v.eff_mass_fit, v.vertex_id))
        return out

    def person_incidences(self, person_id: str, supported_only: bool = True) -> list[PersonPatternIncidence]:
        out = [
            inc
            for inc in self._incidences.values()
            if inc.person_id == person_id and (not supported_only or inc.supported)
        ]
        out.sort(key=lambda i: (-i.llr, i.vertex_id, i.block_id))
        return out

    def find_vertices(
        self,
        chrom: int | None = None,
        start_cm: float | None = None,
        end_cm: float | None = None,
        builder: str | None = None,
        kind: str | None = None,
        min_fit_carriers: int | None = None,
        core_tier: str | None = None,
        max_review_tier: str | None = None,
        source_map: str | None = None,
        exclude_exploratory: bool = False,
        exclude_alt_map: bool = False,
        strict_standard: bool = False,
    ) -> list[PatternVertex]:
        exclude_pair_cores = False
        if strict_standard:
            exclude_pair_cores = True
            if max_review_tier is None or REVIEW_RANK[max_review_tier] > REVIEW_RANK["pass"]:
                max_review_tier = "pass"
            exclude_exploratory = True
            exclude_alt_map = True

        if max_review_tier is not None and max_review_tier not in REVIEW_RANK:
            raise ValueError(f"Unknown max_review_tier {max_review_tier!r}; expected one of {REVIEW_ORDER}")
        if core_tier is not None and core_tier not in ("multi_ge3", "pair_2"):
            raise ValueError(f"Unknown core_tier {core_tier!r}; expected 'multi_ge3' or 'pair_2'")

        store_mode = self.metadata.get("mode", "benchmark")
        store_reviews = self.metadata.get("reviews")
        if store_reviews:
            store_max_rev = max(store_reviews, key=lambda r: REVIEW_RANK.get(r, 99))
        else:
            store_max_rev = "none" if store_mode == "benchmark" else None

        out = []
        for v in self.vertices.values():
            if chrom is not None and chrom not in v.chroms:
                continue
            if builder is not None and v.builder != builder:
                continue
            if kind is not None and v.kind != kind:
                continue
            if start_cm is not None and v.end_cm is not None and v.end_cm < start_cm:
                continue
            if end_cm is not None and v.start_cm is not None and v.start_cm > end_cm:
                continue
            if min_fit_carriers is not None and v.n_fit_carriers < min_fit_carriers:
                continue
            v_tier = v.metadata.get("core_tier")
            if v_tier is None and v.builder == "ibd_clade" and store_mode == "benchmark":
                v_tier = "multi_ge3"
            if exclude_pair_cores and v_tier == "pair_2":
                continue
            if core_tier is not None and v_tier != core_tier:
                continue
            if max_review_tier is not None:
                v_rev = v.metadata.get("max_review_tier")
                if v_rev is None:
                    v_rev = "none" if store_mode == "benchmark" else store_max_rev
                if v_rev is None or REVIEW_RANK.get(v_rev, 99) > REVIEW_RANK[max_review_tier]:
                    continue
            if exclude_exploratory and v.metadata.get("has_exploratory", False):
                continue
            if exclude_alt_map and v.metadata.get("has_alt_map", False):
                continue
            if source_map is not None:
                v_maps = v.metadata.get("source_maps")
                if v_maps is None:
                    v_maps = [self.blocks[bid].map_id for bid in v.evidence_block_ids if bid in self.blocks]
                if source_map not in v_maps:
                    continue
            out.append(v)
        out.sort(key=lambda v: (v.chrom or 0, v.start_cm or 0.0, v.builder, v.vertex_id))
        return out

    # --- Full validation and census ---

    def validate(self) -> dict[str, Any]:
        for fv, people in self._fit_view_people.items():
            for pid in people:
                role = self._person_role.get(pid)
                _require(role in FIT_ONLY_ROLES, f"Fit view {fv!r} contains non-fit person {pid!r} ({role!r})")

        for inc in self._incidences.values():
            _require(inc.vertex_id in self.vertices, f"Dangling incidence vertex {inc.vertex_id}")
            _require(inc.block_id in self.blocks, f"Dangling incidence block {inc.block_id}")
            vtx = self.vertices[inc.vertex_id]
            _require(self._person_role.get(inc.person_id) == inc.split_role, f"Role mismatch for {inc.person_id}")
            if inc.split_role in ("discovery", "evaluation"):
                _require(
                    inc.person_id not in self._fit_view_people.get(vtx.fit_view, set()),
                    f"Cross-scale leakage on {inc.person_id} vs {vtx.fit_view}",
                )
            if inc.n_obs_markers == 0:
                _require(not inc.supported and inc.llr == 0.0, f"Zero-marker invariant violated on {inc}")

        components = defaultdict(set)
        for edge in self.edges.values():
            if edge.builder != "local_combination":
                continue
            _require(edge.split_role == "catalog", "Local discovery requires catalog evidence")
            src, dst = self.vertices[edge.src_vertex_id], self.vertices[edge.dst_vertex_id]
            compound = self.vertices.get(edge.metrics.get("combination"))
            _require(compound is not None and compound.builder == "local_combination"
                     and edge.evidence_block_ids == compound.evidence_block_ids
                     and edge.n_shared == compound.n_fit_carriers, "Inconsistent compound support")
            keys = compound.metadata["parts"]
            if edge.relation == "contains":
                _require(src == compound and dst.vertex_id in keys, "Invalid compound member")
                components[edge.src_vertex_id].add(edge.dst_vertex_id)
            elif edge.relation == "local_cooccurrence":
                _require(keys == [src.vertex_id, dst.vertex_id], "Inconsistent co-occurrence")
            elif edge.relation in ("left_branch", "right_branch"):
                prefix = keys[1:] if edge.relation == "left_branch" else keys[:-1]
                _require(dst == compound and src.metadata.get("parts") == prefix, "Invalid extension")
            else:
                raise StoreInvariantError("Unexpected local relationship")
        for vtx in self.vertices.values():
            if vtx.builder == "rare_pair":
                markers = vtx.metadata["markers"]
                bids = vtx.evidence_block_ids
                _require(len(markers) == len(bids) == 2 and markers[0]["bp"] != markers[1]["bp"]
                         and markers[0]["cm"] == vtx.start_cm <= vtx.end_cm == markers[1]["cm"]
                         and all(self.blocks[b].provenance.get("column") == m["col"]
                                 and self.blocks[b].provenance.get("bp") == m["bp"]
                                 and self.blocks[b].chrom == vtx.chrom and m["draw"] in (0, 1)
                                 for b, m in zip(bids, markers)), "Invalid low-frequency pair")
            if vtx.builder == "local_combination":
                keys = vtx.metadata["parts"]
                _require(components[vtx.vertex_id] == set(keys), "Missing or extraneous compound component")
                parts = [self.vertices[key] for key in keys]
                bids = tuple(b for p in parts for b in p.evidence_block_ids)
                _require(len(bids) == len(set(bids)) and bids == vtx.evidence_block_ids and
                         all(p.chrom == vtx.chrom and p.builder in ("short_ld", "rare_pair") for p in parts)
                         and all(a.end_cm <= b.start_cm for a, b in zip(parts, parts[1:]))
                         and parts[0].start_cm == vtx.start_cm and parts[-1].end_cm == vtx.end_cm,
                         "Invalid or reused compound evidence")
            for bid in vtx.evidence_block_ids:
                _require(bid in self.blocks, f"Dangling vertex block {bid}")
                _require(self.blocks[bid].split_role != "evaluation", f"Evaluation block in vertex {vtx.vertex_id}")

        for edge in self.edges.values():
            _require(edge.src_vertex_id in self.vertices and edge.dst_vertex_id in self.vertices, f"Dangling edge {edge.edge_id}")
            for bid in edge.evidence_block_ids:
                _require(bid in self.blocks, f"Dangling edge block {bid}")
                if edge.split_role != "evaluation":
                    _require(self.blocks[bid].split_role != "evaluation", f"Evaluation block in non-eval edge {edge.edge_id}")

        return self.census()

    def census(self) -> dict[str, Any]:
        by_builder_kind = Counter(f"{v.builder}:{v.kind}" for v in self.vertices.values())
        by_role = Counter(self._person_role.values())
        by_edge_rel = Counter(f"{e.builder}:{e.relation}:{e.split_role}" for e in self.edges.values())
        inc_supported = sum(1 for i in self._incidences.values() if i.supported)
        cross_scale_edges = sum(
            1
            for e in self.edges.values()
            if self.vertices[e.src_vertex_id].builder != self.vertices[e.dst_vertex_id].builder
            or self.vertices[e.src_vertex_id].fit_view != self.vertices[e.dst_vertex_id].fit_view
        )
        return {
            "name": self.name,
            "schema": SCHEMA_VERSION,
            "blocks": len(self.blocks),
            "vertices": len(self.vertices),
            "incidences": len(self._incidences),
            "incidences_supported": inc_supported,
            "edges": len(self.edges),
            "cross_scale_edges": cross_scale_edges,
            "profiles": len(self.profiles) or (
                self._profile_source[1]["rows"] if self.projections and self._profile_source else 0),
            **({"projection_cells": self.projections.rows} if self.projections else {}),
            "vertices_by_builder_kind": dict(sorted(by_builder_kind.items())),
            "people_by_role": dict(sorted(by_role.items())),
            "edges_by_relation": dict(sorted(by_edge_rel.items())),
        }

    # --- Deterministic persistence ---

    def save(self, folder: Path, include_profiles: bool = True) -> dict[str, Any]:
        self.validate()
        _require(self._incidences_loaded, "Cannot save a partial store without its incidences")
        if "local_population" in self.metadata:
            _require(include_profiles and self.projections is not None and
                     (self.profiles or self._profile_source), "Cannot omit local population data")
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=False)

        def write_jsonl_gz(filename: str, records: Iterable[dict[str, Any]]) -> dict[str, Any]:
            rows_list = [canonical_json(r) for r in records]
            payload = ("\n".join(rows_list) + ("\n" if rows_list else "")).encode("utf-8")
            gz_bytes = gzip.compress(payload, compresslevel=6, mtime=0)
            path = folder / filename
            path.write_bytes(gz_bytes)
            return {
                "file": filename,
                "rows": len(rows_list),
                "bytes": len(gz_bytes),
                "sha256": sha256(gz_bytes).hexdigest(),
            }

        person_records = [
            PersonRecord(
                person_id=pid,
                split_role=self._person_role[pid],
                family_unit=self._person_unit[pid],
                fit_views=tuple(sorted(fv for fv, ps in self._fit_view_people.items() if pid in ps)),
            ).to_dict()
            for pid in sorted(self._person_role)
        ]

        files = [
            write_jsonl_gz("person_registry.jsonl.gz", person_records),
            write_jsonl_gz("evidence_blocks.jsonl.gz", (self.blocks[k].to_dict() for k in sorted(self.blocks))),
            write_jsonl_gz("pattern_vertices.jsonl.gz", (self.vertices[k].to_dict() for k in sorted(self.vertices))),
            write_jsonl_gz("person_pattern_incidences.jsonl.gz", (self._incidences[k].to_dict() for k in sorted(self._incidences))),
            write_jsonl_gz("pattern_edges.jsonl.gz", (self.edges[k].to_dict() for k in sorted(self.edges))),
        ]

        if include_profiles and self.profiles:
            import numpy as np

            prof_path = folder / "profiles.npz"
            with ZipFile(prof_path, mode="w", compression=ZIP_DEFLATED, compresslevel=6) as zf:
                for digest_key in sorted(self.profiles):
                    for arr_key in sorted(self.profiles[digest_key]):
                        buf = io.BytesIO()
                        np.lib.format.write_array(
                            buf, np.asarray(self.profiles[digest_key][arr_key]), allow_pickle=False
                        )
                        zi = ZipInfo(f"{digest_key}__{arr_key}.npy", date_time=(1980, 1, 1, 0, 0, 0))
                        zi.compress_type = ZIP_DEFLATED
                        zf.writestr(zi, buf.getvalue())
            pb = prof_path.read_bytes()
            files.append({
                "file": "profiles.npz",
                "rows": len(self.profiles),
                "bytes": len(pb),
                "sha256": sha256(pb).hexdigest(),
            })

        elif include_profiles and self.projections and self._profile_source:
            source, pin = self._profile_source
            target = folder / "profiles.npz"
            shutil.copyfile(source, target)
            _require(sha256(target.read_bytes()).hexdigest() == pin["sha256"], "Changed parent profiles")
            files.append(dict(pin))

        if self.projections is not None:
            target = folder / "projections.zip"
            shutil.copyfile(self.projections.path, target)
            files.append({"file": target.name, "rows": self.projections.rows,
                          "bytes": target.stat().st_size, "sha256": sha256(target.read_bytes()).hexdigest()})

        manifest = {
            "name": self.name,
            "schema": SCHEMA_VERSION,
            "metadata": self.metadata,
            "census": self.census(),
            "files": files,
        }
        (folder / "manifest.json").write_text(canonical_json(manifest) + "\n", encoding="utf-8")
        return manifest

    @classmethod
    def load(
        cls,
        folder: Path,
        verify_digests: bool = True,
        load_profiles: bool = False,
        load_incidences: bool = True,
        *,
        repair_profile_manifest: str | None = None,
    ) -> "AtlasStore":
        """Load and validate a schema: 1 store directory. Stdlib-only when load_profiles=False."""
        folder = Path(folder)
        raw_manifest = (folder / "manifest.json").read_bytes()
        manifest = json.loads(raw_manifest)
        if repair_profile_manifest is not None:
            # Only the recovery builder and its audit need pre-repair arrays.
            _require(verify_digests and load_profiles and "local_population" not in manifest["metadata"]
                     and sha256(raw_manifest).hexdigest() == repair_profile_manifest,
                     "Legacy profile repair requires a verified original manifest")
        _require(manifest.get("schema") == SCHEMA_VERSION, f"Expected schema {SCHEMA_VERSION}, got {manifest.get('schema')!r}")
        pins = {entry["file"]: entry for entry in manifest["files"]}

        def read_verified(filename: str) -> bytes:
            data = (folder / filename).read_bytes()
            if verify_digests:
                pin = pins[filename]
                _require(len(data) == int(pin["bytes"]), f"Size mismatch for {filename}")
                _require(sha256(data).hexdigest() == pin["sha256"], f"SHA-256 mismatch for {filename}")
            return data

        def iter_jsonl_gz(filename: str) -> Iterable[dict[str, Any]]:
            count = 0
            with gzip.GzipFile(fileobj=io.BytesIO(read_verified(filename))) as handle:
                for line in handle:
                    if line.strip():
                        count += 1
                        yield json.loads(line)
            if verify_digests:
                _require(count == int(pins[filename]["rows"]), f"Row count mismatch for {filename}")

        def verify_binary(filename: str) -> None:
            if verify_digests:
                pin = pins[filename]
                path = folder / filename
                _require(path.stat().st_size == int(pin["bytes"]), f"Size mismatch for {filename}")
                digest = sha256()
                with path.open("rb") as f:
                    for chunk in iter(lambda: f.read(2**20), b""):
                        digest.update(chunk)
                _require(digest.hexdigest() == pin["sha256"], f"SHA-256 mismatch for {filename}")

        store = cls(name=manifest["name"], metadata=manifest.get("metadata", {}))
        for raw_rec in iter_jsonl_gz("person_registry.jsonl.gz"):
            pr = PersonRecord.from_dict(raw_rec)
            if pr.fit_views:
                for fv in pr.fit_views:
                    store.register_person(pr.person_id, pr.split_role, pr.family_unit, fit_view=fv)
            else:
                store.register_person(pr.person_id, pr.split_role, pr.family_unit)
        for rec in iter_jsonl_gz("evidence_blocks.jsonl.gz"):
            store.add_block(EvidenceBlock.from_dict(rec))
        for rec in iter_jsonl_gz("pattern_vertices.jsonl.gz"):
            store.add_vertex(PatternVertex.from_dict(rec))
        store._incidences_loaded = load_incidences
        if load_incidences:
            for rec in iter_jsonl_gz("person_pattern_incidences.jsonl.gz"):
                store.add_incidence(PersonPatternIncidence.from_dict(rec))
        elif verify_digests:
            read_verified("person_pattern_incidences.jsonl.gz")
        for rec in iter_jsonl_gz("pattern_edges.jsonl.gz"):
            store.add_edge(PatternEdge.from_dict(rec))

        if "profiles.npz" in pins:
            verify_binary("profiles.npz")
            store._profile_source = (folder / "profiles.npz", pins["profiles.npz"])
            if load_profiles:
                import numpy as np

                with ZipFile(folder / "profiles.npz") as z:
                    grouped: dict[str, dict[str, Any]] = defaultdict(dict)
                    for k in z.namelist():
                        digest_key, sub = k.removesuffix(".npy").split("__", 1)
                        _require(sub not in grouped[digest_key], f"Duplicate profile member {k}")
                        with z.open(k) as f:
                            grouped[digest_key][sub] = np.lib.format.read_array(f, allow_pickle=False)
                    store.profiles = dict(grouped)
                _require(len(store.profiles) == pins["profiles.npz"]["rows"], "Profile count mismatch")
                for v in store.vertices.values():
                    if v.builder not in ("short_ld", "ibd_clade"):
                        continue
                    arrays = store.profiles.get(v.profile_digest, {})
                    _require("cols" in arrays, f"Missing profile at {v.vertex_id}")
                    if repair_profile_manifest is None:
                        store.check_profile_columns(v, arrays["cols"])

        if "projections.zip" in pins:
            verify_binary("projections.zip")
            store.projections = Projections(folder / "projections.zip", store)
            _require(store.projections.rows == pins["projections.zip"]["rows"], "Projection count mismatch")
        if "local_population" in store.metadata:
            _require(store.projections is not None and "profiles.npz" in pins, "Incomplete local population")
        census = store.validate()
        if verify_digests and load_incidences and "local_population" in store.metadata:
            _require(census == manifest["census"], "Population census mismatch")
        return store
