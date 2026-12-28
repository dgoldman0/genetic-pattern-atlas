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
from pathlib import Path
from typing import Any, Iterable
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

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

        self._person_role: dict[str, str] = {}
        self._person_unit: dict[str, str] = {}
        self._unit_role: dict[str, str] = {}
        self._fit_view_people: dict[str, set[str]] = defaultdict(set)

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
            if vertex.kind in ("core_segment", "branch_extension", "local_haplotype"):
                _require(
                    blk.split_role in FIT_ONLY_ROLES,
                    f"Atomic vertex {vertex.vertex_id} must fit only on {sorted(FIT_ONLY_ROLES)}, got {blk.split_role!r}",
                )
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
        existing = self.edges.get(edge.edge_id)
        if existing is not None:
            _require(existing == edge, f"Conflicting duplicate edge_id {edge.edge_id}")
            return
        self.edges[edge.edge_id] = edge

    def set_profile(self, profile_digest: str, arrays: dict[str, Any]) -> None:
        """Attach binary array payload keyed by SHA-256 digest (requires NumPy on save)."""
        self.profiles[profile_digest] = dict(arrays)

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

        for vtx in self.vertices.values():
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
            "profiles": len(self.profiles),
            "vertices_by_builder_kind": dict(sorted(by_builder_kind.items())),
            "people_by_role": dict(sorted(by_role.items())),
            "edges_by_relation": dict(sorted(by_edge_rel.items())),
        }

    # --- Deterministic persistence ---

    def save(self, folder: Path, include_profiles: bool = True) -> dict[str, Any]:
        self.validate()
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
    ) -> "AtlasStore":
        """Load and validate a schema: 1 store directory. Stdlib-only when load_profiles=False."""
        folder = Path(folder)
        manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
        _require(manifest.get("schema") == SCHEMA_VERSION, f"Expected schema {SCHEMA_VERSION}, got {manifest.get('schema')!r}")
        pins = {entry["file"]: entry for entry in manifest["files"]}

        def read_verified(filename: str) -> bytes:
            data = (folder / filename).read_bytes()
            if verify_digests:
                pin = pins[filename]
                _require(len(data) == int(pin["bytes"]), f"Size mismatch for {filename}")
                _require(sha256(data).hexdigest() == pin["sha256"], f"SHA-256 mismatch for {filename}")
            return data

        def iter_jsonl_gz(filename: str) -> list[dict[str, Any]]:
            raw = gzip.decompress(read_verified(filename)).decode("utf-8")
            items = [json.loads(line) for line in raw.splitlines() if line]
            if verify_digests:
                _require(len(items) == int(pins[filename]["rows"]), f"Row count mismatch for {filename}")
            return items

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
        if load_incidences:
            for rec in iter_jsonl_gz("person_pattern_incidences.jsonl.gz"):
                store.add_incidence(PersonPatternIncidence.from_dict(rec))
        elif verify_digests:
            read_verified("person_pattern_incidences.jsonl.gz")
        for rec in iter_jsonl_gz("pattern_edges.jsonl.gz"):
            store.add_edge(PatternEdge.from_dict(rec))

        if "profiles.npz" in pins:
            read_verified("profiles.npz")
            if load_profiles:
                import numpy as np

                with np.load(folder / "profiles.npz") as z:
                    grouped: dict[str, dict[str, Any]] = defaultdict(dict)
                    for k in z.files:
                        digest_key, sub = k.split("__", 1)
                        grouped[digest_key][sub] = z[k]
                    store.profiles = dict(grouped)

        store.validate()
        return store
