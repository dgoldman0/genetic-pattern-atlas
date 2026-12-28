"""Inference-agnostic durable graph store with provenance and split-isolation invariants."""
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

import numpy as np

try:
    from .schema import (
        FIT_ONLY_ROLES,
        VALID_COPY_RESOLUTIONS,
        VALID_EDGE_RELATIONS,
        VALID_SPLIT_ROLES,
        VALID_VERTEX_KINDS,
        EvidenceBlock,
        PatternEdge,
        PatternVertex,
        PersonPatternIncidence,
        canonical_json,
    )
except ImportError:
    from schema import (
        FIT_ONLY_ROLES,
        VALID_COPY_RESOLUTIONS,
        VALID_EDGE_RELATIONS,
        VALID_SPLIT_ROLES,
        VALID_VERTEX_KINDS,
        EvidenceBlock,
        PatternEdge,
        PatternVertex,
        PersonPatternIncidence,
        canonical_json,
    )

STORE_SCHEMA_VERSION = 1


class StoreInvariantError(ValueError):
    """Raised when a record violates store provenance, isolation, or accounting rules."""


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise StoreInvariantError(message)


def _finite_prob(value: float | None, name: str) -> None:
    if value is None:
        return
    _require(math.isfinite(value) and -1e-9 <= value <= 1.0 + 1e-9, f"Invalid probability {name}={value}")


class AtlasStore:
    """In-memory and verifiable on-disk store for the four atlas record layers.

    Tracks:
      - blocks:     block_id -> EvidenceBlock
      - vertices:   vertex_id -> PatternVertex
      - incidences: list of PersonPatternIncidence (keyed for uniqueness by
                    (view_name, split_role, person_id, vertex_id, block_id))
      - edges:      edge_id -> PatternEdge
      - profiles:   optional profile_digest -> dict of numpy arrays (kept outside Git)
    """

    def __init__(self, name: str = "genetic-pattern-atlas", metadata: dict[str, Any] | None = None):
        self.name = str(name)
        self.metadata: dict[str, Any] = dict(metadata or {})
        self.blocks: dict[str, EvidenceBlock] = {}
        self.vertices: dict[str, PatternVertex] = {}
        self._incidences: dict[tuple[str, str, str, str, str], PersonPatternIncidence] = {}
        self.edges: dict[str, PatternEdge] = {}
        self.profiles: dict[str, dict[str, np.ndarray]] = {}
        self._person_roles: dict[tuple[str, str], str] = {}

    @property
    def incidences(self) -> list[PersonPatternIncidence]:
        return [self._incidences[k] for k in sorted(self._incidences)]

    def register_person_role(self, view_name: str, person_id: str, split_role: str) -> None:
        """Bind a biological person to exactly one split_role within a study view."""
        _require(split_role in VALID_SPLIT_ROLES, f"Unknown split_role {split_role!r}")
        key = (view_name, person_id)
        existing = self._person_roles.get(key)
        if existing is not None:
            _require(
                existing == split_role,
                f"Split leakage in view {view_name!r}: person {person_id!r} assigned to both {existing!r} and {split_role!r}",
            )
        else:
            self._person_roles[key] = split_role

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
                blk.view_name == vertex.view_name,
                f"Vertex {vertex.vertex_id} view {vertex.view_name!r} != block view {blk.view_name!r}",
            )
            _require(
                blk.split_role != "evaluation",
                f"Data leakage: vertex {vertex.vertex_id} fitted on evaluation block {bid}",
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

    def add_incidence(self, inc: PersonPatternIncidence) -> None:
        _require(inc.split_role in VALID_SPLIT_ROLES, f"Invalid split_role {inc.split_role!r}")
        _require(inc.vertex_id in self.vertices, f"Incidence references unknown vertex {inc.vertex_id}")
        _require(inc.block_id in self.blocks, f"Incidence references unknown block {inc.block_id}")
        blk = self.blocks[inc.block_id]
        vtx = self.vertices[inc.vertex_id]
        _require(blk.view_name == inc.view_name == vtx.view_name, f"View mismatch on incidence for {inc.vertex_id}")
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
        self.register_person_role(inc.view_name, inc.person_id, inc.split_role)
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
        src = self.vertices[edge.src_vertex_id]
        dst = self.vertices[edge.dst_vertex_id]
        _require(src.view_name == dst.view_name == edge.view_name, f"View mismatch on edge {edge.edge_id}")
        for bid in edge.evidence_block_ids:
            _require(bid in self.blocks, f"Edge {edge.edge_id} references unknown block {bid}")
            _require(self.blocks[bid].view_name == edge.view_name, f"Edge block view mismatch on {bid}")
        _require(math.isfinite(edge.eff_mass_joint) and edge.eff_mass_joint >= 0.0, f"Invalid eff_mass_joint on {edge.edge_id}")
        _require(math.isfinite(edge.effect_size), f"Non-finite effect_size on {edge.edge_id}")
        existing = self.edges.get(edge.edge_id)
        if existing is not None:
            _require(existing == edge, f"Conflicting duplicate edge_id {edge.edge_id}")
            return
        self.edges[edge.edge_id] = edge

    def set_profile(self, profile_digest: str, arrays: dict[str, np.ndarray]) -> None:
        """Attach a binary allele/frequency profile payload keyed by its SHA-256 digest."""
        self.profiles[profile_digest] = {k: np.asarray(v) for k, v in arrays.items()}

    def check_disjoint_evidence(self, vertex_ids: Iterable[str]) -> list[str]:
        """Return any evidence_block_ids shared by two or more vertices in the query."""
        counts: Counter[str] = Counter()
        for vid in vertex_ids:
            _require(vid in self.vertices, f"Unknown vertex_id {vid}")
            for bid in self.vertices[vid].evidence_block_ids:
                counts[bid] += 1
        return sorted(bid for bid, n in counts.items() if n > 1)

    def validate(self) -> dict[str, Any]:
        """Run full cross-table referential, split-isolation, and missingness audits."""
        seen_roles: dict[tuple[str, str], str] = {}
        for inc in self._incidences.values():
            _require(inc.vertex_id in self.vertices, f"Dangling incidence vertex {inc.vertex_id}")
            _require(inc.block_id in self.blocks, f"Dangling incidence block {inc.block_id}")
            key = (inc.view_name, inc.person_id)
            prev = seen_roles.get(key)
            if prev is not None:
                _require(prev == inc.split_role, f"Split leakage detected for {key}: {prev} vs {inc.split_role}")
            else:
                seen_roles[key] = inc.split_role
            if inc.n_obs_markers == 0:
                _require(not inc.supported and inc.llr == 0.0, f"Unsupported zero-marker invariant violated on {inc}")
        for vtx in self.vertices.values():
            for bid in vtx.evidence_block_ids:
                _require(bid in self.blocks, f"Dangling vertex block {bid}")
                _require(self.blocks[bid].split_role != "evaluation", f"Evaluation leakage into vertex {vtx.vertex_id}")
        for edge in self.edges.values():
            _require(edge.src_vertex_id in self.vertices and edge.dst_vertex_id in self.vertices, f"Dangling edge {edge.edge_id}")
            for bid in edge.evidence_block_ids:
                _require(bid in self.blocks, f"Dangling edge block {bid}")
        return self.census()

    def census(self) -> dict[str, Any]:
        by_builder_kind: dict[str, int] = Counter(f"{v.builder}:{v.kind}" for v in self.vertices.values())
        by_view_role: dict[str, int] = Counter(f"{v}:{r}" for (v, _), r in self._person_roles.items())
        by_edge_rel: dict[str, int] = Counter(f"{e.builder}:{e.relation}:{e.split_role}" for e in self.edges.values())
        inc_supported = sum(1 for i in self._incidences.values() if i.supported)
        return {
            "name": self.name,
            "schema_version": STORE_SCHEMA_VERSION,
            "blocks": len(self.blocks),
            "vertices": len(self.vertices),
            "incidences": len(self._incidences),
            "incidences_supported": inc_supported,
            "edges": len(self.edges),
            "profiles": len(self.profiles),
            "vertices_by_builder_kind": dict(sorted(by_builder_kind.items())),
            "people_by_view_role": dict(sorted(by_view_role.items())),
            "edges_by_relation": dict(sorted(by_edge_rel.items())),
        }

    def save(self, folder: Path, include_profiles: bool = True) -> dict[str, Any]:
        """Write deterministic gzip-compressed JSONL tables and a SHA-256 manifest."""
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

        files = [
            write_jsonl_gz(
                "evidence_blocks.jsonl.gz",
                (self.blocks[k].to_dict() for k in sorted(self.blocks)),
            ),
            write_jsonl_gz(
                "pattern_vertices.jsonl.gz",
                (self.vertices[k].to_dict() for k in sorted(self.vertices)),
            ),
            write_jsonl_gz(
                "person_pattern_incidences.jsonl.gz",
                (self._incidences[k].to_dict() for k in sorted(self._incidences)),
            ),
            write_jsonl_gz(
                "pattern_edges.jsonl.gz",
                (self.edges[k].to_dict() for k in sorted(self.edges)),
            ),
        ]

        if include_profiles and self.profiles:
            prof_path = folder / "profiles.npz"
            with ZipFile(prof_path, mode="w", compression=ZIP_DEFLATED, compresslevel=6) as zf:
                for digest in sorted(self.profiles):
                    for key in sorted(self.profiles[digest]):
                        buf = io.BytesIO()
                        np.lib.format.write_array(buf, np.asarray(self.profiles[digest][key]), allow_pickle=False)
                        zi = ZipInfo(f"{digest}__{key}.npy", date_time=(1980, 1, 1, 0, 0, 0))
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
            "schema_version": STORE_SCHEMA_VERSION,
            "metadata": self.metadata,
            "census": self.census(),
            "files": files,
        }
        (folder / "manifest.json").write_text(canonical_json(manifest) + "\n", encoding="utf-8")
        return manifest

    @classmethod
    def load(cls, folder: Path, verify_digests: bool = True) -> "AtlasStore":
        folder = Path(folder)
        manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
        _require(manifest["schema_version"] == STORE_SCHEMA_VERSION, "Unsupported store schema version")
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
        for rec in iter_jsonl_gz("evidence_blocks.jsonl.gz"):
            store.add_block(EvidenceBlock.from_dict(rec))
        for rec in iter_jsonl_gz("pattern_vertices.jsonl.gz"):
            store.add_vertex(PatternVertex.from_dict(rec))
        for rec in iter_jsonl_gz("person_pattern_incidences.jsonl.gz"):
            store.add_incidence(PersonPatternIncidence.from_dict(rec))
        for rec in iter_jsonl_gz("pattern_edges.jsonl.gz"):
            store.add_edge(PatternEdge.from_dict(rec))
        if "profiles.npz" in pins:
            read_verified("profiles.npz")
            with np.load(folder / "profiles.npz") as z:
                grouped: dict[str, dict[str, np.ndarray]] = defaultdict(dict)
                for k in z.files:
                    digest, sub = k.split("__", 1)
                    grouped[digest][sub] = z[k]
                store.profiles = dict(grouped)
        store.validate()
        return store
