"""Manifest-pinned, standard-library-only external supplement reader for Genetic Pattern Atlas.

Keeps `schema: 1` `AtlasStore` records untouched while allowing verified read-only lookup
of external pattern annotations and separate companion-scan patterns keyed to the exact
SHA-256 digest of a catalog's `manifest.json`.
"""
from __future__ import annotations

from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any

from .components import rare_components
from .format import canonical_json
from .store import AtlasStore

SUPPLEMENT_SCHEMA_VERSION = 1
VALID_TARGET_KINDS = frozenset({"vertex", "rare_cluster", "mini_y_core", "interval"})


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _check_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        _require(math.isfinite(obj), f"Non-finite float at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _check_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _check_finite(v, f"{path}[{i}]")


def _validate_span(rec: dict[str, Any], label: str) -> tuple[int, int, int]:
    chrom = rec.get("chrom")
    start_bp = rec.get("start_bp")
    end_bp = rec.get("end_bp")
    _require(isinstance(chrom, int) and 1 <= chrom <= 22, f"{label}: invalid chrom {chrom!r}")
    _require(isinstance(start_bp, int) and isinstance(end_bp, int) and 0 <= start_bp <= end_bp,
             f"{label}: invalid physical span [{start_bp!r}, {end_bp!r}]")
    return chrom, start_bp, end_bp


def validate_supplement_payload(payload: dict[str, Any]) -> dict[str, Any]:
    """Validate structure and determinism invariants of a supplement JSON payload."""
    _require(isinstance(payload, dict), "Supplement payload must be a JSON object")
    _require(payload.get("supplement_schema") == SUPPLEMENT_SCHEMA_VERSION,
             f"Unsupported supplement_schema: {payload.get('supplement_schema')!r}")
    name = payload.get("name")
    _require(isinstance(name, str) and bool(name.strip()), "Supplement requires a non-empty name")
    manifest_hex = payload.get("store_manifest")
    _require(isinstance(manifest_hex, str) and len(manifest_hex) == 64,
             "Supplement store_manifest must be a 64-character SHA-256 hex digest")
    _check_finite(payload)

    annotations = payload.get("annotations", [])
    companion = payload.get("companion_patterns", [])
    _require(isinstance(annotations, list), "annotations must be a list")
    _require(isinstance(companion, list), "companion_patterns must be a list")

    seen_ann: set[str] = set()
    for i, rec in enumerate(annotations):
        _require(isinstance(rec, dict), f"annotations[{i}] must be an object")
        aid = rec.get("annotation_id")
        _require(isinstance(aid, str) and bool(aid), f"annotations[{i}] missing annotation_id")
        _require(aid not in seen_ann, f"Duplicate annotation_id {aid!r}")
        seen_ann.add(aid)
        tk = rec.get("target_kind")
        _require(tk in VALID_TARGET_KINDS, f"annotations[{i}] invalid target_kind {tk!r}")
        tid = rec.get("target_id")
        _require(isinstance(tid, str) and bool(tid), f"annotations[{i}] missing target_id")
        _validate_span(rec, f"annotations[{i}]")
        cat = rec.get("category")
        _require(isinstance(cat, str) and bool(cat), f"annotations[{i}] missing category")

    seen_comp: set[str] = set()
    for i, rec in enumerate(companion):
        _require(isinstance(rec, dict), f"companion_patterns[{i}] must be an object")
        pid = rec.get("pattern_id")
        _require(isinstance(pid, str) and bool(pid), f"companion_patterns[{i}] missing pattern_id")
        _require(pid not in seen_comp, f"Duplicate pattern_id {pid!r}")
        seen_comp.add(pid)
        _validate_span(rec, f"companion_patterns[{i}]")
        cat = rec.get("category")
        _require(isinstance(cat, str) and bool(cat), f"companion_patterns[{i}] missing category")
        _require(isinstance(rec.get("novel_vs_catalog", False), bool),
                 f"companion_patterns[{i}] novel_vs_catalog must be bool")

    return payload


def write_supplement(path: Path, payload: dict[str, Any]) -> str:
    """Validate and serialize a supplement JSON deterministically, returning its SHA-256."""
    validate_supplement_payload(payload)
    # Sort annotations and companion_patterns deterministically by primary key
    ordered = dict(payload)
    ordered["annotations"] = sorted(
        payload.get("annotations", []),
        key=lambda r: (r["chrom"], r["start_bp"], r["end_bp"], r["annotation_id"]),
    )
    ordered["companion_patterns"] = sorted(
        payload.get("companion_patterns", []),
        key=lambda r: (r["chrom"], r["start_bp"], r["end_bp"], r["pattern_id"]),
    )
    raw = (canonical_json(ordered) + "\n").encode("utf-8")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(raw)
    return sha256(raw).hexdigest()


class SupplementCatalog:
    """Read-only, manifest-verified external annotation and companion-pattern sidecar."""

    def __init__(self, store_manifest_sha256: str, supplement_path: Path):
        raw = supplement_path.read_bytes()
        self.path = supplement_path
        self.sha256 = sha256(raw).hexdigest()
        payload = validate_supplement_payload(json.loads(raw.decode("utf-8")))
        if payload["store_manifest"] != store_manifest_sha256:
            raise ValueError(
                f"Supplement {supplement_path.name} pins store_manifest {payload['store_manifest'][:12]}... "
                f"but store has {store_manifest_sha256[:12]}..."
            )
        self.name: str = payload["name"]
        self.description: str = str(payload.get("description", ""))
        self.store_manifest: str = payload["store_manifest"]
        self.source_report: str | None = payload.get("source_report")
        self.source_report_sha256: str | None = payload.get("source_report_sha256")
        self.metadata: dict[str, Any] = dict(payload.get("metadata", {}))
        self.annotations: tuple[dict[str, Any], ...] = tuple(payload.get("annotations", []))
        self.companion_patterns: tuple[dict[str, Any], ...] = tuple(payload.get("companion_patterns", []))
        self._ann_by_target: dict[str, list[dict[str, Any]]] = {}
        self._ann_by_id: dict[str, dict[str, Any]] = {}
        for rec in self.annotations:
            self._ann_by_id[rec["annotation_id"]] = rec
            self._ann_by_target.setdefault(rec["target_id"], []).append(rec)
        self._comp_by_id: dict[str, dict[str, Any]] = {rec["pattern_id"]: rec for rec in self.companion_patterns}

    @classmethod
    def open(cls, store_dir: Path, supplement_path: Path) -> "SupplementCatalog":
        manifest_path = Path(store_dir) / "manifest.json"
        if not manifest_path.is_file():
            raise ValueError(f"Missing store manifest: {manifest_path}")
        manifest_sha = sha256(manifest_path.read_bytes()).hexdigest()
        return cls(manifest_sha, Path(supplement_path))

    def census(self) -> dict[str, Any]:
        return {
            "supplement_schema": SUPPLEMENT_SCHEMA_VERSION,
            "name": self.name,
            "description": self.description,
            "store_manifest": self.store_manifest,
            "supplement_sha256": self.sha256,
            "source_report": self.source_report,
            "source_report_sha256": self.source_report_sha256,
            "n_annotations": len(self.annotations),
            "annotations_by_target_kind": dict(sorted(Counter(r["target_kind"] for r in self.annotations).items())),
            "annotations_by_category": dict(sorted(Counter(r["category"] for r in self.annotations).items())),
            "n_companion_patterns": len(self.companion_patterns),
            "companion_by_category": dict(sorted(Counter(r["category"] for r in self.companion_patterns).items())),
            "companion_novel_vs_catalog": sum(1 for r in self.companion_patterns if r.get("novel_vs_catalog")),
        }

    def find_annotations(
        self,
        *,
        target_id: str | None = None,
        annotation_id: str | None = None,
        target_kind: str | None = None,
        category: str | None = None,
        chrom: int | None = None,
        start_bp: int | None = None,
        end_bp: int | None = None,
    ) -> list[dict[str, Any]]:
        if annotation_id is not None:
            rec = self._ann_by_id.get(annotation_id)
            return [rec] if rec is not None else []
        pool = self._ann_by_target.get(target_id, []) if target_id is not None else self.annotations
        out: list[dict[str, Any]] = []
        for rec in pool:
            if target_kind is not None and rec["target_kind"] != target_kind:
                continue
            if category is not None and rec["category"] != category:
                continue
            if chrom is not None and rec["chrom"] != chrom:
                continue
            if start_bp is not None and rec["end_bp"] < start_bp:
                continue
            if end_bp is not None and rec["start_bp"] > end_bp:
                continue
            out.append(rec)
        return out

    def find_companion(
        self,
        *,
        pattern_id: str | None = None,
        category: str | None = None,
        chrom: int | None = None,
        start_bp: int | None = None,
        end_bp: int | None = None,
        novel_only: bool = False,
    ) -> list[dict[str, Any]]:
        if pattern_id is not None:
            rec = self._comp_by_id.get(pattern_id)
            return [rec] if rec is not None else []
        out: list[dict[str, Any]] = []
        for rec in self.companion_patterns:
            if category is not None and rec["category"] != category:
                continue
            if chrom is not None and rec["chrom"] != chrom:
                continue
            if start_bp is not None and rec["end_bp"] < start_bp:
                continue
            if end_bp is not None and rec["start_bp"] > end_bp:
                continue
            if novel_only and not rec.get("novel_vs_catalog", False):
                continue
            out.append(rec)
        return out

    def for_vertex(self, store: AtlasStore, vertex_id: str) -> dict[str, Any]:
        """Resolve annotations and overlapping companion patterns for a catalog vertex."""
        v = store.vertices[vertex_id]
        keys = {vertex_id, f"lc:{vertex_id}"}
        # If vertex is a rare_pair, also resolve its parent rare cluster ID
        if v.builder == "rare_pair":
            for comp in rare_components(store):
                if vertex_id in comp.vertex_ids:
                    keys.add(comp.cluster_id)
                    break
        direct: list[dict[str, Any]] = []
        seen_ids: set[str] = set()
        for k in sorted(keys):
            for rec in self._ann_by_target.get(k, ()):
                if rec["annotation_id"] not in seen_ids:
                    seen_ids.add(rec["annotation_id"])
                    direct.append(rec)

        overlapping_companion: list[dict[str, Any]] = []
        bps: list[int] = []
        markers = v.metadata.get("markers")
        if isinstance(markers, list):
            bps.extend(int(m["bp"]) for m in markers if isinstance(m, dict) and "bp" in m)
        if not bps and v.builder == "local_combination":
            for pid in v.metadata.get("parts", ()):
                part = store.vertices.get(pid)
                if part is not None and isinstance(part.metadata.get("markers"), list):
                    bps.extend(
                        int(m["bp"]) for m in part.metadata["markers"]
                        if isinstance(m, dict) and "bp" in m
                    )
        if v.chrom is not None and bps:
            s_bp, e_bp = min(bps), max(bps)
            overlapping_companion = self.find_companion(chrom=v.chrom, start_bp=s_bp, end_bp=e_bp)

        return {
            "supplement_name": self.name,
            "supplement_sha256": self.sha256,
            "annotations": direct,
            "overlapping_companion_patterns": overlapping_companion,
        }
