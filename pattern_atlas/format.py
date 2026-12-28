"""Canonical schema: 1 record format for Genetic Pattern Atlas (standard library only).

Defines the five serialized record types persisted in an AtlasStore directory:
  1. PersonRecord           - global biological-person role & atomic nuclear-family provenance
  2. EvidenceBlock          - immutable genomic coordinate window, marker digest, and split role
  3. PatternVertex          - versioned pattern node with fit provenance and boundary uncertainty
  4. PersonPatternIncidence - weighted biological-person membership with copy alternatives
  5. PatternEdge            - typed same-scale or cross-scale vertex relationship with alternatives

See FORMAT.md for the complete specification.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from hashlib import sha256
import json
from typing import Any

SCHEMA_VERSION = 1

VALID_SPLIT_ROLES = frozenset({"reference", "catalog", "fit", "discovery", "evaluation"})
FIT_ONLY_ROLES = frozenset({"reference", "catalog", "fit"})

REVIEW_ORDER: tuple[str, ...] = (
    "none",
    "pass",
    "lineage_unknown",
    "damage_unknown",
    "provisional_pass",
    "damage_recorded",
)
REVIEW_RANK: dict[str, int] = {r: i for i, r in enumerate(REVIEW_ORDER)}

VALID_VERTEX_KINDS = frozenset({
    "core_segment",
    "branch_extension",
    "local_haplotype",
    "observed_pair",
    "compound_branch",
    "cross_chrom_module",
    "cross_scale_composite",
})

VALID_COPY_RESOLUTIONS = frozenset({
    "unresolved_pseudohaploid",
    "multi_copy_mixture",
    "phased",
})

VALID_EDGE_RELATIONS = frozenset({
    "contains",
    "contains_scale",
    "overlaps",
    "left_branch",
    "right_branch",
    "flank_short_ld_left",
    "flank_short_ld_right",
    "junction",
    "local_cooccurrence",
    "competing_copy",
    "cross_scale_branch",
    "cross_chrom_cooccurrence",
    "module_member",
})


def canonical_json(obj: Any) -> str:
    """Deterministic UTF-8 JSON encoding with sorted keys and no NaN/Inf."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def content_id(prefix: str, payload: Any, length: int = 16) -> str:
    """Deterministic content-addressed record identifier."""
    digest = sha256(canonical_json(payload).encode("utf-8")).hexdigest()
    return f"{prefix}_{digest[:length]}"


@dataclass(frozen=True)
class PersonRecord:
    """Global biological-person split assignment and atomic nuclear-family membership."""

    person_id: str
    split_role: str
    family_unit: str
    fit_views: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "person_id": self.person_id,
            "split_role": self.split_role,
            "family_unit": self.family_unit,
            "fit_views": list(self.fit_views),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "PersonRecord":
        return cls(
            person_id=str(data["person_id"]),
            split_role=str(data["split_role"]),
            family_unit=str(data["family_unit"]),
            fit_views=tuple(sorted(str(x) for x in data.get("fit_views", ()))),
        )


@dataclass(frozen=True)
class EvidenceBlock:
    """Immutable observation window, marker digest, and split provenance."""

    block_id: str
    build: str
    map_id: str
    chrom: int
    start_cm: float
    end_cm: float
    n_markers: int
    marker_digest: str
    source_release: str
    source_panel: str
    view_name: str
    split_role: str
    provenance: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "EvidenceBlock":
        return cls(
            block_id=str(data["block_id"]),
            build=str(data["build"]),
            map_id=str(data["map_id"]),
            chrom=int(data["chrom"]),
            start_cm=float(data["start_cm"]),
            end_cm=float(data["end_cm"]),
            n_markers=int(data["n_markers"]),
            marker_digest=str(data["marker_digest"]),
            source_release=str(data["source_release"]),
            source_panel=str(data["source_panel"]),
            view_name=str(data["view_name"]),
            split_role=str(data["split_role"]),
            provenance=dict(data.get("provenance", {})),
        )


@dataclass(frozen=True)
class PatternVertex:
    """First-class versioned genetic pattern node."""

    vertex_id: str
    version: int
    builder: str
    kind: str
    fit_view: str
    chrom: int | None
    chroms: tuple[int, ...]
    start_cm: float | None
    end_cm: float | None
    left_boundary_ci: tuple[float, float] | None
    right_boundary_ci: tuple[float, float] | None
    evidence_block_ids: tuple[str, ...]
    competing_set_id: str
    copy_resolution: str
    profile_digest: str
    n_fit_carriers: int
    eff_mass_fit: float
    ll_gain: float
    parent_versions: tuple[str, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["chroms"] = list(self.chroms)
        d["evidence_block_ids"] = list(self.evidence_block_ids)
        d["parent_versions"] = list(self.parent_versions)
        if self.left_boundary_ci is not None:
            d["left_boundary_ci"] = list(self.left_boundary_ci)
        if self.right_boundary_ci is not None:
            d["right_boundary_ci"] = list(self.right_boundary_ci)
        return d

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "PatternVertex":
        lci = data.get("left_boundary_ci")
        rci = data.get("right_boundary_ci")
        return cls(
            vertex_id=str(data["vertex_id"]),
            version=int(data["version"]),
            builder=str(data["builder"]),
            kind=str(data["kind"]),
            fit_view=str(data["fit_view"]),
            chrom=None if data["chrom"] is None else int(data["chrom"]),
            chroms=tuple(int(c) for c in data["chroms"]),
            start_cm=None if data["start_cm"] is None else float(data["start_cm"]),
            end_cm=None if data["end_cm"] is None else float(data["end_cm"]),
            left_boundary_ci=None if lci is None else (float(lci[0]), float(lci[1])),
            right_boundary_ci=None if rci is None else (float(rci[0]), float(rci[1])),
            evidence_block_ids=tuple(str(b) for b in data["evidence_block_ids"]),
            competing_set_id=str(data["competing_set_id"]),
            copy_resolution=str(data["copy_resolution"]),
            profile_digest=str(data["profile_digest"]),
            n_fit_carriers=int(data["n_fit_carriers"]),
            eff_mass_fit=float(data["eff_mass_fit"]),
            ll_gain=float(data["ll_gain"]),
            parent_versions=tuple(str(p) for p in data.get("parent_versions", ())),
            metadata=dict(data.get("metadata", {})),
        )


@dataclass(frozen=True)
class PersonPatternIncidence:
    """Weighted bipartite incidence linking a biological individual to a pattern vertex."""

    person_id: str
    genetic_id: str
    vertex_id: str
    block_id: str
    view_name: str
    split_role: str
    posterior_any: float | None
    posterior_copy0: float | None
    posterior_copy1: float | None
    posterior_both: float | None
    posterior_neither: float | None
    llr: float
    n_obs_markers: int
    supported: bool
    competing_set_id: str
    relation_class: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "PersonPatternIncidence":
        def opt_float(key: str) -> float | None:
            v = data.get(key)
            return None if v is None else float(v)

        return cls(
            person_id=str(data["person_id"]),
            genetic_id=str(data["genetic_id"]),
            vertex_id=str(data["vertex_id"]),
            block_id=str(data["block_id"]),
            view_name=str(data["view_name"]),
            split_role=str(data["split_role"]),
            posterior_any=opt_float("posterior_any"),
            posterior_copy0=opt_float("posterior_copy0"),
            posterior_copy1=opt_float("posterior_copy1"),
            posterior_both=opt_float("posterior_both"),
            posterior_neither=opt_float("posterior_neither"),
            llr=float(data["llr"]),
            n_obs_markers=int(data["n_obs_markers"]),
            supported=bool(data["supported"]),
            competing_set_id=str(data["competing_set_id"]),
            relation_class=str(data["relation_class"]),
        )


@dataclass(frozen=True)
class PatternEdge:
    """Typed same-scale or cross-scale relationship between two pattern vertices."""

    edge_id: str
    src_vertex_id: str
    dst_vertex_id: str
    relation: str
    builder: str
    view_name: str
    split_role: str
    evidence_block_ids: tuple[str, ...]
    n_shared: int
    eff_mass_joint: float
    effect_size: float
    competing_alternatives: tuple[dict[str, Any], ...] = ()
    metrics: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["evidence_block_ids"] = list(self.evidence_block_ids)
        d["competing_alternatives"] = [dict(x) for x in self.competing_alternatives]
        return d

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "PatternEdge":
        return cls(
            edge_id=str(data["edge_id"]),
            src_vertex_id=str(data["src_vertex_id"]),
            dst_vertex_id=str(data["dst_vertex_id"]),
            relation=str(data["relation"]),
            builder=str(data["builder"]),
            view_name=str(data["view_name"]),
            split_role=str(data["split_role"]),
            evidence_block_ids=tuple(str(b) for b in data["evidence_block_ids"]),
            n_shared=int(data["n_shared"]),
            eff_mass_joint=float(data["eff_mass_joint"]),
            effect_size=float(data["effect_size"]),
            competing_alternatives=tuple(dict(x) for x in data.get("competing_alternatives", ())),
            metrics=dict(data.get("metrics", {})),
        )
