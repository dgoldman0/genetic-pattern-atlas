"""Dated pattern observations and alternative evolutionary graphs for one catalog."""
from __future__ import annotations

from collections import ChainMap, Counter, defaultdict
from dataclasses import asdict, dataclass, field, replace
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any, Iterable, Mapping

from .components import CatalogMember, MarkerState, catalog_members, pattern_node_id
from .format import canonical_json
from .store import AtlasStore, StoreInvariantError


FORMAT = "pattern-history-1"
ACTIVE = {"strong", "weak"}
STATES = ACTIVE | {"inactive", "unpowered", "absent", "tested"}
CONTAINMENT = {"subdivision", "shared_core_in", "upward_extension"}
DESCENT = {"continuation", "branching", "fragmentation", "fusion"}
COMPARISONS = {"recurrence", "reassembly", "convergence"}


def _check(ok: object, reason: str) -> None:
    if not ok:
        raise StoreInvariantError(reason)


def _probability(value: float) -> bool:
    return type(value) in (float, int) and 0 <= value <= 1


def _digest(value: str) -> bool:
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def _identify(index: Mapping[str, CatalogMember | MarkerState], members: tuple[str, ...]) -> str:
    _check(members and len(set(members)) == len(members), "Empty or repeated constituent")
    for member in members:
        _check(member in index, f"Unknown catalog constituent or marker state {member}")
    return pattern_node_id(tuple(index[m].chrom for m in members), members)


@dataclass(frozen=True)
class Catalog:
    """Small in-memory index derived from a verified store. Never serialized."""
    manifest_sha256: str
    members: dict[str, CatalogMember]
    folder: Path | None = None

    @classmethod
    def open(cls, folder: Path, expected: str | None = None) -> Catalog:
        manifest = Path(folder) / "manifest.json"
        digest = sha256(manifest.read_bytes()).hexdigest()
        _check(expected is None or digest == expected, "Wrong history catalog manifest")
        store = AtlasStore.load(folder, load_incidences=False)
        _check(sha256(manifest.read_bytes()).hexdigest() == digest, "Catalog changed while loading")
        return cls(digest, catalog_members(store), Path(folder).resolve())

    def identify(self, members: tuple[str, ...]) -> str:
        return _identify(self.members, members)


@dataclass(frozen=True)
class Period:
    """An assessment in [start, end). None means an open lower date or unknown membership."""
    start: int | None
    end: int
    state: str
    active_members: tuple[str, ...] | None = None
    measures: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class Timeline:
    """A pattern as examined by one analysis, with its original evidence scope."""
    context: str
    pattern_id: str
    periods: tuple[Period, ...]
    source: str
    record: str
    evidence: dict[str, Any] = field(default_factory=dict)
    variant: str = ""

    @property
    def key(self) -> str:
        suffix = f"/{self.variant}" if self.variant else ""
        return f"{self.context}/{self.pattern_id}{suffix}"

    def node(self, index: int) -> str:
        return f"{self.key}@{self.periods[index].end}"


@dataclass(frozen=True, order=True)
class Containment:
    whole: str
    part: str
    relation: str


@dataclass(frozen=True)
class Event:
    """One joint hypothesis. Parents of a fusion belong in the same event."""
    kind: str
    before: tuple[str, ...]
    after: tuple[str, ...]
    evidence: str


@dataclass(frozen=True)
class Scenario:
    """One alternative network in an analysis. Weights apply to entire networks."""
    context: str
    name: str
    events: tuple[Event, ...]
    weight: float | None = None

    def shape(self) -> dict[str, Any]:
        parents: dict[str, set[str]] = defaultdict(set)
        nodes = set()
        for event in self.events:
            if event.kind in DESCENT:
                nodes.update(event.before)
                nodes.update(event.after)
                for child in event.after:
                    parents[child].update(event.before)
        return {
            "events": dict(Counter(e.kind for e in self.events)),
            "linked_nodes": len(nodes),
            "roots": len(nodes - parents.keys()),
            "reticulation_number": sum(len(p) - 1 for p in parents.values()) if nodes else None,
        }

    def relatives(self, node: str, *, ancestors: bool = False) -> list[str]:
        """Traverse only proposed descent in this scenario, even after complete turnover."""
        neighbors: dict[str, set[str]] = defaultdict(set)
        for event in self.events:
            if event.kind in DESCENT:
                src, dst = (event.after, event.before) if ancestors else (event.before, event.after)
                for s in src:
                    neighbors[s].update(dst)
        seen = {node}
        pending = [node]
        while pending:
            new = neighbors[pending.pop()] - seen
            pending.extend(new)
            seen.update(new)
        return sorted(seen - {node})


class HistoryGraph:
    """Membership, temporal evidence and candidate networks, bound to the same store."""

    def __init__(self, catalog: Catalog, sources: dict[str, str]):
        self.catalog = catalog
        self.sources = dict(sources)
        self.marker_states: dict[str, MarkerState] = {}
        self.patterns: dict[str, tuple[str, ...]] = {}
        self.timelines: dict[str, Timeline] = {}
        self.containment: set[Containment] = set()
        self.scenarios: dict[tuple[str, str], Scenario] = {}

    @property
    def members(self) -> Mapping[str, CatalogMember | MarkerState]:
        return ChainMap(self.catalog.members, self.marker_states)

    def _check_marker(self, token: str, state: MarkerState) -> None:
        _check(token == state.identifier and token not in self.catalog.members,
               "Conflicting marker state identity")
        _check(state.source in self.sources and isinstance(state.record, str) and state.record and
               isinstance(state.build, str) and state.build and
               _digest(state.grid_sha256), f"Missing marker source for {token}")
        n = len(state.positions)
        _check(type(state.chrom) is int and 1 <= state.chrom <= 22 and n > 0 and
               len(state.sequence) == len(state.cols) == len(state.first_allele) == n and
               isinstance(state.sequence, str) and set(state.sequence) <= set("ACGT") and
               all(type(p) is int and p > 0 for p in state.positions) and
               tuple(sorted(set(state.positions))) == state.positions and
               all(type(c) is int and c >= 0 for c in state.cols) and len(set(state.cols)) == n and
               all(type(x) is int and x in (0, 1) for x in state.first_allele),
               f"Invalid marker state {token}")

    def add_marker_state(self, state: MarkerState) -> str:
        """Attach a source-backed definition to this graph only."""
        token = state.identifier
        self._check_marker(token, state)
        first = self.marker_states.setdefault(token, state)
        # Later studies cite their own rows on timelines. Retain the original definition.
        _check(replace(state, source=first.source, record=first.record) == first,
               f"Conflicting marker state {token}")
        return token

    def define(self, members: Iterable[str]) -> str:
        parts = tuple(sorted(members))
        pid = _identify(self.members, parts)
        _check(self.patterns.setdefault(pid, parts) == parts, f"Pattern collision at {pid}")
        return pid

    def add_timeline(self, row: Timeline) -> None:
        _check(row.key not in self.timelines, f"Duplicate timeline {row.key}")
        self._check_timeline(row)
        self.timelines[row.key] = row

    def _check_timeline(self, row: Timeline) -> None:
        _check(row.source in self.sources and isinstance(row.record, str) and row.record,
               f"Missing source for {row.key}")
        _check(isinstance(row.evidence, dict), f"Invalid evidence for {row.key}")
        _check(row.context and not any(x in row.context + row.variant for x in "/@"),
               f"Invalid context or variant in {row.key}")
        _check(row.pattern_id in self.patterns and row.periods, f"Missing pattern or dates for {row.key}")
        parts = set(self.patterns[row.pattern_id])
        previous = None
        for period in row.periods:
            start, end = period.start, period.end
            _check(type(end) is int and (start is None or type(start) is int and start < end),
                   f"Invalid dates for {row.key}")
            _check(previous is None or start is not None and previous <= start,
                   f"Overlapping or unordered dates for {row.key}")
            previous = end
            _check(period.state in STATES, f"Unknown state for {row.key}")
            _check(isinstance(period.measures, dict), f"Invalid measures for {row.key}")
            active = period.active_members
            if active is not None:
                _check((not active or period.state in ACTIVE) and
                       len(set(active)) == len(active) and set(active) <= parts,
                       f"Invalid active members for {row.key}")
        for key in ("p_present", "history_confidence"):
            value = row.evidence.get(key)
            _check(value is None or _probability(value), f"Invalid {key} for {row.key}")
        posterior = row.evidence.get("calibrated_posteriors", {})
        _check(isinstance(posterior, dict), f"Invalid class probabilities for {row.key}")
        if posterior:
            # The published class probabilities are rounded to four decimals.
            _check(all(_probability(p) for p in posterior.values()) and
                   abs(math.fsum(posterior.values()) - 1) <= 0.00005 * len(posterior) + 1e-12,
                   f"Invalid class probabilities for {row.key}")

    def add_containment(self, link: Containment) -> None:
        _check(link not in self.containment, "Repeated containment link")
        self._check_containment(link)
        self.containment.add(link)

    def _check_containment(self, link: Containment) -> None:
        whole = self.timelines.get(link.whole)
        part = self.timelines.get(link.part)
        _check(whole and part and whole.context == part.context and link.relation in CONTAINMENT,
               f"Invalid containment endpoints or relation {link}")
        _check(set(self.patterns[part.pattern_id]) < set(self.patterns[whole.pattern_id]),
               f"Not a strict subset {link}")

    def add_scenario(self, scenario: Scenario) -> None:
        key = (scenario.context, scenario.name)
        _check(key not in self.scenarios, f"Repeated scenario {key}")
        self.scenarios[key] = scenario

    def _check_scenario(self, scenario: Scenario, nodes: dict[str, tuple[str, Period]]) -> None:
        _check(scenario.name and scenario.events, "Missing scenario name or events")
        incoming = set()
        transitions = set()
        for event in scenario.events:
            kind, before, after = event.kind, event.before, event.after
            _check(kind in DESCENT | COMPARISONS and isinstance(event.evidence, str) and event.evidence,
                   "Unknown event or missing evidence")
            _check(before and after and len(set(before + after)) == len(before + after),
                   "Empty or repeated event endpoint")
            _check((len(before) > 1) == (kind == "fusion") and
                   (len(after) > 1) == (kind in {"branching", "fragmentation"}),
                   f"Wrong number of endpoints for {kind}")
            for node in before + after:
                _check(node in nodes and nodes[node][0] == scenario.context, f"Unknown or foreign node {node}")
                _check(nodes[node][1].state in ACTIVE, f"Inactive event endpoint {node}")
            last = max(nodes[node][1].end for node in before)
            starts = [nodes[node][1].start for node in after]
            _check(all(s is not None and last <= s for s in starts), f"Overlapping or backward {kind}")
            if kind == "continuation":
                _check(last == starts[0], "A continuation cannot bridge an observation gap")
            pairs = {(a, b) for a in before for b in after}
            _check(pairs.isdisjoint(transitions), "Repeated or conflicting transition")
            transitions.update(pairs)
            if kind in DESCENT:
                _check(not incoming.intersection(after), "Use one joint fusion or separate scenarios")
                incoming.update(after)

    def validate(self) -> None:
        _check(self.patterns and self.timelines, "Empty history graph")
        _check(_digest(self.catalog.manifest_sha256), "Invalid catalog digest")
        for name, digest in self.sources.items():
            _check(name and name != ".." and Path(name).name == name and _digest(digest),
                   f"Invalid source {name}")
        for token, state in self.marker_states.items():
            self._check_marker(token, state)
        index = self.members
        for pid, parts in self.patterns.items():
            _check(_identify(index, parts) == pid and tuple(sorted(parts)) == parts,
                   f"Changed pattern definition {pid}")
        nodes = {}
        for key, row in self.timelines.items():
            _check(key == row.key, "Timeline key mismatch")
            self._check_timeline(row)
            for i, period in enumerate(row.periods):
                nodes[row.node(i)] = (row.context, period)
        for link in self.containment:
            self._check_containment(link)
        weights = defaultdict(list)
        for key, scenario in self.scenarios.items():
            _check(key == (scenario.context, scenario.name), "Scenario key mismatch")
            self._check_scenario(scenario, nodes)
            weights[scenario.context].append(scenario.weight)
        for context, values in weights.items():
            if any(v is not None for v in values):
                _check(all(_probability(v) for v in values) and abs(math.fsum(values) - 1) < 1e-9,
                       f"Incomplete network probabilities in {context}")

    def census(self) -> dict[str, Any]:
        return {
            "patterns": len(self.patterns),
            "constituents": len({m for parts in self.patterns.values() for m in parts}),
            "timelines": len(self.timelines),
            "contexts": dict(Counter(r.context for r in self.timelines.values())),
            "periods": dict(Counter(p.state for r in self.timelines.values() for p in r.periods)),
            "containment": dict(Counter(c.relation for c in self.containment)),
            "scenarios": [
                {"context": s.context, "name": s.name, "weight": s.weight, **s.shape()}
                for _, s in sorted(self.scenarios.items())
            ],
        }

    def inspect(self, *, pattern: str | None = None, vertex: str | None = None,
                member: str | None = None, context: str | None = None) -> dict[str, Any]:
        """Look up timelines, containing patterns and incident events in either direction."""
        if vertex:
            _check(vertex in self.catalog.members, f"Unknown vertex {vertex}")
        if member:
            _check(member in self.members, f"Unknown constituent {member}")
        selected = set()
        for key, row in self.timelines.items():
            if context and context != row.context or pattern and pattern != row.pattern_id:
                continue
            parts = self.patterns[row.pattern_id]
            if member and member not in parts:
                continue
            if vertex and not any(vertex in self.catalog.members[m].vertices for m in parts
                                  if m in self.catalog.members):
                continue
            selected.add(key)
        _check(selected, "No matching history records")
        rows = [self.timelines[k] for k in sorted(selected)]
        if not pattern:
            return {"matches": [
                {"timeline": row.key, "pattern_id": row.pattern_id, "context": row.context,
                 "source": row.source, "record": row.record,
                 **({"label": row.evidence["label"]} if "label" in row.evidence else {}),
                 "history_call": row.evidence.get("history_call"),
                 "history_state": row.evidence.get("history_state")} for row in rows
            ]}
        events = []
        for _, scenario in sorted(self.scenarios.items()):
            for event in scenario.events:
                if any(n.rsplit("@", 1)[0] in selected for n in event.before + event.after):
                    events.append({"context": scenario.context, "scenario": scenario.name,
                                   "weight": scenario.weight, **asdict(event)})
        return {
            "pattern_id": pattern,
            "members": {m: asdict(self.members[m]) for m in self.patterns[pattern]},
            "timelines": [
                {**asdict(row), "timeline": row.key,
                 "periods": [{"node": row.node(i), **asdict(p)} for i, p in enumerate(row.periods)]}
                for row in rows
            ],
            "containment": [asdict(c) for c in sorted(self.containment)
                            if c.whole in selected or c.part in selected],
            "events": events,
        }

    def _payload(self) -> bytes:
        self.validate()
        scenarios = []
        for _, s in sorted(self.scenarios.items()):
            events = [{"kind": e.kind, "before": sorted(e.before), "after": sorted(e.after),
                       "evidence": e.evidence} for e in s.events]
            scenarios.append({"context": s.context, "name": s.name, "weight": s.weight,
                              "events": sorted(events, key=canonical_json)})
        data = {
            "format": FORMAT, "catalog_manifest_sha256": self.catalog.manifest_sha256,
            "sources": self.sources, "patterns": self.patterns,
            "timelines": [asdict(t) for _, t in sorted(self.timelines.items())],
            "containment": [asdict(c) for c in sorted(self.containment)],
            "scenarios": scenarios,
        }
        if self.marker_states:
            data["marker_states"] = {key: asdict(state) for key, state in self.marker_states.items()}
        return (canonical_json(data) + "\n").encode()

    def digest(self) -> str:
        """Identify the validated graph before a subsequent study adds evidence."""
        return sha256(self._payload()).hexdigest()

    def _manifest(self, payload: bytes) -> dict[str, Any]:
        return {
            "format": FORMAT, "catalog_manifest_sha256": self.catalog.manifest_sha256,
            "sources": self.sources, "census": self.census(),
            "graph_bytes": len(payload), "graph_sha256": sha256(payload).hexdigest(),
        }

    def save(self, folder: Path) -> dict[str, Any]:
        """Seal a new companion directory without modifying the catalog or existing graphs."""
        payload = self._payload()
        manifest = self._manifest(payload)
        folder = Path(folder)
        if self.catalog.folder is not None:
            _check(not folder.resolve().is_relative_to(self.catalog.folder), "Cannot write inside the catalog")
        folder.mkdir(parents=True, exist_ok=False)
        (folder / "graph.json").write_bytes(payload)
        (folder / "manifest.json").write_text(canonical_json(manifest) + "\n", encoding="utf-8")
        return manifest

    @classmethod
    def load(cls, folder: Path, catalog: Catalog, *, sources: Path | None = None) -> HistoryGraph:
        """Check both digests, canonical data, references, chronology and the complete census."""
        folder = Path(folder)
        try:
            manifest = json.loads((folder / "manifest.json").read_bytes())
            _check(manifest["format"] == FORMAT, "Unrecognized history graph format")
            _check(manifest["catalog_manifest_sha256"] == catalog.manifest_sha256,
                   "Wrong history catalog manifest")
            payload = (folder / "graph.json").read_bytes()
            _check(len(payload) == manifest["graph_bytes"] and
                   sha256(payload).hexdigest() == manifest["graph_sha256"], "History digest mismatch")
            data = json.loads(payload)
            graph = cls(catalog, data["sources"])
            for token, spec in data.get("marker_states", {}).items():
                for field_name in ("positions", "cols", "first_allele"):
                    spec[field_name] = tuple(spec[field_name])
                _check(graph.add_marker_state(MarkerState(**spec)) == token, "Invalid marker state ID")
            for pid, members in data["patterns"].items():
                _check(graph.define(members) == pid, f"Invalid pattern ID {pid}")
            for row in data["timelines"]:
                periods = []
                for period in row.pop("periods"):
                    if period["active_members"] is not None:
                        period["active_members"] = tuple(period["active_members"])
                    periods.append(Period(**period))
                graph.add_timeline(Timeline(periods=tuple(periods), **row))
            for link in data["containment"]:
                graph.add_containment(Containment(**link))
            for spec in data["scenarios"]:
                events = tuple(Event(e["kind"], tuple(e["before"]), tuple(e["after"]), e["evidence"])
                               for e in spec.pop("events"))
                graph.add_scenario(Scenario(events=events, **spec))
            _check(graph._payload() == payload, "Noncanonical or inconsistent history data")
            _check(graph._manifest(payload) == manifest, "History manifest or census mismatch")
            if sources is not None:
                for name, digest in graph.sources.items():
                    _check(sha256((Path(sources) / name).read_bytes()).hexdigest() == digest,
                           f"History source mismatch: {name}")
            return graph
        except (AttributeError, KeyError, TypeError) as exc:
            raise StoreInvariantError(f"Invalid history graph: {exc}") from exc
