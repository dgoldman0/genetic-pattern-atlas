"""Import tested subsets and frozen marker definitions without proposing ancestry."""
from __future__ import annotations

from collections import defaultdict
import json
from pathlib import Path

from ..builders.inputs import GRID
from ..components import MarkerState
from ..history import Containment, HistoryGraph, Period, Timeline
from .biographies import SUMMARY, read_pinned
from .chronology import HORIZONS

PREDICTION_GRAPH = "7c063243dd75480ec958526776f3dfe8f7113fc9436a87d88bac333003ee96cb"
MODERN = "modern_patterns.json"
BACKWARD = "backward_patterns.json"
SOURCES = {
    MODERN: "e365314593a7c16ebb6ec2c1a710c2c8f854a8fe919356d47b9d559ca304c065",
    BACKWARD: "449cf91a643097fa46114ff448b70c3444f54ee4270b76ab4b20b5aff77a6692",
    "modern_first.json": "33f9136392ceb1cf08ea6e7a06c58e0fc589dd077a762da1f6352f2756987f32",
}
CONTEXT = "backward:Global"
SEARCH = dict(minimum_families=80, minimum_observed_per_four_markers=2,
              controls_within=["country", "assay", "period", "role"],
              historical_measure="partial_allele_agreement", genome_wide_ancestry_adjusted=False)


def add_predictor_subset(graph: HistoryGraph, parent: Timeline, label: str) -> Timeline:
    """Follow predictors separately. All pair counts remain with the original census."""
    census = graph.timelines[parent.evidence["full_definition"]]
    predictors = parent.evidence["predictors"]
    by_chrom = {str(graph.members[m].chrom): m for m in predictors}
    if (census.source != SUMMARY or census.pattern_id != parent.pattern_id
            or len(by_chrom) != len(predictors)
            or any(census.evidence["members_by_chromosome"][c] != m for c, m in by_chrom.items())):
        raise ValueError("Predictors do not match the full biography")
    evidence = dict(label=label, evidence_scope="subset_of_previously_tested_families",
                    members_by_chromosome=by_chrom, pairs_from=census.key,
                    prediction_of_remaining_members=parent.key, member_flags=census.evidence["member_flags"],
                    targets=parent.evidence["targets"], history_state="unresolved")
    periods = []
    for source, comparison in zip(census.periods, parent.periods, strict=True):
        if (source.start, source.end) != (comparison.start, comparison.end):
            raise ValueError("Subset dates disagree with the census")
        measures = dict(members={m: source.measures["members"][m] for m in predictors},
                        prediction_of_remaining_members={k: v["prediction"] for k, v in comparison.measures.items()})
        for label_key in ("adjusted", "adjusted_omit_site"):
            counts = comparison.measures[label_key]["full_definition_counts"]
            histogram = counts["predictor_flags_among_flagged"]
            if (len(histogram) != len(predictors)+1 or sum(histogram) != counts["flagged"]
                    or sum(histogram[2:]) != counts["predictor_two"]
                    or label_key == "adjusted" and counts["flagged"] != source.measures["hits"]):
                raise ValueError("Inconsistent subgroup family counts")
            measures["all_sites" if label_key == "adjusted" else "largest_site_omitted"] = dict(
                families=counts["n"], two_or_more_measured=counts["predictor_two_eligible"],
                two_or_more_flagged=counts["predictor_two"], all_flagged=histogram[-1],
                among_families_flagged_on_full_definition=dict(
                    families=counts["flagged"], subgroup_flag_count_histogram=histogram,
                    flagged_in_subgroup_and_remainder=counts["both_sides"]))
        periods.append(Period(source.start, source.end, "tested", measures=measures))
    row = Timeline(parent.context, graph.define(predictors), tuple(periods), parent.source,
                   parent.record, evidence)
    graph.add_timeline(row)
    graph.add_containment(Containment(parent.key, row.key, "subdivision"))
    return row


def _bounds(horizon: str):
    for i, (name, start, end) in enumerate(HORIZONS):
        if name == horizon:
            return None if i == 0 else int(start), int(end)
    raise ValueError(f"Unknown period {horizon}")


def _assessment(horizon, score, record, **measures):
    start, end = _bounds(horizon)
    return Period(start, end, "unpowered" if score is None else "tested",
                  measures=dict(horizon=horizon, record=record, **measures))


def _state(w, index):
    return MarkerState("GRCh37", w["chrom"], tuple(w["positions"]), w["sequence"], GRID,
                       tuple(w["cols"]), tuple(w["first_allele"]), MODERN, f"/windows/{index}")


def add_backward_search(graph: HistoryGraph, reports: Path) -> None:
    """Keep modern validation undated and index each search by its earlier evaluation."""
    docs = {name: json.loads(read_pinned(reports / name, pin)) for name, pin in SOURCES.items()}
    modern, study = docs[MODERN], docs[BACKWARD]
    pins = study["pins"]
    if (pins["store_manifest"] != graph.catalog.manifest_sha256 or pins["modern"] != SOURCES[MODERN]
            or pins["markers_snp"] != GRID or modern["pins"]["grid"] != GRID
            or docs["modern_first.json"]["pins"] != modern["pins"]):
        raise ValueError("Mixed catalog or modern sources")
    graph.sources.update(SOURCES)
    windows = modern["windows"]
    used = {i for g in modern["groups"] for i in g["windows"]}
    used.update(w["window"] for r in study["changes"] for w in r["nomination"]["winners"])
    tokens = {i: graph.add_marker_state(_state(windows[i], i)) for i in sorted(used)}
    supports = {(s["role"], s["period"]): s for s in study["supports"]}

    def support(role, horizon, indices):
        cell = supports[role, horizon]
        return dict(families=cell["n"], exchangeable=cell["exchangeable"], cells=cell["cells"],
                    measured={tokens[j]: cell["observed"][j] for j in indices})

    def role_members(indices):
        if len({windows[j]["chrom"] for j in indices}) != len(indices):
            raise ValueError("Repeated chromosome in backward study")
        return [tokens[j] for j in indices]

    base = {}
    for k, group in enumerate(modern["groups"]):
        rank = k+1
        indices = group["windows"]
        members = role_members(indices)
        if len(members) != 4 or sum(group["by_population"].values()) != group["complete"]:
            raise ValueError("Invalid modern group or complete carrier counts")
        periods = []
        for j, direct in enumerate(study["direct"]):
            if direct["rank"] == rank:
                h = direct["period"]
                periods.append(_assessment(h, direct["r"], f"/direct/{j}", direct=direct,
                                           replication=support("replication", h, indices)))
        if [p.measures["horizon"] for p in periods] != [h[0] for h in HORIZONS]:
            raise ValueError("Incomplete direct historical search")
        evidence = dict(
            label=f"Modern group {rank}", evidence_scope="modern_group_with_partial_historical_agreement",
            history_state="unresolved", anchors=members[:2], targets=members[2:],
            modern=dict(source=MODERN, record=f"/groups/{k}", group=group,
                        sample={name: sum(labels.values()) for name, labels in modern["sample"].items()},
                        first_placement_source="modern_first.json",
                        first_placement_groups=len(docs["modern_first.json"]["groups"])),
            regional_span_overlap_only=study["regional"]["groups"][k],
            **SEARCH)
        row = Timeline(CONTEXT, graph.define(members), tuple(periods), BACKWARD, "/direct", evidence)
        graph.add_timeline(row)
        base[rank] = row

    expansions = defaultdict(list)
    for j, trial in enumerate(study["changes"]):
        rank = trial["rank"]
        row = base[rank]
        earlier, later = trial["earlier"], trial["later"]
        if _bounds(earlier)[1] != _bounds(later)[0]:
            raise ValueError("Backward comparison skips a period")
        extra = [w["window"] for w in trial["nomination"]["winners"]]
        if len(extra) != 2:
            raise ValueError("Expected both nominated windows")
        indices = row.evidence["modern"]["group"]["windows"] + extra
        pid = graph.define(role_members(indices))
        period = _assessment(
            earlier, trial["score"]["gain"], f"/changes/{j}", comparison=trial,
            added_in_nomination_order=[tokens[i] for i in extra],
            later_discovery=support("discovery", later, indices),
            earlier_replication=support("replication", earlier, indices))
        expansions[rank, pid].append(period)
    for (rank, pid), periods in expansions.items():
        row = base[rank]
        added = sorted(set(graph.patterns[pid]) - set(graph.patterns[row.pattern_id]),
                       key=lambda m: graph.members[m].chrom)
        chroms = " and ".join(str(graph.members[m].chrom) for m in added)
        evidence = dict(
            label=f"Group {rank} with chromosomes {chroms}", evidence_scope="candidate_expansion",
            history_state="unresolved", original_group=row.key, added=added,
            anchors=row.evidence["anchors"], targets=row.evidence["targets"],
            period_role="earlier_replication", **SEARCH)
        expanded = Timeline(CONTEXT, pid, tuple(sorted(periods, key=lambda p: p.end)),
                            BACKWARD, "/changes", evidence)
        graph.add_timeline(expanded)
        graph.add_containment(Containment(expanded.key, row.key, "upward_extension"))


def attach_candidates(graph: HistoryGraph, reports: Path) -> None:
    """Bind the new definitions to the exact cumulative prediction graph."""
    if graph.digest() != PREDICTION_GRAPH:
        raise ValueError("Expected the verified prediction graph before adding candidate histories")
    parent = graph.timelines["prediction:WestEurasia/hpat_685c92bd9ef3/west"]
    add_backward_search(graph, reports)
    add_predictor_subset(graph, parent, "West Eurasian group on chromosomes 8, 13 and 22")
    graph.validate()
