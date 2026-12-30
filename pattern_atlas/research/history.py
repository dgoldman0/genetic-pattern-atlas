"""Build the companion from pinned, already scored studies. No genotype fitting."""
from __future__ import annotations

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

from ..history import ACTIVE, Catalog, Containment, Event, HistoryGraph, Period, Scenario, Timeline
from .chronology import HORIZONS
from .pins import HIERARCHICAL_JSON_PIN, STORE_MANIFEST_PIN


REPORTS = {
    "hierarchical.json": HIERARCHICAL_JSON_PIN,
    "evolution.json": "f48dacb62dd0b590fa75457d12e8ea2466c52f02d48ca96eaa52bee23d267263",
    "autosomal_branches.json": "4e4be454b0498601d7db13366705c2688d16aea5367c3cb01d2b95ecc6b7d180",
}


def _period(i: int, state: str, measures: dict, active: tuple[str, ...] | None = None) -> Period:
    name, lower, upper = HORIZONS[i]
    return Period(None if i == 0 else int(lower), int(upper), state, active, {"horizon": name, **measures})


def _define(graph: HistoryGraph, row: dict) -> str:
    members = row["pattern_ids"]
    if [graph.catalog.members[m].chrom for m in members] != row["chroms"]:
        raise ValueError("Mismatched component chromosomes")
    return graph.define(members)


def _hierarchy(graph: HistoryGraph, report: dict) -> None:
    section = "module_h1_self_nesting_dags"
    for cell, block in report[section].items():
        context = f"hierarchy:{cell}"
        keys = {}
        for index, row in enumerate(block["nodes"]):
            pid = _define(graph, row)
            if pid != row["node_id"]:
                raise ValueError(f"Hierarchy identity mismatch at {pid}")
            periods = []
            for i in range(len(HORIZONS)):
                state = "strong" if i in row["strong_epochs"] else (
                    "weak" if i in row["active_epochs"] else "inactive"
                )
                periods.append(_period(i, state, {
                    "k_selected": row["epoch_k"][i], "dll_raw": row["epoch_dll_raw"][i],
                    "dll_adj": row["epoch_dll_adj"][i], "dll_pc10": row["epoch_dll_pc10"][i],
                }))
            evidence = {k: row[k] for k in (
                "mode", "kind", "existence_call", "existence_state", "p_present",
                "history_call", "history_confidence", "history_state", "subtype",
                "calibrated_posteriors", "principal_competitor", "unresolved_reason",
                "out_of_envelope_high_snr", "pc10_label", "fit_only_label",
            )}
            timeline = Timeline(context, pid, tuple(periods), "hierarchical.json",
                                f"/{section}/{cell}/nodes/{index}", evidence)
            graph.add_timeline(timeline)
            keys[pid] = timeline.key
        for link in block["edge_divergences"]:
            graph.add_containment(Containment(
                keys[link["parent_id"]], keys[link["child_id"]], link["relation"],
            ))


def _evolution(graph: HistoryGraph, report: dict) -> None:
    for track, section in (("A", "module_e2_track_a_pc10"), ("B", "module_e3_track_b_ancestry_inclusive")):
        for cell, block in report[section].items():
            context = f"evolution:{cell}_Track{track}"
            for index, row in enumerate(block["called_constellations"]):
                pid = _define(graph, row)
                ex = row["evidence"]["existence"]
                hist = row["evidence"]["history"]
                periods = []
                for i, (rec, members) in enumerate(zip(ex["per_epoch"], row["active_by_epoch"], strict=True)):
                    active = tuple(row["pattern_ids"][j] for j in members)
                    if rec["epoch"] != i or rec["active_loci"] != len(active):
                        raise ValueError(f"Active component count mismatch at {pid}")
                    measures = {k: rec[k] for k in ("dll_raw", "dll_adj", "k_selected", "eff_carriers")}
                    periods.append(_period(i, rec["state"], measures, active))
                evidence = {
                    "mode": ex["baseline_mode"], "p_present": ex["p_present"],
                    "existence_call": ex["call"], "existence_state": ex["epistemic_state"],
                    "history_call": hist["call"], "history_state": hist["epistemic_state"],
                    "history_confidence": hist["confidence"],
                    **{k: hist[k] for k in ("calibrated_posteriors", "plausible_histories", "subtype",
                                           "principal_competitor", "unresolved_reason",
                                           "out_of_envelope_high_snr", "missing_discriminators")},
                    **{k: row["sensitivity_and_decomposition"][k] for k in ("pc20p_label", "fit_only_label")},
                }
                graph.add_timeline(Timeline(context, pid, tuple(periods), "evolution.json",
                                            f"/{section}/{cell}/called_constellations/{index}", evidence))


def _branch_comparisons(graph: HistoryGraph, report: dict) -> None:
    """These source rows describe diagnostic subsets, without full group membership."""
    section = "stage4_scale3_widened_and_carpathian_direct"
    for cell, record in report[section]["scale3_blind_search"].items():
        for mode in ("excl_all_tested_chroms", "single_chrom_loco"):
            for duration, group in record[mode].items():
                for i, row in enumerate(group["top_candidates"]):
                    parts = {}
                    for role in ("core_patterns", "ext_a_patterns", "ext_b_patterns"):
                        parts[role] = []
                        for raw in row[role]:
                            chrom, m = raw.split(":", 1)
                            if f"chr{graph.catalog.members[m].chrom}" != chrom:
                                raise ValueError(f"Diagnostic chromosome mismatch: {raw}")
                            parts[role].append(m)
                    pid = graph.define(m for group_parts in parts.values() for m in group_parts)
                    a, b = row["start_bounds"]
                    c, d = row["end_bounds"]
                    if c - b != 500 or set(row["windows"]) != {"start", "iv_0", "end"}:
                        raise ValueError("Unsupported branch comparison grid")
                    periods = tuple(Period(lo, hi, "tested", measures=row["windows"][win])
                                    for lo, hi, win in ((a, b, "start"), (b, c, "iv_0"), (c, d, "end")))
                    evidence = {"membership": "diagnostics_only", **parts, **{k: row[k] for k in (
                        "community_id", "comparison_id", "ancestry_mode", "n_loci_total", "tested_chroms",
                        "n_rotations_aligned", "all_windows_positive", "boot_positive",
                        "p_fwer_emp999", "passes_persistent_differentiation",
                    )}}
                    graph.add_timeline(Timeline(
                        f"branches:{cell}:{mode}", pid, periods, "autosomal_branches.json",
                        f"/{section}/scale3_blind_search/{cell}/{mode}/{duration}/top_candidates/{i}",
                        evidence, row["community_id"],
                    ))


def proposed_events(row: Timeline) -> list[Event]:
    """Project strong whole-pattern hypotheses only where the endpoints are identifiable."""
    if any(row.evidence.get(k) != "STRONG_EVIDENCE" for k in ("existence_state", "history_state")):
        return []
    call = row.evidence["history_call"]
    active = [i for i, p in enumerate(row.periods) if p.state in ACTIVE]
    events = []
    for i, j in zip(active, active[1:]):
        if call == "H1" and j == i + 1:
            kind = "continuation"
        elif call in {"H4", "H5"} and j > i + 1:
            kind = "reassembly" if call == "H4" else "convergence"
        else:
            # A class or fitted component count cannot identify daughters or donors.
            continue
        events.append(Event(kind, (row.node(i),), (row.node(j),), row.source + "#" + row.record))
    return events


def build_history(catalog: Catalog, reports: Path) -> HistoryGraph:
    graph = HistoryGraph(catalog, REPORTS)
    for name, importer, pin in (
        ("hierarchical.json", _hierarchy, "store_manifest_sha256"),
        ("evolution.json", _evolution, "store_manifest"),
        ("autosomal_branches.json", _branch_comparisons, "catalog_manifest"),
    ):
        payload = (reports / name).read_bytes()
        if sha256(payload).hexdigest() != REPORTS[name]:
            raise ValueError(f"Study digest mismatch: {name}")
        report = json.loads(payload)
        if report["pins"][pin] != catalog.manifest_sha256:
            raise ValueError(f"Wrong catalog for {name}")
        importer(graph, report)
    by_context: dict[str, list[Event]] = defaultdict(list)
    for row in graph.timelines.values():
        by_context[row.context].extend(proposed_events(row))
    for context, events in by_context.items():
        if events:
            graph.add_scenario(Scenario(context, "strong_class_projection", tuple(events)))
    graph.validate()
    return graph


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--reports", type=Path, required=True)
    parser.add_argument("--biographies", type=Path, help="Include the verified empirical biography archive")
    parser.add_argument("--predictions", action="store_true",
                        help="With --biographies, include the two selected ancient cases")
    parser.add_argument("--candidates", action="store_true",
                        help="With --predictions, include the West Eurasian subset and modern searches")
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    if args.predictions and not args.biographies:
        parser.error("--predictions requires --biographies")
    if args.candidates and not args.predictions:
        parser.error("--candidates requires --predictions")
    catalog = Catalog.open(args.store, STORE_MANIFEST_PIN)
    graph = build_history(catalog, args.reports)
    if args.biographies:
        from .biographies import attach_biographies
        attach_biographies(graph, args.reports, args.biographies)
    if args.predictions:
        from .biographies import attach_predictions
        attach_predictions(graph, args.reports)
    if args.candidates:
        from .candidates import attach_candidates
        attach_candidates(graph, args.reports)
    manifest = graph.save(args.out_dir)
    HistoryGraph.load(args.out_dir, catalog, sources=args.reports)
    print(json.dumps(manifest, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
