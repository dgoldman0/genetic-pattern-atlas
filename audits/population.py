"""Recount projected evidence and compare the new graph with the pinned original catalog."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import replace
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from pattern_atlas import AtlasStore, canonical_json
from pattern_atlas.builders.bindings import profile_key, sequence_key
from pattern_atlas.builders.inputs import (
    AKBARI_COLLECTION, AKBARI_GRAPH, GRID, PINS, REFIT_COLLECTION, REFIT_GRAPH, population_pins,
)
from pattern_atlas.builders.populate import summarize
from pattern_atlas.adapters.discovery import file_sha256


def require(test, reason):
    if not test:
        raise ValueError(reason)


def audit_evaluation(root):
    rows = [json.loads(row) for row in (root/"evaluation.jsonl").read_text().splitlines()]
    report = json.loads((root/"population.json").read_text())
    seal = json.loads((root/"seal.json").read_text())
    require(report["pins"]["parent"] == PINS["benchmark"]["parent"], "Wrong benchmark parent")
    require(summarize(report["chromosomes"]) == report["totals"], "Benchmark counts")
    results = defaultdict(Counter)
    for entry in report["chromosomes"]:
        chrom = entry["chrom"]
        for kind in ("observed", "shuffle"):
            subset = [r for r in rows if r["control"] == kind and r["chrom"] == chrom]
            payload = canonical_json([r["nomination"] for r in subset]) + "\n"
            require(sha256(payload.encode()).hexdigest() == seal[str(chrom)][kind+"_sha256"],
                    "Benchmark nominations changed after selection")
            for r in subset:
                values = r["evaluation"]
                label = ("unassessable" if values["callable"] < 64 or values["variance"] <= 0 else
                         "positive" if values["joint"] > values["expected"] else "nonpositive")
                require(label == r["outcome"], "Wrong held-out direction")
                results[kind + "_" + r["nomination"]["search"]][label] += 1
    require(sum(sum(v.values()) for v in results.values()) == len(rows), "Unaccounted evaluation rows")
    return {"families": report["evaluation_families"], "binding": report["binding"], "outcomes": dict(results),
            "selection": report["totals"]}


def recount(store):
    # Reconstruct the joint callable denominators solely from the archived scores.
    projections = store.projections
    n = len(projections.people)
    catalog = np.array([projections.roles[p] == "catalog" for p, _ in projections.people])
    events = {}
    counts = Counter()
    with ZipFile(projections.path) as z:
        for i, group in enumerate(projections.groups):
            table = np.frombuffer(z.read(str(i)), "<u2").reshape(-1, n)
            rare = store.vertices[group[0]].builder == "rare_pair"
            valid = table[0] >= (2 if rare else 6)
            require(np.array_equal((table[1:] < 65535).all(axis=0), valid), "Bad coverage")
            counts["supported"] += int(valid.sum())*len(group)
            counts["unassessed"] += int((~valid).sum())*len(group)
            if not rare:
                counts["usable_template_windows"] += int(valid.sum())
            for key, col in zip(group, table[1:], strict=True):
                events[key] = (valid[catalog], ((col > 32767) & valid)[catalog])
    require(counts["supported"] + counts["unassessed"] == projections.rows, "Wrong exposure")
    selected = Counter()
    triples = Counter()
    provenance = defaultdict(Counter)
    direct = {tuple((e.src_vertex_id, e.dst_vertex_id)) for e in store.edges.values()
              if e.relation == "local_cooccurrence"}
    overlaps = {(e.src_vertex_id, e.dst_vertex_id) for e in store.edges.values()
                if e.builder == "rare_pair" and e.relation == "overlaps"}
    by_marker = defaultdict(list)
    expected_edges = set()
    for k, v in store.vertices.items():
        if v.builder not in ("rare_pair", "local_combination"):
            continue
        support = v.metadata["support"]
        selected[support["search"]] += 1
        if "replication_provenance" in support:
            provenance[support["search"]][support["replication_provenance"]["basis"]] += 1
        keys = v.metadata.get("parts", [k])
        if v.builder == "rare_pair":
            for bid in v.evidence_block_ids:
                by_marker[bid].append(k)
        elif len(keys) == 2:
            expected_edges.add(tuple(keys))
        elif len(keys) == 3:
            triples[sum(pair in direct for pair in combinations(keys, 2))] += 1
        callable_rows = np.logical_and.reduce([events[key][0] for key in keys])
        for mid in keys[1:-1]:
            callable_rows &= events[mid][1]
        joint = np.logical_and.reduce([events[key][1] for key in keys])
        require(int(joint.sum()) == support["joint"] == v.n_fit_carriers and
                int(callable_rows.sum()) == support["callable"], f"Joint support mismatch {k}")
        halves = support["halves"]
        require(len(halves) == 2 and sum(x["joint"] for x in halves) == support["joint"]
                and sum(x["callable"] for x in halves) == support["callable"]
                and min(x["callable"] for x in halves) >= 64 and min(x["joint"] for x in halves) >= 4
                and min(x["z"] for x in halves) >= 1.5 and support["z"] >= 4.5
                and support["joint"] - support["expected"] >= 8, f"Screen mismatch {k}")
    require(expected_edges == direct, "Direct links and compounds disagree")
    require(overlaps == {pair for group in by_marker.values() for pair in combinations(sorted(group), 2)},
            "Unindexed shared marker")
    out = {"cells": dict(counts), "selected": dict(selected), "rare_columns": len(by_marker),
           "rare_pairs_sharing_markers": len({k for pair in overlaps for k in pair}),
           "triples_by_selected_subpairs": dict(triples)}
    if provenance:
        out["observed_provenance"] = {k: dict(sorted(v.items())) for k, v in sorted(provenance.items())}
    return out


def audit(parent, root, benchmark):
    report = json.loads((root/"population.json").read_text())
    collection = report["pins"]["collection"]
    expected = population_pins("catalog", collection)
    fresh = collection in (REFIT_COLLECTION, AKBARI_COLLECTION)
    require(fresh == (benchmark is None), "Benchmark belongs only to the original catalog")
    require(report["pins"] == dict(expected, collection=collection, markers=GRID), "Wrong population inputs")
    require(file_sha256(parent/"manifest.json") == expected["parent"], "Wrong parent digest")
    base = AtlasStore.load(parent, load_profiles=True, repair_profile_manifest=None if fresh else expected["parent"])
    store = AtlasStore.load(root/"store", load_profiles=True)
    manifest = json.loads((root/"store"/"manifest.json").read_text())
    meta = store.metadata["local_population"]
    require(all(meta[k] == v for k, v in report["pins"].items()), "Wrong parent or panel")
    require(base.metadata["source_collection"] == store.metadata["source_collection"] == collection, "Wrong collection")
    require(base.metadata["source_release"] == store.metadata["source_release"], "Different graphs")
    if fresh:
        expected_graph = AKBARI_GRAPH if collection == AKBARI_COLLECTION else REFIT_GRAPH
        require(store.metadata["source_release"] == expected_graph, "Wrong graph")
    require(file_sha256(root/"seal.json") == meta["nomination_digest"], "Changed selection seal")
    require(store.census() == report["store_census"] == manifest["census"], "Counts")
    require(report["totals"] == summarize(report["chromosomes"]), "Screen accounting")
    for name in ("person_registry.jsonl.gz", "person_pattern_incidences.jsonl.gz"):
        require(file_sha256(root/"store"/name) == file_sha256(parent/name), "Changed " + name)
    # Some readers used the first serialized competitor as the grid for the whole window.
    first = {}
    wrong_templates = 0
    for vid, original in base.vertices.items():
        bound = store.vertices[vid]
        payload = store.profiles[bound.profile_digest]
        store.check_profile_columns(bound, payload["cols"])
        if fresh:
            require(bound == original and profile_key(payload) == original.profile_digest, "Changed fitted profile")
        elif original.builder == "short_ld":
            right_grid = np.array_equal(base.profiles[original.profile_digest]["cols"], payload["cols"])
            wrong_templates += int(not right_grid)
            first.setdefault((original.chrom, original.start_cm, original.end_cm), right_grid)
            require(replace(bound, profile_digest=original.profile_digest) == original, "Changed short vertex")
            require(profile_key(payload) == bound.profile_digest, "Unbound profile")
            require(sequence_key(payload["seq"]) == original.profile_digest, "Wrong template sequence")
        else:
            require(bound == original, "Changed long vertex")
            old = base.profiles[original.profile_digest]
            require(old.keys() == payload.keys() and all(np.array_equal(old[k], payload[k], equal_nan=True)
                                                          for k in old), "Changed long profile")
    for old, new in ((base.blocks, store.blocks), (base.edges, store.edges)):
        require(all(new.get(k) == v for k, v in old.items()), "Changed parent record")
    coverage = sum((Counter(r["coverage"]) for r in report["chromosomes"]), Counter())
    counts = recount(store)
    require(wrong_templates == report["binding"]["wrong_grid"], "Profile correction count mismatch")
    counts["wrong_first_template_grid_windows"] = sum(not ok for ok in first.values())
    require(counts["selected"] == {k: v["selected"] for k, v in report["totals"]["observed"].items()
                                  if v.get("selected")}, "Incomplete graph")
    if "observed_provenance" in report["totals"]:
        require(counts.get("observed_provenance") == report["totals"]["observed_provenance"],
                "Provenance accounting mismatch")
    require(coverage["supported_windows"] == counts["cells"]["usable_template_windows"]
            and coverage["supported_windows"] + coverage["unassessed_windows"] ==
            coverage["short_windows"] * len(store.person_roles), "Window accounting")
    pins = {str(f.relative_to(root)): file_sha256(f)
            for f in (root/"store"/"manifest.json", root/"population.json", root/"seal.json")}
    if fresh:
        return dict(pins=pins, coverage=dict(coverage), binding=report["binding"], census=store.census(),
                    recount=counts, selection=report["totals"])
    pins.update({"benchmark/"+name: file_sha256(benchmark/name)
                 for name in ("population.json", "seal.json", "evaluation.jsonl")})
    return dict(pins=pins, coverage=dict(coverage), binding=report["binding"], census=store.census(), recount=counts,
                selection=report["totals"], benchmark=audit_evaluation(benchmark))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path, help="Required for the original catalog only")
    for opt in ("parent", "catalog"):
        parser.add_argument("--"+opt, type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(audit(args.parent, args.catalog, args.benchmark), indent=2, sort_keys=True))
