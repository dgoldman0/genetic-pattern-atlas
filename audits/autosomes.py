"""Replay the input census and label audit for the archived 22-autosome benchmark.

No genotype arrays are used. The audit recomputes nominations from the
original partition and compares recorded scores without fitting a model.
"""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
from statistics import fmean

from pattern_atlas import AtlasStore
from pattern_atlas.adapters.discovery import MARKER_MAP, file_sha256, read_intervals, read_tsv
from pattern_atlas.builders.partition import build_partition
from pattern_atlas.builders.pipeline import discover_fit_cores


COLLECTION = "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
ROSTER = "5891eb01b8ab02977fdcabad42f08533cc66adf627b4add344416d077c655e72"
MANIFEST = "caed6da65274db685350b4c4fc249fb5df8c9a285abb53b2c208adc7d3434aa1"
SCORES = "786cd5522b9666af204e85eae24e3cf7c4b00dd493e8ac9ab6e27009b2e317cf"
PARTITION = "5498b72effe297550e932cefb206b6d287c1268ba0eca2fb22db927bd771dd47"


def inventory(source, index):
    regions = list(source.regional(index, map_id=MARKER_MAP))
    extra = list(source.measured(index, additional_only=True))
    status = defaultdict(Counter)
    for measurement in extra:
        status[measurement.map_id][measurement.status] += 1
    return {
        "eligible_people": len(index),
        "regional_intervals": sum(len(r["intervals"]) for r in regions),
        "support": Counter(i["support"] for r in regions for i in r["intervals"]),
        "additional_measurements": len(extra),
        "by_map_and_pair_status": status,
    }


def retained_segments(source, index):
    for m in source.measured(index, additional_only=True):
        if m.map_id == MARKER_MAP and m.status == "retained":
            a, b = sorted((m.link.a, m.link.b))
            span = m.span_on(MARKER_MAP)
            yield m.tier, a, b, [index[a], index[b], span.chrom,
                                 round(float(span.start_cm), 6), round(float(span.end_cm), 6)]


def catalog_inventory(source, index):
    """Count overlaps across eligible endpoints with no role split, fit or evaluation."""
    regions = [[index[r["a"]], index[r["b"]], iv["chrom"],
                round(float(iv["start_cm"]), 6), round(float(iv["end_cm"]), 6)]
               for r in source.regional(index, map_id=MARKER_MAP) for iv in r["intervals"]]
    extra = [interval for _, _, _, interval in retained_segments(source, index)]

    def count(intervals):
        cores = discover_fit_cores(intervals, set(index.values()), tuple(range(1, 23)))
        return {"raw_cores": len(cores), "people": len({u for c in cores for u in c["fit_rows"]})}

    return {"regional": count(regions), "with_retained_same_map": count(regions + extra)}


def fit_inventory(source, index, plan, raw):
    """Change only the proposed intervals, keeping the original fit roles fixed."""
    regions = list(source.regional(index, map_id=MARKER_MAP))
    existing = {(r["a"], r["b"]) for r in regions}
    pairs, tiers, additions = set(), Counter(), []
    fit = {r[0] for r in plan["roles"]["fit"]}
    for tier, a, b, interval in retained_segments(source, index):
        pairs.add((a, b))
        tiers[tier] += 1
        if index[a] in fit and index[b] in fit:
            additions.append(interval)
    changed = discover_fit_cores(plan["intervals"] + additions, fit, tuple(plan["chroms"]))

    def signatures(cores):
        return {(c["chrom"], c["start_cm"], c["end_cm"], tuple(c["fit_rows"])) for c in cores}

    before, after = signatures(raw), signatures(changed)
    people = {u for p in pairs for u in p}
    return {
        "retained_segments_by_pair_tier": tiers, "pairs": len(pairs),
        "pairs_outside_regional": len(pairs - existing), "people": len(people),
        "people_outside_regional": len(people - {u for p in existing for u in p}),
        "fit_segments": len(additions), "fit_pairs": len({(a, b) for a, b, *_ in additions}),
        "raw_before": len(before), "raw_after": len(after),
        "new_or_changed": len(after - before), "absent_or_changed": len(before - after),
    }


def covers_half(vertex, start, end):
    overlap = min(vertex.end_cm, float(end)) - max(vertex.start_cm, float(start))
    return overlap >= (vertex.end_cm - vertex.start_cm) / 2


def label_support(source, plan, store, scores, raw):
    # Reconstruct the original label rule before the 24-contributor fit cap.
    indices = {r[6]: r[0] for rows in plan["roles"].values() for r in rows}
    candidates, measured = defaultdict(list), defaultdict(list)
    for rec in source.regional(indices, map_id=MARKER_MAP):
        a, b = rec["a"], rec["b"]
        for iv in rec["intervals"]:
            for u, v in ((a, b), (b, a)):
                candidates[u, iv["chrom"]].append((
                    indices[v], iv["support"], round(float(iv["start_cm"]), 6),
                    round(float(iv["end_cm"]), 6),
                ))
    for m in source.measured(indices):
        if m.map_id == MARKER_MAP:
            a, b = m.link.a, m.link.b
            span = m.span_on(MARKER_MAP)
            for u, v in ((a, b), (b, a)):
                measured[u, span.chrom].append((indices[v], span, m.has_regional_screen))

    fitted = defaultdict(set)
    for inc in store.incidences:
        if inc.split_role == "fit":
            fitted[store.vertices[inc.vertex_id].metadata["core_index"]].add(indices[inc.genetic_id])
    labels, per_core, relations = Counter(), Counter(), Counter()
    targets = set()
    actual_hits = 0
    for inc in store.incidences:
        if inc.split_role != "evaluation":
            continue
        vertex = store.vertices[inc.vertex_id]
        k = vertex.metadata["core_index"]
        core = raw[k]
        start, end = vertex.start_cm, vertex.end_cm
        if (core["chrom"], core["start_cm"], core["end_cm"]) != (vertex.chrom, start, end):
            raise ValueError("Core coordinates changed")
        donors = set(core["fit_rows"])
        key = inc.genetic_id, vertex.chrom

        support = {kind for other, kind, a, b in candidates[key]
                   if other in donors and covers_half(vertex, a, b)}
        if not support:
            raise ValueError("Cannot reproduce a recorded positive label")
        hits = [(other, selected) for other, span, selected in measured[key]
                if other in donors and covers_half(vertex, span.start_cm, span.end_cm)]
        actual_hits += any(other in fitted[k] for other, _ in hits)
        origins = {"selected" if selected else "additional" for _, selected in hits}
        labels[",".join(sorted(support)), ",".join(sorted(origins)) or "none"] += 1
        targets.add(inc.person_id)
        per_core[k] += 1
        relations[inc.relation_class] += 1
    if per_core != {int(s["core_index"]): int(s["n_eval_pos"]) for s in scores}:
        raise ValueError("Positive label counts disagree with evaluation table")
    return {
        "people": len(targets), "relation_classes": relations, "positives": sum(per_core.values()),
        "measured_overlap_after_fit_cap": actual_hits,
        "cores_by_positive_count": Counter(per_core.values()),
        "support": [dict(candidates=s, measured_overlap=m, labels=n)
                    for (s, m), n in sorted(labels.items())],
    }


def prediction(rows):
    gains = [float(s["brier_mp_loo"]) - float(s["brier_mc_blend_loo"]) for s in rows]
    return {
        "cores": len(rows), "blend_beats_pair": sum(g > 0 for g in gains),
        "blend_ties_pair": gains.count(0),
        "blend_beats_mixture": sum(float(r["brier_mc_blend_loo"]) < float(r["brier_mc_loo"])
                                   for r in rows),
        "mean_per_core": {k: round(fmean(float(s[k]) for s in rows), 6)
                          for k in rows[0] if k.startswith("brier_")},
    }


def audit(release, roster_path, archive):
    for path, expected in ((roster_path, ROSTER), (archive / "store/manifest.json", MANIFEST),
                           (archive / "eval_cores.tsv", SCORES)):
        if file_sha256(path) != expected:
            raise ValueError(f"Unexpected digest for {path.name}")
    source = read_intervals(release, COLLECTION)
    roster = read_tsv(roster_path)
    store = AtlasStore.load(archive / "store")
    scores = read_tsv(archive / "eval_cores.tsv")
    plan, counts = build_partition(release, roster_path, range(1, 23), COLLECTION)
    if sha256(json.dumps(plan, sort_keys=True).encode()).hexdigest() != PARTITION:
        raise ValueError("Partition differs from the original builder")
    if (store.metadata["source_release"] != source.registry.release
            or store.metadata["source_collection"] != source.registry.collection):
        raise ValueError("Store and source releases disagree")

    strict, selection = source.screen(roster)
    census = {"none": inventory(source, strict)}
    catalog = {"none": catalog_inventory(source, strict)}
    reviews = ["none"]
    for option in ("pass", "lineage_unknown", "damage_unknown"):
        reviews.append(option)
        index, _ = source.screen(roster, reviews=reviews)
        census["+".join(reviews)] = inventory(source, index)
        if option == "pass":
            catalog["none+pass"] = catalog_inventory(source, index)
    raw = discover_fit_cores(plan["intervals"], {r[0] for r in plan["roles"]["fit"]}, tuple(plan["chroms"]))
    supported = {i.genetic_id for i in store.incidences if i.supported}
    roles = {r[6]: role for role, rows in plan["roles"].items() for r in rows}
    memberships = {n for u in supported for n in source.panel.people[u]["source_networks"]}
    gains = [float(s["brier_mp_loo"]) - float(s["brier_mc_blend_loo"]) for s in scores]
    by_chrom = [fmean(g for s, g in zip(scores, gains) if int(s["chrom"]) == chrom)
                for chrom in range(1, 23)]
    return {
        "registry_people": len(source.panel.people),
        "roster_identity": Counter(selection.reasons),
        "held_pass": sum(reason == "held" and source.panel.people[row["genetic_id"]]["review"]
                         in ("Pass", "MERGE_PASS") for row, reason in zip(roster, selection.reasons)),
        "measured_segments": len(source.panel.links),
        "measured_by_map": Counter(source.panel.link_maps.values()),
        "measured_pairs": len({tuple(sorted((m.a, m.b))) for m in source.panel.links}),
        "regional_intervals": sum(len(r["intervals"]) for r in source.regional_records),
        "selected_references": len(source.selected),
        "inventory": census,
        "benchmark_partition": counts,
        "people_with_supported_incidences": Counter(roles[u] for u in supported),
        "networks_with_supported_incidences": len(memberships),
        "retained_same_map": fit_inventory(source, strict, plan, raw),
        "descriptive_overlap_only": catalog,
        "labels": label_support(source, plan, store, scores, raw),
        "mean_auc": {k: round(fmean(float(s[k]) for s in scores), 6)
                     for k in scores[0] if k.startswith("auc_")},
        "sparse_flank_change": Counter(
            "tie" if abs(gain) <= 1e-6 else "win" if gain > 0 else "loss"
            for gain in (float(r["auc_sp_gated_flank_net"]) - float(r["auc_sp_mc_net"]) for r in scores)
        ),
        "allele_prediction": {
            "all": prediction(scores),
            "one_component": prediction([s for s in scores if int(s["n_copies"]) == 1]),
            "multiple_components": prediction([s for s in scores if int(s["n_copies"]) > 1]),
            "chromosomes_blend_beats_pair": sum(g > 0 for g in by_chrom),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--roster", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(audit(args.release_dir, args.roster, args.archive), indent=2, sort_keys=True))
