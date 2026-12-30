"""Test modern patterns on separate historical families and marker blocks."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.adapters import phase3
from pattern_atlas.builders.inputs import GRID
from pattern_atlas.models.constellations import (
    compare_extension, control_range, direct_score, exchange, nominate,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.research.chronology import HORIZONS, horizon_index
from pattern_atlas.research.measurements import discovery_and_replication, measure_states

MODERN = "e365314593a7c16ebb6ec2c1a710c2c8f854a8fe919356d47b9d559ca304c065"
OBSERVATIONS = "4182debe40299f60bfd9fefb5e2873b8996613272ca6847e7bc8e4c9920d02e6"
PRIOR = {
    "seeds.tsv": (415845, "70639b6398cfbfd3095c5de94bfff0d3c4bc475b6a8c621607bf3d97b16e4f00"),
    "hits.tsv": (2649839, "4fb7842984b888067aeb7e668ae449a7924b6fb2ff0d3ad701c7ea59ab36e29c"),
}
WEST = "hpat_685c92bd9ef3"
MINIMUM = 80
TRIALS = 99


def definitions(path):
    if phase3.digest(path) != MODERN:
        raise ValueError("Expected the frozen modern definitions")
    modern = json.loads(path.read_text())
    if modern["placement"] != "adjacent" or modern["pins"] != dict(
        manifest=phase3.MANIFEST, grid=GRID,
        design=phase3.digest(Path(__file__).with_name("MODERN_BACKWARD_DESIGN.md")),
        placement=phase3.digest(Path(__file__).with_name("MODERN_PLACEMENT.md")),
    ):
        raise ValueError("Modern input or study mismatch")
    return modern


def screen(members, modern_names):
    all_ids = {s for person in members for s in (person.master_id, person.genetic_id)}
    if any(s in modern_names or s.split(".")[0] in modern_names for s in all_ids):
        raise ValueError("Modern and historical identifiers overlap")


def samples(data, windows):
    rows = discovery_and_replication(data)
    cohort = data.cohort
    batches, supports = {}, []
    for role, name, block in [("catalog", "discovery", slice(0, 4)), ("fit", "replication", slice(4, 8))]:
        group = rows[[cohort.members[i].role == role for i in rows]]
        people = [cohort.members[i] for i in group]
        periods = np.array([horizon_index(p.mean_ce) for p in people])
        labels = np.array([(p.country(prefer_registry=True), p.assay) for p in people])
        values = measure_states(data, group, windows, block, 2)
        for h, (period, _, _) in enumerate(HORIZONS):
            ix = periods == h
            _, strata, counts = np.unique(labels[ix], axis=0, return_inverse=True, return_counts=True)
            strata = strata.reshape(-1)
            batches[name, h] = values[ix], strata
            supports.append(dict(role=name, period=period, n=len(strata), cells=len(counts),
                                 exchangeable=int((counts[strata] > 1).sum()),
                                 observed=np.isfinite(values[ix]).sum(axis=0).tolist()))
    if sum(cell["n"] for cell in supports) != len(rows):
        raise ValueError("Unexpected catalog roles")
    return batches, supports


def step(later, earlier, chroms, group):
    selected = nominate(later, chroms, group, MINIMUM)
    extra = [w["window"] for w in selected["winners"]]
    score = compare_extension(earlier, group, extra, MINIMUM) if len(extra) == 2 else None
    return dict(nomination=selected, score=score)


def matched_step(later, labels, earlier, chroms, group, rng):
    exchanged = later.copy()
    exchanged[:, group] = exchange(later[:, group], np.zeros(len(group), int), labels, rng)
    return step(exchanged, earlier, chroms, group)


def gain(result):
    return result["score"]["gain"] if result["score"] else None


def control_summary(observed, replicates):
    sizes = [r["score"]["n"] for r in replicates if r["score"]]
    outcome = control_range(gain(observed), [gain(r) for r in replicates])
    outcome["nominated"] = len(sizes)
    outcome["families"] = [min(sizes), max(sizes)] if sizes else None
    return outcome


def qualifies(modern, later, change):
    score = change["score"]
    return bool(modern is not None and modern > 0 and later["controls"]["exceeds"]
                and score and score["extended"] is not None and score["extended"] > 0
                and change["matched"]["exceeds"] and change["shuffled"]["exceeds"])


def evaluate(batches, windows, groups, trials=TRIALS):
    chroms = np.asarray([w["chrom"] for w in windows])
    ordered = [g["windows"] for g in groups]
    direct, changes = [], []
    previous_controls = []
    for h, (period, _, _) in enumerate(HORIZONS):
        replication, labels = batches["replication", h]
        if h:
            later, discovery_labels = batches["discovery", h]
            previous = batches["replication", h-1][0]
        scores = [direct_score(replication, group, MINIMUM) for group in ordered]
        observed = [step(later, previous, chroms, group) for group in ordered] if h else []
        nulls = [[] for _ in ordered]
        shuffled = [[] for _ in ordered]
        matched = [[] for _ in ordered]
        current_controls = []
        for i in range(trials):
            # Each cohort has one shared exchange per trial, including its masks.
            rng = np.random.default_rng(deterministic_seed(f"backward|replication|{h}|{i}"))
            held = exchange(replication, chroms, labels, rng)
            if h:
                rng = np.random.default_rng(deterministic_seed(f"backward|discovery|{h}|{i}"))
                fit = exchange(later, chroms, discovery_labels, rng)
                prev = previous_controls[i]
            for k, group in enumerate(ordered):
                nulls[k].append(direct_score(held, group, MINIMUM)[1])
                if h:
                    shuffled[k].append(step(fit, prev, chroms, group))
                    rng = np.random.default_rng(deterministic_seed(f"backward|matched|{h}|{i}|{k}"))
                    matched[k].append(matched_step(later, discovery_labels, previous, chroms, group, rng))
            current_controls.append(held)
        previous_controls = current_controls
        for k, (n, r) in enumerate(scores):
            cell = dict(rank=k+1, period=period, n=n, r=r, controls=control_range(r, nulls[k]))
            direct.append(cell)
            if h:
                change = dict(rank=k+1, later=period, earlier=HORIZONS[h-1][0], **observed[k],
                              matched=control_summary(observed[k], matched[k]),
                              shuffled=control_summary(observed[k], shuffled[k]))
                change["informative"] = qualifies(groups[k]["validation"], cell, change)
                changes.append(change)
    return direct, changes


def overlaps(a, b):
    """Compare inclusive spans on GRCh37."""
    return a[0] == b[0] and max(a[1], b[1]) <= min(a[2], b[2])


def regional(prior, observations, members, windows, groups):
    """Intersect physical spans only, after the historical prediction is complete."""
    if phase3.digest(observations) != OBSERVATIONS:
        raise ValueError("Unexpected biography evidence")
    for name, (size, checksum) in PRIOR.items():
        path = prior / name
        if path.stat().st_size != size or phase3.digest(path) != checksum:
            raise ValueError("Unexpected regional input " + name)
    record = json.loads(observations.read_text())
    life, = [row for row in record["lives"] if row["id"] == WEST]
    west = {key: tuple(record["members"][key][k] for k in ("chrom", "start", "end"))
            for key in life["members"]}
    if len(west) != 16:
        raise ValueError("Expected sixteen West Eurasian constituents")
    with (prior / "seeds.tsv").open() as stream:
        seed = {row["seed"]: tuple(int(row[k]) for k in ("chrom", "start_bp", "end_bp"))
                for row in csv.DictReader(stream, delimiter="\t")}
    roster = {p.genetic_id: p for p in members}
    region = {ident: p.country(prefer_registry=True) for ident, p in roster.items()
              if 0 <= p.mean_ce < 1000 and p.country(prefer_registry=True) in ("Hungary", "Austria")}
    seen, hits = set(), []
    with (prior / "hits.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            ident = row["id"]
            seen.add(ident)
            if ident in region:
                hits.append((ident, row["seed"]))
    spans = [(w["chrom"], w["positions"][0], w["positions"][-1]) for w in windows]

    def summarize(indices):
        pairs = [(j, who, key) for j in indices for who, key in hits if overlaps(spans[j], seed[key])]
        counts = Counter(who for _, who, _ in pairs)
        recipients = {who: set() for who in counts}
        for j, who, _ in pairs:
            recipients[who].add(spans[j][0])
        return dict(windows=sorted({j for j, _, _ in pairs}),
                    chromosomes=sorted({spans[j][0] for j, _, _ in pairs}),
                    seeds=len({key for _, _, key in pairs}), people=len(counts),
                    countries=dict(Counter(region[who] for who in counts)),
                    distinct_chromosomes_per_person=dict(Counter(str(len(v)) for v in recipients.values())),
                    west_intersections=[dict(window=j, member=k) for j in indices for k in west
                                        if overlaps(spans[j], west[k])])

    selected = [j for g in groups for j in g["windows"]]
    return dict(west=WEST, prior_seeds=len(seed), recipients=len(seen), aligned=len(seen.intersection(roster)),
                atlas_by_country=dict(Counter(region.values())), regional_hits=len(hits),
                recipients_by_country=dict(Counter(region[who] for who in seen.intersection(region))),
                all_windows=summarize(range(len(windows))), selected=summarize(selected),
                groups=[summarize(g["windows"]) for g in groups])


def run(args):
    start = time.monotonic()
    modern = definitions(args.modern)
    populations, _ = phase3.donors(args.public, args.manifest, genomes=False)
    from pattern_atlas.research.inputs import catalog_pins, load_catalog

    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    screen(data.cohort.members, populations)
    windows, groups = modern["windows"], modern["groups"]
    batches, supports = samples(data, windows)
    direct, changes = evaluate(batches, windows, groups)
    region = regional(args.prior, args.observations, data.cohort.members, windows, groups)
    output = dict(pins=dict(modern=MODERN, observations=OBSERVATIONS, prior=PRIOR, **catalog_pins()),
                  versions=data.versions, supports=supports, direct=direct, changes=changes,
                  regional=region, identities=dict(catalog=len(data.cohort.members),
                                                  modern=len(populations), overlap=0))
    with args.output.open("x") as stream:
        stream.write(canonical_json(output)+"\n")
    print(len(direct), "direct tests,", len(changes), "transitions in",
          round(time.monotonic()-start, 1), "seconds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("modern", "public", "manifest", "store", "panel-dir", "release-dir",
                "prior", "observations", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    run(parser.parse_args())
