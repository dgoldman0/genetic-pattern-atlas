"""Descriptive follow-up to coincident sample dates in the five-region census.

Recount all pairs of family strings jointly required in a representative on
each original definition and on the common grids. Test the old chromosome 1
six-of-eight proposal for compatible phase assignments, retaining all pairs
even if only one fits the modern donors. Append the two previously replicated
outside markers to the new shared grids on chromosomes 7 and 16. Use no new
search, threshold, inferred allele, calendar test or Akbari validation data.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from itertools import product
import json
from pathlib import Path

import numpy as np

from pattern_atlas.adapters.phase3 import digest
from pattern_atlas.models import branch_configurations as bc
from pattern_atlas.models.diploid_patterns import bounds, orient, POSSIBLE, CERTAIN

HERE = Path(__file__).resolve().parent
PINS = {
    "nominations": "3bf13d7512bd51c9fa669beb960eed1f4d0d4ab0be636337b547df41792f2963",
    "evaluation": "7103c7721ce48d1fbf016e1ea4cf953d3d628f5f0b8ad781ff8ca52dbccf0983",
    "copies": "598f736c1da11e6156eb2dac258a44a3704f9450fd1b2e3c0468bb57e6037328",
}


def read(path, pin):
    if digest(path) != pin:
        raise ValueError(f"Digest changed for {path.name}")
    return json.loads(path.read_bytes())


def pairs(records, matrix, dates):
    both = defaultdict(list)
    reported = {r["string"]: r["forced"] for r in records["rows"]}
    for j, dose in enumerate(matrix.T):
        required = sorted(bc.required(dose[:, None]).intersection(reported))
        for s in required:
            reported[s] -= 1
        if len(required) == 2:
            both[tuple(required)].append(dates[j])
    if any(reported.values()):
        raise ValueError("Inconsistent forced string counts")
    return [dict(strings=list(key), n=len(values),
                 dates=[float(min(values)), float(max(values))] if np.isfinite(values).all() else [])
            for key, values in sorted(both.items())]


def phase_pairs(dose):
    """Enumerate unlabelled pairs, fixing the first heterozygous site on copy one."""
    if (dose < 0).any():
        return
    heterozygous = np.flatnonzero(dose == 1)
    first = (dose > 0).astype(int)
    for values in product((0, 1), repeat=max(0, len(heterozygous)-1)):
        first[heterozygous[1:]] = values
        yield bc.bits(first), bc.bits(dose-first)


def six_of_eight(r, counts, matrix, phased, dates, train):
    sites = [counts["grid"].index(p) for p in r["bp"]]
    target = [int(f == (j < r["core"]+6)) for j, f in enumerate(r["first"])]
    states = bounds(orient(matrix[sites], np.asarray(target, bool)[:, None]))
    present = (states == POSSIBLE) | (states == CERTAIN)
    donors = bc.sequence_counts(phased, train)[1:]
    options = []
    for j in np.flatnonzero(present):
        dose = matrix[:, j]
        if (dose < 0).any():
            options.append(dict(complete=False))
            continue
        tally = {k: [0, 0] for k in ("genotype", "train", "held")}
        for pair in phase_pairs(dose):
            compatible = any([int(s[i]) for i in sites] == target for s in pair)
            tally["genotype"][int(compatible)] += 1
            for label, counts_by_donor in zip(("train", "held"), donors, strict=True):
                if all(counts_by_donor.get(s, 0) for s in pair):
                    tally[label][int(compatible)] += 1
        options.append(dict(complete=True, date=float(dates[j]), alternatives=tally))
    return dict(forced=int((states == CERTAIN).sum()), possible=int((states == POSSIBLE).sum()),
                missing=int((states < 0).sum()), options=options)


def run(args):
    prior = read(args.archive/"nominations.json", PINS["nominations"])
    measurements = read(args.archive/"copies.json", PINS["copies"])
    dip = read(args.diploid_manifest, prior["inputs"]["diploid"])
    inv = read(args.diploid_dir/"inventory.json", dip["inventory"])
    survey = read(args.survey, prior["inputs"]["transfer"]["survey"])
    ext = HERE/"branch_history_extensions.tsv"
    if digest(ext) != "1abd0e4ec0a8756e7ad87c640c174031d02314f83c7d2a018674137384290946":
        raise ValueError("Changed early extensions")
    with ext.open() as f:
        added = {int(m["chrom"]): int(m["bp"]) for m in csv.DictReader(f, delimiter="\t")
                 if m["passes"] == "1" and m["outside_union"] == "1"}
    rep = np.array([bool(p["representative"]) for p in dip["people"]])
    people = [p for p in dip["people"] if p["representative"]]
    dates = np.array([p["date"] if p["date"] is not None else np.nan for p in people])
    outside = np.array([not p["connected"] for p in people])
    results = []
    for group, proposal in zip(measurements["regions"], prior["regions"], strict=True):
        c = group["chrom"]
        key = f"{c}.npz"
        if digest(args.diploid_dir/key) != inv["files"][key] or digest(args.phase_dir/key) != survey["modern"]["files"][key]:
            raise ValueError("Chromosome file mismatch")
        lookup = {m["col"]: m["bp"] for m in group["markers"] if m["col"] is not None}
        with np.load(args.diploid_dir/key) as z:
            dose = np.column_stack((z["direct"], z["read"]))[:, rep]
            ancient = {lookup[k]: row for k, row in zip(z["cols"], dose, strict=True) if k in lookup}
        with np.load(args.phase_dir/key) as z:
            train = z["train"]
            gt = np.stack((z["first"], z["opposite"]), axis=2)
            modern = {lookup[k]: row for k, row in zip(z["cols"], gt, strict=True) if k in lookup}
        grids = {k: g for k, g in group["grids"].items() if k != "native"}
        row = dict(chrom=c, pairs={})
        if c in added:
            cols = sorted(grids["extended"]["grid"]+[added[c]])
            case, = proposal["cases"]
            definition = bc.Definition(case["name"], tuple(cols.index(p) for p in case["bp"]),
                                       tuple(case["first"]), case["core"], case["a"])
            x = np.array([modern[p] for p in cols]) if all(p in modern for p in cols) else None
            y = np.array([ancient[p] for p in cols])
            panel = bc.census([definition], x, train, y, dates, outside)
            row["joint"] = dict(grid=cols, complete=panel["complete"], aligned=panel["aligned"],
                                rows=[r for r in panel["rows"] if r["forced"]])
            grids["joint"] = row["joint"]
        for name, grid in {**grids, **group["definitions"]}.items():
            cols = grid["grid"]
            matrix = np.array([ancient[p] for p in cols])
            row["pairs"][name] = pairs(grid, matrix, dates)
            if c == 1 and set(proposal["cases"][0]["bp"]).issubset(cols):
                panel = np.array([modern[p] for p in cols])
                row.setdefault("six", {})[name] = six_of_eight(
                    proposal["cases"][0], grid, matrix, panel, dates, train)
        results.append(row)
    with args.out.open("x") as f:
        json.dump(dict(copies=PINS["copies"], regions=results), f, sort_keys=True, separators=(",", ":"), allow_nan=False)
        f.write("\n")
    print(digest(args.out))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "phase-dir", "survey", "diploid-dir", "diploid-manifest", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    run(parser.parse_args())
