"""Run the prespecified linked-core survey and overlapping branch reconstructions."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import partial
import gzip
import json
from pathlib import Path
import time

import numpy as np

from pattern_atlas.adapters.phase3 import digest, MANIFEST
from pattern_atlas.builders.inputs import CHROMS, GRID
from pattern_atlas.models import linked_cores as core
from pattern_atlas.models.local_trees import branch_controls
from pattern_atlas.research.core_inputs import observations, read_chrom, validate
from pattern_atlas.research.core_survey import branches, candidates, evaluate, sufficient

HERE = Path(__file__).parent
DESIGN = "0051c6904d1c384178d18f3330e0fdf7e354bf6b737767ea021f3abcc125cda7"
SOURCES = {
    "all_rare_haplotypes": "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58",
    "patterns": "cecd59f8eca583da08e5489d5fa540b54acd7a8c761d29e44b46177cbf9d5558",
    "states": "7ed4ab0fc08a57bbc86bcb6c80d0ae3780d43abfae74491e1be2ac7dd346a1ce",
    "donors": "c9e0688703220df929138242e9a364402f7ab141cf8e754b28a1ca8f9b4a9fd3",
    "events": "4649db21217a0713e2a22d15372d9d1da68da84aadd650a7b84f499c9874516f",
    "placements": "b181d3631a861c960fbf37acac384493ef76aa2b8c72c0b0c24e2cee38e9442c",
    "chromosomes": "1ebf00033efaed39a218495c8b5135614f50d79ca29d426d3287c6c4929dddfe",
}
# Study 73 GRCh37 gaps, expressed in kilobases, in chromosome order.
GAPS = [(121300,144650),(92150,95450),(90400,93550),(49050,52750),(46250,49600),
        (58750,62000),(57800,61900),(43750,46950),(39100,71050),(39100,42500),
        (51500,54900),(34800,37900),(0,19250),(0,20250),(0,22800),(35200,46550),
        (22150,25400),(15200,18600),(24450,27850),(26300,29550),(0,14650),(0,16900)]
ARMS = ("real", "shuffle")


def structural(row):
    c = row["chrom"]
    lo, hi = GAPS[c-1]
    start, end = row["bp"][0], row["bp"][-1]
    if start <= hi*1000+3000000 and end >= lo*1000-3000000:
        return "centromere"
    if c == 17 and start <= 45000000 and end >= 43500000:
        return "inversion"
    if end-start >= 50000 and (row["cm"][-1]-row["cm"][0])*1e6 < .20*(end-start):
        return "low_recombination"
    return ""


def source(folder, name):
    path = folder/(name+".tsv")
    if digest(path) != SOURCES[name]:
        raise ValueError(f"Source changed: {name}")
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, value):
    data = (json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":"))+"\n").encode()
    with path.open("xb") as f:
        with gzip.GzipFile(filename="", mode="wb", fileobj=f, compresslevel=5, mtime=0) as out:
            out.write(data)


def read(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def prepared(args, c):
    data, raw = read_chrom(args.inputs, c)
    name = f"{c}.npz"
    phase = json.loads((args.phase/"phase.json").read_text())
    if digest(args.phase/name) != phase["files"][name]:
        raise ValueError("Phased input changed")
    with np.load(args.phase/name) as f:
        arrays = {k: f[k] for k in f.files}
    mapping = {int(v): j for j, v in enumerate(arrays["cols"])}
    indices = np.array([mapping.get(int(j), -1) for j in data["cols"]])
    if len(mapping) != len(arrays["cols"]) or arrays["first"].shape != (len(mapping), 1399):
        raise ValueError("Phased grid")
    return data, raw, arrays, indices


def block_records(args, c):
    filename = f"{c}.json"
    if digest(args.blocks/filename) != json.loads((args.blocks/"blocks.json").read_text())["files"][filename]:
        raise ValueError("Template nominations changed")
    return json.loads((args.blocks/filename).read_text())


def search(c, args):
    data, raw, phase, ix = prepared(args, c)
    alt = [r for r in source(args.prior, "patterns") if int(r["chrom"]) == c]
    nominations = block_records(args, c)
    for arm in ARMS:
        calls = observations(data, raw, c, arm == "shuffle")
        dense = nominations[arm]
        specs, pairs, counts = candidates(data, calls[:, :data["n"]], ix >= 0, alt, dense)
        rows = []
        for key, spec in specs.items():
            r = evaluate(c, spec, data, calls, phase, list(key), ix)
            r["flag"] = structural(r)
            rows.append(r)
        by_cols = {tuple(r["cols"]): r["id"] for r in rows}
        for d in dense:
            d["id"] = by_cols[tuple(d["cols"])]
            d["p"] = max(z["p"] for z in d["stats"]) if all(map(sufficient, d["stats"])) else 1.
        write(args.out/f"{arm}-{c}.json.gz", dict(rows=rows, pairs=pairs, counts=counts, dense=dense,
                                                   windows=nominations["counts"]))
    print("Candidate tests complete", c, flush=True)


def correct(scores):
    return dict(zip(scores, core.holm(list(scores.values())), strict=True))


def decisions(args, arm):
    anc, full, phase, dense = {}, {}, {}, {}
    for c in CHROMS:
        doc = read(args.out/f"{arm}-{c}.json.gz")
        for row in doc["rows"]:
            key = row["id"]
            if key in anc:
                raise ValueError("Duplicate core")
            anc[key] = row["p"]
            full[key] = row["full_p"]
            phase[key] = row["modern"]["p"] if row["modern"] else 1.
        for row in doc["dense"]:
            code = row["block"]+"|"+row["id"]
            if code in dense:
                raise ValueError("Duplicate dense nomination")
            dense[code] = row["p"]
    anc, full, phase, dense = map(correct, (anc, full, phase, dense))
    refuse, refuse_dense = False, False
    for c in CHROMS:
        doc = read(args.out/f"{arm}-{c}.json.gz")
        dense_pass = set()
        for row in doc["dense"]:
            row["adjusted"] = dense[row["block"]+"|"+row["id"]]
            if row["adjusted"] <= .005:
                dense_pass.add(row["id"])
        for r in doc["rows"]:
            key = r["id"]
            primary = r["tests"][str(r["hidden"])]
            target = anc[key] <= .015 and sufficient(primary)
            phased = bool(phase[key] <= .015 and r["modern"] and r["modern"]["copies"] >= 4)
            r.update(adjusted=[anc[key], full[key], phase[key]], target=target,
                     ancient=full[key] <= .01, phase=phased, joint=target and phased,
                     block=key in dense_pass)
            if r["novel"] and not r["flag"]:
                refuse |= r["ancient"] or r["joint"]
                refuse_dense |= r["block"]
        write(args.out/f"cores-{arm}-{c}.json.gz", doc)
    return dict(refuse=refuse, refuse_dense=refuse_dense)


def reconstruct(c, args):
    data, raw, phase, indices = prepared(args, c)
    lookup = {int(j): i for i, j in enumerate(data["cols"])}
    for arm in ARMS:
        doc = read(args.out/f"cores-{arm}-{c}.json.gz")
        calls = observations(data, raw, c, arm == "shuffle")
        trees = []
        for row in doc["rows"]:
            if row["flag"] or (not row["phase"] and row["discovery"]["n"] < 4):
                continue
            # Preserve the ba968e3 output byte for byte. The diploid follow-up
            # recounts modern tags in assay order and reports the difference.
            trees.append(branches(row, data, calls, phase, indices, lookup, row["phase"],
                                  replay_minor_tags=True))
        write(args.out/f"trees-{arm}-{c}.json.gz", trees)
    print("Local reconstructions complete", c, flush=True)


def preflight(args):
    inputs = validate(args.inputs)
    phase = json.loads((args.phase/"phase.json").read_text())
    blocks = json.loads((args.blocks/"blocks.json").read_text())
    if (digest(HERE/"MINI_Y_SURVEY_DESIGN.md") != DESIGN or blocks["design"] != DESIGN
            or blocks["inputs"] != digest(args.inputs/"inputs.json") or phase["grid"] != GRID
            or phase["people"] != 1399 or phase["input"] != MANIFEST):
        raise ValueError("Unbound inputs")
    for name in SOURCES:
        source(args.prior, name)
    prior = source(args.prior, "all_rare_haplotypes")
    old = {}
    for c in CHROMS:
        old.update({row["name"]: tuple(row["cols"])
                    for row in json.loads((args.inputs/f"{c}.json").read_text())["clusters"]})
    if len(old) != 3131 or set(old) != {r["cluster_id"] for r in prior} or len(prior) != 3204:
        raise ValueError("Original census")
    if any(len(old[r["cluster_id"]]) != int(r["n_markers"]) for r in prior):
        raise ValueError("State grid")
    return dict(design=DESIGN, sources=SOURCES, modern=phase, inputs=inputs,
                block_digest=digest(args.blocks/"blocks.json"), phase_digest=digest(args.phase/"phase.json"))


def run(args):
    if not 1 <= args.workers <= 16:
        raise ValueError("Worker count")
    branch_controls()
    info = preflight(args)
    args.out.mkdir()
    start = time.monotonic()
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(partial(search, args=args), CHROMS))
        info["control"] = decisions(args, "shuffle")
        decisions(args, "real")
        list(pool.map(partial(reconstruct, args=args), CHROMS))
    info["files"] = {p.name: digest(p) for p in sorted(args.out.glob("*.json.gz"))
                     if p.name.startswith(("cores-", "trees-"))}
    (args.out/"manifest.json").write_text(json.dumps(info, indent=2, sort_keys=True)+"\n")
    print(f"{time.monotonic()-start:.1f}s", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "phase", "blocks", "out", "prior"):
        p.add_argument("--"+arg, type=Path, required=True)
    p.add_argument("--workers", type=int, required=True)
    run(p.parse_args())
