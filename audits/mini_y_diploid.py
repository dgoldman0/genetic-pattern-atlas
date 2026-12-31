"""Bound direct carriage and resolve oriented tags without fitting the held-out people."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import json
import multiprocessing
from pathlib import Path
import platform

import numpy as np

from pattern_atlas.adapters.phase3 import digest
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models import diploid_patterns as d
from pattern_atlas.models.linked_cores import strict_calls
from pattern_atlas.models.local_trees import branch_test
from pattern_atlas.research.core_inputs import definition_id, observations, read_chrom
from pattern_atlas.research.diploid_inputs import (
    DESIGN, FAMILY, HERE, INVENTORY, REPORT, check, survey, table, verify,
)

SCREEN = "a45ab5a50938d382393a527cc91b75e4692ebd8e33423648e6a0d8683004d8c7"
STATE = {}
STRINGS = ((0, 0), (0, 1), (1, 0), (1, 1))


def bits(x):
    return int.from_bytes(np.packbits(x, bitorder="little").tobytes(), "little")


def response(v):
    # Position i in the input roster corresponds to bit i in each integer.
    return [bits(v >= 0), bits(v >= 1), bits(v == 2)]


def copy_masks(gt, target):
    v = d.copies(gt, target)
    return [bits(v >= 0), bits(v == 1)]


def new_test(x, y, keep, strata):
    test = branch_test(x[keep], y[keep], strata[keep])
    n = int(keep.sum())
    test["optimistic"] = branch_test(x[keep], y[keep], np.zeros(n, int))["floor"]
    return test


def modern_control(phase, sites, target):
    gt = phase[sites]
    true = (d.copies(gt, target) == 1).any(axis=1)
    status = d.bounds(d.orient(gt.sum(axis=2), np.array(target, bool)[:, None]))
    check(not ((true & (status < 1)) | (~true & (status == 2))).any(), "Bound violation")
    return [len(true), int(true.sum()), int((status == 2).sum()), int((status == 1).sum())]


def branch(ix, tags, direct, inferred, transmitted, old, representative, external, strata):
    a, b, same = tags
    dose = direct[ix]
    first = direct[a]
    right = d.orient(direct[b], bool(same))
    core = d.bounds(dose)
    states = d.joint_bounds(dose, first, right)
    # A fully determined branch requires a definite copy and two single-valued tags.
    unique = (core == 2) & (first >= 0) & (right >= 0) & (first != 1) & (right != 1)
    x, y = first == 2, right == 2
    all_sites = ix+[a, b]
    gt = inferred[all_sites]
    tr = transmitted[all_sites]
    truth, family = [], []
    for i, j in STRINGS:
        target = [1]*len(ix)+[i, j if same else 1-j]
        truth.append(copy_masks(gt, target)[1])
        family.append(copy_masks(tr, target)[1])
    historical = old[all_sites]
    exact = (historical[:-2] == 1).all(axis=0) & (historical[-2:] >= 0).all(axis=0)
    return dict(complete=bits(states[0] >= 0), possible=[bits(s > 0) for s in states],
                certain=[bits(s == 2) for s in states], resolved=bits(unique),
                paired=bits((core > 0) & (states[0] >= 0)), old_exact=bits(exact),
                independent=new_test(x, y, unique & external, strata),
                descriptive=new_test(x, y, unique & representative, strata),
                inferred=truth, inferred_complete=bits((gt >= 0).all(axis=0)),
                transmitted=family, transmitted_complete=bits((tr >= 0).all(axis=0)))


def inspect_old(t, strict, minor_draws, first, a, b, same, labels, dates):
    """Check the frozen counts first, then express both tags in assay order."""
    keep = strict & (first[a] >= 0) & (first[b] >= 0)
    x, y = minor_draws[[a, b]][:, keep]
    archived = branch_test(x == 1, y == t["tags"][2], labels[keep], dates[keep])
    check(archived == t["ancient"], "Old paired observation changed")
    if t["route"] == "ancient":
        return archived
    x, y = first[[a, b]][:, keep]
    return branch_test(x == 1, y == same, labels[keep], dates[keep])


def permuted(c, direct, imp, old, people):
    rng = np.random.default_rng(50000+c)
    groups = np.array([r["source"]+"|"+r["period"] for r in people])
    ix = d.permute_sites(rng, np.broadcast_to(groups, direct.shape))
    im = ix[:, 68:]-68
    check(im.min() >= 0, "Cross-source control")
    return (np.take_along_axis(direct, ix, axis=1), np.take_along_axis(imp, im[:, :, None], axis=1),
            np.take_along_axis(old, ix, axis=1))


def file_data(c):
    args, ledger, screen, inv = (STATE[k] for k in ("args", "ledger", "screen", "inventory"))
    key = f"{c}.npz"
    info, raw = read_chrom(args.inputs, c)
    with np.load(verify(args.prepared/key, inv["files"][key])) as z:
        check(np.array_equal(z["cols"], info["cols"]), "Diploid grid mismatch")
        direct = np.column_stack((z["direct"], z["read"]))
        tr, imp, depth = z["transmitted"], z["imputed"], z["depth"]
        aligned = len(z["aligned"])
    old = np.load(verify(args.screen/f"{c}.npy", screen["files"][f"{c}.npy"]))
    with np.load(verify(args.phase/key, ledger["modern"]["files"][key])) as f:
        held = ~f["train"]
        phase = np.stack([f[k][:, held] for k in ("first", "opposite")], axis=-1)
        modern_index = {int(v): j for j, v in enumerate(f["cols"])}
    check(phase.shape[1] == 498, "Donor partition")
    def prior(kind):
        name = f"{kind}-real-{c}.json.gz"
        with gzip.open(verify(args.evidence/name, ledger["files"][name])) as stream:
            return json.load(stream)
    trees = {r["id"]: r["tests"] for r in prior("trees") if r["tests"]}
    return (prior("cores")["rows"], trees, info, raw, direct, tr, imp, depth, old,
            aligned, phase, modern_index)


def pack(data):
    return (json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()


def score(c, repeat=False):
    (rows, trees, info, raw, direct, tr, imp, depth, old, aligned, phase, modern_index) = file_data(c)
    people = STATE["screen"]["people"]
    representative = np.array([r["representative"] for r in people])
    external = representative & np.array([not r["connected"] for r in people])
    strata = np.unique([r["country"].casefold()+"|"+r["period"] for r in people], return_inverse=True)[1]
    check(not any(p["held"] for p in people), "Withhold held samples")
    # The candidate is defined in minor alleles. Predicted split tags below use
    # first-allele dosage, including when their minor allele is the second allele.
    minor = info["minor"].astype(bool)
    n = info["n"]
    draws = observations(info, raw, c)
    original = raw[info["calls"], n:]
    lookup = {int(v): j for j, v in enumerate(info["cols"])}
    confident = (imp >= 0).all(axis=-1)
    shared = confident & (direct[:, 68:] >= 0)
    qc = dict(markers=len(minor), aligned=aligned, read_calls=int((direct[:, 68:] >= 0).sum()),
              inferred_calls=int(confident.sum()), compared=int(shared.sum()),
              discordant=int((shared & (imp.sum(axis=-1) != direct[:, 68:])).sum()))
    cases = []
    for dg, stat, base in [(direct, imp, old), permuted(c, direct, imp, old, people)]:
        flip = ~minor[:, None, None]
        oriented = np.where(flip & (stat >= 0), 1-stat, stat)
        cases.append((d.orient(dg, minor[:, None]), oriented,
                      np.where(base < 0, -1, base == minor[:, None]), dg, stat, base))
    trans = np.where((~minor[:, None, None]) & (tr >= 0), 1-tr, tr)
    cores, splits, calibration = [], [], []
    for row in rows:
        cols, name = row["cols"], row["id"]
        ix = [lookup[j] for j in cols]
        check(definition_id(c, cols, row["minor"]) == name and minor[ix].tolist() == row["minor"]
              and info["bp"][ix].tolist() == row["bp"], "Definition mismatch")
        results = []
        for dose, im, base, *_ in cases:
            old_match = (base[ix] == 1).all(axis=0)
            results.append(dict(bounds=response(d.bounds(dose[ix])),
                                old=[bits((base[ix] >= 0).all(axis=0)), bits(old_match)],
                                inferred=copy_masks(im[ix], [1]*len(ix))))
        cores.append(dict(id=name, real=results[0], shuffle=results[1],
                          transmitted=copy_masks(trans[ix], [1]*len(ix))))
        if row["ancient"] and not row["flag"] and all(j in modern_index for j in cols):
            calibration.append([name, "core", modern_control(
                phase, [modern_index[j] for j in cols], row["minor"])])
        if name not in trees:
            continue
        strict = strict_calls(draws[ix], info["maf"][ix], n)[n:]
        for t in trees.pop(name):
            l, r, polarity = t["tags"]
            a, b = lookup[l], lookup[r]
            check(a not in ix and b not in ix and l != r, "Masked tag reused")
            modern = t["route"] == "phased"
            same = d.first_agreement(polarity, minor[a], minor[b], modern)
            primary = modern and (name, l, r, same) in STATE["primary"]
            corrected = inspect_old(t, strict, draws[:, n:], original, a, b, same,
                                    info["labels"][n:], info["dates"][n:])
            res = []
            for z, (dose, im, base, dg, stat, prev) in enumerate(cases):
                # Only the core is minor-oriented. Append first-coded tags to a
                # small local array, keeping the entire tag block out of the core.
                def local(x, y):
                    return np.concatenate((x[ix], y[[a, b]]))
                new_ix = list(range(len(ix)))
                tag_ix = (len(ix), len(ix)+1, same)
                val = branch(new_ix, tag_ix, local(dose, dg), local(im, stat), local(trans, tr),
                             local(base, prev), representative, external, strata)
                if z:
                    val.pop("transmitted")
                    val.pop("transmitted_complete")
                res.append(val)
            if primary:
                ms = [modern_index[j] for j in cols+[l, r]]
                for i, j in STRINGS:
                    truth = row["minor"]+[i, j if same else 1-j]
                    calibration.append([name, f"{l}:{r}:{i}{j}", modern_control(phase, ms, truth)])
            splits.append(dict(id=name, route=t["route"], left=l, right=r, same=same,
                               bp=[int(info["bp"][a]), int(info["bp"][b])], primary=primary,
                               flipped=bool(modern and minor[a] != minor[b]),
                               original=t["ancient"], corrected=corrected, real=res[0], shuffle=res[1],
                               depth8=int((depth[ix+[a,b]] >= 8).all(axis=0).sum())))
    check(not trees, "Lost tree")
    raw_data = pack(dict(cores=cores, splits=splits, controls=calibration, qc=qc))
    name = f"observations-{c}.json.gz"
    path = STATE["args"].out/name
    if repeat:
        check(gzip.decompress(path.read_bytes()) == raw_data, "Serial mismatch")
    else:
        with path.open("xb") as f:
            with gzip.GzipFile(filename="", fileobj=f, mode="wb", compresslevel=5, mtime=0) as out:
                out.write(raw_data)
    print(c, len(rows), len(splits), "serial" if repeat else "primary", flush=True)
    return name, digest(path)


def run(args):
    report, ledger = survey(args.evidence)
    check(1 <= args.workers <= 16, "Workers")
    inv = json.loads(verify(args.prepared/"inventory.json", INVENTORY).read_text())
    screen = json.loads(verify(args.screen/"screen.json", SCREEN).read_text())
    check(json.loads((args.inputs/"inputs.json").read_text()) == ledger["inputs"], "Survey inputs")
    check(json.loads((args.phase/"phase.json").read_text()) == ledger["modern"], "Phase inputs")
    branch_file = verify(HERE/"mini_y_branches.tsv", report["compact"]["mini_y_branches.tsv"])
    with branch_file.open() as f:
        primary = {(r["id"], int(r["left"]), int(r["right"]), int(r["same"]))
                   for r in csv.DictReader(f, delimiter="\t")}
    check(len(primary) == 35, "Modern comparisons")
    states = {r["state"] for r in table(args.meta, "states")}
    prior = table(args.meta, "all_rare_haplotypes")
    regions = {r["hap_id"]: r["cluster_id"] for r in prior if r["regional_tier"] == "tier1_mini_y"}
    requalified = {r["hap_id"]: r["cluster_id"] for r in prior if r["hap_id"] in states}
    check(len(regions) == 123 and len(requalified) == 93, "Regional subsets")
    STATE.update(args=args, ledger=ledger, screen=screen, inventory=inv, primary=primary)
    args.out.mkdir()
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        files = dict(pool.map(score, CHROMS))
    for c in (21, 22):
        score(c, repeat=True)
    # The archive records bounds and masks for recounting. Source genomes, read
    # counts, identities and phased checkpoints stay with the public input files.
    people = [{k: r[k] for k in ("atlas", "period", "connected", "representative", "source", "date")}
              for r in screen["people"]]
    info = dict(design=DESIGN, report=REPORT, inventory=INVENTORY, screen=SCREEN, survey=report["evidence"],
                counts=screen["counts"], versions=screen["versions"], people=people, files=files,
                inputs=dict(public=inv["aadr"], archive=inv["products"], meta=inv["meta"]),
                regional=regions, requalified=requalified, family=FAMILY,
                runtime=[inv["runtime"], platform.python_version(), np.__version__], serial=[21, 22])
    path = args.out/"manifest.json"
    path.write_text(json.dumps(info, sort_keys=True, indent=2)+"\n")
    print("Verified serial checks, archive", digest(path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("meta", "prepared", "inputs", "screen", "phase", "evidence", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--workers", type=int, required=True)
    run(parser.parse_args())
