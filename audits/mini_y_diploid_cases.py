"""Recheck selected direct observations by enumerating chromosome assignments."""
from __future__ import annotations

import argparse
import csv
import gzip
from itertools import product
import json
from pathlib import Path
import subprocess

from pattern_atlas.diploid import DiploidEvidence, SURVEY, distinct
from pattern_atlas.research.diploid_inputs import FAMILY, HERE, check, survey, verify


def phase_options(gt):
    """Retain both labelings of each heterozygote without assigning probabilities."""
    return {0: [(0, 0)], 1: [(0, 1), (1, 0)], 2: [(1, 1)], 3: []}[gt]


def classify(dose, target):
    candidates = product(*(phase_options(x) for x in dose))
    hits = {tuple(target) in zip(*g) for g in candidates}
    return -1 if not hits else int(any(hits))+int(all(hits))


def parental(dose, target):
    father, mother, child = dose
    calls = []
    for j, allele in enumerate(target):
        options = {(p, m) for p in range(2) for m in range(2)
                   if p+m == child[j] and p in {x[0] for x in phase_options(father[j])}
                   and m in {x[0] for x in phase_options(mother[j])}}
        if len(options) != 1:
            return 0
        calls.append(tuple(x == allele for x in next(iter(options))))
    p, m = zip(*calls)
    return int(all(p))+2*int(all(m))


def sample_grid(aadr, ev):
    source = [verify(aadr/r["input_id"], r["sha256"]) for r in ev.meta["inputs"]["public"]]
    anno, _, ind, geno = source
    data = [x.split("\t") for x in anno.read_text().split("\n")[1:] if x.strip()]
    people = sorted((x for x in data if x[21] == "Shotgun.diploid" and x[47] == "Pass"
                     and x[10] not in ("", "..") and 0 < float(x[10]) < 50000), key=lambda x:x[2])
    check(people and [1950-float(x[10]) for x in people] == ev.dates[:68], "Direct date order")
    names = [x[2] for x in people]
    check([names.index(n) for n in FAMILY] == [31, 28, 30, 59], "Family order")
    needed = {x[0] for x in people}
    rows = {}
    with subprocess.Popen(["zstd", "-qdc", str(geno)], stdout=subprocess.PIPE) as f:
        header = f.stdout.read(48).split(b"\x00")[0].split()
        size = (int(header[2])+3)//4
        for line in ind.read_text().splitlines():
            gid = line.split()[0]
            record = f.stdout.read(size)
            check(len(record) == size, "Missing row")
            if gid in needed:
                rows[gid] = record
        check(f.stdout.read(1) == b"" and f.wait() == 0, "Bad TGENO")
    return names, [rows[x[0]] for x in people]


def audit(args):
    ev = DiploidEvidence(args.diploid, SURVEY)
    report, ledger = survey(args.survey)
    pairs = verify(HERE/"mini_y_pairs.tsv", report["compact"]["mini_y_pairs.tsv"])
    with pairs.open() as f:
        near = {r["component"] for r in csv.DictReader(f, delimiter="\t") if r["near"] == "1"}
    names, sample = sample_grid(args.aadr, ev)
    n = 0
    for c in range(1, 23):
        old = f"cores-real-{c}.json.gz"
        with gzip.open(verify(args.survey/old, ledger["files"][old])) as f:
            prior = {x["id"]: x for x in json.load(f)["rows"]}
        doc = ev.chromosome(c)
        for r in doc["cores"]:
            key = r["id"]
            row = prior[key]
            certain = r["real"]["bounds"][2] & ev.reps
            extended = "extended" in row["routes"] and near.intersection(row["parents"])
            # Include reported examples from the post-result review of the wider grid.
            across = certain & ev.early and certain & ev.late
            if not row["flag"] and (row["ancient"] or (extended and certain) or across):
                n += audit_string(key, row, r["real"]["bounds"], r["transmitted"][1], names, sample)
        for r in doc["splits"]:
            s = r["real"]
            both = distinct(s["certain"][0] & ev.reps, s["certain"][3] & ev.reps)
            row = prior[r["id"]]
            if not (r["primary"] or row["ancient"] or both):
                continue
            for j, (a, b) in enumerate(product((0, 1), repeat=2)):
                site = dict(cols=row["cols"]+[r["left"], r["right"]],
                            minor=row["minor"]+[a, b if r["same"] else 1-b])
                label = (r["id"], r["left"], r["right"], a, b)
                n += audit_string(label, site, [s["complete"], s["possible"][j], s["certain"][j]],
                                  s["transmitted"][j], names, sample)
    print(n, "direct tests verified")


def audit_string(label, row, masks, transmitted, names, sample):
    dose = [[(s[j//4] >> (6-2*(j%4))) & 3 for j in row["cols"]] for s in sample]
    target = row["minor"]
    certain = []
    for i, gt in enumerate(dose):
        state = classify(gt, target)
        check(state == sum((mask >> i) & 1 for mask in masks)-1, "Phase assignment")
        if state == 2:
            certain.append(names[i])
    father, mother, son1, son2 = [dose[names.index(n)] for n in FAMILY]
    family = sum(parental((father, mother, son), target) << (2*j) for j, son in enumerate([son1, son2]))
    check(family == transmitted, "Mendelian reconstruction")
    if certain or family:
        print(label, certain, "family mask", family)
    return len(sample)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("aadr", "survey", "diploid"):
        p.add_argument("--"+key, type=Path, required=True)
    audit(p.parse_args())
