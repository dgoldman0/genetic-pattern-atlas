"""Verify archives, recompute thresholds independently, and replay all reports offline."""
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import math

import blind
import diagnostics
import families
import locality
import registry
import retrieval
import summarize as stats

s = stats.s
check = s.check
ROOT = stats.ROOT
DATA = ROOT/"evidence"


def same(a, b):
    check(a.read_bytes() == b.read_bytes(), f"replay differs at {b.name}")


def thresholds():
    grouped = defaultdict(list)
    records = list(s.read_rows(DATA/"train/archives.tsv"))
    check(len(records) == 24, "training networks")
    for record in records:
        path = DATA/"train"/record["file"]
        check(s.digest(path) == record["sha256"], "training archive")
        n = 0
        for row in s.read_rows(path):
            if row["sample"] == "stress":
                continue
            n += 1
            for method in stats.sim.METHODS:
                for truth, value in zip(row["truth"], row[method].split(","), strict=True):
                    if value != ".":
                        grouped[method].append((float(value), truth == "8"))
        check(n == 22*3*20, "training searches")
    for row in s.read_rows(DATA/"train/cutoffs.tsv"):
        made = errors = 0
        answer = (".", 0, 0)
        for score, block in groupby(sorted(grouped[row["method"]], reverse=True), key=lambda r:r[0]):
            for _, ok in block:
                made += 1
                errors += not ok
            if made >= 100 and (1+errors)/(1+made) <= .04:
                answer = (repr(score), made, errors)
        check(answer == (row["threshold"], int(row["calls"]), int(row["wrong"])), "cutoff")
    print("Independently reproduced seven cutoffs including abstention.")


def searches():
    # A separate row-wise count using the serialized precision and substitutions.
    cut = {r["method"]: math.inf if r["threshold"] == "." else float(r["threshold"])
           for r in s.read_rows(DATA/"train/cutoffs.tsv")}
    totals = defaultdict(Counter)
    for archive in s.read_rows(DATA/"test/archives.tsv"):
        for row in s.read_rows(DATA/"test"/archive["file"]):
            subset = [] if row["sample"] == "stress" else [row["regime"]]
            if row["regime"] == "recurrent" and row["sample"] != "ordinary":
                subset.append("edge")
            for name, threshold in cut.items():
                calls = [v != "." and float(v) >= threshold for v in row[name].split(",")]
                hits = [t for t, called in zip(row["truth"], calls, strict=True) if called]
                n = row["truth"].count("8")
                for regime in subset:
                    counter = totals[regime, name]
                    counter["candidates"] += 3
                    counter["positives"] += n
                    counter["calls"] += len(hits)
                    counter["correct"] += hits.count("8")
                    counter["wrong"] += len(hits)-hits.count("8")
                    counter["seven"] += hits.count("7")
                    counter["double"] += n == 2
                    counter["both"] += hits.count("8") == 2
    for row in s.read_rows(DATA/"outputs/search.tsv"):
        counters = totals.pop((row["regime"], row["method"]))
        check(all(int(row[k]) == v for k, v in counters.items()), "discovery counts")
    check(not totals, "missing conditions")
    print("Recounted all candidate calls, errors, near matches and double recoveries.")


def public(tmp, release):
    if release:
        registry.run(release, tmp/"registry.tsv")
        same(tmp/"registry.tsv", DATA/"registry.tsv")
    for file, expected in retrieval.TOOLS.items():
        check(s.digest(Path(retrieval.screen.__file__).parent/file) == expected, file)
    for name, doc, module in (("retrieval", "RETRIEVAL.md", retrieval),
                              ("locality", "LOCALITY.md", locality)):
        folder = DATA/name
        binding, = s.read_rows(folder/"binding.tsv")
        check(binding["protocol"] == s.digest(ROOT/doc) and binding["panel"] == registry.PANEL
              and binding["code"] == s.digest(Path(module.__file__)), name)
        rows = list(s.read_rows(folder/"ranks.tsv.gz"))
        s.write(tmp/(name+".tsv"), list(module.summary(rows)))
        same(tmp/(name+".tsv"), folder/(name+".tsv"))
        if name == "retrieval":
            check(binding["sources"] == s.digest(ROOT.parent/"calibration/inputs.tsv")
                  and binding["tools"] == retrieval.TOOLS["profile_snowball.py"], "retrieval sources")
            coverage = {r["reason"]:int(r["pairs"]) for r in s.read_rows(folder/"coverage.tsv")}
            check(sum(coverage.values()) == 3636 and 2*coverage["included"] == len(rows), "pair census")
            initial = {(r["question"], r["direction"]):r for r in rows}
            check(len(initial) == len(rows), "duplicate ranks")
            for row in rows:
                reverse = initial[row["question"], str(1-int(row["direction"]))]
                check(all(row[x] == reverse[x] for x in ("chrom", "cohort", "history", "joint",
                                                         "other_chr", "mutual")), "paired search")
                check((row["history"] == "single") == (int(row["other_chr"]) == 0), "test class")
        else:
            check(binding["original"] == s.digest(ROOT/"retrieval.py"), "previous marker test")
            excluded = sum(int(x["count"])*(2 if x["unit"] == "pair" else 1)
                           for x in s.read_rows(folder/"exclusions.tsv"))
            check(len(rows) + excluded == len(initial), "restricted census")
            for row in rows:
                original = initial[row["question"], row["direction"]]
                check(all(row[k] == original[k] for k in ("history", "cohort", "scorable",
                                                           "joint", "mutual", "other_chr")),
                      "changed evidence in site control")
                check(int(row["candidates"]) >= 20 and row["history"] == "single", "site eligibility")
        for row in rows:
            check(int(row["scorable"]) == (int(row["joint"]) >= 20), "TV minimum")
            for method in retrieval.ARMS:
                check(0 <= float(row[method+"1"]) <= float(row[method+"10"])
                      <= int(row["scorable"]), "rank credit")
    print("Replayed the historical retrieval and geographic controls.",
          "Recomputed the Discovery graph census." if release else "Graph replay requires --release.")


def whole_chromosome(tmp, release):
    folder = DATA/"blind"
    binding, = s.read_rows(folder/"binding.tsv")
    check(binding["protocol"] == s.digest(ROOT/"BLIND.md") and binding["panel"] == registry.PANEL
          and binding["code"] == s.digest(ROOT/"blind.py")
          and binding["original"] == s.digest(ROOT/"retrieval.py"), "scan protocol")
    previous = {(r["question"], r["direction"]):r for r in
                s.read_rows(DATA/"retrieval/ranks.tsv.gz") if r["history"] == "single"}
    rows = list(s.read_rows(folder/"ranks.tsv.gz"))
    scans = list(s.read_rows(folder/"scans.tsv"))
    check(sum(int(r["searches"]) for r in scans) == len(rows) == len(previous), "scan census")
    if release:
        panel = registry.Panel.read(release)
        pairs = defaultdict(list)
        for e in panel.links:
            if panel.link_maps[e] == "grch37_1240k_std":
                pairs[tuple(sorted((e.a, e.b)))].append(e)
        longest = [min(v, key=lambda e:(-e.span.length, e.span.chrom, e.span.start_bp, e.ref)).span
                   for _, v in sorted(pairs.items())]
    for row in rows:
        old = previous.pop((row["question"], row["direction"]))
        check(all(row[k] == old[k] for k in ("cohort", "chrom", "other_chr", "mutual",
                                               "candidates", "history")), "different graph")
        start, available = int(row["start"]), int(row["scorable"])
        check((start >= 0 and start % 4 == 0) if available else start == -1, "grid")
        check(int(row["located"]) <= available, "unobserved location")
        for method in retrieval.ARMS:
            check(0 <= float(row[method+"1"]) <= float(row[method+"10"]) <= available, "rank")
        if release and int(row["located"]):
            span = longest[int(row["question"])]
            check(span.chrom == int(row["chrom"]) and
                  min(start+8, span.end_cm) - max(start, span.start_cm) >= 4, "missed interval")
    check(not previous, "lost question")
    s.write(tmp/"blind.tsv", list(blind.summary(rows)))
    same(tmp/"blind.tsv", folder/"summary.tsv")
    print("Replayed the location-blind rankings on all 5,306 historical questions.")


def audit(release):
    for line in (ROOT/"checksums.sha256").read_text().splitlines():
        sha, name = line.split()
        check(s.digest(ROOT/name) == sha, name)
    stats.verify_seal(DATA/"train")
    thresholds()
    searches()
    with TemporaryDirectory() as scratch:
        tmp = Path(scratch)
        stats.summarize(DATA/"train", DATA/"test", tmp/"outputs")
        for path in (DATA/"outputs").glob("*.tsv"):
            same(tmp/"outputs"/path.name, path)
        s.write(tmp/"budgets.tsv", list(diagnostics.report(DATA/"test", DATA/"train")))
        same(tmp/"budgets.tsv", DATA/"budgets.tsv")
        print("Reproduced all six simulation tables and the post-test review budgets.")
        binding, = s.read_rows(DATA/"family/binding.tsv")
        check(binding["training"] == s.digest(DATA/"train/freeze.tsv"), "family training")
        rows = list(s.read_rows(DATA/"family/windows.tsv"))
        s.write(tmp/"summary.tsv", list(families.summary(rows)))
        same(tmp/"summary.tsv", DATA/"family/summary.tsv")
        print("Every family holdout and pilot error matches the previous calibration.")
        public(tmp, release)
        whole_chromosome(tmp, release)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", type=Path)
    audit(ap.parse_args().release)
