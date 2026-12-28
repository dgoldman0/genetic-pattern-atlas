"""Cross-fit three nomination policies without reading the evaluation populations."""
import argparse
from itertools import product
from pathlib import Path
import sys

import numpy as np

import survey as s
from panels import ROOT, PILOT, digest, write, read_rows, check

RULES = ("margin", "pilot", "rare")
Z = 1.644853627
FILES = ("DESIGN.md", "inputs.tsv", "panels.py", "survey.py", "cutoffs.py", "evaluate.py",
         "transmission.py")


def read(folder):
    for c in s.CHROM:
        yield from read_rows(folder/f"chr{c}.tsv.gz")


def keys():
    return product(s.PROFILES[:3], s.K, s.PCT)


def split(rows):
    result = {key:[] for key in keys()}
    for r in rows:
        result[r["profile"], int(r["k"]), int(r["pct"])].append(r)
    return result


def choices(scores, good, negative):
    # Already sorted descending. Include every member of a tie or none.
    n = np.arange(1,len(scores)+1)
    correct = good.cumsum()
    bad = n-correct
    controls = negative.cumsum()
    tied_end = np.r_[np.diff(scores) != 0, True] if len(scores) else np.array([],bool)
    eligible = tied_end & (n >= 40)
    pilot = eligible & (25*(bad+1) <= n+1)
    # Invert the one-sided binomial score test at the 5% limit.
    margin = pilot & ((.05*n - bad) >= Z*np.sqrt(.05*.95*n))
    rare = eligible & (25*(bad+18*controls+19) <= (n+18*controls+19))
    for rule, ok in zip(RULES,(margin,pilot,rare)):
        ids = np.flatnonzero(ok)
        if not len(ids):
            yield rule, ".", 0, 0, 0
        else:
            i = ids[-1]
            yield rule,format(scores[i],".12g"),int(n[i]),int(bad[i]),int(controls[i])


def estimate(fit):
    groups = split(read(fit))
    result = []
    for (profile,k,pct), rows in groups.items():
        for method in s.model.SEARCH:
            found = [r for r in rows if r[method+"_score"] != "."]
            val = np.array([float(r[method+"_score"]) for r in found])
            order = np.argsort(-val,kind="stable")
            v = val[order]
            correct = np.array([r[method+"_label"] == "true" for r in found],bool)[order]
            negative = np.array([r["scenario"] != "full" for r in found],bool)[order]
            chrom = np.array([int(r["chrom"]) for r in found])[order]
            for c in s.CHROM:
                use = chrom != c
                for rule,cut,n,bad,ctrl in choices(v[use],correct[use],negative[use]):
                    result.append(dict(profile=profile,k=k,pct=pct,method=method,held=c,rule=rule,
                                       cutoff=cut,calls=n,errors=bad,control_calls=ctrl))
    return result


def limits(fit):
    return {(r["profile"],int(r["k"]),int(r["pct"]),r["method"],int(r["held"]),r["rule"]):
            float(r["cutoff"]) if r["cutoff"] != "." else float("inf")
            for r in read_rows(fit/"cutoffs.tsv")}


def seal(fit,panel):
    items = dict(atlas="38d1b07f50e47c8c74f416b82d3bca6ed3b8fa27",
                 studies="5fd37651af0f31e6a72d08db3818f42a8eefda2a",
                 discovery="f52336dbb1191c93cae9d7acfa62d5f33b835cd1",**s.model.TOOLS)
    for key, folder, names in (
        ("calibration", ROOT, FILES),
        ("benchmark", PILOT, (*s.PILOT_FILES, "checksums.sha256")),
        ("panel", panel, ("alignment.tsv","windows.tsv","families.tsv","arrays.tsv","runtime.tsv")),
        ("fit", fit, ("archives.tsv","cutoffs.tsv"))):
        for filename in names:
            items[key+"/"+filename] = digest(folder/filename)
    return [dict(item=k,value=v) for k,v in items.items()]


def check_freeze(fit,panel):
    s.inputs(panel)
    check(list(read_rows(fit/"freeze.tsv")) == seal(fit,panel), "freeze mismatch")
    runtime, = read_rows(panel/"runtime.tsv")
    check(runtime["python"] == sys.version.split()[0] and runtime["numpy"]==np.__version__,
          "runtime mismatch")
    s.manifest(fit)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("panel",type=Path)
    ap.add_argument("fit",type=Path)
    args = ap.parse_args()
    s.inputs(args.panel)
    s.manifest(args.fit)
    cuts = estimate(args.fit)
    write(args.fit/"cutoffs.tsv",cuts)
    write(args.fit/"freeze.tsv",seal(args.fit,args.panel))
    print(len(cuts),"threshold records",digest(args.fit/"freeze.tsv"))
