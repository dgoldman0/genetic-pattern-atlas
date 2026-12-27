"""Threshold selection and calibration provenance. Only the calibration split sets cutoffs."""
from pathlib import Path
import csv
import gzip
import itertools
import sys

import numpy as np

from model import SEARCH, TOOLS
from prepare import digest

ROOT = Path(__file__).resolve().parent
DISCOVERY = "f52336dbb1191c93cae9d7acfa62d5f33b835cd1"


def read_rows(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt", encoding="utf8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def curve(rows, method, calibration=False):
    """Last admissible prefix, keeping tied score groups intact."""
    key = method + "_score"
    records = sorted(((float(r[key]), r[method + "_label"] == "true")
                      for r in rows if r[key] != "."), reverse=True)
    total = correct = 0
    best = (".", 0, 0)
    for score, group in itertools.groupby(records, lambda item: item[0]):
        for _, hit in group:
            total += 1
            correct += hit
        wrong = total - correct
        if calibration:
            ok = total >= 40 and 25 * (wrong + 1) <= total + 1
        else:
            ok = 20 * wrong <= total
        if ok:
            best = (format(score, ".12g"), total, correct)
    return best


def cutoff_rows(rows):
    out = []
    for method in SEARCH:
        score, n, hits = curve(rows, method, calibration=True)
        out.append(dict(method=method, threshold=score, calls=n, correct=hits, wrong=n-hits))
    return out


def seal(folder, panel):
    files = [(ROOT, x) for x in ("DESIGN.md", "model.py", "prepare.py", "search.py", "metrics.py")]
    files += [(panel, x) for x in ("inputs.tsv", "windows.tsv", "preparation.tsv")]
    files += [(folder, x) for x in ("searches.tsv.gz", "cutoffs.tsv")]
    out = [dict(item=n, value=digest(base / n)) for base, n in files]
    for k, v in dict(python=sys.version.split()[0], numpy=np.__version__,
                     discovery=DISCOVERY, **TOOLS).items():
        out.append(dict(item=k, value=v))
    return out


def check_seal(folder, panel):
    if list(read_rows(folder / "freeze.tsv")) != seal(folder, panel):
        raise ValueError("changed inputs, code, versions or calibration")
