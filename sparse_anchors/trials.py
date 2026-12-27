"""Paired observation masks for the fixed chromosome 21 experiment."""
import argparse
import csv
from dataclasses import replace
import gzip
import io
from itertools import product
import multiprocessing as mp
from pathlib import Path
import sys

import numpy as np

from panel import CODE, PILOT, ROOT, SOURCE
sys.path.insert(0, str(PILOT))
import metrics
import model
import prepare
import search
from prepare import digest, write
from metrics import read_rows

COVERAGES = (10, 20, 30, 65)
SIZES = (5, 10)
REPS = 1200
PILOT_COMMIT = "8f2a1ecf425e9f52e2a2503f48b278dd4db5d2bb"
ORIGINAL = {
    "model.py": "adf1bf11d1be991bc2886e2ea74d19c517e429f8bdcf000aa6842b2fde51e174",
    "search.py": "2a1794f424b2bd8ebc0676c936139f91d5b0e850d367024348ff6155c74262b0",
    "prepare.py": "c3d7dabe0907cd3c6a2eafe243dbce85d17eb019f8e50bb863e128737a54ab95",
    "metrics.py": "3e4478a7700a512b2f37024bf0104113121c3d3febd2922bc73cbb54bed872a2",
}


def views(base, rng):
    dip = base.args["dip"]
    draw = rng.random(dip.shape)
    for pct in COVERAGES:
        observed = np.where(draw < pct / 65, dip, -1)
        yield pct, replace(base, args=dict(base.args, dip=observed))


def tasks(test):
    pops = prepare.POPS[2:] if test else prepare.POPS[:2]
    return product(pops, search.SIZES if test else SIZES, range(REPS))


def trial(task):
    pop, k, rep = task
    rng = np.random.default_rng([21122026, prepare.POPS.index(pop), k, rep])
    if pop not in search.CACHE:
        search.CACHE[pop] = search.load_windows(search.CACHE["root"], pop)
    windows = search.CACHE[pop]
    index = int(rng.integers(len(windows)))
    scenario = search.SCENARIOS[rep % 4]
    base = search.simulate(windows[index], k, 1, scenario, rng, search.TOOL)
    rows = []
    for pct, s in views(base, rng):
        calls = (s.args["dip"] >= 0).sum(axis=1)
        rows.append(dict(pop=pop, size=k, rep=rep, window=index, scenario=scenario,
                         anchor_pct=pct, first=calls[0], second=calls[1],
                         **search.evaluate(s)))
    return rows


def calibrate(rows):
    result = []
    for pct in COVERAGES:
        part = [r for r in rows if r["anchor_pct"] == str(pct)]
        result.extend(dict(anchor_pct=pct, **r) for r in metrics.cutoff_rows(part))
    return result


def inputs(panel):
    for name, sha in ORIGINAL.items():
        if digest(PILOT / name) != sha:
            raise ValueError(f"changed pilot code {name}")
    meta, = read_rows(panel / "preparation.tsv")
    if meta["code"] != CODE:
        raise ValueError("wrong reader")
    sources = {r["file"]: r["sha256"] for r in read_rows(panel / "inputs.tsv")}
    expected = {k: v for k, v in prepare.EXPECTED.items() if not k.startswith("chr")}
    expected["chr21.vcf.gz"] = SOURCE
    if not expected.items() <= sources.items():
        raise ValueError("wrong sources")
    return sources


def seal(fit, panel, python_version, numpy_version):
    inputs(panel)
    items = dict(pilot=PILOT_COMMIT, discovery=metrics.DISCOVERY, python=python_version,
                 numpy=numpy_version, **model.TOOLS)
    for prefix, folder, names in (
            ("benchmark", PILOT, ORIGINAL),
            ("sparse_anchors", ROOT, ("DESIGN.md", "panel.py", "trials.py", "analysis.py")),
            ("panel", panel, ("preparation.tsv", "inputs.tsv", "windows.tsv")),
            ("fit", fit, ("searches.tsv.gz", "cutoffs.tsv"))):
        for name in names:
            items[prefix + "/" + name] = digest(folder / name)
    return [dict(item=k, value=v) for k, v in items.items()]


def run(panel, tools, out, workers, fit):
    versions = (sys.version.split()[0], np.__version__)
    test = fit is not None
    if test and list(read_rows(fit / "freeze.tsv")) != seal(fit, panel, *versions):
        raise ValueError("changed calibration, inputs, design or code")
    sources = inputs(panel)
    model.scanner(tools)
    for pop in (prepare.POPS[2:] if test else prepare.POPS[:2]):
        name = pop + ".npz"
        if digest(panel / name) != sources[name]:
            raise ValueError(name)
    out.mkdir(parents=True, exist_ok=False)
    archive = out / "searches.tsv.gz"
    with mp.get_context("spawn").Pool(workers, initializer=search.start,
                                     initargs=(panel, tools)) as pool:
        with archive.open("xb") as f, gzip.GzipFile(fileobj=f, mode="wb", mtime=0,
                                                   filename="", compresslevel=6) as gz:
            with io.TextIOWrapper(gz, encoding="ascii", newline="") as stream:
                for i, batch in enumerate(pool.imap(trial, tasks(test), chunksize=5), 1):
                    if i == 1:
                        writer = csv.DictWriter(stream, list(batch[0]), delimiter="\t",
                                                lineterminator="\n")
                        writer.writeheader()
                    writer.writerows(batch)
                    if i % REPS == 0:
                        print(i, "searches", i * len(COVERAGES), "views", flush=True)
    if test:
        if list(read_rows(fit / "freeze.tsv")) != seal(fit, panel, *versions):
            raise ValueError("calibration changed during testing")
        write(out / "binding.tsv", [dict(calibration=digest(fit / "freeze.tsv"),
                                         test=digest(archive))])
    else:
        write(out / "cutoffs.tsv", calibrate(list(read_rows(archive))))
        write(out / "freeze.tsv", seal(out, panel, *versions))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("panel", "tools", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, choices=range(1, 17), default=6)
    parser.add_argument("--calibration", type=Path)
    a = parser.parse_args()
    run(a.panel, a.tools, a.out, a.workers, a.calibration)
