"""One blinded search, followed by outcome scoring and archiving."""
from dataclasses import dataclass
from pathlib import Path
import argparse
import csv
import gzip
import io
import itertools
import multiprocessing as mp
import sys

import numpy as np

import model
import prepare
from metrics import cutoff_rows, read_rows, seal, check_seal

SIZES = (3, 5, 10)
CONDITIONS = ((.55, .01), (.25, .02))
SCENARIOS = ("full", "absent", "full", "broken")
TRIALS = 400


@dataclass
class Search:
    args: dict
    truth: np.ndarray
    labels: np.ndarray
    scenario: str


def sample(rng, h, g, error, keep):
    """One read of either copy. All observation masks are independent of alleles."""
    draw = np.where(rng.random(h.shape) < .5, h, g)
    return np.where(keep, draw ^ (rng.random(h.shape) < error), -1).astype(np.int8)


def simulate(data, k, condition, scenario, rng, tool):
    bp, block, tv, count, hap = data
    m = len(bp)
    coverage, error = CONDITIONS[condition]
    n = 2 * (k - 2)
    donors = rng.choice(hap.shape[1], 2 + 2*n + 20, replace=False)
    # Random orientation per person is constant throughout this window.
    h = hap[:, donors].transpose(1, 0, 2)
    switch = rng.integers(2, size=len(donors)).astype(bool)
    h[switch] = h[switch, :, ::-1]
    a, b = h[0].T
    if scenario != "broken":
        h[1, :, 0] = a
    obs = h[:2] ^ (rng.random((2, m, 2)) < error)
    dip = np.where(rng.random((2, m)) < .65, obs.sum(axis=2, dtype=np.int16), -1)
    reserve = (block == rng.integers(4)) | (block == rng.integers(4, 8))

    neighbors = h[2:2+n].copy()
    neighbors[:k-2, :, 0] = a
    for j in range(k-2, n):
        role = rng.integers(4)
        if role == 0:
            neighbors[j, :, 0] = b
        elif role in (1, 2):
            half = (block < 4) if role == 1 else (block >= 4)
            neighbors[j, half, 0] = a[half]
    rng.shuffle(neighbors)
    keep = rng.random((n, m)) < coverage
    sparse = sample(rng, *neighbors.transpose(2, 0, 1), error, keep)
    rewired = sample(rng, *h[2+n:2+2*n].transpose(2, 0, 1), error, keep)

    candidates = h[-20:].copy()
    labels = np.full(20, "background", dtype="U10")
    candidates[0, :, 0] = b
    labels[0] = "opposite"
    half = (block < 4) if rng.integers(2) else (block >= 4)
    candidates[1, half, 0] = a[half]
    labels[1] = "partial"
    if scenario != "absent":
        candidates[2, :, 0] = a
        labels[2] = "true" if scenario == "full" else "one_anchor"
    order = rng.permutation(20)
    target = sample(rng, *candidates[order].transpose(2, 0, 1),
                    error, rng.random((20, m)) < coverage)
    target[:, reserve] = -1
    args = dict(tool=tool, dip=dip, sparse=sparse, shuffled=rewired, target=target,
                q=(count+.5)/81, error=error, bp=bp, tv=tv, block=block, visible=~reserve)
    return Search(args, a.copy(), labels[order], scenario)


def top(values):
    if np.isnan(values).any() or np.isposinf(values).any():
        raise ValueError("invalid score")
    i = int(values.argmax())
    if not np.isfinite(values[i]) or np.count_nonzero(values == values[i]) > 1:
        return -1
    return i


def evaluate(search):
    obs = search.args
    pred, rankings = model.compare(**obs)
    row = {}
    for method in model.SEARCH:
        scores = rankings[method]
        i = top(scores)
        row[method + "_score"] = format(scores[i], ".12g") if i >= 0 else "."
        row[method + "_label"] = search.labels[i] if i >= 0 else "abstain"
    reserve = ~obs["visible"]
    low = (obs["q"] < .05) | (obs["q"] > .95)
    for metric, mask in (("loss", reserve), ("gap", reserve & (obs["dip"] < 0).all(axis=0)),
                         ("rare", reserve & low)):
        row[metric + "_sites"] = int(mask.sum())
        for method in model.PREDICT:
            err = pred[method][mask] - search.truth[mask]
            val = float(err @ err / len(err)) if len(err) and search.scenario == "full" else None
            row[method + "_" + metric] = "." if val is None else format(val, ".12g")
    return row


def load_windows(panel, pop):
    with np.load(panel / (pop + ".npz"), allow_pickle=False) as data:
        bp, cm, tv, ac, hap = (data[k] for k in ("bp", "cm", "tv", "ac", "hap"))
    win = (cm // prepare.CM).astype(int)
    windows = []
    for w in range(win.max() + 1):
        pick = win == w
        block = (cm[pick] % prepare.CM).astype(int)
        # A full map window can include a marker desert. Keep it and its abstentions.
        # At least one half must allow a nonempty holdout for every random draw.
        if not (set(range(4)) <= set(block) or set(range(4, 8)) <= set(block)):
            raise ValueError("both reserved blocks could be empty")
        windows.append((bp[pick], block, tv[pick], ac[pick], hap[pick]))
    return windows


def start(panel, tools):
    global CACHE, TOOL
    CACHE = {}
    TOOL = model.scanner(tools)
    CACHE["root"] = panel


def trial(task):
    pop, k, condition, rep = task
    rng = np.random.default_rng([27122026, prepare.POPS.index(pop), condition, k, rep])
    if pop not in CACHE:
        CACHE[pop] = load_windows(CACHE["root"], pop)
    win = int(rng.integers(len(CACHE[pop])))
    data = CACHE[pop][win]
    scenario = SCENARIOS[rep % 4]
    search = simulate(data, k, condition, scenario, rng, TOOL)
    return dict(pop=pop, size=k, condition=condition, rep=rep, window=win,
                scenario=scenario, **evaluate(search))


def run(args):
    panel, out, tools = args.panel, args.out, args.tools
    calibration = args.calibration
    if not 1 <= args.workers <= 16:
        raise ValueError("choose 1 to 16 workers")
    if calibration:
        check_seal(calibration, panel)
    model.scanner(tools)
    sources = {r["file"]: r["sha256"] for r in read_rows(panel / "inputs.tsv")}
    pops = prepare.POPS[2:] if calibration else prepare.POPS[:2]
    for name, expected in prepare.EXPECTED.items():
        if sources.get(name) != expected:
            raise ValueError(name)
    for p in pops:
        name = p + ".npz"
        if prepare.digest(panel / name) != sources[name]:
            raise ValueError(name)
    out.mkdir(parents=True, exist_ok=False)
    tasks = itertools.product(pops, SIZES, range(len(CONDITIONS)), range(TRIALS))
    print("populations", pops, "workers", args.workers, "python", sys.version.split()[0],
          "numpy", np.__version__, flush=True)
    with mp.get_context("spawn").Pool(args.workers, initializer=start,
                                    initargs=(panel, tools)) as pool:
        with (out / "searches.tsv.gz").open("xb") as raw, gzip.GzipFile(
                fileobj=raw, mode="wb", filename="", mtime=0, compresslevel=6) as gz:
            with io.TextIOWrapper(gz, encoding="ascii", newline="") as stream:
                for i, row in enumerate(pool.imap(trial, tasks, chunksize=10), 1):
                    if i == 1:
                        writer = csv.DictWriter(stream, list(row), delimiter="\t", lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    if i % 1200 == 0:
                        print(i, "searches", flush=True)
    if calibration is None:
        rows = list(read_rows(out / "searches.tsv.gz"))
        prepare.write(out / "cutoffs.tsv", cutoff_rows(rows))
        prepare.write(out / "freeze.tsv", seal(out, panel))
    else:
        check_seal(calibration, panel)
        prepare.write(out / "binding.tsv", [dict(
            calibration=prepare.digest(calibration / "freeze.tsv"),
            test=prepare.digest(out / "searches.tsv.gz"))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("panel", "tools", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--calibration", type=Path, help="Frozen calibration directory for testing")
    run(parser.parse_args())
