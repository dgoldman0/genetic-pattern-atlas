"""Run the fixed historical prediction and known-inheritance controls."""
import argparse
import gzip
import multiprocessing as mp
from pathlib import Path

import numpy as np

import copies as model
import panel
from records import ROOT, file_info, require, table

SCENARIOS = ("star", "triangle", "opposite", "partial", "switch", "none")
REPEATS = 4
SOURCES = ("DESIGN.md", "records.py", "nominate.py", "panel.py", "copies.py", "score.py", "summarize.py")
DATA = None


def schedule(scenario):
    state = {"partial": "star", "switch": "opposite"}.get(scenario, scenario)
    states = np.full(24, model.STATES.index(state))
    if scenario == "partial":
        states[15:] = model.STATES.index("pa")
    return states


def simulate(index, scenario, rep, block, f, missing):
    """Generate the true homolog path, the transmission and four sampled observations."""
    rng = np.random.default_rng([90302, index, SCENARIOS.index(scenario), rep])
    states = schedule(scenario)
    labels = np.asarray(list(model.LABELS.values()))[states[block]]
    founders = rng.random(labels.shape) < model.latent(f)[:, None]
    copies = np.take_along_axis(founders, labels, axis=1).reshape(-1, 3, 2)
    selected = rng.integers(0, 2, size=(len(block), 3, 1))
    draws = np.take_along_axis(copies, selected, axis=2)[:, :, 0].T
    switches = rng.random(24) < (1-model.DECAY)/2
    if scenario == "switch":
        switches[:] = False
        switches[12] = True
    switches[0] = rng.integers(2)
    side = np.cumsum(switches) % 2
    transmitted = copies[np.arange(len(block)), 0, side[block]]
    other = rng.random(len(block)) < model.latent(f)
    child = np.where(rng.random(len(block)) < .5, transmitted, other)
    observed = np.vstack((child, draws))
    noisy = observed ^ (rng.random(observed.shape) < model.ERROR)
    return np.where(missing, 3, 2*noisy).astype("i1"), transmitted, states


def masks(calls, block):
    central = (block >= 8) & (block < 16)
    child, parent, a, b = calls != 3
    gap = central & ~parent
    # Choose on donor coverage before using any child observations.
    best = int(np.count_nonzero(gap & b) > np.count_nonzero(gap & a))
    take = gap & child & (a | b)
    shared = child & (parent | a | b)
    left, right = int((shared & (block < 8)).sum()), int((shared & (block >= 16)).sum())
    n = int(take.sum())
    info = dict(left=left, right=right, n=n, both=int((take & a & b).sum()),
                extra=int((take & ~(a, b)[best]).sum()), supported=int(min(left, right, n) >= 20))
    return best, take, info


def infer(calls, block, f, best, take):
    flank = np.where((block < 8) | (block >= 16), calls[0], 3)
    return model.predict(calls[1:], flank, block, f, best, take)


def losses(predictions, answer):
    # Expected squared error of a single draw, including a half-and-half answer.
    return predictions**2 + answer*(1-2*predictions)


def confidence(index, predictions, answer):
    bins = []
    for name, p in zip(model.METHODS, predictions, strict=True):
        certainty = np.maximum(p, 1-p)
        correct = np.where(p > .5, answer, np.where(p < .5, 1-answer, .5))
        group = np.searchsorted([.6, .7, .8, .9], certainty, side="right")
        for j in range(5):
            use = group == j
            bins.append(dict(case=index, method=name, lower=50+10*j, n=int(use.sum()),
                             expected=float(certainty[use].sum()), correct=float(correct[use].sum())))
    return bins


def evaluate(index, scenario, rep, calls, block, f, baseline, truth=None, states=None):
    best, take, info = masks(calls, block)
    require((best, info) == baseline, "Control changed eligibility")
    row = dict(case=index, scenario=scenario, replicate=rep, n=info["n"])
    tx, probability = infer(calls, block, f, best, take)
    require(np.all((tx >= 0) & (tx <= 1)), "Invalid transmission")
    predictions = model.child_draw(tx, f[take])
    answer = calls[0, take]/2.
    loss = losses(predictions, answer)
    for name, value in zip(model.METHODS, loss.mean(axis=1), strict=True):
        row[name] = float(value)
    bins = []
    if truth is None:
        bins = confidence(index, predictions, answer)
    else:
        for name, value in zip(model.METHODS, losses(tx, truth[take]).mean(axis=1), strict=True):
            row["tx_"+name] = float(value)
        hidden = np.arange(8, 16)
        row["true_mass"] = float(probability[hidden, states[hidden]].mean())
        star = probability[hidden, model.STATES.index("star")].mean()
        triangle = probability[hidden, model.STATES.index("triangle")].mean()
        row.update(star=float(star), triangle=float(triangle))
    return row, bins


def family(job):
    i, case = job
    info, block, f, calls = panel.region(case, *DATA)
    best, take, criteria = masks(calls, block)
    census = dict(case=i, cohort=case["cohort"], family=case["family"], group=case["group"],
                  **info, **criteria)
    require(int(take.sum()) == info["covered"]-info["low_count"]-info["rare"], "Lost markers")
    if not criteria["supported"]:
        return census, [], [], []
    baseline = (best, criteria)
    observed, bins = evaluate(i, "historical", 0, calls, block, f, baseline)
    controls = []
    for scenario in SCENARIOS:
        for rep in range(REPEATS):
            simulated, truth, states = simulate(i, scenario, rep, block, f, calls == 3)
            row, _ = evaluate(i, scenario, rep, simulated, block, f, baseline, truth, states)
            controls.append(row)
    return census, [observed], bins, controls


def main():
    global DATA
    import summarize

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("plan", type=Path)
    cli.add_argument("panel", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--workers", type=int, required=True, choices=range(1, 17))
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    before = [file_info(ROOT / name) for name in SOURCES]
    cases, DATA, census = panel.load(args.plan, args.panel)
    jobs = list(enumerate(cases))
    with mp.get_context("fork").Pool(args.workers) as pool:
        results = pool.map(family, jobs, chunksize=1)
    require(before == [file_info(ROOT / name) for name in SOURCES], "Scoring files changed")
    (args.out / "binding.tsv").write_bytes(table(before + [file_info(args.plan)]))
    (args.out / "roster.tsv").write_bytes(table([census]))
    availability, historical, calibration, controls = zip(*results)
    records = dict(availability=list(availability), historical=sum(historical, []),
                   calibration=sum(calibration, []), controls=sum(controls, []))
    archives = []
    for name, data in records.items():
        path = args.out / (name + ".tsv.gz")
        # Exclude local names and timestamps from compressed output.
        with path.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
            z.write(table(data) if data else b"")
        archives.append(file_info(path))
    (args.out / "archives.tsv").write_bytes(table(archives))
    summarize.write(args.out, args.out)


if __name__ == "__main__":
    main()
