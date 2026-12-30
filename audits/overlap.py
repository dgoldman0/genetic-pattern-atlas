"""Search for two simultaneous groups using the fixed design in OVERLAP_DESIGN.md."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import time

import numpy as np

from pattern_atlas.models import association_graph, overlap
from pattern_atlas.research import simulation as sim
from pattern_atlas.research.overlap import CALIBRATION_SHA256, CONTROLS, COUNTS, DIRECTIONS, EVALUATION, levels

DESIGN = Path(__file__).with_name("OVERLAP_DESIGN.md")
DIGEST = sha256(DESIGN.read_bytes()).hexdigest()


def latent(case, h, classes, u, extra):
    """Only the generating law sees active groups, period labels and latent roles."""
    direction, _, variant = case.partition("_")
    if direction in DIRECTIONS:
        v = u.copy()
        if variant == "uneven":
            v[:, 16] = u[:, 16] >= .80
        elif variant == "equal":
            v[:, 12] = u[:, 12] >= .84
        elif variant:
            raise ValueError(case)
        return sim.latent(direction, h, classes, v)
    if case == "replacement":
        return sim.latent(case, h, classes, u)
    if case not in (*CONTROLS, "graded"):
        raise ValueError(case)

    # Inactive positions retain independent Bernoulli draws of the same frequency.
    x = u[:, :12].copy()
    def couple(cols, draws, common=.48, paired=.36, active=True):
        all_together = (draws[:, 0] < common) & active
        by_pair = ~all_together & (draws[:, 0] < common+paired) & active
        for i, j in enumerate(cols):
            x[all_together, j] = draws[all_together, 1]
            x[by_pair, j] = draws[by_pair, 2+i//2]

    base = u[:, [12, 13, 17, 18, 19]]
    if case in ("quartet", "quartet_pair", "disjoint"):
        couple(sim.CORE, base)
        if case == "quartet_pair":
            couple((4, 5), extra, .42, 0.)
        if case == "disjoint":
            couple((4, 5, 6, 7), extra)
    elif case == "pairs":
        for j, rate in enumerate((.84, .42, .42)):
            couple((2*j, 2*j+1), extra[:, 3*j:3*j+3], rate, 0.)
    elif case == "whole":
        couple(sim.WHOLE, base)
    elif case == "diffuse":
        couple(sim.WHOLE, base, .24, .18)
    elif case == "succession":
        couple(sim.DAUGHTERS[0], base, active=h < 2)
        couple(sim.DAUGHTERS[1], base, active=h >= 2)
    elif case == "graded":
        couple(sim.WHOLE, base)
        for j in (0, 1):
            inactive = extra[:, j] >= .5
            cols = slice(2+2*j, 4+2*j)
            x[inactive, cols] = u[inactive, cols]
    return x < .25


def analyze(blocks, cutoff, catalog, names):
    """Apply both searches without any simulated assignments or hidden event dates."""
    groups, events = association_graph.reconstruct(blocks)
    trials = [overlap.search(b) for b in blocks]
    for g, r in zip(groups, trials, strict=True):
        a, b = r["passed"]
        edges = [overlap.PAIRS[k] for k in sorted(set(a).intersection(b))]
        if association_graph.maximal_groups(edges) != g:
            raise ValueError("Edge diagnostics diverged from frozen search")
    sim.validate_graph(catalog, names, groups, events, DESIGN.name, DIGEST)
    result = dict(sizes=[[len(d), len(h)] for d, h in blocks], trials=trials,
                  original=dict(groups=groups, events=events))
    if cutoff is not None:
        added = [overlap.supplement(g, r, cutoff) for g, r in zip(groups, trials, strict=True)]
        changes = association_graph.transitions(added, blocks)
        sim.validate_graph(catalog, names, added, changes, DESIGN.name, DIGEST)
        result["joint"] = dict(groups=added, events=changes)
    return result


def simulate(item):
    stage, number = item
    (cohort, banks, catalog), cases, cutoff = STATE
    seed = f"overlap|{stage}|{number}"
    bank_id = 0 if stage == "calibration" else 1+number % 4
    bank, mask, projections = banks[bank_id]
    perm, h, _, classes, biased, u, calls, panels = sim.paired_draws(cohort, bank, mask, seed)
    extra = sim.seeded(seed+"|controls").random((len(h), 9))
    names = [w["name"] for w in bank]
    chroms = np.array([w["chrom"] for w in bank])
    train = cohort.train
    records = []
    for case in cases:
        states = latent(case, h, classes, u, extra)[:, np.argsort(perm)].astype(np.int8)
        cov, obs = sim.observe(cohort, classes, projections, states, calls, panels)
        comparisons = {}
        for level in levels(case):
            horizon = h if level in ("carriers", "complete", "sparse") else cohort.horizon
            keep = biased if level == "biased" else np.ones(len(h), bool)
            panel = obs.get(level, obs["sparse"])
            blocks = []
            for t in range(5):
                rows = np.flatnonzero(keep & (horizon == t))
                values = sim.scaled(panel, train, chroms, cov["current"], "current", rows, np.arange(12))
                z = values.T.astype(float)
                blocks.append((z[train[rows]], z[~train[rows]]))
            comparisons[level] = analyze(blocks, cutoff, catalog, names)
        records.append(dict(case=case, replicate=number, bank=bank_id, assignment=perm.tolist(),
                            results=comparisons))
    return records


def run(args):
    global STATE
    start = time.monotonic()
    if (args.stage == "evaluation") != (args.calibration is not None):
        raise ValueError("Supply the frozen calibration summary only for evaluation")
    args.out_dir.mkdir(parents=True, exist_ok=False)
    data, info = sim.prepare(args, DIGEST)
    cases, cutoff, source = CONTROLS, None, None
    if args.calibration:
        raw = args.calibration.read_bytes()
        if sha256(raw).hexdigest() != CALIBRATION_SHA256:
            raise ValueError("Frozen calibration digest mismatch")
        calibration = json.loads(raw)
        if calibration["stage"] != "calibration" or calibration["inputs"] != info:
            raise ValueError("Calibration does not match inputs")
        cutoff, source = calibration["cutoff"], sha256(raw).hexdigest()
        cases = EVALUATION
    overlap.candidates()
    STATE = data, cases, cutoff
    sim.write_trials(args, info, start, COUNTS[args.stage], simulate, cases,
                     threshold=cutoff, calibration_sha256=source)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("store", "panel-dir", "release-dir", "out-dir"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--stage", choices=tuple(COUNTS), required=True)
    parser.add_argument("--calibration", type=Path)
    run(parser.parse_args())
