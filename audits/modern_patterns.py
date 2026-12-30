"""Freeze modern pattern definitions without loading the historical cohort."""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.adapters import phase3
from pattern_atlas.builders.inputs import GRID
from pattern_atlas.models.constellations import control_range, exchange, local_states, mean_links, select_groups
from pattern_atlas.models.sampling import deterministic_seed

DESIGN = Path(__file__).with_name("MODERN_BACKWARD_DESIGN.md")
TRIALS = 99


def partition(populations, names):
    labels = np.array([populations[n] for n in names])
    ranks = np.empty(len(names), int)
    for pop in np.unique(labels):
        ix = sorted(np.flatnonzero(labels == pop), key=lambda i: deterministic_seed("modern|" + names[i]))
        ranks[ix] = np.arange(len(ix)) % 5
    return labels, ranks == 0, (ranks == 1) | (ranks == 2), ranks >= 3


def templates(chrom, cm, gt, fit):
    best = {}
    for start, ix, state, frequencies, r in local_states(cm, gt, fit):
        if r < .60 or min(frequencies) < .10 or max(frequencies) > .60:
            continue
        band = min(2, max(0, int((start - cm[0]) * 3 / (cm[-1] - cm[0]))))
        if band not in best or r > best[band][0]:
            best[band] = r, ix, state, frequencies, start
    if not best:
        print("No eligible windows on chromosome", chrom)
    return [best[b] for b in sorted(best)]


def run(args):
    start = time.monotonic()
    populations, names = phase3.donors(args.public, args.manifest)
    labels, fit, select, validate = partition(populations, names)
    grid = phase3.marker_grid(args.marker_file, GRID)
    records, left, right, both, aligned = [], [], [], [], []
    for chrom in range(1, 23):
        pos, cm, cols, gt = phase3.chromosome(args.public, chrom, grid[chrom], populations, names)
        aligned.append(len(cols))
        for r, ix, state, freq, begin in templates(chrom, cm, gt, fit):
            matches = gt[ix] == state[:, None, None]
            left.append(matches[:4, select].all(axis=0).sum(axis=1))
            right.append(matches[4:, validate].all(axis=0).sum(axis=1))
            both.append(matches[:, validate].all(axis=0).any(axis=1))
            alleles = "".join(grid[chrom][bp][2 - bit] for bp, bit in zip(pos[ix], state, strict=True))
            records.append(dict(chrom=chrom, start_cm=begin, positions=pos[ix].tolist(), cols=cols[ix].tolist(),
                                first_allele=state.tolist(), sequence=alleles, frequencies=freq, coupling=r))
    chroms = np.array([w["chrom"] for w in records])
    if len(set(chroms)) < 4:
        raise ValueError("Too few chromosomes for group discovery")
    x, y, z = map(np.column_stack, (left, right, both))
    chosen = select_groups(x, chroms, 3)
    controls = [[] for g in chosen]
    for i in range(TRIALS):
        rng = np.random.default_rng(deterministic_seed(f"modern-control|{i}"))
        a = exchange(x, chroms, labels[select], rng)
        b = exchange(y, chroms, labels[validate], rng)
        null = select_groups(a, chroms, 3)
        for rank, cell in enumerate(controls):
            cell.append(mean_links(b, null[rank]) if len(null) > rank else None)
    groups = []
    for rank, g in enumerate(chosen):
        held = mean_links(y, g)
        carriers = z[:, g].all(axis=1)
        counts = Counter(labels[validate][carriers].tolist())
        groups.append(dict(windows=g, discovery=mean_links(x, g), validation=held,
                           controls=control_range(held, controls[rank]),
                           complete=int(carriers.sum()), by_population=dict(counts)))
    report = dict(pins=dict(manifest=phase3.MANIFEST, grid=GRID, design=phase3.digest(DESIGN)),
                  sample={key: dict(Counter(labels[mask].tolist())) for key, mask in
                          (("fit", fit), ("select", select), ("validate", validate))},
                  aligned=aligned, windows=records, groups=groups, unfilled=3-len(chosen))
    with args.output.open("x") as stream:
        stream.write(canonical_json(report)+"\n")
    print(len(records), "windows,", len(groups), "groups in", round(time.monotonic()-start, 1), "seconds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("public", "manifest", "marker-file", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    run(parser.parse_args())
