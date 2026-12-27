"""Matched empirical transmission checks with chromosome-specific copy paths."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import argparse

import numpy as np

import paths as p
import transmission as old
from summarize import verify_seal

s = p.previous
METHODS = ("pilot", "window", "chromosome", "tracked")


def chromosome(source, i, c, arm, child, z):
    cm = z["cm"]
    windows = list(range(int(np.ceil(cm.min())), int(cm.max())-7, 8))
    data, outcomes = [], []
    for j, start in enumerate(windows):
        ix = slice(*np.searchsorted(cm, [start, start+8]))
        g, q, tv = z["g"][ix], z["q"][ix], z["tv"][ix]
        block = (cm[ix]-start).astype(int)
        seed = [66023, ("direct", "imputed", "modern").index(source), i, c, start, arm, child]
        rng = np.random.default_rng(seed)
        left, right = int(rng.integers(4)), int(rng.integers(4, 8))
        held = (block == left) | (block == right)
        dip = g[:, [arm, child]].T.copy()
        dip[1, held] = -1
        sibling = old.draw(g[:, 5-child], rng)[None, :]
        data.append((dip, sibling, q, block+8*j, ~held))
        truth, conflict = old.transmitted(g[:, child], g[:, 1-arm])
        eligible = held & (g[:, arm] == 1)
        key = dict(source=source, family=i, chrom=c, start=start, parent=arm, child=child,
                   hold_left=left, hold_right=right)
        outcomes.append((key, truth, eligible, conflict, tv))
    dip, obs, q, block, visible = [np.concatenate(a, axis=-1) for a in zip(*data)]
    base, _, copies = p.anchors([dip], q)
    emissions = p.emissions(obs, copies, q, block, visible, 8*len(windows))
    return emissions, (base, copies, obs, q, block), visible, outcomes


def assess(series):
    evidence, inputs, masks, outcomes = zip(*series)
    paths = p.assignments(evidence, 1, omit=True, controls=False)
    for i, (args, visible, outcomes_chr) in enumerate(zip(inputs, masks, outcomes)):
        pred = {k: p.reconstruct(*args, seq[i])[0] for k, seq in paths.items()}
        base, _, obs, q, block = args
        for j, (key, truth, eligible, conflict, tv) in enumerate(outcomes_chr):
            take = block//8 == j
            local = {name: val[take] for name, val in pred.items()}
            if take.any():
                pilot, _ = p.local.update(obs[:, take], base[0][:, take], q[take], p.ERROR,
                                          block[take] % 8, visible[take])
                local["pilot"] = p.local.copies(pilot)[0]
            for subset, mask in (("all", eligible), ("tv", eligible & tv)):
                good = mask & (truth >= 0)
                row = dict(**key, subset=subset, conflict=(mask & conflict).sum(), checked=good.sum())
                for m in METHODS:
                    row[m] = row[m+"_correct"] = "."
                    if good.any():
                        error = np.abs(local[m][good]-truth[good])
                        row[m] = format((error @ error) / len(error), ".12g")
                        row[m+"_correct"] = (error < .5).sum() + .5 * (error == .5).sum()
                yield row


def summary(rows):
    original = p.ROOT.parent/"calibration/evidence/family/transmissions.tsv"
    def key(r):
        return tuple(str(r[k]) for k in ("source", "family", "chrom", "start", "parent",
                                         "child", "hold_left", "hold_right", "subset"))
    archive = {key(r): r for r in s.read_rows(original)}
    for row in rows:
        ref = archive.pop(key(row))
        for col in ("conflict", "checked"):
            s.check(int(row[col]) == int(ref[col]), col)
        s.check(row["pilot"] == ref["joint"], "previous family result")
    s.check(not archive, "missing windows")
    for source, subset in product(("direct", "imputed", "modern"), ("all", "tv")):
        part = [r for r in rows if r["source"] == source and r["subset"] == subset]
        ok = [r for r in part if int(r["checked"])]
        n = sum(int(r["checked"]) for r in ok)
        for m in METHODS:
            correct = sum(float(r[m+"_correct"]) for r in ok)
            yield dict(source=source, subset=subset, method=m, windows=len(part), usable=len(ok),
                       sites=n, conflict=sum(int(r["conflict"]) for r in part), correct=correct,
                       accuracy=format(correct/n, ".9g"),
                       brier=format(np.mean([float(r[m]) for r in ok]), ".9g"))


def run(panel, train, out):
    verify_seal(train)
    expected = p.validate_inputs(panel)
    grouped = defaultdict(list)
    for source, i, c, name in old.cases():
        grouped[source, i].append((c, name))
    rows = []
    for (source, i), files in grouped.items():
        arrays = [(c, s.load(panel, expected, name)) for c, name in files]
        for arm, child in product((0, 1), (2, 3)):
            series = [chromosome(source, i, c, arm, child, z) for c, z in arrays]
            rows.extend(assess(series))
    out.mkdir(parents=True, exist_ok=False)
    s.write(out/"windows.tsv", rows)
    s.write(out/"summary.tsv", list(summary(rows)))
    s.write(out/"binding.tsv", [dict(training=s.digest(train/"freeze.tsv"))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for k in ("panel", "train", "out"):
        parser.add_argument(k, type=Path)
    args = parser.parse_args()
    run(args.panel, args.train, args.out)
