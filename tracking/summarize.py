"""Freeze cutoffs, audit paired observations, and summarize entire simulated networks."""
import argparse
import csv
import gzip
from pathlib import Path

import numpy as np

import simulate as sim

s = sim.s
check, digest, write = s.check, s.digest, s.write
ROOT = Path(__file__).resolve().parent


def f(x):
    return format(x, ".9g") if np.isfinite(x) else "."


def divide(a, b):
    return a/b if b else np.nan


def networks(test):
    return [(pop, i) for pop in (s.TEST if test else s.FIT) for i in range(sim.N)]


def scores(folder, test):
    """Read the retained people, including substitutions. Preserve group order."""
    names = networks(test)
    regimes = sim.REGIMES if test else sim.REGIMES[:1]
    shape = (len(names), len(regimes), 22, 3, 23)
    truth = np.empty((*shape, 3), np.int8)
    use = np.empty(shape, bool)
    data = np.empty((*shape, len(sim.METHODS), 3))
    files = list(s.read_rows(folder/"archives.tsv"))
    check(len(files) == len(names), "network count")
    for i, ((pop, rep), file) in enumerate(zip(names, files)):
        path = folder/f"{pop}{rep}.tsv.gz"
        check(path.name == file["file"] and digest(path) == file["sha256"], path)
        with gzip.open(path, "rt") as stream:
            rows = csv.reader(stream, delimiter="\t")
            check(next(rows)[8:] == list(sim.METHODS), "method order")
            values = []
            for j, row in enumerate(rows):
                rg, c, w, n = np.unravel_index(j, shape[1:])
                if n == w == 0:
                    start = int(row[4])
                check(row[:6] == [pop, str(rep), regimes[rg], str(c+1), str(start+8*w), str(n)],
                      "missing or reordered window")
                check(row[6] in (("both", "ordinary") if n < 20 else ("stress",)), "candidate")
                use[i, rg, c, w, n] = row[6] != "ordinary"
                truth[i, rg, c, w, n] = list(map(int, row[7]))
                values.append(",".join(row[8:]))
            check(len(values) == np.prod(shape[1:]), "missing candidates")
            text = ("," + ",".join(values) + ",").replace(",.,", ",-inf,").replace(",.,", ",-inf,")
            data[i] = np.fromstring(text[1:-1], sep=",").reshape(data.shape[1:])
    check((truth <= 8).all() and (truth >= 0).all(), "transmission counts")
    check((use.sum(axis=-1) == 20).all() and not truth[~use].any(), "ordinary controls")
    check((truth[..., 20:, :].sum(axis=-1) == 7).all(), "terminal traps")
    check((np.isneginf(data) | np.isfinite(data)).all(), "nonfinite score")
    for r, regime in enumerate(regimes):
        for stress in ([False, True] if test and not r else [False]):
            keep = use[:, r] if stress else np.broadcast_to(np.arange(23) < 20, use[:, r].shape)
            t = truth[:, r][keep].reshape(len(names), 66, 20, 3)
            v = data[:, r][keep].reshape(len(names), 66, 20, len(sim.METHODS), 3)
            yield "edge" if stress else regime, t, v


def cutoff(values, target):
    ok = np.isfinite(values)
    order = np.argsort(-values[ok], kind="stable")
    x = values[ok][order]
    if not len(x):
        return np.inf, 0, 0
    bad = (~target[ok][order]).cumsum()
    n = np.arange(1, len(x)+1)
    take = np.flatnonzero(np.r_[x[1:] != x[:-1], True] & (n >= 100) & (25*(bad+1) <= n+1))
    if not len(take):
        return np.inf, 0, 0
    j = take[-1]
    return x[j], n[j], bad[j]


def thresholds(train, out=None):
    (_, t, values), = scores(train, False)
    rows = []
    for i, name in enumerate(sim.METHODS):
        limit, n, bad = cutoff(values[..., i, :], t == 8)
        rows.append(dict(method=name, threshold=repr(float(limit)) if n else ".",
                         calls=n, wrong=bad))
    write((out or train)/"cutoffs.tsv", rows)


def frozen(train):
    sources = ["paths.py", "simulate.py", "summarize.py", "DESIGN.md", "families.py", "registry.py"]
    files = [ROOT/name for name in sources]
    files += [ROOT.parent/"calibration"/name for name in
              ("inputs.tsv", "evidence/panel/arrays.tsv", "survey.py", "transmission.py", "panels.py")]
    files += [ROOT.parent/"benchmark/model.py"]
    rows = [dict(input=str(path.relative_to(ROOT.parent)), sha256=digest(path)) for path in files]
    for name in ("archives.tsv", "metrics.tsv", "cutoffs.tsv"):
        rows.append(dict(input="train/"+name, sha256=digest(train/name)))
    return rows


def seal(train):
    write(train/"freeze.tsv", frozen(train))


def verify_seal(train):
    check(list(s.read_rows(train/"freeze.tsv")) == frozen(train), "training freeze")


def bootstrap():
    rng = np.random.default_rng(90271)
    draws = rng.integers(sim.N, size=(2000, len(s.TEST), sim.N))
    return (draws + sim.N*np.arange(len(s.TEST))[None, :, None]).reshape(2000, -1)


def summarize(train, test, out):
    verify_seal(train)
    binding, = s.read_rows(test/"binding.tsv")
    check(binding["training"] == digest(train/"freeze.tsv"), "test binding")
    limits = {r["method"]: float(r["threshold"]) if r["threshold"] != "." else np.inf
              for r in s.read_rows(train/"cutoffs.tsv")}
    out.mkdir(parents=True, exist_ok=False)
    draws = bootstrap()
    performance, comparisons, decisions, by_pop = [], [], [], []
    for regime, truth, scores_by_method in scores(test, True):
        target = truth == 8
        double = target.sum(axis=-1) == 2
        positive = target.any(axis=2)
        trials = target.sum(axis=(1, 2, 3))
        calls, valid = {}, {}
        for i, name in enumerate(sim.METHODS):
            score = scores_by_method[..., i, :]
            called = calls[name] = score >= limits[name]
            correct = (target & called).sum()
            wrong = called.sum() - correct
            best = (score == score.max(axis=2, keepdims=True)) & np.isfinite(score)
            unique = best.sum(axis=2) == 1
            first = (unique & (best & target).any(axis=2)).sum()
            recall = divide(correct, target.sum())
            rate = divide(wrong, called.sum())
            valid[name] = bool(rate <= .05)
            both = (double & ((target & called).sum(axis=-1) == 2)).sum()
            given = np.isfinite(score)
            performance.append(dict(regime=regime, method=name, candidates=target.size,
                eligible=given.sum(), positives=target.sum(), windows=positive.size,
                empty=(~positive).sum(), false_windows=((~positive) & called.any(axis=2)).sum(),
                first=first, first_rate=f(divide(first, positive.sum())), calls=called.sum(),
                correct=correct, wrong=wrong, seven=(called & (truth == 7)).sum(),
                recall=f(recall), false_fraction=f(rate), double=double.sum(), both=both,
                qualified=int(valid[name])))
            for j, pop in enumerate(s.TEST):
                a = slice(j*sim.N, (j+1)*sim.N)
                by_pop.append(dict(regime=regime, method=name, pop=pop,
                    targets=target[a].sum(), calls=called[a].sum(),
                    correct=(target[a] & called[a]).sum()))
        for name in sim.METHODS:
            if name == "tracked":
                continue
            gain = (calls["tracked"] & ~calls[name] & target).sum(axis=(1, 2, 3))
            loss = (~calls["tracked"] & calls[name] & target).sum(axis=(1, 2, 3))
            delta = (gain-loss).sum()/trials.sum()
            boot = (gain-loss)[draws].sum(axis=1)/trials[draws].sum(axis=1)
            lo, hi = np.quantile(boot, [.025, .975])
            comparisons.append(dict(regime=regime, outcome="recall", baseline=name,
                gained=gain.sum(), lost=loss.sum(), improvement=f(delta), low=f(lo), high=f(hi)))
            if regime == "recurrent" and name in ("pilot", "chromosome"):
                ok = valid["tracked"] and valid[name]
                result = ("pass" if delta >= .1 and lo > 0 else "short") if ok else "unresolved"
                decisions.append(dict(outcome="recall", baseline=name, minimum=.1,
                                      improvement=f(delta), result=result))
    write(out/"search.tsv", performance)
    write(out/"populations.tsv", by_pop)
    results = []
    rows = list(s.read_rows(test/"metrics.tsv"))
    lookup = {(r["regime"], r["metric"], r["method"], r["pop"], int(r["rep"])):r for r in rows}
    check(len(rows) == len(lookup) == len(networks(True))*len(sim.REGIMES)*23, "metrics census")
    for regime in sim.REGIMES:
        for metric in ("gap", "all", "opposite", "dual"):
            acc = {}
            for name in sim.METHODS:
                if name == "new" or (metric == "dual" and name == "pilot"):
                    continue
                part = [lookup[regime, metric, name, pop, rep] for pop, rep in networks(True)]
                total = np.array([int(x["n"]) for x in part])
                good = np.array([float(x["correct"]) for x in part])
                mse = None
                if metric != "dual":
                    check(total.min() > 0, "empty prediction network")
                    mse = np.array([float(x["loss"]) for x in part]) / total
                acc[name] = (good, total) if mse is None else mse
                results.append(dict(regime=regime, outcome=metric, method=name,
                    observations=total.sum(), correct=good.sum(),
                    accuracy=f(divide(good.sum(), total.sum())),
                    brier="." if mse is None else f(mse.mean())))
            for name, base in acc.items():
                if name == "tracked":
                    continue
                if metric == "dual":
                    def fraction(val, indices):
                        hits, totals = val
                        return hits[indices].sum(axis=-1)/totals[indices].sum(axis=-1)
                    diff = fraction(acc["tracked"], draws) - fraction(base, draws)
                    delta = fraction(acc["tracked"], slice(None)) - fraction(base, slice(None))
                    need = {"chromosome": .10, "scrambled": .10}
                else:
                    diff = 1 - acc["tracked"][draws].sum(axis=1)/base[draws].sum(axis=1)
                    delta = 1 - acc["tracked"].mean()/base.mean()
                    need = {"pilot": .10, "chromosome": .05} if metric == "gap" else {}
                lo, hi = np.quantile(diff, [.025, .975])
                comparisons.append(dict(regime=regime, outcome=metric, baseline=name,
                    gained=".", lost=".", improvement=f(delta), low=f(lo), high=f(hi)))
                if regime == "recurrent" and name in need:
                    ok = delta >= need[name] and (metric == "dual" or lo > 0)
                    decisions.append(dict(outcome=metric, baseline=name, minimum=need[name],
                                          improvement=f(delta), result="pass" if ok else "short"))
    write(out/"prediction.tsv", results)
    write(out/"comparisons.tsv", comparisons)
    write(out/"decisions.tsv", decisions)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("train", "test", "out"):
        ap.add_argument(k, type=Path)
    args = ap.parse_args()
    summarize(args.train, args.test, args.out)
