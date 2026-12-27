"""Post-test comparisons at equal review budgets and conditional uncertainty in errors."""
from pathlib import Path
import argparse

import numpy as np

import summarize as stats

s = stats.s


def fixed_budget(value, label, n):
    """Split ties uniformly at the last review slot. No use of labels for ordering."""
    limit = np.partition(value.ravel(), -n)[-n]
    s.check(np.isfinite(limit), "not enough scores for budget")
    above, tied = value > limit, value == limit
    share = (n-above.sum())/tied.sum()
    return (above & label).sum() + share*(tied & label).sum()


def report(test, train):
    limits = {r["method"]: float(r["threshold"]) if r["threshold"] != "." else np.inf
              for r in s.read_rows(train/"cutoffs.tsv")}
    draws = stats.bootstrap()
    for regime, length, scores in stats.scores(test, True):
        for j, method in enumerate(stats.sim.METHODS):
            values = scores[..., j, :]
            called = values >= limits[method]
            true = length == 8
            n = called.sum(axis=(1, 2, 3))
            wrong = (called & ~true).sum(axis=(1, 2, 3))
            lo = hi = "."
            if n.sum():
                denominator = n[draws].sum(axis=1)
                keep = denominator > 0
                rates = wrong[draws].sum(axis=1)[keep] / denominator[keep]
                lo, hi = map(stats.f, np.quantile(rates, [.025, .975]))
            for cap in (1000, 2000, 3000):
                useful = fixed_budget(values, true, cap)
                yield dict(regime=regime, method=method, frozen_false_low=lo, frozen_false_high=hi,
                           reviews=cap, correct=round(useful, 6), proportion=stats.f(useful/cap))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for k in ("test", "train", "out"):
        parser.add_argument(k, type=Path)
    args = parser.parse_args()
    s.write(args.out, list(report(args.test, args.train)))
