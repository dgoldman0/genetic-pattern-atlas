"""Rebuild the prespecified decision and paired uncertainty from archived search rows."""
import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from metrics import curve, read_rows
from model import PREDICT, PRIMARY, SEARCH
from prepare import write

ERRORS = ("partial", "opposite", "background", "one_anchor")


def frac(n, d):
    return round(float(n / d), 8) if d else "."


def groups(rows):
    yield "all", "all", rows
    for key in ("size", "condition", "pop", "window"):
        for level in sorted({r[key] for r in rows}, key=lambda a: int(a) if a.isdigit() else a):
            yield key, level, [r for r in rows if r[key] == level]
    for k in ("3", "5", "10"):
        for condition in ("0", "1"):
            yield "size_condition", k + "_" + condition, [
                r for r in rows if r["size"] == k and r["condition"] == condition]


def nomination(row, name, limits):
    v = row[name + "_score"]
    if v == "." or float(v) < limits[name]:
        return "abstain"
    return row[name + "_label"]


def measures(rows, limits):
    performance, loss, errors, changes = [], [], [], []
    for group, level, subset in groups(rows):
        key = dict(group=group, level=level)
        pos = [r for r in subset if r["scenario"] == "full"]
        for method in SEARCH:
            decisions = [nomination(r, method, limits) for r in subset]
            hist = Counter(decisions)
            n = len(subset) - hist["abstain"]
            correct = hist["true"]
            performance.append(dict(**key, method=method, searches=len(subset), targets=len(pos),
                                    calls=n, abstentions=hist["abstain"], correct=correct,
                                    wrong=n-correct, recovery=frac(correct, len(pos)),
                                    false_fraction=frac(n-correct, n),
                                    **{x: hist[x] for x in ERRORS}))
            if group == "all":
                for scenario in ("full", "absent", "broken"):
                    events = Counter(value for r, value in zip(subset, decisions)
                                     if r["scenario"] == scenario)
                    errors.append(dict(method=method, scenario=scenario, searches=sum(events.values()),
                                       correct=events["true"], abstain=events["abstain"],
                                       **{x: events[x] for x in ERRORS}))
        for metric in ("loss", "gap", "rare"):
            obs = [r for r in pos if int(r[metric + "_sites"]) > 0]
            for method in PREDICT:
                total = sum(float(r[method + "_" + metric]) for r in obs)
                sites = sum(int(r[metric + "_sites"]) for r in obs)
                loss.append(dict(**key, subset=metric, method=method, trials=len(obs),
                                 markers=sites, brier=frac(total, len(obs))))
        for method in (*PRIMARY[1:], "either_pair"):
            names = ("pair_max", "pair_sum") if method == "either_pair" else (method,)
            cells = Counter((nomination(r, "joint", limits) == "true",
                             any(nomination(r, x, limits) == "true" for x in names)) for r in pos)
            changes.append(dict(**key, comparison=method, targets=len(pos), both=cells[True, True],
                                joint_only=cells[True, False], other_only=cells[False, True],
                                neither=cells[False, False]))
    return performance, loss, errors, changes


def envelope(rows):
    n = sum(r["scenario"] == "full" for r in rows)
    out = []
    for name in SEARCH:
        value, count, correct = curve(rows, name)
        out.append(dict(method=name, retrospective_threshold=value, calls=count, correct=correct,
                        wrong=count-correct, recovery=frac(correct, n),
                        false_fraction=frac(count-correct, count)))
    return out


def decision(rows, limits, curves):
    pos = [r for r in rows if r["scenario"] == "full"]
    scores = {m: sum(float(r[m + "_loss"]) for r in pos)/len(pos) for m in PREDICT}
    loss_ref = min(PREDICT[1:], key=scores.get)
    reduction = 1 - scores["joint"]/scores[loss_ref]
    best = max((r for r in curves if r["method"] in PRIMARY[1:]), key=lambda r: r["correct"])
    calls = Counter(nomination(r, "joint", limits) for r in rows)
    n = len(rows) - calls["abstain"]
    right = calls["true"]
    gap = right - best["correct"]
    passed = (reduction >= .1, 10 * gap >= len(pos), n > 0 and 20 * (n-right) <= n)
    return dict(loss_baseline=loss_ref, loss_reduction=round(reduction, 8),
                recovery_baseline=best["method"], baseline_hits=best["correct"], joint_hits=right,
                targets=len(pos), recovery_gain=frac(gap, len(pos)), calls=n, false_calls=n-right,
                false_fraction=frac(n-right, n), loss_pass=int(passed[0]),
                recovery_pass=int(passed[1]), false_pass=int(passed[2]), advance=int(all(passed)))


def bootstrap(rows, limits):
    """Resample population/window pairs together and recompute the best baseline in each draw."""
    index = {k: i for i, k in enumerate(sorted({(r["pop"], r["window"]) for r in rows}))}
    cluster = np.array([index[r["pop"], r["window"]] for r in rows])
    m = len(index)
    rng = np.random.default_rng(27122027)
    w = rng.multinomial(m, np.full(m, 1/m), size=2000).astype(np.int32)
    def total(vec):
        return w @ np.bincount(cluster, weights=vec, minlength=m)
    pos = total([r["scenario"] == "full" for r in rows])
    loss = np.stack([total([float(r[name + "_loss"]) if r["scenario"] == "full" else 0.
                            for r in rows]) / pos for name in PREDICT])
    label = [nomination(r, "joint", limits) for r in rows]
    hits = total([x == "true" for x in label])
    calls = total([x != "abstain" for x in label])
    best = np.zeros(len(w))
    for name in PRIMARY[1:]:
        keep = [i for i, r in enumerate(rows) if r[name + "_score"] != "."]
        if not keep:
            continue
        order = sorted(keep, key=lambda i: -float(rows[i][name + "_score"]))
        scores = [float(rows[i][name + "_score"]) for i in order]
        end = np.r_[np.diff(scores) != 0, True]
        correct = np.array([rows[i][name + "_label"] == "true" for i in order])
        for start in range(0, len(w), 32):
            part = slice(start, start+32)
            weights = w[part][:, cluster[order]]
            n = weights.cumsum(axis=1, dtype=np.int32)[:, end]
            tp = (weights * correct).cumsum(axis=1, dtype=np.int32)[:, end]
            attainable = np.where(20 * (n-tp) <= n, tp, 0).max(axis=1)
            best[part] = np.maximum(best[part], attainable)
    series = dict(loss_reduction=1-loss[0]/loss[1:].min(axis=0), recovery=hits/pos,
                  recovery_gain=(hits-best)/pos,
                  false_fraction=np.divide(calls-hits, calls, out=np.full(len(w), np.nan), where=calls>0))
    out = []
    for name, values in series.items():
        valid = values[np.isfinite(values)]
        ends = np.quantile(valid, [.025, .975]).round(7) if len(valid) else [".", "."]
        out.append(dict(metric=name, clusters=m, resamples=len(valid), low=ends[0], high=ends[1]))
    return out


def build(evidence, out):
    rows = list(read_rows(evidence / "test/searches.tsv.gz"))
    limits = {r["method"]: float(r["threshold"]) if r["threshold"] != "." else float("inf")
              for r in read_rows(evidence / "fit/cutoffs.tsv")}
    performance, loss, errors, changes = measures(rows, limits)
    curves = envelope(rows)
    out.mkdir(parents=True, exist_ok=False)
    for name, values in (("performance", performance), ("predictions", loss), ("errors", errors),
                         ("paired", changes), ("curves", curves), ("uncertainty", bootstrap(rows, limits)),
                         ("decision", [decision(rows, limits, curves)])):
        write(out / (name + ".tsv"), values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    build(args.evidence, args.out)
