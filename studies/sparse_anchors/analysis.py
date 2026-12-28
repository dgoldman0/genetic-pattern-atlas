"""Apply only frozen calibration cutoffs. All gains are differences of proportions."""
import argparse
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
from trials import COVERAGES, SIZES, model, read_rows, write

CORE = ("seed", "pooled", "joint", "rewired")
CONTRASTS = (("network", "joint", "seed"), ("weighting", "joint", "pooled"),
             ("pooling", "pooled", "seed"), ("links", "joint", "rewired"))
SCENARIOS = ("full", "absent", "broken")
ERRORS = ("partial", "opposite", "background", "one_anchor")


def fraction(num, den):
    return round(float(num / den), 8) if den else "."


def endpoints(rows, cutoffs):
    limits = {(int(r["anchor_pct"]), r["method"]): float(r["threshold"])
              if r["threshold"] != "." else float("inf") for r in cutoffs}
    for r in rows:
        for method in model.SEARCH:
            score = r[method + "_score"]
            call = score != "." and float(score) >= limits[int(r["anchor_pct"]), method]
            r[method] = r[method + "_label"] if call else "abstain"


def groups(rows):
    main = [r for r in rows if int(r["size"]) in SIZES]
    primary = [r for r in main if r["anchor_pct"] != "65"]
    yield "primary", "all", primary
    for pct in COVERAGES:
        yield "coverage", str(pct), [r for r in main if int(r["anchor_pct"]) == pct]
    for name in ("size", "pop", "window"):
        for level in sorted({r[name] for r in primary}, key=lambda x: int(x) if x.isdigit() else x):
            yield name, level, [r for r in primary if r[name] == level]
    for k, pct in product((3, *SIZES), COVERAGES):
        yield "size_coverage", f"{k}_{pct}", [
            r for r in rows if int(r["size"]) == k and int(r["anchor_pct"]) == pct]


def score(subset, pos, method):
    counts = Counter(r[method] for r in subset)
    calls = len(subset) - counts["abstain"]
    right = counts["true"]
    incorrect = calls - right
    top = sum(r[method + "_label"] == "true" for r in pos)
    return dict(method=method, views=len(subset), targets=len(pos), first=top,
                top_rate=fraction(top, len(pos)), abstentions=counts["abstain"],
                calls=calls, correct=right, wrong=incorrect, recovery=fraction(right, len(pos)),
                false_fraction=fraction(incorrect, calls),
                qualified=int(calls > 0 and 20 * incorrect <= calls),
                **{name: counts[name] for name in ERRORS})


def contrast(pos, perf, name, method, baseline):
    cells = Counter((r[method] == "true", r[baseline] == "true") for r in pos)
    added, lost = cells[True, False], cells[False, True]
    a, b = perf[method], perf[baseline]
    if not a["calls"] or not b["calls"]:
        result = "unsupported"
    elif not (a["qualified"] and b["qualified"]):
        result = "over_error_limit"
    elif 10 * (added - lost) >= len(pos):
        result = "met"
    else:
        result = "below_ten_points"
    return dict(comparison=name, method=method, baseline=baseline, targets=len(pos),
                both=cells[True, True], gained=added, lost=lost, neither=cells[False, False],
                net=added-lost, recovery_gain=fraction(added-lost, len(pos)),
                method_calls=a["calls"], method_wrong=a["wrong"],
                baseline_calls=b["calls"], baseline_wrong=b["wrong"], result=result)


def controls(subset, method, tables):
    events = {s: Counter(r[method] for r in subset if r["scenario"] == s) for s in SCENARIOS}
    counts = {}
    for s, hist in events.items():
        n = sum(hist.values())
        calls = n - hist["abstain"]
        counts[s] = calls
        tables["errors"].append(dict(method=method, scenario=s, views=n, calls=calls,
                                     correct=hist["true"], abstentions=hist["abstain"],
                                     **{x: hist[x] for x in ERRORS}))
    # Full and combined control views are equally numerous by construction.
    good = events["full"]["true"]
    if not (sum(events["absent"].values()) == sum(events["broken"].values()) ==
            sum(events["full"].values()) / 2):
        raise ValueError("unequal mixture")
    for pct in (50, 10, 5):
        n = pct * counts["full"] + (100-pct) * (counts["absent"] + counts["broken"])
        tables["mixtures"].append(dict(method=method, target_pct=pct,
                                       false_fraction=fraction(n-pct*good, n)))


def predictions(pos, key, tables):
    for metric in ("loss", "gap", "rare"):
        obs = [r for r in pos if int(r[metric + "_sites"])]
        sites = sum(int(r[metric + "_sites"]) for r in obs)
        sums = {m: sum(float(r[m + "_" + metric]) for r in obs) for m in model.PREDICT}
        for m, total in sums.items():
            tables["predictions"].append(dict(**key, method=m, subset=metric, views=len(obs),
                                              sites=sites, brier=fraction(total, len(obs))))
        tables["prediction_gain"].append(dict(**key, subset=metric, views=len(obs),
                                               reduction=fraction(sums["pooled"] - sums["joint"],
                                                                  sums["pooled"]),
                                               ten_percent=int(sums["pooled"] > 0 and
                                                               sums["joint"] <= .9*sums["pooled"])))


def intervals(rows):
    """Resample each population/window with all its coverage views and methods together."""
    idx = {k: i for i, k in enumerate(sorted({(r["pop"], r["window"]) for r in rows}))}
    cluster = np.array([idx[r["pop"], r["window"]] for r in rows])
    m = len(idx)
    weights = np.random.default_rng(21122027).multinomial(m, np.full(m, 1/m), size=2000)

    def total(values):
        return weights @ np.bincount(cluster, weights=values, minlength=m)

    def ratio(a, b):
        return np.divide(a, b, out=np.full(len(b), np.nan), where=b > 0)

    positive = [r["scenario"] == "full" for r in rows]
    n = total(positive)
    series = {}
    for method in CORE:
        hits = total([r[method] == "true" for r in rows])
        calls = total([r[method] != "abstain" for r in rows])
        series[method + "_recovery"] = ratio(hits, n)
        series[method + "_false"] = ratio(calls-hits, calls)
    for name, method, baseline in CONTRASTS:
        series[name + "_gain"] = series[method + "_recovery"] - series[baseline + "_recovery"]
    for metric in ("loss", "gap"):
        def losses(method):
            key = method + "_" + metric
            return total([float(r[key]) if r[key] != "." else 0. for r in rows])
        series[metric + "_reduction"] = 1 - ratio(losses("joint"), losses("pooled"))
    for name, values in series.items():
        valid = values[np.isfinite(values)]
        lo, hi = np.quantile(valid, [.025, .975]).round(7) if len(valid) else (".", ".")
        yield dict(metric=name, clusters=m, resamples=len(valid), low=lo, high=hi)


def build(evidence, out):
    rows = list(read_rows(evidence / "test/searches.tsv.gz"))
    endpoints(rows, read_rows(evidence / "fit/cutoffs.tsv"))
    tables = {n: [] for n in ("performance", "predictions", "prediction_gain", "errors",
                              "paired", "mixtures", "uncertainty", "decision")}
    for group, level, subset in groups(rows):
        key = dict(group=group, level=level)
        pos = [r for r in subset if r["scenario"] == "full"]
        perf = {method: score(subset, pos, method) for method in model.SEARCH}
        tables["performance"].extend(dict(**key, **v) for v in perf.values())
        predictions(pos, key, tables)
        for comparison in CONTRASTS:
            c = contrast(pos, perf, *comparison)
            tables["paired"].append(dict(**key, **c))
            if group == "primary" and c["comparison"] in ("network", "weighting"):
                tables["decision"].append(c)
        if group == "primary":
            for method in model.SEARCH:
                controls(subset, method, tables)
        if group in ("primary", "coverage"):
            tables["uncertainty"].extend(dict(**key, **r) for r in intervals(subset))
    out.mkdir(parents=True, exist_ok=False)
    for name, table in tables.items():
        write(out / (name + ".tsv"), table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    build(args.evidence, args.out)
