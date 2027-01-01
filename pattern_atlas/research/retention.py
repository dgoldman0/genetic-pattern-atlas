"""Offline inference from interval histograms and paired link measurements."""
from __future__ import annotations

from bisect import bisect_right
from collections import Counter
from itertools import accumulate
import random
import statistics

DRAWS = 9999
SEED = 541306
ALPHA = 0.05 / 4


def holm(probabilities):
    """Step-down adjusted probabilities. None consumes a slot but stays unsupported."""
    result = [None] * len(probabilities)
    high = 0.0
    for rank, i in enumerate(sorted(range(len(result)), key=lambda j: (
            probabilities[j] is None, probabilities[j] if probabilities[j] is not None else 1))):
        if probabilities[i] is not None:
            high = max(high, (len(result) - rank) * probabilities[i])
            result[i] = min(1.0, high)
    return result


def _interval(sample):
    vals = sorted(sample)
    return [vals[int(q * len(vals))] for q in (0.025, 0.975)]


def _placements(rows, key, width, seed):
    """Draw once per target per replicate, preserving overlapping categories."""
    rng = random.Random(seed)
    observed = [0] * width
    expected = [0.0] * width
    hits = [[0] * DRAWS for _ in range(width)]
    sizes = []
    for row in rows:
        histogram = row[key + "_hist"]
        masks = [value for value, count in histogram]
        ends = list(accumulate(count for value, count in histogram))
        if not ends or ends[-1] < 5:
            continue
        sizes.append(ends[-1])
        for j in range(width):
            observed[j] += (row[key + "_mask"] >> j) & 1
            expected[j] += sum(c for mask, c in histogram if mask & (1 << j)) / ends[-1]
        for i in range(DRAWS):
            mask = masks[bisect_right(ends, rng.randrange(ends[-1]))]
            while mask:
                hits[(mask & -mask).bit_length() - 1][i] += 1
                mask &= mask - 1
    results = []
    for obs, exp, draws in zip(observed, expected, hits):
        p = (1 + sum(t >= obs for t in draws)) / (DRAWS + 1) if sizes else None
        results.append(dict(observed=obs, expected=exp, null95=_interval(draws) if sizes else None, p=p))
    return dict(n=len(sizes), omitted=len(rows)-len(sizes),
                controls=[min(sizes), statistics.median(sizes), max(sizes)] if sizes else []), results


def spatial(rows, roots):
    summaries = {}
    for label, subset in (("all", rows), ("novel", [r for r in rows if r["novel"]]),
                          ("ordinary", [r for r in rows if r["ordinary"]]),
                          ("novel_ordinary", [r for r in rows if r["ordinary"] and r["novel"]])):
        meta, (gene, exon) = _placements(subset, "location", 2, SEED)
        if label == "all":
            gene["decision"] = decision(meta["n"] >= 40, gene["observed"] - gene["expected"], gene["p"])
        summaries[label] = dict(**meta, gene=gene, exon=exon)
    meta, tests = _placements(rows, "path", len(roots), SEED + 1)
    for test, p in zip(tests, holm([t["p"] for t in tests])):
        test["holm"] = p
        test["decision"] = decision(meta["n"] >= 40, test["observed"] - test["expected"], p)
    summaries["pathways"] = dict(**meta, tests=dict(zip(roots, tests)))
    return summaries


def decision(supported, effect, probability):
    if not supported:
        return "unsupported"
    return "excess" if effect > 0 and probability <= ALPHA else "no_excess_detected"


def recurrence(links, threshold=0.15):
    """Count an invariant, well observed marker as a loss. Preserve low support."""
    if len(links) != 2:
        raise ValueError("A triple requires two links")
    if any(link["n"] < 100 for link in links):
        return None
    return int(all(link["sites"] >= 2 and link["joint"] >= 5 and
                   link["adjusted_r"] >= threshold for link in links))


def _outcomes(pairs, field="all", threshold=0.15):
    out = []
    for pair in pairs:
        x, y = pair["case"], pair["control"]
        a, b = recurrence(x[field], threshold), recurrence(y[field], threshold)
        if a is None or b is None:
            continue
        weak = [min(link["adjusted_r"] for link in r[field]) for r in (x, y)]
        out.append((x["chrom"], a, b, weak[0] - weak[1], bool(x["genes"]), x["path_mask"]))
    return out


def _summary(data):
    n = len(data)
    return dict(n=n, chromosomes=len({row[0] for row in data}),
                case=sum(r[1] for r in data), control=sum(r[2] for r in data),
                wins=sum(r[1] > r[2] for r in data), losses=sum(r[1] < r[2] for r in data),
                both=sum(r[1] * r[2] for r in data), neither=sum((1-r[1])*(1-r[2]) for r in data),
                difference=sum(r[1]-r[2] for r in data)/n if n else None,
                weak_r_difference=sum(r[3] for r in data)/n if n else None)


def _exchange(data, root=None):
    """Clustered sign exchange. Integer numerators retain exact ties."""
    totals = Counter()
    a = sum(bool(r[5] & root) for r in data) if root is not None else len(data)
    b = len(data) - a
    for ch, x, y, _, _, mask in data:
        totals[ch] += (x-y) * (1 if root is None else b if mask & root else -a)
    weights = list(totals.values())
    observed = sum(weights)
    rng = random.Random(SEED + 2)
    exceed = sum(sum(w if rng.getrandbits(1) else -w for w in weights) >= observed
                 for _ in range(DRAWS))
    return (exceed + 1) / (DRAWS + 1)


def _bootstrap(data):
    groups = {}
    for ch, x, y, *_ in data:
        g = groups.setdefault(ch, [0, 0])
        g[0] += x-y
        g[1] += 1
    blocks = list(groups.values())
    rng = random.Random(SEED + 3)
    draws = []
    for _ in range(DRAWS):
        sample = [rng.choice(blocks) for _ in blocks]
        draws.append(sum(a for a, _ in sample) / sum(b for _, b in sample))
    return _interval(draws)


def retention(pairs, roots):
    data = _outcomes(pairs)
    main = _summary(data)
    supported = main["n"] >= 20 and main["chromosomes"] >= 8
    main["p"] = _exchange(data) if supported else None
    main["bootstrap95"] = _bootstrap(data) if supported else None
    main["decision"] = decision(supported, main["difference"], main["p"])
    by_path = {}
    for j, key in enumerate(roots):
        bit = 1 << j
        a = _summary([r for r in data if r[5] & bit])
        b = _summary([r for r in data if not r[5] & bit])
        ok = supported and min(a["n"], b["n"]) >= 5 and a["chromosomes"] >= 3
        diff = (a["difference"] - b["difference"]) if min(a["n"], b["n"]) else None
        by_path[key] = dict(exposed=a["n"], chromosomes=a["chromosomes"], remaining=b["n"],
                            difference=diff, p=_exchange(data, bit) if ok else None)
    for test, p in zip(by_path.values(), holm([x["p"] for x in by_path.values()])):
        test["holm"] = p
        test["decision"] = decision(p is not None, test["difference"], p)
    return dict(matched=len(pairs), unevaluable=len(pairs)-len(data), primary=main, pathways=by_path,
                stricter_r=_summary(_outcomes(pairs, threshold=0.30)),
                west_eurasia=_summary(_outcomes(pairs, "west")),
                strict_african=_summary(_outcomes([p for p in pairs if p["control"]["strict"]])),
                gene=_summary([r for r in data if r[4]]), outside=_summary([r for r in data if not r[4]]),
                by_chromosome={str(c): _summary([r for r in data if r[0] == c])
                               for c in sorted({r[0] for r in data})})


def balance(pairs):
    result = {}
    if not pairs:
        return result
    for j, key in enumerate(("bp", "cm", "density", "mean", "peak", "call", "ld", "african")):
        diffs = [p["scaled_differences"][j] for p in pairs]
        result[key] = dict(case=statistics.mean(p["case"][key] for p in pairs),
                           control=statistics.mean(p["control"][key] for p in pairs),
                           max_abs_scaled=max(map(abs, diffs)), mean_abs_scaled=statistics.mean(map(abs, diffs)))
    return result


def recount(evidence):
    roots = sorted(evidence["roots"])
    return dict(spatial=spatial(evidence["intervals"], roots),
                retention=retention(evidence["pairs"], roots), balance=balance(evidence["pairs"]))
