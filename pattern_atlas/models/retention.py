"""Matched interval placement, discovery in one cohort and recurrence in another."""
from __future__ import annotations

from collections import defaultdict
import math

import numpy as np

from .markers import in_masked_region


def counts(bp, start, end):
    """Inclusive marker counts on a sorted map."""
    return np.searchsorted(bp, end, side="right") - np.searchsorted(bp, start)


def placements(chrom, bp, cm, start, end, exclude):
    """Return admissible starts with their genetic spans and observation opportunities."""
    if start >= end or np.any(np.diff(bp) < 0):
        raise ValueError("Expected a positive span on an ordered map")
    width = end - start

    def features(x):
        mid = x + width // 2
        return np.stack((np.interp(x + width, bp, cm) - np.interp(x, bp, cm),
                         counts(bp, x, x + width),
                         counts(bp, mid - 250000, mid + 250000)), axis=-1)

    target = features(start)
    others = features(bp)
    limits = np.maximum([0.05, 2, 5], 0.25 * target)
    keep = (bp + width <= bp[-1]) & (np.abs(others - target) <= limits).all(axis=1)
    for a, b in exclude:
        keep &= (bp > b) | (bp + width < a)
    candidates = np.flatnonzero(keep)
    indices = np.array([i for i in candidates if not in_masked_region(chrom, bp[i], bp[i] + width)], int)
    return bp[indices], target, others[indices]


def _pairs(draws, bp, cm, half):
    """Vectorize the two independent site-half tests over neighboring pairs."""
    halves = [np.ascontiguousarray(draws[:, h]) for h in (half, ~half)]
    for i, left in enumerate(bp):
        first = max(i + 1, int(np.searchsorted(bp, left + 1000)))
        stop = int(np.searchsorted(bp, left + 500000, side="right"))
        js = np.arange(first, stop)
        js = js[(cm[js] - cm[i] <= 0.5) & (cm[js] >= cm[i])]
        if not js.size:
            continue
        weak = np.full(len(js), np.inf)
        for d in halves:
            x, y = d[i], d[js]
            known = (x >= 0) & (y >= 0)
            n = known.sum(1)
            uv = ((x == 1) & (y == 1)).sum(1)
            u = ((x == 1) & known).sum(1)
            v = ((y == 1) & known).sum(1)
            var = u.astype(float) * v * (n - u) * (n - v)
            z = (uv * n - u * v) * np.sqrt(n / np.maximum(var, 1.0))
            ok = (n >= 50) & (uv >= 5) & (z >= 4.0)
            js, weak = js[ok], np.minimum(weak[ok], z[ok])
            if not js.size:
                break
        for j, strength in zip(js, weak):
            yield i, int(j), float(strength)


def nominate(chrom, bp, cm, draws, half, african, grid):
    """Build two-link triples from discovery data alone. Index zero is the shared marker."""
    neighbors = defaultdict(list)
    edges = 0
    for i, j, z in _pairs(draws, bp, cm, half):
        neighbors[i].append((-z, j))
        neighbors[j].append((-z, i))
        edges += 1
    triples = {}
    for i, links in neighbors.items():
        if len(links) < 2:
            continue
        (_, j), (minus_z, k) = sorted(links)[:2]
        key = tuple(sorted((i, j, k)))
        low, high = key[0], key[-1]
        start, end = int(bp[low]), int(bp[high])
        width, genetic = end - start, float(cm[high] - cm[low])
        if (width > 500000 or genetic > 0.5 or genetic < 0
                or in_masked_region(chrom, start, end)):
            continue
        selected = [i, j, k]
        d = draws[selected]
        freq = (d == 1).sum(1) / (d >= 0).sum(1)
        if freq.max() < 0.03:
            continue
        r = []
        for y in d[1:]:
            keep = (d[0] >= 0) & (y >= 0)
            r.append(np.corrcoef(d[0, keep], y[keep])[0, 1])
        mid = (start + end) // 2
        rec = dict(chrom=chrom, start=start, end=end, markers=[int(bp[t]) for t in selected],
                   priority=-minus_z, bp=width, cm=genetic, density=int(counts(grid, mid-250000, mid+250000)),
                   mean=float(freq.mean()), peak=float(freq.max()), call=float((d >= 0).mean()),
                   ld=float(np.mean(r)), african=float(african[selected].mean()),
                   strict=bool(african[selected].max() < 0.01))
        if key not in triples or rec["priority"] > triples[key]["priority"]:
            triples[key] = rec
    return edges, list(triples.values())


def _clear(x, taken):
    return all(x["end"] + 250000 <= a or x["start"] >= b + 250000
               for a, b in taken[x["chrom"]])


def _reserve(x, taken):
    taken[x["chrom"]].append((x["start"], x["end"]))


def differences(x, y):
    """Signed differences in units of each matching tolerance."""
    return [math.log(y["bp"] / x["bp"], 2),
            (y["cm"] - x["cm"]) / 0.075,
            (y["density"] - x["density"]) / max(10, 0.30 * x["density"]),
            (y["mean"] - x["mean"]) / 0.04,
            (y["peak"] - x["peak"]) / 0.06,
            (y["call"] - x["call"]) / 0.15,
            (y["ld"] - x["ld"]) / 0.15,
            (y["african"] - x["african"]) / 0.05]


def match_triples(cases, background):
    """Preserve disjoint intervals, including controls selected for other cases."""
    taken = defaultdict(list)
    candidates = []
    order = lambda x: (-x["priority"], x["bp"], x["chrom"], x["markers"])
    for x in sorted(cases, key=order):
        if _clear(x, taken):
            candidates.append(x)
            _reserve(x, taken)
    pool = [y for y in sorted(background, key=order) if _clear(y, taken)]
    choices = []
    for i, x in enumerate(candidates):
        options = []
        for j, y in enumerate(pool):
            delta = differences(x, y)
            if max(map(abs, delta)) <= 1.0:
                options.append((sum(d*d for d in delta), j))
        choices.append((len(options), i, sorted(options)))
    pairs = []
    missing = []
    for n, i, options in sorted(choices):
        x = candidates[i]
        for _, j in options:
            y = pool[j]
            if _clear(y, taken):
                _reserve(y, taken)
                pairs.append(dict(case=x, control=y, options=n, scaled_differences=differences(x, y)))
                break
        else:
            missing.append(dict(case=x, options=n))
    return pairs, missing


def later_links(triple, nuisance, sites):
    """Fit both responses on the same people, retaining absent and invariant outcomes."""
    out = []
    a = triple[0]
    for b in triple[1:]:
        ok = (a >= 0) & (b >= 0)
        n = int(ok.sum())
        joint = (a == 1) & (b == 1)
        score = None
        if n >= 100:
            x = nuisance[ok]
            y = np.stack([a[ok], b[ok]], axis=1).astype(float)
            residuals = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
            u, v = residuals.T
            denom = np.linalg.norm(u) * np.linalg.norm(v)
            score = float(u @ v / denom) if min(np.std(u), np.std(v)) > 1e-8 else 0.0
        out.append(dict(n=n, joint=int(joint.sum()), sites=int(len(np.unique(sites[joint]))),
                        adjusted_r=score))
    return out
