"""Competing completions of a cross-chromosome fragment."""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations
import math

import numpy as np


def matched_pairs(background, strata):
    """Greedy minimum-distance disjoint pairs within exact strata, ties in input order."""
    by_key = defaultdict(list)
    if len(background) != len(strata) or not np.isfinite(background).all():
        raise ValueError("Missing background")
    for i, key in enumerate(strata):
        by_key[key].append(i)
    out = []
    for rows in by_key.values():
        if len(rows) < 2:
            continue
        i, j = np.triu_indices(len(rows), 1)
        values = background[rows]
        sq = np.square(values[i]-values[j]).sum(axis=1)
        used = set()
        for k in np.argsort(sq, kind="stable"):
            a, b = rows[i[k]], rows[j[k]]
            if a not in used and b not in used:
                out.append((a, b))
                used.update((a, b))
    return np.array(out, dtype=int).reshape(-1, 2)


def swap_blocks(values, hits, blocks, pairs, rng):
    """Swap entire chromosomes including their observation masks between matched rows."""
    if values.shape != hits.shape or len(blocks) != values.shape[1]:
        raise ValueError("Mismatched inputs")
    p, h = values.copy(), hits.copy()
    labels, inverse = np.unique(blocks, return_inverse=True)
    flip = rng.integers(2, size=(len(pairs), len(labels)), dtype=np.int8)
    k, col = np.nonzero(flip[:, inverse])
    a, b = pairs[k].T
    for x in (p, h):
        x[a, col], x[b, col] = x[b, col], x[a, col]
    return p, h


def witnesses(hits, chrom):
    """Map observed cross-chromosome fragments to distinct observation rows."""
    out = defaultdict(list)
    for row in np.flatnonzero(hits.sum(axis=1) >= 2):
        for a, b in combinations(np.flatnonzero(hits[row]).tolist(), 2):
            if chrom[a] != chrom[b]:
                out[a, b].append(int(row))
    return out


def nominate(p, hits, chrom, peaks, *, minimum=2, shrinkage=2.0, ratio=2.0):
    """Freeze one predicted completion and a regional rival per observed fragment.

    Columns must be in identifier order for deterministic tie resolution.
    A rival must itself participate in a triple seen in the discovery sample.
    """
    if p.shape != hits.shape or p.shape[1] != len(chrom) or len(chrom) != len(peaks):
        raise ValueError("Inconsistent state dimensions")
    if np.any(hits & ~np.isfinite(p)) or minimum < 1 or ratio < 1 or shrinkage < 0:
        raise ValueError("Invalid fragment specification")
    observed = np.isfinite(p)
    count = observed.sum(axis=0)
    mu = np.nansum(p, axis=0, dtype=float) / np.maximum(count, 1)
    families = witnesses(hits, chrom)
    candidates = {}
    participants = set()
    stats = Counter(observed=len(families))
    triples = set()
    for (a, b), rows in families.items():
        if len(rows) < minimum:
            continue
        stats["enough"] += 1
        valid = (chrom != chrom[a]) & (chrom != chrom[b])
        thirds = np.flatnonzero(hits[rows].any(axis=0) & valid).tolist()
        if thirds:
            candidates[a, b] = thirds
            participants.update((a, b, *thirds))
            triples.update(tuple(sorted((a, b, c))) for c in thirds)
    stats.update(with_third=len(candidates), triples=len(triples))
    rivals = {}
    for c in participants:
        pool = [d for d in participants if peaks[d] == peaks[c] and chrom[c] != chrom[d]
                and 0 < mu[c]/ratio <= mu[d] <= mu[c]*ratio]
        rivals[c] = sorted(pool, key=lambda d: (abs(math.log(mu[d]/mu[c])),
                                               abs(count[c]-count[d]), d))

    def excess(rows):
        measured = observed[rows].sum(axis=0)
        sums = np.nansum(p[rows], axis=0, dtype=float)
        return (sums - mu*measured) / np.where(measured, measured + shrinkage, 1), measured

    single = {}
    predictions = []
    for (a, b), thirds in sorted(candidates.items()):
        rows = families[a, b]
        effect, measured = excess(rows)
        positive = [c for c in thirds if effect[c] > 0]
        if not positive:
            continue
        stats["positive"] += 1
        has_rival = False
        for c in sorted(positive, key=lambda j: (-effect[j], j)):
            d = next((j for j in rivals[c] if chrom[j] not in (chrom[a], chrom[b])
                      and measured[j]), None)
            if d is None:
                continue
            has_rival = True
            if effect[c] <= effect[d]:
                continue
            choices = []
            for j in (a, b):
                if j not in single:
                    single[j] = excess(np.flatnonzero(hits[:, j]))[0]
                choices.append(float(single[j][c] - single[j][d]))
            predictions.append(dict(
                members=[a, b, c, d], witnesses=len(rows),
                joint=int(hits[rows, c].sum()), measured=[int(measured[j]) for j in (c, d)],
                means=[float(mu[j]) for j in (c, d)],
                excess=[float(effect[j]) for j in (c, d)], single=choices,
            ))
            break
        stats["rival"] += int(has_rival)
    stats["nominated"] = len(predictions)
    stats["distinct"] = len({tuple(sorted(x["members"][:3])) for x in predictions})
    return predictions, {key: stats[key] for key in (
        "observed", "enough", "with_third", "triples", "positive", "rival", "nominated", "distinct")}


def evaluate(predictions, p, hits, pairs, sites):
    """Only the two visible members orient a comparison. Never impute a missing target."""
    out = []
    i, j = pairs.T
    seen = np.isfinite(p[i]) & np.isfinite(p[j])
    left, right = hits[i], hits[j]
    for k, item in enumerate(predictions):
        a, b, c, d = item["members"]
        u, v = left[:, a] & left[:, b], right[:, a] & right[:, b]
        oriented = seen[:, a] & seen[:, b] & (u ^ v)
        usable = oriented & seen[:, c] & seen[:, d]
        rows = []
        for t in np.flatnonzero(usable):
            x, y = (i[t], j[t]) if u[t] else (j[t], i[t])
            rows.append([int(t), int(sites[x]), int(sites[y]),
                         float(p[x, c])-float(p[y, c]), float(p[x, d])-float(p[y, d]),
                         bool(hits[x, c]), bool(hits[x, d])])
        out.append(dict(index=k, positives=int((hits[:, a] & hits[:, b]).sum()),
                        oriented=int(oriented.sum()), rows=rows))
    return out


def summarize(predictions, outcomes, omit=None):
    """Equal weight per fragment, irrespective of the number of informative pairs."""
    margins, completed, alternative, first, second, best = [], [], [], [], [], []
    pairs, sites, triples = set(), set(), set()
    total = Counter()
    for pred, outcome in zip(predictions, outcomes, strict=True):
        rows = [row for row in outcome["rows"] if omit not in row[1:3]]
        total["oriented"] += outcome["oriented"]
        if not rows:
            continue
        x = math.fsum(row[3] for row in rows)/len(rows)
        y = math.fsum(row[4] for row in rows)/len(rows)
        z = x-y
        completed.append(x)
        alternative.append(y)
        margins.append(z)
        a, b = pred["single"]
        first.append(float(np.sign(a))*z)
        second.append(float(np.sign(b))*z)
        best.append(float(np.sign(a if abs(a) >= abs(b) else b))*z)
        triples.add(tuple(sorted(pred["members"][:3])))
        for pair, site, _, dc, dd, c_hit, d_hit in rows:
            pairs.add(pair)
            sites.add(site)
            total["wins" if dc > dd else "losses" if dc < dd else "ties"] += 1
            total["c_hits"] += c_hit
            total["d_hits"] += d_hit

    def mean(x):
        return math.fsum(x)/len(x) if x else None

    return dict(fragments=len(margins), distinct=len(triples), pairs=len(pairs), sites=len(sites),
                oriented=total["oriented"] if omit is None else None, wins=total["wins"], losses=total["losses"],
                ties=total["ties"], c_hits=total["c_hits"], d_hits=total["d_hits"],
                c=mean(completed), d=mean(alternative), advantage=mean(margins),
                first=mean(first), second=mean(second), strongest=mean(best),
                fragment_wins=sum(x > 0 for x in margins),
                fragment_losses=sum(x < 0 for x in margins))


def upper_tail(value, controls):
    if value is None or not controls:
        return None
    return (1 + sum(x is None or x >= value for x in controls))/(1 + len(controls))
