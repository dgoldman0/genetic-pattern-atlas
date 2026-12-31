"""Unrooted partial trees on adjacent compatible splits of phased chromosomes."""
from __future__ import annotations

from .linked_cores import conditional

import numpy as np


def compatible_runs(calls, cols):
    """Return every maximal compatible interval, and the conflicts delimiting it.

    The first carrier orients each bipartition. Two oriented subsets conflict
    exactly when they overlap and neither contains the other. The complement of
    their union always contains the first carrier.
    """
    n = calls.shape[1]
    if len(calls) != len(cols) or len(set(cols)) != len(cols):
        raise ValueError("Need one column per site")
    if n < 4:
        return [], []
    ones = calls.sum(axis=1)
    keep = (ones >= 2) & (ones <= n-2)
    loci = np.asarray(cols)[keep]
    sites = calls[keep].astype(bool)
    if not len(sites):
        return [], []
    sides = sites[:, :1]
    bits = [int.from_bytes(row.tobytes(), "little") for row in
            np.packbits(sites ^ sides, axis=1, bitorder="little")]
    spans, conflicts, lo = [], [], 0
    for j, b in enumerate(bits):
        for i in range(j-1, lo-1, -1):
            a = bits[i]
            if a & b and a & ~b and b & ~a:
                spans.append((lo, j))
                conflicts.append([int(loci[i]), int(loci[j])])
                lo = i+1
                break
    spans.append((lo, len(bits)))
    runs = []
    for begin, end in spans:
        markers = {}
        for i in range(begin, end):
            markers.setdefault(bits[i], []).append([int(loci[i]), int(not sides[i, 0])])
        order = sorted(markers, key=lambda z: (-z.bit_count(), markers[z][0][0]))
        edges = []
        for j, z in enumerate(order):
            parent = next((k for k in range(j-1, -1, -1) if z & order[k] == z), None)
            edges.append(dict(parent=parent, size=z.bit_count(), markers=markers[z]))
        runs.append(dict(first=int(loci[begin]), last=int(loci[end-1]), edges=edges))
    return runs, conflicts


def predictions(runs):
    """Keep one oriented pair per repeated split, even when runs overlap."""
    return sorted({(*m[0], *m[-1]) for run in runs for edge in run["edges"]
                   if len(m := edge["markers"]) >= 2})


def branch_test(x, y, strata, dates=None):
    """Inputs are two identically oriented tags, with missing observations removed."""
    if len(x) != len(y) or len(x) != len(strata) or not (x.dtype == y.dtype == bool):
        raise ValueError("Branch observations must be paired")
    p, floor = conditional(x, y, strata)
    out = dict(n=len(x), both=int((x & y).sum()), neither=int((~x & ~y).sum()),
               left_only=int((x & ~y).sum()), right_only=int((~x & y).sum()), p=p, floor=floor)
    if dates is not None:
        for key, period in (("early", dates <= -1000), ("late", dates >= 1)):
            out[key] = [int((~x & ~y & period).sum()), int((x & y & period).sum())]
    return out


def ancient_runs(draws, cols):
    """Adjacent complete-case windows on observed calls. No phasing is assumed."""
    if draws.shape[1] < 4 or len(cols) < 2:
        return []
    start = list(range(0, max(0, len(cols)-3), 2))
    if not start or start[-1]+4 < len(cols):
        start.append(max(0, len(cols)-4))
    result = []
    for lo in start:
        x, markers = draws[lo:lo+4], cols[lo:lo+4]
        good = (x >= 0).all(axis=0)
        runs, conflicts = compatible_runs(x[:, good], markers)
        result.append(dict(n=int(good.sum()), markers=list(map(int, markers)), runs=runs, conflicts=conflicts))
    return result


def oriented_pairs(runs):
    """Canonical polarity avoids counting complement encodings twice."""
    return sorted({(a, b, int(i == j)) for a, i, b, j in predictions(runs)})


def branch_controls():
    """Optimistic resolution with paired carrier observations and one stratum."""
    rng = np.random.default_rng(91341)
    records = []
    for n in (4, 8, 16, 32, 64):
        for linked in (False, True):
            ps = []
            for _ in range(200):
                x = rng.random(n) < .5
                y = x if linked else rng.random(n) < .5
                r = branch_test(x, y, np.zeros(n, int))
                ps.append(r["p"] if min(r["both"], r["neither"]) >= 2 else 1.)
            if n == 64 and ((linked and max(ps) > .05) or (not linked and min(ps) <= .00001)):
                raise ValueError("Power control failed")
            records.append((n, linked, np.asarray(ps)))
    return records
