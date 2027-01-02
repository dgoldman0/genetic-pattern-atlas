"""Masked prediction and time contrasts for competing local chromosome configurations."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np
from scipy.sparse import csr_matrix

from .branch_transfer import blocks
from .short_ld import ERROR_RATE


def hypotheses(core, a, b):
    """Exact alleles relative to the oriented markers, in core, A, B order."""
    forms = {"C": (0, 0), "A": (a, 0), "B": (0, b), "AB": (a, b)}
    if a > 1:
        forms[f"A{a//2}"] = (a//2, 0)
    if b > 1:
        forms[f"B{b//2}"] = (0, b//2)
    if a == 8:
        forms["A6"] = (6, 0)
    states = [[1]*core + [1]*i + [0]*(a-i) + [1]*j + [0]*(b-j) for i, j in forms.values()]
    return list(forms), np.asarray(states, dtype=np.int8)


class Predictor:
    """Per-person likelihood ratios for zero, one, or two template copies."""

    def __init__(self, positions, core, states, background, q=.20):
        self.states = states
        self.cuts = blocks(positions, core, True)
        self.core = core
        self.prior = np.array([(1-q)**2, 2*q*(1-q), q*q])
        self.bg = np.asarray(background)
        rates = np.stack([.5*(states+self.bg), states.astype(float)], axis=2)
        self.rates = ERROR_RATE + (1-2*ERROR_RATE)*rates
        self.base = ERROR_RATE + (1-2*ERROR_RATE)*self.bg
        # Lookup likelihood ratios per observation, site, model, copy count.
        self.lookup = np.stack([(1-self.rates)/(1-self.base[None, :, None]),
                                self.rates/self.base[None, :, None],
                                np.ones_like(rates)]).transpose(0, 2, 1, 3).copy()

    def eligible(self, draws):
        present = draws >= 0
        return np.asarray([present[c.target] & present[list(c.visible)].any(axis=0)
                           for c in self.cuts])

    def scores(self, draws, eligible, *, details=False):
        """Exclude the two hidden sites from the posterior, score just the target."""
        n = draws.shape[1]
        result = np.zeros((n, len(self.states)))
        product = np.ones(result.shape + (2,))
        for i, row in enumerate(draws):
            product *= self.lookup[row, i]
        by_target = []
        p0, p1, p2 = self.prior
        for ok, c in zip(eligible, self.cuts, strict=True):
            j, h = c.target, c.neighbor
            # Denominator conditions on visible sites. Numerator also observes j.
            extra = product / self.lookup[draws[h], h]
            hidden = extra / self.lookup[draws[j], j]
            num = p0 + p1*extra[:, :, 0] + p2*extra[:, :, 1]
            den = p0 + p1*hidden[:, :, 0] + p2*hidden[:, :, 1]
            gain = np.log(num / den)
            gain[~ok] = 0.
            result += gain
            if details:
                by_target.append(gain)
        result /= np.maximum(eligible.sum(axis=0), 1)[:, None]
        return result, np.asarray(by_target) if details else None

    def carriers(self, draws, visible):
        """Posterior probability of at least one copy in each separate model."""
        p0, p1, p2 = self.prior
        product = np.ones((draws.shape[1], len(self.states), 2))
        for i in visible:
            product *= self.lookup[draws[i], i]
        return 1 - p0/(p0+p1*product[:, :, 0]+p2*product[:, :, 1])


def windows():
    for width in (2000, 1000, 500, 250):
        for year in range(-8000+2*width, 2001-2*width, width):
            yield width, year


def match(groups, early, late):
    """Harmonic overlap weights normalized to one on each side."""
    n = int(groups.max())+1
    a, b = [np.bincount(groups[mask], minlength=n) for mask in (early, late)]
    h = 2*a*b/np.maximum(1, a+b)
    w = h/max(1., h.sum())
    sides = [mask*(w/np.maximum(1, counts))[groups] for mask, counts in ((early, a), (late, b))]
    size = [float(1/(v@v)) if v.any() else 0. for v in sides]
    shared = int(np.count_nonzero(h))
    record = dict(n=[int(early.sum()), int(late.sum())], matched=[int(np.count_nonzero(v)) for v in sides],
                  effective=size, strata=shared, supported=shared >= 4 and min(size) >= 40-1e-8)
    return sides, record


@dataclass
class Scan:
    headers: list
    valid: np.ndarray
    weights: csr_matrix
    subsets: list
    edges: np.ndarray
    edge_names: list

    def statistics(self, scores):
        k = len(self.edges)
        if not len(self.valid):
            return np.empty((0, 3, k)), np.empty((0, 2, k))
        # The scale for a role is blind to chronology and never uses another role.
        deviations = []
        for ix, membership, df in self.subsets:
            local = scores[ix]
            centers = membership @ local
            covariance = (local.T @ local - centers.T @ centers) / max(1, df)
            variances = ((self.edges @ covariance)*self.edges).sum(axis=1)
            deviations.append(np.sqrt(np.maximum(variances, 1.e-16)))
        stats = (self.weights @ scores @ self.edges.T).reshape(-1, 5, k)
        return stats[:, :3] / np.asarray(deviations)[None, :, :], stats[:, 3:]

    def evaluate(self, scores, *, ledger=False):
        z, inner = self.statistics(scores)
        if not z.size:
            return 0., None, [] if not ledger else [dict(x) for x in self.headers]
        # Both ranks are fixed without looking at evaluation observations.
        f = z[:, 0].argmax(axis=1)
        b = z[:, 1].argmin(axis=1)
        idx = np.arange(len(f))
        strengths = np.stack([z[idx, 0, f], -z[idx, 1, f], z[idx, 2, f]], axis=1)
        cross = (inner[idx, 0, f] < 0) & (inner[idx, 1, f] > 0)
        stat = np.where((f == b) & cross, np.maximum(0., strengths.min(axis=1)), 0.)
        best = int(np.argmax(stat))
        top = (int(self.valid[best]), int(f[best])) if stat[best] > 0 else None
        rows = []
        if ledger:
            rows = [dict(x) for x in self.headers]
            for i, j in enumerate(self.valid):
                left, right = self.edge_names[b[i]]
                rows[j].update(forward=self.edge_names[f[i]], backward=[right, left],
                               forward_z=float(z[i, 0, f[i]]), backward_z=float(-z[i, 1, b[i]]),
                               validation_z=float(strengths[i, 2]), agreement=bool(f[i] == b[i]),
                               validation_change=inner[i, :, f[i]].tolist(), crossing=bool(cross[i]),
                               statistic=float(stat[i]))
        return float(stat[best]), top, rows


def plan(years, roles, groups, scorable, names):
    """Precompute contrasts using sampling and availability alone."""
    headers, weights, valid = [], [], []
    roles_ok = [(roles == r) & scorable for r in range(3)]
    subsets = []
    for ok in roles_ok:
        ix = np.flatnonzero(ok)
        _, code, counts = np.unique(groups[ix], return_inverse=True, return_counts=True)
        matrix = csr_matrix((1/np.sqrt(counts[code]), (code, np.arange(len(ix)))),
                            shape=(len(counts), len(ix)))
        subsets.append((ix, matrix, len(ix)-len(counts)))
    for j, (width, year) in enumerate(windows()):
        r = dict(width=width, year=year, support=[])
        headers.append(r)
        local = []
        for role, ok in enumerate(roles_ok):
            a, b = (0, 1) if role == 2 else (1, 2)
            early = ok & (years >= year-b*width) & (years < year-a*width)
            late = ok & (years >= year+a*width) & (years < year+b*width)
            sides, support = match(groups, early, late)
            r["support"].append(support)
            change = sides[1]-sides[0]
            if role == 1:
                change = -change
            local.append(change/max(1e-12, np.linalg.norm(change)))
            if role == 2:
                local.extend(sides)
        if all(s["supported"] for s in r["support"]):
            valid.append(j)
            weights.extend(local)
    pairs = [(a, b) for a, b in combinations(range(len(names)), 2) for a, b in ((a, b), (b, a))]
    edge_names = [[names[a], names[b]] for a, b in pairs]
    eye = np.eye(len(names))
    edges = np.array([eye[b]-eye[a] for a, b in pairs])
    return Scan(headers, np.array(valid, dtype=int), csr_matrix(np.array(weights).reshape(-1, len(years))),
                subsets, edges, edge_names)


def mixture_margin(scan, top, by_target, eligible):
    """Timed forecast versus the persistent mean of the two probabilities."""
    j, e = top
    i = list(scan.valid).index(j)
    lo, hi = int(scan.edges[e].argmin()), int(scan.edges[e].argmax())
    x, y = by_target[:, :, lo], by_target[:, :, hi]
    mix = np.logaddexp(x, y)-np.log(2.)
    weights = scan.weights[i*5+3:i*5+5].toarray()
    denom = np.maximum(eligible.sum(axis=0), 1)
    return float(sum(w @ ((v-mix).sum(axis=0)/denom) for v, w in zip((x, y), weights)) / 2)


def center(x, groups):
    counts = np.bincount(groups)
    return x-(np.bincount(groups, weights=x)/np.maximum(counts, 1))[groups]


def correlate(x, y, groups):
    x, y = center(x, groups), center(y, groups)
    norm = np.linalg.norm(x)*np.linalg.norm(y)
    return float(np.sqrt(len(y))*(x @ y)/norm) if norm > 1e-14 else None


def permutation_plan(labels):
    idx = np.argsort(labels, kind="stable")
    return np.split(idx, np.flatnonzero(np.diff(labels[idx]))+1)


def reorder(rng, buckets, n):
    indices = np.arange(n)
    for bucket in buckets:
        indices[bucket] = rng.permutation(bucket)
    return indices
