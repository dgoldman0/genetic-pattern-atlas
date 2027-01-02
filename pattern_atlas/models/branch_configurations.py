"""Count measured chromosome strings and compare paired donor distributions."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from math import lgamma

import numpy as np
from scipy.special import expit
from scipy.stats import norm

from .branch_history import center, correlate
from .branch_transfer import paired_gain
from .diploid_patterns import POSSIBLE, CERTAIN, bounds, orient
from .short_ld import ERROR_RATE


def bits(row):
    return "".join(map(str, row))


@dataclass(frozen=True)
class Definition:
    """Site offsets on a coordinate-sorted union, in core, A, B order."""
    name: str
    offsets: tuple[int, ...]
    first: tuple[int, ...]
    core: int
    a: int

    def classify(self, string):
        matches = [int(string[j]) == v for j, v in zip(self.offsets, self.first, strict=True)]
        if not all(matches[:self.core]):
            return None
        a = matches[self.core:self.core+self.a]
        b = matches[self.core+self.a:]
        if any(a) and any(b):
            kind = "AB" if all(a) and all(b) else "mixed"
        elif any(a):
            kind = "A" if all(a) else "partial_A"
        elif any(b):
            kind = "B" if all(b) else "partial_B"
        else:
            kind = "C"
        return dict(kind=kind, a=bits(map(int, a)), b=bits(map(int, b)))


def interpret(string, definitions):
    labels = {d.name: row for d in definitions if (row := d.classify(string))}
    kinds = {v["kind"] for v in labels.values()}
    partial = bool(kinds.intersection({"partial_A", "partial_B"}))
    strict = partial and kinds.issubset({"partial_A", "partial_B", "C"})
    return labels, strict


def sequence_counts(modern, train):
    """Marker x donor x copy. A donor with two copies contributes once to recurrence."""
    if modern is None:
        return {}, {}, {}
    if modern.ndim != 3 or modern.shape[1:] != (len(train), 2) or not np.isin(modern, [0, 1]).all():
        raise ValueError("Incomplete phased panel")
    hap, inverse = np.unique(modern.reshape(len(modern), -1).T, axis=0, return_inverse=True)
    inverse = inverse.reshape(-1, 2)
    counts = np.bincount(inverse.ravel())
    donors = []
    for mask in (train, ~train):
        indices = inverse[mask]
        distinct = np.r_[indices[:, 0], indices[indices[:, 0] != indices[:, 1], 1]]
        donors.append(np.bincount(distinct, minlength=len(hap)))
    keys = [bits(row) for row in hap]
    return tuple(dict(zip(keys, map(int, arr))) for arr in [counts, *donors])


def required(dose):
    """Each complete person with at most one heterozygote fixes one or two strings."""
    if dose is None:
        return set()
    ok = (dose >= 0).all(axis=0) & ((dose == 1).sum(axis=0) <= 1)
    return {bits((row >= count).astype(int)) for row in dose[:, ok].T for count in (1, 2)}


def ancient_counts(dose, string, dates, outside):
    first = np.array([int(s) for s in string], dtype=bool)
    status = bounds(orient(dose, first[:, None]))
    yes = status == CERTAIN
    t = dates[yes & np.isfinite(dates)]
    return dict(possible=int((status == POSSIBLE).sum()), forced=int(yes.sum()),
                outside=int((outside & yes).sum()), dates=[float(t.min()), float(t.max())] if len(t) else [])


def census(definitions, modern, train, dose, dates, outside):
    copies, early, held = sequence_counts(modern, train)
    rows = []
    for string in sorted(set(copies) | required(dose)):
        labels, strict = interpret(string, definitions)
        if not labels:
            continue
        row = dict(string=string, labels=labels, strict=strict)
        if modern is not None:
            row.update(copies=copies.get(string, 0), train=early.get(string, 0), held=held.get(string, 0))
        if dose is not None:
            row.update(ancient_counts(dose, string, dates, outside))
        row["recurrent"] = sum(bool(row.get(k)) for k in ("train", "held", "forced")) >= 2 or row.get("forced", 0) >= 2
        rows.append(row)
    return dict(aligned=modern is not None, complete=int((dose >= 0).all(axis=0).sum()) if dose is not None else None,
                rows=rows)


def shuffled_recurrence(definitions, modern, train, pop, dose, strata, rng, trials=99):
    """Independent site permutations, preserving both copies of each donor at a site."""
    def permutations(panel, groups):
        out = np.empty_like(panel)
        for g in np.unique(groups):
            idx = np.flatnonzero(groups == g)
            ix = rng.permuted(np.broadcast_to(idx, (len(panel), len(idx))), axis=1)
            out[:, idx] = panel[np.arange(len(panel))[:, None], ix]
        return out

    # Only recurrent strings need classification. Compare rows as packed bits.
    hist = []
    for _ in range(trials):
        sources = Counter()
        if modern is not None:
            x = permutations(modern, 2*pop+train)
            for mask in (train, ~train):
                block = x[:, mask].reshape(len(x), -1).T
                sources.update(set(map(bytes, np.packbits(block, axis=1))))
        if dose is not None:
            x = permutations(dose, strata)
            complete = x[:, (x >= 0).all(axis=0) & ((x == 1).sum(axis=0) <= 1)].T
            for row in complete:
                sources.update({np.packbits(row >= count).tobytes() for count in (1, 2)})
        represented = strict = 0
        width = len(modern) if modern is not None else len(dose)
        for key, count in sources.items():
            if count >= 2:
                s = bits(np.unpackbits(np.frombuffer(key, dtype=np.uint8))[:width])
                labels, partial = interpret(s, definitions)
                represented += bool(labels)
                strict += partial
        hist.append([represented, strict])
    return hist


def association(x, y, strata):
    ok = np.isfinite(x) & (y >= 0)
    xv, yv, g = x[ok], y[ok], strata[ok]
    n, k = int(ok.sum()), int(yv.sum())
    score = correlate(xv, yv, g) if n >= 100 and min(k, n-k) >= 20 else None
    return dict(n=n, first=k, missing=int((y < 0).sum()), invisible=int(((y >= 0) & ~ok).sum()),
                z=score), (xv, yv, g)


def permutation_p(sample, sign, rng, trials=9999):
    """Conditional randomization of the scored targets only, with conservative ties."""
    x, y, g = sample
    x = sign*center(x, g)
    observed = x @ y
    draws = np.zeros(trials)
    for label in np.unique(g):
        idx = np.flatnonzero(g == label)
        if np.ptp(y[idx]) == 0:
            draws += x[idx] @ y[idx]
        else:
            draws += rng.permuted(np.broadcast_to(y[idx], (trials, len(idx))), axis=1) @ x[idx]
    return int(np.count_nonzero(draws >= observed - 1e-10))


def skovgaard_permutation_p(sample, sign):
    """Skovgaard (1987) / Booth-Butler (1990) double-saddlepoint tail for stratified permutation.

    Evaluates the one-sided upper tail P(T >= T_obs | strata margins) of the exact within-stratum
    conditional permutation distribution of T = sum_g (sign * center(x, g)) @ y, accounting for
    each stratum's finite sample size, case count, and empirical covariate skewness without
    Monte Carlo flooring. Returns `(p_sp, z_exact)`.
    """
    x, y, g = sample
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.int8)
    g = np.asarray(g, dtype=np.int64)
    strata = []
    t_obs = 0.0
    var0 = 0.0
    t_max = 0.0
    for label in np.unique(g):
        idx = np.flatnonzero(g == label)
        yi = y[idx]
        kg = int(yi.sum())
        ng = len(idx)
        if kg <= 0 or kg >= ng:
            continue
        xi = float(sign) * (x[idx] - x[idx].mean())
        if np.ptp(xi) < 1e-14:
            continue
        t_obs += float(xi @ yi)
        var0 += (kg * (ng - kg) / (ng * (ng - 1.0))) * float(xi @ xi)
        t_max += float(np.sort(xi)[-kg:].sum())
        pg = kg / ng
        strata.append((xi, ng, kg, pg, float(np.log(pg / (1.0 - pg)))))
    if not strata or var0 <= 1e-16:
        return 1.0, 0.0
    z_exact = t_obs / float(np.sqrt(var0))
    if t_obs <= 1e-12:
        return float(norm.sf(z_exact)), float(z_exact)
    exact_extreme_lp = sum(lgamma(kg + 1) + lgamma(ng - kg + 1) - lgamma(ng + 1) for _, ng, kg, _, _ in strata)
    exact_extreme_p = float(max(np.exp(max(exact_extreme_lp, -700.0)), 1e-300))
    if t_obs >= t_max - 1e-10:
        return exact_extreme_p, float(z_exact)

    def solve_mu(lam: float):
        mus = []
        t_mean = 0.0
        dt_dlam = 0.0
        for xi, ng, kg, pg, logit_p in strata:
            mu = 0.0
            for _ in range(40):
                q = expit(logit_p + mu + lam * xi)
                f = float(q.sum()) - kg
                if abs(f) < 1e-11:
                    break
                v = q * (1.0 - q)
                dv = max(float(v.sum()), 1e-12)
                mu -= float(np.clip(f / dv, -4.0, 4.0))
            q = expit(logit_p + mu + lam * xi)
            v = q * (1.0 - q)
            vsum = max(float(v.sum()), 1e-12)
            c = float(xi @ v)
            t_mean += float(xi @ q)
            dt_dlam += max(0.0, float((xi * xi) @ v) - (c * c) / vsum)
            mus.append((mu, q, v, vsum, c))
        return t_mean, max(dt_dlam, 1e-14), mus

    lo, hi = 0.0, max(1.0, z_exact / max(float(np.sqrt(var0)), 1e-6))
    while solve_mu(hi)[0] < t_obs and hi < 1e5:
        lo = hi
        hi *= 2.0
    if solve_mu(hi)[0] < t_obs:
        return exact_extreme_p, float(z_exact)

    lam = 0.5 * (lo + hi)
    for _ in range(60):
        tm, dt, mus = solve_mu(lam)
        diff = tm - t_obs
        if abs(diff) <= 1e-10 * max(1.0, abs(t_obs)):
            break
        if diff < 0.0:
            lo = lam
        else:
            hi = lam
        cand = lam - diff / dt
        lam = cand if (lo < cand < hi) else 0.5 * (lo + hi)

    _, v_tn, mus = solve_mu(lam)
    cgf = 0.0
    log_det_ratio = 0.0
    mu_dot_k = 0.0
    for (xi, ng, kg, pg, logit_p), (mu, _, _, vsum, _) in zip(strata, mus, strict=True):
        eta = logit_p + mu + lam * xi
        cgf += float(ng * np.log(1.0 - pg) + np.logaddexp(0.0, eta).sum())
        mu_dot_k += mu * kg
        v0g = ng * pg * (1.0 - pg)
        log_det_ratio += float(np.log(max(vsum, 1e-15) / max(v0g, 1e-15)))

    rate = lam * t_obs + mu_dot_k - cgf
    if rate <= 1e-14:
        return float(norm.sf(z_exact)), float(z_exact)
    w = float(np.sqrt(2.0 * rate))
    det_scale = float(np.exp(np.clip(log_det_ratio, -700.0, 700.0)))
    u = lam * float(np.sqrt(max(v_tn * det_scale, 1e-300)))
    if w < 1e-4 or u < 1e-15:
        return float(norm.sf(z_exact)), float(z_exact)
    p_sp = float(norm.sf(w) + norm.pdf(w) * (1.0 / u - 1.0 / w))
    if not np.isfinite(p_sp) or p_sp <= 0.0:
        # Near-boundary Lugannani-Rice fallback: leading saddlepoint term exp(-w^2/2) / (sqrt(2*pi)*u)
        p_sp = float(np.exp(max(-0.5 * w * w, -700.0)) / (np.sqrt(2.0 * np.pi) * max(u, 1e-15)))
    return float(np.clip(max(p_sp, exact_extreme_p), 1e-300, 1.0)), float(z_exact)


def removal_sets(training, definitions):
    """Select distinct counterfactuals using the training donors alone."""
    _, donors, _ = sequence_counts(training, np.ones(training.shape[1], bool))
    singles = [[s] for s in sorted(donors) if donors[s] >= 2 and interpret(s, definitions)[1]]
    if len(singles) > 1:
        singles.append([entry[0] for entry in singles])
    return singles


class DonorPairs:
    """Integrate independent donor copies with and without each tested string."""

    def __init__(self, training, remove):
        hap, n = np.unique(training.reshape(len(training), -1).T, axis=0, return_counts=True)
        self.size = len(hap)
        left, right = np.triu_indices(len(hap))
        weights = n[left]*n[right]*np.where(left == right, 1., 2.)
        labels = [bits(s) for s in hap]
        self.weights = []
        for sub in [[], *remove]:
            if not set(sub).issubset(labels) or len(sub) >= len(hap):
                raise ValueError("Invalid removal")
            keep = ~np.isin(labels, sub)
            w = weights*keep[left]*keep[right]
            self.weights.append(w/w.sum())
        self.weights = np.asarray(self.weights).T.copy()
        p = ERROR_RATE + (.5-ERROR_RATE)*(hap[left]+hap[right]).T
        self.emission = np.stack([1-p, p, np.ones_like(p)], axis=1)

    def scores(self, draws, positions, targets):
        """Score the observed target, integrating out both it and its neighbor first."""
        m, n = draws.shape
        cuts = [(j, min((k for k in range(m) if j != k),
                        key=lambda k: (abs(positions[j]-positions[k]), positions[k]))) for j in targets]
        count = np.zeros(n, int)
        gain = np.zeros((n, self.weights.shape[1]-1))
        measured = int((draws[targets] >= 0).sum())
        present = (draws >= 0).sum(axis=0)
        batch = max(1, min(n, 1500000//len(self.weights)))
        for start in range(0, n, batch):
            sample = np.arange(start, min(start+batch, n))
            product = np.ones((len(sample), len(self.weights)))
            for j, row in enumerate(draws):
                product *= self.emission[j, row[sample]]
            for j, h in cuts:
                ok = (draws[j, sample] >= 0) & (present[sample] > 1 + (draws[h, sample] >= 0).astype(int))
                take = sample[ok]
                if not len(take):
                    continue
                count[take] += 1
                joint = product[ok] / self.emission[h, draws[h, take]]
                visible = joint / self.emission[j, draws[j, take]]
                score = np.log((joint @ self.weights)/(visible @ self.weights))
                gain[take] += score[:, :1]-score[:, 1:]
        return gain/np.maximum(count, 1)[:, None], count, dict(scored=int(count.sum()),
                 missing=n*len(targets)-measured, invisible=measured-int(count.sum()), n=int((count > 0).sum()))


def test_removals(model, remove, draws, positions, targets, strata):
    if not remove:
        return []
    gains, counts, support = model.scores(draws, positions, targets)
    ok = counts > 0
    support.update(strata=len(np.unique(strata[ok])))
    results = []
    for names, v in zip(remove, gains.T, strict=True):
        if support["n"] >= 100 and support["strata"] >= 4:
            result = paired_gain(v[ok], strata[ok])
        else:
            result = dict(nats=None, se=None, p=1.)
        results.append(dict(removed=names, **support, **result))
    return results
