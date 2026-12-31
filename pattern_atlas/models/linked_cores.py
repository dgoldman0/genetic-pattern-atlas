"""Nomination and masked prediction of local exact-allele templates.

Inputs are in increasing map order. Missing, background and focal calls
are coded -1, 0 and 1. No historical identity is implied by a template.
"""
from __future__ import annotations

from collections import Counter
from functools import lru_cache
from math import comb, fsum

import numpy as np

from .short_ld import ERROR_RATE


def moments(a, b):
    """Pair expectations conditional on observing both markers, and excesses."""
    x, y = (a == 1).astype(np.float32), (b == 1).astype(np.float32)
    ma, mb = (a >= 0).astype(np.float32), (b >= 0).astype(np.float32)
    # Only the counts use single precision. Products of counts can be larger.
    e = (x @ mb.T).astype(float) * (ma @ y.T) / np.maximum(1, ma @ mb.T)
    return e, x @ y.T - e


def triple_score(ab, ac, bc):
    """Score the weakest of three members using both incident associations."""
    (e, x), (f, y), (g, z) = ab, ac, bc
    return np.minimum(np.minimum((x+y)/np.sqrt(1+e+f), (x+z)/np.sqrt(1+e+g)),
                      (y+z)/np.sqrt(1+f+g)), x+y+z


def extend_pair(draws, cm, bp, maf, aligned, pair, span=1.):
    """Rank additions on both flanks and inside the pair. Include common sites."""
    a, b = pair
    ix = np.flatnonzero((cm >= cm[b]-span-1e-10) & (cm <= cm[a]+span+1e-10)
                        & (bp != bp[a]) & (bp != bp[b]))
    if not len(ix):
        return 0, {}
    ab = moments(draws[[a]], draws[[b]])
    e, x = moments(draws[[a, b]], draws[ix])
    score, _ = triple_score((ab[0].item(), ab[1].item()), (e[0], x[0]), (e[1], x[1]))
    best = {}
    for i in np.argsort(-score, kind="stable"):
        if score[i] <= 0:
            break
        j = int(ix[i])
        group = ("L" if j < a else "R" if j > b else "I") + ("r" if maf[j] < .05 else "c")
        best.setdefault(group, j)
        if aligned[a] and aligned[b] and aligned[j]:
            best.setdefault(group+"a", j)
    return len(ix), best


def band_moments(d, cm, width):
    """Store only local edges. Row i, offset j-i gives the unordered edge i,j."""
    n = len(cm)
    stop = np.searchsorted(cm, cm+width+1e-10, side="right")
    band = int(np.max(stop-np.arange(n)))
    e, x = np.zeros((2, n, band))
    for lo in range(0, n, 64):
        mid = min(n, lo+64)
        end = stop[mid-1]
        f, y = moments(d[lo:mid], d[lo:end])
        i, j = np.triu_indices(mid-lo, k=1, m=end-lo)
        use = (j-i) < band
        i, j = i[use], j[use]
        e[i+lo, j-i], x[i+lo, j-i] = f[i, j], y[i, j]
    return e, x, stop


def nominate(draws, cm, bp, aligned):
    """All local triples, including overlapping weak ones, and focal neighborhoods."""
    counts = Counter()
    best = {}
    if len(cm) < 3:
        return set(), counts
    if np.any(np.diff(cm) < 0) or np.any(np.diff(bp) < 0):
        raise ValueError("Unordered markers")
    e, x, stop = band_moments(draws, cm, 1.)

    def edge(i, j):
        return e[i, j-i], x[i, j-i]

    def save(tag, code, score):
        old = best.get(tag)
        if old is None or score > old[0] or (score == old[0] and code < old[1]):
            best[tag] = (score, code)

    @lru_cache(maxsize=96)
    def triangle(n):
        i, j = np.triu_indices(n, k=1)
        return i+1, j+1

    for a, end in enumerate(stop):
        if end-a < 3:
            continue
        b, c = triangle(int(end-a-1))
        b, c = a+b, a+c
        valid = (bp[a] != bp[b]) & (bp[b] != bp[c])
        counts["triples"] += int(valid.sum())
        score, excess = triple_score(edge(a, b), edge(a, c), edge(b, c))
        ok = valid & (score >= 2) & (excess >= 6)
        counts["qualifying_triples"] += int(ok.sum())
        for k in np.flatnonzero(ok):
            code = (a, int(b[k]), int(c[k]))
            short = cm[code[2]] - cm[a] <= .1+1e-10
            transferable = aligned[a] and aligned[code[1]] and aligned[code[2]]
            for focal in code:
                save((focal, 3, "all"), code, score[k])
                if short:
                    save((focal, 3, "short"), code, score[k])
                if transferable:
                    save((focal, 3, "aligned"), code, score[k])
                    if short:
                        save((focal, 3, "aligned_short"), code, score[k])

    # A four- to eight-member nomination need not contain a qualifying triple.
    start = np.searchsorted(cm, cm-.5-1e-10)
    end = np.searchsorted(cm, cm+.5+1e-10, side="right")
    for a in range(len(cm)):
        ix = np.arange(start[a], end[a])
        f, y = edge(np.minimum(a, ix), np.maximum(a, ix))
        order = np.argsort(-y/np.sqrt(1+f), kind="stable")
        choices, used = [a], {bp[a]}
        for k in order:
            if y[k] <= 0 or len(choices) >= 8:
                break
            j = int(ix[k])
            if bp[j] not in used:
                choices.append(j)
                used.add(bp[j])
        if len(choices) < 4:
            continue
        ii = np.array(choices)
        f, y = edge(np.minimum.outer(ii, ii), np.maximum.outer(ii, ii))
        for n in range(4, len(ii)+1):
            counts["groups"] += 1
            sums = y[:n, :n].sum(axis=1)
            score = np.min(sums / np.sqrt(1+f[:n, :n].sum(axis=1)))
            if score >= 2 and sums.sum() >= 12:
                counts["qualifying_groups"] += 1
                save((a, n, "group"), tuple(sorted(choices[:n])), score)
    return {record[1] for record in best.values()}, counts


@lru_cache(maxsize=4096)
def hypergeom(n, a, b):
    """Probability mass for the intersection of two random subsets."""
    lo, hi = max(0, a+b-n), min(a, b)
    return lo, np.array([comb(a, j)*comb(n-a, b-j)/comb(n, b) for j in range(lo, hi+1)])


def conditional(x, y, strata):
    """Exact upper tail and smallest attainable tail at fixed margins."""
    both = x & y
    obs = int(both.sum())
    if obs == 0:
        # With disjoint margins it may still have been possible to score.
        if not x.any() or not y.any():
            return 1., 1.
    n = np.bincount(strata)
    a = np.bincount(strata[x], minlength=len(n))
    b = np.bincount(strata[y], minlength=len(n))
    offset, mass = 0, np.array([1.])
    for i in np.flatnonzero((a > 0) & (b > 0)):
        lo, dist = hypergeom(int(n[i]), int(a[i]), int(b[i]))
        offset += lo
        mass = np.convolve(mass, dist)
    return min(1., fsum(mass[obs-offset:])), min(1., float(mass[-1]))


def holm(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    out, prev = [1.]*len(order), 0.
    for i, j in enumerate(order):
        if not 0 <= values[j] <= 1:
            raise ValueError("Invalid conditional probability")
        prev = max(prev, min(1., (len(values)-i)*values[j]))
        out[j] = prev
    return out


def phased(calls, other, strata):
    """Require every allele to follow the rest, on the same chosen copy."""
    m = len(calls)
    n = calls.sum(axis=0)
    complete = n == m
    count = int(complete.sum())
    p, opposite = 0., []
    for x, y in zip(calls, other):
        rest = (n-x) == m-1
        if count and p < 1:
            p = max(p, conditional(rest, x, strata)[0])
        opposite.append(int((rest & y).sum()))
    return dict(copies=count, other_max=max(opposite), populations=len(np.unique(strata[complete])),
                p=p if count else 1.)


def two_copy(draws, maf, n_train):
    """Fixed exact template, independent background. Compress identical emission ratios.

    With probability 1/2 each call on a heterozygote samples the other copy.
    The posterior is undefined where the visible block is entirely missing.
    """
    mu = ERROR_RATE + (1-2*ERROR_RATE)*maf
    rates = np.stack([mu, (mu+1-ERROR_RATE)*.5, np.full_like(mu, 1-ERROR_RATE)])
    ll = (draws == 1).T @ np.log(rates).T + (draws == 0).T @ np.log1p(-rates).T
    has = (draws >= 0).any(axis=0)
    if not has[:n_train].any():
        return np.full(len(has), np.nan), None
    # The two relative log likelihoods take at most 3**m values.
    ratios = np.exp(ll[:, 1:] - ll[:, :1])
    if len(draws) <= 8:
        labels = 3**np.arange(len(draws)) @ (draws[:, :n_train]+1)
        size = np.bincount(labels)
        idx = np.zeros(len(size), dtype=int)
        idx[labels] = np.arange(len(labels))
        ok = (size > 0) & has[idx]
        r, w = ratios[idx[ok]].T, size[ok]
    else:
        r = ratios[:n_train][has[:n_train]].T
        w = np.ones(len(r[0]))
    pi = min(.1, float(maf.min()))
    for _ in range(32):
        one, two = 2*pi*(1-pi)*r[0], pi*pi*r[1]
        new = float((w @ ((one*.5+two)/((1-pi)**2+one+two)) + .5)/(w.sum()+1))
        if abs(pi-new) < 1e-8:
            pi = new
            break
        pi = new
    z = ratios @ np.array([2*pi*(1-pi), pi*pi])
    return np.where(has, z/((1-pi)**2+z), np.nan), pi


def binary_log_score(exposed, target, usable, n_train):
    """Learn two rates and evaluate each observation without refitting."""
    valid = usable & (target >= 0)
    level = exposed.astype(int)
    train = valid.copy()
    train[n_train:] = False
    counts = np.bincount(level[train], minlength=2)
    yes = np.bincount(level[train & (target == 1)], minlength=2)
    rate = (yes+.5)/(counts+1)
    p = rate[level]
    return np.where(valid, np.log(np.where(target == 1, p, 1-p)), 0.), valid


def predict(draws, maf, target, n_train, strata, sites):
    """Predict a hidden position in new components. The target never enters exposure."""
    visible = np.arange(len(draws)) != target
    x, y = draws[visible], draws[target]
    post, pi = two_copy(x, maf[visible], n_train)
    seen = (x == 1).any(axis=0)
    case = seen & (post >= .10)
    usable = case | (~seen & np.isfinite(post))
    ll, valid = binary_log_score(case, y, usable, n_train)
    base, _ = binary_log_score(np.zeros_like(case), y, usable, n_train)
    train = slice(None, n_train)
    test = slice(n_train, None)
    best = None
    for j in np.flatnonzero(visible):
        mark = draws[j]
        score, jointly = binary_log_score(mark == 1, y, usable & (mark >= 0), n_train)
        gain = float((score-base)[train][jointly[train]].sum())
        if best is None or gain > best[0]:
            best = gain, j, score, jointly
    _, j, score, jointly = best
    eligible = valid[test]
    first, second = case[test][eligible], y[test][eligible] == 1
    p, floor = conditional(first, second, strata[eligible])
    hits = case[test] & (y[test] == 1)
    common = jointly[test]
    return dict(visible_pi=pi, measured=int(eligible.sum()), exposed=int(first.sum()),
                target_minor=int(second.sum()), hits=int(hits.sum()), sites=len(set(sites[hits])),
                p=p, floor=floor, gain=float((ll-base)[test].sum()), single=int(j),
                paired=int(common.sum()), over_single=float((ll-score)[test][common].sum()))


def dosage_calls(gamma, observed, k):
    """Classify copies of template k while summing over all competing partners."""
    two = gamma[:, k, k]
    one = gamma[:, k, :].sum(1) + gamma[:, :, k].sum(1) - 2*two
    p = np.column_stack([1-one-two, one, two])
    return np.where((p.max(axis=1) >= .8) & (observed >= 6), p.argmax(axis=1), -1).astype(np.int8)


def outward(dose, targets, left):
    """Rank rare observations by excess outside a completely withheld anchor window."""
    present = dose >= 0
    carrier = dose > 0
    m = (targets == 1).astype(np.float32)
    obs = (targets >= 0).astype(np.float32)
    e = (obs @ carrier).astype(float) * (m @ present) / np.maximum(1, obs @ present)
    score = (m @ carrier - e) / np.sqrt(1+e)
    arms = []
    for side in (left, ~left):
        ix = np.flatnonzero(side & (score > 0))
        arms.append(sorted(ix[np.argsort(-score[ix], kind="stable")[:3]].tolist()))
    groups = [a for a in arms if len(a) == 3]
    if all(arms) and sum(map(len, arms)) >= 3:
        groups.append(arms[0]+arms[1])
    return groups


def dose_prediction(dose, draws, n, strata, sites):
    """Outside-block validation, preserving the three separate dose denominators."""
    stats = []
    for y in draws:
        ll, valid = binary_log_score(dose > 0, y, dose >= 0, n)
        base, _ = binary_log_score(np.zeros_like(dose, bool), y, dose >= 0, n)
        keep = valid[n:]
        p, floor = conditional(dose[n:][keep] > 0, y[n:][keep] == 1, strata[keep])
        hits = (dose[n:] > 0) & (y[n:] == 1)
        counts = np.bincount(dose[n:][keep], minlength=3)
        yes = np.bincount(dose[n:][keep & (y[n:] == 1)], minlength=3)
        stats.append(dict(p=p, floor=floor, hits=int(hits.sum()), sites=len(set(sites[hits])),
                          measured=counts.tolist(), yes=yes.tolist(), gain=float((ll-base)[n:].sum())))
    return stats


def strict_calls(draws, maf, n):
    post, _ = two_copy(draws, maf, n)
    return ((post >= .80) & ((draws >= 0).sum(axis=0)*2 >= len(draws))
            & ((draws == 1).sum(axis=0) >= 2))


def shuffle_rows(rng, data, labels):
    """Permute each marker separately, with one fixed partition of the people."""
    dest = np.empty_like(data)
    for s in np.unique(labels):
        idx = np.flatnonzero(labels == s)
        dest[:, idx] = rng.permuted(data[:, idx], axis=1)
    return dest
