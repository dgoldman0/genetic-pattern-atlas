"""Phased states, chromosome-preserving controls and population-spanning groups."""
from __future__ import annotations

import numpy as np


def modal_state(alleles):
    """Select the modal haplotype on a short block, breaking ties by binary order."""
    if not 0 < len(alleles) <= 16 or alleles.ndim != 3 or alleles.shape[2] != 2:
        raise ValueError("Expected a short phased diploid block")
    if not np.isin(alleles, (0, 1)).all():
        raise ValueError("Incomplete allele block")
    powers = 1 << np.arange(len(alleles)-1, -1, -1)
    codes = np.tensordot(powers, alleles, axes=(0, 0))
    winner = np.bincount(codes.ravel()).argmax()
    return ((winner & powers) != 0).astype(int), codes == winner


def correlation(a, b, minimum):
    """Pairwise correlation with an explicit observation count and variance gate."""
    keep = np.isfinite(a) & np.isfinite(b)
    n = int(keep.sum())
    if n < minimum:
        return n, None
    x, y = a[keep].astype(float), b[keep].astype(float)
    x -= x.mean()
    y -= y.mean()
    xx, yy = x @ x, y @ y
    if min(xx, yy) <= 1e-10*n:
        return n, None
    return n, float((x @ y) / np.sqrt(xx * yy))


def local_states(cm, haplotypes, fit, *, adjacent=False):
    """Fit one phased state on each side of consecutive half-centimorgan intervals."""
    bins = np.floor(cm * 4).astype(int)
    for interval in np.unique(bins // 2):
        before = np.flatnonzero(bins == 2*interval)
        left = before[-4:] if adjacent else before[:4]
        right = np.flatnonzero(bins == 2*interval + 1)[:4]
        if min(len(left), len(right)) < 4:
            continue
        a, x = modal_state(haplotypes[left][:, fit])
        b, y = modal_state(haplotypes[right][:, fit])
        r = correlation(x.ravel(), y.ravel(), 2)[1]
        if r is not None:
            yield interval/2, np.r_[left, right], np.r_[a, b], [float(x.mean()), float(y.mean())], r


def exchange(values, chromosomes, strata, rng):
    """Move all windows of one chromosome together, preserving strata and masks."""
    out = np.empty_like(values)
    for chrom in np.unique(chromosomes):
        cols = np.flatnonzero(chromosomes == chrom)
        for level in np.unique(strata):
            rows = np.flatnonzero(strata == level)
            out[np.ix_(rows, cols)] = values[np.ix_(rng.permutation(rows), cols)]
    return out


def select_groups(dosages, chromosomes, limit):
    """Greedy positive cliques with disjoint input windows and distinct chromosomes."""
    x = dosages.astype(float) - dosages.mean(axis=0)
    norms = np.linalg.norm(x, axis=0)
    x /= np.where(norms > 0, norms, 1)
    r = x.T @ x
    r[chromosomes[:, None] == chromosomes] = -np.inf
    chosen = []
    for _ in range(limit):
        pair = np.unravel_index(r.argmax(), r.shape)
        if r[pair] <= 0:
            break
        group = sorted(map(int, pair))
        while len(group) < 4:
            weakest = r[group].min(axis=0)
            if weakest.max() <= 0:
                return chosen
            group.append(int(weakest.argmax()))
        chosen.append(group)
        r[group, :] = -np.inf
        r[:, group] = -np.inf
    return chosen


def mean_links(values, group):
    links = [correlation(values[:, a], values[:, b], 2)[1]
             for i, a in enumerate(group) for b in group[:i]]
    return float(np.mean(links)) if links and None not in links else None


def control_range(score, controls):
    valid = [x for x in controls if x is not None]
    return dict(evaluable=len(valid), attempts=len(controls),
                limits=[min(valid), float(np.median(valid)), max(valid)] if valid else None,
                exceeds=bool(valid and len(valid) == len(controls) and score is not None
                             and score > max(0., max(valid))))


def agreement(draws, state, minimum):
    """Score only observed alleles. Negative entries denote unavailable draws."""
    if (draws.ndim != 2 or draws.shape[1:] != state.shape or not 1 <= minimum <= len(state)
            or not np.isin(state, (0, 1)).all() or not np.isin(draws, (-1, 0, 1)).all()):
        raise ValueError("Expected aligned single draws and a binary state")
    n = (draws >= 0).sum(axis=1)
    matches = (draws == state).sum(axis=1)
    return np.divide(matches, n, out=np.full(len(n), np.nan), where=n >= minimum)


def direct_score(values, group, minimum):
    """Measure association between two anchors and two targets, requiring all four."""
    predictors = values[:, group[:2]].mean(axis=1)
    targets = values[:, group[2:]].mean(axis=1)
    return correlation(predictors, targets, minimum)


def nominate(values, chromosomes, group, minimum, number=2):
    """Rank available candidates against a complete group on the supplied rows."""
    reference = values[:, group].mean(axis=1)
    used = set(chromosomes[group])
    eligible = []
    tested = 0
    for j, chrom in enumerate(chromosomes):
        if chrom in used:
            continue
        n, r = correlation(reference, values[:, j], minimum)
        if r is not None:
            tested += 1
            if r > 0:
                eligible.append((r, j, n))
    winners = []
    for r, j, n in sorted(eligible, key=lambda item: (-item[0], item[1])):
        if chromosomes[j] not in used:
            used.add(chromosomes[j])
            winners.append(dict(window=j, r=r, n=n))
            if len(winners) == number:
                break
    return dict(tested=tested, positive=len(eligible), winners=winners)


def compare_extension(values, group, extra, minimum):
    """Compare equal-weight forecasts of the targets on identical complete rows."""
    if len(group) != 4 or len(extra) != 2 or len(set(group + extra)) != 6:
        raise ValueError("Expected four distinct members and two distinct nominees")
    complete = values[:, group + extra]
    observed = complete[np.isfinite(complete).all(axis=1)]
    targets = observed[:, 2:4].mean(axis=1)
    n, direct = correlation(observed[:, :2].mean(axis=1), targets, minimum)
    _, extended = correlation(observed[:, [0, 1, 4, 5]].mean(axis=1), targets, minimum)
    gain = None if direct is None or extended is None else extended - direct
    return dict(n=n, direct=direct, extended=extended, gain=gain)
