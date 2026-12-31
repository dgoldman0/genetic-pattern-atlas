"""Recurrence of cross-chromosome triples conditional on individual state counts."""
from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from random import Random


def allocations(left, right, chrom, *, profile):
    """Yield equiprobable positive sets after conditional whole-chromosome exchanges.

    An empty partner also represents an unmatched person. The no-swap assignment
    comes first. Equal positive sets integrate out a constant factor of two each.
    """
    def blocks(row):
        by_chrom = defaultdict(set)
        for j in row:
            if not 0 <= j < len(chrom) or j in by_chrom[chrom[j]]:
                raise ValueError("Invalid or duplicate state")
            by_chrom[chrom[j]].add(j)
        return by_chrom

    a, b = blocks(left), blocks(right)
    same = set()
    changes = []
    for c in sorted(a.keys() | b.keys()):
        if a[c] == b[c]:
            same.update(a[c])
        else:
            changes.append((a[c], b[c]))
    if len(changes) > 22:
        raise ValueError("Expected at most 22 autosomes")

    def sizes(blocks):
        return sorted(map(len, blocks))

    target = sizes(pair[0] for pair in changes), sizes(pair[1] for pair in changes)
    for flips in product((0, 1), repeat=len(changes)):
        first = [pair[f] for pair, f in zip(changes, flips)]
        if sum(map(len, first)) != len(left) - len(same):
            continue
        second = [pair[1-f] for pair, f in zip(changes, flips)]
        if profile and (sizes(first), sizes(second)) != target:
            continue
        yield tuple(sorted(same.union(*first))), tuple(sorted(same.union(*second)))


def triples(row, chrom):
    """Every constituent is an exact state, and every chromosome occurs once."""
    return frozenset((i, j, k) for i, j, k in combinations(sorted(row), 3)
                     if len({chrom[i], chrom[j], chrom[k]}) == 3)


def possibilities(pairs, chrom, *, profile):
    """Enumerate a sample by independent matched pair, retaining multiplicities."""
    spaces = []
    chance_absent = defaultdict(lambda: Fraction(1))
    changing = 0
    for left, right in pairs:
        options = tuple((triples(a, chrom), triples(b, chrom))
                        for a, b in allocations(left, right, chrom, profile=profile))
        if not options:
            raise ValueError("Missing original orientation")
        counts = Counter(t for a, b in options for t in a | b)
        if not counts:
            continue
        changing += any(n < len(options) for n in counts.values())
        for t, n in counts.items():
            chance_absent[t] *= Fraction(len(options) - n, len(options))
        spaces.append(options)
    present = {t: 1 - p for t, p in chance_absent.items()}
    return spaces, present, changing


def _encode(spaces, bits):
    """Keep only triples attainable in both samples. One bit per shared identity."""
    def mask(row):
        return sum(bits.get(t, 0) for t in row)

    result = []
    for options in spaces:
        ways = [(mask(a), mask(b)) for a, b in options]
        if any(a or b for a, b in ways):
            result.append(ways)
    return result


def _draw(spaces, rng=None):
    seen = repeated = 0
    rows = []
    for options in spaces:
        pair = options[0] if rng is None or len(options) == 1 else rng.choice(options)
        for row in pair:
            if row:
                rows.append(row)
                repeated |= seen & row
                seen |= row
    return seen, repeated, rows


MEASURES = ("shared", "fixed_discovery", "fixed_evaluation", "drop_one",
            "evaluation_witnesses", "multiple_both")


def _scores(x, y, fixed_x, fixed_y):
    shared = x[0] & y[0]
    loss = 0
    for _, repeated, rows in (x, y):
        sole = shared & ~repeated
        loss = max(loss, max(((r & sole).bit_count() for r in rows), default=0))
    return (shared.bit_count(), (fixed_x & y[0]).bit_count(), (x[0] & fixed_y).bit_count(),
            shared.bit_count() - loss, sum(bool(r & shared) for r in y[2]),
            (x[1] & y[1]).bit_count())


def compare(discovery, evaluation, chrom, *, profile, draws, seed):
    """Return exact support and expectation, observed scores and joint control draws."""
    if draws < 1:
        raise ValueError("Expected a positive draw count")
    a, pa, ma = possibilities(discovery, chrom, profile=profile)
    b, pb, mb = possibilities(evaluation, chrom, profile=profile)
    possible = sorted(pa.keys() & pb.keys())
    bits = {t: 1 << i for i, t in enumerate(possible)}
    x, y = _encode(a, bits), _encode(b, bits)
    observed_x, observed_y = _draw(x), _draw(y)
    fixed = observed_x[0], observed_y[0]
    actual = _scores(observed_x, observed_y, *fixed)
    probabilities = [pa[t] * pb[t] for t in possible]
    support = dict(discovery_changing_pairs=ma, evaluation_changing_pairs=mb,
                   possible=len(possible), forced=probabilities.count(1),
                   expected=float(sum(probabilities)),
                   discovery_mutable=sum(bool(bits[t] & fixed[0] & fixed[1]) and pa[t] < 1
                                         for t in possible),
                   evaluation_mutable=sum(bool(bits[t] & fixed[0] & fixed[1]) and pb[t] < 1
                                          for t in possible))
    rng = Random(seed)
    controls = [_scores(_draw(x, rng), _draw(y, rng), *fixed) for _ in range(draws)]
    return support, actual, controls
