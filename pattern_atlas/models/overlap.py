"""Joint search for two four-part groups sharing one pair among twelve loci."""
from __future__ import annotations

from functools import lru_cache
from itertools import combinations
from math import sqrt

PAIRS = tuple(combinations(range(12), 2))
INDEX = {p: i for i, p in enumerate(PAIRS)}
UNIT = 1_000_000


def index(i, j):
    return INDEX[min(i, j), max(i, j)]


def proposals(choice):
    """The core goes first. Interchanging the last two pairs has no effect."""
    if choice is None:
        return ()
    c, a, b = choice[:2], choice[2:4], choice[4:]
    return tuple(sorted(tuple(sorted((*c, *p))) for p in (a, b)))


def pair_indices(choice):
    """Three internal pairs followed by three blocks of four cross comparisons."""
    c, a, b = choice[:2], choice[2:4], choice[4:]
    return (index(*c), index(*a), index(*b),
            *(index(i, j) for s, t in ((c, a), (c, b), (a, b)) for i in s for j in t))


@lru_cache(maxsize=1)
def candidates():
    """Build once before forking. All orderings are canonical, including private pair order."""
    import numpy as np

    choices = []
    for c in PAIRS:
        rest = [p for p in PAIRS if not set(p).intersection(c)]
        for a, b in combinations(rest, 2):
            if not set(a).intersection(b):
                choices.append(c + a + b)
    rows = np.asarray([pair_indices(x) for x in choices], dtype=np.intp).T.copy()
    rows.flags.writeable = False
    return tuple(choices), rows


def measurements(block):
    """Store integer millionths. Keep the original edge tests at full precision."""
    from .association_graph import supported

    scores = []
    passed = []
    for x, limit in zip(block, (3., 1.5), strict=True):
        stats = [supported(x, *p) for p in PAIRS]
        scores.append([None if s is None else round(s.z * UNIT) for s in stats])
        passed.append([i for i, s in enumerate(stats) if s is not None and s.z >= limit])
    return scores, passed


def nominate(discovery):
    """Maximize the integer equivalent of the discovery score. Ties abstain."""
    import numpy as np

    choices, idx = candidates()
    z = np.asarray(discovery, dtype=float)
    # Four times the specified score. All nonmissing entries are exact small integers.
    score = 14*z[idx[0]] + 7*(z[idx[1]] + z[idx[2]])
    for links in idx[3:11]:
        score += 4*z[links]
    # The last four comparisons establish measurability only. Negative scores
    # across the private pairs confer no discovery advantage.
    if np.isnan(z).any():
        score[~np.isfinite(z[idx[11:]]).all(axis=0)] = np.nan
    valid = np.isfinite(score)
    n = int(valid.sum())
    if not n:
        return None, 0
    winners = np.flatnonzero(score == score[valid].max())
    return (choices[winners[0]] if len(winners) == 1 else None), n


def components(scores, choice):
    values = [scores[k] for k in pair_indices(choice)]
    if None in values:
        return None
    c, a, b = values[:3]
    left, right, cross = (sum(values[k:k+4])/2 for k in (3, 7, 11))
    return (c/2, a, b, left, right, (left + right - 2*cross)/sqrt(6))


def evaluate(scores, choice):
    """Verify the single discovery nomination. Never select using the held-out data."""
    if choice is None:
        return None, "no_nomination"
    d, h = (components(role, choice) for role in scores)
    if d is None:
        raise ValueError("Unsupported discovery nomination")
    if h is None:
        return None, "unsupported"
    if min(h) <= 0:
        return None, "nonpositive"
    combined = [(2*x+y)/(sqrt(5)*UNIT) for x, y in zip(d, h, strict=True)]
    limiting = ("core", "private", "private", "attachment", "attachment", "separation")
    return round(min(combined), 6), limiting[combined.index(min(combined))]


def search(block):
    scores, passed = measurements(block)
    choice, eligible = nominate(scores[0])
    score, reason = evaluate(scores, choice)
    return dict(scores=scores, passed=passed, choice=choice, eligible=eligible, score=score, reason=reason)


def supplement(original, result, cutoff):
    if result["score"] is None or result["score"] <= cutoff:
        return original
    return tuple(sorted(set(original).union(proposals(result["choice"]))))


def separated(result, cutoff):
    """Require weak cross-association relative to the independent-participation model."""
    if result["score"] is None or result["score"] <= cutoff:
        return False
    links = pair_indices(result["choice"])
    def contrast(role):
        attachment = sum(role[k] for k in links[3:11])/8
        crossing = sum(role[k] for k in links[11:])/2
        return (attachment-crossing)/(UNIT*sqrt(9/8))
    d, h = map(contrast, result["scores"])
    return min(d, h) > 0 and (2*d+h)/sqrt(5) > 3
