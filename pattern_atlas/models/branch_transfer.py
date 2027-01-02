"""Compare frozen haplotype models on external, partially measured single draws.

All matrices have one row per marker, with core markers followed by A, then B.
The test cohort never supplies a conditional rate or chooses a predictor.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.special import stdtr

from .linked_cores import conditional
from .recognition import TwoCopyModel, two_copy_hidden_probs, two_copy_posterior


@dataclass(frozen=True)
class Cut:
    target: int
    neighbor: int | None
    visible: tuple[int, ...]


def blocks(positions, core_size: int, paired: bool) -> list[Cut]:
    """Score each extension once. Hide the nearest defined neighbor on paired cuts."""
    if len(set(positions)) != len(positions) or len(positions) < core_size + 2:
        raise ValueError("Invalid physical positions or missing extensions")
    cuts = []
    for j in range(core_size, len(positions)):
        others = [i for i in range(len(positions)) if i != j]
        nearest = min(others, key=lambda i: (abs(positions[i] - positions[j]), positions[i]))
        neighbor = nearest if paired else None
        cuts.append(Cut(j, neighbor, tuple(i for i in others if i != neighbor)))
    return cuts


def predict(model: TwoCopyModel, draws, background, cut: Cut):
    """Use only the visible columns for both copy assignments."""
    v, j = list(cut.visible), cut.target
    visible = TwoCopyModel(theta=model.theta[:, v], pi=model.pi, error=model.error)
    posterior, _ = two_copy_posterior(draws[v].T, visible)
    return two_copy_hidden_probs(posterior, background[j, :, None], model.theta[1:, [j]],
                                 error=model.error)[:, 0]


def log_score(y, p):
    p = np.clip(p, 1e-6, 1. - 1e-6)
    return np.where(y == 1, np.log(p), np.log1p(-p))


@dataclass(frozen=True)
class SingleMarker:
    index: int
    rates: tuple[float, float]

    def predict(self, draws, fallback):
        x = draws[self.index]
        return np.where(x < 0, fallback, np.where(x == 1, self.rates[1], self.rates[0]))


def choose_single(cut: Cut, columns, train, validation, background) -> SingleMarker:
    """Historical training rates, ranked on the historical opposite half."""
    j = cut.target
    y = train[j]
    observed = validation[j] >= 0
    fits = []
    for i in cut.visible:
        rates = []
        for state in (0, 1):
            sample = y[(train[i] == state) & (y >= 0)]
            rates.append(float((sample.sum() + 0.5) / (sample.size + 1)))
        fit = SingleMarker(i, tuple(rates))
        p = fit.predict(validation, background[j])
        score = log_score(validation[j, observed], p[observed]).sum()
        fits.append((-score, columns[i], fit))
    return min(fits)[2]


def paired_gain(values, strata) -> dict:
    """One-sided cluster t approximation for a sum of paired person differences."""
    totals = np.bincount(strata, weights=values - np.mean(values))
    g = int(np.count_nonzero(np.bincount(strata)))
    gain = float(np.sum(values))
    se = math.sqrt(float(totals @ totals) * g / (g - 1)) if g > 1 else 0.
    p = float(stdtr(g - 1, -gain / se)) if se > 0 and g > 1 else 1.
    return dict(nats=gain, se=se, p=p)


def score_masks(draws, background, models, cuts, singles, boundary, strata) -> dict:
    """Keep empty observations in the denominator and report the reason for each abstention."""
    n = draws.shape[1]
    pooled = np.zeros(n)
    sides = {}
    seen = np.zeros(n, bool)
    single_missing = 0
    probabilities = []
    for name, is_a in (("a", True), ("b", False)):
        vs_one = np.zeros(n)
        vs_background = np.zeros(n)
        scored = np.zeros(n, int)
        positive = np.zeros(n, bool)
        missing = invisible = 0
        for cut, single in zip(cuts, singles, strict=True):
            j = cut.target
            if (j < boundary) != is_a:
                continue
            y = draws[j]
            measured = y >= 0
            ok = measured & (draws[list(cut.visible)] >= 0).any(axis=0)
            missing += int((~measured).sum())
            invisible += int((measured & ~ok).sum())
            scored += ok
            positive |= ok & (y == 1)
            single_missing += int((ok & (draws[single.index] < 0)).sum())
            one, two = (log_score(y, predict(m, draws, background, cut)) for m in models)
            vs_one[ok] += (two - one)[ok]
            vs_background[ok] += (two - log_score(y, background[j]))[ok]
            pooled[ok] += (two - log_score(y, single.predict(draws, background[j])))[ok]
        seen |= scored > 0
        sides[name] = dict(
            calls=int(scored.sum()), people=int((scored > 0).sum()), positives=int(positive.sum()),
            missing=missing, no_visible=invisible, strata=int(len(np.unique(strata[scored > 0]))),
            vs_one=paired_gain(vs_one, strata), vs_background=paired_gain(vs_background, strata),
        )
        probabilities.extend((sides[name]["vs_one"]["p"], sides[name]["vs_background"]["p"]))
    single_gain = paired_gain(pooled, strata)
    probabilities.append(single_gain["p"])
    sufficient = all(s["positives"] >= 20 and s["strata"] >= 20 for s in sides.values())
    return dict(**sides, vs_single=single_gain, single_fallback=single_missing,
                scored_people=int(seen.sum()), sufficient=sufficient,
                p=max(probabilities) if sufficient else 1.)


def competition(draws, core_size: int, boundary: int, strata) -> dict:
    """Conditional deficit of extension co-observations given a matching core draw.

    Both signals in a person may come from different chromosome copies.
    Restrict all margins to fully observed people and preserve their stratum.
    """
    complete = (draws >= 0).all(axis=0)
    d = draws[:, complete]
    strata = strata[complete]
    count = d[:core_size].sum(axis=0)
    core = count > 0
    a = d[core_size:boundary].any(axis=0)
    b = d[boundary:].any(axis=0)
    p_a, _ = conditional(a, core, strata)
    p_b, _ = conditional(b, core, strata)
    groups = strata[core] * (core_size + 1) + count[core]
    a, b = a[core], b[core]
    p_less, _ = conditional(a, ~b, groups)
    sizes = np.bincount(groups)
    na = np.bincount(groups, weights=a)
    nb = np.bincount(groups, weights=b)
    expected = float(np.sum(na * nb / np.maximum(sizes, 1)))
    a_only = int((a & ~b).sum())
    b_only = int((~a & b).sum())
    sufficient = min(a_only, b_only) >= 5
    return dict(complete=int(complete.sum()), core=int(core.sum()), a_only=a_only, b_only=b_only,
                joint=int((a & b).sum()), neither=int((~a & ~b).sum()), expected=expected,
                p_core_a=p_a, p_core_b=p_b, p_deficit=p_less, sufficient=sufficient,
                p=max(p_a, p_b, p_less) if sufficient else 1.)
