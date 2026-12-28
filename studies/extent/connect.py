"""Evaluate a neighboring span with a fixed distribution over core partitions and copies."""
import numpy as np

from partition import fit, integrate, scores


def overlap(c, t):
    """Usable target draws with at least one contributor at the same marker."""
    return ((t == 0) | (t == 2)) & ((c == 0) | (c == 2)).any(axis=0)


def core(c, t, params):
    score, _, mass = scores(fit(c, *params), t, *params[:2])
    return score, mass/mass.sum(axis=(1, 2), keepdims=True)


def combine(q, ratios):
    """Compare a continuation and the other copy against the background model."""
    same = (q * ratios).sum(axis=(1, 2))
    other = (q * ratios[:, :, ::-1]).sum(axis=(1, 2))
    return same, other


def evidence(q, c, t, params):
    side = fit(c, *params)
    _, _, mass = scores(side, t, *params[:2])
    # Cancel the side partition weights. Only the frozen core determines the weights here.
    ratios = 2 * mass / side[0][:, None]
    return combine(q, ratios)


def classify(same, other):
    any_copy = (same+other)/2 >= 9
    continuation = any_copy & (same >= 9*(1+other))
    opposite = any_copy & (other >= 9*(1+same))
    return any_copy, continuation, opposite


def predictions(q, c, params):
    """Hold all query alleles on this side out of fitting and prediction."""
    _, _, mu, var, _ = params
    _, bg, shared = integrate(c, mu, var)
    prior = q.sum(axis=1)
    background = prior @ bg
    linked = np.einsum('ij,ijm->m', q, shared)
    reset = prior @ shared.mean(axis=1)
    return np.stack([(background+linked)/2, (background+reset)/2, background])


def brier(q, c, t, params):
    valid = overlap(c, t)
    if valid.sum() < 10:
        return ['.']*3
    pred = predictions(q, c, params)
    losses = ((pred[:, valid] - (t[valid] == 2))**2).sum(axis=1)
    return [format(v, '.12g') for v in losses]
