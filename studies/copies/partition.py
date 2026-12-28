"""Integrate contributor partitions and the child's inherited copy before ranking."""
from itertools import product

import numpy as np

from model import ERROR, TEMPER, MARKER_CAP, BLOCK_CLIP, beta_quadrature, block_reduce


def splits(k):
    """Contributor zero labels the first copy. Every unordered split occurs once."""
    return np.array([(0,) + z for z in product((0, 1), repeat=k-1)], dtype=int)


def weights(log_mass):
    m = np.exp(log_mass - log_mass.max())
    return m / m.sum()


def integrate(c, mu, var):
    """Return contributor evidence and predictive draw probabilities per split and site.

    At a given population frequency p, each group has one latent allele. Sum it
    out separately for the two groups, then integrate p once for the whole row.
    """
    k, n = c.shape
    split = splits(k)
    p, pi = beta_quadrature(mu, var)
    effect = 1 - 2*ERROR
    one = ERROR + effect*p
    q0 = ERROR + effect*p/2
    q1 = q0 + effect/2
    zeros, ones = np.indices((k+1, k+1))[..., None]
    low = (1-p) * (1-q0)**zeros * q0**ones
    high = p * (1-q1)**zeros * q1**ones
    mass = low + high
    total0, total1 = (c == 0).sum(0), (c == 2).sum(0)
    null = (pi * (1-one)**total0[:, None] * one**total1[:, None]).sum(-1)
    evidence, background = np.empty((2, len(split), n))
    shared = np.empty((len(split), 2, n))
    for start in range(0, len(split), 32):
        idx = slice(start, start+32)
        b0, b1 = split[idx] @ (c == 0), split[idx] @ (c == 2)
        a0, a1 = total0 - b0, total1 - b1
        a, b = mass[a0, a1], mass[b0, b1]
        joint = pi * a * b
        den = joint.sum(-1)
        evidence[idx] = np.log(den / null)
        bg = (joint @ one) / den
        background[idx] = bg
        base = (joint @ q0) / den
        for j, (u, v, other) in enumerate(((a0, a1, b), (b0, b1, a))):
            x = (pi * high[u, v] * other).sum(-1) / den
            shared[idx, j] = np.where(u+v == 0, bg, base + effect*x/2)
    return evidence, background, shared


def fit(c, block, width, mu, var, rare):
    ev, bg, shared = integrate(c, mu, var)
    ll = block_reduce(ev, block, width, rare).sum(-1)
    # Store likelihood ratios for observed draws only. Missing and heterozygous
    # calls have no contribution under the original carrier study's convention.
    log_one = np.log(shared / bg[:, None])
    log_zero = np.log((1-shared) / (1-bg[:, None]))
    for arr in (log_one, log_zero):
        arr[:, :, rare] = arr[:, :, rare].clip(-MARKER_CAP, MARKER_CAP)
    return weights(ll), log_zero, log_one


def scores(fitted, t, block, width):
    """Score one copy throughout the interval. No candidate changes the fitted split weights."""
    w, log_zero, log_one = fitted
    path = np.zeros((len(t), len(w), 2))
    for b in range(width):
        i, j = np.searchsorted(block, [b, b+1])
        if i == j:
            continue
        draws = t[:, i:j]
        def contribution(mask, values):
            return (mask.astype(float) @ values[:, :, i:j].reshape(-1, j-i).T).reshape(path.shape)
        raw = contribution(draws == 0, log_zero) + contribution(draws == 2, log_one)
        path += np.clip(raw*TEMPER, -BLOCK_CLIP, BLOCK_CLIP)
    # Each path is bounded by 6 times width (at most 96 here).
    mixture = np.exp(path) * (w[:, None] / 2)
    return np.log(mixture.sum(axis=(1, 2))), path[:, 0, 0], mixture
