"""Four-component association measurements on supplied family observations."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


# AB|CD, AC|BD and AD|BC. Paired entries always belong to the same split.
LEFT = (0, 2, 0, 1, 0, 1)
RIGHT = (1, 3, 2, 3, 3, 2)


def quartet_delta(distances: np.ndarray) -> np.ndarray:
    """Four-point departure for rows of six distances in LEFT/RIGHT order."""
    sums = np.sort(distances.reshape(-1, 3, 2).sum(axis=2), axis=1)
    span = sums[:, 2] - sums[:, 0]
    return np.divide(sums[:, 2] - sums[:, 1], span,
                     out=np.full(len(span), np.nan), where=span > 1e-12)


@dataclass(frozen=True)
class Quartets:
    complete: np.ndarray
    variable: np.ndarray
    winner: np.ndarray
    margin: np.ndarray
    delta: np.ndarray


def normalize(values, coverage, chroms, covariates, train, adjusted, *, min_rows=80):
    """Scale both roles using only catalog data of that period, retaining NaN masks."""
    out = np.full_like(values, np.nan, dtype=np.float32)
    for i, vec in enumerate(values):
        ok = np.isfinite(vec)
        fit = ok & train
        if fit.sum() < min_rows:
            continue
        y = vec.astype(np.float64)
        if adjusted:
            x0 = covariates[chroms[i]]
            extra = () if coverage is None else (coverage[i],)
            x = np.column_stack((np.ones(len(y)), x0, *extra))
            design = x[fit]
            gram = design.T @ design
            diag = np.arange(1, len(gram))
            gram[diag, diag] += 1.0
            y -= x @ np.linalg.solve(gram, design.T @ y[fit])
        sd = float(y[fit].std())
        if sd > 1e-10:
            out[i] = np.clip((y - y[fit].mean()) / sd, -3, 3)
    return out


def measure(x: np.ndarray, *, min_rows: int, min_effective: int, gap: float) -> Quartets:
    """Score a batch (quartet, component, family), always on the same complete families."""
    values = np.asarray(x, dtype=np.float64)
    if values.ndim != 3 or values.shape[1] != 4:
        raise ValueError("Expected a quartet by four by family array")
    mask = np.isfinite(values).all(axis=1)
    n = mask.sum(axis=1)
    values = np.where(mask[:, None], values, 0.0)
    mean = values.sum(axis=2) / np.maximum(n[:, None], 1)
    values -= mean[:, :, None] * mask[:, None]
    pos = np.maximum(values, 0)
    eff = pos.sum(axis=2) ** 2 / np.maximum((pos * pos).sum(axis=2), 1e-20)
    norms = np.sqrt((values * values).sum(axis=2))
    variable = (norms.min(axis=1) > 1e-10) & (eff.min(axis=1) >= min_effective - 1e-10)
    enough = (n >= min_rows) & variable
    values /= np.maximum(norms[:, :, None], 1e-12)
    corr = np.clip((values @ values.transpose(0, 2, 1))[:, LEFT, RIGHT], -1, 1)
    scores = corr.reshape(-1, 3, 2).mean(axis=2)
    ranked = np.sort(scores, axis=1)
    margin = ranked[:, 2] - ranked[:, 1]
    winner = np.where(enough & (margin >= gap) & (margin > 0), scores.argmax(axis=1), -1)
    delta = quartet_delta(np.sqrt(2.0 * (1.0 - corr)))
    return Quartets(n, variable, winner, margin, np.where(enough, delta, np.nan))


def preferred_gain(x: np.ndarray, winner: np.ndarray) -> np.ndarray:
    """Preferred mean pair product minus the two alternatives, one value per family."""
    if np.any((winner < 0) | (winner > 2)):
        raise ValueError("No decisive discovery pairing")
    products = (x[:, LEFT] * x[:, RIGHT]).reshape(len(x), 3, 2, x.shape[-1]).mean(axis=2)
    chosen = products[np.arange(len(x)), winner]
    return 1.5 * chosen - 0.5 * products.sum(axis=1)


def site_means(sums: np.ndarray, counts: np.ndarray, sites: np.ndarray) -> np.ndarray:
    ok = counts > 0
    _, index = np.unique(sites[ok], return_inverse=True)
    return np.bincount(index, weights=sums[ok] / counts[ok]) / np.bincount(index)


def sign_reference(effects: np.ndarray, *, seed: int, draws: int) -> float:
    """One-sided random site signs, with the observed result in the denominator."""
    if len(effects) == 0 or not np.isfinite(effects).all():
        raise ValueError("Expected finite site effects")
    rng = np.random.default_rng(seed)
    exceed = 0
    observed = effects.sum()
    for start in range(0, draws, 256):
        signs = 2 * rng.integers(0, 2, size=(min(256, draws - start), len(effects)), dtype=np.int8) - 1
        exceed += int(((signs * effects).sum(axis=1) >= observed).sum())
    return (exceed + 1) / (draws + 1)


def permute_features(x: np.ndarray, strata: np.ndarray, *, seed: int) -> np.ndarray:
    """Independently exchange each feature including missingness within a stratum."""
    rng = np.random.default_rng(seed)
    out = x.copy()
    for level in np.unique(strata):
        idx = np.flatnonzero(strata == level)
        if len(idx) > 1:
            out[:, idx] = rng.permuted(x[:, idx], axis=1)
    return out
