"""Project synthetic allele changes onto frozen reference axes with fixed masks."""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from ..models.baselines import PCAModel, project_pca_ridge


@dataclass
class Overlay:
    """Exact changes to observed-marker ridge projections, by synthetic source class."""

    scores: np.ndarray
    coverage: np.ndarray
    weights: np.ndarray
    original: np.ndarray
    slots: np.ndarray

    def project(self, classes, draws):
        rows = np.arange(len(classes))
        pcs = self.scores[classes, rows]
        if len(self.slots):
            delta = draws[:, self.slots] - self.original[classes, rows]
            pcs += np.einsum("ij,ijk->ik", delta, self.weights)
        return pcs


def packed_draws(x):
    """Pack a small synthetic panel for an independent call to Discovery."""
    raw = np.where(x < 0, 3, 2*x).astype(np.uint8)
    raw = np.pad(raw, ((0, 0), (0, -raw.shape[1] % 4)), constant_values=3)
    return np.bitwise_or.reduce(raw.reshape(len(x), -1, 4) << np.array([6, 4, 2, 0], np.uint8), axis=2)


def build_overlay(model: PCAModel, columns, backgrounds, marker_banks, *, keep=10):
    """Cache the linear response of each simulated genome to every target marker.

    Backgrounds are single draws coded -1/0/1, with an identical mask for each
    source class. Compare post-insertion projections to a direct packed replay.
    """
    n_classes, n, m = backgrounds.shape
    k = model.V.shape[1]
    if m != len(columns) or keep > k or np.any(np.diff(columns) <= 0):
        raise ValueError("Unexpected projection axes")
    ix = np.searchsorted(columns, model.cols)
    if not np.array_equal(columns[ix], model.cols):
        raise ValueError("Missing ancestry markers")
    lookup = {int(c): j for j, c in enumerate(model.cols)}
    parts = []
    for bank in marker_banks:
        slots = np.array([i for i, c in enumerate(bank) if c in lookup], dtype=int)
        sel = np.array([lookup[bank[i]] for i in slots], dtype=int)
        parts.append((slots, sel, np.empty((n, len(sel), keep))))
    scores = np.empty((n_classes, n, keep))
    coverage = np.empty(n)
    v = model.V
    outer = (v[:, :, None] * v[:, None, :]).reshape(len(v), -1)
    for begin in range(0, n, 256):
        rows = slice(begin, begin+256)
        obs = backgrounds[0, rows][:, ix] >= 0
        coverage[rows] = obs.mean(axis=1)
        # Same ridge system as project_pca_ridge. The mask fixes the matrix.
        gram = (obs @ outer).reshape(-1, k, k) + .01 * np.eye(k)
        inv = np.linalg.inv(gram)[:, :keep]
        for i in range(n_classes):
            x = backgrounds[i, rows][:, ix]
            if not np.array_equal(x >= 0, obs):
                raise ValueError("Background masks differ")
            rhs = np.where(obs, (x - model.mu) / model.sd, 0.) @ v
            scores[i, rows] = (inv @ rhs[..., None])[..., 0]
        for _, sel, w in parts:
            if len(sel):
                response = inv @ (v[sel] / model.sd[sel, None]).T
                w[rows] = response.transpose(0, 2, 1) * obs[:, sel, None]

    check = min(n, 32)
    error = 0.
    results = []
    for bank, (slots, sel, w) in zip(marker_banks, parts, strict=True):
        original = backgrounds[:, :, ix[sel]]
        results.append(Overlay(scores, coverage, w, original, slots))
        # Flip every observed target in a mixture of source classes.
        classes = np.arange(check) % n_classes
        sample = backgrounds[classes, np.arange(check)][:, ix].copy()
        sample[:, sel] = np.where(sample[:, sel] < 0, -1, 1 - sample[:, sel])
        direct, cov = project_pca_ridge(
            packed_draws(sample), np.arange(check), replace(model, cols=np.arange(len(ix))))
        changed = np.zeros((check, len(bank)), dtype=np.int8)
        changed[:, slots] = sample[:, sel]
        estimate = Overlay(scores, coverage, w[:check], original, slots).project(classes, changed)
        np.testing.assert_allclose(cov, coverage[:check], atol=1e-12, rtol=0)
        np.testing.assert_allclose(estimate, direct[:, :keep], atol=1e-9, rtol=0)
        error = max(error, float(np.max(np.abs(estimate - direct[:, :keep]))))
    return results, error
