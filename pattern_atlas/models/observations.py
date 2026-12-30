"""Observation summaries on aligned family by member matrices."""
from collections import Counter
from itertools import combinations

import numpy as np


def pair_counts(observed, flags, minor, sites):
    """Return counts in upper-triangle order, one row per family in the input.

    Report jointly measured families, both flags, both minor-call rules and
    distinct sites among families with both flags. Keep zero support explicit.
    """
    if (observed.ndim != 2 or sites.shape != (len(observed),)
            or any(x.shape != observed.shape or x.dtype != np.bool_ for x in (flags, minor, observed))):
        raise ValueError("Expected aligned boolean observations and one site per row")
    if not (np.all(minor <= flags) and np.all(flags <= observed)):
        raise ValueError("Unexpected support without observations")
    out = []
    for i,j in combinations(range(flags.shape[1]),2):
        common = flags[:,i] & flags[:,j]
        out.append([int((observed[:,i] & observed[:,j]).sum()), int(common.sum()),
                    int((minor[:,i] & minor[:,j]).sum()), len(set(sites[common].tolist()))])
    return out


def location_counts(values, hit, measured, limit=None):
    counts = Counter(values[hit].tolist())
    denom = Counter(values[measured].tolist())
    keys = sorted(denom, key=lambda name: (-counts[name], -denom[name], name))
    if limit is not None:
        keys = [k for k in keys if counts[k]][:limit]
    return [[k, counts[k], denom[k]] for k in keys]
