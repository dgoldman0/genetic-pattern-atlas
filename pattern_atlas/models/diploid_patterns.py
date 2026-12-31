"""Determine what unphased diploid genotypes imply about an exact allele string."""
from __future__ import annotations

import numpy as np

MISSING, EXCLUDED, POSSIBLE, CERTAIN = -1, 0, 1, 2


def bounds(dose):
    """First axis holds sites. Missing data abstain even if another site excludes.

    A target allele in a heterozygote can reside on either homolog. With
    two such sites the two target alleles can always be placed in trans.
    """
    low = np.min(dose, axis=0)
    return np.where(low > 0, 1 + ((dose == 1).sum(axis=0) < 2), low).astype(np.int8)


def transmissions(father, mother, child):
    """Return the child's paternal and maternal alleles resolved at each site."""
    good = (father >= 0) & (mother >= 0) & (child >= 0)
    p = np.full(child.shape, -1, dtype=np.int8)
    m = p.copy()
    count = np.zeros_like(p)
    for a in (0, 1):
        for b in (0, 1):
            use = good & (father != 2*(1-a)) & (mother != 2*(1-b)) & (child == a+b)
            p[use], m[use] = a, b
            count += use
    p[count != 1] = m[count != 1] = -1
    return np.stack((p, m), axis=-1), good & (count == 0)


def read_dosage(ref, alt):
    """Equal-prior binomial call for independent reads. Return alternate dosage."""
    f = np.array([.005, .5, .995])
    ll = np.asarray(ref)[..., None]*np.log1p(-f) + np.asarray(alt)[..., None]*np.log(f)
    support = np.exp(ll-ll.max(axis=-1, keepdims=True)).sum(axis=-1)
    ok = (ref.astype(int)+alt >= 8) & (support <= 1/.99)
    return np.where(ok, ll.argmax(axis=-1), -1).astype(np.int8)


def orient(x, first):
    """Express dosages relative to a target allele without changing missingness."""
    return np.where((x < 0) | first, x, 2-x)


def first_agreement(same, left_minor, right_minor, phased):
    """Phased splits use assay order. Ancient-only splits use minor indicators."""
    return int(same) ^ int(not phased and left_minor != right_minor)


def copies(gt, target):
    """Return per-copy matches, with unknown for any incomplete chromosome."""
    ok = (gt >= 0).all(axis=0)
    match = (gt == np.asarray(target).reshape((-1,) + (1,)*(gt.ndim-1))).all(axis=0)
    return np.where(ok, match, -1).astype(np.int8)


def joint_bounds(core, a, b):
    """Bound each oriented core-plus-tag string, ordered 00, 01, 10, 11.

    Core status preserves the only heterozygosity information needed for
    the new lower bound except whether a certain core is fully homozygous.
    Therefore take the entire core dosage matrix as input.
    """
    return np.stack([bounds(np.concatenate((core, np.stack((x, y))), axis=0))
                     for x in (orient(a, False), a) for y in (orient(b, False), b)])


def permute_sites(rng, groups):
    """Return independent within-group permutations of individuals at each site."""
    order = np.empty_like(groups, dtype=np.int32)
    for g in np.unique(groups[0]):
        idx = np.flatnonzero(groups[0] == g)
        order[:, idx] = rng.permuted(np.broadcast_to(idx, (len(groups), len(idx))), axis=1)
    return order
