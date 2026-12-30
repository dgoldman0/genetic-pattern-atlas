"""Experimental reconstruction of overlapping modules from replicated associations."""
from __future__ import annotations

from itertools import combinations

import numpy as np

from .correlations import correlation_stats


def supported(x, i, j):
    valid = np.isfinite(x[:, i]) & np.isfinite(x[:, j])
    stat = correlation_stats(x[:, i], x[:, j], valid, min_n=80)
    return stat if stat and stat.min_block_carriers >= 8 - 1e-10 else None


def replicated_edges(discovery, held):
    """Screen all pairs by exact-mask sufficient statistics, then check effective counts."""
    valid = np.isfinite(discovery).astype(float)
    x = np.nan_to_num(discovery, nan=0.)
    n = valid.T @ valid
    sums = x.T @ valid
    ss = np.maximum(0., (x*x).T @ valid - sums**2 / np.maximum(n, 1))
    cov = x.T @ x - sums*sums.T / np.maximum(n, 1)
    r = cov / np.maximum(1e-18, np.sqrt(ss*ss.T))
    z = np.arctanh(np.clip(r, -.995, .995)) * np.sqrt(np.maximum(n-3, 0))
    edges = []
    for i, j in zip(*np.where(np.triu((n >= 80) & (z >= 3.-1e-8), 1))):
        a = supported(discovery, i, j)
        if a and a.z >= 3.:
            b = supported(held, i, j)
            if b and b.z >= 1.5:
                edges.append((int(i), int(j)))
    return edges


def maximal_groups(edges, minimum=4):
    """Enumerate maximal cliques, retaining common members of competing groups."""
    adjacent = {}
    for i, j in edges:
        adjacent.setdefault(i, set()).add(j)
        adjacent.setdefault(j, set()).add(i)

    def visit(group, todo, done):
        if len(group) + len(todo) < minimum:
            return
        if not todo and not done:
            yield tuple(sorted(group))
            return
        pivot = max(todo | done, key=lambda i: len(adjacent[i] & todo))
        for v in sorted(todo - adjacent[pivot]):
            yield from visit(group + (v,), todo & adjacent[v], done & adjacent[v])
            todo.remove(v)
            done.add(v)

    return tuple(sorted(visit((), set(adjacent), set())))


def quiet_gap(blocks, group):
    """Require observed low correlation of all six pairs in both roles."""
    if len(group) != 4:
        return False
    for x in blocks:
        for i, j in combinations(group, 2):
            stat = supported(x, i, j)
            if stat is None or abs(np.tanh(stat.zeta)) >= .10:
                return False
    return True


def transitions(groups, blocks):
    """Propose only unambiguous covers and one-to-one continuations."""
    events = []
    for t, (before, after) in enumerate(zip(groups, groups[1:])):
        options = []
        for wholes, parts, reverse in ((before, after, False), (after, before, True)):
            for w in wholes:
                for a, b in combinations(parts, 2):
                    if set(a) & set(b) and set(a) | set(b) == set(w):
                        options.append(("fusion", (a, b), (w,)) if reverse
                                       else ("branching", (w,), (a, b)))
        used, taken = set(), set()
        for kind, src, dst in options:
            if not any((set(s) & set(src) or set(d) & set(dst)) and (s, d) != (src, dst)
                       for _, s, d in options):
                events.append((kind, t, src, t+1, dst))
            used.update(src)
            taken.update(dst)
        links = [(a, b) for a in before if a not in used for b in after
                 if b not in taken and len(set(a) & set(b)) >= 3]
        for a, b in links:
            if sum(x == a or y == b for x, y in links) == 1:
                events.append(("continuation", t, (a,), t+1, (b,)))
        if t+2 < len(groups):
            for g in before:
                if g in groups[t+2] and g not in after and quiet_gap(blocks[t+1], g):
                    events.append(("reassembly", t, (g,), t+2, (g,)))
    return tuple(sorted(events))


def reconstruct(blocks):
    groups = [maximal_groups(replicated_edges(*pair)) for pair in blocks]
    return groups, transitions(groups, blocks)
