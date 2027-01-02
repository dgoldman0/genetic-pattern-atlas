"""Local associations among pattern observations, without any interval or pedigree input."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
from itertools import product
import math

import numpy as np

from ..models.baselines import build_pc_strata, permute_within_strata


@dataclass(frozen=True)
class Event:
    """A match and its callable set as aligned bit masks. All unknown calls stay outside both."""
    key: str
    start: float
    end: float
    region: int
    observed: int
    match: int
    bp: int | None = None

    def __post_init__(self):
        if self.match & ~self.observed or min(self.match, self.observed) < 0 or self.start > self.end:
            raise ValueError("Inconsistent pattern masks or bounds")


def mask(values):
    return int.from_bytes(np.packbits(values, bitorder="little").tobytes(), "little")


def indices(bits, size):
    raw = bits.to_bytes((size + 7) // 8, "little")
    return np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little", count=size).astype(bool)


def strata(rows, pcs, coverage, split=True):
    """Use normalized site IDs from the fixed partition. Never divide a site across halves."""
    if len({r[5] for r in rows}) != len(rows) or len({r[8] for r in rows}) != len(rows):
        raise ValueError("One representative required per biological person and family")
    halves = np.array([sha256(f"local-v1|{r[1]}".encode()).digest()[-1] % 2 if split else 0 for r in rows])
    assay = np.array([r[3] for r in rows])
    labels = np.empty(len(rows), dtype=np.int64)
    offset = 0
    for h in range(2 if split else 1):
        ix = halves == h
        if not ix.any():
            raise ValueError("Empty site partition")
        bins, _ = build_pc_strata(pcs[ix], assay[ix], coverage[ix])
        labels[ix] = bins + offset
        offset += int(bins.max()) + 1
    return halves, labels


def events(keys, bounds, region, valid, matches, order=None):
    """Apply a common permutation to all competing states and their coverage."""
    if order is not None:
        valid, matches = valid[order], matches[:, order]
    known = mask(valid)
    return [Event(k, *bounds, region, known, mask(row)) for k, row in zip(keys, matches, strict=True)]


def permuted_order(chrom, token, labels):
    seed = int.from_bytes(sha256(f"shuffle-v1|{chrom}|{token}".encode()).digest()[:8], "little")
    return permute_within_strata(np.random.default_rng(seed), labels)


def endpoints(path):
    """A triple is eligible independently of the success of either of its two subpaths."""
    left, right = path[0], path[-1]
    pool = left.observed & right.observed
    for x in path[1:-1]:
        pool &= x.match
    return pool, left.match & pool, right.match & pool


class Matcher:
    """Exact random-pairing moments conditional on callable strata and any interior match."""

    def __init__(self, halves, labels, site_dated_mask: int | None = None):
        self.labels = np.asarray(labels)
        self.n = len(self.labels)
        self.bins = int(self.labels.max()) + 1
        self.halves = [mask(halves == h) for h in sorted(set(halves))]
        self.by_half = [np.unique(self.labels[halves == h]) for h in sorted(set(halves))]
        if sum(map(len, self.by_half)) != self.bins:
            raise ValueError("Strata must be consecutive, unique to a single half")
        self.site_dated_mask = site_dated_mask
        self.counts = defaultdict(Counter)
        self.provenance_counts = defaultdict(Counter)

    def stats(self, pool, left, right):
        def counts(bits):
            return np.bincount(self.labels[indices(bits, self.n)], minlength=self.bins).astype(float)
        n, a, b = map(counts, (pool, left, right))
        expected = a * b / np.maximum(1, n)
        variance = expected * (n-a) * (n-b) / np.maximum(1, n * (n-1))
        result = []
        for h, ids in zip(self.halves, self.by_half):
            k = (left & right & h).bit_count()
            e, v = float(expected[ids].sum()), float(variance[ids].sum())
            result.append(dict(callable=(pool & h).bit_count(), left=(left & h).bit_count(),
                               right=(right & h).bit_count(), joint=k, expected=e, variance=v,
                               z=(k-e)/math.sqrt(v) if v > 0 else None))
        return result

    def select(self, kind, path):
        if len(self.halves) != 2:
            raise ValueError("Selection requires two site halves")
        count = self.counts[kind]
        count["tested"] += 1
        pool, a, b = endpoints(path)
        if any((pool & h).bit_count() < 64 for h in self.halves):
            count["sparse"] += 1
            return None
        joint = a & b
        if any((joint & h).bit_count() < 4 for h in self.halves):
            count["insufficient_joint"] += 1
            return None
        halves = self.stats(pool, a, b)
        if any(s["z"] is None for s in halves):
            count["no_variance"] += 1
            return None
        k = joint.bit_count()
        e = sum(s["expected"] for s in halves)
        z = (k-e) / math.sqrt(sum(s["variance"] for s in halves))
        if min(s["z"] for s in halves) < 1.5 or k-e < 8 or z < 4.5:
            count["below_screen"] += 1
            return None
        count["selected"] += 1
        hit = dict(search=kind, parts=[x.key for x in path], halves=halves, joint=k,
                   callable=pool.bit_count(), expected=e, excess_fraction=(k-e)/pool.bit_count(), z=z)
        if self.site_dated_mask is not None:
            sd_m = self.site_dated_mask
            sd_pool = pool & sd_m
            sd_a = a & sd_m
            sd_b = b & sd_m
            sd_joint = joint & sd_m
            sd_h_joint = [(sd_joint & h).bit_count() for h in self.halves]
            sd_k = sd_joint.bit_count()
            sd_halves = self.stats(sd_pool, sd_a, sd_b)
            sd_e = sum(s["expected"] for s in sd_halves)
            sd_var = sum(s["variance"] for s in sd_halves)
            sd_z = (sd_k - sd_e) / math.sqrt(sd_var) if sd_var > 0 else None
            sd_pass = bool(
                all((sd_pool & h).bit_count() >= 64 for h in self.halves)
                and all(j >= 4 for j in sd_h_joint)
                and sd_z is not None
                and all(s["z"] is not None and s["z"] >= 1.5 for s in sd_halves)
                and (sd_k - sd_e) >= 8
                and sd_z >= 4.5
            )
            if sd_pass:
                basis = "burial_site_replicated"
            elif all(j >= 1 for j in sd_h_joint):
                basis = "component_assisted"
            else:
                basis = "component_only"
            self.provenance_counts[kind][basis] += 1
            hit["replication_provenance"] = {
                "basis": basis,
                "site_dated_joint": sd_k,
                "site_dated_halves_joint": sd_h_joint,
                "site_dated_z": round(sd_z, 4) if sd_z is not None else None,
            }
        return hit


def nearby_pairs(groups, distance):
    for i, group in enumerate(groups):
        for j in range(i+1, len(groups)):
            other = groups[j]
            if other[0].start - group[0].start > distance:
                break
            if group[0].region >= 0 and group[0].region == other[0].region:
                yield from product(group, other)


def search_templates(windows, matcher):
    """Search pairs and triples separately. Then grow conditional extensions with full support."""
    for pair in nearby_pairs(windows, 2.0):
        hit = matcher.select("template_pair", pair)
        if hit:
            yield hit
    frontier = []
    for i in range(len(windows)-2):
        trio = windows[i:i+3]
        if trio[0][0].region < 0 or any(x[0].region != y[0].region or y[0].start-x[0].start > 1
               for x, y in zip(trio, trio[1:])):
            continue
        for path in product(*trio):
            hit = matcher.select("triple", path)
            if hit:
                yield hit
                frontier.append((i, path))
    while frontier:
        seen = set()
        old, frontier = frontier, []
        for i, path in old:
            for j in (i-1, i+len(path)):
                if not 0 <= j < len(windows):
                    continue
                for new in windows[j]:
                    if new.region != path[0].region:
                        continue
                    if j < i:
                        gap, enlarged = path[0].start-new.start, (new, *path)
                    else:
                        gap, enlarged = new.start-path[-1].start, (*path, new)
                    if gap > 1 or enlarged[-1].end-enlarged[0].start > 6 or enlarged in seen:
                        continue
                    seen.add(enlarged)
                    hit = matcher.select("extension", enlarged)
                    if hit:
                        yield hit
                        frontier.append((min(i, j), enlarged))


def search_rare(markers, windows, matcher):
    """The two observed alleles describe an unphased pair, never an inferred founder copy."""
    for left, right in nearby_pairs([[m] for m in markers], 0.5):
        if left.bp == right.bp:
            continue
        pair = matcher.select("rare_pair", (left, right))
        if not pair:
            continue
        key = f"{left.key}+{right.key}"
        pair["key"] = key
        yield pair
        state = Event(key, left.start, right.end, left.region, left.observed & right.observed,
                      left.match & right.match)
        for group in windows:
            first = group[0]
            if state.region != first.region:
                continue
            if state.end < first.start <= state.end + 2:
                paths = ((state, other) for other in group)
            elif state.start - 2 <= first.end <= state.start:
                paths = ((other, state) for other in group)
            else:
                continue
            for path in paths:
                hit = matcher.select("mixed_pair", path)
                if hit:
                    yield hit
