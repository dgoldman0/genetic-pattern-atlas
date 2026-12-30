"""Verified pattern memberships and comparisons of unlabeled quartet forms."""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb
from pathlib import Path

from .. import canonical_json
from ..models import topology as topo
from . import biographies, lives

DESIGN = "37def3c60165a16f08788ef333bed1e4594282f06e502d0be178f65d8534afe7"
PERIODS = tuple(range(5))
ADJACENT = tuple(zip(PERIODS, PERIODS[1:]))


def inputs(archive: Path, history: Path):
    root = Path(__file__).resolve().parents[2] / "audits"
    read = biographies.read_pinned
    read(root/"TOPOLOGY_DESIGN.md", DESIGN)
    summary = json.loads(read(root / biographies.SUMMARY, biographies.SUMMARY_SHA256))
    read(archive/"summary.json", biographies.SUMMARY_SHA256)
    source = json.loads(read(history/"graph.json", lives.GRAPH))
    data = json.loads(read(archive/"observations.json", summary["observations_sha256"]))
    if (data["pins"] != summary["pins"] or data["pins"]["graph"] != lives.GRAPH
            or data["ledger_sha256"] != summary["ledger_sha256"]):
        raise ValueError("Biography pin mismatch")
    original = {t["context"]+"/"+t["pattern_id"]: t for t in source["timelines"]
                if t["context"].startswith("evolution:")}
    if (len(data["lives"]) != 28 or {e["key"] for e in data["lives"]} != set(original)
            or len(data["members"]) != 132):
        raise ValueError("Incomplete coverage")
    for e in data["lives"]:
        lives.verify_entry(e, original, data)
        if set(source["patterns"][e["id"]]) != set(e["members"]):
            raise ValueError("Definition changed")
    pins = dict(summary=biographies.SUMMARY_SHA256, **data["pins"])
    pins["source_design"] = summary["pins"]["design"]
    pins["design"] = DESIGN
    return data, pins


def write_result(path, result):
    payload = (canonical_json(result)+"\n").encode()
    with path.open("xb") as f:
        f.write(payload)
    print(path.name, len(payload), sha256(payload).hexdigest(), flush=True)


@dataclass
class Forms:
    """One definition, one period. Masks encode chromosome numbers, not identities."""
    members: frozenset
    eligible: set
    by_shape: dict
    by_member: dict

    def summary(self):
        return dict(eligible=len(self.eligible), unsupported=comb(len(self.members),4)-len(self.eligible),
                    disconnected=len(self.eligible)-len(self.by_member),
                    connected={shape: len(values) for shape, values in self.by_shape.items() if values})


def forms(members, chromosomes, eligible, faces):
    def mask(q):
        return sum(1 << chromosomes[i] for i in q)
    if len(set(chromosomes)) != len(members) or len(set(members)) != len(members):
        raise ValueError("Expected one member per chromosome")
    by_shape = defaultdict(set)
    identities = {}
    for q, name in topo.quartets(faces, eligible).items():
        by_shape[name].add(mask(q))
        identities[tuple(members[i] for i in q)] = name
    return Forms(frozenset(members), {mask(q) for q in eligible}, dict(by_shape), identities)


def disjoint(a, b):
    return any(not (i & j) for i in a for j in b)


def _cross(before, after):
    possible = False
    repeats = set()
    for a in before:
        for b in after:
            if a.members & b.members:
                continue
            if not possible and disjoint(a.eligible, b.eligible):
                possible = True
            for name in a.by_shape.keys() & b.by_shape.keys() - repeats:
                if disjoint(a.by_shape[name], b.by_shape[name]):
                    repeats.add(name)
    return possible, repeats


def compare(before, after, *, cross=True):
    """Count once per form for recurrence, once per physical quartet for changes."""
    possible = same_possible = 0
    repeats, matched, changes = set(), set(), {}
    for a,b in zip(before, after, strict=True):
        if a.members != b.members:
            raise ValueError("Mismatched definitions")
        possible += disjoint(a.eligible, b.eligible)
        same_possible += bool(a.eligible & b.eligible)
        for name in (a.by_shape.keys() & b.by_shape.keys()) - repeats:
            if disjoint(a.by_shape[name], b.by_shape[name]):
                repeats.add(name)
        for quartet in a.by_member.keys() & b.by_member.keys():
            pair = (a.by_member[quartet], b.by_member[quartet])
            if changes.setdefault(quartet, pair) != pair:
                raise ValueError("Inconsistent duplicate quartet")
            if pair[0] == pair[1]:
                matched.add(pair[0])
    other_possible, other = _cross(before, after) if cross else (False, set())
    return dict(eligible=possible, same_eligible=same_possible, different_eligible=other_possible,
                disjoint=sorted(repeats), same=sorted(matched), different=sorted(other),
                changes=Counter(f"{first}/{last}" for first,last in changes.values()))


def trajectory(snapshots, *, detail=False):
    """Snapshots are in date order, with aligned definitions in each period."""
    pairs = combinations(PERIODS, 2) if detail else ADJACENT
    steps = {(a,b):compare(snapshots[a], snapshots[b]) for a,b in pairs}
    ordered = [steps[p] for p in ADJACENT]
    changes = sum((s["changes"] for s in ordered), Counter())
    distinct = {k:v for k,v in changes.items() if len(set(k.split("/"))) == 2}
    metrics = dict(disjoint=sum(len(s["disjoint"]) for s in ordered),
                   same=sum(len(s["same"]) for s in ordered),
                   different=sum(len(s["different"]) for s in ordered),
                   eligible=sum(bool(s["eligible"]) for s in ordered),
                   same_eligible=sum(bool(s["same_eligible"]) for s in ordered),
                   different_eligible=sum(s["different_eligible"] for s in ordered),
                   maximum_change=max(distinct.values(), default=0),
                   changed=sum(distinct.values()), compared=sum(changes.values()))
    if detail:
        order = []
        for p in permutations(PERIODS):
            order.append(sum(len(steps[min(i,j),max(i,j)]["disjoint"]) for i,j in zip(p,p[1:])))
        if order[0] != metrics["disjoint"]:
            raise ValueError("Chronological recount failed")
        metrics.update(boundaries=ordered, orders=order, transition_counts=changes)
    return metrics


def decision(actual, controls):
    if len(controls) != 99 or len(actual["orders"]) != 120:
        raise ValueError("Incomplete null schedule")
    score = actual["disjoint"]
    tail = 1+sum(c["disjoint"] >= score for c in controls)
    ordered = sum(value >= score for value in actual["orders"])
    if actual["eligible"] != 4:
        state = "unsupported"
    elif tail <= 5 and ordered <= 6:
        state = "above_both_controls"
    else:
        state = "criteria_not_met"
    return dict(status=state, shuffle_ge_including_observed=tail, orders_ge=ordered,
                controls_with_incomplete_support=sum(c["eligible"] != 4 for c in controls))


def opportunities(first, second):
    """Number of connected pairs by shared chromosome count inside one definition."""
    if first.members != second.members:
        raise ValueError("Opportunity needs the same enclosing pattern")
    pairs = [0]*5
    repeats = [0]*5
    # A chromosome mask identifies one quartet within a definition.
    a = [(mask,k) for k,group in first.by_shape.items() for mask in group]
    b = [(mask,k) for k,group in second.by_shape.items() for mask in group]
    for x, xshape in a:
        for y, yshape in b:
            k = (x & y).bit_count()
            pairs[k] += 1
            repeats[k] += xshape == yshape
    return pairs, repeats


def support_counts(snapshots, levels, retain=False):
    """Post-study denominator check. Keep split-marker faces only for the observed run."""
    boundaries = []
    seen = []
    for t,u in ADJACENT:
        table = Counter()
        holes = [[0,0] for _ in range(4)]
        for i,(a,b) in enumerate(zip(snapshots[t],snapshots[u],strict=True)):
            counts, hits = opportunities(a,b)
            for k in range(5):
                table["pairs", k] += counts[k]
                table["repeated_pairs", k] += hits[k]
                table["offered", k] += int(counts[k] > 0)
                table["repeated", k] += int(hits[k] > 0)
            if levels:
                for s in range(1,5):
                    x,y = (topo.complex_at(levels[j][i],s) for j in (t,u))
                    ranks = topo.through(x,y)
                    if retain:
                        for f in (x,y):
                            if any(v>n for v,n in zip(ranks,topo.betti(f)[1:])):
                                raise ValueError("Through rank exceeds available holes")
                    for d in range(2):
                        holes[s-1][d] += ranks[d]
        other = any(not (a.members & b.members) and disjoint(
            set().union(*a.by_shape.values()),set().union(*b.by_shape.values()))
            for a in snapshots[t] for b in snapshots[u])
        row = {field:[table[field,k] for k in range(5)]
               for field in ("pairs","repeated_pairs","offered","repeated")}
        row.update(other=other, through=holes if levels else None)
        boundaries.append(row)
    summary = {k:[sum(x) for x in zip(*(s[k] for s in boundaries))]
               for k in ("pairs","repeated_pairs","offered","repeated")}
    summary["other"] = sum(s["other"] for s in boundaries)
    if levels:
        summary["through"] = [[sum(s["through"][k][d] for s in boundaries)
                               for d in range(2)] for k in range(4)]
    if retain:
        summary["boundaries"] = boundaries
        if levels:
            for row in levels:
                seen.append([[(*f,n) for f,n in sorted(faces.items())] for faces in row])
            summary["faces"] = seen
    return summary
