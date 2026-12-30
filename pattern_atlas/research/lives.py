"""Study schedule and descriptive counts for named empirical histories."""
from __future__ import annotations

from collections import Counter
from itertools import combinations

GRAPH = "dba7db2d304fc990842299159bccbf3332fd66b031c75b37813227a7d0367a39"
MODES = ("adjusted", "raw", "whole")
SHUFFLES = 16
SCOPES = ("Global", "WestEurasia")


def panels(n):
    if n == 12:
        return [tuple(range(12))]
    if n == 16:
        return [tuple(i for i in range(n) if i%4 != k) for k in range(4)]
    raise ValueError("Expected twelve or sixteen distinct chromosomes")


def repeated(groups):
    counts = Counter(tuple(pair) for group in groups for pair in group)
    return sorted(pair for pair, n in counts.items() if n >= 2)


def label_edges(record, members):
    """Return original member identities, independent of local chromosome order."""
    return [tuple(sorted((members[i], members[j]))) for i,j in repeated(record["passed"])]


def describe(record):
    """Count a panel search once even when the same members occur in another panel."""
    passed = record["passed"]
    tested = record["tested"]
    counts = dict(repeat=len(repeated(passed)), repeatable=len(repeated(tested)),
                  occurrences=sum(map(len, passed)), comparisons=sum(map(len, tested)),
                  groups=sum(map(len,record["groups"])), events=len(record["events"]),
                  possible=0, nominated=0, replicated=0, joint=0, strict=0,
                  offered_events=0, supported_events=0)
    for panel in record["panels"]:
        for r in panel["checks"]:
            counts["possible"] += r["eligible"] > 0
            counts["nominated"] += r["choice"] is not None
            counts["replicated"] += r["score"] is not None
            counts["joint"] += r["joint"]
            counts["strict"] += r["strict"]
        counts["offered_events"] += sum(e[0] in ("branching", "fusion") for e in panel["events"])
        counts["supported_events"] += len(panel["supported"])
    return counts


def active_membership(periods):
    active = [set(p["active"]) for p in periods]
    return dict(always=sorted(set.intersection(*active)), ever=sorted(set.union(*active)),
                changes=[None if not a or not b else dict(kept=sorted(a & b), entered=sorted(b-a),
                                                        left=sorted(a-b))
                         for a,b in zip(active,active[1:])])


def shared_links(groups):
    """Expand the named links of a group for checking reconstructed cliques."""
    return {edge for group in groups for edge in combinations(group, 2)}
