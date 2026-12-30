"""Study schedule and descriptive counts for named empirical histories."""
from __future__ import annotations

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from io import BytesIO
import json
from itertools import combinations

from ..models import overlap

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


def _require(value, message):
    if not value:
        raise ValueError(message)


def check_events(groups, events):
    _require(len(groups)==5, "Wrong period count")
    for kind,t,left,u,right in events:
        _require(0 <= t < u < 5 and all(x in groups[t] for x in left)
                and all(x in groups[u] for x in right), "Unknown endpoints")
        expected = {"fusion":(2,1,1), "branching":(1,2,1), "continuation":(1,1,1), "reassembly":(1,1,2)}
        _require((len(left),len(right),u-t)==expected.get(kind), "Wrong event")
        if kind in ("branching","fusion"):
            (whole,), (a,b) = (left,right) if kind=="branching" else (right,left)
            _require(set(a)&set(b) and set(a)|set(b)==set(whole), "Bad partition")
        elif kind=="continuation":
            _require(len(set(left[0])&set(right[0]))>=3, "Bad continuation")
        else:
            _require(left==right and left[0] not in groups[t+1], "Missing intervening gap")


def check_search(row, n):
    """Check measurements and endpoints against the original census rules."""
    all_pairs = set(combinations(range(n),2))
    for measured, passed, groups in zip(row["tested"],row["passed"],row["groups"],strict=True):
        a, b = set(map(tuple,measured)), set(map(tuple,passed))
        _require(len(a)==len(measured) and len(b)==len(passed) and
                shared_links(groups) <= b <= a <= all_pairs, "Inconsistent measurement counts")
        for g in groups:
            _require(len(g)>=4 and g==sorted(set(g)), "Malformed group")
            for extra in set(range(n))-set(g):
                _require(any(tuple(sorted((extra,j))) not in b for j in g), "Nonmaximal group")
    check_events(row["groups"], row["events"])
    for p, subset in zip(row["panels"],panels(n),strict=True):
        _require(list(subset)==p["index"] and len(p["checks"])==5, "Changed panel or period")
        confirmed = {}
        for t, r in enumerate(p["checks"]):
            c = r["choice"]
            _require(0 <= r["eligible"] <= 41580, "Wrong search size")
            if c is not None:
                _require(len(c)==len(set(c))==6 and set(c)<=set(range(12)) and r["eligible"], "Invalid choice")
            else:
                _require(r["score"] is None, "Unnominated score")
            _require(r["joint"] == (r["score"] is not None and r["score"]>4.772168), "Cutoff mismatch")
            _require(not r["strict"] or r["joint"], "Unverified separation")
            if r["joint"]:
                groups = [list(q) for q in overlap.proposals(c)]
                _require(all(g in p["groups"][t] for g in groups), "Missing proposal")
                if r["strict"]:
                    confirmed[t] = groups
        check_events(p["groups"],p["events"])
        supported = [e for e in p["events"] if (e[0]=="branching" and confirmed.get(e[3])==e[4])
                     or (e[0]=="fusion" and confirmed.get(e[1])==e[2])]
        _require(supported==p["supported"], "Wrong supported events")


def verify_entry(entry, graph, data):
    members = entry["members"]
    source = graph[entry["key"]]
    _require(entry["key"]==source["context"]+"/"+entry["id"] and source["evidence"]==entry["source"]
            and source["record"]==entry["record"],"Changed history")
    _require(entry["scope"]==source["context"].split(":")[1].split("_")[0], "Geographic mismatch")
    chroms = [data["members"][m]["chrom"] for m in members]
    _require(chroms==sorted(set(chroms)), "Repeated chromosome")
    for t,(obs,p) in enumerate(zip(entry["periods"],source["periods"],strict=True)):
        _require(set(members[i] for i in obs["active"])==set(p["active_members"])
                and p["state"]==obs["state"] and p["measures"]==obs["strength"], "Wrong active membership")
        n = data["sizes"][entry["scope"]][t][1]
        _require(n==obs["families"] and 0<=obs["observed_minor"]<=obs["hits"]<=obs["measured"]<=n
                and 0<=obs["four"]<=min(obs["hits"],obs["four_measured"]) and
                obs["four_measured"]<=obs["measured"], "Wrong family denominators")
        _require(sum(q[1] for q in obs["regions"])==obs["hits"] and
                sum(q[2] for q in obs["regions"])==obs["measured"], "Geography mismatch")
        _require(0<=obs["sites"]<=obs["hits"] and obs["largest_site"]<=obs["hits"] and
                obs["sites"]*obs["largest_site"]>=obs["hits"], "Site mismatch")
        _require((len(obs["active"])<2 and obs["active_hits"] is None) or
                (len(obs["active"])>=2 and 0<=obs["active_hits"]<=obs["hits"]), "Empty set treated as absence")
        _require(len(obs["member_hits"])==len(obs["member_measured"])==len(members)
                and all(0<=a<=b<=n for a,b in zip(obs["member_hits"],obs["member_measured"])), "Bad member count")
        _require(len(obs["date_counts"])==20 and len(obs["shuffled"])==SHUFFLES
                and all(0<=c<=n for c in obs["shuffled"]), "Wrong count of controls")
    totals = [sum(h) for h in zip(*(p["date_counts"] for p in entry["periods"]))]
    _require(set(totals)=={sum(p["hits"] for p in entry["periods"])}, "Dating changed the total")


def read_networks(data, payload):
    """Decode the complete trial schedule, preserving failed and shuffled searches."""
    _require(sha256(payload).hexdigest() == data["ledger_sha256"], "Ledger digest mismatch")
    entries = data["lives"]
    by_run = defaultdict(dict)
    with gzip.open(BytesIO(payload), "rt", encoding="utf-8") as stream:
        for scope in SCOPES:
            for mode in MODES:
                for r in range(SHUFFLES+1):
                    for e in entries:
                        if e["scope"] != scope:
                            continue
                        row = json.loads(stream.readline())
                        _require((row["id"],row["mode"],row["control"])==(e["id"],mode,r),"Wrong trial order")
                        check_search(row, len(e["members"]))
                        by_run[mode,r][e["id"]] = row
        _require(not stream.readline(),"Unexpected trials")
    return by_run


def read_pairs(entries, payload, observations_sha256, design_sha256):
    """Check every pair against both constituent marginals before use."""
    info = json.loads(gzip.decompress(payload))
    _require(info["observations"] == observations_sha256 and info["design"] == design_sha256,
             "Wrong descriptive comparison")
    lookup = info["pairs"]
    _require(set(lookup) == {e["id"] for e in entries}, "Missing pair counts")
    for e in entries:
        cells = lookup[e["id"]]
        keys = list(combinations(range(len(e["members"])), 2))
        _require(len(cells) == len(e["periods"]) and all(len(c) == len(keys) for c in cells),
                 "Incomplete pair counts")
        for obs, counts in zip(e["periods"], cells, strict=True):
            for (i, j), (eligible, both, minor, sites) in zip(keys, counts, strict=True):
                _require(0 <= sites <= both <= min(obs["hits"], obs["member_hits"][i], obs["member_hits"][j])
                         and 0 <= minor <= min(both, obs["observed_minor"])
                         and both <= eligible <= min(obs["member_measured"][i], obs["member_measured"][j]),
                         "Pair inconsistent with family counts")
    return lookup
