"""Measure multiscale intersections between pattern definitions and dated subsets."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from random import Random

from pattern_atlas.models import topology as top
from pattern_atlas.research import lives, topology as study

LEVELS = range(1,17)


def census(sets):
    """Include containment and maximal witness memberships of all sizes."""
    memberships = Counter(tuple(p for p in sorted(sets) if w in sets[p])
                          for w in sorted({w for states in sets.values() for w in states}))
    maximal = [k for k in memberships if not any(set(k) < set(y) for y in memberships)]
    return dict(members=len(set.union(set(), *sets.values())), positions=sum(map(len,sets.values())),
                nested=sum(a < b for a in sets.values() for b in sets.values()),
                repeated=sum(v-1 for v in Counter(map(frozenset,sets.values())).values()),
                maximal=[dict(patterns=m, witnesses=memberships[m]) for m in sorted(maximal)])


def profile(sets):
    counts = top.common_counts(sets)
    intervals = top.bars(counts)
    table = []
    for k in LEVELS:
        faces = top.complex_at(counts,k)
        b = top.betti(faces)
        graph = top.skeleton(faces)
        if b != top.at_level(intervals,k) or len(graph["components"]) != b[0]:
            raise ValueError("Level recount failed")
        table.append(dict(betti=b, faces=list(map(len,top.strata(faces))), **graph))
    return dict(vertices=sorted(sets), census=census(sets), bars=intervals, levels=table)


def exchange_slots(entries, members, rng):
    """Shuffle matched positions without changing the slot or column marginals."""
    slots = defaultdict(list)
    for e in entries:
        for m in e["members"]:
            slots[members[m]["chrom"],members[m]["tier"]].append((e["id"],m))
    out = {e["id"]:set() for e in entries}
    changed = 0
    for cell in slots.values():
        states = [m for _,m in cell]
        rng.shuffle(states)
        for (pid,m),x in zip(cell,states,strict=True):
            out[pid].add(x)
            changed += m != x
    if any(len(out[e["id"]]) != len(e["members"]) for e in entries):
        raise ValueError("Inadmissible exchange")
    return out, changed


def active_sets(entries, members, rng):
    """Reassign the five-period vector together inside a fixed definition."""
    frames = [dict() for _ in study.PERIODS]
    changes = 0
    for e in entries:
        names = list(e["members"])
        if rng is not None:
            by_tier = defaultdict(list)
            for i,m in enumerate(names):
                by_tier[members[m]["tier"]].append(i)
            for ix in by_tier.values():
                values = [names[i] for i in ix]
                rng.shuffle(values)
                for j,m in zip(ix,values,strict=True):
                    names[j] = m
        for t,p in enumerate(e["periods"]):
            if not p["active"] or p["state"] not in ("strong","weak"):
                continue
            states = {names[i] for i in p["active"]}
            changes += len(states - {e["members"][i] for i in p["active"]})
            frames[t][e["id"]] = (p["state"], states)
    return frames, changes


def span(left, right, detail):
    # Restrict both endpoints before counting losses, even if k later drops a vertex.
    shared = sorted(left.keys() & right.keys())
    a,b = (top.common_counts({p:s[p] for p in shared}) for s in (left,right))
    strict = top.common_counts({p:left[p] & right[p] for p in shared})
    ia,ib = top.bars(a),top.bars(b)
    rows = []
    for k in LEVELS:
        x,y = top.at_level(ia,k)[1:], top.at_level(ib,k)[1:]
        link = fixed = [0,0]
        if any(i and j for i,j in zip(x,y)):
            f,g,h = (top.complex_at(counts,k) for counts in (a,b,strict))
            link = top.through(f,g)
            fixed = link if f & g == h else top.through(f,g,h)
            for d in range(2):
                if max(link[d],fixed[d]) > min(x[d],y[d]):
                    raise ValueError("Impossible adjacent rank")
        rows.append(dict(left=x, right=y, through=link, fixed=fixed,
                         lost=[i-j for i,j in zip(x,link)], gained=[i-j for i,j in zip(y,link)]))
    total = {key:list(map(sum,zip(*(r[key] for r in rows)))) for key in rows[0]}
    if detail:
        return dict(shared=shared, totals=total, levels=rows)
    return total


def collection(task):
    entries, members, draw = task
    seed = sha256(f"topology|collection|{entries[0]['scope']}|{draw}".encode()).digest()
    rng = Random(seed) if draw else None
    if draw:
        fixed, moved = exchange_slots(entries,members,rng)
        intervals = top.bars(top.common_counts(fixed))
        result = dict(static=[top.at_level(intervals,k) for k in LEVELS], moved=moved)
    else:
        fixed = {e["id"]:set(e["members"]) for e in entries}
        result = dict(static=profile(fixed), states=[Counter(e["periods"][t]["state"] for e in entries)
                                                    for t in study.PERIODS])
    raw, result["activity_changes"] = active_sets(entries,members,rng)
    for setting in ("strong","inclusive"):
        frames = [{p:s for p,(status,s) in row.items() if setting=="inclusive" or status=="strong"}
                  for row in raw]
        adjacent = [span(frames[t],frames[t+1],not draw) for t in range(4)]
        if draw:
            result[setting] = {key:list(map(sum,zip(*(r[key] for r in adjacent))))
                               for key in ("through","fixed","left","right")}
        else:
            result[setting] = dict(periods=[profile(f) for f in frames], boundaries=adjacent)
    return result


def correlation(task):
    """Pairwise association comparators supply the skeleton alone."""
    entries, members, network, common, draw = task
    frames, counts, stats = [], [], []
    for t in study.PERIODS:
        snapshot = []
        for e in entries:
            pid = e["id"]
            row = network[pid]
            tested = set(map(tuple,row["tested"][t]))
            if common:
                tested &= set(map(tuple,common[pid]["tested"][t]))
            eligible = [q for q in combinations(range(len(e["members"])),4)
                        if all(edge in tested for edge in combinations(q,2))]
            edges = set(map(tuple,row["passed"][t]))
            chroms = [members[v]["chrom"] for v in e["members"]]
            snapshot.append(study.forms(e["members"],chroms,eligible,edges))
        frames.append(snapshot)
        counts.append(sum((Counter(r.summary()["connected"]) for r in snapshot),Counter()))
        stats.append([sum(len(r.eligible) for r in snapshot),sum(len(r.by_member) for r in snapshot)])
    result = study.trajectory(frames,detail=not draw)
    result["totals"] = list(map(sum,zip(*stats)))
    if not draw:
        result.update(shapes=counts, by_period=stats)
    return result


def run(args):
    data, pins = study.inputs(args.archive,args.history)
    searches = lives.read_networks(data,(args.archive/"networks.jsonl.gz").read_bytes())
    output = dict(pins=pins, scopes={})
    with ProcessPoolExecutor(args.workers) as pool:
        for scope in lives.SCOPES:
            entries = [e for e in data["lives"] if e["scope"] == scope]
            actual, *controls = pool.map(collection,[(entries,data["members"],r) for r in range(100)])
            print(scope, "collection complete", flush=True)
            graphs = {}
            for mode,other in (("adjusted","raw"),("raw","adjusted")):
                result, *permuted = pool.map(correlation,[
                    (entries,data["members"],searches[mode,r],None,r) for r in range(lives.SHUFFLES+1)])
                both = correlation((entries,data["members"],searches[mode,0],searches[other,0],0))
                graphs[mode] = dict(own=result, common=both, controls=permuted)
            output["scopes"][scope] = dict(actual=actual, controls=controls, graph=graphs)
    study.write_result(args.out,output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive","history","out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--workers", type=int, required=True)
    run(parser.parse_args())
