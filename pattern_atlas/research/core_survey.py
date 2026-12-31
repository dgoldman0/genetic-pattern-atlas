"""Discover local definitions and preserve their independent sources of support."""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations

import numpy as np

from ..models import linked_cores as core
from ..models import local_trees
from .core_inputs import definition_id


def candidates(data, draws, aligned, alternative, dense):
    """Nominations see no evaluation rows. Keys are chromosome-local indices."""
    idx = {int(v): j for j, v in enumerate(data["cols"])}
    cm, bp, maf = data["cm"], data["bp"], data["maf"]
    if draws.shape[1] != data["n"]:
        raise ValueError("Nomination must see discovery observations alone")
    edges, roots = set(), defaultdict(set)
    old = defaultdict(set)
    labels, added = defaultdict(set), {}
    pairs = {}
    counts = Counter()
    for row in data["clusters"]:
        key = tuple(idx[v] for v in row["cols"])
        edges.update((key[i], key[j]) for i, j in row["edges"])
        old[key].add(row["name"])
        if len(key) != 2:
            continue
        a, b = key
        side = data["side"]
        ix = np.flatnonzero(side == side[a])
        if side[a] != side[b]:
            raise ValueError("Pair crosses mask")
        # Slice by contiguous side to avoid copying the whole chromosome.
        s = slice(ix[0], ix[-1]+1)
        tried, best = core.extend_pair(draws[s], cm[s], bp[s], maf[s], aligned[s],
                                       (a-s.start, b-s.start))
        counts["extensions_tried"] += tried
        pairs[row["name"]] = dict(tried=tried, choices={name: int(data["cols"][v+s.start])
                                                         for name, v in best.items()})
        for v in sorted(set(best.values())):
            j = v+s.start
            group = tuple(sorted((*key, j)))
            labels[group].add("extended")
            added[group] = j
            roots[group].add(row["name"])

    for row in alternative:
        old[tuple(idx[int(v)] for v in row["cols"].split(","))].add(row["key"])
    # Track all parent definitions, including competing profiles on identical grids.
    containing = defaultdict(set)
    for key, names in old.items():
        if len(key) < 3:
            continue
        for i in key:
            containing[i].add(key)
        for code in (key, *combinations(key, 3)):
            roots[code].update(names)
            labels[code].add("archived" if code == key else "subset")
    for arm in sorted(set(data["side"])):
        ix = np.flatnonzero((data["side"] == arm) & (maf < .05))
        groups, tally = core.nominate(draws[ix], cm[ix], bp[ix], aligned[ix])
        counts.update(tally)
        for row in groups:
            labels[tuple(int(ix[i]) for i in row)].add("collective")
    for row in dense:
        labels[tuple(idx[v] for v in row["cols"])].add("outward")
    records = {}
    for key in sorted(labels):
        names = labels[key]
        if key != tuple(sorted(set(key))) or len(set(bp[list(key)])) != len(key):
            raise ValueError("Repeated or unordered marker")
        for parent in set.intersection(*(containing[j] for j in key)):
            if key != parent:
                names.add("subset")
                roots[key].update(old[parent])
        records[key] = dict(routes=sorted(names), parents=sorted(roots[key]),
                            hidden=key.index(added.get(key, key[-1])),
                            old_edges=sum(p in edges for p in combinations(key, 2)),
                            novel=not bool({"archived", "subset"} & names))
    counts.update(eligible=len(cm), rare=int((maf < .03).sum()), low=int((maf < .05).sum()),
                  old_edges=len(edges), pairs=len(pairs), nominated=len(records))
    return records, pairs, counts


def sufficient(row):
    return row["hits"] >= 3 and row["sites"] >= 2 and row["gain"] > 0


def time_record(hit, dates):
    x = dates[hit]
    return dict(n=int(hit.sum()), earliest=float(x.min()) if len(x) else None,
                latest=float(x.max()) if len(x) else None,
                span=float(np.ptp(x)) if len(x) else None)


def evaluate(chrom, spec, data, draws, phase, ix, indices):
    """Keep masked comparisons, strict ancient observations and modern copies separate."""
    n, labels = data["n"], data["labels"]
    cols, minor, maf = (data[k][ix] for k in ("cols", "minor", "maf"))
    values = draws[ix]
    primary = spec["hidden"]
    tests = {}
    for j in [primary] + [k for k in range(len(ix)) if k != primary]:
        r = core.predict(values, maf, j, n, labels[n:], data["sites"])
        tests[str(j)] = r
        if j == primary and (r["p"] > .01 or not sufficient(r)):
            break
    p = tests[str(primary)]["p"]
    full_p = (max(r["p"] for r in tests.values()) if len(tests) == len(ix)
              and all(map(sufficient, tests.values())) else 1.)
    hit = core.strict_calls(values, maf, n)
    dates = data["dates"]
    strict = time_record(hit[n:], dates[n:])
    exact = time_record((values[:, n:] == 1).all(axis=0), dates[n:])
    modern = None
    if np.all(indices[ix] >= 0):
        loc = indices[ix]
        modern = core.phased(phase["first"][loc] == minor[:, None],
                             phase["opposite"][loc] == minor[:, None], phase["pop"])
    bp, cm = data["bp"][ix].tolist(), data["cm"][ix].tolist()
    return dict(**spec, id=definition_id(chrom, cols, minor), chrom=chrom, cols=cols.tolist(),
                bp=bp, cm=cm, minor=minor.tolist(), maf=maf.tolist(), tests=tests,
                p=p, full_p=full_p, strict=strict, exact=exact,
                discovery=time_record(hit[:n], dates[:n]), modern=modern)


def branches(record, data, calls, phase, indices, lookup, phased, *, replay_minor_tags=False):
    """Score split predictions in the allele coding of their construction panel.

    The frozen survey used minor indicators even for splits learned in first-allele
    coding. Only its historical replay should opt into that convention.
    """
    ix = [lookup[j] for j in record["cols"]]
    n, cm, cols = data["n"], data["cm"], data["cols"]
    strict = core.strict_calls(calls[ix], data["maf"][ix], n)
    eligible = ((cm >= cm[ix[0]]-.1) & (cm <= cm[ix[-1]]+.1)
                & (data["side"] == data["side"][ix[0]]))
    eligible[np.isin(data["bp"], data["bp"][ix])] = False
    flank = np.flatnonzero(eligible)
    flank = flank[np.unique(data["bp"][flank], return_index=True)[1]]
    test = strict[n:]
    report, tests = {}, []
    if int(strict[:n].sum()) >= 4:
        ancient = local_trees.ancient_runs(calls[flank, :n][:, strict[:n]], cols[flank])
        report["ancient"] = ancient
        tags = {t for w in ancient for t in local_trees.oriented_pairs(w["runs"])}
        for tag in sorted(tags):
            tests.append(dict(route="ancient", tags=tag))
    if phased:
        carriers = (phase["first"][indices[ix]] == data["minor"][ix, None]).all(axis=0)
        train = carriers & phase["train"]
        held = carriers & ~phase["train"]
        loc = flank[indices[flank] >= 0]
        runs, conflicts = local_trees.compatible_runs(phase["first"][indices[loc]][:, train], cols[loc])
        report["phased"] = dict(n=int(train.sum()), held=int(held.sum()), runs=runs, conflicts=conflicts)
        for tag in local_trees.oriented_pairs(runs):
            a, b, same = tag
            x, y = phase["first"][indices[[lookup[a], lookup[b]]]][:, held]
            modern = local_trees.branch_test(x == 1, y == same, phase["pop"][held])
            tests.append(dict(route="phased", tags=tag, modern=modern))
    for row in tests:
        a, b, same = row["tags"]
        loc = [lookup[a], lookup[b]]
        x, y = calls[loc, n:]
        keep = test & (x >= 0) & (y >= 0)
        left, right = 1, same
        if row["route"] == "phased" and not replay_minor_tags:
            left, minor_right = map(int, data["minor"][loc])
            right = int(minor_right == same)
        row["ancient"] = local_trees.branch_test(x[keep] == left, y[keep] == right,
                                                 data["labels"][n:][keep], data["dates"][n:][keep])
    return dict(**report, tests=tests, id=record["id"])
