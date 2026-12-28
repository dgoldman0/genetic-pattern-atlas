"""Post-test geographic restriction of matched historical queries."""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import multiprocessing as mp

import numpy as np

import retrieval as r

s = r.s
ROOT = r.ROOT


def select(jobs, names, groups, graphs, population):
    places = {}
    sites = []
    for person in names:
        label = population[person].get("site") if person else None
        sites.append(-1 if label in (None, "", ".", "NA") else places.setdefault(label, len(places)))
    sites = np.array(sites)
    keep, counts = [], Counter()
    for j, cohort, span, a, b in jobs:
        if names[b] in graphs[span.chrom].get(names[a], {}):
            counts["other_chromosome"] += 1
            continue
        if min(sites[a], sites[b]) < 0:
            counts["missing_site"] += 1
            continue
        same = sites[a] == sites[b]
        group = groups[cohort]
        for direction, (x, y) in enumerate(((a, b), (b, a))):
            restriction = ((sites[group] == sites[x]) == same) & (sites[group] >= 0)
            restriction[group == x] = True
            if restriction.sum() < 21:
                counts["same_small" if same else "other_small"] += 1
                continue
            keep.append((j, cohort, span, direction, x, y, same))
    return keep, sites, counts


def query(job):
    j, cohort, span, direction, x, y, same = job
    packed, coords, graphs, members, identities = CACHE
    loc, bp, cm = coords[span.chrom]
    mid = float((span.start_cm + span.end_cm)/2)
    take = (bp >= span.start_bp) & (bp <= span.end_bp) & (cm >= mid-4) & (cm < mid+4)
    order = members[cohort]
    raw = r.screen.unpack_at(packed, order, loc[take])
    seen = raw < 3
    count = seen.sum(axis=0)
    q = (.5 + .5*np.where(seen, raw, 0).sum(axis=0))/(count+1)
    good = (count >= 10) & (q >= .05) & (q <= .95)
    restrict = ((SITES[order] == SITES[x]) == same) & (SITES[order] >= 0)
    restrict[order == x] = True
    group = order[restrict]
    raw, q = raw[restrict][:, good], q[good]
    names = [identities[i] for i in group]
    origin, target = np.searchsorted(group, [x, y])
    s.check(group[origin] == x and group[target] == y, "lost query")
    n, _, z, _, _ = r.screen.scores(raw[origin], raw, q, np.ones(len(q), bool))
    z[n < 20] = -np.inf
    z[origin] = -np.inf
    graph = graphs[span.chrom]
    values = r.comparisons(z, origin, target, names, graph, [90272, j, direction])
    s.check(values["history"] == "single", "direct history")
    contacts = graph.get(names[origin], {})
    direct = np.array([contacts.get(name, 0) for name in names])
    common = np.array([len(contacts.keys() & graph.get(name, {}).keys()) for name in names])
    score = np.where(np.isfinite(z), r.bonus(direct)+r.bonus(common), -np.inf)
    for k, value in zip((1, 10), r.credit(score[None, :], target)):
        values["graph"+str(k)] = format(value[0], ".10g")
    return dict(question=j, direction=direction, cohort=cohort,
                location="same" if same else "different", site=SITES[x],
                joint=n[target], **values)


def summary(rows):
    for location in ("same", "different"):
        part = [a for a in rows if a["location"] == location]
        if not part:
            continue
        largest = Counter(x["cohort"] for x in part).most_common(1)[0][0]
        for cut in ("all", "exclude_"+largest):
            take = [x for x in part if cut == "all" or x["cohort"] != largest]
            if not take:
                continue
            for budget in (1, 10):
                local = np.array([float(x["local"+str(budget)]) for x in take])
                for method in (*r.ARMS, "graph"):
                    hits = np.array([float(x[method+str(budget)]) for x in take])
                    pairs, sites = defaultdict(list), defaultdict(list)
                    for x, delta in zip(take, hits-local):
                        pairs[x["question"]].append(delta)
                        sites[x["site"]].append(delta)
                    changes = np.array([np.mean(d) for d in pairs.values()])
                    mean, low, high = ".", ".", "."
                    if location == "same":
                        s.check(all(len(u) == 2 for u in pairs.values()), "directions")
                        sample = np.array([np.mean(d) for d in sites.values()])
                        rng = np.random.default_rng(90273)
                        boot = rng.choice(sample, (2000, len(sample))).mean(axis=1)
                        mean = round(sample.mean(), 9)
                        low, high = np.quantile(boot, [.025, .975]).round(9)
                    yield dict(location=location, cohort=cut, budget=budget, method=method,
                        searches=len(take), scored=sum(int(x["scorable"]) for x in take),
                        hits=round(hits.sum(), 6), rate=round(hits.mean(), 9),
                        difference=round((hits-local).mean(), 9), pairs=len(pairs),
                        pairs_better=(changes > 0).sum(), pairs_worse=(changes < 0).sum(),
                        sites=len(sites), site_average=mean, low=low, high=high)


def run(folder, release, output, workers):
    global CACHE, SITES
    CACHE, jobs, _ = r.prepare(folder, release)
    _, _, graphs, owners, names = CACHE
    panel = r.registry.Panel.read(release)
    keep, SITES, exclusions = select(jobs, names, owners, graphs, panel.people)
    output.mkdir(parents=True, exist_ok=False)
    s.write(output/"binding.tsv", [dict(protocol=s.digest(ROOT/"LOCALITY.md"),
            code=s.digest(Path(__file__)), original=s.digest(ROOT/"retrieval.py"),
            panel=r.registry.PANEL)])
    with mp.get_context("fork").Pool(workers) as pool:
        rows = pool.map(query, keep, chunksize=12)
    s.table(output/"ranks.tsv.gz", rows)
    s.write(output/"exclusions.tsv", [dict(reason=k, count=v,
        unit="search" if k.endswith("small") else "pair") for k, v in sorted(exclusions.items())])
    s.write(output/"locality.tsv", list(summary(rows)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for k in ("folder", "release", "output"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.folder, args.release, args.output, args.workers)
