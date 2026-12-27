"""Whole-chromosome ranking with locations and target identities withheld."""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import multiprocessing as mp

import numpy as np
import retrieval as r

s = r.s
ROOT = r.ROOT


def scan(raw, cm, origins):
    """Only query rows and an unlabelled matrix enter the positional scan."""
    observed = raw < 3
    count = observed.sum(axis=0)
    q = (.5 + .5*np.where(observed, raw, 0).sum(axis=0))/(count+1)
    valid = (count >= 10) & (q >= .05) & (q <= .95)
    raw, cm, q = raw[:, valid], cm[valid], q[valid]
    keep = (raw < 3).astype(float)
    centered = (raw*.5 - q)*keep
    best = np.full((len(origins), len(raw)), -np.inf)
    location = np.full(best.shape, -1, dtype=int)
    tested = 0
    checks = 0
    for left in range(0, int(cm.max())+1 if cm.size else 0, 4):
        ix = (cm >= left) & (cm < left+8)
        if ix.sum() < 20:
            continue
        # Equivalent to profile_snowball.scores. Each origin has its own denominator.
        x = np.ascontiguousarray(centered[:, ix])
        seen = np.ascontiguousarray(keep[:, ix])
        a = x[origins]
        weight = a*a*q[ix]*(1-q[ix])
        n = seen[origins] @ seen.T
        z = (a @ x.T) / np.sqrt(np.maximum(1.e-15, weight @ seen.T))
        if checks == 0:
            # Verify all pairs of the first eligible tile against the toolkit.
            for i, origin in enumerate(origins):
                size, _, ref, _, _ = r.screen.scores(raw[origin, ix], raw[:, ix],
                                                      q[ix], np.ones(ix.sum(), bool))
                np.testing.assert_array_equal(n[i], size)
                np.testing.assert_allclose(z[i], ref, rtol=1e-10, atol=1e-10)
                checks += len(ref)
        z[n < 20] = -np.inf
        z[np.arange(len(origins)), origins] = -np.inf
        tested += np.isfinite(z).sum()
        update = z > best
        best[update], location[update] = z[update], left
    return best, location, valid, tested, checks


def questions(jobs, graphs, names):
    grouped = defaultdict(list)
    for j, cohort, span, a, b in jobs:
        if names[b] in graphs[span.chrom].get(names[a], {}):
            continue
        for direction, (origin, target) in enumerate(((a, b), (b, a))):
            grouped[cohort, span.chrom].append((j, direction, origin, target, span))
    return sorted(grouped.items())


def evaluate(job):
    (cohort, chrom), queries = job
    packed, coords, graphs, members, identities = DATA
    order = members[cohort]
    all_ids = [identities[i] for i in order]
    loc, bp, cm = coords[chrom]
    origins = sorted({x for _, _, x, _, _ in queries})
    index = {x: i for i, x in enumerate(origins)}
    positions = np.searchsorted(order, origins)
    raw = r.screen.unpack_at(packed, order, loc)
    best, location, valid, tested, checks = scan(raw, cm, positions)
    stats = dict(cohort=cohort, chrom=chrom, origins=len(origins), searches=len(queries),
                 candidates=len(origins)*(len(order)-1), scored=np.isfinite(best).sum(),
                 windows=tested, verified=checks)
    rows = []
    for j, direction, x, y, truth in queries:
        i = index[x]
        origin, target = np.searchsorted(order, [x, y])
        values = r.comparisons(best[i], origin, target, all_ids, graphs[chrom],
                               [90272, j, direction])
        s.check(values["history"] == "single", "recurring pair")
        start = location[i, target]
        overlap = max(0., min(start+8., float(truth.end_cm)) - max(start, float(truth.start_cm)))
        physical = valid & (bp >= truth.start_bp) & (bp <= truth.end_bp)
        aligned = (start >= 0 and overlap >= 4 and
                   (physical & (cm >= start) & (cm < start+8)).any())
        site_a, site_b = (PEOPLE[identities[t]].get("site") for t in (x, y))
        site = "same" if site_a == site_b else "different"
        rows.append(dict(question=j, direction=direction, cohort=cohort, chrom=chrom,
                         site=site, start=start, located=int(aligned), **values))
    return stats, rows


def summary(rows):
    cohorts = Counter(r["cohort"] for r in rows)
    largest = cohorts.most_common(1)[0][0]
    for key in ("all", "omit_largest", "same", "different", *sorted(cohorts)):
        sub = [r for r in rows if key in ("all", r["cohort"], r["site"]) or
               (key == "omit_largest" and r["cohort"] != largest)]
        if not sub:
            continue
        found = np.array([int(r["located"]) for r in sub])
        pools = np.array([int(r["eligible"]) for r in sub])
        eligible = np.array([int(r["scorable"]) for r in sub])
        for k in (1, 10):
            local = found * np.array([float(r["local"+str(k)]) for r in sub])
            for method in (*r.ARMS, "random"):
                if method == "random":
                    credits = eligible * np.minimum(1., k/np.maximum(pools, 1))
                else:
                    credits = np.array([float(r[method+str(k)]) for r in sub])
                joint = credits * found
                yield dict(subset=key, budget=k, method=method, questions=len(sub),
                    scored=eligible.sum(), located=found.sum(), partner=round(credits.sum(), 6),
                    both=round(joint.sum(), 6), fraction=round(joint.mean(), 9),
                    gain=round(np.maximum(joint-local, 0).sum(), 6),
                    loss=round(np.maximum(local-joint, 0).sum(), 6),
                    difference=round((joint-local).mean(), 9))


def run(folder, release, out, workers):
    global DATA, PEOPLE
    DATA, jobs, _ = r.prepare(folder, release)
    PEOPLE = r.registry.Panel.read(release).people
    queries = questions(jobs, DATA[2], DATA[-1])
    s.check(sum(len(v) for _, v in queries) == 5306, "wrong questions")
    out.mkdir(parents=True, exist_ok=False)
    s.write(out/"binding.tsv", [dict(protocol=s.digest(ROOT/"BLIND.md"),
            code=s.digest(Path(__file__)), original=s.digest(ROOT/"retrieval.py"),
            panel=r.registry.PANEL)])
    with mp.get_context("fork").Pool(workers) as pool:
        result = pool.map(evaluate, sorted(queries, key=lambda item:-len(item[1])), chunksize=1)
    rows = [r for _, part in result for r in part]
    s.write(out/"scans.tsv", [x for x, _ in result])
    s.table(out/"ranks.tsv.gz", rows)
    s.write(out/"summary.tsv", list(summary(rows)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for k in ("folder", "release", "output"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.folder, args.release, args.output, args.workers)
