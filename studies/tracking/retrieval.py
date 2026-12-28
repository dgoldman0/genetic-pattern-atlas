"""Descriptive discovery-component benchmark on the public Study 63 panel."""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import multiprocessing as mp

import numpy as np

import registry
import paths
import profile_snowball as screen
import prescreen_global as grid

s = paths.previous
ROOT = paths.ROOT
TOOLS = {
    "profile_snowball.py": "ca5090da3b803598ccf6737613a0ff1a75ffb83fb43d5168e338239bc8cce8d1",
    "profile_scores.py": "35d2ba28daf0fe491b688727def4ff259984847bd2c8a81a3a88bfc9caf8099b",
    "profile_inputs.py": "6a2b74ad3ffef533d66954f57b6aa6da4d779b06e0899440063652dd25812b13",
    "prescreen_global.py": "d70e3835fe0eb32c23611dc5cdfb22a7164ec29c7634e3ec086f5bf7c45bc0fe",
    "backward-snowball-v1.json": "8dc5670ef4cd739459e6d5cc15206d9dc26d23cb6af314d4c896220376c7ea87",
}
ARMS = ("local", "direct", "shared", "combined", "permuted")


def prepare(folder, release):
    tool_dir = Path(screen.__file__).parent
    for name, digest in TOOLS.items():
        s.check(s.digest(tool_dir/name) == digest, name)
    s.check(screen.read_protocol(tool_dir/"backward-snowball-v1.json")["min_tv"] == 20,
            "transversion floor")
    s.check(s.digest(release) == registry.PANEL, "network source")
    panel = registry.Panel.read(release)
    inputs = list(s.read_rows(ROOT.parent/"calibration/inputs.tsv"))
    for row in inputs:
        if row["file"].startswith("target_32panel_dated/"):
            path = folder / Path(row["file"]).name
            s.check(path.stat().st_size == int(row["bytes"]) and s.digest(path) == row["sha256"], path)
    roster = list(s.read_rows(folder/"panel.tsv"))
    with np.load(folder/"panel.npz") as z:
        s.check([r["genetic_id"] for r in roster] == z["genetic_id"].tolist(), "assay order")
        s.check(str(z["snp_sha256"]) == s.digest(folder/"markers.snp"), "map")
        packed = z["packed_mat"]
    s.check(len(roster) == len(packed) == 11503, "study size")
    chrom = grid.load_autosomal_map(folder/"markers.snp")
    s.check((chrom.total_markers+3)//4 == packed.shape[1], "marker count")
    coords = {}
    for c in range(1, 23):
        take = (chrom.chrom == c) & chrom.tv
        coords[c] = chrom.idx[take], chrom.bp[take], chrom.cm[take]

    pairs = defaultdict(list)
    for e in panel.links:
        if panel.link_maps[e] == "grch37_1240k_std":
            pairs[tuple(sorted((e.a, e.b)))].append(e)
    graphs = {}
    for c in range(1, 23):
        graph = defaultdict(dict)
        for (a, b), links in pairs.items():
            count = len({e.span.chrom for e in links} - {c})
            if count:
                graph[a][b] = graph[b][a] = count
        graphs[c] = dict(graph)

    id_map = {r["genetic_id"]: i for i, r in enumerate(roster)
              if r["genetic_id"] in panel.people and
              panel.people[r["genetic_id"]]["master_id"] == r["master_id"]}
    owners = defaultdict(list)
    for i, row in enumerate(roster):
        if row["owning_panel"]:
            owners[row["owning_panel"]].append(i)
    member = {k: np.asarray(v) for k, v in owners.items()}
    jobs, reasons = [], Counter()
    for j, ((a, b), links) in enumerate(sorted(pairs.items())):
        if a not in id_map or b not in id_map:
            reasons["identity_unavailable"] += 1
            continue
        cohort = roster[id_map[a]]["owning_panel"]
        if not cohort or cohort != roster[id_map[b]]["owning_panel"]:
            reasons["no_common_cohort"] += 1
            continue
        if len(member[cohort]) < 21:
            reasons["small_cohort"] += 1
            continue
        best = min(links, key=lambda e: (-e.span.length, e.span.chrom, e.span.start_bp, e.ref))
        jobs.append((j, cohort, best.span, id_map[a], id_map[b]))
        reasons["included"] += 1
    s.check(sum(reasons.values()) == 3636, "standard-map pair census")
    names = [r["genetic_id"] if i == id_map.get(r["genetic_id"]) else None
             for i, r in enumerate(roster)]
    return (packed, coords, graphs, member, names), jobs, reasons


def credit(matrix, target):
    """A tied block straddling the review budget receives proportional credit."""
    ref = matrix[:, target, None]
    better = (matrix > ref).sum(axis=1)
    ties = (matrix == ref).sum(axis=1)
    hit = np.clip((np.array([1, 10])[:, None] - better) / ties, 0, 1)
    hit[:, ~np.isfinite(ref[:, 0])] = 0
    return hit


def bonus(count):
    return np.minimum(1.5, .75*np.log2(1 + count))


def comparisons(z, origin, target, names, graph, seed):
    # Local evidence and all graph features are evaluated for every candidate.
    first = graph.get(names[origin], {})
    contacts = [graph.get(person, {}) for person in names]
    prior = np.array([first.get(person, 0) for person in names])
    shared = np.array([len(first.keys() & others.keys()) for others in contacts])
    direct, indirect = bonus(prior), bonus(shared)
    total = direct + indirect
    control = np.tile(total, (32, 1))
    rng = np.random.default_rng(seed)
    degree = np.array([len(links).bit_length() for links in contacts])
    for k in np.unique(degree):
        use = (degree == k) & np.isfinite(z)
        if use.sum() > 1:
            control[:, use] = rng.permuted(control[:, use], axis=1)
    x = z + np.vstack((np.zeros_like(z), direct, indirect, total, control))
    hits = credit(x, target)
    result = dict(history="recurring" if prior[target] else "single",
                  other_chr=prior[target], mutual=shared[target],
                  candidates=len(names)-1, eligible=np.isfinite(z).sum(),
                  scorable=int(np.isfinite(z[target])))
    for k, scores in zip((1, 10), hits):
        for arm, value in zip(ARMS, [*scores[:4], scores[4:].mean()]):
            result[arm+str(k)] = format(value, ".10g")
    return result


def query(job):
    j, cohort, span, a, b = job
    packed, coords, graphs, members, identities = CACHE
    loc, bp, cm = coords[span.chrom]
    mid = float((span.start_cm + span.end_cm)/2)
    take = (bp >= span.start_bp) & (bp <= span.end_bp) & (cm >= mid-4) & (cm < mid+4)
    order = members[cohort]
    names = [identities[i] for i in order]
    raw = screen.unpack_at(packed, order, loc[take])
    seen = raw < 3
    count = seen.sum(axis=0)
    q = (.5 + .5 * np.where(seen, raw, 0).sum(axis=0))/(count+1)
    good = (count >= 10) & (q >= .05) & (q <= .95)
    raw, q = raw[:, good], q[good]
    result = []
    for direction, (x, y) in enumerate(((a, b), (b, a))):
        origin, target = np.searchsorted(order, [x, y])
        n, _, z, _, _ = screen.scores(raw[origin], raw, q, np.ones(len(q), bool))
        z[n < 20] = -np.inf
        z[origin] = -np.inf
        values = comparisons(z, origin, target, names, graphs[span.chrom], [90272, j, direction])
        result.append(dict(question=j, direction=direction, cohort=cohort, chrom=span.chrom,
                           markers=len(q), joint=n[target], **values))
    return result


def summary(rows):
    cohorts = Counter(r["cohort"] for r in rows)
    largest = cohorts.most_common(1)[0][0]
    for group in ["all", "omit_largest", *sorted(cohorts)]:
        pool = [r for r in rows if group in ("all", r["cohort"]) or
                (group == "omit_largest" and r["cohort"] != largest)]
        for history in ("all", "single", "recurring"):
            take = [r for r in pool if history in ("all", r["history"])]
            if not take:
                continue
            common = dict(cohort=group, history=history, searches=len(take),
                          eligible=sum(int(r["scorable"]) for r in take),
                          comparisons=sum(int(r["candidates"]) for r in take),
                          scored=sum(int(r["eligible"]) for r in take))
            for budget in (1, 10):
                local = np.array([float(r["local"+str(budget)]) for r in take])
                for arm in ARMS:
                    hits = np.array([float(r[arm+str(budget)]) for r in take])
                    yield dict(**common, budget=budget, method=arm, hits=round(hits.sum(), 6),
                               recovered=round(hits.mean(), 9),
                               gained=round(np.maximum(hits-local, 0).sum(), 6),
                               lost=round(np.maximum(local-hits, 0).sum(), 6),
                               difference=round((hits-local).mean(), 9))


def run(folder, release, output, workers):
    global CACHE
    CACHE, jobs, reasons = prepare(folder, release)
    output.mkdir(parents=True, exist_ok=False)
    s.write(output/"binding.tsv", [dict(protocol=s.digest(ROOT/"RETRIEVAL.md"),
        code=s.digest(Path(__file__)), tools=TOOLS["profile_snowball.py"],
        panel=registry.PANEL, sources=s.digest(ROOT.parent/"calibration/inputs.tsv"))])
    s.write(output/"coverage.tsv", [dict(reason=k, pairs=v) for k, v in sorted(reasons.items())])
    # Shared read-only packed data. Only aggregate rank credits leave this host.
    with mp.get_context("fork").Pool(workers) as pool:
        rows = [r for pair in pool.map(query, jobs, chunksize=8) for r in pair]
    s.table(output/"ranks.tsv.gz", rows)
    s.write(output/"retrieval.tsv", list(summary(rows)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for k in ("folder", "release", "output"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.folder, args.release, args.output, args.workers)
