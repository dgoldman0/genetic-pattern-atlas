"""Compare the topology of joint family evidence on held-out marker blocks."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import json
import multiprocessing
from pathlib import Path
import sys

import numpy as np

from pattern_atlas.models import topology as top
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas import canonical_json
from pattern_atlas.research import biographies, lives, topology as study
from pattern_atlas.research.evolution import build_evolution_state
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.measurements import measure_members, discovery_and_replication
from pattern_atlas.research.patterns import index_patterns

SETTINGS = ("split", "full", "balanced")
MINIMUM = 80
STATE = {}


def groups(codes):
    cells = defaultdict(list)
    for i, k in enumerate(codes):
        cells[k].append(i)
    return [np.array(rows, dtype=int) for rows in cells.values()]


def balanced(indices, eras, regions, assays, seed):
    """Equal count per period within every region x assay stratum."""
    rng = np.random.default_rng(seed)
    keep = []
    for cell in groups(zip(regions[indices].tolist(), assays[indices].tolist())):
        rows = indices[cell]
        bins = [rows[eras[rows] == t] for t in study.PERIODS]
        n = min(map(len, bins))
        for b in bins:
            keep.extend(rng.permutation(b)[:n])
    return np.array(sorted(keep), dtype=int)


def exchanges(measured, flags, strata):
    """Flat positions grouped by equal stratum size for independent row permutations."""
    if (flags & ~measured).any():
        raise ValueError("Positive flag outside measured rows")
    varying = defaultdict(list)
    exchangeable = 0
    for rows in groups(strata):
        if len(rows) < 2:
            continue
        mask = measured[rows]
        n = mask.sum(axis=0)
        yes = flags[rows].sum(axis=0)
        exchangeable += int(n[n > 1].sum())
        for j in np.flatnonzero((yes > 0) & (yes < n)):
            varying[int(n[j])].append(rows[mask[:,j]] * flags.shape[1] + j)
    return [np.stack(v) for v in varying.values()], exchangeable


def shuffled(flags, blocks, rng):
    trial = flags.copy(order="C")
    if rng is not None:
        for indices in blocks:
            trial.flat[indices] = rng.permuted(flags.flat[indices], axis=1)
    return trial


def columns(matrix):
    return [int.from_bytes(bits, "little") for bits in np.packbits(matrix.T, axis=1, bitorder="little")]


def support(bits, indices, minimum):
    """Intersect row masks along the face lattice. Lower support prunes all cofaces."""
    result = {}
    def extend(prefix, start, common):
        for i in range(start, len(indices)):
            witnesses = common & bits[indices[i]]
            count = witnesses.bit_count()
            if count >= minimum:
                face = (*prefix, i)
                result[face] = count
                if len(face) < 4:
                    extend(face, i+1, witnesses)
    extend((), 0, -1)
    return result


def observable(masks, ix):
    a, b = (support(mask, ix, MINIMUM) for mask in masks)
    return a.keys() & b.keys()


def check_flags(entries, fit, t, ix, flags, measured):
    for e in entries:
        p = e["periods"][t]
        x = flags[fit][:, ix[e["id"]]]
        m = measured[fit][:, ix[e["id"]]]
        for key, value in (("families", len(x)), ("hits", (x.sum(1)>=2).sum()),
                           ("four", (x.sum(1)>=4).sum()), ("measured", (m.sum(1)>=2).sum()),
                           ("four_measured", (m.sum(1)>=4).sum()),
                           ("member_hits", x.sum(0).tolist()), ("member_measured", m.sum(0).tolist())):
            if value != p[key]:
                raise ValueError(f"Biography count mismatch: {e['id']} {t} {key}")


def prepare(data, obs, workers):
    entries = obs["lives"]
    names = sorted(obs["members"])
    ix = {e["id"]: [names.index(v) for v in e["members"]] for e in entries}
    rows = discovery_and_replication(data)
    if len(rows) != 10126 or len(data.cohort.fit_only) != 1853:
        raise ValueError("Wrong family split")
    st = build_evolution_state(data, index_patterns(data.store), workers=workers,
                               retain_chains=frozenset(k for k in names if k.startswith("lc:")))
    meta, split, full, flags, _ = measure_members(st, names, rows)
    if meta != obs["members"]:
        raise ValueError("Wrong catalog member descriptors")
    eras, regions, assays = st.horizon_id[rows], st.region_id[rows], st.assay_cat[rows]
    countries = np.array(st.countries)[rows]
    if not np.array_equal(st.is_cat[rows], ~st.is_fit_only[rows].astype(bool)):
        raise ValueError("Reference leakage")
    cache, schedule = {}, {}
    for scope in lives.SCOPES:
        subset = [e for e in entries if e["scope"] == scope]
        definitions = []
        for e in subset:
            chroms = [meta[m]["chrom"] for m in e["members"]]
            definitions.append((e["id"], tuple(e["members"]), chroms, ix[e["id"]]))
        keep = regions == 0 if scope == "WestEurasia" else np.ones(len(rows), bool)
        roles = [np.flatnonzero(keep & x[rows]) for x in (st.is_cat, st.is_fit_only)]
        for setting in SETTINGS:
            if setting == "balanced":
                roles = [balanced(r, eras, regions, assays, deterministic_seed(f"topo|{scope}|{i}"))
                         for i, r in enumerate(roles)]
            measured = np.isfinite(full[0] if setting == "full" else split[0])
            positive = flags if setting == "full" else (split[0] >= .80)
            periods, totals = [], []
            for t in study.PERIODS:
                selected = [r[eras[r] == t] for r in roles]
                if setting != "balanced" and list(map(len, selected)) != obs["sizes"][scope][t]:
                    raise ValueError("Family sample drift")
                if setting == "full":
                    check_flags(subset, selected[1], t, ix, flags, measured)
                strata, counts = [], []
                for r in selected:
                    mask, hits = measured[r], positive[r]
                    blocks, n = exchanges(mask, hits, zip(countries[r].tolist(), assays[r].tolist()))
                    strata.append((hits, blocks))
                    counts.append(dict(families=len(r), measured=int(mask.sum()), positives=int(hits.sum()),
                                       exchangeable=n, variable=sum(b.size for b in blocks)))
                masks = [columns(measured[r]) for r in selected]
                visible = [observable(masks, local) for _, _, _, local in definitions]
                periods.append((strata, visible))
                totals.append(counts)
            cache[scope,setting] = definitions, periods
            schedule[f"{scope}/{setting}"] = totals
    return cache, schedule


def describe(counts, visible, size):
    intervals = top.bars(counts)
    unknown = {f for n in range(1,5) for f in combinations(range(size), n) if f not in visible}
    details = []
    for s in range(1, 5):
        f = top.complex_at(counts, s)
        b = top.betti(f)
        if b != top.at_level(intervals, s):
            raise ValueError("Family topology recount failed")
        bounds = top.through(f, top.possible_fill(f, unknown)) if unknown and any(b[1:]) else b[1:]
        details.append(dict(betti=b, surviving=bounds, faces=list(map(len, top.strata(f))), **top.skeleton(f)))
    return dict(measurable=list(map(len, top.strata(visible))), levels=details, bars=intervals)


def trial(key, *, supplement=False):
    scope, setting, draw = key
    definitions, periods = STATE[scope,setting]
    rng = np.random.default_rng(deterministic_seed(f"topology|{scope}|{setting}|{draw}")) if draw else None
    snapshots, details, shapes = [], [], []
    history = []
    spectra = [[0]*3 for _ in range(4)]
    for t, (strata, visible) in enumerate(periods):
        a, b = (columns(shuffled(flags, blocks, rng)) for flags,blocks in strata)
        snapshot, counts = [], Counter()
        if supplement and setting == "split":
            history.append([])
        for (pid, members, chroms, ix), obs in zip(definitions, visible, strict=True):
            discovery, replication = support(a, ix, 1), support(b, ix, 1)
            joint = {f:min(n, replication[f]) for f,n in discovery.items() if f in replication and f in obs}
            levels = {f:min(n,4) for f,n in joint.items()}
            if history:
                history[-1].append(levels)
            intervals = top.bars(levels)
            for s in range(1, 5):
                for d, value in enumerate(top.at_level(intervals,s)):
                    spectra[s-1][d] += value
            record = study.forms(members, chroms, [f for f in obs if len(f)==4], joint)
            snapshot.append(record)
            summary = record.summary()
            counts.update(summary["connected"])
            if not draw:
                row = describe(levels, obs, len(members))
                details.append(dict(pattern=pid, t=t, forms=summary, **row))
        snapshots.append(snapshot)
        shapes.append(counts)
    result = study.trajectory(snapshots, detail=not draw)
    result.update(spectra=spectra, connected=sum(sum(x.values()) for x in shapes))
    if not draw:
        result.update(shapes=shapes, details=details)
    if supplement:
        return result, study.support_counts(snapshots, history, retain=not draw)
    return result


def repeat_for_support(key):
    return trial(key, supplement=True)


def support_replay(args, pool, result):
    root = Path(__file__).resolve().parent
    design = "0b3d3d0257851f2338f15d85c26ad41f4e91d420834a300df68bb934c80b6b10"
    primary = "e2dcca1ab717434566cba8d291d4aabd0fc8bf210423e1d17f77438a8e6f197b"
    biographies.read_pinned(root/"TOPOLOGY_SUPPORT.md", design)
    old = json.loads(biographies.read_pinned(root/"topology_families.json", primary))
    for k in ("schedule", "versions", "pins"):
        if old[k] != result[k]:
            raise ValueError(f"Changed family evidence: {k}")
    output = dict(design=design, primary=primary, comparisons={})
    for scope, setting in STATE:
        label = f"{scope}/{setting}"
        previous = old["comparisons"][label]
        reference = [previous["actual"]]
        if setting == "split":
            reference += previous["controls"]
        stats = []
        tasks = [(scope,setting,r) for r in range(len(reference))]
        for observed, (check, detail) in zip(reference, pool.map(repeat_for_support,tasks), strict=True):
            if canonical_json(observed) != canonical_json(check):
                raise ValueError("Failed to reproduce family evidence")
            stats.append(detail)
        output["comparisons"][label] = dict(actual=stats[0], controls=stats[1:])
        print(label, "recounted", flush=True)
    study.write_result(args.out, output)


def run(args):
    obs, pins = study.inputs(args.archive, args.history)
    if not all(pins[k] == v for k,v in catalog_pins().items()):
        raise ValueError("Catalog input pins changed")
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    if data.versions != {"adaptive_kinship": "0.5.0", "genetic_kinship": "0.2.6", "genetic_network": "0.9.0"}:
        raise ValueError("Wrong Discovery runtime")
    versions = dict(python=sys.version.split()[0], numpy=np.__version__, toolkit=data.versions)
    print("Verified inputs", versions, flush=True)
    cache, schedule = prepare(data, obs, args.workers)
    STATE.update(cache)
    del data
    print("Reproduced membership, roles and full-marker family counts", flush=True)
    result = dict(pins=pins, versions=versions, schedule=schedule, comparisons={})
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        if args.support:
            return support_replay(args, pool, result)
        for scope, setting in STATE:
            label = f"{scope}/{setting}"
            actual, *controls = pool.map(trial, [(scope,setting,i) for i in range(100)])
            result["comparisons"][label] = dict(actual=actual, controls=controls,
                                                decision=study.decision(actual,controls))
            print(label, "complete", flush=True)
    study.write_result(args.out, result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive","history","store","panel-dir","release-dir","out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--support", action="store_true", help="Recount connected opportunities")
    run(parser.parse_args())
