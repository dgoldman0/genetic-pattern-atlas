"""Paired simulations of template associations on the public catalog sampling frame."""
from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass
import gzip
from hashlib import sha256
from itertools import combinations
import multiprocessing
import sys
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.components import catalog_members
from pattern_atlas.history import Catalog
from pattern_atlas.models.markers import in_masked_region
from pattern_atlas.models.recognition import TwoCopyModel, two_copy_carrier_posterior
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.chronology import horizon_index

CHROMS = (1, 2, 3, 4, 5, 7)
MODES = ("raw", "technical", "ancestry", "current", "outside", "known")
CASES = ("population", "replacement", "moderate", "strong", "stable", "independent",
         "reassembly", "refuge", "turnover", "branching", "fusion", "equal", "parity")


def seeded(tag):
    return np.random.default_rng(deterministic_seed("concordance-stress|" + tag))


def panel_banks(index, positions, pc_cols):
    """Five independent banks of 12 masked, ranked, nonoverlapping template windows."""
    banks = [[] for _ in range(5)]
    for chrom in CHROMS:
        candidates = []
        for w in index.windows[chrom]:
            cols = np.asarray(w["cols"], dtype=int)
            if (len(cols) < 24 or not pc_cols.intersection(cols[:24])
                    or in_masked_region(chrom, positions[cols[0]], positions[cols[-1]])):
                continue
            bg = w["p_ref"][:24]
            scores = ((w["seq"][:, :24] - bg)**2).reshape(-1, 2, 12).sum(axis=2).min(axis=1)
            rank = int(np.argmax(scores))
            candidates.append((float(scores[rank]), w["start_cm"], w, rank))
        candidates.sort(key=lambda t: (-t[0], t[1]))
        for bank in banks:
            for slot in range(2):
                for i, (_, _, w, r) in enumerate(candidates):
                    if slot and max(w["start_cm"] - bank[-1]["end"], bank[-1]["start"] - w["end_cm"]) < 10:
                        continue
                    bank.append(dict(name=f"sld:{w['vids'][0]}:s{r+1}", chrom=chrom, start=w["start_cm"],
                                     end=w["end_cm"], cols=np.asarray(w["cols"][:24], int),
                                     theta=np.array([w["p_ref"][:24], w["seq"][r, :24]], dtype=float)))
                    candidates.pop(i)
                    break
                else:
                    raise ValueError(f"Insufficient eligible windows on chromosome {chrom}")
    cols = np.concatenate([w["cols"] for bank in banks for w in bank])
    if len(np.unique(cols)) != len(cols):
        raise ValueError("Repeated markers across banks")
    return banks


def standardize(x, cat):
    mean = x[cat].mean(axis=0)
    sd = x[cat].std(axis=0)
    return (x - mean) / np.where(sd > 1e-6, sd, 1.)


@dataclass
class Cohort:
    train: np.ndarray
    site: np.ndarray
    horizon: np.ndarray
    dates: list
    strata: np.ndarray
    assay: np.ndarray


def prepare(args, design_hash):
    from pattern_atlas.adapters.discovery import unpack_dosage
    from pattern_atlas.builders.partition import representative_rows
    from pattern_atlas.models.baselines import fit_loco_pca, fit_loco_pca_suite, project_pca_ridge
    from pattern_atlas.models.dating import parse_dating_distribution
    from pattern_atlas.research.inputs import load_catalog, catalog_pins
    from pattern_atlas.research.overlay import build_overlay
    from pattern_atlas.research.patterns import index_patterns

    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    c = data.cohort
    cat = [c.index_by_person[x[5]] for x in representative_rows(data.plan["roles"]["catalog"])]
    ids = np.r_[cat, c.fit_only]
    people = [c.members[i] for i in ids]
    if len(set(m.family for m in people)) != len(ids):
        raise ValueError("Multiple observations of a family")
    train = np.arange(len(ids)) < len(cat)
    dates = [parse_dating_distribution(m.mean_ce, m.roster.get("early"), m.roster.get("late"),
                                      m.registry.get("date")) for m in people]
    horizon = np.array([horizon_index(m.mean_ce) for m in people])
    sites = np.unique([m.site_id for m in people], return_inverse=True)[1]
    region = np.array([m.region(prefer_registry=True) for m in people])
    assay = np.array([m.assay for m in people])
    cohort = Cohort(train, sites, horizon, dates, region*10 + assay, np.eye(4)[assay, 1:])
    census = [np.bincount(horizon[t], minlength=5).tolist() for t in (train, ~train)]
    if census != [[1290, 1393, 1414, 2474, 1702], [299, 320, 253, 629, 352]]:
        raise ValueError(f"Unexpected family census {census}")
    pins = catalog_pins()
    catalog = Catalog(pins["store_manifest"], catalog_members(data.store))
    ref = c.panel_rows[c.reference]
    rows = c.panel_rows[ids]
    print("Verified public catalog, family roles and panel", census, flush=True)
    bases = fit_loco_pca_suite(data.packed, data.tv, ref, CHROMS, n_components=20)
    bases[0] = fit_loco_pca(data.packed, data.tv, ref, exclude_chroms=CHROMS, n_components=20)
    cols = np.unique(np.concatenate([b.cols for b in bases.values()]))
    banks = panel_banks(index_patterns(data.store), data.positions, set(cols))
    targets = [np.concatenate([w["cols"] for w in bank]) for bank in banks]
    for bank in banks:
        catalog.identify(tuple(w["name"] for w in bank))
    print("Ancestry markers", len(cols), "overlap per bank", [len(np.intersect1d(a, cols)) for a in targets],
          flush=True)
    # Opposite reference quartiles, with a single pseudocount at the pooled mean.
    order = project_pca_ridge(data.packed, ref, bases[0])[0][:, 0].argsort(kind="stable")
    n_tail = len(order)//4
    raw = unpack_dosage(data.packed, ref, cols)
    pooled = np.where(raw == 3, 0., .5*raw).sum(0) / np.maximum(1, (raw != 3).sum(0))
    def source(tranche):
        x = raw[tranche]
        return (np.where(x == 3, 0., .5*x).sum(0) + pooled) / (1 + (x != 3).sum(0))

    a, b = source(order[:n_tail]), source(order[-n_tail:])
    rng = seeded("background")
    backgrounds = np.empty((3, len(ids), len(cols)), np.int8)
    for j in range(0, len(ids), 256):
        batch = slice(j, j+256)
        mask = single_draws(unpack_dosage(data.packed, rows[batch], cols)) >= 0
        u = rng.random(mask.shape)
        for i, p in enumerate((a, (a+b)/2, b)):
            backgrounds[i, batch] = np.where(mask, u < p, -1)
    def make(key):
        return build_overlay(bases[key], cols, backgrounds, targets)

    with ThreadPoolExecutor(max_workers=min(4, args.workers)) as pool:
        overlays = dict(zip(bases, pool.map(make, bases), strict=True))
    info = dict(pins=pins, design_sha256=design_hash,
                python=sys.version.split()[0], toolkit=data.versions, numpy=np.__version__,
                horizon_counts=census, reference=len(ref), tail_size=n_tail,
                dates=dict(Counter(d.source for d in dates)), sites=len(set(sites)),
                projection_max_error=max(v[1] for v in overlays.values()),
                ancestry_markers=len(cols), banks=[])
    inputs = []
    for i, (bank, t) in enumerate(zip(banks, targets, strict=True)):
        proj = {k: v[0][i] for k, v in overlays.items()}
        if len(proj[0].slots):
            raise ValueError("Ancestry exclusion failed")
        mask = single_draws(unpack_dosage(data.packed, rows, t)).reshape(len(ids), 12, 24) >= 0
        info["banks"].append(dict(
            loci=[{k: w[k] for k in ("chrom", "name", "start", "end")} for w in bank],
            marker_columns_sha256=sha256(t.astype("<i8").tobytes()).hexdigest(),
            overlap={str(k): len(p.slots) for k, p in proj.items()},
            callability=round(float(mask.mean()), 7)))
        inputs.append((bank, mask, proj))
    print("Simulated background projections verified", info["projection_max_error"], flush=True)
    return (cohort, inputs, catalog), info


CORE = (0, 1, 2, 3)
WHOLE = (0, 1, 2, 3, 4, 5)
DAUGHTERS = (CORE, (0, 1, 4, 5))
NULLS = ("population", "replacement")


def truth(case):
    """Latent ordered positions and event ledger, independent of graph inference."""
    if case not in CASES:
        raise ValueError(case)
    groups = [(CORE,)] * 5
    if case in NULLS:
        groups = [()] * 5
    elif case == "turnover":
        groups = [(tuple(i+4 if i < t else i for i in CORE),) for t in range(5)]
    elif case == "reassembly":
        groups[2] = ()
    elif case in ("branching", "fusion"):
        groups = [(WHOLE,) if (t < 2) == (case == "branching") else DAUGHTERS for t in range(5)]

    events = []
    for t in range(4):
        if t == 1 and case in ("branching", "fusion"):
            events.append((case, t, groups[t], t+1, groups[t+1]))
        elif case == "reassembly" and t in (1, 2):
            if t == 1:
                events.append(("reassembly", 1, (CORE,), 3, (CORE,)))
        else:
            for a, b in zip(groups[t], groups[t+1], strict=True):
                events.append(("continuation", t, (a,), t+1, (b,)))
    return groups, events


def mapped_history(case, perm):
    groups, events = truth(case)
    def mapped(gs):
        return tuple(sorted(tuple(sorted(int(perm[i]) for i in g)) for g in gs))
    return [mapped(gs) for gs in groups], tuple(sorted(
        (kind, t, mapped(src), u, mapped(dst)) for kind, t, src, u, dst in events))


def latent(case, h, classes, u):
    """Couple uniform draws without changing marginal probabilities within ancestry."""
    n = len(h)
    if case in (*NULLS, "moderate", "strong", "stable"):
        z = classes[:, None] * .5
        prob = np.where((np.arange(12) // 2) % 2 == 0, .04+.48*z, .10+.08*z)
    else:
        prob = .5 if case == "parity" else .25
    if case == "parity":
        bits = u[:, :12] < .5
        bits[:, 3] = np.logical_xor.reduce(bits[:, :3], axis=1) ^ (h >= 2)
        return bits
    shared, paired = (.22, .12) if case in ("moderate", "stable") else (.48, .36)
    if case == "equal":
        shared, paired = .84, 0.
    draws = u[:, :12].copy()
    for t, groups in enumerate(truth(case)[0]):
        for j, g in enumerate(groups):
            active = h == t
            if len(groups) > 1:
                active &= (u[:, 16] >= .5) == j
            common = active & (u[:, 12] < shared)
            partners = active & ~common & (u[:, 12] < shared+paired)
            for k, col in enumerate(g):
                draws[common, col] = u[common, 13]
                draws[partners, col] = u[partners, 17+k//2]
    return draws < prob


def emissions(bank, mask, train, rng):
    """Pair all histories on the same nuisance draws, indexed by carrier status."""
    theta = np.stack([w["theta"] for w in bank])
    n = len(mask)
    one = rng.random(mask.shape)
    other = rng.random(mask.shape) < theta[:, 0]
    template_copy = rng.integers(0, 2, (n, 12, 1), dtype=np.int8)
    first = rng.integers(0, 2, mask.shape, dtype=np.int8) == template_copy
    errors = rng.random(mask.shape) < .005
    draws = np.array([np.where(first, one < theta[:, i], other) ^ errors for i in range(2)], np.int8)
    panels = {}
    for tag in ("complete", "sparse", "same"):
        values = np.full((2, n, 12), np.nan)
        coverage = np.empty((n, 12))
        for j in range(12):
            for is_train in (True, False):
                k = 0 if is_train or tag == "same" else 12
                rows = train == is_train
                x = draws[:, rows, j, k:k+12]
                if tag != "complete":
                    x = np.where(mask[rows, j, k:k+12], x, -1)
                coverage[rows, j] = (x[0] >= 0).mean(axis=1)
                model = TwoCopyModel(theta[j, :, k:k+12], np.array([.88, .12]))
                values[:, rows, j] = two_copy_carrier_posterior(x.reshape(-1, 12), model).reshape(2, -1)
        panels[tag] = values, coverage
    return draws, panels


def ancestry(cohort, h, rng):
    """Site draws induce clustering without changing the mean of either source indicator."""
    sites = cohort.site
    site_u = rng.random((sites.max()+1, 2))
    values = np.where(rng.random((len(h), 2)) < .65, site_u[sites], rng.random((len(h), 2)))
    replacement = np.array([.9, .75, .5, .25, .1])[h, None]
    # Site preference is correlated with source membership. Both roles leave together.
    keep = rng.random(len(site_u)) < (.85-.70*site_u.mean(axis=1))
    return (values < .5).sum(1), (values < replacement).sum(1), keep[sites]


def designs(cohort, classes, draws, projections):
    train = cohort.train
    outside = standardize(projections[0].project(classes, draws), train)
    source = np.eye(3)[classes, 1:]
    cov = {mode: {} for mode in MODES}
    for chrom in CHROMS:
        proj = projections[chrom]
        pcs = standardize(proj.project(classes, draws), train)
        tech = np.column_stack((cohort.assay, standardize(proj.coverage, train)))
        cov["technical"][chrom] = tech
        cov["ancestry"][chrom] = pcs
        cov["current"][chrom] = np.column_stack((pcs, tech))
        cov["outside"][chrom] = np.column_stack((outside, tech))
        cov["known"][chrom] = np.column_stack((source, tech))
    return cov


def scaled(panel, train, chroms, design, mode, use, features):
    """Use the concordance period fit on either a quartet or the full candidate set."""
    from pattern_atlas.models.quartets import normalize

    y, coverage = panel
    selector = np.ix_(use, features)
    cf = None if mode in ("raw", "ancestry") else coverage[selector].T
    chosen = chroms[features]
    cov = {c: design[c][use] for c in set(chosen)} if design else {}
    return normalize(y[selector].T, cf, chosen, cov, train[use], mode != "raw")


def validate_graph(catalog, names, groups, events, design, digest):
    """Bind the proposed modules and their shared cores to real catalog identities."""
    from pattern_atlas.history import Containment, Event, HistoryGraph, Period, Scenario, Timeline
    from pattern_atlas.research.chronology import HORIZONS

    if not any(groups):
        return
    graph = HistoryGraph(catalog, {design: digest})
    nodes = {}
    for t, gs in enumerate(groups):
        _, start, end = HORIZONS[t]
        cores = {tuple(sorted(set(a) & set(b))) for a, b in combinations(gs, 2) if set(a) & set(b)}
        for g in set(gs) | cores:
            pid = graph.define(names[i] for i in g)
            row = Timeline("simulation", pid, (Period(None if t == 0 else int(start), int(end), "strong"),),
                           design, f"period-{t}", variant=str(t))
            graph.add_timeline(row)
            nodes[t, g] = row
        for g in gs:
            for core in cores:
                if set(core) < set(g):
                    graph.add_containment(Containment(nodes[t, g].key, nodes[t, core].key, "shared_core_in"))
    if events:
        graph.add_scenario(Scenario("simulation", "estimated", tuple(
            Event(kind, tuple(nodes[t, g].node(0) for g in src),
                  tuple(nodes[u, g].node(0) for g in dst), "replicated_association")
            for kind, t, src, u, dst in events)))
    graph.validate()


def paired_draws(cohort, bank, mask, seed):
    """Generate every random input once, before any interventions."""
    n = len(mask)
    rng = seeded(seed)
    perm = rng.permutation(12)
    h = np.array([horizon_index(d.sample(rng)) for d in cohort.dates])
    stable, replacement, biased = ancestry(cohort, h, rng)
    u = rng.random((n, 20))
    calls, panels = emissions(bank, mask, cohort.train, rng)
    return perm, h, stable, replacement, biased, u, calls, panels


def observe(cohort, classes, projections, status, calls, panels):
    """Select the same potential marker draws for a given array of carrier states."""
    n = len(status)
    rows, cols = np.arange(n)[:, None], np.arange(12)[None, :]
    ix = (status, rows, cols)
    draws = calls[ix].reshape(n, -1)
    cov = designs(cohort, classes, draws, projections)
    obs = {key: (post[ix], cf) for key, (post, cf) in panels.items()}
    obs["carriers"] = (status, np.ones_like(status))
    return cov, obs


def write_trials(args, info, start, n, worker, cases, **metadata):
    """Write a fixed-order ledger, independent of worker count and output path."""
    print(f"Prepared backgrounds after {time.monotonic()-start:.1f} s", flush=True)
    ledger = args.out_dir / "trials.jsonl.gz"
    with ledger.open("xb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as out:
        with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            for i, records in enumerate(pool.map(worker, [(args.stage, r) for r in range(n)])):
                for row in records:
                    out.write((canonical_json(row) + "\n").encode())
                if i == 0 or (i+1) % 8 == 0:
                    print(f"Finished {i+1}/{n} paired seeds after {time.monotonic()-start:.1f} s", flush=True)
    meta = dict(stage=args.stage, replicates=n, inputs=info, cases=cases, **metadata,
                ledger_sha256=sha256(ledger.read_bytes()).hexdigest())
    (args.out_dir / "inputs.json").write_text(canonical_json(meta)+"\n")
    print(f"Completed {n*len(cases)} histories in {time.monotonic()-start:.1f} s", flush=True)
