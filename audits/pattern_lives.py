"""Apply the frozen network rules to the named evolution timelines."""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
from itertools import combinations
import json
import multiprocessing
from pathlib import Path
import sys
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.components import catalog_members
from pattern_atlas.history import Catalog, HistoryGraph
from pattern_atlas.models import association_graph as graph, overlap
from pattern_atlas.models.dating import parse_dating_distribution
from pattern_atlas.models.quartets import normalize, permute_features
from pattern_atlas.models.recognition import chain_target_posterior, two_copy_carrier_posterior
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.research.chronology import horizon_index
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.history import REPORTS
from pattern_atlas.research.lives import GRAPH, MODES, SCOPES, SHUFFLES, panels
from pattern_atlas.research.overlap import CALIBRATION_SHA256
from pattern_atlas.research.simulation import validate_graph

DESIGN = Path(__file__).with_name("PATTERN_LIVES_DESIGN.md")
DIGEST = sha256(DESIGN.read_bytes()).hexdigest()


def recognition(spec, rows, training=None):
    """Mask one contiguous half of the marker observations before measuring association."""
    chain = spec["kind"] == "binary"
    parts = spec["part_draws"] if chain else [spec["draws"]]
    blocks = [x[rows].copy() for x in parts]
    n = sum(x.shape[1] for x in blocks)
    if n < 2:
        raise ValueError("Cannot partition a single marker")
    if training is not None:
        offset = 0
        for x in blocks:
            first = np.arange(offset, offset+x.shape[1]) < n//2
            x[training[:, None] != first] = -1
            offset += x.shape[1]
    if chain:
        posterior = chain_target_posterior(blocks, spec["chain"], spec["target_states"], mode="pseudohaploid")
    else:
        posterior = two_copy_carrier_posterior(blocks[0], spec["model"])[:, spec["state_idx"]-1]
    called = sum((x >= 0).sum(axis=1) for x in blocks)
    if not np.array_equal(np.isfinite(posterior), called > 0):
        raise ValueError("Unobserved posterior")
    width = n if training is None else np.where(training, n//2, n-n//2)
    return posterior.astype(np.float32), (called/width).astype(np.float32), n


def features(st, names, rows):
    index = {p.pattern_id:p for p in st.patterns}
    columns = [index[k].idx for k in names]
    split = np.empty((len(rows), len(names)), np.float32)
    fraction = np.empty_like(split)
    observed_minor = np.zeros_like(split, bool)
    description = {}
    ix = np.ix_(rows, columns)
    full = np.where(st.o_mat[ix], st.p_mat[ix], np.nan)
    for j, name in enumerate(names):
        p = index[name]
        spec = st.two_copy_specs[name]
        original, _, n = recognition(spec, rows)
        np.testing.assert_allclose(original, full[:, j], rtol=1e-6, atol=1e-7, equal_nan=True)
        split[:, j], fraction[:, j], _ = recognition(spec, rows, st.is_cat[rows])
        if p.tier == "rare_pair":
            observed_minor[:,j] = (spec["draws"][rows] == 1).sum(axis=1) >= 2
        if p.n_markers != n:
            raise ValueError("Mismatch in recorded marker count")
        description[name] = dict(chrom=int(p.chrom), tier=p.tier, start=int(p.start_bp),
                                 end=int(p.end_bp), markers=n)
    if not np.array_equal((full >= .80) | observed_minor, st.direct_mat[ix]):
        raise ValueError("Mismatch in original evidence flags")
    return description, (split, fraction), (full, st.cf_mat[ix]), st.direct_mat[ix], observed_minor


def dated_periods(people):
    rng = np.random.default_rng(deterministic_seed("pattern-lives|dates"))
    dates = [parse_dating_distribution(m.mean_ce, m.roster.get("early"), m.roster.get("late"),
                                       m.registry.get("date")) for m in people]
    return np.array([[horizon_index(d.sample(rng)) for d in dates] for _ in range(20)])


def geography(values, hit, measured, limit=None):
    counts = Counter(values[hit].tolist())
    denom = Counter(values[measured].tolist())
    keys = sorted(denom, key=lambda name: (-counts[name], -denom[name], name))
    if limit is not None:
        keys = [k for k in keys if counts[k]][:limit]
    return [[k, counts[k], denom[k]] for k in keys]


def describe_life(entry, names, flags, minor, observed, h, draws, sites, countries, regions, controls):
    """Use a constant definition for counts. Record active-only summaries separately."""
    ix = [names.index(k) for k in entry["members"]]
    positive = flags[:,ix]
    adequate = observed[:,ix]
    hit = positive.sum(1) >= 2
    multiple = positive.sum(1) >= 4
    callable2 = adequate.sum(1) >= 2
    callable4 = adequate.sum(1) >= 4
    raw = minor[:,ix].sum(1) >= 2
    by_date = np.stack([np.bincount(row[hit], minlength=5) for row in draws])
    shuffled = np.stack([np.bincount(h[x[:,ix].sum(1) >= 2], minlength=5) for x in controls])
    periods = []
    for t, assessment in enumerate(entry["history"]):
        mask = h == t
        selected = mask & hit
        measured = mask & callable2
        distribution = Counter(sites[selected].tolist())
        active = assessment["active"]
        active_hit = None if len(active)<2 else int((positive[mask][:,active].sum(1)>=2).sum())
        periods.append(dict(
            **assessment, families=int(mask.sum()), measured=int(measured.sum()), hits=int(selected.sum()),
            four_measured=int((mask & callable4).sum()), four=int((mask & multiple).sum()),
            observed_minor=int((mask & raw).sum()), active_hits=active_hit,
            sites=len(distribution), largest_site=max(distribution.values(),default=0),
            countries=geography(countries, selected, measured, 4),
            regions=geography(regions, selected, measured),
            date_counts=by_date[:,t].tolist(), shuffled=shuffled[:,t].tolist(),
            member_hits=positive[mask].sum(0).tolist(), member_measured=adequate[mask].sum(0).tolist()))
    return periods


def frames(st, rows, names, meta, entries, split, full, flags, minor, cohort):
    """Prepare the observation record and fit each period on the catalog role only."""
    chroms = np.array([meta[m]["chrom"] for m in names])
    prepared = {}
    for scope in SCOPES:
        keep = np.ones(len(rows),bool) if scope=="Global" else st.region_id[rows]==0
        scoped = [e for e in entries if e["scope"] == scope]
        fit = keep & st.is_fit_only[rows]
        rr = rows[fit]
        h = st.horizon_id[rr]
        people = [cohort.members[i] for i in rr]
        years = dated_periods(people)
        sites = np.array([p.site_id for p in people])
        countries = np.array(st.countries)[rr]
        regions = np.array(MACRO_REGIONS)[st.region_id[rr]]
        strata = (h.astype(int)*10+st.region_id[rr])*10+st.assay_cat[rr]
        controls = [permute_features(flags[fit].T, strata,
                    seed=deterministic_seed(f"lives-flags|{scope}|{r}")).T for r in range(SHUFFLES)]
        for e in scoped:
            e["periods"] = describe_life(e, names, flags[fit], minor[fit], np.isfinite(full[0][fit]),
                                         h, years, sites, countries, regions, controls)
            del e["history"]
        for mode in MODES:
            values, coverage = full if mode=="whole" else split
            blocks = []
            for t in range(5):
                use = keep & (st.horizon_id[rows]==t)
                ids = rows[use]
                cat = st.is_cat[ids]
                cov = {k:v[ids] for k,v in st.cov10_by_chrom.items()}
                z = normalize(values[use].T, coverage[use].T, chroms, cov, cat, mode!="raw")
                bins = st.region_id[ids].astype(int)*10 + st.assay_cat[ids]
                blocks.append([(np.ascontiguousarray(z[:,m]), bins[m]) for m in (cat,~cat)])
            prepared[scope,mode] = blocks
    return prepared


def check_panel(blocks, subset, cutoff, catalog, names):
    checks, groups, accepted = [], [], {}
    reduced = [tuple(x[:,subset] for x in role) for role in blocks]
    original, _ = graph.reconstruct(reduced)
    for t, (block, existing) in enumerate(zip(reduced, original, strict=True)):
        result = overlap.search(block)
        joint = result["score"] is not None and result["score"] > cutoff
        strict = overlap.separated(result, cutoff)
        if strict:
            accepted[t] = overlap.proposals(result["choice"])
        groups.append(overlap.supplement(existing, result, cutoff))
        checks.append(dict(eligible=result["eligible"], choice=result["choice"], reason=result["reason"],
                           score=result["score"], joint=joint, strict=strict))
    events = graph.transitions(groups, reduced)
    supported = []
    for event in events:
        kind, t, left, u, right = event
        if ((kind=="branching" and accepted.get(u)==right) or
                (kind=="fusion" and accepted.get(t)==left)):
            supported.append(event)
    validate_graph(catalog, [names[k] for k in subset], groups, events, DESIGN.name, DIGEST)
    return dict(index=subset, checks=checks, groups=groups, events=events, supported=supported)


def network(blocks, cutoff, catalog, names):
    groups, events = graph.reconstruct(blocks)
    validate_graph(catalog, names, groups, events, DESIGN.name, DIGEST)
    tested, passed = [], []
    for t,(x,y) in enumerate(blocks):
        measurable, edges = [], []
        for i,j in combinations(range(len(names)), 2):
            a, b = graph.supported(x,i,j), graph.supported(y,i,j)
            if a and b:
                measurable.append((i,j))
                if a.z >= 3 and b.z >= 1.5:
                    edges.append((i,j))
        if graph.maximal_groups(edges) != groups[t] or graph.replicated_edges(x,y) != edges:
            raise ValueError("Frozen search disagrees with the pair census")
        tested.append(measurable)
        passed.append(edges)
    return dict(tested=tested, passed=passed, groups=groups, events=events,
                panels=[check_panel(blocks, ix, cutoff, catalog, names) for ix in panels(len(names))])


def compare(task):
    scope, mode, repeat = task
    prepared, entries, columns, catalog, cutoff = STATE
    blocks = []
    for t, epoch in enumerate(prepared[scope,mode]):
        pair = []
        for role, (values, strata) in enumerate(epoch):
            if repeat:
                key = f"lives|{scope}|{repeat}|{t}|{role}"
                values = permute_features(values, strata, seed=deterministic_seed(key))
            pair.append(values.T.astype(float))
        blocks.append(pair)
    results = []
    for entry in entries:
        if entry["scope"] == scope:
            names = entry["members"]
            ix = [columns[m] for m in names]
            restricted = [(d[:,ix], r[:,ix]) for d,r in blocks]
            results.append(dict(id=entry["id"], mode=mode, control=repeat,
                                **network(restricted, cutoff, catalog, names)))
    return results


def timelines(history):
    out = []
    for key,t in sorted(history.timelines.items()):
        if not t.context.startswith("evolution:"):
            continue
        scope = t.context.split(":")[1].split("_")[0]
        members = sorted(history.patterns[t.pattern_id], key=lambda x:history.catalog.members[x].chrom)
        if len(set(history.catalog.members[m].chrom for m in members)) != len(members):
            raise ValueError("Multiple members on one chromosome")
        pool = t.context.split("_")[1]
        prefix = f"hierarchy:{scope}_{pool}_"
        related = [u for u in history.timelines.values() if u.context.startswith(prefix)]
        nested = dict(smaller=[], larger=[], same=[])
        for row in related:
            parts = set(history.patterns[row.pattern_id])
            rel = ("smaller" if parts<set(members) else "larger" if parts>set(members)
                   else "same" if parts==set(members) else None)
            if rel:
                nested[rel].append(row.key)
        periods = [dict(state=p.state, active=sorted(members.index(m) for m in p.active_members),
                        strength=p.measures) for p in t.periods]
        out.append(dict(id=t.pattern_id, key=key, record=t.record, members=members, scope=scope,
                        history=periods, source=t.evidence, related=nested))
    if len({r["id"] for r in out}) != 28 or sum(len(panels(len(r["members"]))) for r in out) != 64:
        raise ValueError("Named history census changed")
    return out


def run(args):
    from pattern_atlas.builders.partition import representative_rows
    from pattern_atlas.research.evolution import build_evolution_state
    from pattern_atlas.research.inputs import STORE_MANIFEST_PIN, catalog_pins, load_catalog
    from pattern_atlas.research.patterns import index_patterns
    global STATE
    start = time.monotonic()
    args.out_dir.mkdir(parents=True, exist_ok=False)
    raw = args.calibration.read_bytes()
    if sha256(raw).hexdigest() != CALIBRATION_SHA256:
        raise ValueError("Wrong calibration")
    cutoff = json.loads(raw)["cutoff"]
    if sha256((args.history/"graph.json").read_bytes()).hexdigest() != GRAPH:
        raise ValueError("Wrong history graph")
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    catalog = Catalog(STORE_MANIFEST_PIN, catalog_members(data.store))
    history = HistoryGraph.load(args.history, catalog, sources=args.reports)
    if history.sources != REPORTS:
        raise ValueError("Wrong history sources")
    entries = timelines(history)
    names = sorted(set(m for e in entries for m in e["members"]))
    if len(names)!=132:
        raise ValueError("Unexpected constituent count")
    print("Catalog, graph and named histories verified", len(entries), len(names), flush=True)
    cat = [data.cohort.index_by_person[r[5]] for r in representative_rows(data.plan["roles"]["catalog"])]
    rows = np.array(cat + data.cohort.fit_only.tolist())
    if len(cat)!=8273 or len(rows)!=10126 or len({data.cohort.members[i].family for i in rows})!=len(rows):
        raise ValueError("Wrong family partition")
    st = build_evolution_state(data, index_patterns(data.store), workers=args.workers,
                               retain_chains=frozenset(k for k in names if k.startswith("lc:")))
    print(f"Catalog measurements after {time.monotonic()-start:.1f} s", flush=True)
    meta, split, full, flags, minor = features(st, names, rows)
    prepared = frames(st, rows, names, meta, entries, split, full, flags, minor, data.cohort)
    sizes = {scope:[[len(x[1]) for x in epoch] for epoch in prepared[scope,"adjusted"]] for scope in SCOPES}
    print("Marker and family checks passed", sizes, flush=True)
    overlap.candidates()
    STATE = prepared, entries, {k:i for i,k in enumerate(names)}, catalog, cutoff
    versions = dict(python=sys.version.split()[0], numpy=np.__version__, toolkit=data.versions)
    del st, data
    ledger = args.out_dir/"networks.jsonl.gz"
    tasks = [(s,m,r) for s in SCOPES for m in MODES for r in range(SHUFFLES+1)]
    with ledger.open("xb") as file, gzip.GzipFile(fileobj=file, filename="", mode="wb", mtime=0) as stream:
        with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            for i, results in enumerate(pool.map(compare, tasks)):
                for trial in results:
                    stream.write((canonical_json(trial)+"\n").encode())
                if (i+1)%17 == 0:
                    print(f"Finished {i+1}/{len(tasks)} batches after {time.monotonic()-start:.1f} s", flush=True)
    observations = dict(pins=dict(**catalog_pins(), **REPORTS, graph=GRAPH, design=DIGEST,
                                  calibration=CALIBRATION_SHA256), versions=versions, sizes=sizes,
                        members=meta, lives=entries, ledger_sha256=sha256(ledger.read_bytes()).hexdigest())
    (args.out_dir/"observations.json").write_text(canonical_json(observations)+"\n")
    print(f"Completed in {time.monotonic()-start:.1f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("store", "panel-dir", "release-dir", "history", "reports", "calibration", "out-dir"):
        parser.add_argument("--"+option, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    run(parser.parse_args())
