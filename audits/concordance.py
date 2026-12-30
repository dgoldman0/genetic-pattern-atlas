"""Measure quartet agreement across time using the frozen CONCORDANCE_DESIGN.md."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.components import catalog_members
from pattern_atlas.history import Catalog, HistoryGraph
from pattern_atlas.models.markers import in_masked_region
from pattern_atlas.models.quartets import measure, permute_features, preferred_gain, sign_reference, site_means
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.history import REPORTS


MIN_ROWS = 80
MIN_EFFECTIVE = 8
GAP = 0.02
SCALES = ("local", "linked", "distant", "unlinked", "selected")
BATCH = 128


def describe_graph(graph):
    """Describe simultaneous membership and composition separately from transitions."""
    hierarchy = defaultdict(list)
    composition = []
    for key, t in sorted(graph.timelines.items()):
        if t.source == "hierarchical.json":
            hierarchy[t.context].append(set(graph.patterns[t.pattern_id]))
        if t.source != "evolution.json":
            continue
        active = [set(p.active_members) for p in t.periods]
        ever = set.union(*active)
        always = set.intersection(*active)
        overlap = [round(len(a & b) / len(a | b), 6) if a and b else None
                   for a, b in zip(active, active[1:])]
        composition.append({
            "timeline": key, "states": [p.state for p in t.periods],
            "always": len(always), "sometimes": len(ever - always),
            "never_active": len(graph.patterns[t.pattern_id]) - len(ever),
            "consecutive_jaccard": overlap,
        })
    nesting = {}
    for context, sets in hierarchy.items():
        counts = Counter("disjoint" if a.isdisjoint(b) else "nested" if a < b or b < a else "crossing"
                         for a, b in combinations(sets, 2))
        nesting[context] = {"definitions": len(sets), **counts}
    return {"nesting": nesting, "composition": composition}


def window_plan(data, index):
    windows = []
    counts = Counter()
    for chrom, group in index.windows.items():
        for w in group:
            counts["total"] += 1
            cols = w["cols"]
            if in_masked_region(chrom, data.positions[int(cols[0])], data.positions[int(cols[-1])]):
                counts["masked"] += 1
            elif len(cols) < 16:
                counts["too_short"] += 1
            else:
                counts["eligible"] += 1
                windows.append((chrom, w))
    return windows, dict(counts)


def template_quartets(windows):
    """Quartet indices refer to one of four ordered blocks on a ranked template."""
    plans = {"local": np.arange(len(windows) * 4).reshape(-1, 4)}
    groups = {key: [] for key in ("linked", "distant", "unlinked")}
    by_chr = defaultdict(list)
    for i, (c, _) in enumerate(windows):
        by_chr[c].append(i)

    def bins(ids):
        n = len(ids) // 4
        return zip(*(ids[i*n:(i+1)*n] for i in range(4)))

    for ids in by_chr.values():
        i = 0
        while i + 3 < len(ids):
            a, *_, d = ids[i:i+4]
            if windows[d][1]["end_cm"] - windows[a][1]["start_cm"] <= 2.5:
                groups["linked"].append(ids[i:i+4])
                i += 4
            else:
                i += 1
        for q in bins(ids):
            if all(windows[j][1]["start_cm"] - windows[i][1]["end_cm"] >= 10
                   for i, j in zip(q, q[1:])):
                groups["distant"].append(q)
    for q in bins(list(range(len(windows)))):
        if len({windows[i][0] for i in q}) == 4:
            groups["unlinked"].append(q)
    for key, rows in groups.items():
        plans[key] = np.array([[4*i + (j+offset) % 4 for j, i in enumerate(row)]
                               for row in rows for offset in range(4)], dtype=int).reshape(-1, 4)
    common = set.intersection(*(set((q // 4).ravel()) for q in plans.values()))
    for key, rows in list(plans.items()):
        keep = np.isin(rows // 4, list(common)).all(axis=1)
        plans[f"{key}_common"] = rows[keep]
    return plans, common


def graph_quartets(graph):
    partial = {t.pattern_id for t in graph.timelines.values() if t.evidence.get("membership") == "diagnostics_only"}
    owner = defaultdict(list)
    diagnostics = []
    for pid, members in sorted(graph.patterns.items()):
        choices = list(combinations(members, 4))
        if pid in partial:
            diagnostics.extend(choices)
            continue
        if len(choices) > 16:
            rng = np.random.default_rng(deterministic_seed("concordance|" + pid))
            choices = [choices[i] for i in rng.choice(len(choices), 16, replace=False)]
        for q in choices:
            owner[q].append(pid)
    names = sorted(set(m for members in graph.patterns.values() for m in members))
    idx = {m: i for i, m in enumerate(names)}
    def indices(groups):
        return np.array([[idx[m] for m in q] for q in groups], dtype=int).reshape(-1, 4)
    return names, {"selected": indices(sorted(owner)), "diagnostics": indices(diagnostics)}, owner


def block_features(data, rows, windows, workers):
    """Extract both halves once, with no imputation of unobserved blocks."""
    from pattern_atlas.adapters.discovery import unpack_dosage

    values = np.empty((2, 4 * len(windows), len(rows)), dtype=np.float32)
    coverage = np.empty_like(values)
    panel_rows = data.cohort.panel_rows[rows]

    def extract(i):
        _, w = windows[i]
        draws = single_draws(unpack_dosage(data.packed, panel_rows, w["cols"]))
        match = 1.0 - np.abs(draws - w["seq"][0])
        observed = draws >= 0
        match[~observed] = 0
        for j, block in enumerate(np.array_split(np.arange(len(w["cols"])), 4)):
            for side, cols in enumerate(np.array_split(block, 2)):
                n = observed[:, cols].sum(axis=1)
                coverage[side, 4*i+j] = n / len(cols)
                values[side, 4*i+j] = np.where(n, match[:, cols].sum(axis=1) / np.maximum(1, n), np.nan)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(extract, range(len(windows))))
    return values, coverage


def normalize(values, coverage, chroms, covariates, train, adjusted):
    """Scale both roles using only catalog data of that period, retaining NaN masks."""
    out = np.full_like(values, np.nan, dtype=np.float32)
    for i, vec in enumerate(values):
        ok = np.isfinite(vec)
        fit = ok & train
        if fit.sum() < MIN_ROWS:
            continue
        y = vec.astype(np.float64)
        if adjusted:
            x0 = covariates[chroms[i]]
            x = np.column_stack((np.ones(len(y)), x0, coverage[i]))
            design = x[fit]
            gram = design.T @ design
            diag = np.arange(1, len(gram))
            gram[diag, diag] += 1.0
            y -= x @ np.linalg.solve(gram, design.T @ y[fit])
        sd = float(y[fit].std())
        if sd > 1e-10:
            out[i] = np.clip((y - y[fit].mean()) / sd, -3, 3)
    return out


def summarize_sites(sums, counts, sites, token):
    eff = site_means(sums, counts, sites)
    n = len(eff)
    result = {"families": int((counts > 0).sum()), "sites": n, "gain": None, "p_site": None}
    if n:
        result["gain"] = round(float(eff.mean()), 8)
        if n > 1:
            result["max_delete_change"] = round(float(np.abs(eff - eff.mean()).max() / (n-1)), 8)
        if n >= 30:
            result["p_site"] = sign_reference(eff, seed=deterministic_seed(token), draws=9999)
    return result


def status(q):
    return np.where(q.complete < MIN_ROWS, -3, np.where(q.variable, q.winner, -2))


def score_plan(plan, arrays, sites, token, keep_rows=False):
    """Re-run the identical discovery and evaluation logic for data and controls."""
    results = {}
    scores = {k: (np.zeros(len(v)), np.zeros(len(v), dtype=int)) for k, v in sites.items()}
    calls = {k: [] for k in arrays}
    deltas = {k: [] for k in arrays}
    records = []
    for start in range(0, len(plan), BATCH):
        q = plan[start:start+BATCH]
        data = {k: np.asarray(v[q], dtype=np.float64) for k, v in arrays.items()}
        stats = {k: measure(x, min_rows=MIN_ROWS, min_effective=MIN_EFFECTIVE, gap=GAP)
                 for k, x in data.items()}
        codes = {k: status(x) for k, x in stats.items()}
        for k in arrays:
            calls[k].extend(codes[k].tolist())
            deltas[k].extend(stats[k].delta.tolist())
        if keep_rows:
            for i in range(len(q)):
                records.append({k: [int(codes[k][i]), int(x.complete[i]), round(float(x.margin[i]), 7),
                                    round(float(x.delta[i]), 7) if np.isfinite(x.delta[i]) else None]
                                for k, x in stats.items()})
        for k in sites:
            use = (codes["discovery"] >= 0) & (codes[k] >= -1)
            if not use.any():
                continue
            products = preferred_gain(data[k][use], codes["discovery"][use])
            sums, counts = scores[k]
            sums += np.nansum(products, axis=0)
            counts += np.isfinite(products).sum(axis=0)

    prior = np.array(calls["discovery"], dtype=int)
    nominated = prior >= 0
    mode = np.bincount(prior[nominated], minlength=3).argmax()
    for k, values in calls.items():
        x = np.array(values, dtype=int)
        selected = np.ones(len(x), dtype=bool) if k == "discovery" else nominated
        d = np.array(deltas[k])[selected]
        good = selected & (x >= 0)
        report = {
            "n": int(selected.sum()), "low_rows": int((selected & (x == -3)).sum()),
            "low_variation": int((selected & (x == -2)).sum()),
            "unresolved": int((selected & (x == -1)).sum()), "decisive": int(good.sum()),
            "delta_n": int(np.isfinite(d).sum()),
            "median_delta": round(float(np.nanmedian(d)), 6) if np.isfinite(d).any() else None,
        }
        if k == "discovery":
            report["pairings"] = np.bincount(x[good], minlength=3).tolist()
        else:
            report.update({
                "agree": int((x[good] == prior[good]).sum()),
                "disagree": int((x[good] != prior[good]).sum()),
                "geometry_agree": int((x[good] == mode).sum()),
                "site_score": summarize_sites(*scores[k], sites[k], token + "|" + k),
            })
        results[k] = report
    return results, records


def analyze(data, st, rows, plans, names, chroms, values, coverage, workers, ledger, owners=None):
    """Evaluate one family of feature matrices, with the same rows for every scale."""
    outcomes = defaultdict(dict)
    all_sites = np.array([data.cohort.members[i].site_id for i in rows])
    masks = {"Global": np.ones(len(rows), dtype=bool), "WestEurasia": st.region_id[rows] == 0}
    cat = st.is_cat[rows]
    early = st.mean_ce[rows] < 0
    strata = ((st.horizon_id[rows].astype(int) * 10 + st.region_id[rows]) * 10 + st.assay_cat[rows])
    for adjusted in (True, False):
        scaled = {}
        for period, mask in (("early", early), ("late", ~early)):
            train = cat[mask]
            covs = {c: cov[rows[mask]] for c, cov in st.cov10_by_chrom.items()}
            for side in range(len(values)):
                if period == "late" and side == 0 and len(values) > 1 and not adjusted:
                    continue
                x = normalize(values[side][:, mask], coverage[side][:, mask], chroms, covs, train, adjusted)
                if period == "early" and side == 0:
                    scaled["discovery", 0] = np.ascontiguousarray(x[:, train])
                scaled[period, side] = np.ascontiguousarray(x[:, ~train])
        for mode in (("adjusted", "shuffled", "same_markers", "regional") if adjusted else ("raw",)):
            if mode == "same_markers" and len(values) == 1:
                continue
            region = masks["WestEurasia" if mode == "regional" else "Global"]
            sites, arrays = {}, {}
            for group, keep in (("discovery", cat & early), ("early", ~cat & early), ("late", ~cat & ~early)):
                side = 0 if group == "discovery" or mode == "same_markers" else len(values) - 1
                array = scaled[group, side]
                if mode == "shuffled":
                    array = permute_features(array, strata[keep], seed=deterministic_seed("shuffle|" + group))
                if mode == "regional":
                    array = np.ascontiguousarray(array[:, region[keep]])
                if group != "discovery":
                    sites[group] = all_sites[keep & region]
                arrays[group] = array

            def evaluate(key):
                return score_plan(plans[key], arrays, sites, key + "|" + mode,
                                  keep_rows=mode == "adjusted" and not key.endswith("_common"))

            keys = [key for key in plans if mode == "adjusted" or not key.endswith("_common")]
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for key, (result, records) in zip(keys, pool.map(evaluate, keys)):
                    outcomes[key][mode] = result
                    if records:
                        for q, r in zip(plans[key], records, strict=True):
                            parts = tuple(names[i] for i in q)
                            item = {"group": key, "members": parts, "measurements": r}
                            if owners is not None:
                                item["pattern_ids"] = owners[parts]
                            ledger.write((canonical_json(item) + "\n").encode())
            print(f"Completed {mode} for {keys}", flush=True)
        del scaled
    return outcomes


def run(args):
    from pattern_atlas.builders.partition import representative_rows
    from pattern_atlas.research.evolution import build_evolution_state
    from pattern_atlas.research.inputs import STORE_MANIFEST_PIN, catalog_pins, load_catalog
    from pattern_atlas.research.patterns import index_patterns

    begin = time.monotonic()
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    index = index_patterns(data.store)
    graph = HistoryGraph.load(args.history, Catalog(STORE_MANIFEST_PIN, catalog_members(data.store)),
                              sources=args.reports)
    if graph.sources != REPORTS:
        raise ValueError("Unexpected history sources")
    identity = sha256((args.history / "graph.json").read_bytes()).hexdigest()
    if identity != "dba7db2d304fc990842299159bccbf3332fd66b031c75b37813227a7d0367a39":
        raise ValueError("Unexpected history build")
    print(f"Verified inputs in {time.monotonic()-begin:.1f}s", flush=True)
    st = build_evolution_state(data, index, workers=args.workers)
    print(f"Prepared states in {time.monotonic()-begin:.1f}s", flush=True)
    catalog = [data.cohort.index_by_person[r[5]] for r in representative_rows(data.plan["roles"]["catalog"])]
    rows = np.array(catalog + data.cohort.fit_only.tolist(), dtype=int)
    if len({data.cohort.members[i].family for i in rows}) != len(rows):
        raise ValueError("Multiple observations from a family")
    if not np.all((st.is_cat | st.is_fit_only)[rows]):
        raise ValueError("Unexpected role in evaluation")
    census = Counter()
    for i in rows:
        role = "catalog" if st.is_cat[i] else "fit"
        period = "early" if st.mean_ce[i] < 0 else "late"
        census[f"Global_{role}_{period}"] += 1
        if st.region_id[i] == 0:
            census[f"WestEurasia_{role}_{period}"] += 1
    windows, window_counts = window_plan(data, index)
    plans, common = template_quartets(windows)
    window_counts["common"] = len(common)
    names = [w["vids"][0] + f":block{j}" for _, w in windows for j in range(4)]
    chroms = [c for c, _ in windows for _ in range(4)]
    graph_names, selected, owners = graph_quartets(graph)
    by_name = {p.pattern_id: p for p in st.patterns}
    cols = np.array([by_name[name].idx for name in graph_names])
    for t in graph.timelines.values():
        if t.evidence.get("membership") == "diagnostics_only":
            for q in selected["diagnostics"]:
                owners[tuple(graph_names[i] for i in q)] = [t.pattern_id]
    print(f"Census {census}, windows {window_counts}, quartet plan",
          {key: len(v) for key, v in {**plans, **selected}.items()}, flush=True)
    args.out_dir.mkdir(exist_ok=False, parents=True)
    trace = args.out_dir / "quartets.jsonl.gz"
    with trace.open("xb") as f, gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as ledger:
        y, cf = block_features(data, rows, windows, args.workers)
        results = analyze(data, st, rows, plans, names, chroms, y, cf, args.workers, ledger)
        del y, cf
        which = np.ix_(rows, cols)
        y = np.where(st.o_mat[which], st.p_mat[which], np.nan).T[None, :, :]
        cf = st.cf_mat[which].T[None, :, :]
        results.update(analyze(data, st, rows, selected, graph_names, st.pat_chroms[cols],
                               y, cf, args.workers, ledger, owners))
    decision = {}
    for key in SCALES:
        actual = results[key]["adjusted"]["late"]["site_score"]
        control = results[key]["shuffled"]["late"]["site_score"]
        if actual["p_site"] is None or control["gain"] is None:
            decision[key] = "unresolved"
        elif actual["p_site"] <= 0.01 and actual["gain"] > control["gain"] and actual["gain"] > 0:
            decision[key] = "transfer"
        else:
            decision[key] = "no_qualifying_transfer"
    result = {
        "pins": {**catalog_pins(), "history": identity, **graph.sources},
        "environment": {"toolkit": data.versions, "numpy": np.__version__},
        "sampling": dict(census), "windows": window_counts, "primary": decision,
        "graph": describe_graph(graph), "comparison": dict(results),
        "quartets_sha256": sha256(trace.read_bytes()).hexdigest(),
        "graph_quartet_owners": len({p for keys in owners.values() for p in keys}),
    }
    (args.out_dir / "summary.json").write_text(canonical_json(result) + "\n", encoding="utf-8")
    print(f"Finished in {time.monotonic()-begin:.1f}s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("store", "panel-dir", "release-dir", "history", "reports", "out-dir"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    run(parser.parse_args())
