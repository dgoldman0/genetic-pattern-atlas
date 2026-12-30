"""Two selected ancient patterns. Freeze predictor groups before reading the replication outcomes."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.history import Catalog, HistoryGraph
from pattern_atlas.models.group_prediction import compare_slopes, member_mean, summarize_cells
from pattern_atlas.models.quartets import normalize, permute_features
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.research.evolution import build_evolution_state
from pattern_atlas.research.inputs import STORE_MANIFEST_PIN, catalog_pins, load_catalog
from pattern_atlas.research.measurements import discovery_and_replication, measure_members
from pattern_atlas.research.patterns import index_patterns

GRAPH = "f77344056d877460301d2c17b28b0122cee5df5254a5ff83a65c8658a02c0f6f"
GLOBAL = "hpat_e7a7b55f1bc9"
SUBSET = "hpat_a23560e85d63"
WEST = "hpat_685c92bd9ef3"
CONTROLS = 99
DESIGN = Path(__file__).with_name("INTERNAL_PATTERNS_DESIGN.md")


def summarize_flags(flags, observed, pred, target):
    hits = flags.sum(axis=1)
    multi = hits >= 2
    a, b = flags[:, pred].sum(axis=1), flags[:, target].sum(axis=1)
    oa, ob = observed[:, pred].sum(axis=1), observed[:, target].sum(axis=1)
    return dict(
        n=len(flags), measured=int((observed.sum(axis=1) >= 2).sum()), flagged=int(multi.sum()),
        predictor_two=int((a >= 2).sum()), predictor_two_eligible=int((oa >= 2).sum()),
        target_two=int((b >= 2).sum()), target_two_eligible=int((ob >= 2).sum()),
        both_sides=int(((a > 0) & (b > 0)).sum()), both_eligible=int(((oa > 0) & (ob > 0)).sum()),
        both_sides_two=int(((a >= 2) & (b >= 2)).sum()),
        predictor_flags_among_flagged=[int((multi & (a == n)).sum()) for n in range(len(pred)+1)],
        contributions=flags[multi].sum(axis=0).tolist(),
        lost_if_removed=flags[hits == 2].sum(axis=0).tolist(),
    )


def prepare(st, cohort, rows, entry, split, flags, full, chroms, remove_site, adjusted):
    scope = np.ones(len(rows), bool) if entry.evidence["scope"] == "Global" else st.region_id[rows] == 0
    sites = np.array([cohort.members[i].site_id for i in rows])
    countries = np.array(st.countries)[rows]
    result = []
    for t, period in enumerate(entry.periods):
        keep = scope & (st.horizon_id[rows] == t)
        fit = keep & st.is_fit_only[rows]
        multi = fit & (flags.sum(axis=1) >= 2)
        freq = Counter(sites[multi])
        m = period.measures
        if (int(fit.sum()) != m["families"] or int(multi.sum()) != m["hits"]
                or int((np.isfinite(full[fit]).sum(axis=1) >= 2).sum()) != m["measured"]
                or max(freq.values(), default=0) != m["largest_site"]
                or len(freq) != m["sites"]):
            raise ValueError("Census count mismatch")
        for i, c in enumerate(chroms):
            key = entry.evidence["members_by_chromosome"][str(c)]
            if m["members"][key] != dict(flagged=int(flags[fit, i].sum()),
                                        measured=int(np.isfinite(full[fit, i]).sum())):
                raise ValueError("Single-member mismatch")
        if remove_site and freq:
            largest = min(freq, key=lambda site: (-freq[site], site))
            keep &= sites != largest
        ids = rows[keep]
        train = st.is_cat[ids]
        cov = {c: st.cov10_by_chrom[c][ids] for c in chroms}
        values = normalize(split[0][keep].T, split[1][keep].T, chroms, cov, train, adjusted).T
        labels = [(a, int(b), bool(c)) for a, b, c in zip(
            countries[keep], st.assay_cat[ids], train, strict=True)]
        groups = {label: j for j, label in enumerate(sorted(set(labels)))}
        strata = np.array([groups[label] for label in labels])
        movable = int(((np.bincount(strata)[strata] > 1) & ~train).sum())
        test = keep & st.is_fit_only[rows]
        result.append((values, train, strata, movable, flags[test], np.isfinite(full[test])))
    return result


def analyze(blocks, chroms, source, destination, case):
    pred = [chroms.index(c) for c in source]
    target = [chroms.index(c) for c in destination]
    prepared = []
    observations = []
    for values, train, strata, movable, flags, measured in blocks:
        observations.append(dict(exchangeable=movable, **summarize_flags(flags, measured, pred, target)))
        prepared.append((member_mean(values[:, pred]), values[:, target].astype(float), train, strata))

    def score(draw):
        trial = []
        for t, (x, y, train, strata) in enumerate(prepared):
            if draw:
                # A single row permutation of the mean also carries its complete-case mask.
                seed = deterministic_seed(f"internal|{case}|{t}|{draw}")
                x = permute_features(x[None, :], strata, seed=seed)[0]
            trial.append((x, y, train))
        cells = compare_slopes(trial, minimum=80, min_variance=1e-10)
        summary = [summarize_cells(cells)]
        summary.extend(summarize_cells([c for c in cells if c["period"] == t]) for t in range(len(trial)))
        return cells, summary

    cells, totals = score(0)
    for cell in cells:
        cell["target"] = destination[cell["target"]]
    controls = [score(draw)[1] for draw in range(1, CONTROLS+1)]
    for t, total in enumerate(totals):
        total["controls"] = {}
        for kind, actual in total["gains"].items():
            null = [r[t]["gains"][kind] for r in controls if r[t]["gains"][kind] is not None]
            total["controls"][kind] = dict(
                eligible=len(null), limits=[min(null), median(null), max(null)] if null else None,
                exceeds=bool(len(null) == CONTROLS and actual is not None and actual > max(0, max(null))))
    return dict(observations=observations, all=totals[0], periods=totals[1:], cells=cells)


def run(args):
    started = time.monotonic()
    history = HistoryGraph.load(args.history, Catalog.open(args.store, STORE_MANIFEST_PIN), sources=args.reports)
    if history.digest() != GRAPH:
        raise ValueError("Wrong cumulative graph")
    subset = set(history.patterns[SUBSET])
    if not subset < set(history.patterns[GLOBAL]) or {history.catalog.members[m].chrom for m in subset} != {5, 6, 7, 12}:
        raise ValueError("Changed nested pattern")
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    rows = discovery_and_replication(data)
    if len(rows) != 10126 or len(data.cohort.fit_only) != 1853:
        raise ValueError("Changed family partition")
    names = set(history.patterns[WEST]) | set(history.patterns[GLOBAL])
    st = build_evolution_state(data, index_patterns(data.store), workers=args.workers,
                               retain_chains=frozenset(m for m in names if m.startswith("lc:")))
    output = dict(pins=dict(**catalog_pins(), graph=GRAPH, design=sha256(DESIGN.read_bytes()).hexdigest()),
                  versions=data.versions, controls=CONTROLS, cases={})
    print("Verified inputs and fitted catalog models", flush=True)
    for pid, scope in ((GLOBAL, "Global"), (WEST, "WestEurasia")):
        entry = history.timelines[f"biographies:{scope}/{pid}"]
        members = sorted(history.patterns[pid], key=lambda name: history.catalog.members[name].chrom)
        meta, split, full, flags, _ = measure_members(st, members, rows)
        chroms = [meta[m]["chrom"] for m in members]
        core = [5, 6, 7, 12] if pid == GLOBAL else [8, 13, 22]
        others = [c for c in chroms if c not in core]
        tasks = ([("inside", [5, 6], [7, 12]), ("outside", core, others)] if pid == GLOBAL
                 else [("west", core, others)])
        for case, start, end in tasks:
            output["cases"][case] = dict(pattern=pid, chromosomes=chroms, predictor=start, targets=end, results={})
        for remove_site in (False, True):
            for adjusted in (True, False):
                label = ("adjusted" if adjusted else "raw") + ("_omit_site" if remove_site else "")
                blocks = prepare(st, data.cohort, rows, entry, split, flags, full[0], chroms, remove_site, adjusted)
                for case, start, end in tasks:
                    output["cases"][case]["results"][label] = analyze(blocks, chroms, start, end, case)
            print(scope, "site exclusion", remove_site, flush=True)
    with args.output.open("x") as stream:
        stream.write(canonical_json(output)+"\n")
    print("Completed in", round(time.monotonic()-started, 1), "seconds", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("store", "release-dir", "panel-dir", "history", "reports", "output"):
        parser.add_argument("--"+option, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    run(parser.parse_args())
