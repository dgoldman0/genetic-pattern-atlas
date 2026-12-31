"""Verify the public inputs and separate components before candidate discovery."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import multiprocessing
from pathlib import Path
import platform
import time

import numpy as np

from pattern_atlas.adapters import phase3
from pattern_atlas.adapters.discovery import read_intervals, related_components, unpack_dosage
from pattern_atlas.builders.inputs import CHROMS, COLLECTION, GRID
from pattern_atlas.models.baselines import build_pc_strata, fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns, mapped_windows

STATE = {}
CLOCK = time.monotonic()


def representatives(cohort, release):
    first = {}
    edges = [(m.genetic_id, first.setdefault(m.family, m.genetic_id)) for m in cohort.members]
    roots = related_components(read_intervals(release, COLLECTION), edges)
    groups = [roots[m.genetic_id] for m in cohort.members]
    forbidden = {groups[i] for i in np.r_[cohort.catalog, cohort.reference]}

    def unique(indices, blocked):
        chosen = {}
        for i in sorted(indices, key=lambda j: cohort.members[j].master_id):
            if groups[i] not in blocked:
                chosen.setdefault(groups[i], i)
        return np.array(list(chosen.values()))

    cat, fit = unique(cohort.catalog, set()), unique(cohort.fit_only, forbidden)
    if (len(cat), len(fit), len(set(groups[i] for i in np.r_[cat, fit]))) != (7999, 587, 8586):
        raise ValueError("Component count or separation changed")
    return cat, fit


def export(chrom):
    data, rows, people = STATE["data"], STATE["rows"], STATE["people"]
    n = STATE["n"]
    ass = np.array([m.assay for m in people])
    pc, cov = project_pca_ridge(data.packed, rows, STATE["axes"][chrom])
    if not np.isfinite(pc).all() or not np.isfinite(cov).all():
        raise ValueError("Invalid ancestry background")
    def strata(s):
        return build_pc_strata(pc[s], ass[s], cov[s])[0]
    labels = np.r_[strata(slice(None, n)), strata(slice(n, None))]
    ref = data.cohort.panel_rows[data.cohort.reference]
    mm = sorted(reference_markers(data.packed, ref, data.tv[chrom], data.positions, data.regions),
                key=lambda v: (v.bp, v.col))
    cols = np.array([v.col for v in mm])
    cm = np.array([v.cm for v in mm])
    bp = np.array([v.bp for v in mm])
    maf = np.array([v.maf for v in mm])
    minor = np.array([v.minor_draw for v in mm], dtype=np.int8)
    if np.any(np.diff(cm) < 0) or len(set(cols)) != len(cols):
        raise ValueError("Map order changed")
    index = {int(c): i for i, c in enumerate(cols)}
    clusters = []
    for cl in STATE["patterns"].clusters[chrom]:
        ix = [index[c] for c in cl.cols]
        if not np.array_equal(minor[ix], cl.minor_draws) or not np.array_equal(bp[ix], cl.bps):
            raise ValueError("Allele or position changed")
        clusters.append(dict(name=cl.cluster_id, cols=cl.cols.tolist(),
                             edges=[list(pair) for pair in cl.pair_local_indices]))
    windows, seq, refp, window_cols = [], [], [], []
    for w in STATE["windows"][chrom]:
        windows.append(dict(names=w["vids"], start=w["start_cm"], end=w["end_cm"],
                            side=w["side"], width=len(w["cols"])))
        window_cols.extend(w["cols"])
        seq.append(w["seq"].ravel())
        refp.extend(w["p_ref"])
    # Read the union once. Template grids can include additional common positions.
    union = np.union1d(cols, window_cols)
    raw = np.empty((len(union), len(rows)), np.int8)
    for a in range(0, len(union), 512):
        s = slice(a, a+512)
        raw[s] = single_draws(unpack_dosage(data.packed, rows, union[s])).T
    root = STATE["out"] / str(chrom)
    np.save(root.with_suffix(".npy"), raw)
    np.savez(root.with_suffix(".npz"), cols=cols, cm=cm, bp=bp, maf=maf, minor=minor, labels=labels,
             side=[v.side for v in mm], sites=[m.site_id for m in people[n:]],
             dates=[m.mean_ce for m in people], n=n, calls=np.searchsorted(union, cols),
             block_calls=np.searchsorted(union, window_cols), block_freq=refp, seq=np.concatenate(seq))
    root.with_suffix(".json").write_text(json.dumps(dict(clusters=clusters, windows=windows), sort_keys=True))
    print(f"{time.monotonic()-CLOCK:.1f}s prepared chromosome {chrom}", flush=True)
    return {p.name: phase3.digest(p) for p in sorted(root.parent.glob(f"{chrom}.*"))}


def prepare(args):
    if not 1 <= args.workers <= 16:
        raise ValueError("Worker count")
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    if data.versions != {"adaptive_kinship": "0.5.0", "genetic_kinship": "0.2.6", "genetic_network": "0.9.0"}:
        raise ValueError(data.versions)
    if phase3.digest(args.store.parent/"population.json") != "4594162ae1fc92606efa06be3acfa0b2be5b3b3cd710325a498011feef60818c":
        raise ValueError("Population report changed")
    population = json.loads((args.store.parent/"population.json").read_text())
    cat, fit = representatives(data.cohort, args.release_dir)
    roster, _ = phase3.donors(args.public, Path("studies/calibration/inputs.tsv"), genomes=False)
    if any(s.split(".")[0] in roster or s in roster for m in data.cohort.members
           for s in (m.genetic_id, m.master_id)):
        raise ValueError("Shared modern identifier")
    ordered = np.r_[cat, fit]
    people = [data.cohort.members[i] for i in ordered]
    idx = index_patterns(data.store)
    print(f"{time.monotonic()-CLOCK:.1f}s verified catalog and component roles", flush=True)
    axes = fit_loco_pca_suite(data.packed, data.tv, data.cohort.panel_rows[data.cohort.reference],
                              CHROMS, n_components=10)
    args.out.mkdir()
    STATE.update(data=data, people=people, n=len(cat), axes=axes, rows=data.cohort.panel_rows[ordered],
                 patterns=idx, windows=mapped_windows(idx, data.positions, data.regions), out=args.out)
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        files = {k: v for group in pool.map(export, CHROMS) for k, v in group.items()}
    info = dict(inputs=catalog_pins(), versions=data.versions, grid=GRID, members=len(data.cohort.members),
                individuals_sha256=sha256("\n".join(m.master_id for m in people).encode()).hexdigest(),
                n_train=len(cat), n_test=len(fit), modern_overlap=0, files=files,
                original=population["totals"]["observed"]["rare_pair"],
                python=platform.python_version(), numpy=np.__version__)
    (args.out/"inputs.json").write_text(json.dumps(info, sort_keys=True, indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("store", "panel-dir", "release-dir", "public", "out"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--workers", type=int, required=True)
    prepare(p.parse_args())
