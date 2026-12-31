"""Bind masked mini-Y evidence to the public catalog and the pinned Study 73 rules."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import replace
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np

from pattern_atlas.adapters.discovery import read_intervals, related_components, unpack_dosage
from pattern_atlas.builders.inputs import CHROMS, COLLECTION
from pattern_atlas.models.baselines import fit_loco_pca, project_pca_ridge
from pattern_atlas.models.recognition import (
    em_frequency_subset, extract_rare_clusters, fit_rare_cluster, masked_carrier_posterior,
    polarize_minor_draws,
)
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.chronology import horizon_index
from pattern_atlas.research.inputs import catalog_pins, load_catalog

CLASSIFIER = "747bdc2171cca407b91df57bf6bfcd3e30e5683167c7c8f6b14e231fcdc5d80c"
CATALOG = "ad3d0f824cf01c1e9eaf0882bd1c384d1522728e49104a23c8988649dfdb755b"
VERSIONS = dict(adaptive_kinship="0.5.0", genetic_kinship="0.2.6", genetic_network="0.9.0")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def classifier(folder):
    code = folder / "classify_lineage_markers.py"
    catalog = folder / "outputs" / "regional_mini_y_catalog.tsv"
    if digest(code) != CLASSIFIER or digest(catalog) != CATALOG:
        raise ValueError("Study 73 input mismatch")
    spec = importlib.util.spec_from_file_location("regional_classifier", code)
    study = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = study
    spec.loader.exec_module(study)
    # The old helper imported a private name that has since become public.
    study._em_freq_subset = em_frequency_subset
    with catalog.open(encoding="utf-8") as f:
        peaks = tier_one(csv.DictReader(f, delimiter="\t"))
    if len(peaks) != 123:
        raise ValueError("Unexpected original Tier-1 census")
    return study, peaks


def tier_one(rows):
    return {r["hap_id"]: r["peak_region"] for r in rows if r["regional_tier"] == "tier1_mini_y"}


def setup(study, data, markers, clusters):
    people = data.cohort.members
    ce = np.array([p.mean_ce for p in people])
    countries = [p.country(prefer_registry=False) for p in people]
    regions = np.array([study._classify_region_12(p.owning_panel, c)
                        for p, c in zip(people, countries)])
    bio = np.array([study._classify_bio_region(p.networks, p.owning_panel, c)
                    for p, c in zip(people, countries)])
    europe = np.array([study._classify_euro_horizon(r, p.owning_panel, p.mean_ce)
                       for p, r in zip(people, regions)])
    by_chrom = {c: [x for x in clusters if x.chrom == c and x.n_markers >= 3] for c in CHROMS}
    return study.StudyState(
        data.packed, data.cohort.panel_rows, data.cohort.catalog, data.cohort.held_all,
        data.cohort.fit_only, ce, np.array([study._era_index(t) for t in ce]), bio, regions,
        europe, countries, [str(p.site_id) for p in people], [p.master_id for p in people],
        by_chrom, study._load_genetic_map(markers),
    )


def qualify(study, state, workers):
    study._STATE = state
    try:
        rows = study._parallel(study._run_chrom, list(CHROMS), workers)
        return tier_one(row for chunk in rows for row in chunk)
    finally:
        study._STATE = None


def representatives(cohort, release):
    members = cohort.members
    first = {}
    edges = [(p.genetic_id, first.setdefault(p.family, p.genetic_id)) for p in members]
    roots = related_components(read_intervals(release, COLLECTION), edges)
    groups = [roots[p.genetic_id] for p in members]
    blocked = {groups[i] for i in np.r_[cohort.catalog, cohort.reference]}
    sizes = Counter(Counter(groups).values())

    def pick(indices, excluded):
        selected = {}
        for i in sorted(indices, key=lambda i: members[i].master_id):
            if groups[i] not in excluded:
                selected.setdefault(groups[i], i)
        return np.array(list(selected.values()), dtype=int)

    a, b = pick(cohort.catalog, set()), pick(cohort.fit_only, blocked)
    if len(set(groups[i] for i in np.r_[a, b])) != len(a) + len(b):
        raise ValueError("Component reuse")
    return a, b, dict(sorted(sizes.items()))


def state_columns(state, rows, train, keys):
    """Use the actual fitted state index even for a multi-state interval."""
    cl_by_id = {cl.cluster_id: cl for group in state.clusters_by_chrom.values() for cl in group}
    result = defaultdict(list)
    for key in keys:
        cid, h = key.split(":h")
        cl = cl_by_id[cid]
        raw = unpack_dosage(state.packed, state.all_rows, cl.cols)
        draws = polarize_minor_draws(single_draws(raw), cl.minor_draws)
        spec = dict(kind="rare_pair", draws=draws, state_idx=int(h),
                    model=fit_rare_cluster(draws[state.cat_idx], cl.p_ref_minor, max_k=2))
        result["chrom"].append(cl.chrom)
        result["width"].append(cl.n_markers)
        for label, mask in (("full", None), ("split", train)):
            p, frac, n = masked_carrier_posterior(spec, rows, mask)
            keep = True if mask is None else ((np.arange(n) < n//2) == train[:, None])
            minor = ((draws[rows] == 1) & keep).sum(axis=1)
            result[label].append(p)
            result[label+"_minor"].append(minor)
            if mask is None:
                result["enough"].append(frac >= .5)
    return {k: np.asarray(v).T for k, v in result.items()}


def prepare(args):
    start = time.monotonic()

    def progress(message):
        print(f"{time.monotonic()-start:.1f}s {message}", flush=True)

    if not 1 <= args.workers <= 16:
        raise ValueError("Invalid worker count")
    args.out.mkdir()
    study, original = classifier(args.study)
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    cohort = data.cohort
    sizes = tuple(map(len, (cohort.catalog, cohort.reference, cohort.fit_only, cohort.held_all)))
    if data.versions != VERSIONS or sizes != (8273, 2069, 1853, 3915):
        raise ValueError((data.versions, sizes))
    a, b, histogram = representatives(cohort, args.release_dir)
    rows = np.r_[a, b]
    train = np.arange(len(rows)) < len(a)
    progress(f"Verified inputs, {len(a)} discovery and {len(b)} test components")
    clusters = extract_rare_clusters(data.store)
    state = setup(study, data, args.panel_dir/"markers.snp", clusters)
    ref = cohort.held_all[cohort.mask(cohort.reference)[cohort.held_all]]
    if len(ref) != 2062 or np.intersect1d(ref, cohort.fit).size:
        raise ValueError("Reference overlap")
    # No evaluation assay is even loaded by the qualification pass.
    isolated = replace(state, all_rows=state.all_rows[:sizes[0]+sizes[1]],
                       held_all_idx=ref, fit_only_idx=ref)
    clean = qualify(study, isolated, args.workers)
    progress("Reference-only qualification complete")
    if qualify(study, state, args.workers) != original:
        raise ValueError("Original Tier-1 identities or peak regions changed")
    progress("Reproduced all original Tier-1 states")
    keys = sorted(set(clean) | set(original))
    values = state_columns(state, rows, train, keys)
    # Mask the whole physical span of every rare cluster before ancestry fitting.
    ranges = defaultdict(list)
    for cl in clusters:
        ranges[cl.chrom].append((cl.bps.min(), cl.bps.max()))
    tv = {}
    for c, (cm, cols) in data.tv.items():
        bp = np.array([data.positions[int(j)] for j in cols])
        keep = np.ones(len(bp), bool)
        for lo, hi in ranges[c]:
            keep &= (bp < lo) | (bp > hi)
        tv[c] = cm[keep], cols[keep]
    axes = fit_loco_pca(data.packed, tv, cohort.panel_rows[cohort.reference], n_components=20)
    pc, coverage = project_pca_ridge(data.packed, state.all_rows[rows], axes)
    pc = (pc - pc[train].mean(axis=0))/pc[train].std(axis=0)
    if not np.isfinite(pc).all():
        raise ValueError("Invalid background projection")
    members = [cohort.members[i] for i in rows]
    design = Path(__file__).with_name("MINI_Y_DESIGN.md")
    info = dict(pins=dict(**catalog_pins(), classifier=CLASSIFIER, original_tsv=CATALOG,
                          design=digest(design), preparation=digest(Path(__file__))),
                versions=dict(**data.versions, numpy=np.__version__, python=platform.python_version()),
                component_sizes=histogram, pc_markers=len(axes.cols), discovery=len(a), fit=len(b),
                regions=study.REGIONS_12, reference_reps=len(ref), original=original, clean=clean)
    np.savez(args.out/"observations.npz", **values, keys=keys, train=train,
             site=[m.site_id for m in members], country=np.array(state.countries)[rows],
             region=state.reg12_id[rows], period=[horizon_index(m.mean_ce) for m in members],
             assay=[m.assay for m in members], background=np.column_stack([pc, coverage/.1]))
    info["observations"] = digest(args.out/"observations.npz")
    (args.out/"inputs.json").write_text(json.dumps(info, sort_keys=True, indent=2)+"\n")
    progress("Prepared masked and full observations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("store", "release-dir", "panel-dir", "study", "out"):
        parser.add_argument("--"+option, required=True, type=Path)
    parser.add_argument("--workers", required=True, type=int)
    prepare(parser.parse_args())
