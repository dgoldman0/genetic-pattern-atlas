"""External transfer of frozen branched family definitions. See AKBARI_BRANCHES_DESIGN.md."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
import json
import multiprocessing
import os
from pathlib import Path
import platform
import time

import numpy as np
import scipy

from pattern_atlas.adapters.discovery import (
    file_sha256, load_packed_panel, read_tsv, toolkit_versions, unpack_dosage,
)
from pattern_atlas.builders.inputs import REFIT_COLLECTION, VERSIONS
from pattern_atlas.models.baselines import (
    build_pc_strata, fit_loco_pca_suite, fit_logistic_ridge_prior, predict_logistic_ridge_prior,
    project_pca_ridge, tech_design_matrix,
)
from pattern_atlas.models.branch_transfer import blocks, choose_single, competition, score_masks
from pattern_atlas.models.lineage_families import balanced_site_split, fit_branch_templates
from pattern_atlas.models.linked_cores import holm, shuffle_rows
from pattern_atlas.models.recognition import polarize_minor_draws
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws
from pattern_atlas.research.chronology import horizon_index
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.cohorts import classify_assay
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent
DESIGN = "6cd9baab5f1e880cca525a8072785398ac920e9a6d57d1eb428a158a429c39b1"
SURVEY = "e473e0b0e98e00b484f8cdf54d0f1e5d236eb8f966a437ca47344068f0a9980a"
INTAKE = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
SCREEN = "5857970bc07fc81984be97e34ccf11b2c338c2ae336a3b4c6904ecac849192ec"
STATE = {}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def verify_tables(root, manifest):
    path = root / "checksums.tsv"
    check(file_sha256(path) == manifest, f"Wrong source manifest: {root}")
    for item in read_tsv(path):
        tab = root / "outputs" / item["file"]
        check(file_sha256(tab) == item["sha256"], f"Source mismatch: {tab}")


def partition(eligible, links, blocked):
    """Propagate exclusions before choosing one person or reserving the whole group."""
    parent = {k: k for k in eligible}

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in links:
        first, second = sorted((root(a), root(b)))
        parent[second] = first
    groups = defaultdict(list)
    for k in sorted(parent):
        groups[root(k)].append(k)
    excluded = {root(x) for x in blocked}
    firsts = {g: next((x for x in xs if eligible[x]), None) for g, xs in groups.items()}
    usable = [g for g in groups if g not in excluded and firsts[g] is not None]
    usable.sort(key=lambda g: sha256(("akbari-branch-reserve|" + g).encode()).digest())
    reserve = set(usable[:(len(usable) + 3) // 4])
    assignments = {}
    for g, members in groups.items():
        for k in members:
            if g in excluded:
                role = "excluded"
            elif firsts[g] is None:
                role = "no_representative"
            elif g in reserve:
                role = "reserve"
            elif k == firsts[g]:
                role = "test"
            else:
                role = "group_member"
            assignments[k] = (g, role)
    return assignments


def sample(root, destination):
    source = root / "outputs"
    screen = root / "screen" / "outputs"
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(source / "capture.tsv")}
    check(len(capture) == len({r["master_id"] for r in capture.values()}) == 9426, "Capture identities")
    held = {r["capture"] for r in read_tsv(source / "identity_review.tsv")}
    review = {r[k] for r in read_tsv(screen / "identity_review.tsv") for k in ("a", "b")}
    check(all(k in held or not r["registry_match"] for k, r in capture.items()), "Historical overlap")
    historical, internal = [], []
    for label in ("joint", "common", "native"):
        for row in read_tsv(screen / f"{label}_leads.tsv"):
            pair = (row["a"], row["b"])
            check(row["primary"] == "1", "Unexpected lead class")
            if row["pool"] == "historical":
                # The capture can be on either side of a historical edge.
                who, = [x for x in pair if x in capture]
                historical.append(who)
            else:
                check(row["pool"] == "internal", "Unknown screening pool")
                internal.append(pair)
    forbidden = held | review | set(historical)
    check((len(held), len(review), len(historical), len(set(historical))) == (55, 13, 733, 209),
          "Identity or lead counts changed")
    roles = partition({k: v["unrelated_set"] == "1" for k, v in capture.items()}, internal, forbidden)
    check(all(roles[x][1] == "excluded" for x in forbidden), "Exclusion leak")
    check(all(roles[a][0] == roles[b][0] for a, b in internal), "Split a connected group")
    test = sorted(k for k, (_, role) in roles.items() if role == "test")
    reserve = {g for g, role in roles.values() if role == "reserve"}
    groups = {roles[k][0] for k in test}
    check(len(test) == len(groups) == 4909 and len(reserve) == 1637 and groups.isdisjoint(reserve),
          "Wrong independent split")
    with destination.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["assay", "component", "role"])
        for k in sorted(roles):
            writer.writerow([k, *roles[k]])
    return capture, test, dict(
        counts=dict(Counter(role for _, role in roles.values())), groups=len({g for g, _ in roles.values()}),
        held=len(held), review=len(review), historical=len(set(historical)), direct_blocks=len(forbidden),
        reserve_groups=len(reserve), partition_sha256=file_sha256(destination),
        evaluation_sha256=sha256(canonical(test)).hexdigest(),
    )


def tv_map(path):
    with path.open("rb") as f:
        for i, line in enumerate(f):
            sid, chrom, _, pos, a, b = line.split()
            if 1 <= int(chrom) <= 22 and a + b in (b"AC", b"CA", b"AT", b"TA", b"CG", b"GC", b"GT", b"TG"):
                yield i, (int(chrom), int(pos), sid, a, b)


def shared_positions(native_map, historical_map, source):
    inputs = {r["name"]: r for r in read_tsv(source / "inputs.tsv")}
    desired = catalog_pins()
    for key, pin in (("checksums.tsv", REFIT_COLLECTION), ("markers.snp", desired["markers_snp"]),
                     ("merge_manifest.tsv", desired["merge_manifest"])):
        check(inputs[key]["sha256"] == pin, f"Intake binding: {key}")
    for key, path in (("TGENO.snp", native_map), ("markers.snp", historical_map)):
        check(file_sha256(path) == inputs[key]["sha256"] and path.stat().st_size == int(inputs[key]["bytes"]),
              f"Marker map mismatch: {key}")
    available = {k for _, k in tv_map(native_map)}
    shared = {i: k for i, k in tv_map(historical_map) if k in available}
    counts = Counter((c, b"".join(sorted((a, b))).decode()) for c, _, _, a, b in shared.values())
    for row in read_tsv(source / "markers.tsv"):
        for pair in ("AC", "AT", "CG", "GT"):
            check(counts[int(row["chromosome"]), pair] == int(row[pair]), "Shared allele count")
    check(len(shared) == 139195, "Shared transversions")
    return shared


def specification(r):
    cols = r["core_cols"] + r["ext_a_cols"] + r["ext_b_cols"]
    states = r["core_states"] + r["ext_a_states"] + r["ext_b_states"]
    bp = r["core_bp"] + r["ext_a_bp"] + r["ext_b_bp"]
    return cols, states, bp


def select(ledger_path, shared, pin):
    check(file_sha256(ledger_path) == pin["sha256_gz"] and ledger_path.stat().st_size == pin["bytes_gz"],
          "Family ledger digest or size")
    with gzip.open(ledger_path) as f:
        raw = f.read()
    check(sha256(raw).hexdigest() == pin["sha256_raw"], "Uncompressed family ledger")
    ledger = json.loads(raw)
    unique = {}
    for direction in ("AB", "BA"):
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in ledger[direction + "|real"][tier]:
                key = r["id"]
                if key in unique:
                    check(specification(unique[key]) == specification(r) and
                          unique[key]["core_cols"] == r["core_cols"] and
                          unique[key]["ext_a_cols"] == r["ext_a_cols"], "Ambiguous split identity")
                    unique[key]["both_directions"] = True
                else:
                    unique[key] = dict(r, direction=direction, both_directions=False)
    check(len(unique) == 256, "Survey definition count")
    choices = defaultdict(list)
    for r in sorted(unique.values(), key=lambda v: (v["chrom"], v["span_bp"], v["id"])):
        cols, states, bp = specification(r)
        if not all(j in shared for j in cols):
            continue
        check(all(shared[j][:2] == (r["chrom"], pos) for j, pos in zip(cols, bp, strict=True)),
              "Historical position mismatch")
        body = f"br|{r['chrom']}|" + ",".join(f"{c}={s}" for c, s in zip(cols, states, strict=True))
        check("br_" + sha256(body.encode()).hexdigest()[:20] == r["id"], "Survey allele states")
        choices[r["chrom"]].append(r)
    counts = Counter(r["flag"] for rows in choices.values() for r in rows)
    check(counts == {"": 30, "low_recombination": 6}, "Map selection")
    return dict(choices)


def historical_axes(data, release, chroms):
    cat, fit = representatives(data.cohort, release)
    order = np.r_[cat, fit]
    members = [data.cohort.members[i] for i in order]
    sites = np.array([m.site_id for m in members], dtype=object)
    assays = np.array([m.assay for m in members], dtype=object)
    bins = [horizon_index(m.mean_ce) for m in members]
    first = balanced_site_split(sites, assays, bins, seed_key="mini-y-families-split")
    check(first.sum() == 4293 and set(sites[first]).isdisjoint(sites[~first]), "Historical split")
    reference = data.cohort.panel_rows[data.cohort.reference]
    axes = fit_loco_pca_suite(data.packed, data.tv, reference, chroms, n_components=10)
    return dict(data=data, rows=data.cohort.panel_rows[order], reference=reference,
                assays=assays, axes=axes, first=first)


def background_fits(draws, design, maf):
    fits = []
    for y, freq in zip(draws, maf, strict=True):
        seen = y >= 0
        prior = float(np.clip(freq, 1e-4, .49))
        if seen.sum() < 20 or (y == 1).sum() < 2:
            fits.append((prior, None))
        else:
            fits.append(fit_logistic_ridge_prior(design[seen], y[seen].astype(float), prior))
    return fits


def background(fits, design, states):
    p = np.array([np.full(len(design), a) if b is None else
                  predict_logistic_ridge_prior(design, a, b, error=ERROR_RATE) for a, b in fits])
    return np.clip(np.where(states[:, None], p, 1 - p), ERROR_RATE, 1 - ERROR_RATE)


def orient(draws, states):
    return np.where(draws < 0, -1, draws == states[:, None]).astype(np.int8)


def reconstruct(chrom):
    """Recover historical fits before unpacking any external observations."""
    s = STATE
    data = s["data"]
    pcs, cov = project_pca_ridge(data.packed, s["rows"], s["axes"][chrom])
    x = tech_design_matrix(pcs, s["assays"], cov)
    markers = {m.col: m for m in reference_markers(data.packed, s["reference"], data.tv[chrom],
                                                    data.positions, data.regions) if m.maf < .25}
    results = []
    for r in s["choices"][chrom]:
        cols, state, bp = specification(r)
        mc = len(r["core_cols"])
        ma = len(r["ext_a_cols"])
        states = np.array(state)
        mask = s["first"] if r["direction"] == "AB" else ~s["first"]
        check([markers[i].bp for i in cols] == bp, "Reference marker order")
        maf = np.array([markers[i].maf for i in cols])
        minor = np.array([markers[i].minor_draw for i in cols])
        raw = single_draws(unpack_dosage(data.packed, s["rows"], cols))
        d = polarize_minor_draws(raw, minor).T
        train = orient(d[:, mask], states)
        valid = orient(d[:, ~mask], states)
        fits = background_fits(d[:, mask], x[mask], maf)
        bg = background(fits, x[~mask], states)
        priors = np.clip(np.where(states, maf, 1 - maf), 1e-4, 1 - 1e-4)
        plans = {k: blocks(bp, mc, paired=k == "block") for k in ("block", "single")}
        models = fit_branch_templates(train, priors, mc, ma)
        singles = {k: [choose_single(c, cols, train, valid, bg) for c in cuts]
                   for k, cuts in plans.items()}
        groups, _ = build_pc_strata(pcs[~mask], s["assays"][~mask], cov[~mask])
        old = score_masks(valid, bg, models, plans["single"], singles["single"], mc + ma, groups)
        diff = sum(old[t]["vs_one"]["nats"] for t in ("a", "b")) - r["pooled_gain_m1"]
        check(abs(diff) <= .0001, f"Historical gain mismatch {r['id']}: {diff}")
        results.append(dict(definition=r, models=models, singles=singles, plans=plans, fits=fits,
                            minor=minor.tolist(), replay_error=diff))
    return results


def evaluate(chrom):
    s = STATE
    pts = s["frozen"][chrom]
    pcs, cov = project_pca_ridge(s["packed"], s["eval_rows"], s["axes"][chrom])
    check(np.isfinite(pcs).all() and (cov > 0).all(), "Incomplete ancestry projection")
    x = tech_design_matrix(pcs, s["eval_assay"], cov)
    groups, _ = build_pc_strata(pcs, s["eval_assay"], cov)
    # Overlapping definitions must see the same permuted observations.
    cols = sorted({j for pt in pts for j in specification(pt["definition"])[0]})
    raw = unpack_dosage(s["packed"], s["eval_rows"], cols)
    check(not (raw == 1).any(), "Heterozygous capture call")
    real = single_draws(raw).T
    rng = np.random.default_rng(deterministic_seed(f"akbari-branches|{chrom}"))
    shuffle = shuffle_rows(rng, real, groups)
    results = []
    for pt in pts:
        r = pt["definition"]
        js, states, bp = specification(r)
        ii = [cols.index(j) for j in js]
        mc = len(r["core_cols"])
        ma = len(r["ext_a_cols"])
        bg = background(pt["fits"], x, np.array(states))
        record = dict(id=r["id"], chrom=chrom, bp=bp, cols=js, states=states, minor_draw=pt["minor"],
                      core=mc, a=ma, b=len(js)-mc-ma, coldspot=bool(r["flag"]),
                      direction=r["direction"], both_directions=r["both_directions"],
                      source_gain=r["pooled_gain_m1"], replay_error=pt["replay_error"],
                      strata=len(set(groups)), masks={})
        for key, cuts in pt["plans"].items():
            record["masks"][key] = [[c.target, c.neighbor, single.index]
                                    for c, single in zip(cuts, pt["singles"][key], strict=True)]
        for arm, mat in (("observed", real), ("shuffled", shuffle)):
            d = orient(polarize_minor_draws(mat[ii].T, np.array(pt["minor"])).T, np.array(states))
            record[arm] = {k: score_masks(d, bg, pt["models"], cuts, pt["singles"][k], mc + ma, groups)
                           for k, cuts in pt["plans"].items()}
            record[arm]["competition"] = competition(d, mc, mc + ma, groups)
        results.append(record)
    return results


def decide(rows):
    for arm in ("observed", "shuffled"):
        for test in ("block", "competition"):
            subset = [r[arm][test] for r in rows]
            for entry, p in zip(subset, holm([v["p"] for v in subset]), strict=True):
                entry["holm"] = p
                entry["passed"] = p <= .025
    suspended = [key for key in ("block", "competition") if any(r["shuffled"][key]["passed"] for r in rows)]
    return suspended


def parallel(fn, chroms, workers):
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
        return dict(zip(chroms, pool.map(fn, chroms), strict=True))


def run(args):
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1" and 2 <= args.workers <= 12, "Worker configuration")
    versions = toolkit_versions()
    check(versions == VERSIONS, f"Wrong toolkit: {versions}")
    print("Runtime", versions, platform.python_version(), np.__version__, scipy.__version__, flush=True)
    check(file_sha256(HERE / "AKBARI_BRANCHES_DESIGN.md") == DESIGN, "Changed design")
    survey_path = HERE / "mini_y_families.json"
    check(file_sha256(survey_path) == SURVEY, "Changed survey")
    survey = json.loads(survey_path.read_bytes())
    check(survey["inputs"] == catalog_pins(), "Catalog mismatch")
    verify_tables(args.source, INTAKE)
    verify_tables(args.source / "screen", SCREEN)
    source = args.source / "outputs"
    pins = {r["name"]: r for r in read_tsv(source / "bundle.tsv")}
    shared = shared_positions(args.native_map, args.panel_dir / "markers.snp", source)
    choices = select(args.ledger, shared, survey["ledger"])
    args.out.mkdir(parents=True, exist_ok=False)
    capture, test, cohort = sample(args.source, args.out / "partition.tsv")
    print("Frozen split", cohort, flush=True)
    chroms = sorted(choices)
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    STATE.clear()
    STATE.update(choices=choices, **historical_axes(data, args.release_dir, chroms))
    frozen = parallel(reconstruct, chroms, args.workers)
    print("All historical fits replayed", round(time.monotonic() - started, 1), "s", flush=True)
    axes = STATE["axes"]
    STATE.clear()
    del data
    packed, roster, _ = load_packed_panel(args.capture_panel, pins=pins)
    indices = {r["genetic_id"]: i for i, r in enumerate(roster)}
    check(len(roster) == len(capture) and set(indices) == set(capture), "Capture roster")
    for k, pos in indices.items():
        row = roster[pos]
        check(row["master_id"] == "akbari4:" + capture[k]["master_id"]
              and row["source_genetic_id"] == capture[k]["genetic_id"]
              and row["assay"] == capture[k]["assay"], "Assay alignment")
    STATE.update(frozen=frozen, axes=axes, packed=packed, eval_rows=np.array([indices[k] for k in test]),
                 eval_assay=np.array([classify_assay(capture[k]["assay"]) for k in test]))
    scored = parallel(evaluate, chroms, args.workers)
    serial = {}
    for c in (16, 18):
        encoded = canonical(scored[c])
        check(canonical(evaluate(c)) == encoded, f"Serial mismatch on chromosome {c}")
        serial[str(c)] = sha256(encoded).hexdigest()
    rows = [r for c in chroms for r in scored[c]]
    suspended = decide(rows)
    result = dict(design=DESIGN, survey=SURVEY, ledger=survey["ledger"], catalog=catalog_pins(),
                  intake=INTAKE, screen=SCREEN, bundle=pins, native_map=file_sha256(args.native_map),
                  cohort=cohort, serial=serial, suspended=suspended, rows=rows,
                  versions=dict(**versions, numpy=np.__version__, scipy=scipy.__version__,
                                python=platform.python_version()))
    (args.out / "akbari_branches.json").write_bytes(canonical(result) + b"\n")
    print("Completed", len(rows), "definitions in", round(time.monotonic() - started, 1), "s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("store", "release-dir", "panel-dir", "source", "native-map", "capture-panel", "ledger", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--workers", type=int, default=6)
    run(parser.parse_args())
