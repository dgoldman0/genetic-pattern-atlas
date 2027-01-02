"""Five local histories with separate directional discovery and intervening-period validation."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import multiprocessing
import os
from pathlib import Path
import platform
import time

import numpy as np
import scipy

from pattern_atlas.adapters.discovery import file_sha256, unpack_dosage
from pattern_atlas.models import diploid_patterns
from pattern_atlas.models.branch_history import (
    center, correlate, mixture_margin, permutation_plan, plan, reorder,
)
from pattern_atlas.models.history_calibration import calibrate
from pattern_atlas.models.linked_cores import holm, shuffle_rows
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.cohorts import classify_assay
from pattern_atlas.research.akbari import (
    ANCHORS, PINS, assign_strata, canonical, check, load_branch_panels, model_for, role, strata, verify,
)

HERE = Path(__file__).resolve().parent
DATA = {}


def panel_observations(packed, indices, keys, spec, *, capture=False):
    x = unpack_dosage(packed, indices, keys)
    if capture:
        check(not (x == 1).any(), "Unexpected capture heterozygote")
    raw = single_draws(x).T
    return np.where(raw < 0, -1, raw == np.array([spec[k]["minor"] for k in keys])[:, None]).astype(np.int8)


def prepare(chrom):
    d = DATA
    data = d["catalog"]
    reference = d["reference"]
    axis = d["axes"][chrom]
    records = d["cases"][chrom]
    union = sorted({j for r in records for j in r["cols"]})
    markers = {m.col: m for m in reference_markers(data.packed, reference, data.tv[chrom],
                                                   data.positions, data.regions) if m.col in d["shared"]}
    left, right = min(markers[i].bp for i in union), max(markers[i].bp for i in union)
    extra = []
    for end, direction in ((left, -1), (right, 1)):
        options = [(direction*(m.bp-end), m.col) for m in markers.values()
                   if 0 < direction*(m.bp-end) <= 100000]
        if options:
            extra.append(min(options)[1])
    keys = sorted(union + extra)
    info = {}
    for k in keys:
        m = markers[k]
        sid, c, bp, a, b = d["shared"][k]
        check((int(c), int(bp)) == (chrom, m.bp), "Marker mismatch")
        info[k] = dict(col=k, bp=m.bp, minor=m.minor_draw, maf=m.maf, cm=m.cm, marker=sid.decode(),
                       minor_allele=(a if m.minor_draw else b).decode(), flank=k in extra)
    ga, ma = strata(data.packed, d["old_rows"], axis, d["old_assay"])
    gb, mb = strata(d["capture"], d["test_rows"], axis, d["test_assay"])
    g = np.r_[ga, gb+ga.max()+1]
    obs = np.hstack([panel_observations(data.packed, d["old_rows"], keys, info),
                     panel_observations(d["capture"], d["test_rows"], keys, info, capture=True)])
    unavailable = np.r_[ma, mb]
    exclusions = dict(atlas=int(ma.sum()), akbari=int(mb.sum()),
                      observed_cells=int((obs[:, unavailable] >= 0).sum()))
    obs[:, unavailable] = -1
    path = d["phase_dir"]/f"{chrom}.npz"
    verify(path, d["phase_pins"][path.name])
    with np.load(path) as phase:
        lookup = {int(c): i for i, c in enumerate(phase["cols"])}
        phased = np.hstack([phase["first"], phase["opposite"]])
        check(phased.shape[1] == 2798, "Unexpected Phase 3 donor count")
        modern = {k: (phased[lookup[k]] == info[k]["minor"]).astype(np.int8)
                  for k in keys if k in lookup}
    return dict(markers=info, groups=g, obs=dict(zip(keys, obs, strict=True)), modern=modern,
                unprojectable=exclusions)


def bind(args):
    panels, meta = load_branch_panels(args, HERE)
    DATA.clear()
    DATA.update(panels)
    return meta


def oriented(r, obs):
    x = np.array([obs[c] for c in r["cols"]])
    return np.where(x < 0, -1, x == np.array(r["states"])[:, None]).astype(np.int8)


def marker_test(r, model, draws, markers, target, y, groups, selected):
    removed = min(range(r["core"], len(r["cols"])),
                  key=lambda i: (abs(markers[target]["bp"]-r["bp"][i]), r["bp"][i]))
    keep = [i for i in range(len(r["cols"])) if i != removed]
    ok = selected & (y >= 0) & (draws[keep] >= 0).any(axis=0)
    n = int(ok.sum())
    positives = int(y[ok].sum())
    result = dict(col=target, hidden=r["cols"][removed], n=n, positives=positives, z=None)
    posterior = model.carriers(draws[:, ok], keep)
    x = posterior[:, 1] - posterior[:, 2]
    if n >= 100 and positives >= 20:
        result["z"] = correlate(x, y[ok], groups[ok])
    return result, (x, y[ok], groups[ok])


def nominate(r, model, draws, markers, obs, groups, roles):
    rankings = []
    for role_id in (0, 1):
        rows = [marker_test(r, model, draws, markers, k, obs[k], groups, roles == role_id)[0]
                for k in sorted(set(obs)-set(r["cols"]))]
        rankings.append(sorted(rows, key=lambda t: -abs(t["z"] or 0.)))
    winner = None
    if all(rankings):
        a, b = [rows[0] for rows in rankings]
        if (a["col"] == b["col"] and min(abs(a["z"] or 0.), abs(b["z"] or 0.)) >= 3
                and a["z"]*b["z"] > 0):
            winner = dict(col=a["col"], sign=1 if a["z"] > 0 else -1)
    return dict(rankings=rankings, winner=winner)


def validate_extra(record, r, panel, markers):
    winner = record["extensions"]["winner"]
    k = winner["col"]
    obs, labels = panel
    _, model = model_for(r, markers)
    test, (x, y, g) = marker_test(r, model, oriented(r, obs), markers, k, obs[k], labels,
                                  np.ones(len(labels), dtype=bool))
    test["p"] = 1.
    if test["z"] is not None:
        x, y = center(x, g), center(y, g)
        observed = winner["sign"]*(x @ y)
        rng = np.random.default_rng(deterministic_seed(r["id"]+"|replicate"))
        buckets = permutation_plan(g)
        hits = sum(winner["sign"]*(x @ y[reorder(rng, buckets, len(x))]) >= observed-1e-12
                   for _ in range(999))
        test["p"] = float((1+hits)/1000)
    return test


def context(r, model, names, modern):
    note = DATA["notes"][r["id"]]
    ok = [i for i, k in enumerate(r["cols"]) if k in modern]
    aligned = len(ok) == len(r["cols"])
    check(note["phase"]["full_aligned"] == aligned, "Phase alignment")
    counts = {}
    if aligned:
        x = oriented(r, modern)
        counts = {name: int(np.all(x == s[:, None], axis=0).sum())
                  for name, s in zip(names, model.states, strict=True)}
        check(counts["AB"] == note["phase"]["all_2798"]["both_ab"], "Phased joint count")
    ancient = {j: dict(dates=note[f"diploid_dates_{j}"],
                       count=note["diploid_real"][f"branch_{j}"]["certain_rep97"],
                       exclusive=note["diploid_real"][f"branch_{j}_excl_{other}"]["certain_rep97"])
               for j, other in (("a", "b"), ("b", "a"))}
    return dict(modern_aligned=ok, exact_modern=counts, ancient=ancient, span_cm=note["span_cm"])


def timelines(ages, scores, ok, roles, names):
    rows = []
    for width in (2000, 1000, 500, 250):
        edges = [-np.inf, *range(-8000, 2001, width)]
        for start, stop in zip(edges, edges[1:]):
            if not np.isfinite(start) and width != 2000:
                continue
            ix = (ages >= start) & (ages < stop)
            eligible = ix & ok
            rows.append(dict(width=width if np.isfinite(start) else None,
                             start=int(start) if np.isfinite(start) else None, stop=stop,
                             n=int(ix.sum()), scored=int(eligible.sum()),
                             by_role=[int((eligible & (roles == i)).sum()) for i in range(3)],
                             mean={k: float(v) for k, v in zip(names, scores[eligible].mean(axis=0))}
                             if eligible.any() else {}))
    return rows


def reconstruct(r, local, shuffled):
    names, model = model_for(r, local["markers"])
    ages, roles, groups = DATA["ages"], DATA["roles"], local["groups"]
    draws = oriented(r, local["obs"])
    eligible = model.eligible(draws)
    ok = eligible.any(axis=0)
    scan = plan(ages, roles, groups, ok, names)
    key = r["id"]
    span = float(DATA["notes"][key]["span_cm"])
    calibration = calibrate(key, scan, model, ages, groups, r["bp"], span, draws < 0, eligible)
    physical = context(r, model, names, local["modern"])
    scores, detail = model.scores(draws, eligible, details=True)
    value, top, ledger = scan.evaluate(scores, ledger=True)
    # Whole profiles move only between people with the same role and score availability.
    buckets = permutation_plan((3*groups+roles)*2 + ok)
    rng = np.random.default_rng(deterministic_seed(key+"|permute"))
    perm = [scan.evaluate(scores[reorder(rng, buckets, len(ok))])[0] for _ in range(499)]
    p = (1+sum(v >= value for v in perm))/500
    control = oriented(r, shuffled)
    cuts = model.eligible(control)
    null = plan(ages, roles, groups, cuts.any(axis=0), names)
    shuffle_max = null.evaluate(model.scores(control, cuts)[0])[0]
    selection = None
    if top:
        j, e = top
        record = ledger[j]
        sensitivity = []
        for dates in DATA["perturb"]:
            jitter = plan(dates, roles, groups, ok, names)
            z, _ = jitter.statistics(scores)
            ix = np.flatnonzero(jitter.valid == j)
            sensitivity.append((z[ix[0], :, e]*np.array([1, -1, 1])).tolist() if len(ix) else [])
        selection = dict(index=j, edge=scan.edge_names[e], year=record["year"], width=record["width"],
                         dates=sensitivity, date_stable=sum(bool(v) and min(v)>0 for v in sensitivity),
                         vs_mixture=mixture_margin(scan, top, detail, eligible),
                         vs_early=record["validation_change"][1]/2,
                         vs_late=-record["validation_change"][0]/2)
    extensions = nominate(r, model, draws, local["markers"], local["obs"], groups, roles)
    return dict(id=key, coldspot=r["coldspot"], columns=r["cols"], polarity=r["states"],
                core=r["core"], a=r["a"], b=r["b"], forms=dict(zip(names, model.states.tolist())),
                masks=[[c.target, c.neighbor] for c in model.cuts],
                physical=physical, scored=int(ok.sum()), calls=int(eligible.sum()),
                missing=int((draws[r["core"]:] < 0).sum()),
                invisible=int((draws[r["core"]:] >= 0).sum()-eligible.sum()),
                trajectory=timelines(ages, scores, ok, roles, names), calibration=calibration,
                windows=ledger, statistic=value, selection=selection, shuffle=shuffle_max,
                permutation_max=max(perm), permutation_hits=sum(v >= value for v in perm), p=p,
                extensions=extensions)


def chromosome(chrom):
    local = prepare(chrom)
    obs = local["obs"]
    rng = np.random.default_rng(deterministic_seed(f"branch-history|shuffle|{chrom}"))
    shuffled = shuffle_rows(rng, np.asarray(list(obs.values())), local["groups"]*3+DATA["roles"])
    control = dict(zip(obs, shuffled, strict=True))
    results = []
    for r in DATA["cases"][chrom]:
        results.append(reconstruct(r, local, control))
        print("Finished", chrom, r["id"], flush=True)
    return dict(chrom=chrom, markers=list(local["markers"].values()), unprojectable=local["unprojectable"],
                strata=len(set(local["groups"])), records=results)


def decide(records):
    for rec, p in zip(records, holm([r["p"] for r in records]), strict=True):
        c = rec["calibration"]
        s = rec["selection"]
        failures = []
        if not s:
            failures.append("no_crossing")
        elif s["date_stable"] < 10:
            failures.append("dates")
        if s and s["vs_mixture"] <= 0:
            failures.append("mixture")
        if rec["statistic"] <= c["cutoff"]:
            failures.append("cutoff")
        if rec["shuffle"] > c["cutoff"]:
            failures.append("marker_shuffle")
        failures.extend(k for k, v in c["negative"].items() if v["above"] > .05*v["n"])
        if s and not c["recovery"][str(s["width"])]["powered"]:
            failures.append("resolution")
        if p > .05:
            failures.append("holm")
        rec.update(holm=p, failed=failures, passed=not failures)


def reserve_test(results):
    """Only after all discovery results and nominations are on disk."""
    tests = {}
    for region in results:
        winners = [v for v in region["records"] if v["extensions"]["winner"]]
        if not winners:
            continue
        chrom = region["chrom"]
        markers = {r["col"]: r for r in region["markers"]}
        cases = {r["id"]: r for r in DATA["cases"][chrom]}
        cols = sorted({i for v in winners for i in v["columns"] + [v["extensions"]["winner"]["col"]]})
        indices = np.array([DATA["lookup"][k] for k in DATA["reserve_keys"]])
        assays = np.array([classify_assay(DATA["roster"][k]["assay"]) for k in DATA["reserve_keys"]])
        g, absent = strata(DATA["capture"], indices, DATA["axes"][chrom], assays)
        mat = panel_observations(DATA["capture"], indices, cols, markers, capture=True)
        mat[:, absent] = -1
        sub = dict(zip(cols, mat, strict=True))
        for rec in winners:
            tests[rec["id"]] = validate_extra(rec, cases[rec["id"]], (sub, g), markers)
            tests[rec["id"]]["unprojectable"] = int(absent.sum())
    for row, adjusted in zip(tests.values(), holm([v["p"] for v in tests.values()]), strict=True):
        row.update(holm=adjusted, passed=adjusted <= .05)
    return tests


def physical_observations(cols, targets, direct, dates, modern, markers):
    """Count forced ancient copies separately from phase-compatible genotypes."""
    align = all(k in modern for k in cols)
    living = None
    if align:
        living = int(np.all(np.array([modern[k] for k in cols]) == np.asarray(targets)[:, None], axis=0).sum())
    if not all(k in direct for k in cols):
        return dict(living=living, missing=97, possible=0, forced=0, dates=[])
    first = np.array([markers[k]["minor"] == t for k, t in zip(cols, targets, strict=True)])
    dose = np.array([direct[k] for k in cols])
    bounds = diploid_patterns.bounds(diploid_patterns.orient(dose, first[:, None]))
    certain = bounds == diploid_patterns.CERTAIN
    times = dates[certain & np.isfinite(dates)]
    return dict(living=living, missing=int((bounds < 0).sum()), possible=int((bounds == 1).sum()),
                forced=int(certain.sum()), dates=[float(times.min()), float(times.max())] if len(times) else [])


def context_region(args, region, manifest, inventory):
    chrom = region["chrom"]
    local = prepare(chrom)
    check(list(local["markers"].values()) == region["markers"], "Different union of markers")
    path = args.diploid_dir/f"{chrom}.npz"
    verify(path, inventory["files"][path.name])
    people = manifest["people"]
    representatives_mask = np.array([bool(p["representative"]) for p in people])
    dates = np.array([float(p["date"]) if p["date"] is not None else np.nan for p in people])
    check(len(people) == 101 and representatives_mask.sum() == 97, "Diploid representatives")
    with np.load(path) as dp:
        matrix = np.column_stack((dp["direct"], dp["read"]))[:, representatives_mask]
        direct = {int(j): matrix[i] for i, j in enumerate(dp["cols"]) if j in local["markers"]}

    def observe(cols, targets):
        return physical_observations(cols, targets, direct, dates[representatives_mask],
                                     local["modern"], local["markers"])

    result = {}
    for r, frozen in zip(DATA["cases"][chrom], region["records"], strict=True):
        check(r["id"] == frozen["id"], "Definition mismatch")
        names, model = model_for(r, local["markers"])
        obs = oriented(r, local["obs"])
        mask = model.eligible(obs)
        args_plan = (DATA["roles"], local["groups"], mask.any(axis=0), names)
        scan = plan(DATA["ages"], *args_plan)
        scores, per_call = model.scores(obs, mask, details=True)
        _, _, replay = scan.evaluate(scores, ledger=True)
        check(canonical(replay) == canonical(frozen["windows"]), "Window replay changed")
        agreements = []
        for j, w in enumerate(replay):
            if not w.get("agreement"):
                continue
            e = scan.edge_names.index(w["forward"])
            margins = w["validation_change"]
            agreements.append(dict(index=j, vs_mixture=mixture_margin(scan, (j, e), per_call, mask),
                                   vs_early=margins[1]/2, vs_late=-margins[0]/2, dates=[]))
        if agreements:
            for draw in DATA["perturb"]:
                jitter = plan(draw, *args_plan)
                z, _ = jitter.statistics(scores)
                for a in agreements:
                    j = a["index"]
                    ix = np.flatnonzero(jitter.valid == j)
                    e = scan.edge_names.index(replay[j]["forward"])
                    a["dates"].append((z[ix[0], :, e]*np.array([1, -1, 1])).tolist() if ix.size else [])
        copies = {}
        extended = {}
        win = frozen["extensions"]["winner"]
        for name, states in zip(names, model.states, strict=True):
            targets = (states == np.array(r["states"])).astype(int).tolist()
            copies[name] = observe(r["cols"], targets)
            if name in ("A", "B"):
                ref = frozen["physical"]["ancient"][name.lower()]
                check(copies[name]["forced"] == ref["exclusive"], "Ancient orientation mismatch")
                # Reproduce the nonexclusive core-plus-extension chronology too.
                pos = np.flatnonzero(states)
                loose = observe([r["cols"][i] for i in pos], [targets[i] for i in pos])
                check(loose["forced"] == ref["count"] and loose["dates"] == ref["dates"], "Date mismatch")
                if win:
                    extended[name] = observe(r["cols"]+[win["col"]], targets+[1])
            if frozen["physical"]["exact_modern"]:
                check(copies[name]["living"] == frozen["physical"]["exact_modern"][name], "Modern orientation")
        result[r["id"]] = dict(copies=copies, extended=extended, agreements=agreements)
    return result


def recount(args, meta):
    """Descriptive physical context and held-out margins, without reopening the reserve."""
    manifest_id = "ce98b23347eddff61595aebd1727c27612c1b2ea314ebb7d739cb04657f52dd2"
    verify(args.diploid_manifest, manifest_id)
    manifest = json.loads(args.diploid_manifest.read_bytes())
    verify(args.diploid_dir/"inventory.json", manifest["inventory"])
    inventory = json.loads((args.diploid_dir/"inventory.json").read_bytes())
    digest = file_sha256(args.recount)
    check(digest == "cc74be3d610dedb043cdf6558b29955379b3bd65c681426f6d2a5b3fe7a0efb9", "Discovery digest")
    frozen = json.loads(args.recount.read_bytes())
    check(frozen["cohort"] == meta, "Changed time partition")
    contexts = {}
    for region in frozen["regions"]:
        contexts.update(context_region(args, region, manifest, inventory))
    args.out.mkdir(parents=True, exist_ok=False)
    out = dict(diploid=manifest_id, discovery=digest, records=contexts)
    (args.out/"context.json").write_bytes(canonical(out)+b"\n")
    print("Replayed the window comparisons and checked physical observations for", len(contexts), "definitions")


def run(args):
    start = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1" and 2 <= args.workers <= 5, "Parallel settings")
    meta = bind(args)
    print("Bound inputs", meta, round(time.monotonic()-start, 1), flush=True)
    if args.recount:
        return recount(args, meta)
    args.out.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
        results = list(pool.map(chromosome, ANCHORS))
    serial = {}
    for chrom in (7, 16):
        raw = canonical(next(r for r in results if r["chrom"] == chrom))
        check(canonical(chromosome(chrom)) == raw, f"Serial mismatch {chrom}")
        serial[str(chrom)] = sha256(raw).hexdigest()
    records = [r for region in results for r in region["records"]]
    decide(records)
    output = dict(pins=PINS, cohort=meta, serial=serial, regions=results,
                  versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                                **DATA["catalog"].versions))
    freeze = args.out/"discovery.json"
    freeze.write_bytes(canonical(output)+b"\n")
    tests = reserve_test(results)
    evidence = dict(discovery=file_sha256(freeze), reserve=tests)
    (args.out/"replication.json").write_bytes(canonical(evidence)+b"\n")
    print("Complete", len(records), "definitions", len(tests), "nominations",
          round(time.monotonic()-start, 1), "seconds", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("panel-dir", "release-dir", "store", "capture-panel", "source", "partition", "native-map",
                "annotation", "phase-dir", "survey", "out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--recount", type=Path, help="Frozen discovery JSON for an independent context check")
    parser.add_argument("--diploid-dir", type=Path)
    parser.add_argument("--diploid-manifest", type=Path)
    run(parser.parse_args())
