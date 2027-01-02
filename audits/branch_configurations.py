"""Reconstruct the measured forms of five overlapping lineage families."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import multiprocessing
import os
from pathlib import Path
import time

import numpy as np

from pattern_atlas.research import akbari as history
from pattern_atlas.research.akbari import check, verify, canonical
from pattern_atlas.research.pins import AKBARI_MAP_PIN as MAP, BRANCH_HISTORY_PIN as HISTORY
from pattern_atlas.adapters.discovery import read_tsv, unpack_dosage, file_sha256
from pattern_atlas.models import branch_configurations as bc
from pattern_atlas.models.linked_cores import holm, shuffle_rows
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws

HERE = Path(__file__).resolve().parent
DESIGN = "279e71c1c5849e1cf2486f7f2b4079bf69c78daa21ebf9ad1f0e7564924c9bc6"
PHASE = "c69c302e5c4c25e34b0ccfd8a1ddd34a9dba387b9bf63a5a325e7d62aebe6801"
DIPLOID = "ce98b23347eddff61595aebd1727c27612c1b2ea314ebb7d739cb04657f52dd2"
REPEATS = 20
REGIONS = {}


def rng(*keys):
    return np.random.default_rng(deterministic_seed("|".join(map(str, ("configuration", *keys)))))


def native_rows(path, rows, cols, count):
    width = 308254
    check(path.stat().st_size == 48+count*width, "Unexpected TGENO dimensions")
    matrix = np.memmap(path, mode="r", dtype=np.uint8, offset=48, shape=(count, width))
    ix = np.asarray(cols)
    y = (matrix[np.ix_(rows, ix >> 2)] >> (6-2*(ix & 3)).astype(np.uint8)) & 3
    check(not (y == 1).any(), "Heterozygote in capture file")
    return single_draws(y).T


def get_map(native, shared, spans):
    by_key = {v: k for k, v in shared.items()}
    result = {c: {} for c in spans}
    with native.open("rb") as f:
        for i, line in enumerate(f):
            name, cs, _, bp, a, b = line.split()
            c, p = int(cs), int(bp)
            if c not in spans or a+b not in (b"AC", b"AT", b"CA", b"CG", b"GC", b"GT", b"TA", b"TG"):
                continue
            l, r = spans[c]
            if l-100000 <= p <= r+100000:
                check(p not in result[c], "Ambiguous coordinate")
                old = by_key.get((name, cs, bp, a, b))
                result[c][p] = dict(bp=p, marker=name.decode(), alleles=(a+b).decode(), native=i, col=old,
                                    side="left" if p < l else "right" if p > r else "inside")
    markers = [m for region in result.values() for m in region.values()]
    check(len(markers) == 325 and sum(m["col"] is not None for m in markers) == 222, "Map inventory")
    return result


def bind(args):
    verify(HERE/"BRANCH_CONFIGURATIONS_DESIGN.md", DESIGN)
    verify(HERE/"branch_histories.json", HISTORY)
    verify(args.added_phase/"manifest.json", PHASE)
    verify(args.diploid_manifest, DIPLOID)
    history_doc = json.loads((HERE/"branch_histories.json").read_bytes())
    data, cohort = history.load_branch_panels(args, HERE)
    check(cohort == history_doc["cohort"], "Family partition changed")
    dip = json.loads(args.diploid_manifest.read_bytes())
    verify(args.diploid_dir/"inventory.json", dip["inventory"])
    inv = json.loads((args.diploid_dir/"inventory.json").read_bytes())
    phase = json.loads((args.added_phase/"manifest.json").read_bytes())
    check(phase["map"] == MAP and phase["history"] == HISTORY, "Native phase mismatch")
    inputs = {r["name"]: r for r in read_tsv(args.source/"outputs"/"inputs.tsv")}
    pins = {}
    for name, path in (("TGENO.geno", args.native_geno), ("TGENO.ind", args.native_ind),
                       ("TGENO.snp", args.native_map)):
        pin = pins[name] = inputs[name]
        verify(path, pin["sha256"])
        check(path.stat().st_size == int(pin["bytes"]), "Native input size")
    ids = [l.split()[0] for l in args.native_ind.read_text().splitlines()]
    lookup = {v: k for k, v in data["lookup"].items()}
    roster = [data["roster"][lookup[i]] for i in data["test_rows"]]
    src = [int(row["source_row"])-1 for row in roster]
    check(len(set(src)) == len(src) == 4909 and min(src) >= 0 and
          all(ids[k] == row["genetic_id"] for k, row in zip(src, roster)), "Native assay order")
    unions = {c: [p for r in cases for p in r["bp"]] for c, cases in data["cases"].items()}
    maps = get_map(args.native_map, data["shared"], {c: (min(v), max(v)) for c, v in unions.items()})
    for region in history_doc["regions"]:
        c = region["chrom"]
        markers = maps[c]
        calls = native_rows(args.native_geno, src, [m["native"] for m in markers.values()], len(ids))
        REGIONS[c] = prepare(args, data, region, markers, calls, dip["people"], inv["files"], phase["files"])
    return dict(design=DESIGN, history=HISTORY, diploid=DIPLOID, native_phase=PHASE, native=pins,
                transfer=history.PINS, cohort=cohort, versions=history_doc["versions"])


def prepare(args, data, region, markers, calls, people, inventory, phase_files):
    c = region["chrom"]
    key = f"{c}.npz"
    shared = {m["col"]: p for p, m in markers.items() if m["col"] is not None}
    frozen = {m["col"]: m for m in region["markers"]}
    base = sorted(m["bp"] for m in frozen.values() if not m["flank"])
    for k, m in frozen.items():
        check(shared[k] == m["bp"] and m["marker"] == markers[shared[k]]["marker"], "History alignment")
    ak = dict(zip(markers, calls, strict=True))
    y = unpack_dosage(data["capture"], data["test_rows"], list(shared))
    check(not (y == 1).any() and np.array_equal(single_draws(y).T, [ak[p] for p in shared.values()]),
          "Shared calls disagree")
    prior = single_draws(unpack_dosage(data["catalog"].packed, data["old_rows"], list(shared))).T
    old = dict(zip(shared.values(), prior, strict=True))
    atlas_g, a0 = history.strata(data["catalog"].packed, data["old_rows"], data["axes"][c], data["old_assay"])
    ak_g, b0 = history.strata(data["capture"], data["test_rows"], data["axes"][c], data["test_assay"])
    check(a0.sum() == region["unprojectable"]["atlas"] and b0.sum() == region["unprojectable"]["akbari"],
          "Projection changed")
    for sub, absent in ((old, a0), (ak, b0)):
        for row in sub.values():
            row[absent] = -1
    verify(args.phase_dir/key, data["phase_pins"][key])
    verify(args.added_phase/key, phase_files[key])
    with np.load(args.phase_dir/key) as original, np.load(args.added_phase/key) as extra:
        pop, train = original["pop"], original["train"]
        check(len(train) == 1399 and int(train.sum()) == 901, "Modern split")
        modern = {}
        gt = np.stack([extra["first"], extra["opposite"]], axis=2)
        for p, col, row in zip(extra["bp"], extra["cols"], gt, strict=True):
            check(markers[int(p)]["native"] == col, "Phased map mismatch")
            modern[int(p)] = row
        x = np.stack([original["first"], original["opposite"]], axis=2)
        original_calls = {shared[k]: v for k, v in zip(original["cols"], x, strict=True) if k in shared}
        check(set(modern).intersection(old) == set(original_calls) and
              all(np.array_equal(modern[p], v) for p, v in original_calls.items()), "Phased orientation")
    verify(args.diploid_dir/key, inventory[key])
    rep = np.array([bool(p["representative"]) for p in people])
    check(rep.sum() == 97, "Ancient family partition")
    selected = [p for p, yes in zip(people, rep) if yes]
    dates = np.array([p["date"] if p["date"] is not None else np.nan for p in selected], float)
    outside = np.array([not p["connected"] for p in selected])
    strata = np.unique([p["source"]+"|"+p["period"] for p in selected], return_inverse=True)[1]
    with np.load(args.diploid_dir/key) as f:
        dose = np.column_stack([f["direct"], f["read"]])[:, rep]
        ancient = {shared[k]: v for k, v in zip(f["cols"], dose, strict=True) if k in shared}
    check(set(base).issubset(ancient) and outside.sum() == 12, "Diploid coverage")
    for p, m in markers.items():
        m.update(prior=m["col"] in frozen, modern=p in modern, diploid=p in ancient,
                 measured=int((ak[p] >= 0).sum()), first=int((ak[p] == 1).sum()))
    cases = []
    for r in data["cases"][c]:
        _, model = history.model_for(r, frozen)
        first = [int(minor == state) for minor, state in zip(r["minor_draw"], r["states"], strict=True)]
        cases.append(dict(name=r["id"], bp=r["bp"], core=r["core"], a=r["a"], first=first, model=model,
                          coldspot=next(v["coldspot"] for v in region["records"] if v["id"] == r["id"])))
    return dict(chrom=c, markers=markers, cases=cases, base=base, roles=data["roles"][len(atlas_g):],
                ak=ak, old=old, ak_g=ak_g, atlas_g=atlas_g, train=train, pop=pop, modern=modern,
                ancient=ancient, strata=strata, dates=dates, outside=outside, region=region)


def subset(d, role, trial):
    if role == -1:
        return d["old"], d["atlas_g"]
    mask = d["roles"] == role
    labels = d["ak_g"][mask]
    obs = np.array([x[mask] for x in d["ak"].values()])
    if trial:
        obs = shuffle_rows(rng("markers", d["chrom"], trial, role), obs, labels)
    return dict(zip(d["ak"], obs, strict=True)), labels


def contrasts(r, obs, targets):
    """Cache predictions that hide the same neighbor. Missing draws stay uninformative."""
    raw = np.array([obs[p] for p in r["bp"]])
    oriented = np.where(raw < 0, -1, raw == np.asarray(r["first"])[:, None]).astype(np.int8)
    cache = {}
    for p in targets:
        neighbor = min(r["bp"], key=lambda q: (abs(p-q), q))
        if neighbor not in cache:
            visible = [i for i, q in enumerate(r["bp"]) if q != neighbor]
            prob = r["model"].carriers(oriented, visible)
            signal = prob[:, 1]-prob[:, 2]
            signal[(oriented[visible] < 0).all(axis=0)] = np.nan
            cache[neighbor] = signal
        yield p, neighbor, cache[neighbor]


def choose(choices):
    eligible = []
    for row in choices:
        a, b = (part["z"] for part in row["discovery"])
        if a is not None and b is not None and a*b > 0 and min(abs(a), abs(b)) >= 3:
            eligible.append((-min(abs(a), abs(b)), row["name"], 1 if a > 0 else -1))
    if eligible:
        score, name, sign = min(eligible)
        return dict(name=name, sign=sign, score=-score)


def nominate(d, trial):
    targets = [p for p, m in d["markers"].items() if not m["prior"]]
    choices = {p: [] for p in targets}
    samples = [subset(d, role, trial) for role in (0, 1)]
    for r in d["cases"]:
        panels = [contrasts(r, obs, targets) for obs, _ in samples]
        for pair in zip(*panels, strict=True):
            p, neighbor, _ = pair[0]
            scores = [bc.association(x, obs[p], groups)[0]
                      for (_, _, x), (obs, groups) in zip(pair, samples, strict=True)]
            choices[p].append(dict(name=r["name"], hidden=neighbor, discovery=scores))
    return [dict(bp=p, selected=choose(rows), choices=rows) for p, rows in choices.items()]


def specifications(cases, grid):
    return [bc.Definition(r["name"], tuple(grid.index(p) for p in r["bp"]), tuple(r["first"]), r["core"], r["a"])
            for r in cases]


def modern_panel(d, grid):
    if all(p in d["modern"] for p in grid):
        return np.array([d["modern"][p] for p in grid])


def discovery(c):
    d = REGIONS[c]
    grid = d["base"]
    modern = modern_panel(d, grid)
    remove = [] if modern is None else bc.removal_sets(modern[:, d["train"]], specifications(d["cases"], grid))
    real = nominate(d, 0)
    controls = []
    for t in range(1, REPEATS+1):
        rows = nominate(d, t)
        controls.append(dict(digest=sha256(canonical(rows)).hexdigest(),
                             nominees=[r for r in rows if r["selected"]]))
    print("Nominations frozen", c, sum(bool(v["selected"]) for v in real), len(remove), flush=True)
    return dict(chrom=c, base=grid, cases=[{k: v for k, v in r.items() if k != "model"} for r in d["cases"]],
                remove=remove, nominations=real, controls=controls)


def evaluate_targets(d, trial, rows, obs, g):
    results = []
    for r in d["cases"]:
        selected = {v["bp"]: v["selected"] for v in rows
                    if v["selected"] and v["selected"]["name"] == r["name"]}
        old = {}
        if not trial:
            for p, _, x in contrasts(r, d["old"], selected):
                if p in d["old"]:
                    old[p] = bc.association(x, d["old"][p], d["atlas_g"])[0]
        for p, neighbor, x in contrasts(r, obs, selected):
            score, sample = bc.association(x, obs[p], g)
            hits = None
            if score["z"] is not None:
                hits = bc.permutation_p(sample, selected[p]["sign"], rng("test", d["chrom"], trial, p))
            results.append(dict(bp=p, hidden=neighbor, **selected[p], atlas=old.get(p), evaluation=score,
                                hits=hits, p=1. if hits is None else (hits+1)/10000))
    return sorted(results, key=lambda row: row["bp"])


def evaluate(c):
    d = REGIONS[c]
    proposal = d["proposal"]
    grid, remove = d["base"], proposal["remove"]
    targets = sorted({grid.index(p) for r in d["cases"] for p in r["bp"][r["core"]:]})
    model = None
    if remove:
        model = bc.DonorPairs(modern_panel(d, grid)[:, d["train"]], remove)
        print("Donor distribution", c, model.size, "strings", flush=True)
    results = []
    for t in range(REPEATS+1):
        obs, g = subset(d, 2, t)
        nominations = proposal["controls"][t-1]["nominees"] if t else proposal["nominations"]
        rows = evaluate_targets(d, t, nominations, obs, g)
        cuts = bc.test_removals(model, remove, np.array([obs[p] for p in grid]), grid, targets, g)
        results.append(dict(markers=rows, removals=cuts))
    print("Evaluated", c, flush=True)
    return dict(chrom=c, targets=[grid[j] for j in targets], donor_strings=model.size if model else None,
                trials=results)


def decide(results):
    for t in range(REPEATS+1):
        for family in ("markers", "removals"):
            tests = [test for region in results for test in region["trials"][t][family]]
            for test, p in zip(tests, holm([r["p"] for r in tests]), strict=True):
                test.update(holm=p, passed=p <= .025)


def count_grid(d, grid, cases, *, donors_only=False, shuffle=True):
    defs = specifications(cases, grid)
    modern = modern_panel(d, grid)
    dose = None if donors_only else np.array([d["ancient"][p] for p in grid])
    result = bc.census(defs, modern, d["train"], dose, d["dates"], d["outside"])
    if shuffle:
        result["shuffle"] = bc.shuffled_recurrence(defs, modern, d["train"], d["pop"], dose, d["strata"],
                                                   rng("physical", d["chrom"], *grid))
    result["grid"] = grid
    return result


def check_prior(d, r, counts):
    """Recover the earlier exact forms, including absent and unaligned ones."""
    frozen = next(row for row in d["region"]["records"] if row["id"] == r["name"])
    modern = modern_panel(d, r["bp"])
    dose = np.array([d["ancient"][p] for p in r["bp"]])
    for name, states in frozen["forms"].items():
        s = [int(x == f) for x, f in zip(states, r["first"], strict=True)]
        observed = bc.ancient_counts(dose, bc.bits(s), d["dates"], d["outside"])
        living = None if modern is None else int((modern == np.array(s)[:, None, None]).all(axis=0).sum())
        observed.pop("outside")
        observed.update(living=living, missing=97-counts["complete"])
        check(observed == frozen["observations"][name], f"Changed copy count {r['name']} {name}")
        if living or observed["forced"]:
            key = bc.bits([s[r["bp"].index(p)] for p in counts["grid"]])
            row = next(row for row in counts["rows"] if row["string"] == key)
            check(living == row.get("copies") and observed["forced"] == row["forced"], "Census mismatch")


def physical(c):
    d = REGIONS[c]
    base = d["base"]
    tests = d["decisions"]["trials"][0]["markers"]
    added = {r["bp"] for r in tests if r["passed"]}
    aligned = set(base).issubset(d["modern"])
    extra = {p for p in added if p in d["ancient"] and (not aligned or p in d["modern"])}
    grids = dict(base=count_grid(d, base, d["cases"]))
    if extra:
        grids["extended"] = count_grid(d, sorted(set(base) | extra), d["cases"])
    richer = added.intersection(d["modern"])
    if aligned and richer-extra:
        grids["native"] = count_grid(d, sorted(set(base) | richer), d["cases"], donors_only=True)
    local = {}
    for r in d["cases"]:
        counts = count_grid(d, sorted(r["bp"]), [r], shuffle=False)
        check_prior(d, r, counts)
        local[r["name"]] = counts
    return dict(chrom=c, markers=list(d["markers"].values()), grids=grids, definitions=local)


def parallel(fn, workers):
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
        results = list(pool.map(fn, REGIONS))
    serial = {}
    for c in (7, 16):
        raw = canonical(next(row for row in results if row["chrom"] == c))
        check(raw == canonical(fn(c)), f"Serial mismatch {fn.__name__} {c}")
        serial[str(c)] = sha256(raw).hexdigest()
    return results, serial


def run(args):
    start = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1" and 2 <= args.workers <= 5, "Worker settings")
    args.out.mkdir(parents=True, exist_ok=False)
    meta = bind(args)
    print("Verified public panels and shared calls", round(time.monotonic()-start, 1), flush=True)
    proposals, serial = parallel(discovery, args.workers)
    path = args.out/"nominations.json"
    path.write_bytes(canonical(dict(inputs=meta, serial=serial, regions=proposals))+b"\n")
    digest = file_sha256(path)
    for entry in json.loads(path.read_bytes())["regions"]:
        REGIONS[entry["chrom"]]["proposal"] = entry
    results, serial = parallel(evaluate, args.workers)
    decide(results)
    for entry in results:
        REGIONS[entry["chrom"]]["decisions"] = entry
    path = args.out/"evaluation.json"
    path.write_bytes(canonical(dict(nominations=digest, serial=serial, regions=results))+b"\n")
    copies, serial = parallel(physical, args.workers)
    (args.out/"copies.json").write_bytes(canonical(dict(evaluation=file_sha256(path), serial=serial,
                                                        regions=copies))+b"\n")
    print("Finished", round(time.monotonic()-start, 1), "seconds", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("panel-dir", "release-dir", "store", "capture-panel", "source", "partition", "native-map",
                "native-geno", "native-ind", "annotation", "phase-dir", "survey", "added-phase",
                "diploid-dir", "diploid-manifest", "out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=5)
    run(parser.parse_args())
