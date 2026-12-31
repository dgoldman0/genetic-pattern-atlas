"""Describe repeated witnesses and strict evidence after the masked study."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
from itertools import combinations
import json
from multiprocessing import get_context
from pathlib import Path
import statistics
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.models import fragment
from pattern_atlas.models.sampling import deterministic_seed

HERE = Path(__file__).resolve().parent
SUMMARY = "34553f9f2629b364a6ea5685066362e7cc782c89da945a60c675413bc49e9c21"
EXAMPLE = ("rcl_bbcb9a6d14640500:h2", "rcl_e05662e6ad3f66f7:h1")
CONTEXT = None


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(condition):
    if not condition:
        raise ValueError("Mismatch with original mini-Y evidence")


def triples(flags, chrom, sites, periods):
    seen = defaultdict(set)
    for i in np.flatnonzero(flags.sum(axis=1) >= 3):
        for group in combinations(np.flatnonzero(flags[i]).tolist(), 3):
            if len({chrom[j] for j in group}) == 3:
                seen[group].add((sites[i], periods[i]))
    return seen


def overlap(chrom, discovery, evaluation):
    x, y = [triples(rows[1], chrom, rows[3], rows[4]) for rows in (discovery, evaluation)]
    shared = x.keys() & y.keys()
    forward = sum(any(i != j and t < u for i, t in x[g] for j, u in y[g]) for g in shared)
    return dict(both=len(shared), earlier_to_later=forward)


def compare(preds, test, peaks):
    obs = fragment.evaluate(preds, *test[:4])
    within = [i for i, p in enumerate(preds) if len(set(peaks[p["members"]])) == 1]
    return {"all": fragment.summarize(preds, obs),
            "one_region": fragment.summarize([preds[i] for i in within], [obs[i] for i in within])}


def trial(index):
    name, chrom, peaks, a, b, fixed = CONTEXT
    rng = np.random.default_rng(deterministic_seed(f"mini-y/{name}/{index}"))

    def swap(rows):
        return (*fragment.swap_blocks(*rows[:2], chrom, rows[2], rng), *rows[2:])

    train, test = swap(a), swap(b)
    preds, _ = fragment.nominate(*train[:2], chrom, peaks)
    return dict(**overlap(chrom, train, test), fixed=compare(fixed, test, peaks),
                search=compare(preds, test, peaks))


def distribution(values, actual):
    defined = [v for v in values if v is not None]
    return dict(missing=len(values)-len(defined), low=min(defined, default=None),
                median=statistics.median(defined) if defined else None, high=max(defined, default=None),
                at_least=sum(v >= actual for v in defined) if actual is not None else None)


def analyze(name, key, ledger, summary, data, workers):
    global CONTEXT
    arm, panel = ledger["arms"][name], ledger["panels"][key]
    peaks, chrom = np.array(panel["peaks"]), np.array(panel["chrom"])
    indices = {k: i for i, k in enumerate(data["keys"])}
    columns = [indices[k] for k in panel["keys"]]
    require(np.array_equal(data["chrom"][columns], chrom))
    loose, strict = [], []
    for mask in (data["train"], ~data["train"]):
        p = data["full"][mask][:, columns]
        minor = data["full_minor"][mask][:, columns]
        strata = list(zip(*(data[k][mask] for k in ("region", "country", "period", "assay"))))
        pairs = fragment.matched_pairs(data["background"][mask], strata)
        rest = (pairs, data["site"][mask], data["period"][mask])
        loose.append((p, (p >= .10) & (minor >= 1), *rest))
        strong = (p >= .80) & (minor >= 2) & data["enough"][mask][:, columns]
        strict.append((p, strong, *rest))

    preds, original = fragment.nominate(*loose[0][:2], chrom, peaks)
    require(original == arm["discovery"] and preds == arm["predictions"])
    require(fragment.evaluate(preds, *loose[1][:4]) == arm["outcomes"])
    counts = overlap(chrom, *strict)
    require(all(v == summary["census"][key]["triples"][k] for k, v in counts.items()))
    frozen, search = fragment.nominate(*strict[0][:2], chrom, peaks)
    actual = compare(frozen, strict[1], peaks)
    CONTEXT = name, chrom, peaks, *strict, frozen
    try:
        with ProcessPoolExecutor(workers, mp_context=get_context("fork")) as pool:
            controls = list(pool.map(trial, range(199), chunksize=4))
    finally:
        CONTEXT = None
    recurrence = {k: dict(value=v, **distribution([x[k] for x in controls], v))
                  for k, v in counts.items()}
    for scope, result in actual.items():
        result["nominated"] = sum(scope == "all" or len(set(peaks[p["members"]])) == 1 for p in frozen)
        for mode in ("fixed", "search"):
            values = [x[mode][scope]["advantage"] for x in controls]
            result[mode] = distribution(values, result["advantage"])
    pair = [k in panel["keys"] for k in EXAMPLE]
    example = dict(present=pair)
    if all(pair):
        ii = [panel["keys"].index(k) for k in EXAMPLE]
        example["witnesses"] = [int(x[1][:, ii].all(axis=1).sum()) for x in strict]
    return dict(recurrence=recurrence, discovery=search, strict=actual, example=example)


def main(args):
    if not (1 <= args.workers <= 16):
        raise ValueError("Invalid worker count")
    start = time.monotonic()
    summary_file = args.evidence/"summary.json"
    require(digest(summary_file) == SUMMARY == digest(HERE/"mini_y.json"))
    summary = json.loads(summary_file.read_text())
    archive = args.evidence/"evidence.json.gz"
    require(digest(archive) == summary["evidence_sha256"])
    ledger = json.loads(gzip.decompress(archive.read_bytes()))
    require(digest(Path(fragment.__file__)) == ledger["sources"]["fragment.py"])
    require(digest(args.inputs/"observations.npz") == ledger["inputs"]["observations"])
    with np.load(args.inputs/"observations.npz", allow_pickle=False) as handle:
        data = dict(handle)
    histograms = {}
    for name, arm in ledger["arms"].items():
        sizes = Counter(len(r["rows"]) for r in arm["outcomes"])
        require(sum(v for k, v in sizes.items() if k) == summary["arms"][name]["result"]["fragments"])
        histograms[name] = dict(sizes)
    results = {}
    for name, key in (("qualified_full", "clean"), ("original_full", "original")):
        results[key] = analyze(name, key, ledger, summary, data, args.workers)
    out = dict(summary=SUMMARY, plan=digest(HERE/"MINI_Y_SUPPORT.md"), code=digest(Path(__file__)),
               histograms=histograms, panels=results, exchanges=199)
    with args.out.open("x", encoding="utf-8") as f:
        f.write(canonical_json(out)+"\n")
    print(f"{time.monotonic()-start:.1f}s, both full-marker settings reproduced")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "evidence", "out"):
        ap.add_argument("--"+arg, required=True, type=Path)
    ap.add_argument("--workers", type=int, default=1)
    main(ap.parse_args())
