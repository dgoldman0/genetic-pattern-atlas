"""Run or recount the masked mini-Y constellation experiment."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
from itertools import combinations
import json
import multiprocessing
from pathlib import Path
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.models import fragment
from pattern_atlas.models.sampling import deterministic_seed

HERE = Path(__file__).resolve().parent
PRIMARY = "qualified_split"
TRIALS = 199
SETTINGS = {
    PRIMARY: ("clean", "split", "all"),
    "qualified_full": ("clean", "full", "all"),
    "original_split": ("original", "split", "all"),
    "original_full": ("original", "full", "all"),
    "qualified_forward": ("clean", "full", "forward"),
    "original_forward": ("original", "full", "forward"),
    "sites_0_to_1": ("original", "full", 0),
    "sites_1_to_0": ("original", "full", 1),
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def sources():
    return {f.name: digest(f) for f in (Path(__file__), Path(fragment.__file__),
                                       HERE/"mini_y_prepare.py", HERE/"MINI_Y_DESIGN.md",
                                       HERE.parent/"pattern_atlas/adapters/discovery.py")}


def read_inputs(folder):
    info = json.loads((folder/"inputs.json").read_text())
    load = folder/"observations.npz"
    if (digest(load) != info["observations"]
            or digest(HERE/"MINI_Y_DESIGN.md") != info["pins"]["design"]
            or digest(HERE/"mini_y_prepare.py") != info["pins"]["preparation"]):
        raise ValueError("Preparation mismatch")
    with np.load(load, allow_pickle=False) as data:
        arrays = dict(data)
    if len(info["original"]) != 123 or arrays["train"].sum() != info["discovery"]:
        raise ValueError("Census changed")
    for label in ("split", "full"):
        p = arrays[label]
        if np.any(np.isinf(p) | (p < 0) | (p > 1)):
            raise ValueError("Invalid posterior")
    return info, arrays


def panel(info, data, name):
    selected = info[name]
    cols = [j for j, key in enumerate(data["keys"]) if key in selected]
    keys = data["keys"][cols].tolist()
    if sorted(selected) != keys:
        raise ValueError("Invalid column order")
    return cols, keys, data["chrom"][cols], np.array([selected[k] for k in keys])


def census(info, data, name):
    cols, keys, chrom, peaks = panel(info, data, name)
    strict = (data["full"] >= .80) & (data["full_minor"] >= 2) & data["enough"]
    rows = []
    for i, hit in enumerate(strict[:, cols]):
        present = np.flatnonzero(hit).tolist()
        if present:
            rows.append([int(data["train"][i]), int(data["site"][i]), int(data["period"][i]), present])
    return dict(keys=keys, chrom=chrom.tolist(), peaks=peaks.tolist(), observations=rows)


def census_counts(record):
    chrom, peaks = record["chrom"], record["peaks"]
    result = dict(states=len(chrom), chromosomes=len(set(chrom)), regions=dict(Counter(peaks)))
    for n, label in ((2, "pairs"), (3, "triples")):
        counts = Counter()
        for group in combinations(range(len(chrom)), n):
            if len({chrom[k] for k in group}) == n:
                counts["possible"] += 1
                counts["possible_mixed"] += len({peaks[k] for k in group}) > 1
        witnesses = defaultdict(list)
        for role, site, period, hits in record["observations"]:
            for group in combinations(hits, n):
                if len({chrom[k] for k in group}) == n:
                    witnesses[group].append((role, site, period))
        for group, rows in witnesses.items():
            roles, sites, periods = (set(col) for col in zip(*rows))
            counts["observed"] += 1
            counts["mixed"] += len({peaks[k] for k in group}) > 1
            counts["multiple"] += len(rows) > 1
            counts["several_sites"] += len(sites) > 1
            counts["several_periods"] += len(periods) > 1
            counts["both"] += len(roles) > 1
            counts["discovery"] += 1 in roles
            counts["fit"] += 0 in roles
            counts["earlier_to_later"] += any(a == 1 and b == 0 and t < u and s != z
                                              for a, s, t in rows for b, z, u in rows)
        result[label] = dict(counts)
    for value, role in enumerate(("fit", "discovery")):
        row_widths = [len({chrom[x] for x in hits}) for r, _, _, hits in record["observations"] if r == value]
        result[role] = dict(any=len(row_widths), maximum=max(row_widths, default=0),
                            two=sum(v >= 2 for v in row_widths), three=sum(v >= 3 for v in row_widths),
                            four=sum(v >= 4 for v in row_widths))
    return result


def roles(data, mode):
    train = data["train"]
    if mode == "all":
        return train, ~train
    if mode == "forward":
        return train & (data["period"] < 3), ~train & (data["period"] >= 3)
    split = np.array([deterministic_seed(f"mini-y-site/{s}") % 2 for s in data["site"]])
    a, b = train & (split == mode), train & (split != mode)
    if set(data["site"][a]) & set(data["site"][b]):
        raise ValueError("Site reuse")
    return a, b


def sample(data, cols, role, label):
    p = data[label][role][:, cols]
    hits = (p >= .10) & (data[label+"_minor"][role][:, cols] >= 1)
    strata = list(zip(*(data[k][role] for k in ("region", "country", "period", "assay"))))
    pairs = fragment.matched_pairs(data["background"][role], strata)
    return p, hits, pairs, data["site"][role]


def measure(predictions, test):
    outcomes = fragment.evaluate(predictions, *test)
    return fragment.summarize(predictions, outcomes)


def permuted(sample, chrom, rng):
    p, hits, pairs, sites = sample
    return (*fragment.swap_blocks(p, hits, chrom, pairs, rng), pairs, sites)


def control(index):
    name, train, test, chrom, peaks, frozen = _CONTEXT
    rng = np.random.default_rng(deterministic_seed(f"mini-y/{name}/{index}"))
    a = permuted(train, chrom, rng)
    b = permuted(test, chrom, rng)
    pred, stats = fragment.nominate(a[0], a[1], chrom, peaks)
    return dict(n=stats["nominated"], search=measure(pred, b), fixed=measure(frozen, b))


def experiment(info, data, name, workers):
    global _CONTEXT
    key, block, mode = SETTINGS[name]
    cols, keys, chrom, peaks = panel(info, data, key)
    train, test = [sample(data, cols, role, block) for role in roles(data, mode)]
    preds, counts = fragment.nominate(train[0], train[1], chrom, peaks)
    outcomes = fragment.evaluate(preds, *test)
    _CONTEXT = name, train, test, chrom, peaks, preds
    try:
        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as pool:
            controls = list(pool.map(control, range(TRIALS), chunksize=4))
    finally:
        _CONTEXT = None
    sizes = {label: dict(n=len(s[0]), pairs=len(s[2]), unmatched=len(s[0])-2*len(s[2]))
             for label, s in (("discovery", train), ("evaluation", test))}
    return dict(sizes=sizes, discovery=counts, predictions=preds, outcomes=outcomes, controls=controls)


def audit_arm(record, states):
    preds, outcomes, ctrls = (record[k] for k in ("predictions", "outcomes", "controls"))
    counts = record["discovery"]
    chrom, peaks = states["chrom"], states["peaks"]
    if (len(ctrls) != TRIALS or len(preds) != counts["nominated"]
            or len({tuple(p["members"][:2]) for p in preds}) != len(preds)):
        raise ValueError("Trial count or membership mismatch")
    votes = Counter()
    for k, (pred, outcome) in enumerate(zip(preds, outcomes, strict=True)):
        a, b, c, d = pred["members"]
        x, y = pred["means"]
        if (a >= b or len({chrom[i] for i in (a, b, c, d)}) != 4 or peaks[c] != peaks[d]
                or not x/2 <= y <= x*2 or pred["excess"][0] <= max(0, pred["excess"][1])
                or pred["joint"] < 1 or pred["witnesses"] < 2 or min(pred["measured"]) < 1
                or outcome["index"] != k or outcome["oriented"] < len(outcome["rows"])):
            raise ValueError("Invalid nomination or measurement")
        used = set()
        for pair, site, _, dc, dd, _, _ in outcome["rows"]:
            if (pair in used or not 0 <= pair < record["sizes"]["evaluation"]["pairs"]
                    or not (-1 <= dc <= 1 and -1 <= dd <= 1)):
                raise ValueError("Invalid matched comparison")
            used.add(pair)
            votes[site] += 1
    actual = fragment.summarize(preds, outcomes)
    actual["seen"] = sum(x["positives"] > 0 for x in outcomes)
    actual["matched"] = sum(x["oriented"] > 0 for x in outcomes)
    leading = min(votes, key=lambda k: (-votes[k], k)) if votes else None
    reduced = fragment.summarize(preds, outcomes, omit=leading) if votes else None
    nulls = {}
    for mode in ("fixed", "search"):
        values = [ctrl[mode]["advantage"] for ctrl in ctrls]
        good = [v for v in values if v is not None]
        nulls[mode] = dict(unsupported=TRIALS-len(good), minimum=min(good, default=None),
                           maximum=max(good, default=None), tail=fragment.upper_tail(actual["advantage"], values))
    return dict(sizes=record["sizes"], discovery=counts, result=actual,
                leading_site_rows=max(votes.values(), default=0), omit_leading=reduced, controls=nulls)


def summarize(ledger):
    if ledger["sources"] != sources() or set(ledger["arms"]) != set(SETTINGS):
        raise ValueError("Study code or settings changed")
    tables = ledger["panels"]
    inventory = {k: census_counts(v) for k, v in tables.items()}
    if (inventory["original"]["pairs"]["possible"] != 7081
            or inventory["original"]["triples"]["possible"] != 253575):
        raise ValueError("Study 73 chromosome census changed")
    arms = {k: audit_arm(ledger["arms"][k], tables[v[0]]) for k, v in SETTINGS.items()}
    primary = arms[PRIMARY]
    actual, reduced = primary["result"], primary["omit_leading"]
    if actual["fragments"] < 10 or actual["pairs"] < 10 or actual["sites"] < 3:
        decision = "insufficient_support"
    elif (actual["advantage"] > 0 and reduced["advantage"] is not None and reduced["advantage"] > 0
          and all(v["tail"] <= .05 for v in primary["controls"].values())):
        decision = "positive"
    else:
        decision = "did_not_beat_controls"
    return dict(study="mini_y_fragments", sources=ledger["sources"], inputs=ledger["inputs"],
                census=inventory, overlap=len(set(tables["clean"]["keys"]) & set(tables["original"]["keys"])),
                primary=PRIMARY, decision=decision, controls=TRIALS, arms=arms)


def encode(obj):
    return (canonical_json(obj)+"\n").encode()


def recount(folder):
    path = folder/"evidence.json.gz"
    summary = summarize(json.loads(gzip.decompress(path.read_bytes())))
    summary["evidence_sha256"] = digest(path)
    if (encode(summary) != (folder/"summary.json").read_bytes() or
            encode(summary) != (HERE/"mini_y.json").read_bytes()):
        raise ValueError("Summary mismatch")
    print(summary["decision"], len(summary["arms"]), "settings,", TRIALS, "draws each")


def run(args):
    if args.verify:
        recount(args.verify)
        return
    if not (args.inputs and args.out and 1 <= args.workers <= 16):
        raise ValueError("Expected inputs, new output directory and 1-16 workers")
    start = time.monotonic()
    info, data = read_inputs(args.inputs)
    args.out.mkdir()
    panels = {k: census(info, data, k) for k in ("original", "clean")}
    arms = {}
    for name in SETTINGS:
        arms[name] = experiment(info, data, name, args.workers)
        print(f"{time.monotonic()-start:.1f}s finished {name}", flush=True)
    inputs = {k: v for k, v in info.items() if k not in panels}
    ledger = dict(inputs=inputs, sources=sources(), panels=panels, arms=arms)
    summary = summarize(ledger)
    path = args.out/"evidence.json.gz"
    with path.open("xb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as stream:
        stream.write(encode(ledger))
    summary["evidence_sha256"] = digest(path)
    (args.out/"summary.json").write_bytes(encode(summary))
    print(f"{time.monotonic()-start:.1f}s total, {summary['decision']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--verify", type=Path)
    run(parser.parse_args())
