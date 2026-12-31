"""Search each side of every catalog template and test the nominated flanking calls."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path
import time

import numpy as np

from pattern_atlas.adapters.phase3 import digest
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models.baselines import permute_within_strata
from pattern_atlas.models.linked_cores import dosage_calls, dose_prediction, outward
from pattern_atlas.models.recognition import fit_short_ld_two_copy, two_copy_posterior
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.research.core_inputs import observations, read_chrom, validate


def chromosome(chrom, folder, output):
    data, raw = read_chrom(folder, chrom)
    n = data["n"]
    labels = data["labels"]
    cm, bp = data["cm"], data["bp"]
    rare = data["maf"] < .05
    draws = [observations(data, raw, chrom, control) for control in (False, True)]
    seen, rows = Counter(), [[], []]
    start = offset = 0
    for window in data["windows"]:
        w = window["width"]
        names = window["names"]
        block = raw[data["block_calls"][start:start+w]].T
        seq = data["seq"][offset:offset+w*len(names)].reshape(len(names), w)
        freq = data["block_freq"][start:start+w]
        start += w
        offset += seq.size
        seen["templates"] += len(names)
        seen["windows"] += 1
        lo, hi = window["start"], window["end"]
        idx = np.flatnonzero(rare & (data["side"] == window["side"]) &
                             (cm >= lo-.5) & (cm <= hi+.5) & ((cm < lo) | (cm >= hi)))
        idx = idx[~np.isin(data["calls"][idx], data["block_calls"][start-w:start])]
        idx = idx[np.unique(bp[idx], return_index=True)[1]]
        if not len(idx):
            continue
        model = fit_short_ld_two_copy(block[:n], seq, freq)
        gamma, _ = two_copy_posterior(block, model)
        observed = (block >= 0).sum(axis=1)
        rng = np.random.default_rng(deterministic_seed("dense-null|" + names[0]))
        order = np.r_[permute_within_strata(rng, labels[:n]), n+permute_within_strata(rng, labels[n:])]
        for k, name in enumerate(names, 1):
            dose = dosage_calls(gamma, observed, k)
            counts = np.bincount(dose[:n]+1, minlength=4)[1:]
            if np.any(counts < [3, 5, 3]):
                continue
            seen["resolved"] += 1
            seen["tried"] += len(idx)
            for arm, (z, calls) in enumerate(zip((dose, dose[order]), draws)):
                for choice in outward(z[:n], calls[idx, :n], cm[idx] < lo):
                    ix = idx[choice]
                    stats = dose_prediction(z, calls[ix], n, labels[n:], data["sites"])
                    rows[arm].append(dict(block=name, cols=data["cols"][ix].tolist(),
                                          left=int((cm[ix] < lo).sum()), measured=counts.tolist(),
                                          stats=stats))
    if offset != len(data["seq"]) or start != len(data["block_calls"]):
        raise ValueError("Incomplete template grid")
    result = dict(counts=dict(seen), real=rows[0], shuffle=rows[1])
    path = output/f"{chrom}.json"
    path.write_text(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False))
    print("Block search complete", chrom, flush=True)
    return path.name, digest(path)


def run(args):
    validate(args.inputs)
    if not 1 <= args.workers <= 16:
        raise ValueError("Worker count")
    args.out.mkdir()
    start = time.monotonic()
    job = partial(chromosome, folder=args.inputs, output=args.out)
    with ProcessPoolExecutor(args.workers) as pool:
        results = dict(pool.map(job, CHROMS))
    payload = dict(files=results, inputs=digest(args.inputs/"inputs.json"),
                   design=digest(Path(__file__).with_name("MINI_Y_SURVEY_DESIGN.md")))
    (args.out/"blocks.json").write_text(json.dumps(payload, sort_keys=True, indent=2)+"\n")
    print(f"{time.monotonic()-start:.1f}s", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "out"):
        p.add_argument("--"+arg, type=Path, required=True)
    p.add_argument("--workers", type=int, required=True)
    run(p.parse_args())
