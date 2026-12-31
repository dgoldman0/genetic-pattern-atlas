"""Condition the archived mini-Y recurrence comparison on individual counts."""
from __future__ import annotations

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import statistics
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.models import formation, fragment, sampling

HERE = Path(__file__).resolve().parent
DESIGN = HERE / "MINI_Y_FORMATION_DESIGN.md"
SUMMARY = HERE / "mini_y_formation.json"
PRIOR = "34553f9f2629b364a6ea5685066362e7cc782c89da945a60c675413bc49e9c21"
SUPPORT = "df3796d4d015e72f7d4d8d74b6bcf19f26cb81d67d250420ca826bc170e2365c"
ARMS = {"clean": "qualified_full", "original": "original_full"}
ROLES = ("discovery", "evaluation")
DRAWS = 19_999


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def encode(record):
    return (canonical_json(record) + "\n").encode()


def prior_evidence(folder):
    path = folder / "evidence.json.gz"
    require(digest(folder / "summary.json") == PRIOR == digest(HERE / "mini_y.json"),
            "Wrong mini-Y summary")
    summary = json.loads((folder / "summary.json").read_bytes())
    require(digest(path) == summary["evidence_sha256"], "Wrong census ledger")
    prior = json.loads(gzip.decompress(path.read_bytes()))
    require(prior["sources"] == summary["sources"]
            and digest(Path(fragment.__file__)) == prior["sources"]["fragment.py"],
            "Changed matching or exchange code")
    supplement = HERE / "mini_y_support.json"
    require(digest(supplement) == SUPPORT, "Wrong unrestricted comparison")
    support = json.loads(supplement.read_bytes())
    require(support["summary"] == PRIOR and support["exchanges"] == summary["controls"] == 199,
            "Wrong exchange count or source")
    return summary, prior["panels"], support["panels"]


def recover_matches(inputs, summary, panels):
    """Replace row identifiers by indices into the old nonempty census, -1 if empty."""
    path = inputs / "observations.npz"
    require(digest(path) == summary["inputs"]["observations"], "Wrong observations")
    with np.load(path, allow_pickle=False) as handle:
        data = dict(handle)
    by_key = {k: i for i, k in enumerate(data["keys"])}
    strict = (data["full"] >= .80) & (data["full_minor"] >= 2) & data["enough"]
    indices = {}
    for key, panel in panels.items():
        cols = [by_key[k] for k in panel["keys"]]
        require(data["chrom"][cols].tolist() == panel["chrom"], "Wrong chromosome order")
        hit = strict[:, cols]
        nonempty = np.flatnonzero(hit.any(axis=1))
        observed = [[int(data["train"][i]), int(data["site"][i]), int(data["period"][i]),
                     np.flatnonzero(hit[i]).tolist()] for i in nonempty]
        require(observed == panel["observations"], "Changed census observations")
        indices[key] = np.full(len(hit), -1, dtype=int)
        indices[key][nonempty] = np.arange(len(nonempty))
    matches = {key: {} for key in ARMS}
    for role, mask in zip(ROLES, (data["train"], ~data["train"])):
        strata = list(zip(*(data[k][mask] for k in ("region", "country", "period", "assay"))))
        pairs = fragment.matched_pairs(data["background"][mask], strata)
        for key in ARMS:
            matches[key][role] = indices[key][mask][pairs].tolist()
    return matches


def expand(panel, role, matches, sizes):
    """Recover all matched rows, then each unpaired row with an empty partner."""
    rows = {i: tuple(row[3]) for i, row in enumerate(panel["observations"])
            if row[0] == int(role == "discovery")}
    require(len(matches) == sizes["pairs"] and all(len(p) == 2 for p in matches),
            "Wrong matched sample size")
    used = [i for p in matches for i in p if i != -1]
    require(len(set(used)) == len(used) and set(used) <= rows.keys(), "Invalid matched rows")
    remaining = sorted(rows.keys() - set(used))
    require(len(remaining) <= sizes["unmatched"] == sizes["n"] - 2*len(matches),
            "Invalid unpaired sample")
    pairs = [(rows.get(a, ()), rows.get(b, ())) for a, b in matches]
    pairs.extend((rows[i], ()) for i in remaining)
    return pairs


def countercheck(pairs, chrom, *, profile):
    """Check every allowed orientation independently of the sampler."""
    def counts(row):
        return sorted(Counter(chrom[j] for j in row).values())

    mobile = 0
    for a, b in pairs:
        options = list(formation.allocations(a, b, chrom, profile=profile))
        require(options[0] == (a, b) and len(options) == len(set(options)), "Bad orientation")
        if len(options) == 1:
            continue
        mobile += max(len(counts(a)), len(counts(b))) >= 3
        for x, y in options:
            require((len(x), len(y)) == (len(a), len(b)) and Counter(x+y) == Counter(a+b),
                    "Changed individual or marker total")
            if profile:
                require((counts(x), counts(y)) == (counts(a), counts(b)), "Changed opportunities")
    return mobile


def previous_controls(key, samples, matches, chrom, prior):
    """Repeat the original unconditioned swaps with their original pair order and seeds."""
    inputs = []
    for role, pairs in zip(ROLES, samples):
        flags = np.zeros((2*len(pairs), len(chrom)), dtype=bool)
        for i, pair in enumerate(pairs):
            for j, row in enumerate(pair):
                flags[2*i+j, list(row)] = True
        indices = np.arange(2*len(matches[role])).reshape(-1, 2)
        inputs.append((flags, indices))
    totals = []
    for i in range(199):
        rng = np.random.default_rng(sampling.deterministic_seed(f"mini-y/{ARMS[key]}/{i}"))
        groups = []
        for flags, indices in inputs:
            _, swapped = fragment.swap_blocks(flags, flags, np.asarray(chrom), indices, rng)
            seen = set()
            for k in np.flatnonzero(swapped.sum(axis=1) >= 3):
                seen.update(formation.triples(np.flatnonzero(swapped[k]).tolist(), chrom))
            groups.append(seen)
        totals.append(len(groups[0] & groups[1]))
    value = prior["value"]
    check = dict(value=value, missing=0, median=statistics.median(totals), low=min(totals),
                 high=max(totals), at_least=sum(n >= value for n in totals))
    require(check == prior, "Unrestricted exchanges changed")
    return prior


def distribution(observed, values):
    ordered = sorted(values)
    above = sum(v >= observed for v in values)
    return dict(observed=observed, minimum=ordered[0], maximum=ordered[-1],
                median=statistics.median(ordered), mean=round(statistics.mean(ordered), 5),
                central_95=[ordered[len(values)//40], ordered[-1-len(values)//40]],
                at_least=above, tail=(above+1)/(len(values)+1),
                variable=ordered[0] != ordered[-1])


def compare(key, samples, chrom, constraint, expected_count):
    profile = constraint == "profile"
    mobile = [countercheck(sample, chrom, profile=profile) for sample in samples]
    seed = sampling.deterministic_seed(f"mini-y-formation/{key}/{constraint}")
    support, actual, draws = formation.compare(*samples, chrom, profile=profile, draws=DRAWS, seed=seed)
    require(actual[0] == expected_count, "Original joint count changed")
    require(all(support["forced"] <= row[0] <= support["possible"] for row in [actual, *draws]),
            "Draw outside attainable support")
    stats = {name: distribution(value, controls)
             for name, value, controls in zip(formation.MEASURES, actual, zip(*draws), strict=True)}
    return dict(mobile_pairs_with_triples=dict(zip(ROLES, mobile)), support=support,
                statistics=stats, draws_sha256=sha256(encode(draws)).hexdigest())


def decision(stats):
    if not stats["variable"]:
        return "uninformative"
    return "excess_at_fixed_counts" if stats["tail"] <= .05 else "no_detectable_excess"


def analyze(summary, panels, supplement, matches):
    results = {}
    for key, name in ARMS.items():
        panel = panels[key]
        chrom = panel["chrom"]
        sizes = summary["arms"][name]["sizes"]
        samples = [expand(panel, role, matches[key][role], sizes[role]) for role in ROLES]
        prior = previous_controls(key, samples, matches[key], chrom, supplement[key]["recurrence"]["both"])
        opportunities = {}
        for role, sample in zip(ROLES, samples):
            counts = [len(formation.triples(row, chrom)) for pair in sample for row in pair]
            opportunities[role] = dict(total=sum(counts), maximum=max(counts),
                                       contributors=sum(v > 0 for v in counts))
        results[key] = dict(opportunities=opportunities, unrestricted=prior)
        for label in ("count", "profile"):
            results[key][label] = compare(key, samples, chrom, label, prior["value"])
    primary = results["clean"]["count"]["statistics"]["shared"]
    sources = {p.name: digest(p) for p in (DESIGN, Path(__file__), Path(formation.__file__),
                                          Path(sampling.__file__))}
    return dict(prior=PRIOR, supplement=SUPPORT, sources=sources, draws=DRAWS, panels=results,
                decision=decision(primary))


def main(args):
    start = time.monotonic()
    summary, panels, supplement = prior_evidence(args.prior)
    if args.verify:
        archive = args.verify / "matches.json.gz"
        expected = SUMMARY.read_bytes()
        require(expected == (args.verify / "summary.json").read_bytes(), "Wrong summary")
        require(digest(archive) == json.loads(expected)["matches_sha256"], "Wrong matches")
        matches = json.loads(gzip.decompress(archive.read_bytes()))
    else:
        require(args.out is not None, "Supply an output directory")
        matches = recover_matches(args.inputs, summary, panels)
        args.out.mkdir()
        archive = args.out / "matches.json.gz"
        with archive.open("xb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as stream:
            stream.write(encode(matches))
    result = analyze(summary, panels, supplement, matches)
    result["matches_sha256"] = digest(archive)
    if args.verify:
        require(encode(result) == expected, "Conditional replay mismatch")
    else:
        (args.out / "summary.json").write_bytes(encode(result))
    print(f"{time.monotonic()-start:.1f}s, {result['decision']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prior", required=True, type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--inputs", type=Path)
    mode.add_argument("--verify", type=Path)
    parser.add_argument("--out", type=Path)
    main(parser.parse_args())
