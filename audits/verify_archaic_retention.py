"""Recount the saved interval placements and temporal contrasts without NumPy."""
from __future__ import annotations

import argparse
from collections import defaultdict
from hashlib import sha256
import gzip
from itertools import product
import json
import math
from pathlib import Path

from pattern_atlas import canonical_json
from pattern_atlas.research.retention import recount, spatial

HERE = Path(__file__).resolve().parent
DESIGN = "b775c2a5c05ae2c55f7c707a23822fee9ff07f9530824f346d10d63d729e4e4e"
TRAJECTORIES = "94fd8e571170926c5ad5973f39ede1c7c9a67fed04e557abf51020e03762e08a"
EVIDENCE = "8af491da8be89a4309fb3d7122e3dbb2ea5b7fb7606ce302ce9d8e92f8b6823a"
PLACEMENTS = "e3a96dbfa00572c9af92bc3810c9faaf112369e8fd96fb2863fa290f54d4f6f5"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_hash(path, expected):
    require(sha256(path.read_bytes()).hexdigest() == expected, f"Digest mismatch for {path.name}")


def digest(value):
    return sha256((canonical_json(value) + "\n").encode()).hexdigest()


def binomial_check(rows, key, mask, result):
    """Check the simulated marginal tail against exact independent convolution."""
    mass = [1.0]
    obs = 0
    for t in rows:
        hist = t[key + "_hist"]
        n = sum(count for _, count in hist)
        if n < 5:
            continue
        obs += int(bool(t[key + "_mask"] & mask))
        p = sum(count for value, count in hist if value & mask) / n
        mass = [(1-p)*a+p*b for a, b in zip(mass+[0.0], [0.0]+mass)]
    require(result["observed"] == obs, "Incorrect observed count")
    require(abs(sum(k*w for k, w in enumerate(mass))-result["expected"]) < 1e-10,
            "Incorrect conditional expectation")
    exact = sum(mass[obs:])
    require(abs(result["p"]-exact) < 0.001 + 6*math.sqrt(exact*(1-exact)/9999),
            "Simulated tail inconsistent with exact probabilities")


def check_map(data, previous):
    rows, roots, summary = data["intervals"], sorted(data["roots"]), data["spatial"]
    require(digest(data) == PLACEMENTS, "Different results from the marker-only replay")
    require(len(roots) == 29 and len(rows) == 50, "Unexpected target or pathway count")
    source = {(r["chrom"], r["start_bp"], r["end_bp"]): r for r in previous["all_73_dossiers"]
              if r["maf_band"] != "<3%"}
    for t in rows:
        original = source.pop((t["chrom"], t["start"], t["end"]))
        require(original["gene_annotation"]["overlapping_protein_coding"] == t["genes"], "Gene mismatch")
        require(original["marker_bps"] == t["markers"], "Marker mismatch")
        require(bool(t["location_mask"] & 1) == bool(t["genes"]), "Gene flag mismatch")
        require(t["novel"] == original["novel_vs_atlas"], "Catalog flag mismatch")
        d = original["bait_diagnostics"]
        require(t["ordinary"] == (d["centered_500kb_total_1240k_tv_le_p90"] and
                                  d["flank_1mb_arch_tv_le_p90"]), "Bait mismatch")
        for target, err, floor in zip(t["map_features"], t["max_difference"], [0.05, 2, 5], strict=True):
            require(err <= max(target*0.25, floor), "Unmatched control")
        totals = []
        for key, width in (("location", 2), ("path", len(roots))):
            hist = t[key+"_hist"]
            require(all(0 <= k < (1 << width) and n > 0 for k, n in hist), "Invalid mask histogram")
            totals.append(sum(n for k, n in hist))
        require(totals[0] >= totals[1], "Functional pool exceeds spatial pool")
    require(not source and spatial(rows, roots) == summary, "Spatial recount failed")
    binomial_check(rows, "location", 1, summary["all"]["gene"])
    binomial_check(rows, "location", 2, summary["all"]["exon"])
    for j, root in enumerate(roots):
        binomial_check(rows, "path", 1 << j, summary["pathways"]["tests"][root])


def check_temporal(data, previous):
    pins = data["pins"]
    for name in ("collection", "store_manifest", "panel_tsv", "panel_npz", "markers_snp", "merge_manifest"):
        require(pins[name] == previous["pins"][name], f"Catalog mismatch for {name}")
    require(pins["archaic_trajectories.json"] == TRAJECTORIES, "Wrong trajectory ledger")
    for name in ("archaic.json", "archaic_trajectories.json"):
        check_hash(HERE / name, pins[name])
    for name, expected in data["scripts"].items():
        require(name in {"audits/archaic_retention.py", "pattern_atlas/research/retention.py",
                         "pattern_atlas/models/retention.py"}, "Wrong analysis script")
        check_hash(HERE.parent / name, expected)
    require(set(data["serial"]["discovery"]) == {"21", "22"}, "Missing serial cross-check")
    require(set(data["serial"]["evaluation"]) == {"21", "22"}, "Missing serial evaluation")
    for name, wanted in data["serial"]["evaluation"].items():
        block = [(i, role, {key: pair[role][key] for key in ("genes", "path_mask", "all", "west")})
                 for i, pair in enumerate(data["pairs"]) for role in ("case", "control")
                 if pair[role]["chrom"] == int(name)]
        require(sha256(canonical_json(block).encode()).hexdigest() == wanted, "Serial link record differs")
    require(sum(data["site_halves"]) == data["cohorts"]["early"]["people"], "Half sizes disagree")
    taken = defaultdict(list)
    saved = json.loads(json.dumps(dict(pairs=data["pairs"], unmatched=data["unmatched"])))
    successes = [0, 0]
    evaluable = 0
    for pair in saved["pairs"]:
        x, y = pair["case"], pair["control"]
        require(pair["options"] > 0 and x["strict"], "Invalid matched pair")
        delta = [math.log(y["bp"]/x["bp"], 2)]
        for key, limit in zip(("cm", "density", "mean", "peak", "call", "ld", "african"),
                              (0.075, max(10, x["density"]*.3), .04, .06, .15, .15, .05)):
            delta.append((y[key]-x[key])/limit)
        require(max(map(abs, delta)) <= 1 and delta == pair["scaled_differences"], "Pair outside limits")
        checks = []
        for t in (x, y):
            overall = t["all"]
            for name in ("genes", "path_mask", "west", "all"):
                value = t.pop(name)
                if name in ("west", "all"):
                    require(len(value) == 2 and all((r["adjusted_r"] is None) == (r["n"] < 100)
                            and 0 <= r["sites"] <= r["joint"] <= r["n"] for r in value),
                            "Invalid link or missingness")
            if min(link["n"] for link in overall) >= 100:
                checks.append(all(r["adjusted_r"] >= .15 and r["joint"] >= 5 and r["sites"] >= 2
                                  for r in overall))
        if len(checks) == 2:
            evaluable += 1
            successes = [n+int(x) for n, x in zip(successes, checks)]
    for pair in saved["pairs"] + saved["unmatched"]:
        for role in ("case", "control"):
            if role not in pair:
                continue
            t = pair[role]
            a, b = t["start"], t["end"]
            require(a == min(t["markers"]) and b == max(t["markers"]) and len(set(t["markers"])) == 3
                    and b-a == t["bp"] <= 500000 and 0 <= t["cm"] <= .5 and t["priority"] >= 4
                    and .03 <= t["peak"] <= .5 and t["call"] >= .30, "Invalid nomination")
            taken[t["chrom"]].append((a, b))
    for spans in taken.values():
        spans.sort()
        require(all(b + 250000 <= c for (_, b), (c, _) in zip(spans, spans[1:])), "Interval reuse")
    require(digest(saved) == data["pre_evaluation_sha256"], "Matching changed after evaluation")
    result = data["summary"]["retention"]["primary"]
    require(evaluable == result["n"] and successes == [result["case"], result["control"]],
            "Recurrence count mismatch")
    require(data["summary"] == recount(data), "Paired contrasts or simulation failed replay")
    weights = [r["wins"]-r["losses"] for r in data["summary"]["retention"]["by_chromosome"].values()
               if r["wins"] != r["losses"]]
    totals = [sum(a*b for a, b in zip(signs, weights)) for signs in product((-1, 1), repeat=len(weights))]
    tail = sum(x >= sum(weights) for x in totals)
    require(abs(result["p"] - tail/len(totals)) < .03, "Simulated sign tail differs from enumeration")
    print(f"Exact grouped upper tail {tail}/{len(totals)}, "
          f"minimum attainable {totals.count(max(totals))}/{len(totals)}")


def check_discovery(data, path):
    """Optional archive replay with the numerical package. No individual records needed."""
    from pattern_atlas.models.retention import match_triples

    check_hash(path, data["discovery_archive"]["sha256"])
    require(path.stat().st_size == data["discovery_archive"]["bytes"], "Truncated discovery archive")
    with gzip.open(path, "rt") as handle:
        blocks = json.load(handle)
    require({str(b["chrom"]): b["counts"] for b in blocks} == data["counts"], "Discovery totals changed")
    require([r for b in blocks for r in b["intervals"]] == data["intervals"], "Placement pool changed")
    for b in blocks:
        ch = str(b["chrom"])
        if ch in data["serial"]["discovery"]:
            recorded = data["serial"]["discovery"][ch]
            require(sha256(canonical_json(b).encode()).hexdigest() == recorded, "Serial record differs")
    cases = [r for b in blocks for r in b["case"]]
    controls = [r for b in blocks for r in b["control"]]
    pairs, missing = match_triples(cases, controls)
    require(digest(dict(pairs=pairs, unmatched=missing)) == data["pre_evaluation_sha256"],
            "Failed to reproduce matching before evaluation")
    print(f"Rebuilt {len(pairs)} pairs and {len(missing)} unmatched cases from "
          f"{len(cases)} case and {len(controls)} comparison triples")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--placements-only", type=Path)
    options.add_argument("--discovery", type=Path)
    args = parser.parse_args()
    check_hash(HERE / "ARCHAIC_RETENTION_DESIGN.md", DESIGN)
    ledger = HERE / "archaic_trajectories.json"
    check_hash(ledger, TRAJECTORIES)
    previous = json.loads(ledger.read_text())
    if args.placements_only:
        check_map(json.loads(args.placements_only.read_text()), previous)
        print("Placement checks passed")
        return
    evidence = HERE / "archaic_retention.json"
    check_hash(evidence, EVIDENCE)
    data = json.loads(evidence.read_text())
    if args.discovery:
        check_discovery(data, args.discovery)
    check_map(dict(roots=data["roots"], intervals=data["intervals"], spatial=data["summary"]["spatial"]),
              previous)
    check_temporal(data, previous)
    print("Placement and paired recurrence checks passed")


if __name__ == "__main__":
    main()
