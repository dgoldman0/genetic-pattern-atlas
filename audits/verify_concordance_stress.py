"""Verify paired simulation ledgers and recount decisions without numerical packages."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import random
from statistics import mean

from pattern_atlas import canonical_json

AUDITS = Path(__file__).resolve().parent
REPORT = AUDITS / "concordance_stress.json"
NULLS = ("population", "replacement")


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def interval(k, n):
    """Wilson 95% limits conditional on the simulated design."""
    if not n:
        return None
    z = 1.95996398454
    p = k / n
    d = 1 + z*z/n
    a = (p + z*z/(2*n)) / d
    b = z * math.sqrt((p*(1-p) + z*z/(4*n))/n) / d
    return [round(max(0., a-b), 6), round(min(1., a+b), 6)]


def paired_decision(known, current, false_calls):
    n = len(known)
    differences = [int(k)-int(c) for k, c in zip(known, current, strict=True)]
    rng = random.Random(238764)
    samples = sorted(sum(rng.choices(differences, k=n)) for _ in range(9999))
    lower, upper = samples[249]/n, samples[-250]/n
    if any(v > .05*n for v in false_calls):
        decision = "withhold_for_false_transfers"
    elif sum(differences) >= .10*n and lower > 0:
        decision = "material_loss"
    elif sum(known) < .80*n:
        decision = "inconclusive_ideal_recovery"
    else:
        decision = "material_loss_not_established"
    return dict(n=n, known=sum(known), current=sum(current),
                known_interval=interval(sum(known), n), current_interval=interval(sum(current), n),
                only_known=differences.count(1), only_current=differences.count(-1),
                difference=mean(differences), paired_interval=[lower, upper], decision=decision)


def structure(data):
    nodes = set()
    for t, groups in enumerate(data["groups"]):
        for group in groups:
            check(len(group) >= 4 and sorted(set(group)) == group and set(group) <= set(range(12)),
                  "Invalid module membership")
            key = (t, tuple(group))
            check(key not in nodes, "Repeated module")
            nodes.add(key)
    check(len(data["groups"]) == 5, "Wrong horizon count")
    events = set()
    for kind, t, src, u, dst in data["events"]:
        check(kind in ("continuation", "branching", "fusion", "reassembly"), "Unknown event")
        check(len(src) == (2 if kind == "fusion" else 1) and len(dst) == (2 if kind == "branching" else 1),
              "Wrong event arity")
        check(u-t == (2 if kind == "reassembly" else 1), "Wrong event date")
        for time, endpoints in ((t, src), (u, dst)):
            check(all((time, tuple(g)) in nodes for g in endpoints), "Missing endpoint")
        events.add((kind, t, tuple(map(tuple, src)), u, tuple(map(tuple, dst))))
    check(len(events) == len(data["events"]), "Duplicate events")
    return nodes, events


def recount_cell(entries):
    """Distinguish any repeat from the planted pairing. Never collapse a missing test to absence."""
    counts = Counter()
    fixed = []
    answers = []
    for data, (true_nodes, true_events) in entries:
        q = data["q"]
        d, e = q["early"], q["late"]
        check(d in range(-3, 3) and e in range(-3, 3), "Invalid nomination")
        check(0 <= q["controls"] <= 16 and bool(q["controls"]) == (q["shuffled"] is not None),
              "Invalid control count")
        check((q["chosen"] is not None) == (d >= 0 and e >= -1), "Invalid selection")
        check((q["p"] is not None) == (q["chosen"] is not None and q["sites"] >= 30), "Invalid site test")
        transferred = q["p"] is not None and q["p"] <= .01 and q["controls"] > 0 and (
            q["chosen"] > max(0, q["shuffled"]))
        check(transferred == q["transfer"], "Incorrect transfer decision")
        if q["fixed"] is not None:
            fixed.append(q["fixed"])
        if d == 0 and e >= -1:
            check(q["fixed"] == q["chosen"], "Planted-pair score mismatch")
        counts["nominated"] += d >= 0
        counts["early_target"] += d == 0
        counts["early_inadequate"] += d < -1
        counts["early_close"] += d == -1
        counts["late_inadequate"] += d >= 0 and e < -1
        counts["late_close"] += d >= 0 and e == -1
        counts["disagree"] += d >= 0 and e >= 0 and e != d
        counts["repeat"] += d == e >= 0
        counts["target_repeat"] += d == e == 0
        counts["site_pass"] += transferred
        counts["no_control"] += not q["controls"]
        counts["any_success"] += d == e >= 0 and transferred
        answers.append(d == e == 0 and transferred)
        nodes, events = structure(data)
        counts["any_group"] += bool(nodes)
        counts["any_correct_group"] += bool(nodes & true_nodes)
        counts["exact_history"] += nodes == true_nodes and events == true_events
        counts["no_events"] += not events
        for label, proposed, target in (("nodes", nodes, true_nodes), ("events", events, true_events)):
            counts[label+"_correct"] += len(proposed & target)
            counts[label+"_missed"] += len(target - proposed)
            counts[label+"_extra"] += len(proposed - target)
        for kind in ("branching", "fusion", "reassembly"):
            counts[kind+"_correct"] += sum(e[0] == kind for e in events & true_events)
            counts[kind+"_extra"] += sum(e[0] == kind for e in events - true_events)
    n = len(entries)
    return dict(counts, target_success=sum(answers), fixed_n=len(fixed),
                fixed_gain=round(mean(fixed), 8) if fixed else None,
                target_interval=interval(sum(answers), n)), answers


def recount(folder):
    meta = json.loads((folder / "inputs.json").read_bytes())
    ledger = folder / "trials.jsonl.gz"
    check(sha256(ledger.read_bytes()).hexdigest() == meta["ledger_sha256"], "Trial digest mismatch")
    check(sha256((AUDITS / "CONCORDANCE_STRESS_DESIGN.md").read_bytes()).hexdigest() ==
          meta["inputs"]["design_sha256"], "Study design changed")
    reference = json.loads((AUDITS / "concordance.json").read_bytes())["pins"]
    check(all(meta["inputs"]["pins"][k] == reference[k] for k in (
        "collection", "markers_snp", "merge_manifest", "panel_npz", "panel_tsv", "store_manifest")),
          "Wrong input pins")
    cases, levels, modes = (meta[k] for k in ("cases", "levels", "modes"))
    check(len(set(cases)) == 13 and len(set(levels)) == len(set(modes)) == 6, "Incomplete simulation plan")
    n = meta["replicates"]
    check({"calibration": 16, "evaluation": 128}.get(meta["stage"]) == n, "Unexpected seed count")
    cells = defaultdict(list)
    parity = defaultdict(list)
    changed = []
    source = defaultdict(list)
    with gzip.open(ledger, "rt") as stream:
        for seed in range(n):
            assignment = None
            for case in cases:
                row = json.loads(next(stream))
                check((row["case"], row["replicate"]) == (case, seed), "Missing or misordered trial")
                check(row["bank"] == (0 if n == 16 else 1 + seed % 4), "Incorrect split")
                order = row["assignment"]
                check(sorted(order) == list(range(12)) and (assignment is None or order == assignment),
                      "Unpaired loci")
                assignment = order
                if case == "replacement":
                    changed.append((row["changed_horizon"], row["changed_period"]))
                if case in NULLS:
                    source[case].append(row["source"])
                target = structure(row["truth"])
                check((case in NULLS) == (not target[0]), "Missing simulated nodes")
                check(set(row["levels"]) == set(levels), "Missing observation regime")
                for level in levels:
                    block = row["levels"][level]
                    check(set(block["results"]) == set(modes), "Missing method")
                    if case == "refuge":
                        check(block["sizes"][2] == [0,0], "Refuge visible")
                    elif level != "biased":
                        check(list(map(sum, zip(*block["sizes"]))) == [8273,1853], "Invalid family counts")
                    if case == "parity":
                        parity[level].append(block["parity"])
                    for mode, data in block["results"].items():
                        cells[case, level, mode].append((data, target))
        check(not stream.readline(), "Unexpected extra trial")

    results = {}
    paired = {}
    for case in cases:
        results[case] = {}
        for level in levels:
            stats, success = {}, {}
            for mode in modes:
                stats[mode], success[mode] = recount_cell(cells[case, level, mode])
            baseline = success["current"]
            for mode in modes:
                stats[mode]["only_this"] = sum(a and not b for a,b in zip(success[mode], baseline))
                stats[mode]["only_current"] = sum(b and not a for a,b in zip(success[mode], baseline))
            results[case][level] = stats
            if (case, level) == ("moderate", "dated"):
                paired = success
    controls = {case: {m: results[case]["dated"][m]["any_success"] for m in modes} for case in NULLS}
    decision = paired_decision(paired["known"], paired["current"],
                               [x[k] for x in controls.values() for k in ("known", "current")])
    def averages(rows):
        return [round(mean(col), 7) for col in zip(*rows)]
    return dict(meta, primary=decision, controls=controls, comparison=results,
                mean_date_changes=averages(changed),
                mean_source={k:averages(v) for k,v in source.items()},
                mean_parity={k:averages(v) for k,v in parity.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    result = recount(args.folder)
    report = canonical_json(result)+"\n"
    if args.write:
        with args.write.open("x") as f:
            f.write(report)
    else:
        check(report.encode() == REPORT.read_bytes(), "Summary mismatch")
    print(canonical_json({"verified": result["replicates"] * len(result["cases"]),
                          "stage": result["stage"], "primary": result["primary"]}))
