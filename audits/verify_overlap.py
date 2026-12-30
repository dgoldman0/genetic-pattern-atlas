"""Recount period decisions, error controls, endpoints and paired gains without genomes."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from pattern_atlas import canonical_json
from pattern_atlas.models import overlap
from pattern_atlas.research import overlap as plan

ROOT = Path(__file__).parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def inspect_trial(trial):
    """Check the chosen comparisons and independently rebuild all maximal cliques."""
    choice = trial["choice"]
    require(0 <= trial["eligible"] <= 41580, "Invalid discovery count")
    if choice is not None:
        require(trial["eligible"] and len(choice) == len(set(choice)) == 6 and
                set(choice) <= set(range(12)) and choice[2:4] < choice[4:] and
                all(choice[i] < choice[i+1] for i in (0, 2, 4)), "Invalid nomination")
    for z, passed, limit in zip(trial["scores"], trial["passed"], (3000000, 1500000), strict=True):
        require(len(z) == 66 and all(x is None or type(x) is int for x in z), "Invalid scores")
        # Pass flags use unrounded values, so an equality could lie on either side.
        require(sorted(set(passed)) == passed and
                {i for i, x in enumerate(z) if x is not None and x > limit} <= set(passed) <=
                {i for i, x in enumerate(z) if x is not None and x >= limit}, "Invalid edge flags")
    require(overlap.evaluate(trial["scores"], choice) == (trial["score"], trial["reason"]),
            "Invalid joint score")
    edges = set(trial["passed"][0]).intersection(trial["passed"][1])
    neighbors = [set() for _ in range(12)]
    for i in edges:
        x, y = overlap.PAIRS[i]
        neighbors[x].add(y)
        neighbors[y].add(x)

    def extend(group, available):
        if len(group)+len(available) < 4:
            return
        if len(group) >= 4 and not set.intersection(*(neighbors[i] for i in group)):
            yield group
        for i in sorted(available):
            yield from extend(group+(i,), {j for j in available & neighbors[i] if j > i})

    return tuple(extend((), set(range(12))))


def events(graph, groups):
    require(tuple(tuple(map(tuple, gs)) for gs in graph["groups"]) == groups, "Group mismatch")
    found = set()
    for kind, t, left, u, right in graph["events"]:
        a, b = tuple(map(tuple, left)), tuple(map(tuple, right))
        require(0 <= t < u < 5 and set(a) <= set(groups[t]) and set(b) <= set(groups[u]),
                "Missing event endpoint")
        expected = {"fusion": (2,1,1), "branching": (1,2,1), "continuation": (1,1,1),
                    "reassembly": (1,1,2)}
        require((len(a), len(b), u-t) == expected.get(kind), "Invalid arity or time")
        if kind in plan.DIRECTIONS:
            (whole,), (p, q) = (a, b) if kind == "branching" else (b, a)
            require(p < q and set(p) & set(q) and set(p) | set(q) == set(whole), "Invalid partition")
        elif kind == "continuation":
            require(len(set(a[0]) & set(b[0])) >= 3, "Missing shared members")
        else:
            require(a == b and a[0] not in groups[t+1], "Invalid recurrence")
        found.add((kind, t, a, u, b))
    require(len(found) == len(graph["events"]), "Duplicate event")
    return found


def target(direction, assignment):
    """Rebuild the known graph independently from the assignment and the event direction."""
    whole = (tuple(sorted(assignment[:6])),)
    both = overlap.proposals(assignment[:6])
    groups = tuple(whole if (t < 2) == (direction == "branching") else both for t in range(5))
    links = {(direction, 1, groups[1], 2, groups[2])}
    for t in (0, 2, 3):
        for g in groups[t]:
            links.add(("continuation", t, (g,), t+1, (g,)))
    return groups, links


def diagnostics(trial, assignment, counter):
    """Partition the original eleven requirements by link class and first failing check."""
    d, h = trial["scores"]
    a, b = map(set, trial["passed"])
    links = overlap.pair_indices(assignment[:6])[:11]
    for k, idx in enumerate(links):
        label = "core" if k == 0 else "private" if k < 3 else "attachment"
        state = ("discovery_support" if d[idx] is None else "discovery_score" if idx not in a else
                 "held_support" if h[idx] is None else "held_score" if idx not in b else "pass")
        counter[label+"_"+state] += 1
        counter[label+"_held_pass"] += idx in b
    counter["discovery_all"] += set(links) <= a
    counter["held_all"] += set(links) <= b
    counter["both_all"] += set(links) <= a & b


def has_overlap(groups):
    return any(len(a) == len(b) == 4 and len(set(a) & set(b)) == 2
               for parts in groups for a, b in combinations(parts, 2))


def assess_separation(block, case, assignment, threshold, counts):
    """Keep every original event. Score the two levels of support as annotations."""
    trials = block["trials"]
    passed = [overlap.separated(r, threshold) for r in trials]
    require(block["separated"] == passed, "Incorrect separation decision")
    direction = case.split("_")[0]
    positive = direction in plan.DIRECTIONS
    truth, expected = target(direction, assignment) if positive else (((),)*5, set())
    t = 2 if direction == "branching" else 1
    calls = {i: overlap.proposals(r["choice"]) for i, r in enumerate(trials)
             if r["score"] is not None and r["score"] > threshold}
    strict = {i: value for i, value in calls.items() if passed[i]}
    counts["retained"] += len(strict)
    counts["removed"] += len(calls)-len(strict)
    counts["strict_wrong"] += any(truth[i] != groups for i, groups in strict.items())
    for name, items in (("initial", calls), ("strict", strict)):
        if positive:
            counts[name+"_recovery"] += items.get(t) == truth[t]
            counts[name+"_incorrect_boundary"] += t in items and items[t] != truth[t]
        correct = extra = 0
        for kind, s, a, u, b in block["joint"]["events"]:
            if kind not in plan.DIRECTIONS:
                continue
            left, right = tuple(map(tuple, a)), tuple(map(tuple, b))
            period, endpoints = (u, right) if kind == "branching" else (s, left)
            if items.get(period) != endpoints:
                continue
            if (kind, s, left, u, right) in expected:
                correct += 1
            else:
                extra += 1
        counts[name+"_supported_event"] += correct
        counts[name+"_supported_extra"] += extra
        counts[name+"_histories_with_extra"] += extra > 0
    return int(bool(calls))-int(bool(strict))


def assess(block, case, assignment, threshold, counts):
    trials = block["trials"]
    require(len(trials) == 5 and len(block["sizes"]) == 5, "Wrong period count")
    original = tuple(inspect_trial(r) for r in trials)
    baseline = events(block["original"], original)
    if threshold is None:
        require("joint" not in block, "Premature decision")
        return max([0.] + [r["score"] for r in trials if r["score"] is not None])
    joint = tuple(overlap.supplement(g, r, threshold) for g, r in zip(original, trials, strict=True))
    enhanced = events(block["joint"], joint)
    accepted = {t: overlap.proposals(r["choice"]) for t, r in enumerate(trials)
                if r["score"] is not None and r["score"] > threshold}
    counts["accepted"] += len(accepted)
    counts["histories_with_call"] += bool(accepted)
    counts["no_nomination"] += sum(r["choice"] is None for r in trials)
    counts["unsupported_replication"] += sum(r["reason"] == "unsupported" for r in trials)
    counts["rejected"] += sum(r["choice"] is not None for r in trials)-len(accepted)
    methods = (("original", original, baseline), ("joint", joint, enhanced))
    for method, group, links in methods:
        counts[method+"_any_overlap"] += has_overlap(group)
        counts[method+"_any_split_or_fusion"] += any(e[0] in plan.DIRECTIONS for e in links)
    direction = case.split("_")[0]
    if direction not in plan.DIRECTIONS:
        counts["wrong_histories"] += bool(accepted)
        return
    truth, expected = target(direction, assignment)
    t = 2 if direction == "branching" else 1
    wrong = [i for i, proposal in accepted.items() if truth[i] != proposal]
    counts["wrong_histories"] += bool(wrong)
    counts["wrong_periods"] += len(wrong)
    counts["wrong_single"] += sum(len(truth[i]) == 1 for i in wrong)
    counts["wrong_overlap"] += sum(len(truth[i]) == 2 for i in wrong)
    trial = trials[t]
    diagnostics(trial, assignment, counts)
    nominated = overlap.proposals(trial["choice"])
    counts["boundary_nominated"] += bool(nominated)
    counts["boundary_correct_nomination"] += nominated == truth[t]
    counts["boundary_accepted"] += t in accepted
    counts["boundary_correct_call"] += accepted.get(t) == truth[t]
    if nominated == truth[t] and t not in accepted:
        counts["rejected_correct_"+trial["reason"]] += 1
    for method, groups, links in methods:
        counts[method+"_boundary"] += groups[t] == truth[t]
        counts[method+"_single"] += groups[3-t] == truth[3-t]
        counts[method+"_event"] += (direction, 1, truth[1], 2, truth[2]) in links
        counts[method+"_extra_events"] += len(links-expected)
        counts[method+"_extra_complex"] += sum(e[0] in plan.DIRECTIONS for e in links-expected)
        counts[method+"_missed_events"] += len(expected-links)
        counts[method+"_exact"] += groups == truth and links == expected
        counts[method+"_extra_nodes"] += sum(len(set(g)-set(k)) for g, k in zip(groups, truth))
    gain = int(joint[t] == truth[t])-int(original[t] == truth[t])
    counts["gained"] += gain > 0
    counts["lost"] += gain < 0
    return gain


def recount(folder, calibration=None):
    meta = json.loads((folder/"inputs.json").read_bytes())
    stage, n = meta["stage"], meta["replicates"]
    require(n == plan.COUNTS[stage], "Wrong seed count")
    cases = {"calibration": plan.CONTROLS, "evaluation": plan.EVALUATION, "separation": plan.SEPARATION}[stage]
    if stage == "separation":
        require(meta["followup_design_sha256"] == sha256((ROOT/"SEPARATION_DESIGN.md").read_bytes()).hexdigest(),
                "Separation design mismatch")
    require(tuple(meta["cases"]) == cases, "Wrong case list")
    expected = json.loads((ROOT/"concordance_stress.json").read_bytes())["inputs"]
    expected["design_sha256"] = sha256((ROOT/"OVERLAP_DESIGN.md").read_bytes()).hexdigest()
    require(meta["inputs"] == expected, "Inputs differ from the pinned design, panel or toolkit")
    ledger = folder/"trials.jsonl.gz"
    require(sha256(ledger.read_bytes()).hexdigest() == meta["ledger_sha256"], "Trial digest mismatch")
    threshold = meta["threshold"]
    if stage == "calibration":
        require(threshold is None and meta["calibration_sha256"] is None, "Unexpected cutoff")
    else:
        raw = (calibration or folder.parent/"calibration"/"summary.json").read_bytes()
        cal = json.loads(raw)
        require(sha256(raw).hexdigest() == meta["calibration_sha256"] == plan.CALIBRATION_SHA256
                and cal["stage"] == "calibration"
                and cal["inputs"] == expected and threshold == cal["cutoff"], "Wrong calibration")
    maxima = defaultdict(list)
    results = {case: {level: Counter() for level in plan.levels(case, stage)} for case in cases}
    pairs = []
    differences = []
    with gzip.open(ledger, "rt") as stream:
        for seed in range(n):
            assignment = None
            gains = {}
            for case in cases:
                row = json.loads(next(stream))
                require((row["case"], row["replicate"]) == (case, seed), "Wrong paired trial order")
                require(row["bank"] == (0 if stage == "calibration" else 1+seed%4), "Wrong bank")
                if assignment is None:
                    assignment = row["assignment"]
                require(sorted(assignment) == list(range(12)) and row["assignment"] == assignment,
                        "Assignment mismatch")
                require(set(row["results"]) == set(plan.levels(case, stage)), "Missing observation regime")
                for level, block in row["results"].items():
                    sizes = block["sizes"]
                    if level in ("dated", "biased"):
                        for observed, full in zip(sizes, zip(*expected["horizon_counts"]), strict=True):
                            require(all(0 <= a <= b and (level == "biased" or a == b)
                                        for a,b in zip(observed, full, strict=True)), "Family count changed")
                    else:
                        require(list(map(sum, zip(*sizes))) == [8273, 1853], "Incomplete family census")
                    gain = assess(block, case, assignment, threshold, results[case][level])
                    if stage == "calibration":
                        maxima[case].append(gain)
                    elif stage == "separation":
                        difference = assess_separation(block, case, assignment, threshold, results[case][level])
                        if case == "graded":
                            differences.append(difference)
                    elif case in plan.DIRECTIONS and level == "dated":
                        gains[case] = gain
            if stage == "evaluation":
                pairs.append(tuple(gains[k] for k in plan.DIRECTIONS))
        require(not stream.readline(), "Unexpected additional trials")
    if stage == "calibration":
        cutoff, second = plan.cutoff(maxima)
        return dict(meta, cutoff=cutoff, second=second, maxima=maxima)
    errors = {k: results[k]["dated"]["wrong_histories"] for k in (*plan.CONTROLS, "graded", *plan.DIRECTIONS)}
    for case, cells in results.items():
        for counts in cells.values():
            require(counts["accepted"]+counts["rejected"]+counts["no_nomination"] == n*5, "Lost period")
            if stage == "separation":
                for k in ("initial_recovery", "strict_recovery", "strict_wrong", "wrong_histories",
                          "initial_supported_event", "strict_supported_event"):
                    if k in counts:
                        counts[k+"_interval"] = plan.interval(counts[k], n)
            if case.split("_")[0] in plan.DIRECTIONS:
                for method in ("original", "joint"):
                    for field in ("boundary", "event", "exact"):
                        k = method+"_"+field
                        counts[k+"_interval"] = plan.interval(counts[k], n)
    if stage == "separation":
        wrong = {k: results[k]["dated"]["strict_wrong"] for k in errors}
        recovered = {k: results[k]["dated"]["strict_recovery"] for k in plan.DIRECTIONS}
        return dict(meta, primary=plan.separation_decision(differences, wrong, recovered), results=results)
    return dict(meta, primary=plan.decision(pairs, errors), results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--calibration", type=Path)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    summary = recount(args.folder, args.calibration)
    raw = (canonical_json(summary)+"\n").encode()
    if summary["stage"] == "calibration":
        require(sha256(raw).hexdigest() == plan.CALIBRATION_SHA256, "Calibration differs from frozen result")
    if args.write:
        with args.write.open("xb") as stream:
            stream.write(raw)
    else:
        require(raw == (args.folder/"summary.json").read_bytes(), "Summary mismatch")
        if summary["stage"] != "calibration":
            name = "overlap.json" if summary["stage"] == "evaluation" else "separation.json"
            require(raw == (ROOT/name).read_bytes(), "Recorded summary mismatch")
    print(summary["stage"], summary["replicates"], "verified", sha256(raw).hexdigest())
