"""Recompute the fixed comparisons from anonymized family and control records."""
from collections import defaultdict
import gzip

import numpy as np

from copies import METHODS
from records import require, rows, table
from score import REPEATS, SCENARIOS

LARGEST = "carpathian_migration"
CORE = METHODS[1:4]
ARCHIVES = ("availability", "historical", "calibration", "controls")
OUTPUTS = ("coverage", "comparisons", "confidence", "simulated", "decisions")


def number(value):
    return "." if value is None else float(value)


def read_archive(folder):
    return {name: rows(gzip.decompress((folder / (name + ".tsv.gz")).read_bytes()))
            for name in ARCHIVES}


def coverage(cases):
    cohorts = sorted({c["cohort"] for c in cases})
    output = []
    for label in ["all", "outside", *cohorts]:
        selected = [r for r in cases if label == "all" or r["cohort"] == label
                    or (label == "outside" and r["cohort"] != LARGEST)]
        supported = [r for r in selected if int(r["supported"])]
        totals = {field: sum(int(c[field]) for c in selected)
                  for field in ("gaps", "uncovered", "covered", "low_count", "rare", "n")}
        def distinct(field):
            return len({r[field] for r in supported})
        unique = [min(int(r["unique_a"]), int(r["unique_b"])) for r in selected]
        output.append(dict(scope=label, children=len(selected),
                           reference=selected[0]["reference"] if label in cohorts else ".",
                           **totals, complementary=sum(v > 0 for v in unique),
                           extra_coverage=sum(unique), supported=len(supported),
                           abstained=len(selected)-len(supported), families=distinct("family"),
                           groups=distinct("group"), scored=sum(int(r["n"]) for r in supported),
                           both=sum(int(r["both"]) for r in supported),
                           extra=sum(int(r["extra"]) for r in supported)))
    return output


def bootstrap(groups):
    """Resample groups, preserving the original per-child weighting inside each draw."""
    ids, index = np.unique(groups, return_inverse=True)
    rng = np.random.default_rng(90301)
    picked = rng.integers(len(ids), size=(4000, len(ids)))
    times = np.zeros_like(picked)
    np.add.at(times, (np.arange(len(picked))[:, None], picked), 1)
    return times[:, index]


def compare(cases, historical):
    comparisons = []
    for scope in ("all", "outside"):
        trial = [r for r in historical
                 if scope == "all" or cases[int(r["case"])]["cohort"] != LARGEST]
        groups = [cases[int(r["case"])]["group"] for r in trial]
        weights = bootstrap(groups) if trial and scope == "all" else None
        for method in METHODS[1:]:
            joint = np.array([float(r["joint"]) for r in trial])
            other = np.array([float(r[method]) for r in trial])
            gain = low = high = None
            if trial and other.mean() > 0:
                gain = 1-joint.mean()/other.mean()
                if weights is not None and np.all(weights @ other > 0):
                    sample = 1-(weights @ joint)/(weights @ other)
                    low, high = np.percentile(sample, [2.5, 97.5])
            comparisons.append(dict(scope=scope, method=method, children=len(trial),
                                    groups=len(set(groups)), n=sum(int(r["n"]) for r in trial),
                                    joint=number(joint.mean() if trial else None),
                                    other=number(other.mean() if trial else None),
                                    reduction=number(gain), low=number(low), high=number(high),
                                    improved=int((joint < other).sum()), worse=int((joint > other).sum()),
                                    tied=int((joint == other).sum())))
    return comparisons


def calibrate(data):
    grouped = defaultdict(list)
    for r in data:
        grouped[r["method"], int(r["lower"])].append(r)
    result = []
    for method in METHODS:
        for lower in (50, 60, 70, 80, 90):
            current = grouped[method, lower]
            n = sum(int(r["n"]) for r in current)
            result.append(dict(method=method, lower=lower, n=n,
                               predicted=number(sum(float(r["expected"]) for r in current)/n if n else None),
                               observed=number(sum(float(r["correct"]) for r in current)/n if n else None)))
    return result


def simulated(controls):
    output = []
    for scenario in SCENARIOS:
        data = [r for r in controls if r["scenario"] == scenario]
        def mean(field):
            return number(np.mean([float(r[field]) for r in data]) if data else None)
        preference = [np.sign(float(r["star"])-float(r["triangle"])) for r in data]
        for prefix in ("", "tx_"):
            output.append(dict(scenario=scenario, endpoint="transmission" if prefix else "draw",
                               trials=len(data), n=sum(int(r["n"]) for r in data),
                               **{key: mean(prefix+key) for key in METHODS},
                               true_mass=mean("true_mass"), star=mean("star"), triangle=mean("triangle"),
                               prefer_star=preference.count(1), prefer_triangle=preference.count(-1),
                               tied=preference.count(0)))
    return output


def decide(observed, sims):
    decisions = []
    for method in CORE:
        all_cases, outside = [r for r in observed if r["method"] == method]
        enough = (all_cases["children"] >= 60 and all_cases["groups"] >= 12
                  and outside["children"] >= 10 and all_cases["low"] != "."
                  and outside["reduction"] != ".")
        result = "unresolved"
        if enough:
            passed = (float(all_cases["reduction"]) >= .01 and float(all_cases["low"]) > 0
                      and float(outside["reduction"]) > 0)
            result = "pass" if passed else "short"
        decisions.append(dict(test="historical", comparison=method, reduction=all_cases["reduction"],
                              low=all_cases["low"], outside=outside["reduction"], result=result))

    for r in sims:
        k = (r["scenario"], r["endpoint"])
        if k not in (("star", "transmission"), ("triangle", "transmission"), ("none", "draw")):
            continue
        reduction = None
        result = "unresolved"
        if r["trials"] and float(r["population"]) > 0:
            reduction = 1 - float(r["joint"])/float(r["population"])
            ok = reduction >= -.01 if r["scenario"] == "none" else reduction > 0
            result = "pass" if ok else "short"
        decisions.append(dict(test=r["endpoint"], comparison=r["scenario"],
                              reduction=number(reduction), low=".", outside=".", result=result))
    return decisions


def validate(records):
    cases = records["availability"]
    require([int(r["case"]) for r in cases] == list(range(83)), "Family inventory")
    supported = {}
    for i, r in enumerate(cases):
        n = int(r["n"])
        require(int(r["gaps"]) == int(r["uncovered"]) + int(r["covered"])
                and int(r["covered"]) == n + int(r["rare"]) + int(r["low_count"]), "Mask counts")
        ok = min(n, int(r["left"]), int(r["right"])) >= 20
        require(int(r["supported"]) == int(ok), "Eligibility threshold")
        if ok:
            supported[i] = n
    require(sum(int(r["covered"]) for r in cases) == 8469, "Gap coverage")
    for name in ("historical", "controls"):
        schedule = [(i, "historical", 0, n) for i, n in supported.items()]
        if name == "controls":
            schedule = [(i, s, j, n) for i, n in supported.items()
                        for s in SCENARIOS for j in range(REPEATS)]
        actual = [(int(r["case"]), r["scenario"], int(r["replicate"]), int(r["n"]))
                  for r in records[name]]
        require(schedule == actual, f"Unexpected {name} schedule")
        fields = list(METHODS)
        if name == "controls":
            fields += ["tx_"+k for k in METHODS] + ["true_mass", "star", "triangle"]
        require(all(0 <= float(r[k]) <= 1 for r in records[name] for k in fields), "Score range")
    bins = records["calibration"]
    require([(int(r["case"]), r["method"], int(r["lower"])) for r in bins]
            == [(i, k, v) for i in supported for k in METHODS for v in range(50, 100, 10)],
            "Confidence bins")
    for start in range(0, len(bins), 5):
        batch = bins[start:start+5]
        require(sum(int(r["n"]) for r in batch) == supported[int(batch[0]["case"])], "Calibration n")


def write(source, out):
    data = read_archive(source)
    validate(data)
    comparisons = compare(data["availability"], data["historical"])
    sims = simulated(data["controls"])
    reports = (coverage(data["availability"]), comparisons, calibrate(data["calibration"]),
               sims, decide(comparisons, sims))
    for name, body in zip(OUTPUTS, reports, strict=True):
        # Round for display only, after the threshold comparisons.
        printable = [{k: format(v, ".10g") if isinstance(v, float) else v
                      for k, v in row.items()} for row in body]
        (out / (name + ".tsv")).write_bytes(table(printable))
