"""Check the compact Akbari results without loading either genotype panel."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULT = HERE / "akbari_branches.json"
TABLE = HERE / "akbari_branches.tsv"
RESULT_HASH = "66e8f027abe6d01317e7808a7e9114c2f077fbb6aecfbaf879d5e62a795a9e9a"
ARMS = ("observed", "shuffled")
TESTS = ("block", "competition")


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def check_partition(path, cohort):
    check(sha256(path.read_bytes()).hexdigest() == cohort["partition_sha256"], "Partition digest")
    with path.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    check(len({r["assay"] for r in rows}) == len(rows) == 9426, "Duplicate or missing assay")
    check(Counter(r["role"] for r in rows) == cohort["counts"], "Partition counts")
    groups = defaultdict(list)
    for r in rows:
        groups[r["component"]].append(r["role"])
    check(len(groups) == cohort["groups"], "Component count")
    usable = []
    for name, roles in groups.items():
        if roles[0] in ("excluded", "no_representative", "reserve"):
            check(len(set(roles)) == 1, "Split component")
        else:
            check(roles.count("test") == 1 and roles.count("group_member") == len(roles)-1, "Representatives")
        if roles[0] not in ("excluded", "no_representative"):
            usable.append(name)
    usable.sort(key=lambda name: sha256(("akbari-branch-reserve|" + name).encode()).digest())
    reserved = {k for k in groups if "reserve" in groups[k]}
    check(len(reserved) == cohort["reserve_groups"] and reserved == set(usable[:(len(usable)+3)//4]), "Reserve")
    test = sorted(r["assay"] for r in rows if r["role"] == "test")
    check(digest(test) == cohort["evaluation_sha256"], "Test representatives")


def check_record(r, n):
    pos = r["bp"]
    m = r["core"] + r["a"] + r["b"]
    check(len(pos) == len(set(pos)) == len(r["cols"]) == len(r["states"]) == m, "Marker counts")
    pairs = ",".join(f"{j}={s}" for j, s in zip(r["cols"], r["states"], strict=True))
    code = sha256(f"br|{r['chrom']}|{pairs}".encode()).hexdigest()[:20]
    check(r["id"] == "br_" + code and abs(r["replay_error"]) <= 1e-4, "Historical replay")
    for mask in ("block", "single"):
        targets = range(r["core"], m)
        for j, (target, hidden, predictor) in zip(targets, r["masks"][mask], strict=True):
            near = sorted(range(m), key=lambda k: (abs(pos[j]-pos[k]), pos[k]))[1]
            check(j == target and hidden == (near if mask == "block" else None), "Nonadjacent mask")
            check(predictor in range(m) and predictor not in (j, hidden), "Predictor leakage")
        for arm in ARMS:
            a = r[arm][mask]
            ps = [a["vs_single"]["p"]]
            for side in ("a", "b"):
                s = a[side]
                check(s["calls"] + s["missing"] + s["no_visible"] == n * r[side], "Call accounting")
                check(0 <= s["positives"] <= s["people"] <= a["scored_people"] <= n, "Person counts")
                check(s["people"] <= s["calls"] <= s["people"] * r[side], "Calls per person")
                check(20 <= s["strata"] <= r["strata"] and s["positives"] >= 20, "Insufficient support")
                ps.extend([s["vs_one"]["p"], s["vs_background"]["p"]])
            check(a["sufficient"] and a["p"] == max(ps), "Joint prediction test")
            check(0 <= a["single_fallback"] <= a["a"]["calls"] + a["b"]["calls"], "Fallback count")
    for arm in ARMS:
        c = r[arm]["competition"]
        check(sum(c[k] for k in ("a_only", "b_only", "joint", "neither")) == c["core"]
              <= c["complete"] <= n, "Core margins")
        check(0 <= c["expected"] <= c["joint"] + min(c["a_only"], c["b_only"]), "Joint expectation")
        check(c["sufficient"] and min(c["a_only"], c["b_only"]) >= 5, "Competition counts")
        check(c["p"] == max(c[k] for k in ("p_core_a", "p_core_b", "p_deficit")), "Joint competition test")
    for side in ("a", "b"):
        check(len({r[arm][mask][side]["missing"] for arm in ARMS for mask in ("block", "single")}) == 1,
              "Target missingness changed")


def intervals(rows):
    groups = []
    previous, end = None, 0
    for r in sorted(rows, key=lambda r: (r["chrom"], min(r["bp"]))):
        if previous != r["chrom"] or min(r["bp"]) > end:
            groups.append([])
            previous, end = r["chrom"], 0
        end = max(end, max(r["bp"]))
        groups[-1].append(r)
    return groups


def check_decisions(rows):
    for arm in ARMS:
        for test in TESTS:
            adjusted = 0.
            for i, entry in enumerate(sorted((r[arm][test] for r in rows), key=lambda t: t["p"])):
                adjusted = min(1., max(adjusted, (len(rows)-i)*entry["p"]))
                check(entry["holm"] == adjusted and entry["passed"] == (adjusted <= .025), "Holm decision")
                check(arm == "observed" or not entry["passed"], "Shuffled pass")
    def passes(r, test):
        return r["observed"][test]["passed"]

    regions = intervals(rows)
    for key, expected in zip(TESTS, ((4, 3), (17, 15)), strict=True):
        check((sum(passes(r, key) for r in rows),
               sum(any(passes(r, key) for r in group) for group in regions)) == expected, key)
    check(len(regions) == 27 and sum(r["coldspot"] for r in rows) == 6, "Survey intervals")
    check([r["id"] for r in rows if all(passes(r, key) for key in TESTS)] ==
          ["br_86420f3664e475c8b0f2"], "Same definition must pass both tests")


def table(rows):
    fields = ("id", "chrom", "start_bp", "end_bp", "coldspot", "core_markers", "a_markers", "b_markers",
              "people_scored", "calls", "a_vs_one_nats", "b_vs_one_nats", "a_vs_background_nats",
              "b_vs_background_nats", "vs_best_marker_nats", "prediction_holm", "prediction_pass",
              "complete", "core_signal", "a_only", "b_only", "neither", "joint", "expected_joint",
              "competition_holm", "competition_pass", "shuffle_prediction_holm", "shuffle_competition_holm")
    lines = ["\t".join(fields)]
    for r in sorted(rows, key=lambda z: (z["chrom"], min(z["bp"]), max(z["bp"]), z["id"])):
        b, c = (r["observed"][k] for k in TESTS)
        values = (r["id"], r["chrom"], min(r["bp"]), max(r["bp"]), int(r["coldspot"]), r["core"], r["a"], r["b"],
                  b["scored_people"], b["a"]["calls"] + b["b"]["calls"],
                  *(b[j][k]["nats"] for k in ("vs_one", "vs_background") for j in "ab"),
                  b["vs_single"]["nats"], b["holm"], int(b["passed"]),
                  *(c[k] for k in ("complete", "core", "a_only", "b_only", "neither", "joint", "expected", "holm")),
                  int(c["passed"]), *(r["shuffled"][k]["holm"] for k in TESTS))
        check(len(values) == len(fields), "Table columns")
        lines.append("\t".join(f"{v:.9g}" if isinstance(v, float) else str(v) for v in values))
    return "\n".join(lines) + "\n"


def verify(partition=None):
    raw = RESULT.read_bytes()
    check(sha256(raw).hexdigest() == RESULT_HASH, "Compact result digest")
    data = json.loads(raw)
    survey = (HERE / "mini_y_families.json").read_bytes()
    check(data["survey"] == sha256(survey).hexdigest(), "Survey digest")
    check(data["catalog"] == json.loads(survey)["inputs"] and data["ledger"] == json.loads(survey)["ledger"],
          "Discovery inputs")
    check(data["design"] == sha256((HERE / "AKBARI_BRANCHES_DESIGN.md").read_bytes()).hexdigest(), "Design")
    cohort = data["cohort"]
    check(cohort["counts"] == dict(test=4909, excluded=1011, reserve=2023, no_representative=3, group_member=1480)
          and cohort["reserve_groups"] == 1637, "Frozen sample")
    if partition is not None:
        check_partition(partition, cohort)
    rows = data["rows"]
    check(len(rows) == len({r["id"] for r in rows}) == 36 and not data["suspended"], "Definition set")
    for r in rows:
        check_record(r, cohort["counts"]["test"])
    check_decisions(rows)
    check(TABLE.read_bytes() == table(rows).encode(), "Decision table")
    # Serial digests precede adjustment across chromosomes.
    for chrom in (16, 18):
        subset = [r for r in rows if r["chrom"] == chrom]
        for r in subset:
            for arm in ARMS:
                for test in TESTS:
                    del r[arm][test]["holm"], r[arm][test]["passed"]
        check(subset and digest(subset) == data["serial"][str(chrom)], "Serial comparison")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partition", type=Path, help="Also verify the archived assay assignment table")
    args = parser.parse_args()
    verify(args.partition)
    print("Verified all 36 definitions, masks, call totals, both decisions, shuffled controls and serial digests.")
    if args.partition is not None:
        print("Verified all 9,426 assignments and the separate reserve of 1,637 groups.")
