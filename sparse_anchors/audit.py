"""Verify the paired archived searches, recount the decisions and reproduce the reports."""
from collections import Counter
from itertools import zip_longest
from pathlib import Path
import math
import tempfile

import analysis
import panel
from trials import ROOT, digest, model, read_rows, seal, tasks, COVERAGES
from verify import independently_count, require  # benchmark/verify.py

FREEZE = "0ba5cf6742624dc79b41ab566a8f6b44e1a36c16fa9b42702608f8a476ea166f"
TEST = "2d198f9a49f97fb32458dff244c92bd31cf7d86f6db5fada8a3cf2030fb26371"
EVIDENCE = ROOT / "evidence"


def check_inputs():
    panel.reader()
    for line in (ROOT / "checksums.sha256").read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        require(digest(ROOT / name) == expected, name)
    fit, test, data = (EVIDENCE / key for key in ("fit", "test", "panel"))
    require(digest(fit / "freeze.tsv") == FREEZE, "calibration hash")
    require(digest(test / "searches.tsv.gz") == TEST, "test hash")
    require(list(read_rows(test / "binding.tsv")) == [dict(calibration=FREEZE, test=TEST)],
            "wrong calibration binding")
    require(list(read_rows(fit / "freeze.tsv")) == seal(fit, data, "3.11.18", "2.4.6"),
            "calibration seal")
    windows = list(read_rows(data / "windows.tsv"))
    identities = {(r["pop"], int(r["window"])) for r in windows}
    require(len(windows) == 54 and identities == {
        (p, w) for p in ("JPT", "TSI", "CHB", "FIN", "GIH", "LWK") for w in range(9)},
        "window inventory")
    require(all(int(r["donors"]) >= 54 and int(r["reference"]) == 40 for r in windows),
            "reference or donor counts")
    return {(r["pop"], int(r["window"])): int(r["markers"]) for r in windows}


def check_rows(rows, test, windows):
    expected = ((*task, pct) for task in tasks(test) for pct in COVERAGES)
    require(len(rows) == (57600 if test else 19200), "view total")
    observed, possible = Counter(), Counter()
    for r, key in zip_longest(rows, expected):
        require(r is not None and key is not None, "incomplete trial inventory")
        p, size, rep, pct = key
        require(key == (r["pop"], int(r["size"]), int(r["rep"]), int(r["anchor_pct"])),
                "trial identity")
        scenario = ("full", "absent", "full", "broken")[rep % 4]
        require(r["scenario"] == scenario, "scenario")
        window = int(r["window"])
        markers = windows[p, window]
        first, second = int(r["first"]), int(r["second"])
        gap, rare, loss = [int(r[metric + "_sites"]) for metric in ("gap", "rare", "loss")]
        require(0 <= gap <= loss <= markers and 0 <= rare <= loss and loss > 0, "mask count")
        fixed = (window, loss, rare, r["frequency_loss"], r["frequency_rare"])
        if pct == 10:
            shared, a, b, missing = fixed, 0, 0, loss
        require(shared == fixed and a <= first <= markers and b <= second <= markers
                and gap <= missing, "views disagree on masks or held-out truth")
        a, b, missing = first, second, gap
        observed[pct] += first + second
        possible[pct] += 2 * markers
        allowed = {"abstain", "opposite", "partial", "background"}
        if scenario == "full":
            allowed.add("true")
        if scenario == "broken":
            allowed.add("one_anchor")
        for method in model.SEARCH:
            score, label = r[method + "_score"], r[method + "_label"]
            require(label in allowed and (label == "abstain") == (score == "."), "outcome")
            require(score == "." or math.isfinite(float(score)), "nonfinite score")
        for subset in ("loss", "gap", "rare"):
            active = scenario == "full" and int(r[subset + "_sites"]) > 0
            for method in model.PREDICT:
                error = r[method + "_" + subset]
                require((0 <= float(error) <= 1) if active else error == ".", "missing loss")
    print(len(rows), "views. Observed starting marker percentages",
          [round(100*observed[c]/possible[c], 3) for c in COVERAGES])


def calibration(windows):
    data = list(read_rows(EVIDENCE / "fit/searches.tsv.gz"))
    check_rows(data, False, windows)
    limits = {}
    cuts = list(read_rows(EVIDENCE / "fit/cutoffs.tsv"))
    for pct in COVERAGES:
        rows = [r for r in data if int(r["anchor_pct"]) == pct]
        for m in model.SEARCH:
            limit, n, good = independently_count(rows, m, True)
            row = dict(anchor_pct=str(pct), method=m, threshold=limit,
                       calls=str(n), correct=str(good), wrong=str(n-good))
            require(row in cuts, f"calibration {pct} {m}")
            limits[str(pct), m] = float(limit) if limit != "." else math.inf
    require(len(cuts) == len(limits) == 40, "cutoff inventory")
    return limits


def recount(windows, cut):
    rows = list(read_rows(EVIDENCE / "test/searches.tsv.gz"))
    check_rows(rows, True, windows)
    primary = [r for r in rows if r["size"] in {"5", "10"} and r["anchor_pct"] != "65"]
    require(Counter(r["scenario"] for r in primary) ==
            Counter(full=14400, absent=7200, broken=7200), "primary controls")
    hits, wrong = {}, {}
    for method in model.SEARCH:
        hits[method], wrong[method] = set(), set()
        for i, r in enumerate(primary):
            value = r[method + "_score"]
            if value != "." and float(value) >= cut[r["anchor_pct"], method]:
                target = hits if r[method + "_label"] == "true" else wrong
                target[method].add(i)
    for r in read_rows(ROOT / "outputs/performance.tsv"):
        if r["group"] != "primary":
            continue
        m = r["method"]
        n, bad = len(hits[m]), len(wrong[m])
        require((n, bad, len(primary)-n-bad) ==
                tuple(int(r[key]) for key in ("correct", "wrong", "abstentions")), m)
        require(int(r["first"]) == sum(t[m + "_label"] == "true" for t in primary),
                "first place")
    decisions = list(read_rows(ROOT / "outputs/decision.tsv"))
    require([r["baseline"] for r in decisions] == ["seed", "pooled"], "primary comparisons")
    for r in decisions:
        m = r["baseline"]
        gain, loss = len(hits["joint"] - hits[m]), len(hits[m] - hits["joint"])
        require((gain, loss) == (int(r["gained"]), int(r["lost"])), "paired changes")
        require(gain-loss < 1440 and r["result"] == "over_error_limit", "decision")
        for name in ("joint", m):
            require(len(wrong[name]) * 19 > len(hits[name]), "false discovery ceiling")
        print(r["comparison"], gain, "gained,", loss, "lost. Both methods above 5% wrong.")
    for r in read_rows(ROOT / "outputs/mixtures.tsv"):
        m, p = r["method"], int(r["target_pct"]) / 100
        false = sum(p if primary[i]["scenario"] == "full" else 1-p for i in wrong[m])
        total = false + p*len(hits[m])
        value = round(false/total, 8) if total else "."
        require(str(value) == r["false_fraction"], "mixture")


def verify():
    windows = check_inputs()
    recount(windows, calibration(windows))
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "outputs"
        analysis.build(EVIDENCE, path)
        names = {p.name for p in path.iterdir()}
        expected = ROOT / "outputs"
        require(len(names) == 8 and names == {p.name for p in expected.iterdir()}, "tables")
        for name in names:
            require((path / name).read_bytes() == (expected / name).read_bytes(), name)
    print("Verified 40 frozen cutoffs and reproduced all eight chromosome 21 tables.")


if __name__ == "__main__":
    verify()
