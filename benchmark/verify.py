"""Check the sealed trial archives and rebuild all seven result tables offline."""
from collections import Counter
from pathlib import Path
import math
import tempfile

import metrics
import model
import prepare
import report

ROOT = Path(__file__).resolve().parent
FREEZE = "2ff3a5152fb5bfc0778eb7c9db4c90d6f365f7bf20c826b422b9c36d6e59c32f"
TEST = "38fe533cb4190ff105ba051c065bfbe6417c4c4d31e6478cf3b3df3c7ffd7fd3"


def require(ok, why):
    if not ok:
        raise ValueError(why)


def check_archive(base):
    fit, test, panel = base / "fit", base / "test", base / "panel"
    require(prepare.digest(fit / "freeze.tsv") == FREEZE, "calibration digest")
    require(prepare.digest(test / "searches.tsv.gz") == TEST, "test digest")
    require(list(metrics.read_rows(test / "binding.tsv")) == [dict(calibration=FREEZE, test=TEST)],
            "test bound to another calibration")
    sealed = {r["item"]: r["value"] for r in metrics.read_rows(fit / "freeze.tsv")}
    for folder, names in [(panel, ("inputs.tsv", "windows.tsv", "preparation.tsv")),
                          (fit, ("searches.tsv.gz", "cutoffs.tsv")),
                          (ROOT, ("DESIGN.md", "search.py", "model.py", "metrics.py", "prepare.py"))]:
        for name in names:
            require(prepare.digest(folder / name) == sealed[name], f"changed {name}")
    for name, expected in model.TOOLS.items():
        require(sealed[name] == expected, f"changed tool reference {name}")
    source = {r["file"]: r["sha256"] for r in metrics.read_rows(panel / "inputs.tsv")}
    require(prepare.EXPECTED.items() <= source.items(), "input manifest")
    windows = list(metrics.read_rows(panel / "windows.tsv"))
    require(Counter((r["pop"], int(r["window"])) for r in windows) ==
            Counter((p, i) for p in prepare.POPS for i in range(10)), "window inventory")
    require(all(int(r["donors"]) >= 54 and int(r["reference"]) == 40 for r in windows), "donor count")


def check_rows(rows, pops):
    expected = {(pop, str(k), condition, str(rep)) for pop in pops
                for k in (3, 5, 10) for condition in ("0", "1") for rep in range(400)}
    require(len(rows) == len(expected), "wrong search total")
    for r in rows:
        expected.remove(tuple(r[key] for key in ("pop", "size", "condition", "rep")))
        scenario = ("full", "absent", "full", "broken")[int(r["rep"]) % 4]
        require(r["scenario"] == scenario and 0 <= int(r["window"]) < 10, "trial identity")
        for m in model.SEARCH:
            val, label = r[m + "_score"], r[m + "_label"]
            valid = {"abstain", "partial", "opposite", "background"}
            if scenario == "full":
                valid.add("true")
            if scenario == "broken":
                valid.add("one_anchor")
            require(label in valid and ((label == "abstain") == (val == ".")), "label")
            if val != ".":
                require(math.isfinite(float(val)), "score")
        require(int(r["loss_sites"]) > 0, "empty evaluation")
        for subset in ("loss", "gap", "rare"):
            count = int(r[subset + "_sites"])
            require(0 <= count <= int(r["loss_sites"]), "site count")
            for m in model.PREDICT:
                value = r[m + "_" + subset]
                if count and scenario == "full":
                    require(0 <= float(value) <= 1, "probability error")
                else:
                    require(value == ".", "unexpected evaluation")
    require(not expected, "incomplete survey")


def independently_count(rows, method, calibration):
    """Accumulate counts at unique score levels, independently of the report implementation."""
    true, false = Counter(), Counter()
    for r in rows:
        if r[method + "_score"] == ".":
            continue
        dst = true if r[method + "_label"] == "true" else false
        dst[float(r[method + "_score"])] += 1
    n, bad = sum(true.values()) + sum(false.values()), sum(false.values())
    for threshold in sorted(true.keys() | false.keys()):
        if calibration:
            accept = n >= 40 and (bad+1)/(n+1) <= .04
        else:
            accept = bad/n <= .05
        if accept:
            return format(threshold, ".12g"), n, n-bad
        n -= true[threshold] + false[threshold]
        bad -= false[threshold]
    return ".", 0, 0


def verify():
    for line in (ROOT / "checksums.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        require(prepare.digest(ROOT / name) == digest, f"checksum {name}")
    evidence = ROOT / "evidence"
    check_archive(evidence)
    for group, pops in (("fit", prepare.POPS[:2]), ("test", prepare.POPS[2:])):
        rows = list(metrics.read_rows(evidence / group / "searches.tsv.gz"))
        check_rows(rows, pops)
        for method in model.SEARCH:
            result = independently_count(rows, method, group == "fit")
            require(result == metrics.curve(rows, method, group == "fit"), f"threshold {method}")
        if group == "fit":
            expected = [{k: str(v) for k, v in r.items()} for r in metrics.cutoff_rows(rows)]
            require(expected == list(metrics.read_rows(evidence / "fit/cutoffs.tsv")), "calibration")
        print(group, len(rows), "complete searches, thresholds confirmed")
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "outputs"
        report.build(evidence, out)
        files = sorted(i.name for i in out.iterdir())
        require(len(files) == 7 and files == sorted(i.name for i in (ROOT / "outputs").iterdir()),
                "result inventory")
        for name in files:
            require((ROOT / "outputs" / name).read_bytes() == (out / name).read_bytes(), name)
    decision, = metrics.read_rows(ROOT / "outputs/decision.tsv")
    require((decision["loss_pass"], decision["recovery_pass"], decision["false_pass"],
             decision["advance"]) == ("1", "0", "1", "0"), "changed conclusion")
    print("Reproduced all seven tables. Prediction and false discovery passed. Recovery fell short.")


if __name__ == "__main__":
    verify()
