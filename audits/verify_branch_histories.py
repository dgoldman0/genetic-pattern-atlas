"""Check the public dated configurations and reconstruct them from the aggregate archive."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUMMARY = HERE/"branch_histories.json"
TABLE = HERE/"branch_history_extensions.tsv"
EDGES = HERE/"branch_history_windows.tsv"
COPIES = HERE/"branch_history_copies.tsv"
FILES = {
    "discovery.json": (646968, "cc74be3d610dedb043cdf6558b29955379b3bd65c681426f6d2a5b3fe7a0efb9"),
    "replication.json": (1207, "122941be26c721882d62199cf72d16e6610b049ba5bf3ada24f601adab91ed34"),
    "context.json": (12035, "9733ea2f0c5fc9324d671c069af97922e286f0635e18f9b8f40c8c95bf49232f"),
}


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def canonical(x):
    return json.dumps(x, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def adjusted(entries):
    running = 0.
    for k, v in enumerate(sorted(entries, key=lambda x: x["p"])):
        running = min(1., max(running, v["p"]*(len(entries)-k)))
        check(v["holm"] == running, "Incorrect adjusted probability")


def audit_calibration(c):
    check(len(c["calibration"]) == 99 and sorted(c["calibration"])[94] == c["cutoff"], "Cutoff")
    for width, tests in c["recovery"].items():
        counts = Counter()
        for case in tests["cases"]:
            if case["statistic"] <= c["cutoff"]:
                outcome = "abstain"
            elif case["chosen"] == case["truth"]:
                outcome = "correct" if abs(case["error"]) <= int(width) else "mistimed"
            elif case["chosen"][::-1] == case["truth"]:
                outcome = "reversed"
            else:
                outcome = "other"
            check(case["result"] == outcome, "Classification of planted history")
            counts[outcome] += 1
        check(sum(counts.values()) == tests["n"] == 24 and counts == tests["outcomes"], "Planted totals")
        check(tests["powered"] == (counts["correct"] >= 20 and counts["other"]+counts["reversed"] <= 1),
              "Resolution decision")
        tests["correct_by_width"] = dict(Counter(str(case["width"]) for case in tests.pop("cases")
                                                if case["result"] == "correct"))
    del c["calibration"]


def summarize(archive):
    raw = {}
    for key, (size, identity) in FILES.items():
        path = archive/key
        check(path.stat().st_size == size and digest(path) == identity, key)
        raw[key] = json.loads(path.read_bytes())
    data, reserve, context = (raw[k] for k in FILES)
    check(context["discovery"] == reserve["discovery"] == FILES["discovery.json"][1], "Discovery freeze")
    data["diploid_manifest"] = context["diploid"]
    data["archive"] = {k: {"bytes": n, "sha256": d} for k, (n, d) in FILES.items()}
    for region in data["regions"]:
        chrom = str(region["chrom"])
        if chrom in data["serial"]:
            # The worker comparisons precede the ten-definition decisions.
            stripped = dict(region, records=[{k: v for k, v in r.items() if k not in ("holm", "failed", "passed")}
                                             for r in region["records"]])
            check(sha256(canonical(stripped)).hexdigest() == data["serial"][chrom], "Worker comparison")
        for r in region["records"]:
            rid = r["id"]
            r["extensions"]["reserve"] = reserve["reserve"].get(rid)
            recount = context["records"][rid]
            r["observations"] = recount["copies"]
            r["extensions"]["copies"] = recount["extended"]
            check([i for i, w in enumerate(r["windows"]) if w.get("agreement")] ==
                  [v["index"] for v in recount["agreements"]], "Validation coverage")
            for v in recount["agreements"]:
                w = r["windows"][v["index"]]
                check(w["validation_change"] == [-2*v["vs_late"], 2*v["vs_early"]], "Constant comparisons")
                w.update(v)
            audit_calibration(r["calibration"])
            rows = r.pop("windows")
            check(len(rows) == 63, "Calendar")
            r["comparisons"] = []
            for w in rows:
                for s in w["support"]:
                    check(s["supported"] == (min(s["effective"]) >= 40-1e-8 and s["strata"] >= 4), "Support")
                check(all(s["supported"] for s in w["support"]) == ("forward" in w), "Unsupported window")
                if "forward" in w:
                    r["comparisons"].append(w)
            r["unsupported"] = dict(Counter(str(w["width"]) for w in rows if "forward" not in w))
            old = r["trajectory"][0]
            check(old["width"] is None and old["n"] == 96, "Early context")
            for width in (2000, 1000, 500, 250):
                t = [w for w in r["trajectory"] if w["width"] == width]
                check(len(t)*width == 10000 and sum(w["n"] for w in t)+old["n"] == 13495, "Time coverage")
                check(sum(w["scored"] for w in t)+old["scored"] == r["scored"], "Time scoring")
                check(all(sum(w["by_role"]) == w["scored"] for w in t), "Role counts")
            r["trajectory"] = [w for w in r["trajectory"] if w["width"] in (None, 1000)]
    return data


def tsv_line(*values):
    return "\t".join("" if v is None else f"{v:.9g}" if isinstance(v, float) else str(v) for v in values)


def tables(data):
    copies = [tsv_line("chrom", "id", "form", "coldspot", "minor_allele_positions_bp",
                       "complete_diploid", "possible_only", "forced", "earliest_ce", "latest_ce",
                       "modern_exact", "modern_aligned")]
    ext = [tsv_line("chrom", "id", "marker", "bp", "allele", "outside_union", "branch", "reserve_n",
                    "minor_calls", "signed_association", "p", "holm", "passes", "ancient_forced",
                    "ancient_extended", "earliest_ce", "latest_ce", "modern_exact", "modern_extended",
                    "modern_extension_aligned")]
    windows = [tsv_line("chrom", "id", "width_years", "boundary_ce", "forward_from", "forward_to",
                        "backward_from", "backward_to", "agreement", "early_gain_to_vs_from",
                        "late_gain_to_vs_from", "timed_vs_mixture", "positive_date_draws", "passes")]
    for region in data["regions"]:
        markers = {m["col"]: m for m in region["markers"]}
        for r in region["records"]:
            for name, form in r["forms"].items():
                v = r["observations"][name]
                minor = sorted(markers[k]["bp"] for k, target, polarity in
                               zip(r["columns"], form, r["polarity"], strict=True) if target == polarity)
                copies.append(tsv_line(region["chrom"], r["id"], name, int(r["coldspot"]),
                                       ",".join(map(str, minor)), 97-v["missing"], v["possible"], v["forced"],
                                       *(v["dates"] or [None, None]), v["living"], int(v["living"] is not None)))
            for w in r["comparisons"]:
                stable = sum(bool(j) and min(j)>0 for j in w["dates"]) if w["agreement"] else None
                windows.append(tsv_line(region["chrom"], r["id"], w["width"], w["year"], *w["forward"],
                                        *w["backward"], int(w["agreement"]), *w["validation_change"],
                                        w.get("vs_mixture"), stable, int(r["passed"])))
            extra = r["extensions"]
            v = extra["reserve"]
            if v:
                m = markers[v["col"]]
                side = "A" if extra["winner"]["sign"] > 0 else "B"
                full, new = r["observations"][side], extra["copies"][side]
                ext.append(tsv_line(region["chrom"], r["id"], m["marker"], m["bp"], m["minor_allele"],
                                    int(m["flank"]), side, v["n"], v["positives"], v["z"], v["p"], v["holm"],
                                    int(v["passed"]), full["forced"], new["forced"], *(new["dates"] or [None, None]),
                                    full["living"], new["living"], int(new["living"] is not None)))
    return {path: ("\n".join(lines)+"\n").encode()
            for path, lines in ((TABLE, ext), (EDGES, windows), (COPIES, copies))}

def verify(archive=None):
    check(digest(SUMMARY) == "6e0744a9298a623f613c2700eb287049fd5ee29df096f949aad488af656b134a",
          "Summary digest")
    data = json.loads(SUMMARY.read_bytes())
    if archive is not None:
        check(canonical(summarize(archive))+b"\n" == SUMMARY.read_bytes(), "Full archive comparison")
    for name, path in (("design", HERE/"BRANCH_HISTORIES_DESIGN.md"), ("transfer", HERE/"akbari_branches.json")):
        check(digest(path) == data["pins"][name], name)
    for path, content in tables(data).items():
        check(path.read_bytes() == content, f"Reconstructed {path.name}")
    original = {r["id"]: r for r in json.loads((HERE/"akbari_branches.json").read_bytes())["rows"]}
    check([v["chrom"] for v in data["regions"]] == [1, 7, 10, 11, 16], "Region list")
    rows = [r for g in data["regions"] for r in g["records"]]
    check(len(rows) == len({r["id"] for r in rows}) == 10, "Definition count")
    check(sum(data["cohort"]["atlas"]) == 8586 and sum(data["cohort"]["akbari"]) == 4909, "Groups")
    adjusted(rows)
    tests = []
    for r in rows:
        ref = original[r["id"]]
        check(r["columns"] == ref["cols"] and r["polarity"] == ref["states"], "Allele mapping")
        check(r["calls"]+r["missing"]+r["invisible"] == 13495*(r["a"]+r["b"]), "Hidden targets")
        check(len(r["comparisons"])+sum(r["unsupported"].values()) == 63, "Number of windows")
        for w in r["comparisons"]:
            check(w["agreement"] == (w["forward"] == w["backward"][::-1]), "Edge direction")
            a, b = w["validation_change"]
            check(w["crossing"] == (a < 0 < b), "Preferred form")
            check(not (w["agreement"] and w["crossing"]), "Unexpected validated crossover")
            check(w["statistic"] == 0., "Unexpected statistic")
        check(not r["passed"] and not r["selection"] and r["statistic"] == 0 and
              r["permutation_hits"] == 499 and r["p"] == 1., "Time decision")
        for st in r["calibration"]["recovery"].values():
            counts = Counter(st["outcomes"])
            check(sum(counts.values()) == 24 and sum(st["correct_by_width"].values()) == counts["correct"],
                  "Resolution counts")
            check(st["powered"] == (counts["correct"] >= 20 and counts["other"]+counts["reversed"] <= 1),
                  "Power criterion")
        for name in ("A", "B"):
            v = r["observations"][name]
            check(v["forced"] == r["physical"]["ancient"][name.lower()]["exclusive"], "Chromosome placement")
        e = r["extensions"]
        left, right = [t[0] for t in e["rankings"]]
        v = e["reserve"]
        valid = (left["col"] == right["col"] and min(abs(left["z"] or 0), abs(right["z"] or 0)) >= 3
                 and left["z"]*right["z"] > 0)
        check(valid == bool(v) == bool(e["winner"]), "Reservation rule")
        if v:
            tests.append(v)
            check(v["col"] == left["col"] == e["winner"]["col"] and v["n"] <= 1637, "Marker identity")
            check(v["hidden"] == left["hidden"] == right["hidden"], "Marker exclusion")
            check(v["passed"] == (v["holm"] <= .05) and v["z"]*e["winner"]["sign"] > 0, "Transfer sign")
            for side, added in e["copies"].items():
                base = r["observations"][side]
                check(added["forced"] <= base["forced"], "Ancient support")
                check(added["living"] is None or added["living"] <= base["living"], "Modern support")
    adjusted(tests)
    all_windows = [w for r in rows for w in r["comparisons"]]
    check(len(all_windows) == 211 and sum(w["agreement"] for w in all_windows) == 7, "Trace counts")
    check(len(tests) == 7 and sum(v["passed"] for v in tests) == 6, "Marker results")
    print("Verified 630 windows, 211 supported, seven agreements, zero timed changes and six replicated markers.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Reconstruct compact files from all three frozen outputs")
    verify(parser.parse_args().archive)
