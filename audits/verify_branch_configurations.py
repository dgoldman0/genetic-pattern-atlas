"""Audit exact strings, overlapping interpretations, split isolation and adjusted tests."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
COMPACT_PIN = "d722a7d3251b9c826d6c65ce9abbaaad835385ba4506fb080ea57a9e41cf4620"
HISTORY = "6e0744a9298a623f613c2700eb287049fd5ee29df096f949aad488af656b134a"
DESIGN = "279e71c1c5849e1cf2486f7f2b4079bf69c78daa21ebf9ad1f0e7564924c9bc6"
FILES = ("nominations", "evaluation", "copies")
COMPACT = HERE/"branch_configurations.json"
MARKERS = HERE/"configuration_markers.tsv"
STRINGS = HERE/"configuration_copies.tsv"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def encode(record):
    return json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def pin(data):
    return sha256(data).hexdigest()


def label(row, grid, definition):
    states = [int(row["string"][grid.index(p)]) == v for p, v in zip(definition["bp"], definition["first"], strict=True)]
    core = definition["core"]
    end = core+definition["a"]
    if not all(states[:core]):
        return None
    a, b = ["".join(str(int(v)) for v in part) for part in (states[core:end], states[end:])]
    kinds = []
    for key, part in (("A", a), ("B", b)):
        if "1" in part:
            kinds.append(key if "0" not in part else "partial_"+key)
    kind = "".join(kinds) or "C"
    if len(kinds) > 1 and kind != "AB":
        kind = "mixed"
    return dict(a=a, b=b, kind=kind)


def audit_grid(group, definitions, markers, modern_only=False):
    sites = group["grid"]
    check(sites == sorted(set(sites)), "Unordered or duplicate positions")
    check(group["aligned"] == all(markers[p]["modern"] for p in sites), "Phased coverage")
    check((group["complete"] is None) == modern_only, "Ancient grid")
    if not modern_only:
        check(all(markers[p]["diploid"] for p in sites) and 0 <= group["complete"] <= 97, "Direct coverage")
    seen = set()
    for row in group["rows"]:
        s = row["string"]
        check(len(s) == len(sites) and set(s) <= {"0", "1"} and s not in seen, "String")
        seen.add(s)
        expected = {d["name"]: value for d in definitions if (value := label(row, sites, d))}
        kinds = {v["kind"] for v in expected.values()}-{"C"}
        check(expected and row["labels"] == expected, "Core or extension state")
        check(row["strict"] == (bool(kinds) and kinds <= {"partial_A", "partial_B"}), "Intermediate")
        check(("copies" in row) == group["aligned"], "Missing phase treated as measured")
        if group["aligned"]:
            donors = row["train"]+row["held"]
            check(0 <= donors <= row["copies"] <= 2*donors, "Repeated donor")
        if not modern_only:
            check(0 <= row["outside"] <= row["forced"] <= row["forced"]+row["possible"] <= group["complete"],
                  "Ancient bounds")
            check(row["dates"] == sorted(row["dates"]) and (not row["dates"] or row["forced"]), "Date support")
        count = row.get("forced", 0) + int(row.get("train", 0)>0) + int(row.get("held", 0)>0)
        check(count and row["recurrent"] == (count >= 2), "Recurrence")
    check(sum(r.get("copies", 0) for r in group["rows"]) <= 2798, "Duplicate modern copies")
    if not modern_only:
        check(sum(r["forced"] for r in group["rows"]) <= 2*group["complete"], "Duplicate ancient copies")


def audit_test(row, n):
    check(row["n"]+row["missing"]+row["invisible"] == n, "Target denominators")
    if row["z"] is not None:
        check(row["n"] >= 100 and 20 <= row["first"] <= row["n"]-20, "Insufficient support")


def select(row):
    choices = []
    for option in row["choices"]:
        for d, n in zip(option["discovery"], [1623, 1659], strict=True):
            audit_test(d, n)
        x, y = [score["z"] or 0 for score in option["discovery"]]
        if x*y > 0 and min(abs(x), abs(y)) >= 3:
            choices.append((-min(abs(x), abs(y)), option["name"], 1 if x > 0 else -1))
    if choices:
        value, name, sign = min(choices)
        return dict(name=name, score=-value, sign=sign)


def audit_decisions(proposal, results):
    check(len(results["trials"]) == 21 and len(proposal["controls"]) == 20, "Shuffled runs")
    for j, trial in enumerate(results["trials"]):
        nominations = proposal["controls"][j-1]["nominees"] if j else proposal["nominations"]
        selected = {}
        for row in nominations:
            check(row["selected"] == select(row), "Wrong selection")
            for case, choice in zip(proposal["cases"], row["choices"], strict=True):
                nearest = min(case["bp"], key=lambda p: (abs(row["bp"]-p), p))
                check(choice["name"] == case["name"] and choice["hidden"] == nearest, "Prediction mask")
            if row["selected"]:
                selected[row["bp"]] = row
        check(sorted(selected) == [x["bp"] for x in trial["markers"]], "Wrong tests")
        for test in trial["markers"]:
            pick = selected[test["bp"]]
            check(all(test[k] == v for k, v in pick["selected"].items()), "Changed proposal")
            check(test["hidden"] == next(r["hidden"] for r in pick["choices"] if r["name"] == test["name"]),
                  "Changed mask")
            audit_test(test["evaluation"], 1627)
            if test["atlas"] is not None:
                audit_test(test["atlas"], 8586)
            hits = test["hits"]
            check((hits is None) == (test["evaluation"]["z"] is None), "Missing probability")
            check(test["p"] == (1.0 if hits is None else (1+hits)/10000), "Permutation probability")
            if test["passed"]:
                check(test["sign"]*test["evaluation"]["z"] > 0, "Reversed association")
        check([x["removed"] for x in trial["removals"]] == proposal["remove"], "Wrong removal set")
        for test in trial["removals"]:
            check(test["scored"]+test["missing"]+test["invisible"] == 1627*len(results["targets"]),
                  "Masked prediction count")
            if test["passed"]:
                check(test["nats"] > 0 and test["strata"] >= 4 and test["n"] >= 100, "Unsupported gain")


def audit(raw):
    nomination, evaluation, copies = [raw[k] for k in FILES]
    check(pin((HERE/"BRANCH_CONFIGURATIONS_DESIGN.md").read_bytes()) == DESIGN, "Study design")
    history = (HERE/"branch_histories.json").read_bytes()
    check(pin(history) == HISTORY, "History digest")
    prior = json.loads(history)
    meta = nomination["inputs"]
    check(meta["design"] == DESIGN and meta["history"] == HISTORY and meta["cohort"] == prior["cohort"] and
          meta["transfer"] == prior["pins"] and meta["versions"] == prior["versions"], "Bound inputs")
    check(evaluation["nominations"] == pin(encode(nomination)+b"\n") and
          copies["evaluation"] == pin(encode(evaluation)+b"\n"), "Broken outcome binding")
    for stage in (nomination, evaluation, copies):
        check([g["chrom"] for g in stage["regions"]] == [1, 7, 10, 11, 16], "Chromosome order")
        for group in stage["regions"]:
            c = group["chrom"]
            if c in (7, 16):
                serial = json.loads(encode(group))
                if stage is evaluation:
                    for t in serial["trials"]:
                        for test in t["markers"]+t["removals"]:
                            del test["holm"], test["passed"]
                check(stage["serial"][str(c)] == pin(encode(serial)), "Different worker output")

    for trial in range(21):
        for family in ("markers", "removals"):
            rows = [v for group in evaluation["regions"] for v in group["trials"][trial][family]]
            previous = 0.
            for i, row in enumerate(sorted(rows, key=lambda x: x["p"])):
                previous = min(1., max(previous, row["p"]*(len(rows)-i)))
                check(row["holm"] == previous and row["passed"] == (previous <= .025), "Holm correction")

    census = Counter()
    for frozen, group, results, physical in zip(prior["regions"], nomination["regions"], evaluation["regions"],
                                                 copies["regions"], strict=True):
        markers = {m["bp"]: m for m in physical["markers"]}
        old = {m["col"]: m for m in frozen["markers"]}
        base = sorted(m["bp"] for m in old.values() if not m["flank"])
        check(base == group["base"] == physical["grids"]["base"]["grid"], "Union positions")
        check([m["bp"] for m in group["nominations"]] == sorted(p for p, m in markers.items() if not m["prior"]),
              "Reused marker or omission")
        for p, m in markers.items():
            check(m["prior"] == (m["col"] in old), "Prior status")
            check(m["side"] == ("left" if p < base[0] else "right" if p > base[-1] else "inside"), "Flank")
            check(base[0]-100000 <= p <= base[-1]+100000 and 0 <= m["first"] <= m["measured"] <= 4909, "Scope")
            census["prior" if m["prior"] else "shared" if m["col"] is not None else "native"] += 1
        for r, case in zip(frozen["records"], group["cases"], strict=True):
            cols = r["columns"]
            check(case["name"] == r["id"] and case["bp"] == [old[k]["bp"] for k in cols] and
                  case["coldspot"] == r["coldspot"] and case["a"] == r["a"] and case["core"] == r["core"] and
                  case["first"] == [int(old[k]["minor"] == v) for k, v in zip(cols, r["polarity"], strict=True)],
                  "Definition orientation")
            sub = physical["definitions"][r["id"]]
            check(sub["grid"] == sorted(case["bp"]), "Definition sites")
            audit_grid(sub, [case], markers)
        audit_decisions(group, results)
        keep = {x["bp"] for x in results["trials"][0]["markers"] if x["passed"]}
        aligned = all(markers[p]["modern"] for p in base)
        shared = {p for p in keep if markers[p]["diploid"] and (not aligned or markers[p]["modern"])}
        richer = {p for p in keep if markers[p]["modern"]}
        expected = {"base": base}
        if shared:
            expected["extended"] = sorted(shared.union(base))
        if aligned and richer-shared:
            expected["native"] = sorted(richer.union(base))
        grids = physical["grids"]
        check({k: v["grid"] for k, v in grids.items()} == expected, "Physical grid definition")
        parents = {r["string"]: r for r in grids["base"]["rows"]}
        singles = [[s] for s in sorted(parents) if parents[s]["strict"] and parents[s].get("train", 0) >= 2]
        if len(singles) > 1:
            singles.append([row[0] for row in singles])
        check(group["remove"] == singles, "Training-only removal eligibility")
        for key, grid in grids.items():
            audit_grid(grid, group["cases"], markers, key == "native")
            check(len(grid["shuffle"]) == 99 and all(0 <= b <= a for a, b in grid["shuffle"]), "Controls")
            outcomes = Counter()
            for row in grid["rows"]:
                parent = project(row, grid, base)
                check(parent in parents and parents[parent]["labels"] == row["labels"], "Changed parent string")
                outcomes[parent] += row.get("copies", 0)
            check(all(row.get("copies", 0) == outcomes[s] for s, row in parents.items()), "Lost modern copy")
    check(census == dict(prior=62, shared=160, native=103), "Candidate census")


def project(row, grid, base):
    return "".join(row["string"][grid["grid"].index(p)] for p in base)


def summary(group):
    counts = Counter()
    base = group["grids"]["base"]["grid"]
    out = {}
    for name, grid in group["grids"].items():
        counts.clear()
        recurrent = Counter()
        for row in grid["rows"]:
            parent = project(row, grid, base)
            counts[parent] += 1
            if row["recurrent"]:
                recurrent[parent] += 1
        rows = grid["rows"]
        out[name] = dict(sites=len(grid["grid"]), total=len(rows), recurrent=sum(recurrent.values()),
                         strict=sum(r["strict"] for r in rows),
                         repeat_strict=sum(r["strict"] and r["recurrent"] for r in rows),
                         both_splits=sum(bool(r.get("train") and r.get("held")) for r in rows),
                         ancient=sum(bool(r.get("forced")) for r in rows),
                         ancient_strict=sum(bool(r.get("forced")) and r["strict"] for r in rows),
                         both_panels=sum(bool(r.get("forced") and r.get("copies")) for r in rows),
                         split=sum(n >= 2 for n in counts.values()), split_recurring=sum(n >= 2 for n in recurrent.values()),
                         lost=len(group["grids"]["base"]["rows"])-len(counts))
    return out


ARCHIVE = {
    "nominations": (157877, "3bf13d7512bd51c9fa669beb960eed1f4d0d4ab0be636337b547df41792f2963"),
    "evaluation": (179898, "7103c7721ce48d1fbf016e1ea4cf953d3d628f5f0b8ad781ff8ca52dbccf0983"),
    "copies": (392883, "598f736c1da11e6156eb2dac258a44a3704f9450fd1b2e3c0468bb57e6037328"),
    "pairs": (2791, "4b4bc117c713d7a210160b23cf6e8b906c793b0e0d31cfecfd4da0fd3672a348"),
}


def check_pairs(supplement, physical, proposal):
    check(physical["chrom"] == supplement["chrom"], "Pair coverage")
    grids = {k: g for k, g in physical["grids"].items() if k != "native"}
    if "joint" in supplement:
        joint = supplement["joint"]
        markers = {m["bp"]: m for m in physical["markers"]}
        audit_grid(joint, proposal["cases"], markers)
        parent = grids["extended"]
        prev = {r["string"]: r for r in parent["rows"]}
        for row in joint["rows"]:
            key = project(row, joint, parent["grid"])
            check(0 < row["forced"] <= prev[key]["forced"], "Unobserved joint flank")
        grids["joint"] = joint
    for name, g in {**grids, **physical["definitions"]}.items():
        carriers = {r["string"]: r["forced"] for r in g["rows"]}
        for pair in supplement["pairs"][name]:
            x, y = pair["strings"]
            check(sum(a != b for a, b in zip(x, y, strict=True)) == 1, "Unresolved pair")
            for s in (x, y):
                carriers[s] -= pair["n"]
                check(carriers[s] >= 0, "Double counting paired carriers")
    for group in supplement.get("six", {}).values():
        check(group["possible"]+group["forced"] == len(group["options"]), "Uncounted phase option")
        for option in group["options"]:
            if option["complete"]:
                counts = option["alternatives"]
                check(all(max(a, b) <= n for n, a, b in zip(counts["genotype"], counts["train"], counts["held"])),
                      "Incompatible phased option")


def tsv(rows):
    def render(value):
        if value is None:
            return ""
        if isinstance(value, bool):
            return str(int(value))
        if isinstance(value, float):
            return f"{value:.10g}"
        return str(value)
    lines = ["\t".join(rows[0])]
    for row in rows:
        check(row.keys() == rows[0].keys(), "Inconsistent columns")
        lines.append("\t".join(render(row[k]) for k in rows[0]))
    return ("\n".join(lines)+"\n").encode()


def marker_table(nominees, tests, group):
    decisions = {r["bp"]: r for r in tests}
    candidates = {r["bp"]: r for r in nominees}
    for m in group["markers"]:
        p = m["bp"]
        trial = decisions.get(p, {})
        test = trial.get("evaluation", {})
        proposal = candidates.get(p, {})
        choice = next((s for s in proposal.get("choices", []) if s["name"] == trial.get("name")), {})
        supported = sum(all(t["z"] is not None for t in row["discovery"]) for row in proposal.get("choices", []))
        if m["prior"]:
            status = "prior"
        elif not supported:
            status = "unsupported_discovery"
        elif not trial:
            status = "not_nominated"
        elif test["z"] is None:
            status = "unsupported_evaluation"
        else:
            status = "passed" if trial["passed"] else "failed"
        z = [x["z"] for x in choice["discovery"]] if choice else [None, None]
        yield dict(chrom=group["chrom"], bp=p, marker=m["marker"], alleles=m["alleles"],
                   shared=m["col"] is not None, side=m["side"], measured=m["measured"], first=m["first"],
                   modern=m["modern"], ancient=m["diploid"], definition=trial.get("name"),
                   hidden_bp=trial.get("hidden"), discovery_z1=z[0], discovery_z2=z[1],
                   first_favors=("A" if trial["sign"] == 1 else "B") if trial else None,
                   evaluation_n=test.get("n"), evaluation_first=test.get("first"), evaluation_z=test.get("z"),
                   p=trial.get("p"), holm=trial.get("holm"), historical_z=(trial.get("atlas") or {}).get("z"), status=status)


def copy_table(group):
    alleles = {m["bp"]: m["alleles"] for m in group["markers"]}
    base = group["grids"]["base"]["grid"]

    def letters(s, grid):
        return "".join(alleles[p][1-int(v)] for p, v in zip(grid, s, strict=True))

    for name in ("base", "extended", "native"):
        if name not in group["grids"]:
            continue
        panel = group["grids"][name]
        for row in sorted(panel["rows"], key=lambda r: (-r.get("forced", 0), -int(r["recurrent"]),
                                                       -r.get("copies", 0), r["string"])):
            trace = []
            for key, label_info in sorted(row["labels"].items()):
                trace.append("/".join([key, label_info["kind"], label_info["a"], label_info["b"]]))
            dates = row.get("dates") or [None, None]
            yield dict(chrom=group["chrom"], grid=name, markers=len(panel["grid"]),
                       alleles=letters(row["string"], panel["grid"]), base_alleles=letters(project(row, panel, base), base),
                       intermediate=row["strict"], recurrent=row["recurrent"], modern_copies=row.get("copies"),
                       training_donors=row.get("train"), held_donors=row.get("held"), ancient_complete=panel["complete"],
                       forced=row.get("forced"), outside_atlas_groups=row.get("outside"), possible_only=row.get("possible"),
                       earliest_ce=dates[0], latest_ce=dates[1], definitions=",".join(trace))


def rebuild(raw):
    audit(raw)
    check(raw["pairs"]["copies"] == ARCHIVE["copies"][1], "Pair binding")
    out = dict(inputs=raw["nominations"]["inputs"], archive=ARCHIVE, regions=[], pairs=raw["pairs"]["regions"])
    markers, strings = [], []
    for n, e, c, extra in zip(*(raw[k]["regions"] for k in ARCHIVE), strict=True):
        check_pairs(extra, c, n)
        real = e["trials"][0]
        markers.extend(marker_table(n["nominations"], real["markers"], c))
        strings.extend(copy_table(c))
        controls = [dict(nominees=len(t["markers"]), passed=sum(x["passed"] for x in t["markers"]),
                         removal_passes=sum(x["passed"] for x in t["removals"])) for t in e["trials"][1:]]
        contrasts = []
        for j, test in enumerate(real["removals"]):
            null = [t["removals"][j] for t in e["trials"][1:]]
            contrasts.append(dict(**test, shuffle_passes=sum(x["passed"] for x in null),
                                  shuffle_gains=[x["nats"] for x in null]))
        out["regions"].append(dict(chrom=c["chrom"], base=n["base"], cases=n["cases"],
                                   positions={k: v["grid"] for k, v in c["grids"].items()},
                                   shuffles={k: v["shuffle"] for k, v in c["grids"].items()},
                                   controls=controls, counts=summary(c), removals=contrasts,
                                   definitions=c["definitions"]))
    files = {MARKERS: tsv(markers), STRINGS: tsv(strings)}
    out["tables"] = {p.name: pin(value) for p, value in files.items()}
    files[COMPACT] = encode(out)+b"\n"
    return files


def verify(archive=None, write=False):
    import csv
    if archive:
        raw = {}
        for key, (size, expected) in ARCHIVE.items():
            data = (archive/f"{key}.json").read_bytes()
            check(len(data) == size and pin(data) == expected, f"Incorrect {key} archive")
            raw[key] = json.loads(data)
        files = rebuild(raw)
        check(pin(files[COMPACT]) == COMPACT_PIN, "Unexpected reconstruction")
        for path, value in files.items():
            if write:
                path.write_bytes(value)
            check(path.read_bytes() == value, f"Recount disagreement in {path.name}")
    data = COMPACT.read_bytes()
    check(pin(data) == COMPACT_PIN, "Compact evidence digest")
    doc = json.loads(data)
    check(pin((HERE/"branch_histories.json").read_bytes()) == HISTORY and
          pin((HERE/"BRANCH_CONFIGURATIONS_DESIGN.md").read_bytes()) == DESIGN, "Changed source or design")
    check(doc["archive"] == json.loads(encode(ARCHIVE)), "Archive identity")
    for p in (MARKERS, STRINGS):
        check(pin(p.read_bytes()) == doc["tables"][p.name], "Table digest")
    with MARKERS.open() as f:
        markers = list(csv.DictReader(f, delimiter="\t"))
    with STRINGS.open() as f:
        strings = list(csv.DictReader(f, delimiter="\t"))
    check(len(markers) == 325 and len({(m["chrom"], m["bp"]) for m in markers}) == len(markers), "Site coverage")
    check(sum(m["status"] == "passed" for m in markers) == 53, "Association count")
    for group in doc["regions"]:
        c = str(group["chrom"])
        for name, totals in group["counts"].items():
            rows = [r for r in strings if r["chrom"] == c and r["grid"] == name]
            check(len(rows) == len({r["alleles"] for r in rows}) == totals["total"], "Duplicate configuration")
            check(sum(int(r["recurrent"]) for r in rows) == totals["recurrent"], "Repeated forms")
            check(sum(int(r["recurrent"])*int(r["intermediate"]) for r in rows) == totals["repeat_strict"],
                  "Repeated subsets")
            check(sum(bool(int(r["forced"] or 0)) for r in rows) == totals["ancient"], "Ancient forms")
    return doc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write needs --archive")
    result = verify(args.archive, args.write)
    print("Verified markers, configurations and controls for", len(result["regions"]), "regions")
