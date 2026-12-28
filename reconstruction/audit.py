"""Check compact records, optionally rebuilding the selection and the five numerical tables."""
import argparse
from collections import defaultdict
from itertools import combinations
import json
from math import isclose
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

import nominate
from records import ROOT, checked, digest, file_info, require, rows, table

EVIDENCE = ROOT / "evidence"
TRIALS = ("availability", "historical", "calibration", "controls")


def read(name):
    return rows((EVIDENCE / (name + ".tsv")).read_bytes())


def verify_manifest():
    lines = (ROOT / "checksums.sha256").read_text().splitlines()
    for line in lines:
        expected, name = line.split(maxsplit=1)
        require(digest(ROOT / name) == expected, name)
    for row in read("binding"):
        if row["file"] != "plan.json":
            verify_file(ROOT, row)
    return len(lines)


def verify_file(folder, row):
    info = file_info(folder / row["file"])
    require({k: str(v) for k, v in info.items()} == row, "Archive or source changed: " + row["file"])


def compact():
    count = verify_manifest()
    require([r["file"] for r in read("archives")] == [s + ".tsv.gz" for s in TRIALS], "Archive names")
    roster, = read("roster")
    whole, outside, *cohorts = read("coverage")
    require(whole["children"] == roster["children"], "Roster size")
    require(int(roster["preliminary"]) - int(roster["wrong_cohort"]) - int(roster["reused"])
            == int(roster["children"]), "Exclusions")
    for c in (whole, outside, *cohorts):
        require(int(c["children"]) == int(c["supported"])+int(c["abstained"]), "Abstentions")
        require(int(c["gaps"]) == sum(int(c[k]) for k in ("uncovered", "low_count", "rare", "n")),
                "Unavailable markers")
        require(int(c["scored"]) <= int(c["n"]) <= int(c["covered"]), "Scored markers")
    for field in ("children", "supported", "scored", "gaps", "covered", "n"):
        require(int(whole[field]) == sum(int(r[field]) for r in cohorts), "Cohort totals")
        require(int(outside[field]) == sum(int(r[field]) for r in cohorts
                                            if r["scope"] != "carpathian_migration"), "Cohort exclusion")
    for r in read("comparisons"):
        coverage = whole if r["scope"] == "all" else outside
        require(r["children"] == coverage["supported"] and r["n"] == coverage["scored"], "Comparison count")
        require(sum(int(r[k]) for k in ("improved", "worse", "tied")) == int(r["children"]), "Paired results")
        require(isclose(1-float(r["joint"])/float(r["other"]), float(r["reduction"]), abs_tol=1e-9),
                "Relative error reduction")
    require([r["result"] for r in read("decisions")] == ["unresolved"]*3+["pass"]*3, "Decisions")
    print(f"Checked {count} compact reconstruction files and the selection and comparison totals.")


def independent_inventory(edges, people, held):
    """Enumerate via full neighbor lists and test possible starts, without interval joins."""
    adjacent = defaultdict(set)
    for a, b in edges:
        adjacent[a].add(b)
        adjacent[b].add(a)
    clean = {u for u, x in people.items() if x["review"] == "none" and not x["reserved"]} - held
    for row in read("intervals"):
        size = int(row["people"])
        spans = {e: list(nominate.intervals(x, row["source"] == "selected")) for e, x in edges.items()}
        counts = [0, 0, 0]
        for a, neighbors in adjacent.items():
            for others in combinations((b for b in neighbors if b > a), size-1):
                group = {a, *others}
                if any(group - {b} - adjacent[b] for b in others):
                    continue
                windows = [spans[p] for p in combinations(sorted(group), 2)]
                starts = {(c, l) for w in windows for c, l, r in w if r-l >= 8}

                def fits(length):
                    return any(all(any(ch == c and left <= u and right >= u+length
                                       for ch, left, right in w) for w in windows)
                               for c, u in starts)

                if fits(8):
                    counts[0] += 1
                    if group <= clean:
                        counts[1] += 1
                        counts[2] += fits(24)
        require(counts == [int(row[k]) for k in ("groups_8cm", "eligible_8cm", "eligible_24cm")],
                "Independent interval count")


def selection(release, bundle):
    sources = nominate.read_sources(release, bundle)
    plan, inventory = nominate.choose(*sources)
    require(table(inventory) == (EVIDENCE / "intervals.tsv").read_bytes(), "Interval totals")
    pin, = [r for r in read("binding") if r["file"] == "plan.json"]
    raw = (json.dumps(plan, sort_keys=True) + "\n").encode()
    require(len(raw) == int(pin["bytes"]), "Plan size")
    checked(raw, pin["sha256"], "Nomination plan")
    people, edges, _, _, held = sources
    independent_inventory(edges, people, held)
    print("Rebuilt all 131 preliminary choices and independently counted overlapping triples and quartets.")


def replay(archive):
    import summarize

    for row in read("archives"):
        verify_file(archive, row)
    data = summarize.read_archive(archive)
    cases = data["availability"]
    trials = data["historical"]
    eligible = {i for i, r in enumerate(cases) if min(int(r[k]) for k in ("n", "left", "right")) >= 20}
    require(eligible == {int(r["case"]) for r in trials}, "Independent eligibility check")
    for r in read("comparisons"):
        members = [t for t in trials if r["scope"] == "all" or
                   cases[int(t["case"])]["cohort"] != "carpathian_migration"]
        for source, result in (("joint", "joint"), (r["method"], "other")):
            expected = mean(float(t[source]) for t in members)
            require(isclose(expected, float(r[result]), abs_tol=1e-10), "Child-weighted means")
    for r in read("simulated"):
        controls = [t for t in data["controls"] if t["scenario"] == r["scenario"]]
        prefix = "tx_" if r["endpoint"] == "transmission" else ""
        for key in ("joint", "single", "pool", "population", "direct", "no_flanks"):
            expected = mean(float(t[prefix+key]) for t in controls)
            require(isclose(expected, float(r[key]), abs_tol=1e-10), "Control means")
    with TemporaryDirectory() as tmp:
        summarize.write(archive, Path(tmp))
        for name in summarize.OUTPUTS:
            filename = name + ".tsv"
            require((Path(tmp) / filename).read_bytes() == (EVIDENCE / filename).read_bytes(), filename)
    print(f"Reproduced five tables from {len(trials)} children and {len(data['controls'])} simulations.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, help="Folder with the four compressed trial tables")
    cli.add_argument("--release", type=Path, help="Regional release folder for a selection replay")
    cli.add_argument("--bundle", type=Path, help="Published four-study evidence ZIP for a selection replay")
    args = cli.parse_args()
    if bool(args.bundle) != bool(args.release):
        cli.error("Supply both --release and --bundle to replay the selections")
    compact()
    if args.release:
        selection(args.release, args.bundle)
    if args.archive:
        replay(args.archive)


if __name__ == "__main__":
    main()
