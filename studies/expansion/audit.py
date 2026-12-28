"""Verify compact records offline, optionally replaying selection and numerical archives."""
import argparse
import json
from math import isclose
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

from records import ROOT, checked, digest, file_info, require, rows, table

EVIDENCE = ROOT / "evidence"
TRIALS = ("availability", "historical", "calibration", "controls")


def read(name):
    return rows((EVIDENCE / (name + ".tsv")).read_bytes())


def verify_file(folder, row):
    info = file_info(folder / row["file"])
    require({k: str(v) for k, v in info.items()} == row, "Changed file: " + row["file"])


def verify_manifest():
    lines = (ROOT / "checksums.sha256").read_text().splitlines()
    for line in lines:
        expected, name = line.split(maxsplit=1)
        require(digest(ROOT / name) == expected, name)
    for row in read("binding"):
        if row["file"] != "plan.json":
            verify_file(ROOT, row)
    return len(lines)


def compact():
    count = verify_manifest()
    require([r["file"] for r in read("archives")] == [s + ".tsv.gz" for s in TRIALS], "Archive names")
    roster = {r["track"]: r for r in read("roster")}
    cov = read("coverage")
    for track, rrow in roster.items():
        trows = [r for r in cov if r["track"] == track]
        whole = next(r for r in trows if r["scope"] == "all")
        outside = next(r for r in trows if r["scope"] == "outside")
        cohorts = [r for r in trows if r["scope"] not in ("all", "outside", "unseen")]
        require(whole["children"] == rrow["children"], f"Roster size mismatch in {track}")
        require(int(rrow["preliminary"]) - int(rrow["reused"]) == int(rrow["children"]), "Reuse count")
        for c in (whole, outside, *cohorts):
            require(int(c["children"]) == int(c["elig_supported"]) + int(c["elig_abstained"]), "Abstentions")
            require(int(c["gaps"]) == int(c["uncovered"]) + int(c["covered"]), "Gaps")
            require(int(c["covered"]) == sum(int(c[k]) for k in (
                "low_count", "common_covered", "rare_covered", "singleton_covered", "uniform_covered")),
                "Band totals")
        for field in ("children", "elig_supported", "elig_scored", "comm_supported", "comm_scored",
                      "rare_scored", "gaps", "covered"):
            require(int(whole[field]) == sum(int(r[field]) for r in cohorts), f"Cohort sum {field}")
            require(int(outside[field]) == sum(int(r[field]) for r in cohorts
                                               if r["scope"] != "carpathian_migration"),
                    f"Outside sum {field}")
    for r in read("comparisons"):
        if r["joint"] != "." and r["other"] != ".":
            require(sum(int(r[k]) for k in ("improved", "worse", "tied")) == int(r["children"]), "Paired counts")
            require(isclose(1.0 - float(r["joint"]) / float(r["other"]), float(r["reduction"]), abs_tol=1e-9),
                    "Relative reduction")
    for r in read("upgrade"):
        if r["integrated"] != "." and r["pilot"] != ".":
            require(sum(int(r[k]) for k in ("improved", "worse", "tied")) == int(r["children"]), "Upgrade counts")
            require(isclose(1.0 - float(r["integrated"]) / float(r["pilot"]), float(r["reduction"]), abs_tol=1e-9),
                    "Upgrade reduction")
    print(f"Checked {count} compact expansion files and reconciled coverage, comparisons and upgrades.")


def selection(release, roster_path, pilot_plan, pilot_roster):
    import nominate

    kids = nominate.pilot_children(pilot_plan, pilot_roster)
    sources = nominate.read_sources(release, roster_path)
    plan, roster_rows = nominate.nominate(*sources, kids)
    require(table(roster_rows) == (EVIDENCE / "roster.tsv").read_bytes(), "Roster table mismatch")
    pin, = [r for r in read("binding") if r["file"] == "plan.json"]
    raw = (json.dumps(plan, sort_keys=True) + "\n").encode("utf-8")
    require(len(raw) == int(pin["bytes"]), "Plan byte size")
    checked(raw, pin["sha256"], "Nomination plan")
    print("Rebuilt 45-panel nomination plan and matched binding digest.")


def replay(archive):
    import summarize

    for row in read("archives"):
        verify_file(archive, row)
    data = summarize.read_archive(archive)
    by_tc = {(r["track"], int(r["case"])): r for r in data["availability"]}
    # Independent check of child-weighted comparison means
    for r in read("comparisons"):
        if r["joint"] == ".":
            continue
        sub = [
            h for h in data["historical"]
            if h["track"] == r["track"] and h["view"] == r["view"] and h[r["method"]] != "."
            and (r["scope"] == "all"
                 or (r["scope"] == "outside" and by_tc[r["track"], int(h["case"])]["cohort"] != "carpathian_migration")
                 or (r["scope"] == "unseen" and int(by_tc[r["track"], int(h["case"])]["unseen"])))
        ]
        require(len(sub) == int(r["children"]), "Comparison child count")
        require(isclose(mean(float(h["joint"]) for h in sub), float(r["joint"]), abs_tol=1e-10), "Joint mean")
        require(isclose(mean(float(h[r["method"]]) for h in sub), float(r["other"]), abs_tol=1e-10), "Other mean")
    with TemporaryDirectory() as tmp:
        summarize.write(archive, Path(tmp))
        for name in summarize.OUTPUTS:
            filename = name + ".tsv"
            require((Path(tmp) / filename).read_bytes() == (EVIDENCE / filename).read_bytes(), filename)
    print(f"Reproduced six expansion tables from {len(data['historical'])} views and {len(data['controls'])} controls.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, help="Folder with the four compressed trial tables")
    cli.add_argument("--release", type=Path, help="Pinned a836c695 release folder for selection replay")
    cli.add_argument("--roster", type=Path, help="Pinned merged_45panel/panel.tsv for selection replay")
    cli.add_argument("--pilot-plan", type=Path, help="Frozen pilot plan.json for unseen-group partition")
    cli.add_argument("--pilot-roster", type=Path, help="Study 63 target_32panel_dated/panel.tsv")
    args = cli.parse_args()
    sel_args = (args.release, args.roster, args.pilot_plan, args.pilot_roster)
    if any(sel_args) and not all(sel_args):
        cli.error("Supply --release, --roster, --pilot-plan and --pilot-roster together")
    compact()
    if args.release:
        selection(*sel_args)
    if args.archive:
        replay(args.archive)


if __name__ == "__main__":
    main()
