"""Verify compact carrier-search records offline, optionally replaying selection and archives."""
import argparse
import json
from math import isclose
from pathlib import Path
from tempfile import TemporaryDirectory

from records import ROOT, checked, digest, file_info, require, rows, table

EVIDENCE = ROOT / "evidence"
TRIALS = ("availability", "historical", "controls")


def read(name):
    return rows((EVIDENCE / (name + ".tsv")).read_bytes())


def verify_file(folder, row):
    info = file_info(folder / row["file"])
    require({k: str(v) for k, v in info.items()} == row, "Changed file: " + row["file"])


def verify_manifest():
    lines = (ROOT / "checksums.sha256").read_text(encoding="utf-8").splitlines()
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
        all_rows = [r for r in cov if r["track"] == track and r["scope"] == "all"]
        require(all_rows, f"Missing coverage for {track}")
        for row in all_rows:
            require(row["targets"] == rrow["targets"], f"Roster mismatch in {track}/{row['regime']}")
            require(int(row["targets"]) == int(row["supported"]) + int(row["abstained"]), "Abstention sum")
    for r in read("metrics"):
        n = int(r["targets"])
        require(isclose(int(r["top1_k"]) / n, float(r["top1"]), abs_tol=1e-5), "top1 ratio")
        require(isclose(int(r["top5_k"]) / n, float(r["top5"]), abs_tol=1e-5), "top5 ratio")
        require(isclose(int(r["rec5_k"]) / n, float(r["rec5"]), abs_tol=1e-5), "rec5 ratio")
        require(isclose(int(r["no_carrier_k"]) / n, float(r["no_carrier_fp"]), abs_tol=1e-5), "no_carrier ratio")
        require(isclose(int(r["half_k"]) / n, float(r["half_fp"]), abs_tol=1e-5), "half_fp ratio")
        require(isclose(int(r["p78_k"]) / n, float(r["p78_fp"]), abs_tol=1e-5), "p78_fp ratio")
        if r["same_site_fp"] != ".":
            sn = int(r["same_site_n"])
            require(isclose(int(r["same_site_k"]) / sn, float(r["same_site_fp"]), abs_tol=1e-5), "same_site ratio")
    for r in read("comparisons"):
        require(
            int(r["rank_better"]) + int(r["rank_worse"]) + int(r["rank_tied"]) == int(r["targets"]),
            "Paired rank counts",
        )
    print(f"Checked {count} compact carrier-search files and reconciled coverage, metrics and comparisons.")


def selection(release, roster_path):
    import nominate

    sources = nominate.read_sources(release, roster_path)
    plan, roster_rows, pool_rows = nominate.nominate(*sources)
    require(table(roster_rows) == (EVIDENCE / "roster.tsv").read_bytes(), "Roster mismatch")
    require(table(pool_rows) == (EVIDENCE / "pools.tsv").read_bytes(), "Pools mismatch")
    pin, = [r for r in read("binding") if r["file"] == "plan.json"]
    raw = (json.dumps(plan, sort_keys=True) + "\n").encode("utf-8")
    require(len(raw) == int(pin["bytes"]), "Plan byte size")
    checked(raw, pin["sha256"], "Nomination plan")
    print("Rebuilt 45-panel carrier-search plan and matched binding digest.")


def replay(archive):
    import summarize

    for row in read("archives"):
        verify_file(archive, row)
    data = summarize.read_archive(archive)
    with TemporaryDirectory() as tmp:
        summarize.write(archive, Path(tmp))
        for name in summarize.OUTPUTS:
            filename = name + ".tsv"
            require((Path(tmp) / filename).read_bytes() == (EVIDENCE / filename).read_bytes(), filename)
    print(f"Reproduced six carrier-search tables from {len(data['historical'])} historical and {len(data['controls'])} control rows.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, help="Folder with the three compressed trial tables")
    cli.add_argument("--release", type=Path, help="Pinned a836c695 release folder for selection replay")
    cli.add_argument("--roster", type=Path, help="Pinned merged_45panel/panel.tsv for selection replay")
    args = cli.parse_args()
    if bool(args.release) != bool(args.roster):
        cli.error("Supply --release and --roster together")
    compact()
    if args.release:
        selection(args.release, args.roster)
    if args.archive:
        replay(args.archive)


if __name__ == "__main__":
    main()
