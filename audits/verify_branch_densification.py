"""Standalone standard-library verifier for Stage D branch densification."""
from __future__ import annotations

import argparse
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(archive: Path | None = None) -> None:
    doc = json.loads((HERE / "branch_densification.json").read_bytes())
    if _sha256(HERE / "BRANCH_DENSIFICATION_DESIGN.md") != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if len(doc["serial_determinism"]) != 2:
        raise SystemExit("Expected 2 serial determinism chromosome digests")
    if doc["cohort"]["reserve_spent"] != 0:
        raise SystemExit("Reserve must remain untouched")

    loci_path = HERE / "branch_densification_loci.tsv"
    lpin = doc["archive"]["loci_tsv"]
    if loci_path.stat().st_size != lpin["bytes"] or _sha256(loci_path) != lpin["sha256"]:
        raise SystemExit("Loci TSV size or digest mismatch")
    with loci_path.open(encoding="utf-8") as f:
        lrows = list(csv.DictReader(f, delimiter="\t"))
    if len(lrows) != lpin["rows"] or len(lrows) != doc["loci_overview"]["total_loci"]:
        raise SystemExit("Loci row count mismatch")
    if sum(int(r["tv_passed"]) for r in lrows) != doc["arm_tv"]["passed"]:
        raise SystemExit("TV passed total mismatch")
    if sum(int(r["ti_passed"]) for r in lrows) != doc["arm_ti_partial_udg"]["passed"]:
        raise SystemExit("Ti passed total mismatch")

    if archive is not None:
        mp = archive / "densification_markers.tsv.gz"
        mpin = doc["archive"]["markers_tsv_gz"]
        if mp.stat().st_size != mpin["bytes"] or _sha256(mp) != mpin["sha256"]:
            raise SystemExit("Archived densification_markers.tsv.gz mismatch")
        with gzip.open(mp, "rt", encoding="utf-8") as gz:
            mrows = list(csv.DictReader(gz, delimiter="\t"))
        if len(mrows) != mpin["rows"]:
            raise SystemExit("Archived markers row count mismatch")

    print(
        f"OK: branch_densification verified (71 loci: TV passed={doc['arm_tv']['passed']}/{doc['arm_tv']['nominated']}, "
        f"Ti(partial-UDG) passed={doc['arm_ti_partial_udg']['passed']}/{doc['arm_ti_partial_udg']['nominated']}, "
        f"suspended={doc['suspended']})"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    verify(ap.parse_args().archive)
