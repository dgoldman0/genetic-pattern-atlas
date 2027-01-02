"""Standalone standard-library verifier for the Stage B Akbari families transfer audit."""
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
    doc = json.loads((HERE / "akbari_families.json").read_bytes())
    if _sha256(HERE / "AKBARI_FAMILIES_DESIGN.md") != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if set(doc["serial_determinism"]) != {"21", "22"}:
        raise SystemExit("Missing chr21/22 serial determinism digests")
    if doc["cohort"]["reserve_spent"] != 0:
        raise SystemExit("Reserve must remain untouched")

    tsv_path = HERE / "akbari_partial_branches.tsv"
    tpin = doc["archive"]["partial_branches_tsv"]
    if tsv_path.stat().st_size != tpin["bytes"] or _sha256(tsv_path) != tpin["sha256"]:
        raise SystemExit("Partial branches TSV size or digest mismatch")
    with tsv_path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != tpin["rows"] or len(rows) != doc["t2b_partial"]["all"]["tested"]:
        raise SystemExit("Partial branches row count mismatch")

    pred = sum(r["prediction_pass"] == "1" for r in rows)
    comp = sum(r["competition_pass"] == "1" for r in rows)
    both = sum(r["prediction_pass"] == "1" and r["competition_pass"] == "1" for r in rows)
    st = doc["t2b_partial"]["all"]
    if (pred, comp, both) != (st["pred_passed"], st["comp_passed"], st["both_passed"]):
        raise SystemExit("TSV pass counts disagree with summary JSON")

    if archive is not None:
        lg = archive / "akbari_families_ledger.json.gz"
        lpin = doc["archive"]["ledger_json_gz"]
        if lg.stat().st_size != lpin["bytes"] or _sha256(lg) != lpin["sha256"]:
            raise SystemExit("Archived ledger size or digest mismatch")
        raw = gzip.decompress(lg.read_bytes())
        if sha256(raw).hexdigest() != lpin["sha256_raw"]:
            raise SystemExit("Uncompressed ledger digest mismatch")
        led = json.loads(raw)
        if (
            len(led["t2b_partial"]) != doc["t2b_partial"]["all"]["tested"]
            or len(led["t1_primary"]) != doc["t1_primary"]["all_primary"]["tested"]
            or len(led["t2a"]) != doc["t2a"]["all"]["tested"]
        ):
            raise SystemExit("Ledger counts disagree with summary JSON")

    print(
        f"OK: akbari_families verified (T2B partial={st['tested']}: pred={pred}, comp={comp}, both={both}; "
        f"T1={doc['t1_primary']['all_primary']['passed_full']}/{doc['t1_primary']['all_primary']['tested']}; "
        f"T2A={doc['t2a']['all']['passed']}/{doc['t2a']['all']['tested']})"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    verify(ap.parse_args().archive)
