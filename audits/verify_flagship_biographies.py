"""Standalone standard-library verifier for Step 4 flagship pattern biographies."""
from __future__ import annotations

import argparse
import csv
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


def verify() -> None:
    doc = json.loads((HERE / "flagship_biographies.json").read_bytes())
    if _sha256(HERE / "FLAGSHIP_BIOGRAPHIES_DESIGN.md") != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if doc["reserve_spent"] != 0:
        raise SystemExit("Reserve must remain untouched")
    if not doc.get("repeat_determinism_sha256"):
        raise SystemExit("Missing repeat determinism digest")

    for key, fname in (("chronology_tsv", "flagship_chronology.tsv"), ("haplotypes_tsv", "flagship_haplotypes.tsv")):
        path = HERE / fname
        pin = doc["archive"][key]
        if path.stat().st_size != pin["bytes"] or _sha256(path) != pin["sha256"]:
            raise SystemExit(f"{fname} size or digest mismatch")
        with path.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        if len(rows) != pin["rows"]:
            raise SystemExit(f"{fname} row count mismatch")

    fams = doc["families"]
    if set(fams) != {"1-ba496115", "1-f7a37959_denisovan", "20-61833610_unified", "core_d2aa7ce1340d6ebdfc98"}:
        raise SystemExit(f"Unexpected flagship family keys: {sorted(fams)}")
    print(
        f"OK: flagship_biographies verified (4 flagship targets, det={doc['repeat_determinism_sha256'][:12]}, "
        f"chron_rows={doc['archive']['chronology_tsv']['rows']}, hap_rows={doc['archive']['haplotypes_tsv']['rows']}, reserve_spent=0)"
    )


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    verify()
