"""Standalone standard-library verifier for Stage E reverse discovery and Track 5 audit."""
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
    doc = json.loads((HERE / "akbari_discovery.json").read_bytes())
    if _sha256(HERE / "AKBARI_DISCOVERY_DESIGN.md") != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if doc["cohort"]["reserve_spent"] != 0:
        raise SystemExit("Reserve must remain untouched")
    if len(doc["serial_determinism"]) != 2:
        raise SystemExit("Expected 2 serial determinism chromosome digests")
    if any(doc["suspended"].values()):
        raise SystemExit(f"Shuffled control suspension flagged: {doc['suspended']}")

    for key, fname in (("novel_branches_tsv", "akbari_novel_branches.tsv"), ("ancient_only_tsv", "ancient_only_haplotypes.tsv")):
        path = HERE / fname
        pin = doc["archive"][key]
        if path.stat().st_size != pin["bytes"] or _sha256(path) != pin["sha256"]:
            raise SystemExit(f"{fname} size or digest mismatch")
        with path.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        if len(rows) != pin["rows"]:
            raise SystemExit(f"{fname} row count mismatch")

    if archive is not None:
        lp = archive / "akbari_discovery_ledger.json.gz"
        lpin = doc["archive"]["ledger_json_gz"]
        if lp.stat().st_size != lpin["bytes"] or _sha256(lp) != lpin["sha256"]:
            raise SystemExit("Archived akbari_discovery_ledger.json.gz mismatch")
        with gzip.open(lp, "rt", encoding="utf-8") as gz:
            led = json.loads(gz.read())
        if len(led["track5_flagged"]) != doc["track5_ancient_only"]["flagged_count"]:
            raise SystemExit("Archived Track 5 flagged count mismatch")

    r = doc["decisions"]["real"]
    n = doc["novelty_vs_myf"]
    print(
        f"OK: akbari_discovery verified (T1 clear={r['tier1_clear']['admitted']} / nov_ivs={n['tier1_clear']['novel_merged_intervals']}, "
        f"T2B clear={r['tier2b_clear']['admitted']} / nov_ivs={n['tier2b_clear']['novel_merged_intervals']}, "
        f"T2B cold={r['tier2b_coldspot']['admitted']} / nov_ivs={n['tier2b_coldspot']['novel_merged_intervals']}, "
        f"Track5 flagged={doc['track5_ancient_only']['flagged_count']}, reserve_spent=0)"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    verify(ap.parse_args().archive)
