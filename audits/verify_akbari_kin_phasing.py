"""Standalone standard-library verifier for Stage C Akbari kin phasing & UDG calibration."""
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
    doc = json.loads((HERE / "akbari_kin_phasing.json").read_bytes())
    if _sha256(HERE / "AKBARI_KIN_PHASING_DESIGN.md") != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if set(doc["serial_determinism"]) != {"21", "22"}:
        raise SystemExit("Missing chr21/22 serial determinism digests")
    if doc["reserve_protection"]["reserve_spent"] != 0:
        raise SystemExit("Reserve must remain untouched")

    tx_path = HERE / "akbari_branch_transmissions.tsv"
    tpin = doc["archive"]["branch_transmissions_tsv"]
    if tx_path.stat().st_size != tpin["bytes"] or _sha256(tx_path) != tpin["sha256"]:
        raise SystemExit("Branch transmissions TSV size or digest mismatch")
    with tx_path.open(encoding="utf-8") as f:
        tx_rows = list(csv.DictReader(f, delimiter="\t"))
    if len(tx_rows) != tpin["rows"]:
        raise SystemExit("Branch transmissions row count mismatch")
    both_cnt = sum(r["trio_both_tx"] == "1" for r in tx_rows)
    if both_cnt != doc["branch_phasing"]["summary"]["trio_both_branches_tx"]:
        raise SystemExit("Branch transmission both-branch count mismatch")
    all_po_both_cnt = sum(r["all_po_both"] == "1" for r in tx_rows)
    if all_po_both_cnt != doc["branch_phasing"]["summary"]["all_po_both_branches_defs"]:
        raise SystemExit("All-PO both-branch count mismatch")

    ped_path = HERE / "akbari_pedigree_summary.tsv"
    ppin = doc["archive"]["pedigree_summary_tsv"]
    if ped_path.stat().st_size != ppin["bytes"] or _sha256(ped_path) != ppin["sha256"]:
        raise SystemExit("Pedigree summary TSV size or digest mismatch")
    with ped_path.open(encoding="utf-8") as f:
        ped_rows = list(csv.DictReader(f, delimiter="\t"))
    if len(ped_rows) != ppin["rows"] or len(ped_rows) != doc["pedigree_resolution"]["verified_trios"]:
        raise SystemExit("Pedigree trio count mismatch")

    if archive is not None:
        pg = archive / "first_degree_pairs.tsv.gz"
        gpin = doc["archive"]["first_degree_pairs_tsv_gz"]
        if pg.stat().st_size != gpin["bytes"] or _sha256(pg) != gpin["sha256"]:
            raise SystemExit("Archived first_degree_pairs.tsv.gz mismatch")
        with gzip.open(pg, "rt", encoding="utf-8") as gz:
            p_rows = list(csv.DictReader(gz, delimiter="\t"))
        if len(p_rows) != gpin["rows"]:
            raise SystemExit("Archived pair count mismatch")

    pr = doc["pedigree_resolution"]
    print(
        f"OK: akbari_kin_phasing verified (PO={pr['class_counts'].get('PO', 0)}, FS={pr['class_counts'].get('FS', 0)}, "
        f"trios={pr['verified_trios']}, quartets={pr['verified_quartets']}, "
        f"trio_both_tx={both_cnt}/{len(tx_rows)})"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    verify(ap.parse_args().archive)
