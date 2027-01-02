"""Standalone standard-library verifier for Step 3 combined densification + kin integration benchmark."""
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
    doc = json.loads((HERE / "integrated_recognition.json").read_bytes())
    if _sha256(HERE / "INTEGRATED_RECOGNITION_DESIGN.md") != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if doc["reserve_spent"] != 0:
        raise SystemExit("Reserve must remain untouched")
    if set(doc["serial_determinism"]) != {"21", "22"}:
        raise SystemExit("Missing chr21/22 serial determinism digests")

    for key, fname in (("summary_tsv", "integrated_recognition_summary.tsv"), ("loci_tsv", "integrated_recognition_loci.tsv")):
        path = HERE / fname
        pin = doc["archive"][key]
        if path.stat().st_size != pin["bytes"] or _sha256(path) != pin["sha256"]:
            raise SystemExit(f"{fname} size or digest mismatch")
        with path.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        if len(rows) != pin["rows"]:
            raise SystemExit(f"{fname} row count mismatch")

    if archive is not None:
        tp = archive / "recognition_trials.json.gz"
        tpin = doc["archive"]["trials_json_gz"]
        if tp.stat().st_size != tpin["bytes"] or _sha256(tp) != tpin["sha256"]:
            raise SystemExit("Archived recognition_trials.json.gz mismatch")
        with gzip.open(tp, "rt", encoding="utf-8") as gz:
            dat = json.loads(gz.read())
        if len(dat["locus_stats"]) != doc["cohorts"]["loci_tested"]:
            raise SystemExit("Archived locus_stats count mismatch")

    c = doc["cohorts"]
    print(
        f"OK: integrated_recognition verified (loci={c['loci_tested']}, eval_kin={c['eval_kin_partial_udg']} "
        f"in {c['eval_kin_components']} comps, mc_parents={c['mc_parents_partial_udg']}, reserve_spent=0)"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    verify(ap.parse_args().archive)
