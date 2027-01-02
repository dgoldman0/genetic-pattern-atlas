"""Standalone standard-library verifier for the Akbari pattern-coherence QC audit."""
from __future__ import annotations

import argparse
from collections import Counter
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
    summary_path = HERE / "akbari_coherence.json"
    design_path = HERE / "AKBARI_COHERENCE_DESIGN.md"
    flags_path = HERE / "akbari_coherence_flags.tsv"

    doc = json.loads(summary_path.read_bytes())
    if _sha256(design_path) != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if set(doc["serial_determinism"]) != {"21", "22"}:
        raise SystemExit("Missing chr21/22 serial determinism digests")

    # Verify flagged table matches compact summary
    fpin = doc["archive"]["flags_tsv"]
    if flags_path.stat().st_size != fpin["bytes"] or _sha256(flags_path) != fpin["sha256"]:
        raise SystemExit("Flags table size or digest mismatch")
    with flags_path.open(encoding="utf-8") as f:
        flag_rows = list(csv.DictReader(f, delimiter="\t"))
    if len(flag_rows) != fpin["rows"]:
        raise SystemExit(f"Flags row count mismatch: {len(flag_rows)} vs {fpin['rows']}")

    tc = doc["akbari_overall"]["tier_counts"]
    if tc.get("qc_alert", 0) + tc.get("qc_watch", 0) + tc.get("pass", 0) != doc["cohorts"]["akbari_integrated"]:
        raise SystemExit("Tier counts do not sum to akbari_integrated")
    if tc.get("qc_alert", 0) + tc.get("qc_watch", 0) != len(flag_rows):
        raise SystemExit("Flagged rows do not equal qc_alert + qc_watch")
    fc = Counter(r["qc_tier"] for r in flag_rows)
    if fc["qc_alert"] != tc.get("qc_alert", 0) or fc["qc_watch"] != tc.get("qc_watch", 0):
        raise SystemExit("Flagged tier breakdown mismatch")

    # Verify breakdowns sum to total cohort
    for bname, groups in doc["akbari_breakdowns"].items():
        if sum(v["n"] for v in groups.values()) != doc["cohorts"]["akbari_integrated"]:
            raise SystemExit(f"Breakdown {bname} count mismatch")
        if sum(v["qc_alert"] for v in groups.values()) != tc.get("qc_alert", 0):
            raise SystemExit(f"Breakdown {bname} alert sum mismatch")

    # Optional full archive check
    if archive is not None:
        sq = archive / "sample_qc.tsv.gz"
        spin = doc["archive"]["sample_qc_tsv_gz"]
        if sq.stat().st_size != spin["bytes"] or _sha256(sq) != spin["sha256"]:
            raise SystemExit("Archived sample_qc.tsv.gz size or digest mismatch")
        with gzip.open(sq, "rt", encoding="utf-8") as gz:
            rows = list(csv.DictReader(gz, delimiter="\t"))
        expected = (
            doc["cohorts"]["atlas_fit_total"]
            + doc["cohorts"]["spike_in_total"]
            + doc["cohorts"]["akbari_integrated"]
        )
        if len(rows) != expected:
            raise SystemExit(f"Archived sample_qc.tsv.gz row count {len(rows)} != {expected}")
        ak_tiers = Counter(r["qc_tier"] for r in rows if r["cohort"] == "akbari")
        if dict(ak_tiers) != tc:
            raise SystemExit(f"Archived tier counts {dict(ak_tiers)} != {tc}")

    print(
        f"OK: akbari_coherence verified ({doc['cohorts']['akbari_integrated']} Akbari profiles: "
        f"{tc.get('qc_alert', 0)} alert, {tc.get('qc_watch', 0)} watch, {tc.get('pass', 0)} pass)"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    verify(ap.parse_args().archive)
