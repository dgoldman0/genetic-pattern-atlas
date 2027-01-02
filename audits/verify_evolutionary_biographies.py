"""Standalone standard-library verifier for Tier A evolutionary biographies."""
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


def verify(archive_dir: Path | None = None) -> None:
    doc = json.loads((HERE / "evolutionary_biographies.json").read_bytes())
    if _sha256(HERE / "EVOLUTIONARY_BIOGRAPHIES_DESIGN.md") != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if doc["reserve_spent"] != 0:
        raise SystemExit("Reserve must remain untouched")

    gate = doc["epo_vs_ape_gate"]
    if gate["concordance"] < 0.99:
        raise SystemExit(f"EPO concordance gate missed: {gate['concordance']}")

    det = doc["serial_determinism"]
    for ch_key in ("chr21", "chr22"):
        if ch_key not in det or not det[ch_key].get("byte_identical"):
            raise SystemExit(f"Missing or failed serial determinism on {ch_key}")

    for key, fname in (
        ("summary_tsv", "evolutionary_biographies_summary.tsv"),
        ("haplotypes_tsv", "evolutionary_biographies_haplotypes.tsv"),
        ("chronology_tsv", "evolutionary_biographies_chronology.tsv"),
    ):
        path = HERE / fname
        pin = doc["archive"][key]
        if path.stat().st_size != pin["bytes"] or _sha256(path) != pin["sha256"]:
            raise SystemExit(f"{fname} size or digest mismatch")
        with path.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        if len(rows) != pin["rows"]:
            raise SystemExit(f"{fname} row count mismatch: {len(rows)} != {pin['rows']}")

    loci = doc["loci"]
    p30 = [k for k, v in loci.items() if v["cohort"] == "primary_30"]
    c2 = [k for k, v in loci.items() if v["cohort"] == "companions_2"]
    if len(p30) != 30 or set(c2) != {"comp_1_66002b23", "comp_20_61833610"}:
        raise SystemExit(f"Unexpected cohort counts: primary_30={len(p30)}, companions={c2}")

    # Reconcile cohort tallies from individual locus records
    for cname, lids in (("primary_30", p30), ("dense_ge20_26", [k for k in p30 if loci[k]["dense_ge20"]]), ("companions_2", c2)):
        recorded = doc["cohort_summaries"][cname]
        if recorded["n_loci"] != len(lids):
            raise SystemExit(f"Cohort {cname} count mismatch")

    if archive_dir is not None:
        dpath = archive_dir / "evolutionary_biographies_detail.json.gz"
        pin = doc["archive"]["detail_json_gz"]
        if not dpath.is_file() or dpath.stat().st_size != pin["bytes"] or _sha256(dpath) != pin["sha256"]:
            raise SystemExit("Archived detail_json_gz missing or digest mismatch")
        with gzip.open(dpath, "rt", encoding="utf-8") as gz:
            det_doc = json.loads(gz.read())
        if set(det_doc["loci_detail"]) != set(loci):
            raise SystemExit("Archived detail locus keys mismatch")

    hc = doc["holocene_controls"]
    print(
        f"OK: evolutionary_biographies verified (primary_30=30, companions_2=2, "
        f"EPO={gate['n_agree']}/{gate['n_overlap']} ({gate['concordance']:.5f}), "
        f"sc_pass={hc['n_subclade_holm_pass']}/{hc['n_subclade_tests']}, "
        f"fd_pass={hc['n_flank_decay_holm_pass']}/{hc['n_flank_decay_tests']}, "
        f"det=chr21+chr22, reserve_spent=0)"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    args = ap.parse_args()
    verify(args.archive)
