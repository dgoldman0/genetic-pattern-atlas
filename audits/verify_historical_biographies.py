"""Standalone standard-library verifier for the 101-family historical biography atlas."""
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
    doc = json.loads((HERE / "historical_biographies.json").read_bytes())
    if _sha256(HERE / "HISTORICAL_BIOGRAPHIES_DESIGN.md") != doc["design_sha256"]:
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
        ("catalog_tsv", "historical_biographies_catalog.tsv"),
        ("spatiotemporal_tsv", "historical_biographies_spatiotemporal.tsv"),
        ("survival_tsv", "historical_biographies_survival.tsv"),
    ):
        path = HERE / fname
        pin = doc["archive"][key]
        if path.stat().st_size != pin["bytes"] or _sha256(path) != pin["sha256"]:
            raise SystemExit(f"{fname} size or digest mismatch")
        with path.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        if len(rows) != pin["rows"]:
            raise SystemExit(f"{fname} row count mismatch: {len(rows)} != {pin['rows']}")

    c = doc["cohorts"]
    if c["n_primary_101"] != 101 or c["n_tier_a_30"] != 30 or c["n_stage_d_other_41"] != 41 or c["n_stage_e_novel_30"] != 30:
        raise SystemExit(f"Unexpected primary cohort counts: {c}")
    if c["n_companions"] != 1:
        raise SystemExit(f"Unexpected companion count: {c['n_companions']}")

    # Verify regime partition sums exactly to 101 primary loci
    reg_tot = sum(doc["summary_primary_101"]["regimes"].values())
    if reg_tot != 101:
        raise SystemExit(f"Primary regime counts sum to {reg_tot} != 101")

    if archive_dir is not None:
        dpath = archive_dir / "historical_biographies_detail.json.gz"
        pin = doc["archive"]["detail_json_gz"]
        if not dpath.is_file() or dpath.stat().st_size != pin["bytes"] or _sha256(dpath) != pin["sha256"]:
            raise SystemExit("Archived detail_json_gz missing or digest mismatch")
        with gzip.open(dpath, "rt", encoding="utf-8") as gz:
            det_doc = json.loads(gz.read())
        if len(det_doc["loci_detail"]) != 102:
            raise SystemExit(f"Archived detail count mismatch: {len(det_doc['loci_detail'])}")

    se = doc["stage_e_densification"]
    st = doc["spatiotemporal_controls"]
    print(
        f"OK: historical_biographies verified (primary_101=101 [30 TierA + 41 StageD + 30 StageE] + 1 companion, "
        f"EPO={gate['n_agree']}/{gate['n_overlap']} ({gate['concordance']:.5f}), "
        f"StageE_dens={se['n_total_passed']} [null_max={se['null_max_passed']}], "
        f"geo_pass={st['n_geo_holm_pass']}/{st['n_geo_tests']}, "
        f"temp_pass={st['n_temp_holm_pass']}/{st['n_temp_tests']} [null_max={st['temp_null_max_pass']}], "
        f"det=chr21+chr22, reserve_spent=0)"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    args = ap.parse_args()
    verify(args.archive)
