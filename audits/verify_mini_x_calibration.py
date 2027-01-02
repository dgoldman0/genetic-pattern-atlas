"""Standalone standard-library verifier for `mini-Y` vs. `mini-X` empirical calibration."""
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
    doc = json.loads((HERE / "mini_x_calibration.json").read_bytes())
    if _sha256(HERE / "MINI_X_CALIBRATION_DESIGN.md") != doc["design_sha256"]:
        raise SystemExit("Design digest mismatch")
    if doc["reserve_spent"] != 0:
        raise SystemExit("Reserve must remain untouched")

    det = doc["serial_determinism"]
    for ch_key in ("chr21", "chr22", "chrX"):
        if ch_key not in det or not det[ch_key].get("byte_identical"):
            raise SystemExit(f"Missing or failed serial determinism on {ch_key}")

    for key, fname in (
        ("autosomal_loci_tsv", "mini_x_autosomal_loci.tsv"),
        ("chrx_branches_tsv", "mini_x_chrx_branches.tsv"),
        ("matched_windows_tsv", "mini_x_matched_windows.tsv"),
    ):
        path = HERE / fname
        pin = doc["archive"][key]
        if path.stat().st_size != pin["bytes"] or _sha256(path) != pin["sha256"]:
            raise SystemExit(f"{fname} size or digest mismatch")
        with path.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        if len(rows) != pin["rows"]:
            raise SystemExit(f"{fname} row count mismatch: {len(rows)} != {pin['rows']}")

    if doc["cohorts"]["n_stage_d_loci"] != 71:
        raise SystemExit(f"Expected 71 Stage D loci, got {doc['cohorts']['n_stage_d_loci']}")
    if doc["cohorts"]["n_coldspots"] != 14 or doc["cohorts"]["n_noncoldspots"] != 57:
        raise SystemExit("Unexpected coldspot / non-coldspot split")
    if doc["m4_regime_summaries"].get("chrx_span_uniform_71", {}).get("n") != 71:
        raise SystemExit("Missing or incomplete chrx_span_uniform_71 sensitivity control")

    if archive_dir is not None:
        dpath = archive_dir / "mini_x_calibration_detail.json.gz"
        pin = doc["archive"]["detail_json_gz"]
        if not dpath.is_file() or dpath.stat().st_size != pin["bytes"] or _sha256(dpath) != pin["sha256"]:
            raise SystemExit("Archived detail_json_gz missing or digest mismatch")
        with gzip.open(dpath, "rt", encoding="utf-8") as gz:
            det_doc = json.loads(gz.read())
        if len(det_doc["autosomal_loci_71"]) != 71:
            raise SystemExit("Archived detail autosomal locus count mismatch")
        if len(det_doc["chrx_branched"]) != doc["m3_chrx_discovery"]["n_replicated"]:
            raise SystemExit("Archived detail chrX branched count mismatch")

    m3 = doc["m3_chrx_discovery"]
    print(
        f"OK: mini_x_calibration verified (71 Stage D loci [14 coldspots, 57 non-coldspots], "
        f"chrX_branched={m3['n_replicated']}/{m3['n_nominated']} [null_max={m3['null_max_replicated']}], "
        f"strict_int_clonal={doc['m4_stage_d_strict_interior_clonal_count']}/71, "
        f"det=chr21+chr22+chrX, reserve_spent=0)"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=None)
    args = ap.parse_args()
    verify(args.archive)
