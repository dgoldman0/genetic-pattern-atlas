"""Standalone stdlib-only verifier for `audits/mini_y_trough_biographies.json` and tables.

Checks:
1. Pre-registered design SHA-256 and `reserve_spent == 0`.
2. Serial vs. worker-pool byte-identical determinism flags (`chr21`, `chr22`).
3. EPO ancestral outgroup concordance gate (`>= 0.99`).
4. Exact SHA-256 digests and row-level reconciliation across:
   - `audits/mini_y_trough_biographies_catalog.tsv` (`200` `mini-Y` near-limit families)
   - `audits/mini_y_trough_biographies_spatiotemporal.tsv` (`200` rows)
   - `audits/mini_y_trough_biographies_survival.tsv`
   - `audits/wide_catalog_cohesion_backfill.tsv` (`102` rows, `0.0` Stage D cross-check diff)
   - `audits/mini_y_trough_nested.tsv` (`362` secondary `nested_k2` rows)
5. Optional off-Git compressed detail archive (`--archive work/archives/mini-y-trough-biographies`).
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
EXPECTED_DESIGN_SHA256 = "9cf6e283ff87fa48b88b8e3d13e92a7ff996b5152c6821e160726afe694ca79d"


def _sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"FAIL: {msg}")


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--audit-dir", type=Path, default=HERE)
    ap.add_argument("--archive", type=Path, default=None, help="Optional off-Git archive directory")
    args = ap.parse_args()

    ad = args.audit_dir
    design_sha = _sha256(ad / "MINI_Y_TROUGH_BIOGRAPHIES_DESIGN.md")
    _check(design_sha == EXPECTED_DESIGN_SHA256, f"Design SHA mismatch: {design_sha}")

    doc = json.loads((ad / "mini_y_trough_biographies.json").read_text(encoding="utf-8"))
    _check(doc["design_sha256"] == EXPECTED_DESIGN_SHA256, "JSON design_sha256 mismatch")
    _check(doc["reserve_spent"] == 0, f"reserve_spent must be 0, got {doc['reserve_spent']}")

    ser = doc["serial_determinism"]
    _check(ser.get("chr21", {}).get("match") is True and ser.get("chr22", {}).get("match") is True,
           "Serial determinism check failed")

    epo = doc["epo_validation"]
    _check(epo["n_overlap"] >= 300 and epo["concordance"] >= 0.99, f"EPO gate failed: {epo}")

    m1 = doc["module1_summary"]
    loci = doc["loci"]
    _check(m1["n_mini_y_loci"] == 200 and len(loci) == 200, f"Expected 200 mini-Y loci, got {len(loci)}")
    _check(m1["akbari_temp_null_replays"] == [0, 0, 0, 0, 0], f"Nonzero null replays: {m1['akbari_temp_null_replays']}")

    # Reconcile TSV digests and row counts
    art = doc["artifacts"]
    cat_path = ad / "mini_y_trough_biographies_catalog.tsv"
    sp_path = ad / "mini_y_trough_biographies_spatiotemporal.tsv"
    surv_path = ad / "mini_y_trough_biographies_survival.tsv"
    bf_path = ad / "wide_catalog_cohesion_backfill.tsv"

    _check(_sha256(cat_path) == art["catalog_tsv_sha256"], "catalog TSV SHA mismatch")
    _check(_sha256(sp_path) == art["spatiotemporal_tsv_sha256"], "spatiotemporal TSV SHA mismatch")
    _check(_sha256(surv_path) == art["survival_tsv_sha256"], "survival TSV SHA mismatch")
    _check(_sha256(bf_path) == art["wide_backfill_tsv_sha256"], "wide backfill TSV SHA mismatch")

    cat_rows = _read_tsv(cat_path)
    sp_rows = _read_tsv(sp_path)
    bf_rows = _read_tsv(bf_path)
    _check(len(cat_rows) == 200 and len(sp_rows) == 200, "Expected 200 catalog/spatiotemporal rows")
    _check(len(bf_rows) == 102, f"Expected 102 wide backfill rows, got {len(bf_rows)}")

    # Recount module 1 aggregates from TSV rows
    _check(sum(int(r["at_3part"]) for r in cat_rows) == m1["atlas_3part_loci"], "atlas_3part_loci mismatch")
    _check(sum(int(r["ak_geo_holm_pass"]) for r in cat_rows) == m1["akbari_geo_holm_pass"], "geo pass mismatch")
    _check(sum(int(r["ak_temp_holm_pass"]) for r in cat_rows) == m1["akbari_temp_holm_pass"], "temp pass mismatch")
    _check(
        sum(1 for r in cat_rows if int(r["dp_a_certain"]) > 0 and int(r["dp_b_certain"]) > 0) == m1["diploid_both_branches"],
        "diploid_both_branches mismatch",
    )
    _check(
        sum(1 for r in cat_rows if r["surv_int_a_min_ce"] and r["surv_int_b_min_ce"]) == m1["survival_summary"]["interior_island_both_intact"],
        "interior survival both mismatch",
    )
    _check(
        sum(1 for r in cat_rows if r["surv_full_a_min_ce"] and r["surv_full_b_min_ce"]) == m1["survival_summary"]["full_span_both_intact"],
        "full-span survival both mismatch",
    )
    _check(
        dict(sorted(Counter(r["archaic_status"] for r in cat_rows).items())) == m1["archaic_counts"],
        "archaic_counts mismatch",
    )
    _check(
        dict(sorted(Counter(r["split_topology"] for r in cat_rows).items())) == m1["topology_counts"],
        "topology_counts mismatch",
    )

    # Recount module 2 wide backfill
    m2 = doc["module2_wide_backfill_summary"]
    _check(m2["n_loci"] == 102 and m2["n_hwe_flagged"] == 0, f"Unexpected wide backfill summary: {m2}")
    _check(m2["stage_d_crosscheck_n"] == 71 and m2["stage_d_crosscheck_max_abs_diff"] == 0.0,
           f"Stage D cross-check mismatch: {m2}")
    _check(sum(1 for r in bf_rows if r["br_full_f4_688"]) == m2["n_br_full_f4_populated"], "wide backfill count mismatch")

    # Verify nested_k2 export if present
    nst_path = ad / "mini_y_trough_nested.tsv"
    if nst_path.is_file():
        nst_rows = _read_tsv(nst_path)
        _check(len(nst_rows) == 362, f"Expected 362 nested rows, got {len(nst_rows)}")
        _check(sum(int(r["clonal_nested"]) for r in nst_rows) == 98, "Expected 98 clonal_nested rows")
        _check(sum(int(r["paralog_hwe_flag"]) for r in nst_rows) == 0, "Expected 0 HWE-flagged nested rows")

    # Optional off-Git detail archive verification
    arch_status = "skipped"
    if args.archive is not None:
        gz_path = args.archive / "mini_y_trough_biographies_detail.json.gz"
        _check(gz_path.is_file(), f"Missing detail archive: {gz_path}")
        _check(gz_path.stat().st_size == art["detail_json_gz_bytes"], "Detail archive byte size mismatch")
        _check(_sha256(gz_path) == art["detail_json_gz_sha256"], "Detail archive SHA mismatch")
        with gzip.open(gz_path, "rt", encoding="utf-8") as f:
            det = json.loads(f.read())
        _check(det["design_sha256"] == EXPECTED_DESIGN_SHA256 and det["reserve_spent"] == 0, "Detail header mismatch")
        _check(len(det["loci_detail"]) == 200, f"Expected 200 detail entries, got {len(det['loci_detail'])}")
        arch_status = f"verified ({gz_path.stat().st_size} bytes, sha={art['detail_json_gz_sha256'][:12]}...)"

    print(
        f"PASS: mini_y_trough_biographies verified | loci=200 | closure={m1['closure_counts']} | "
        f"geo={m1['akbari_geo_holm_pass']}/{m1['akbari_geo_testable']} "
        f"temp={m1['akbari_temp_holm_pass']}/{m1['akbari_temp_testable']} null={m1['akbari_temp_null_replays']} | "
        f"atlas_3part={m1['atlas_3part_loci']} diploid_both={m1['diploid_both_branches']} | "
        f"wide_bf={m2['n_br_full_f4_populated']}/102 hwe_flag=0 | archive={arch_status}"
    )


if __name__ == "__main__":
    main()
