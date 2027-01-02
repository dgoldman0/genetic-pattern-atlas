"""Standalone standard-library verifier for `MINI_Y_TROUGH_SEARCH`.

Checks `audits/mini_y_trough_search.json`, `audits/mini_y_trough_loci.tsv`,
`audits/mini_y_trough_candidates.tsv`, and the compressed archives under
`--archive` (`mini_y_trough_detail.json.gz`, `trough_densification_markers.tsv.gz`)
without importing any third-party packages.
"""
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
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def _req(ok: bool, msg: str) -> None:
    if not ok:
        raise SystemExit(f"VERIFY FAILED: {msg}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, required=True, help="Directory holding mini_y_trough_detail.json.gz and trough_densification_markers.tsv.gz")
    args = ap.parse_args()

    summary_path = HERE / "mini_y_trough_search.json"
    design_path = HERE / "MINI_Y_TROUGH_SEARCH_DESIGN.md"
    loci_tsv = HERE / "mini_y_trough_loci.tsv"
    cands_tsv = HERE / "mini_y_trough_candidates.tsv"
    detail_gz = args.archive / "mini_y_trough_detail.json.gz"
    dens_gz = args.archive / "trough_densification_markers.tsv.gz"

    for p in (summary_path, design_path, loci_tsv, cands_tsv, detail_gz, dens_gz):
        _req(p.is_file(), f"Missing file: {p}")

    doc = json.loads(summary_path.read_text(encoding="utf-8"))
    _req(doc["study"] == "mini_y_trough_search", "Unexpected study tag")
    _req(doc["reserve_spent"] == 0, f"Reserve spent != 0: {doc['reserve_spent']}")
    _req(_sha256(design_path) == doc["design_sha256"], "Design SHA-256 mismatch")
    _req(doc["chroms"] == list(range(1, 23)), f"Expected chroms 1..22, got {doc['chroms']}")

    # Check artifact digests & sizes
    art = doc["artifacts"]
    _req(_sha256(loci_tsv) == art["loci_tsv_sha256"], "loci TSV SHA-256 mismatch")
    _req(_sha256(cands_tsv) == art["candidates_tsv_sha256"], "candidates TSV SHA-256 mismatch")
    _req(_sha256(detail_gz) == art["detail_json_gz_sha256"], "detail archive SHA-256 mismatch")
    _req(detail_gz.stat().st_size == art["detail_json_gz_bytes"], "detail archive size mismatch")
    _req(_sha256(dens_gz) == art["dens_markers_tsv_gz_sha256"], "dens markers archive SHA-256 mismatch")
    _req(dens_gz.stat().st_size == art["dens_markers_tsv_gz_bytes"], "dens markers archive size mismatch")

    # Check serial determinism & null controls
    det = doc["serial_determinism"]
    _req(det["all_byte_identical"] is True, "Serial determinism flag not True")
    _req(det["chroms"] == [21, 22], f"Unexpected serial check chroms: {det['chroms']}")
    _req(doc["stage1_null_summary"]["branched_null_max"] == 0, "Non-zero Stage 1 branched null")
    _req(doc["stage1_null_summary"]["nested_null_max"] == 0, "Non-zero Stage 1 nested null")
    _req(doc["stage2_densification"]["null_max"] == 0, "Non-zero Stage 2 densification null")

    # Recount compact TSVs
    with loci_tsv.open(encoding="utf-8") as f:
        loci_rows = list(csv.DictReader(f, delimiter="\t"))
    with cands_tsv.open(encoding="utf-8") as f:
        cand_rows = list(csv.DictReader(f, delimiter="\t"))

    s3 = doc["stage3_regime_summary"]
    _req(len(loci_rows) == s3["n_branched_admitted"], "loci TSV row count mismatch")
    reg_cnt = Counter(r["regime"] for r in loci_rows)
    _req(dict(sorted(reg_cnt.items())) == s3["by_regime"], "Regime distribution mismatch")

    my_rows = [r for r in loci_rows if r["passes_mini_y"] == "1"]
    my_clean = [r for r in my_rows if r["paralog_hwe_flag"] == "0"]
    my_flag = [r for r in my_rows if r["paralog_hwe_flag"] == "1"]
    nm_rows = [r for r in loci_rows if r["close_near_miss"] == "1"]
    _req(len(my_rows) == s3["n_mini_y_total"], "mini-Y total mismatch")
    _req(len(my_clean) == s3["n_mini_y_hwe_clean"], "mini-Y HWE-clean mismatch")
    _req(len(my_flag) == s3["n_mini_y_hwe_flagged"], "mini-Y HWE-flagged mismatch")
    _req(len(nm_rows) == s3["n_close_near_misses"], "close near-miss mismatch")
    _req(len(cand_rows) == len(my_rows) + len(nm_rows), "candidates TSV count mismatch")
    _req(len(doc["mini_y_hwe_clean_loci"]) == len(my_clean), "JSON mini_y_hwe_clean_loci length mismatch")

    # Verify every mini-Y row strictly satisfies canonical DEFINITIONS.md gates
    for r in my_rows:
        _req(int(r["n_br_int"]) >= 5, f"mini-Y n_br_int < 5: {r['def_id']}")
        _req(float(r["br_int_f4_688"]) <= 0.10, f"mini-Y br_int_f4 > 0.10: {r['def_id']}")
        _req(float(r["br_int_dprime_688"]) >= 0.95, f"mini-Y br_int_dprime < 0.95: {r['def_id']}")
        _req(float(r["recomb_frac_int"]) <= 0.02, f"mini-Y recomb_frac_int > 0.02: {r['def_id']}")
        _req(float(r["ab_frac"]) <= 0.005, f"mini-Y ab_frac > 0.005: {r['def_id']}")
        _req(int(r["n_int_xover_clusters"]) == 0, f"mini-Y int_xover_clusters != 0: {r['def_id']}")

    # Recount compressed archive contents
    with gzip.open(detail_gz, "rt", encoding="utf-8") as f:
        detail = json.loads(f.read())
    _req(len(detail["branched_scored"]) == s3["n_branched_admitted"], "detail branched count mismatch")
    _req(len(detail["nested_scored"]) == s3["n_nested_admitted"], "detail nested count mismatch")
    n_tr_tot = sum(len(v) for v in detail["troughs_by_chrom"].values())
    _req(n_tr_tot == doc["trough_landscape"]["n_troughs"], "detail trough count mismatch")
    n_cl_nst = sum(1 for r in detail["nested_scored"] if r["clonal_nested"])
    _req(n_cl_nst == s3["n_nested_clonal_hwe_clean"], "detail clonal nested count mismatch")

    with gzip.open(dens_gz, "rt", encoding="utf-8") as f:
        dens_rows = list(csv.DictReader(f, delimiter="\t"))
    _req(len(dens_rows) == doc["stage2_densification"]["n_replicated_markers"], "dens markers count mismatch")
    _req(sum(1 for r in dens_rows if r["side"] == "inside") == doc["stage2_densification"]["n_inside"], "dens inside mismatch")

    print(
        f"PASS: mini_y_trough_search verified | troughs={n_tr_tot} windows={doc['trough_landscape']['n_search_windows']} | "
        f"branched={s3['n_branched_admitted']} (mini_y_clean={s3['n_mini_y_hwe_clean']}, mini_y_flagged={s3['n_mini_y_hwe_flagged']}, "
        f"mini_x={reg_cnt.get('mini_x', 0)}, broad={reg_cnt.get('broad_window', 0)}, near_miss={s3['n_close_near_misses']}) | "
        f"nested={s3['n_nested_admitted']} (clonal_clean={n_cl_nst}) | dens={len(dens_rows)} | "
        f"null_max=0/0/0 | det=chr21+chr22 | reserve_spent=0"
    )


if __name__ == "__main__":
    main()
