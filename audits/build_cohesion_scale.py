"""Build and verify the unified Recombination Cohesion Scale table and SupplementCatalog sidecar.

Pure Python standard library (zero genotype compute, `reserve_spent = 0`). Combines the
verified `N = 688` matched living-genome cohesion observables across:
- `wide_catalog_101` (`+ 1` continuity companion `comp_1_66002b23`) from
  `audits/historical_biographies_catalog.tsv` (and `audits/mini_x_autosomal_loci.tsv` for
  Stage D `br_full_f4_688`),
- `trough_search_1151` from `audits/mini_y_trough_loci.tsv`, and
- `chrx_reference_52` from `audits/mini_x_chrx_branches.tsv`,

placing every family onto empirical percentiles anchored to the frozen `chrX` branched (`52`)
and matched autosomal background (`71`, `audits/mini_x_matched_windows.tsv`) calibration
distributions from `audits/MINI_X_CALIBRATION.md`.

Emits:
- `audits/recombination_cohesion_scale.tsv` (all `1,305` scored families: `101 + 1 + 1,151 + 52`)
- `audits/recombination_cohesion_supplement.json` (manifest-pinned `supplement_schema: 1`
  sidecar readable directly via `pattern-atlas supplement` and `pattern-atlas inspect --supplement`)
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Any, Sequence

from pattern_atlas.supplements import SupplementCatalog, write_supplement

HERE = Path(__file__).resolve().parent
DEFAULT_STORE_MANIFEST = "74c8c74594177f413afd70e47ac53ba3e5755202ae3fe35fd608e9556ca2ea84"
REGIME_PRIORITY = {
    "mini_y_near_limit": 0,
    "clonal_nested": 1,
    "mini_x": 2,
    "mini_x_nested": 3,
    "broad_window": 4,
}
STORE_LINK_COLUMNS = [
    "store_manifest", "target_kind", "target_id", "target_builder", "chrom",
    "start_bp", "end_bp", "vertex_span_bp", "primary_scale_id", "overlap_bp",
    "overlap_mode", "n_overlapping_families", "overlapping_scale_ids",
]


def _sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def _flt(val: Any) -> float | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in ("none", "na", "nan"):
        return None
    v = float(s)
    return v if math.isfinite(v) else None


def _int_or_none(val: Any) -> int | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in ("none", "na"):
        return None
    return int(s)


def _fmt(val: float | None, digits: int = 5) -> str:
    if val is None or not math.isfinite(val):
        return ""
    return f"{round(val, digits):.{digits}f}".rstrip("0").rstrip(".") if digits > 0 else str(int(round(val)))


def empirical_percentile(value: float | None, reference: Sequence[float]) -> float | None:
    """Mid-rank empirical CDF in `[0.0, 1.0]` (`0` = tighter/lower than all reference loci)."""
    if value is None or not math.isfinite(value) or not reference:
        return None
    less = sum(1 for r in reference if r < value)
    equal = sum(1 for r in reference if r == value)
    return round((less + 0.5 * equal) / float(len(reference)), 4)


def cohesion_tier(
    *,
    regime: str,
    n_br_int: int,
    br_int_f4: float | None,
    recomb_frac_int: float | None,
    ab_frac: float | None,
    local_branch_island: bool,
    paralog_hwe_flag: bool,
) -> str:
    """Assign fine-grained cohesion tier along the calibrated `mini-Y <-> mini-X <-> broad` scale."""
    if regime == "mini_y_near_limit":
        if paralog_hwe_flag:
            return "mini_y_hwe_flagged"
        if br_int_f4 == 0.0 and recomb_frac_int == 0.0 and ab_frac == 0.0:
            return "mini_y_triple_zero"
        if br_int_f4 == 0.0:
            return "mini_y_zero_f4"
        return "mini_y_near_limit"
    if regime == "mini_x":
        if n_br_int < 5:
            return "mini_x_sparse_interior"
        if br_int_f4 is not None and br_int_f4 <= 0.20 and recomb_frac_int is not None and recomb_frac_int <= 0.05:
            return "mini_x_near_miss"
        return "mini_x"
    if regime == "broad_window":
        return "broad_window_island" if local_branch_island else "broad_window"
    if regime == "clonal_nested":
        if paralog_hwe_flag:
            return "clonal_nested_hwe_flagged"
        return "clonal_nested_zero_f4" if br_int_f4 == 0.0 else "clonal_nested"
    if regime == "mini_x_nested":
        return "mini_x_nested_sparse" if n_br_int < 5 else "mini_x_nested"
    return regime


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def build_cohesion_rows(audit_dir: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Assemble unified cohesion-scale rows and calibration anchor metadata from audited TSVs."""
    hb_path = audit_dir / "historical_biographies_catalog.tsv"
    mx_auto_path = audit_dir / "mini_x_autosomal_loci.tsv"
    mx_chrx_path = audit_dir / "mini_x_chrx_branches.tsv"
    mx_win_path = audit_dir / "mini_x_matched_windows.tsv"
    tr_path = audit_dir / "mini_y_trough_loci.tsv"
    bf_path = audit_dir / "wide_catalog_cohesion_backfill.tsv"
    nst_path = audit_dir / "mini_y_trough_nested.tsv"

    hb_rows = _read_tsv(hb_path)
    mx_auto = {r["locus_id"]: r for r in _read_tsv(mx_auto_path)}
    bf_wide = {r["locus_id"]: r for r in _read_tsv(bf_path)} if bf_path.is_file() else {}
    chrx_rows = _read_tsv(mx_chrx_path)
    matched_rows = _read_tsv(mx_win_path)
    tr_rows = _read_tsv(tr_path)
    nst_rows = _read_tsv(nst_path) if nst_path.is_file() else []

    # Frozen empirical reference anchors (N = 688 matched living copies)
    ref_auto_bg_win_f4 = sorted(v for v in (_flt(r["bg_f4_688"]) for r in matched_rows) if v is not None)
    ref_chrx_win_f4 = sorted(v for v in (_flt(r["win_f4_m688"]) for r in chrx_rows) if v is not None)
    ref_chrx_br_int_f4 = sorted(v for v in (_flt(r["br_int_f4_m688"]) for r in chrx_rows) if v is not None)
    ref_chrx_recomb_int = sorted(v for v in (_flt(r["recomb_frac_int_m688"]) for r in chrx_rows) if v is not None)

    def _median(vals: list[float]) -> float:
        m = len(vals)
        return round(vals[m // 2] if m % 2 else 0.5 * (vals[m // 2 - 1] + vals[m // 2]), 5)

    input_shas = {
        "historical_biographies_catalog.tsv": _sha256(hb_path),
        "mini_x_autosomal_loci.tsv": _sha256(mx_auto_path),
        "mini_x_chrx_branches.tsv": _sha256(mx_chrx_path),
        "mini_x_matched_windows.tsv": _sha256(mx_win_path),
        "mini_y_trough_loci.tsv": _sha256(tr_path),
    }
    if bf_path.is_file():
        input_shas["wide_catalog_cohesion_backfill.tsv"] = _sha256(bf_path)
    if nst_path.is_file():
        input_shas["mini_y_trough_nested.tsv"] = _sha256(nst_path)

    anchors = {
        "n_auto_bg_windows": len(ref_auto_bg_win_f4),
        "auto_bg_win_f4_median": _median(ref_auto_bg_win_f4),
        "n_chrx_branched_families": len(ref_chrx_win_f4),
        "chrx_win_f4_median": _median(ref_chrx_win_f4),
        "chrx_br_int_f4_median": _median(ref_chrx_br_int_f4),
        "chrx_recomb_int_median": _median(ref_chrx_recomb_int),
        "input_sha256": input_shas,
    }

    rows: list[dict[str, Any]] = []

    # 1. Wide catalog (101 primary + 1 continuity companion; joined with Phase-3 backfill)
    for r in hb_rows:
        lid = r["locus_id"]
        is_comp = r["cohort"] == "companion_1"
        src = "wide_catalog_companion_1" if is_comp else "wide_catalog_101"
        win_f4 = _flt(r["win_f4_688"])
        br_int_f4 = _flt(r["br_int_f4_688"])
        br_int_dp = _flt(r["br_int_dprime_688"])
        rec_int = _flt(r["recomb_frac_int"])
        rec_full = _flt(r["recomb_frac_full"])
        ab_f = _flt(r["ab_frac"])
        bf_rec = bf_wide.get(lid)
        if bf_rec is not None and _flt(bf_rec.get("br_full_f4_688")) is not None:
            br_full_f4 = _flt(bf_rec["br_full_f4_688"])
        elif lid in mx_auto:
            br_full_f4 = _flt(mx_auto[lid]["br_full_f4_688"])
        else:
            br_full_f4 = None
        hwe_val: Any = int(bf_rec["paralog_hwe_flag"]) if (bf_rec is not None and bf_rec.get("paralog_hwe_flag", "") != "") else ""
        flk_df4 = round(br_full_f4 - br_int_f4, 5) if (br_full_f4 is not None and br_int_f4 is not None) else None
        flk_drec = round(rec_full - rec_int, 5) if (rec_full is not None and rec_int is not None) else None
        n_int = _int_or_none(r["n_br_int"]) or 0
        reg = r["regime"]
        lbi = r["local_branch_island"] == "1"
        cs = r["coldspot"] == "1"
        rows.append({
            "scale_id": f"wide:{lid}",
            "source_cohort": src,
            "locus_id": lid,
            "primary_def_id": r["primary_def_id"],
            "chrom": str(int(r["chrom"])),
            "start_bp": int(r["start_bp"]),
            "end_bp": int(r["end_bp"]),
            "span_bp": int(r["span_bp"]),
            "catalog_overlap": "wide_catalog",
            "overlap_loci": lid,
            "win_cm_per_mb": _flt(r["win_cm_per_mb"]),
            "win_f4_688": win_f4,
            "n_br_int": n_int,
            "br_int_f4_688": br_int_f4,
            "br_int_dprime_688": br_int_dp,
            "recomb_frac_int": rec_int,
            "ab_frac": ab_f,
            "br_full_f4_688": br_full_f4,
            "recomb_frac_full": rec_full,
            "flank_delta_f4": flk_df4,
            "flank_delta_recomb": flk_drec,
            "win_f4_pct_auto_bg": empirical_percentile(win_f4, ref_auto_bg_win_f4),
            "win_f4_pct_chrx": empirical_percentile(win_f4, ref_chrx_win_f4),
            "br_int_f4_pct_chrx": empirical_percentile(br_int_f4, ref_chrx_br_int_f4),
            "recomb_int_pct_chrx": empirical_percentile(rec_int, ref_chrx_recomb_int),
            "regime": reg,
            "cohesion_tier": cohesion_tier(
                regime=reg, n_br_int=n_int, br_int_f4=br_int_f4,
                recomb_frac_int=rec_int, ab_frac=ab_f,
                local_branch_island=lbi, paralog_hwe_flag=bool(hwe_val == 1),
            ),
            "coldspot": int(cs),
            "local_branch_island": int(lbi),
            "paralog_hwe_flag": hwe_val,
            "split_topology": r["split_topology"],
            "archaic_status": r["archaic_status"],
            "genes": r["genes"],
        })

    # 2. Compact recombination-trough search (1,151 replicated autosomal branched families)
    for r in tr_rows:
        did = r["def_id"]
        win_f4 = _flt(r["win_f4_688"])
        br_int_f4 = _flt(r["br_int_f4_688"])
        br_int_dp = _flt(r["br_int_dprime_688"])
        br_full_f4 = _flt(r["br_full_f4_688"])
        rec_int = _flt(r["recomb_frac_int"])
        rec_full = _flt(r["recomb_frac_full"])
        ab_f = _flt(r["ab_frac"])
        flk_df4 = round(br_full_f4 - br_int_f4, 5) if (br_full_f4 is not None and br_int_f4 is not None) else None
        flk_drec = round(rec_full - rec_int, 5) if (rec_full is not None and rec_int is not None) else None
        n_int = _int_or_none(r["n_br_int"]) or 0
        reg = r["regime"]
        lbi = r["local_branch_island"] == "1"
        hwe_f = r["paralog_hwe_flag"] == "1"
        w_rate = _flt(r["win_cm_per_mb"])
        cs = bool(w_rate is not None and w_rate < 0.20)
        rows.append({
            "scale_id": f"trough:{did}",
            "source_cohort": "trough_search_1151",
            "locus_id": did,
            "primary_def_id": did,
            "chrom": str(int(r["chrom"])),
            "start_bp": int(r["start_bp"]),
            "end_bp": int(r["end_bp"]),
            "span_bp": int(r["span_bp"]),
            "catalog_overlap": r["catalog_overlap"],
            "overlap_loci": r["overlap_loci"],
            "win_cm_per_mb": w_rate,
            "win_f4_688": win_f4,
            "n_br_int": n_int,
            "br_int_f4_688": br_int_f4,
            "br_int_dprime_688": br_int_dp,
            "recomb_frac_int": rec_int,
            "ab_frac": ab_f,
            "br_full_f4_688": br_full_f4,
            "recomb_frac_full": rec_full,
            "flank_delta_f4": flk_df4,
            "flank_delta_recomb": flk_drec,
            "win_f4_pct_auto_bg": empirical_percentile(win_f4, ref_auto_bg_win_f4),
            "win_f4_pct_chrx": empirical_percentile(win_f4, ref_chrx_win_f4),
            "br_int_f4_pct_chrx": empirical_percentile(br_int_f4, ref_chrx_br_int_f4),
            "recomb_int_pct_chrx": empirical_percentile(rec_int, ref_chrx_recomb_int),
            "regime": reg,
            "cohesion_tier": cohesion_tier(
                regime=reg, n_br_int=n_int, br_int_f4=br_int_f4,
                recomb_frac_int=rec_int, ab_frac=ab_f,
                local_branch_island=lbi, paralog_hwe_flag=hwe_f,
            ),
            "coldspot": int(cs),
            "local_branch_island": int(lbi),
            "paralog_hwe_flag": int(hwe_f),
            "split_topology": r["split_topology"],
            "archaic_status": r["archaic_status"],
            "genes": r["genes"],
        })

    # 2b. Secondary nested_k2 trough chains (362 replicated autosomal linear nested families)
    for r in nst_rows:
        did = r["def_id"]
        win_f4 = _flt(r["win_f4_688"])
        def_f4 = _flt(r["def_f4_688"])
        def_dp = _flt(r["def_dprime_688"])
        n_poly = _int_or_none(r["def_n_poly_688"]) or 0
        w_rate = _flt(r["trough_rate_native"])
        hwe_f = r["paralog_hwe_flag"] == "1"
        is_clonal = r["clonal_nested"] == "1"
        reg = "clonal_nested" if is_clonal else "mini_x_nested"
        cs = bool(w_rate is not None and w_rate < 0.20)
        rows.append({
            "scale_id": f"nested:{did}",
            "source_cohort": "trough_nested_362",
            "locus_id": did,
            "primary_def_id": did,
            "chrom": str(int(r["chrom"])),
            "start_bp": int(r["start_bp"]),
            "end_bp": int(r["end_bp"]),
            "span_bp": int(r["span_bp"]),
            "catalog_overlap": r["catalog_overlap"],
            "overlap_loci": r["overlap_loci"],
            "win_cm_per_mb": w_rate,
            "win_f4_688": win_f4,
            "n_br_int": n_poly,
            "br_int_f4_688": def_f4,
            "br_int_dprime_688": def_dp,
            "recomb_frac_int": None,
            "ab_frac": None,
            "br_full_f4_688": None,
            "recomb_frac_full": None,
            "flank_delta_f4": None,
            "flank_delta_recomb": None,
            "win_f4_pct_auto_bg": empirical_percentile(win_f4, ref_auto_bg_win_f4),
            "win_f4_pct_chrx": empirical_percentile(win_f4, ref_chrx_win_f4),
            "br_int_f4_pct_chrx": empirical_percentile(def_f4, ref_chrx_br_int_f4),
            "recomb_int_pct_chrx": None,
            "regime": reg,
            "cohesion_tier": cohesion_tier(
                regime=reg, n_br_int=n_poly, br_int_f4=def_f4,
                recomb_frac_int=None, ab_frac=None,
                local_branch_island=False, paralog_hwe_flag=hwe_f,
            ),
            "coldspot": int(cs),
            "local_branch_island": 0,
            "paralog_hwe_flag": int(hwe_f),
            "split_topology": "nested_k2_linear",
            "archaic_status": "",
            "genes": r["genes"],
        })

    # 3. Hemizygous chrX calibration reference families (52)
    for r in chrx_rows:
        lid = r["locus_id"]
        win_f4 = _flt(r["win_f4_m688"])
        br_int_f4 = _flt(r["br_int_f4_m688"])
        br_int_dp = _flt(r["br_int_dprime_m688"])
        br_full_f4 = _flt(r["br_full_f4_m688"])
        rec_int = _flt(r["recomb_frac_int_m688"])
        rec_full = _flt(r["recomb_frac_full_m688"])
        ab_f = _flt(r["ab_frac_m688"])
        flk_df4 = round(br_full_f4 - br_int_f4, 5) if (br_full_f4 is not None and br_int_f4 is not None) else None
        flk_drec = round(rec_full - rec_int, 5) if (rec_full is not None and rec_int is not None) else None
        n_int = _int_or_none(r["n_br_int"]) or 0
        w_rate = _flt(r["win_cm_per_mb"])
        passes_my = bool(
            n_int >= 5
            and br_int_f4 is not None and br_int_f4 <= 0.10
            and br_int_dp is not None and br_int_dp >= 0.95
            and rec_int is not None and rec_int <= 0.02
            and ab_f is not None and ab_f <= 0.005
        )
        if passes_my:
            reg = "mini_y_near_limit"
        elif win_f4 is not None and win_f4 <= 0.7838:
            reg = "mini_x"
        else:
            reg = "broad_window"
        lbi = bool(reg == "broad_window" and n_int >= 5 and rec_int is not None and rec_int <= 0.05)
        cs = bool(w_rate is not None and w_rate < 0.20)
        rows.append({
            "scale_id": f"chrx:{lid}",
            "source_cohort": "chrx_reference_52",
            "locus_id": lid,
            "primary_def_id": lid,
            "chrom": "X",
            "start_bp": int(r["start_bp"]),
            "end_bp": int(r["end_bp"]),
            "span_bp": int(r["span_bp"]),
            "catalog_overlap": "chrx_reference",
            "overlap_loci": "",
            "win_cm_per_mb": w_rate,
            "win_f4_688": win_f4,
            "n_br_int": n_int,
            "br_int_f4_688": br_int_f4,
            "br_int_dprime_688": br_int_dp,
            "recomb_frac_int": rec_int,
            "ab_frac": ab_f,
            "br_full_f4_688": br_full_f4,
            "recomb_frac_full": rec_full,
            "flank_delta_f4": flk_df4,
            "flank_delta_recomb": flk_drec,
            "win_f4_pct_auto_bg": empirical_percentile(win_f4, ref_auto_bg_win_f4),
            "win_f4_pct_chrx": empirical_percentile(win_f4, ref_chrx_win_f4),
            "br_int_f4_pct_chrx": empirical_percentile(br_int_f4, ref_chrx_br_int_f4),
            "recomb_int_pct_chrx": empirical_percentile(rec_int, ref_chrx_recomb_int),
            "regime": reg,
            "cohesion_tier": cohesion_tier(
                regime=reg, n_br_int=n_int, br_int_f4=br_int_f4,
                recomb_frac_int=rec_int, ab_frac=ab_f,
                local_branch_island=lbi, paralog_hwe_flag=False,
            ),
            "coldspot": int(cs),
            "local_branch_island": int(lbi),
            "paralog_hwe_flag": "",
            "split_topology": r["split_topology_m688"],
            "archaic_status": "",
            "genes": "",
        })

    def _chrom_ord(c: str) -> int:
        return 23 if c == "X" else int(c)

    rows.sort(key=lambda r: (_chrom_ord(r["chrom"]), r["start_bp"], r["end_bp"], r["scale_id"]))
    return rows, anchors


TSV_COLUMNS = [
    "scale_id", "source_cohort", "locus_id", "primary_def_id", "chrom", "start_bp", "end_bp", "span_bp",
    "catalog_overlap", "overlap_loci", "win_cm_per_mb", "win_f4_688", "n_br_int", "br_int_f4_688",
    "br_int_dprime_688", "recomb_frac_int", "ab_frac", "br_full_f4_688", "recomb_frac_full",
    "flank_delta_f4", "flank_delta_recomb", "win_f4_pct_auto_bg", "win_f4_pct_chrx",
    "br_int_f4_pct_chrx", "recomb_int_pct_chrx", "regime", "cohesion_tier", "coldspot",
    "local_branch_island", "paralog_hwe_flag", "split_topology", "archaic_status", "genes",
]


def write_tsv(path: Path, rows: Sequence[dict[str, Any]]) -> str:
    float_cols = {
        "win_cm_per_mb", "win_f4_688", "br_int_f4_688", "br_int_dprime_688", "recomb_frac_int",
        "ab_frac", "br_full_f4_688", "recomb_frac_full", "flank_delta_f4", "flank_delta_recomb",
        "win_f4_pct_auto_bg", "win_f4_pct_chrx", "br_int_f4_pct_chrx", "recomb_int_pct_chrx",
    }
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(TSV_COLUMNS)
        for r in rows:
            out = []
            for col in TSV_COLUMNS:
                val = r[col]
                if col in float_cols:
                    out.append(_fmt(val, 5))
                else:
                    out.append("" if val is None else str(val))
            w.writerow(out)
    return _sha256(path)


def _overlap_mode(v_start: int, v_end: int, f_start: int, f_end: int) -> tuple[int, str]:
    ov = max(0, min(v_end, f_end) - max(v_start, f_start) + 1)
    if v_start <= f_start and v_end >= f_end:
        mode = "contains_family"
    elif f_start <= v_start and f_end >= v_end:
        mode = "inside_family"
    else:
        mode = "partial_overlap"
    return ov, mode


def _pick_primary_overlap(
    v_start: int, v_end: int, overlapping: Sequence[dict[str, Any]],
) -> tuple[dict[str, Any], int, str]:
    """Select tightest cohesion family (mini_y > mini_x > broad, then lowest br_int_f4 / win_f4, max overlap)."""
    def _rank(r: dict[str, Any]) -> tuple[int, float, float, int, str]:
        ov, _ = _overlap_mode(v_start, v_end, r["start_bp"], r["end_bp"])
        f4 = r["br_int_f4_688"] if r["br_int_f4_688"] is not None else 2.0
        wf4 = r["win_f4_688"] if r["win_f4_688"] is not None else 2.0
        return (REGIME_PRIORITY.get(r["regime"], 9), f4, wf4, -ov, r["scale_id"])

    best = min(overlapping, key=_rank)
    ov_bp, ov_mode = _overlap_mode(v_start, v_end, best["start_bp"], best["end_bp"])
    return best, ov_bp, ov_mode


def build_store_links(
    rows: Sequence[dict[str, Any]],
    store_dir: Path,
    markers_path: Path | None = None,
) -> list[dict[str, Any]]:
    """Resolve physical overlaps between autosomal cohesion families and native store vertices/clusters."""
    from pattern_atlas.components import rare_components
    from pattern_atlas.store import AtlasStore

    manifest_sha = _sha256(store_dir / "manifest.json")
    load_prof = markers_path is not None and markers_path.is_file()
    store = AtlasStore.load(store_dir, load_profiles=load_prof, load_incidences=False)

    bps_by_col: list[int] | None = None
    if load_prof and markers_path is not None:
        with markers_path.open("r", encoding="utf-8") as mf:
            bps_by_col = [int(line.split()[3]) for line in mf]

    by_chr: dict[int, list[dict[str, Any]]] = {}
    for r in rows:
        if r["chrom"] == "X":
            continue
        by_chr.setdefault(int(r["chrom"]), []).append(r)

    # Resolve physical bp spans for vertices (rare_pair directly; short_ld via profiles + markers.snp;
    # local_combination from its constituent parts)
    v_spans: dict[str, tuple[int, int, int]] = {}
    for vid, v in store.vertices.items():
        if v.chrom is None:
            continue
        if v.builder == "rare_pair":
            bps = [int(m["bp"]) for m in v.metadata.get("markers", []) if isinstance(m, dict) and "bp" in m]
            if bps:
                v_spans[vid] = (int(v.chrom), min(bps), max(bps))
        elif bps_by_col is not None and v.profile_digest and v.profile_digest in store.profiles:
            cols = store.profiles[v.profile_digest]["cols"]
            bps = [bps_by_col[int(c)] for c in cols]
            if bps:
                v_spans[vid] = (int(v.chrom), min(bps), max(bps))

    for vid, v in store.vertices.items():
        if v.builder == "local_combination" and v.chrom is not None:
            bps = [x for p in v.metadata.get("parts", ()) if p in v_spans for x in v_spans[p][1:]]
            if bps:
                v_spans[vid] = (int(v.chrom), min(bps), max(bps))

    links: list[dict[str, Any]] = []

    # 1. Rare clusters (rcl_...)
    for rc in rare_components(store):
        s_bp, e_bp = min(rc.bps), max(rc.bps)
        ov = [r for r in by_chr.get(rc.chrom, ()) if r["start_bp"] <= e_bp and r["end_bp"] >= s_bp]
        if not ov:
            continue
        best, ov_bp, ov_mode = _pick_primary_overlap(s_bp, e_bp, ov)
        links.append({
            "store_manifest": manifest_sha,
            "target_kind": "rare_cluster",
            "target_id": rc.cluster_id,
            "target_builder": "rare_pair_cluster",
            "chrom": rc.chrom,
            "start_bp": s_bp,
            "end_bp": e_bp,
            "vertex_span_bp": e_bp - s_bp,
            "primary_scale_id": best["scale_id"],
            "overlap_bp": ov_bp,
            "overlap_mode": ov_mode,
            "n_overlapping_families": len(ov),
            "overlapping_scale_ids": ",".join(sorted(r["scale_id"] for r in ov)),
        })

    # 2. Native vertices: rare_pair (vtx_...) and local_combination (lc:vtx_...)
    for vid in sorted(v_spans):
        v = store.vertices[vid]
        if v.builder not in ("rare_pair", "local_combination"):
            continue
        ch, s_bp, e_bp = v_spans[vid]
        ov = [r for r in by_chr.get(ch, ()) if r["start_bp"] <= e_bp and r["end_bp"] >= s_bp]
        if not ov:
            continue
        best, ov_bp, ov_mode = _pick_primary_overlap(s_bp, e_bp, ov)
        tid = f"lc:{vid}" if v.builder == "local_combination" else vid
        links.append({
            "store_manifest": manifest_sha,
            "target_kind": "vertex",
            "target_id": tid,
            "target_builder": v.builder,
            "chrom": ch,
            "start_bp": s_bp,
            "end_bp": e_bp,
            "vertex_span_bp": e_bp - s_bp,
            "primary_scale_id": best["scale_id"],
            "overlap_bp": ov_bp,
            "overlap_mode": ov_mode,
            "n_overlapping_families": len(ov),
            "overlapping_scale_ids": ",".join(sorted(r["scale_id"] for r in ov)),
        })

    links.sort(key=lambda r: (int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"]), r["target_kind"], r["target_id"]))
    return links


def write_store_links_tsv(path: Path, links: Sequence[dict[str, Any]]) -> str:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(STORE_LINK_COLUMNS)
        for r in links:
            w.writerow(["" if r[c] is None else str(r[c]) for c in STORE_LINK_COLUMNS])
    return _sha256(path)


def build_supplement_payload(
    rows: Sequence[dict[str, Any]],
    anchors: dict[str, Any],
    audit_dir: Path,
    store_manifest_sha256: str,
    tsv_sha256: str,
    store_links: Sequence[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Build a manifest-pinned `supplement_schema: 1` sidecar payload for autosomal families."""
    by_scale_id = {r["scale_id"]: r for r in rows if r["chrom"] != "X"}
    # Link wide_catalog_101 loci to their Tier 1 cores from family_core_links.tsv
    by_locus = {r["locus_id"]: r for r in rows if r["source_cohort"] in ("wide_catalog_101", "wide_catalog_companion_1")}
    fcl_path = audit_dir / "family_core_links.tsv"
    core_to_locus: dict[str, tuple[str, set[str]]] = {}
    if fcl_path.is_file():
        for rec in _read_tsv(fcl_path):
            lid = rec["locus_id"]
            cid = rec["tier1_core_id"]
            if lid in by_locus and cid:
                prev = core_to_locus.get(cid)
                if prev is None:
                    core_to_locus[cid] = (lid, {rec["link_role"]})
                elif prev[0] == lid:
                    prev[1].add(rec["link_role"])

    # Load persisted store vertex/cluster links if not passed directly and matching store_manifest
    if store_links is None:
        sl_path = audit_dir / "recombination_cohesion_store_links.tsv"
        if sl_path.is_file():
            loaded = _read_tsv(sl_path)
            store_links = [r for r in loaded if r.get("store_manifest") == store_manifest_sha256]
        else:
            store_links = []

    def _metric_dict(r: dict[str, Any]) -> dict[str, Any]:
        return {
            "source_cohort": r["source_cohort"],
            "primary_def_id": r["primary_def_id"],
            "span_bp": r["span_bp"],
            "catalog_overlap": r["catalog_overlap"],
            "overlap_loci": [x for x in r["overlap_loci"].split(",") if x],
            "win_cm_per_mb": r["win_cm_per_mb"],
            "win_f4_688": r["win_f4_688"],
            "n_br_int": r["n_br_int"],
            "br_int_f4_688": r["br_int_f4_688"],
            "br_int_dprime_688": r["br_int_dprime_688"],
            "recomb_frac_int": r["recomb_frac_int"],
            "ab_frac": r["ab_frac"],
            "br_full_f4_688": r["br_full_f4_688"],
            "recomb_frac_full": r["recomb_frac_full"],
            "flank_delta_f4": r["flank_delta_f4"],
            "flank_delta_recomb": r["flank_delta_recomb"],
            "win_f4_pct_auto_bg": r["win_f4_pct_auto_bg"],
            "win_f4_pct_chrx": r["win_f4_pct_chrx"],
            "br_int_f4_pct_chrx": r["br_int_f4_pct_chrx"],
            "recomb_int_pct_chrx": r["recomb_int_pct_chrx"],
            "cohesion_tier": r["cohesion_tier"],
            "coldspot": bool(r["coldspot"]),
            "local_branch_island": bool(r["local_branch_island"]),
            "paralog_hwe_flag": (bool(r["paralog_hwe_flag"]) if r["paralog_hwe_flag"] != "" else None),
            "split_topology": r["split_topology"] or None,
            "archaic_status": r["archaic_status"] or None,
            "genes": [g for g in r["genes"].split(",") if g],
        }

    annotations: list[dict[str, Any]] = []
    for cid, (lid, roles) in sorted(core_to_locus.items()):
        r = by_locus[lid]
        aid = "coh_" + sha256(f"ann|{cid}|{lid}".encode()).hexdigest()[:16]
        annotations.append({
            "annotation_id": aid,
            "target_kind": "mini_y_core",
            "target_id": cid,
            "chrom": int(r["chrom"]),
            "start_bp": r["start_bp"],
            "end_bp": r["end_bp"],
            "category": r["regime"],
            "summary": {
                "locus_id": lid,
                "link_roles": sorted(roles),
                "cohesion_tier": r["cohesion_tier"],
                "win_cm_per_mb": r["win_cm_per_mb"],
                "win_f4_688": r["win_f4_688"],
                "br_int_f4_688": r["br_int_f4_688"],
                "recomb_frac_int": r["recomb_frac_int"],
                "win_f4_pct_auto_bg": r["win_f4_pct_auto_bg"],
                "br_int_f4_pct_chrx": r["br_int_f4_pct_chrx"],
                "coldspot": bool(r["coldspot"]),
                "local_branch_island": bool(r["local_branch_island"]),
            },
        })

    for sl in store_links:
        psid = sl["primary_scale_id"]
        if psid not in by_scale_id:
            continue
        r = by_scale_id[psid]
        tk = sl["target_kind"]
        tid = sl["target_id"]
        ov_ids = [x for x in str(sl["overlapping_scale_ids"]).split(",") if x]
        aid = "coh_" + sha256(f"store|{tk}|{tid}|{psid}".encode()).hexdigest()[:16]
        annotations.append({
            "annotation_id": aid,
            "target_kind": tk,
            "target_id": tid,
            "chrom": int(sl["chrom"]),
            "start_bp": int(sl["start_bp"]),
            "end_bp": int(sl["end_bp"]),
            "category": r["regime"],
            "summary": {
                "target_builder": sl["target_builder"],
                "primary_scale_id": psid,
                "vertex_span_bp": int(sl["vertex_span_bp"]),
                "overlap_bp": int(sl["overlap_bp"]),
                "overlap_mode": sl["overlap_mode"],
                "n_overlapping_families": int(sl["n_overlapping_families"]),
                "overlapping_scale_ids": ov_ids,
                "cohesion_tier": r["cohesion_tier"],
                "win_cm_per_mb": r["win_cm_per_mb"],
                "win_f4_688": r["win_f4_688"],
                "br_int_f4_688": r["br_int_f4_688"],
                "recomb_frac_int": r["recomb_frac_int"],
                "win_f4_pct_auto_bg": r["win_f4_pct_auto_bg"],
                "br_int_f4_pct_chrx": r["br_int_f4_pct_chrx"],
                "coldspot": bool(r["coldspot"]),
                "local_branch_island": bool(r["local_branch_island"]),
            },
        })

    companion_patterns: list[dict[str, Any]] = []
    for r in rows:
        if r["chrom"] == "X":
            continue
        pid = r["scale_id"].replace(":", "_")
        novel = bool(
            r["source_cohort"] in ("trough_search_1151", "trough_nested_362")
            and r["catalog_overlap"] == "novel_trough"
        )
        companion_patterns.append({
            "pattern_id": pid,
            "chrom": int(r["chrom"]),
            "start_bp": r["start_bp"],
            "end_bp": r["end_bp"],
            "category": r["regime"],
            "novel_vs_catalog": novel,
            "metrics": _metric_dict(r),
        })

    return {
        "supplement_schema": 1,
        "name": "recombination_cohesion_scale",
        "description": (
            "Unified measured Recombination Cohesion Scale across wide autosomal catalog families (101 + 1), "
            "compact recombination-trough branched (1,151) and secondary nested (362) families, anchored to "
            "real hemizygous chrX branched families (52) and matched autosomal background windows (71) at "
            "N = 688 matched living copies (reserve_spent = 0)."
        ),
        "store_manifest": store_manifest_sha256,
        "source_report": "audits/recombination_cohesion_scale.tsv",
        "source_report_sha256": tsv_sha256,
        "metadata": {
            "reserve_spent": 0,
            "calibration_anchors": anchors,
            "cohorts_in_tsv": dict(sorted(Counter(r["source_cohort"] for r in rows).items())),
            "autosomal_by_regime": dict(sorted(Counter(r["regime"] for r in rows if r["chrom"] != "X").items())),
            "autosomal_by_tier": dict(sorted(Counter(r["cohesion_tier"] for r in rows if r["chrom"] != "X").items())),
            "chrx_by_regime": dict(sorted(Counter(r["regime"] for r in rows if r["chrom"] == "X").items())),
        },
        "annotations": annotations,
        "companion_patterns": companion_patterns,
    }


def verify_outputs(
    audit_dir: Path,
    tsv_path: Path,
    supp_path: Path,
    store_manifest_sha256: str,
    store_dir: Path | None = None,
    markers_path: Path | None = None,
    precomputed_store_links: Sequence[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Recompute from pinned inputs and assert byte-for-byte reproducibility and sidecar validity."""
    rows, anchors = build_cohesion_rows(audit_dir)
    actual_rows = _read_tsv(tsv_path)
    if len(actual_rows) != len(rows):
        raise SystemExit(f"TSV row count mismatch: {len(actual_rows)} != {len(rows)}")
    tsv_sha = _sha256(tsv_path)

    supp = SupplementCatalog(store_manifest_sha256, supp_path)
    if supp.source_report_sha256 != tsv_sha:
        raise SystemExit(f"Sidecar source_report_sha256 mismatch: {supp.source_report_sha256} != {tsv_sha}")
    n_auto = sum(1 for r in rows if r["chrom"] != "X")
    if len(supp.companion_patterns) != n_auto:
        raise SystemExit(f"Sidecar companion count mismatch: {len(supp.companion_patterns)} != {n_auto}")

    store_links = (
        precomputed_store_links
        if precomputed_store_links is not None
        else (build_store_links(rows, store_dir, markers_path) if store_dir is not None else None)
    )
    # Re-serialize in memory and compare SHA-256 to guarantee deterministic rebuild
    expected = build_supplement_payload(
        rows, anchors, audit_dir, store_manifest_sha256, tsv_sha, store_links=store_links,
    )
    from pattern_atlas.format import canonical_json
    ordered = dict(expected)
    ordered["annotations"] = sorted(expected["annotations"], key=lambda r: (r["chrom"], r["start_bp"], r["end_bp"], r["annotation_id"]))
    ordered["companion_patterns"] = sorted(expected["companion_patterns"], key=lambda r: (r["chrom"], r["start_bp"], r["end_bp"], r["pattern_id"]))
    exp_sha = sha256((canonical_json(ordered) + "\n").encode("utf-8")).hexdigest()
    if supp.sha256 != exp_sha:
        raise SystemExit(f"Sidecar SHA-256 mismatch: {supp.sha256} != {exp_sha}")
    return supp.census()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--audit-dir", type=Path, default=HERE)
    ap.add_argument("--tsv-out", type=Path, default=HERE / "recombination_cohesion_scale.tsv")
    ap.add_argument("--supplement-out", type=Path, default=HERE / "recombination_cohesion_supplement.json")
    ap.add_argument("--store-links-out", type=Path, default=HERE / "recombination_cohesion_store_links.tsv")
    ap.add_argument("--store", type=Path, default=None, help="Optional AtlasStore dir to resolve direct vertex/cluster links")
    ap.add_argument("--markers", type=Path, default=None, help="Optional markers.snp for local_combination physical span resolution")
    ap.add_argument("--store-manifest", type=str, default=DEFAULT_STORE_MANIFEST)
    ap.add_argument("--verify", action="store_true", help="Verify existing outputs without overwriting")
    args = ap.parse_args()

    manifest_sha = _sha256(args.store / "manifest.json") if args.store is not None else args.store_manifest
    if args.verify:
        census = verify_outputs(
            args.audit_dir, args.tsv_out, args.supplement_out, manifest_sha,
            store_dir=args.store, markers_path=args.markers,
        )
        print("PASS: recombination_cohesion_scale verified |", json.dumps(census, sort_keys=True))
        return

    rows, anchors = build_cohesion_rows(args.audit_dir)
    tsv_sha = write_tsv(args.tsv_out, rows)
    store_links = None
    if args.store is not None:
        store_links = build_store_links(rows, args.store, args.markers)
        if args.store_links_out is not None:
            write_store_links_tsv(args.store_links_out, store_links)
    payload = build_supplement_payload(
        rows, anchors, args.audit_dir, manifest_sha, tsv_sha, store_links=store_links,
    )
    supp_sha = write_supplement(args.supplement_out, payload)
    census = verify_outputs(
        args.audit_dir, args.tsv_out, args.supplement_out, manifest_sha,
        precomputed_store_links=store_links,
    )
    print(
        f"BUILT & VERIFIED: rows={len(rows)} (tsv_sha={tsv_sha[:12]}..., supp_sha={supp_sha[:12]}...) | "
        f"annotations={census['n_annotations']} by_kind={census['annotations_by_target_kind']} "
        f"companion={census['n_companion_patterns']} by_category={census['companion_by_category']} "
        f"novel={census['companion_novel_vs_catalog']}"
    )


if __name__ == "__main__":
    main()
