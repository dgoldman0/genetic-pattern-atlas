"""Step 2: Pattern-family taxonomy (exact allele-level catalog unification) and
transition-aware modern phased alignment across all 101 anciently replicated branched loci.

See FAMILY_TAXONOMY_DESIGN.md. Uses strictly frozen public ledgers and checksummed
1000 Genomes Phase 3 1240K phased haplotypes (1,399 trio-screened donors = 2,798 chromosomes).
Zero Akbari reserve groups are accessed (`reserve_spent = 0`).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
import json
import multiprocessing
import os
from pathlib import Path
import platform
import time
from typing import Any

import h5py
import numpy as np

from pattern_atlas.adapters import phase3
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models.family_taxonomy import (
    score_phased_densified_locus,
    summarize_locus_unification,
)
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent


def canonical(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def verify(path: Path, expected: str) -> None:
    got = _file_sha256(path)
    if got != expected:
        raise RuntimeError(f"SHA-256 mismatch for {path}: got {got}, expected {expected}")
DESIGN_PIN = "f95c543484a9921f5e52928acd9876860b5aedb722803e5e18216e193e4a42ea"
MYF_LEDGER_PIN = "a7e31e7707f12b4b11b9153b8db02acb01e3d314cf613bbb4039148d9b2fba7e"
MARKERS_SNP_PIN = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"
DENS_LOCI_PIN = "4f6e91b64234a3f1a33f1bf24c38044d63869fb7c2b03fa6d42dc035bb872ef0"  # checked dynamically if needed

NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
TV_NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G")})

STATE: dict[str, Any] = {}


def _file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _first_state_map(cols: list[int], states: list[int], minor_by_col: dict[int, int]) -> dict[int, int]:
    """Convert (col, minor_relative_state) -> {col: first_assay_allele_state} using exact Atlas reference minor_draw."""
    return {int(c): int(int(s) == minor_by_col[int(c)]) for c, s in zip(cols, states, strict=True)}


def _load_markers_snp(path: Path) -> dict[int, tuple[int, int, str, str]]:
    """Return {col: (chrom, bp, a1, a2)} for autosomes 1..22."""
    out: dict[int, tuple[int, int, str, str]] = {}
    with path.open("r", encoding="utf-8") as f:
        for col, line in enumerate(f):
            _, raw_c, _, bp, a1, a2 = line.split()
            if raw_c.isdigit():
                ci = int(raw_c)
                if 1 <= ci <= 22:
                    out[col] = (ci, int(bp), a1, a2)
    return out


def _align_markers_to_hdf5(
    pos_h5: np.ndarray,
    ref_h5: np.ndarray,
    alt_h5: np.ndarray,
    query_markers: list[tuple[int, str, str]],
) -> dict[int, tuple[int, int]]:
    """Map query `(bp, a1, a2)` -> `(h5_idx, a1_is_alt)` for unique biallelic forward-strand matches.

    `a1_is_alt == 0` means `a1 == REF` (so Phase 3 GT `0` == `a1`, GT `1` == `a2`).
    `a1_is_alt == 1` means `a1 == ALT` (so Phase 3 GT `1` == `a1`, GT `0` == `a2`).
    """
    unique = np.r_[True, np.diff(pos_h5) > 0] & np.r_[np.diff(pos_h5) > 0, True]
    pos_to_j: dict[int, int] = {}
    # Index only positions that appear in query_markers
    want_bps = {bp for bp, _, _ in query_markers}
    for j in np.flatnonzero(unique):
        bp = int(pos_h5[j])
        if bp in want_bps:
            pos_to_j[bp] = int(j)

    aligned: dict[int, tuple[int, int]] = {}
    for bp, a1, a2 in query_markers:
        if (a1, a2) not in NON_PAL:
            continue
        j = pos_to_j.get(bp)
        if j is None:
            continue
        if alt_h5[j, 1] != b"" or alt_h5[j, 2] != b"":
            continue
        rf = ref_h5[j].decode("ascii") if isinstance(ref_h5[j], bytes) else str(ref_h5[j])
        al = alt_h5[j, 0].decode("ascii") if isinstance(alt_h5[j, 0], bytes) else str(alt_h5[j, 0])
        if a1 == rf and a2 == al:
            aligned[bp] = (j, 0)
        elif a1 == al and a2 == rf:
            aligned[bp] = (j, 1)
    return aligned


def _process_chrom(chrom: int) -> dict[str, Any]:
    """Run exact taxonomy + transition-aware Phase 3 alignment for all loci on one chromosome."""
    s = STATE
    t1_cores = s["t1_by_chrom"].get(chrom, [])
    d_loci = s["stage_d_by_chrom"].get(chrom, [])
    e_loci = s["stage_e_by_chrom"].get(chrom, [])
    int_loci = s["internal_by_chrom"].get(chrom, [])
    check_cores = s["polarity_cores_by_chrom"].get(chrom, [])
    markers_info = s["markers_info"]

    # 1. Exact allele-level catalog taxonomy on this chromosome
    tax_d = {}
    for loc in d_loci:
        tax_d[loc["locus_id"]] = summarize_locus_unification(loc["defs"], t1_cores)
    tax_e = {}
    for loc in e_loci:
        tax_e[loc["locus_id"]] = summarize_locus_unification(loc["defs"], t1_cores)
    tax_int = {}
    for loc in int_loci:
        tax_int[loc["locus_id"]] = summarize_locus_unification(loc["defs"], t1_cores)

    # 2. Collect all positions needed from Phase 3 HDF5 on this chromosome
    t1_by_id = {c["id"]: c for c in t1_cores}
    query_markers: dict[int, tuple[str, str]] = {}

    def _add_col(col: int) -> None:
        ci, bp, a1, a2 = markers_info[col]
        if ci == chrom and (a1, a2) in NON_PAL:
            query_markers[bp] = (a1, a2)

    for cc in check_cores:
        for col in cc["allele_map"]:
            _add_col(col)

    for loc in d_loci:
        for mk in loc["dens_markers"]:
            al = mk["alleles"].replace("/", "")
            if len(al) == 2 and (al[0], al[1]) in NON_PAL:
                query_markers[int(mk["bp"])] = (al[0], al[1])
        for d in loc["defs"]:
            for col in (*d["core_map"], *d["ext_a_map"], *d["ext_b_map"]):
                _add_col(col)

    for loc in e_loci + int_loci:
        for d in loc["defs"]:
            for col in (*d["core_map"], *d["ext_a_map"], *d["ext_b_map"]):
                _add_col(col)
        tx = tax_e.get(loc["locus_id"]) or tax_int.get(loc["locus_id"])
        if tx:
            bd = tx["best_def"]
            for cid in bd["exact_a_ids"][:3] + bd["exact_b_ids"][:3] + bd["core_ids"][:2]:
                if cid in t1_by_id:
                    for col in t1_by_id[cid]["allele_map"]:
                        _add_col(col)

    # 3. Read ONLY the required variants from ref/chr{chrom}.hdf5 for the 1,399 clean donors
    h5_path = s["phase_root"] / "ref" / f"chr{chrom}.hdf5"
    donor_keep = set(s["clean_donors"])
    superpop_by_sample = s["superpop_by_sample"]

    with h5py.File(h5_path, "r") as hf:
        raw_samples = [
            x.decode("ascii") if isinstance(x, bytes) else str(x)
            for x in hf["samples"][:]
        ]
        # Deterministic donor index order matching sorted(clean_donors)
        sample_to_idx = {sm: i for i, sm in enumerate(raw_samples) if sm in donor_keep}
        ordered_samples = [sm for sm in s["clean_donors"] if sm in sample_to_idx]
        check(len(ordered_samples) == 1399, f"Expected 1,399 clean donors on chr{chrom}, got {len(ordered_samples)}")
        col_ix = np.array([sample_to_idx[sm] for sm in ordered_samples], dtype=np.int64)
        hap_superpops = [sp for sm in ordered_samples for sp in (superpop_by_sample[sm], superpop_by_sample[sm])]

        pos_h5 = hf["variants/POS"][:]
        ref_h5 = hf["variants/REF"][:]
        alt_h5 = hf["variants/ALT"][:]

        q_list = [(bp, a1, a2) for bp, (a1, a2) in sorted(query_markers.items())]
        aligned_map = _align_markers_to_hdf5(pos_h5, ref_h5, alt_h5, q_list)

        # Slice calldata/GT strictly at needed variant indices
        needed_j = sorted({j for j, _ in aligned_map.values()})
        j_to_row = {j: r for r, j in enumerate(needed_j)}
        if needed_j:
            gt_sub = hf["calldata/GT"][needed_j, :, :]  # (K, 2504, 2)
            gt_clean = gt_sub[:, col_ix, :].reshape(len(needed_j), -1).astype(np.int8)  # (K, 2798)
        else:
            gt_clean = np.zeros((0, 2798), dtype=np.int8)

    H = gt_clean.shape[1]
    check(H == 2798, f"Expected 2,798 haplotypes on chr{chrom}, got {H}")

    def _hap_first_allele(bp: int) -> np.ndarray | None:
        """Return `(2798,)` int8 in `{0, 1}` where `1` means the chromosome carries `a1` (first allele)."""
        item = aligned_map.get(bp)
        if item is None:
            return None
        j, a1_is_alt = item
        g = gt_clean[j_to_row[j]]
        return (g == a1_is_alt).astype(np.int8)

    def _hap_mask_for_allele_map(amap: dict[int, int], *, allow_partial: bool = False) -> tuple[np.ndarray | None, int, int]:
        """Return `(mask, n_aligned, n_total)` on the 2,798 phased chromosomes."""
        n_tot = len(amap)
        n_al = 0
        mask = np.ones(H, dtype=bool)
        for col, req_first in sorted(amap.items()):
            _, bp, _, _ = markers_info[col]
            arr = _hap_first_allele(bp)
            if arr is None:
                if not allow_partial:
                    return None, 0, n_tot
                continue
            n_al += 1
            mask &= (arr == req_first)
        if n_al == 0:
            return None, 0, n_tot
        return mask, n_al, n_tot

    # 4. Run polarity self-checks on this chromosome (copy 0 of 1,399 donors matches MINI_Y_SURVEY 134 / 120; also record 2,798-hap total)
    pol_checks: dict[str, Any] = {}
    for cc in check_cores:
        m, na, nt = _hap_mask_for_allele_map(cc["allele_map"], allow_partial=False)
        check(m is not None and na == nt, f"Polarity check core {cc['id']} failed to align")
        pol_checks[cc["id"]] = {"copy0_1399": int(m[0::2].sum()), "both_copies_2798": int(m.sum())}

    # 5. Score Stage D densified loci on Phase 3 (TV + partial-UDG transitions)
    phased_d: dict[str, Any] = {}
    for loc in d_loci:
        lid = loc["locus_id"]
        # Determine primary definition (most passed non-palindromic Stage D markers) and align secondary defs via ancient defining overlap
        def_counts = Counter(m["def_id"] for m in loc["dens_markers"])
        prim_def_id = sorted(def_counts.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        def_by_id = {d["id"]: d for d in loc["defs"]}
        prim_def = def_by_id[prim_def_id]
        prim_a_items = set(prim_def["ext_a_map"].items())
        prim_b_items = set(prim_def["ext_b_map"].items())

        # Determine ancient-only sign alignment of any secondary def_id to prim_def
        sec_orient: dict[str, int | None] = {prim_def_id: 1}
        for did, d in def_by_id.items():
            if did == prim_def_id:
                continue
            sa = set(d["ext_a_map"].items())
            sb = set(d["ext_b_map"].items())
            same_sc = len(sa & prim_a_items) + len(sb & prim_b_items)
            flip_sc = len(sa & prim_b_items) + len(sb & prim_a_items)
            if same_sc > flip_sc:
                sec_orient[did] = 1
            elif flip_sc > same_sc:
                sec_orient[did] = -1
            else:
                sec_orient[did] = None  # disjoint sub-definition: do not mix arbitrarily

        # Assemble oriented, deduplicated aligned densified markers ordered by bp
        # Prefer markers from prim_def (or ancient-oriented secondary defs)
        by_bp: dict[int, dict[str, Any]] = {}
        for m in loc["dens_markers"]:
            ori = sec_orient.get(m["def_id"])
            if ori is None:
                continue
            bp = int(m["bp"])
            if bp in by_bp and m["def_id"] != prim_def_id:
                continue
            eff_sign = int(m["sign"]) * ori
            by_bp[bp] = {**m, "eff_sign": eff_sign}

        rows_hap = []
        rows_pos = []
        rows_flank = []
        rows_tv = []
        n_skipped_unoriented = sum(1 for m in loc["dens_markers"] if sec_orient.get(m["def_id"]) is None)
        for bp in sorted(by_bp):
            m = by_bp[bp]
            h_first = _hap_first_allele(bp)
            if h_first is None:
                continue
            # sign == +1 => first allele is Branch A-favored; sign == -1 => second allele (h_first == 0) is Branch A-favored
            a_match = h_first if m["eff_sign"] > 0 else (1 - h_first).astype(np.int8)
            rows_hap.append(a_match)
            rows_pos.append(bp)
            rows_flank.append(m["side"] != "inside")
            rows_tv.append(m["arm"] == "tv")

        # Also align original defining markers of prim_def (full if all align, else non-palindromic subset)
        c_m, c_na, c_nt = _hap_mask_for_allele_map(prim_def["core_map"], allow_partial=True)
        a_m, a_na, a_nt = _hap_mask_for_allele_map(prim_def["ext_a_map"], allow_partial=True)
        b_m, b_na, b_nt = _hap_mask_for_allele_map(prim_def["ext_b_map"], allow_partial=True)
        # Anti-masks for strict C+A+~B and C+B+~A on aligned defining markers
        a_opp_map = {col: 1 - st for col, st in prim_def["ext_a_map"].items()}
        b_opp_map = {col: 1 - st for col, st in prim_def["ext_b_map"].items()}
        not_a_m, _, _ = _hap_mask_for_allele_map(a_opp_map, allow_partial=True)
        not_b_m, _, _ = _hap_mask_for_allele_map(b_opp_map, allow_partial=True)

        orig_full_aligned = (c_na == c_nt and a_na == a_nt and b_na == b_nt)
        def_core_mask = c_m if c_na > 0 else None
        def_a_mask = (c_m & a_m & not_b_m) if (c_m is not None and a_m is not None and not_b_m is not None) else None
        def_b_mask = (c_m & b_m & not_a_m) if (c_m is not None and b_m is not None and not_a_m is not None) else None
        def_core_strict_zero = (c_m & not_a_m & not_b_m) if (c_m is not None and not_a_m is not None and not_b_m is not None) else None
        def_core_neither_full = (c_m & (~a_m) & (~b_m)) if (c_m is not None and a_m is not None and b_m is not None) else None

        if rows_hap:
            hap_mat = np.stack(rows_hap, axis=0)
            scored = score_phased_densified_locus(
                hap_mat,
                rows_pos,
                rows_flank,
                rows_tv,
                superpops=hap_superpops,
                def_core_mask=def_core_mask,
                def_a_mask=def_a_mask,
                def_b_mask=def_b_mask,
                def_core_only_strict_mask=def_core_strict_zero,
                def_core_neither_full_mask=def_core_neither_full,
                intact_thresh=0.85,
                n_sign_flips=400,
                seed_label=f"family-taxonomy|{lid}",
            )
        else:
            scored = {"n_aligned": 0, "n_haps": H}

        scored["primary_def_id"] = prim_def_id
        scored["n_dens_candidates_oriented"] = len(by_bp)
        scored["n_dens_skipped_disjoint_def"] = n_skipped_unoriented
        scored["orig_def_aligned_counts"] = {"c": [c_na, c_nt], "a": [a_na, a_nt], "b": [b_na, b_nt], "full": orig_full_aligned}
        if def_a_mask is not None and def_b_mask is not None and c_m is not None and a_m is not None and b_m is not None and def_core_strict_zero is not None and def_core_neither_full is not None:
            scored["orig_def_strict_copies"] = {
                "C": int(c_m.sum()),
                "CA_notB": int(def_a_mask.sum()),
                "CB_notA": int(def_b_mask.sum()),
                "CAB": int((c_m & a_m & b_m).sum()),
                "C_strict_zero": int(def_core_strict_zero.sum()),
                "C_neither_full": int(def_core_neither_full.sum()),
                "C_residual": int((c_m & (~def_a_mask) & (~def_b_mask)).sum()),
            }
        phased_d[lid] = scored

    # 6. Score Stage E novel branched loci (+ 2 reserve-ready internal candidates) and their linked Tier 1 cores
    def _score_branched_and_cores(loci_list: list[dict[str, Any]], tax_map: dict[str, Any]) -> dict[str, Any]:
        out_m: dict[str, Any] = {}
        for loc in loci_list:
            lid = loc["locus_id"]
            tx = tax_map[lid]
            bd_id = tx["best_def"]["def_id"]
            d = next(x for x in loc["defs"] if x["id"] == bd_id)

            c_m, c_na, c_nt = _hap_mask_for_allele_map(d["core_map"], allow_partial=False)
            a_m, a_na, a_nt = _hap_mask_for_allele_map(d["ext_a_map"], allow_partial=False)
            b_m, b_na, b_nt = _hap_mask_for_allele_map(d["ext_b_map"], allow_partial=False)
            a_opp, _, _ = _hap_mask_for_allele_map({k: 1 - v for k, v in d["ext_a_map"].items()}, allow_partial=False)
            b_opp, _, _ = _hap_mask_for_allele_map({k: 1 - v for k, v in d["ext_b_map"].items()}, allow_partial=False)

            full_al = (c_m is not None and a_m is not None and b_m is not None and a_opp is not None and b_opp is not None)
            if full_al:
                ca_only = c_m & a_m & b_opp
                cb_only = c_m & b_m & a_opp
                cab = c_m & a_m & b_m
                c_strict_zero = c_m & a_opp & b_opp
                c_neither_full = c_m & (~a_m) & (~b_m)
                c_residual = c_m & (~ca_only) & (~cb_only)
                br_counts = {
                    "full_aligned": True,
                    "C": int(c_m.sum()),
                    "CA_strict_notB": int(ca_only.sum()),
                    "CB_strict_notA": int(cb_only.sum()),
                    "CA_any": int((c_m & a_m).sum()),
                    "CB_any": int((c_m & b_m).sum()),
                    "CAB": int(cab.sum()),
                    "C_strict_zero": int(c_strict_zero.sum()),
                    "C_neither_full": int(c_neither_full.sum()),
                    "C_residual": int(c_residual.sum()),
                    "both_strict_present": bool(ca_only.sum() >= 1 and cb_only.sum() >= 1),
                    "zero_ab": bool(cab.sum() == 0),
                }
            else:
                # Partial non-palindromic alignment fallback for reporting
                cp, c_pa, _ = _hap_mask_for_allele_map(d["core_map"], allow_partial=True)
                ap, a_pa, _ = _hap_mask_for_allele_map(d["ext_a_map"], allow_partial=True)
                bp_, b_pa, _ = _hap_mask_for_allele_map(d["ext_b_map"], allow_partial=True)
                br_counts = {
                    "full_aligned": False,
                    "aligned_counts": {"c": [c_pa, len(d["core_map"])], "a": [a_pa, len(d["ext_a_map"])], "b": [b_pa, len(d["ext_b_map"])]},
                    "partial_CA": int((cp & ap).sum()) if (cp is not None and ap is not None) else None,
                    "partial_CB": int((cp & bp_).sum()) if (cp is not None and bp_ is not None) else None,
                }

            # Score linked exact A and exact B Tier 1 cores side-by-side on the same 2,798 phased chromosomes
            linked_pair_phased = None
            ea_ids = tx["best_def"]["exact_a_ids"]
            eb_ids = tx["best_def"]["exact_b_ids"]
            if ea_ids and eb_ids:
                # Pick first fully-aligned pair if available
                for ca_id in ea_ids[:3]:
                    ma, _, _ = _hap_mask_for_allele_map(t1_by_id[ca_id]["allele_map"], allow_partial=False)
                    if ma is None:
                        continue
                    for cb_id in eb_ids[:3]:
                        mb, _, _ = _hap_mask_for_allele_map(t1_by_id[cb_id]["allele_map"], allow_partial=False)
                        if mb is None:
                            continue
                        linked_pair_phased = {
                            "core_a_id": ca_id,
                            "core_b_id": cb_id,
                            "core_a_copies": int(ma.sum()),
                            "core_b_copies": int(mb.sum()),
                            "both_cores_together": int((ma & mb).sum()),
                        }
                        break
                    if linked_pair_phased is not None:
                        break

            out_m[lid] = {
                "best_def_id": bd_id,
                "branch_phased": br_counts,
                "linked_core_pair_phased": linked_pair_phased,
            }
        return out_m

    phased_e = _score_branched_and_cores(e_loci, tax_e)
    phased_int = _score_branched_and_cores(int_loci, tax_int)

    return {
        "chrom": chrom,
        "polarity_checks": pol_checks,
        "tax_d": tax_d,
        "tax_e": tax_e,
        "tax_int": tax_int,
        "phased_d": phased_d,
        "phased_e": phased_e,
        "phased_int": phased_int,
    }


def _merge_defs_into_loci(defs: list[dict[str, Any]], prefix: str) -> list[dict[str, Any]]:
    """Merge overlapping definitions on the same chromosome into distinct loci."""
    by_c: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for d in defs:
        by_c[int(d["chrom"])].append(d)
    loci: list[dict[str, Any]] = []
    idx = 0
    for c in sorted(by_c):
        items = sorted(by_c[c], key=lambda x: (x["start_bp"], x["end_bp"], x["id"]))
        cur: list[dict[str, Any]] = []
        cur_lo = cur_hi = -1
        for d in items:
            if not cur or d["start_bp"] > cur_hi:
                if cur:
                    idx += 1
                    loci.append({
                        "locus_id": f"{prefix}_{idx:02d}_c{c:02d}_{cur_lo}",
                        "chrom": c,
                        "start_bp": cur_lo,
                        "end_bp": cur_hi,
                        "defs": cur,
                    })
                cur = [d]
                cur_lo, cur_hi = d["start_bp"], d["end_bp"]
            else:
                cur.append(d)
                cur_hi = max(cur_hi, d["end_bp"])
        if cur:
            idx += 1
            loci.append({
                "locus_id": f"{prefix}_{idx:02d}_c{c:02d}_{cur_lo}",
                "chrom": c,
                "start_bp": cur_lo,
                "end_bp": cur_hi,
                "defs": cur,
            })
    return loci


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    verify(HERE / "FAMILY_TAXONOMY_DESIGN.md", DESIGN_PIN)
    verify(args.myf_ledger, MYF_LEDGER_PIN)
    verify(args.markers_snp, MARKERS_SNP_PIN)

    # Verify Phase 3 donors + all 22 HDF5 checksums against frozen MANIFEST
    _, clean_donors = phase3.donors(args.phase_root, args.phase_manifest, genomes=True)
    check(len(clean_donors) == 1399, f"Expected 1,399 clean Phase 3 donors, got {len(clean_donors)}")
    superpop_by_sample: dict[str, str] = {}
    with (args.phase_root / "population.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            superpop_by_sample[row["sample"]] = row["super_pop"]

    markers_info = _load_markers_snp(args.markers_snp)

    # Exact Atlas reference minor_draw orientation (same 2,069 reference cohort as MINI_Y_FAMILIES & Stage E)
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    ref_rows = np.array([data.cohort.members[i].panel_row for i in data.cohort.reference], dtype=np.int64)
    minor_by_col: dict[int, int] = {}
    for c in CHROMS:
        for v in reference_markers(data.packed, ref_rows, data.tv[c], data.positions, data.regions):
            minor_by_col[int(v.col)] = int(v.minor_draw)
    del data

    # 1. Load MINI_Y_FAMILIES union Tier 1 cores and Tier 2B definitions
    with gzip.open(args.myf_ledger, "rt", encoding="utf-8") as f:
        myf = json.loads(f.read())

    t1_union: dict[str, dict[str, Any]] = {}
    t2b_union: dict[str, dict[str, Any]] = {}
    for dname in ("AB|real", "BA|real"):
        for tier in ("tier1_clear", "coldspot_t1"):
            for r in myf[dname][tier]:
                if r["id"] not in t1_union:
                    t1_union[r["id"]] = {
                        "id": r["id"],
                        "chrom": int(r["chrom"]),
                        "start_bp": int(r["bp"][0]),
                        "end_bp": int(r["bp"][-1]),
                        "coldspot": bool(r["flag"]),
                        "allele_map": _first_state_map(r["cols"], r["states"], minor_by_col),
                    }
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in myf[dname][tier]:
                if r["id"] not in t2b_union:
                    t2b_union[r["id"]] = {
                        "id": r["id"],
                        "chrom": int(r["chrom"]),
                        "start_bp": int(r["span_bp"][0]),
                        "end_bp": int(r["span_bp"][1]),
                        "coldspot": bool(r["flag"]),
                        "core_map": _first_state_map(r["core_cols"], r["core_states"], minor_by_col),
                        "ext_a_map": _first_state_map(r["ext_a_cols"], r["ext_a_states"], minor_by_col),
                        "ext_b_map": _first_state_map(r["ext_b_cols"], r["ext_b_states"], minor_by_col),
                    }

    t1_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for r in t1_union.values():
        t1_by_chrom[r["chrom"]].append(r)

    # Polarity self-check cores on chr2 (same exact reference cores as MINI_Y_FAMILIES_ANNOTATE)
    with gzip.open(args.stage_e_ledger, "rt", encoding="utf-8") as f:
        se_led = json.loads(f.read())
    pol_cores_by_chrom: dict[int, list[dict[str, Any]]] = {
        2: [
            {"id": "core_b70860c375c8b0c621c0", "chrom": 2, "allele_map": _first_state_map([114652, 114655, 114659], [1, 1, 1], minor_by_col)},
            {"id": "core_b81a32884080e788d146", "chrom": 2, "allele_map": _first_state_map([153726, 153727, 153729], [1, 1, 1], minor_by_col)},
        ]
    }

    # 2. Load 71 Stage D replicated Tier 2B loci + 3,126 passed non-palindromic densification markers
    dens_loci_rows = _read_tsv(args.dens_loci)
    check(len(dens_loci_rows) == 71, f"Expected 71 Stage D loci, got {len(dens_loci_rows)}")
    dens_mk_by_loc: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with gzip.open(args.dens_markers, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["passed"] == "1" and r["non_palindromic"] == "1":
                dens_mk_by_loc[r["locus_id"]].append(r)

    # Attach exact Akbari-replicated Tier 2B definitions to each of the 71 Stage D loci
    ab_full = {r["id"]: r for r in _read_tsv(HERE / "akbari_branches.tsv")}
    ab_part = {r["id"]: r for r in _read_tsv(HERE / "akbari_partial_branches.tsv")}
    rep_t2b_ids = {
        rid for rid, row in {**ab_full, **ab_part}.items()
        if row["prediction_pass"] == "1" or row["competition_pass"] == "1"
    }
    check(len(rep_t2b_ids) == 103, f"Expected 103 replicated Tier 2B defs, got {len(rep_t2b_ids)}")

    stage_d_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    stage_d_meta: dict[str, dict[str, str]] = {}
    for lr in dens_loci_rows:
        lid = lr["locus_id"]
        c = int(lr["chrom"])
        lo, hi = int(lr["start_bp"]), int(lr["end_bp"])
        matched_defs = [
            t2b_union[rid] for rid in sorted(rep_t2b_ids)
            if t2b_union[rid]["chrom"] == c and t2b_union[rid]["start_bp"] <= hi and t2b_union[rid]["end_bp"] >= lo
        ]
        check(len(matched_defs) == int(lr["n_defs"]), f"Def count mismatch on {lid}: {len(matched_defs)} vs {lr['n_defs']}")
        stage_d_meta[lid] = lr
        stage_d_by_chrom[c].append({
            "locus_id": lid,
            "chrom": c,
            "start_bp": lo,
            "end_bp": hi,
            "any_both": lr["any_both"] == "1",
            "any_phase3_before": lr["any_phase3_before"] == "1",
            "any_diploid_both": lr["any_diploid_both"] == "1",
            "coldspot": lr["any_coldspot"] == "1",
            "defs": matched_defs,
            "dens_markers": dens_mk_by_loc[lid],
        })

    # 3. Extract Stage E novel branched loci (33 defs -> 30 loci) + 2 reserve-ready internal candidates

    se_novel_defs = []
    for fam in ("tier2b_clear", "tier2b_coldspot"):
        for r in se_led["admitted_real"][fam]:
            if r.get("novel_vs_myf"):
                se_novel_defs.append({
                    "id": r["id"],
                    "chrom": int(r["chrom"]),
                    "start_bp": int(r["span_bp"][0]),
                    "end_bp": int(r["span_bp"][1]),
                    "coldspot": bool(r["flag"] == "low_recombination"),
                    "core_map": _first_state_map(r["core_cols"], r["core_states"], minor_by_col),
                    "ext_a_map": _first_state_map(r["ext_a_cols"], r["ext_a_states"], minor_by_col),
                    "ext_b_map": _first_state_map(r["ext_b_cols"], r["ext_b_states"], minor_by_col),
                    "atlas_dates_a": r.get("atlas_dates_a"),
                    "atlas_dates_b": r.get("atlas_dates_b"),
                })
    stage_e_loci = _merge_defs_into_loci(se_novel_defs, "nov")
    check(len(stage_e_loci) == 30, f"Expected 30 Stage E novel branched loci, got {len(stage_e_loci)}")
    stage_e_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for loc in stage_e_loci:
        stage_e_by_chrom[loc["chrom"]].append(loc)

    int_defs = []
    for r in se_led.get("reserve_ready_internal_t2b", []):
        if "cols" in r and "counts" in r:
            mc, ma, _ = r["counts"]
            cols_r, st_r = r["cols"], r["states"]
            int_defs.append({
                "id": r["id"],
                "chrom": int(r["chrom"]),
                "start_bp": int(r["span_bp"][0]),
                "end_bp": int(r["span_bp"][1]),
                "coldspot": bool(r["flag"] == "low_recombination"),
                "core_map": _first_state_map(cols_r[:mc], st_r[:mc], minor_by_col),
                "ext_a_map": _first_state_map(cols_r[mc:mc + ma], st_r[mc:mc + ma], minor_by_col),
                "ext_b_map": _first_state_map(cols_r[mc + ma:], st_r[mc + ma:], minor_by_col),
            })
    internal_loci = _merge_defs_into_loci(int_defs, "int") if int_defs else []
    internal_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for loc in internal_loci:
        internal_by_chrom[loc["chrom"]].append(loc)

    # 4. Dispatch per-chromosome processing across workers + byte-identical chr21,22 serial check
    STATE.clear()
    STATE.update(
        t1_by_chrom=dict(t1_by_chrom),
        stage_d_by_chrom=dict(stage_d_by_chrom),
        stage_e_by_chrom=dict(stage_e_by_chrom),
        internal_by_chrom=dict(internal_by_chrom),
        polarity_cores_by_chrom=dict(pol_cores_by_chrom),
        markers_info=markers_info,
        phase_root=args.phase_root,
        clean_donors=clean_donors,
        superpop_by_sample=superpop_by_sample,
    )

    if args.workers == 1:
        res_by_c = {c: _process_chrom(c) for c in CHROMS}
    else:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            res_by_c = dict(zip(CHROMS, pool.map(_process_chrom, CHROMS), strict=True))

    serial_digests = {}
    for sc in (21, 22):
        ep = canonical(res_by_c[sc])
        es = canonical(_process_chrom(sc))
        check(ep == es, f"Worker-count determinism failed on chr{sc}")
        serial_digests[str(sc)] = sha256(es).hexdigest()

    # 5. Aggregate polarity checks, taxonomy, and transition-aware Phase 3 summaries
    pol_checks: dict[str, int] = {}
    all_tax_d: dict[str, Any] = {}
    all_tax_e: dict[str, Any] = {}
    all_tax_int: dict[str, Any] = {}
    all_phased_d: dict[str, Any] = {}
    all_phased_e: dict[str, Any] = {}
    all_phased_int: dict[str, Any] = {}
    for c in CHROMS:
        rc = res_by_c[c]
        pol_checks.update(rc["polarity_checks"])
        all_tax_d.update(rc["tax_d"])
        all_tax_e.update(rc["tax_e"])
        all_tax_int.update(rc["tax_int"])
        all_phased_d.update(rc["phased_d"])
        all_phased_e.update(rc["phased_e"])
        all_phased_int.update(rc["phased_int"])

    check(
        pol_checks.get("core_b70860c375c8b0c621c0", {}).get("both_copies_2798") == 265,
        f"Polarity check 1 failed: {pol_checks}",
    )
    check(
        pol_checks.get("core_b81a32884080e788d146", {}).get("both_copies_2798") == 272,
        f"Polarity check 2 failed: {pol_checks}",
    )

    def _agg_tax(tax_map: dict[str, Any]) -> dict[str, int]:
        vals = list(tax_map.values())
        return {
            "n_loci": len(vals),
            "any_core_or_branch_exact": sum(1 for v in vals if v["any_core_or_branch_exact"]),
            "any_core_or_branch_consistent": sum(1 for v in vals if v["any_core_or_branch_consistent"]),
            "any_both_branches_exact": sum(1 for v in vals if v["any_both_branches_exact"]),
            "any_both_branches_any": sum(1 for v in vals if v["any_both_branches_any"]),
            "any_both_share_core": sum(1 for v in vals if v["any_both_share_core"]),
            "any_all_ext_covered_exact": sum(1 for v in vals if v["any_all_ext_covered_exact"]),
            "any_all_ext_covered_any": sum(1 for v in vals if v["any_all_ext_covered_any"]),
        }

    # Summarize Stage D transition-aware Phase 3 alignment across all 71 loci and the 44 previously unaligned
    d_all_list = [loc for c in CHROMS for loc in stage_d_by_chrom.get(c, [])]
    d_un44 = [loc for loc in d_all_list if not loc["any_phase3_before"]]
    d_both10 = [loc for loc in d_all_list if loc["any_both"]]

    def _agg_phased_d(subset: list[dict[str, Any]]) -> dict[str, Any]:
        ps = [all_phased_d[loc["locus_id"]] for loc in subset]
        al_ge1 = [p for p in ps if p["n_aligned"] >= 1]
        al_ge5 = [p for p in ps if p["n_aligned"] >= 5]
        r_vals = [p["mean_signed_r"] for p in al_ge5 if p.get("mean_signed_r") is not None]
        if_vals = [p["int_flank_mean_r"] for p in al_ge5 if p.get("int_flank_mean_r") is not None]
        tt_vals = [p["tv_ti_mean_r"] for p in al_ge5 if p.get("tv_ti_mean_r") is not None]
        orig_checked = [p for p in al_ge5 if "polarity_concordant" in p.get("orig_defining_check", {})]
        orig_conc = [p for p in orig_checked if p["orig_defining_check"]["polarity_concordant"]]
        return {
            "n_loci": len(subset),
            "aligned_ge1": len(al_ge1),
            "aligned_ge5": len(al_ge5),
            "total_aligned_markers": sum(p["n_aligned"] for p in ps),
            "total_aligned_tv": sum(p.get("n_tv_aligned", 0) for p in ps),
            "total_aligned_ti": sum(p.get("n_ti_aligned", 0) for p in ps),
            "median_aligned_markers": float(np.median([p["n_aligned"] for p in ps])) if ps else 0.0,
            "both_branches_intact_ge5": sum(1 for p in al_ge5 if p.get("both_branches_intact")),
            "both_branches_exact_ge5": sum(1 for p in al_ge5 if p.get("branch_a_exact", 0) >= 1 and p.get("branch_b_exact", 0) >= 1),
            "sign_flip_p_le_001": sum(1 for p in al_ge5 if p.get("sign_flip_p") is not None and p["sign_flip_p"] <= 0.01),
            "median_mean_signed_r": round(float(np.median(r_vals)), 5) if r_vals else None,
            "median_int_flank_r": round(float(np.median(if_vals)), 5) if if_vals else None,
            "median_tv_ti_r": round(float(np.median(tt_vals)), 5) if tt_vals else None,
            "loci_with_recombinants": sum(1 for p in al_ge5 if p.get("recombinant_ab", 0) > 0),
            "loci_with_conserved_third_ge20": sum(1 for p in al_ge5 if p.get("max_conserved_other_copies", 0) >= 20),
            "orig_defining_polarity_concordant": f"{len(orig_conc)}/{len(orig_checked)}",
        }

    # Summarize Stage E novel loci Phase 3 + linked core-pair counts
    e_full_al = [v for v in all_phased_e.values() if v["branch_phased"]["full_aligned"]]
    e_both_strict = [v for v in e_full_al if v["branch_phased"]["both_strict_present"]]
    e_zero_ab = [v for v in e_full_al if v["branch_phased"]["zero_ab"]]
    e_linked_pairs = [v["linked_core_pair_phased"] for v in all_phased_e.values() if v["linked_core_pair_phased"] is not None]
    e_linked_zero_joint = [x for x in e_linked_pairs if x["both_cores_together"] == 0]

    # 6. Write compact TSVs and compressed full phased-anatomy archive
    args.out.mkdir(parents=True, exist_ok=True)
    loci_tsv = args.out / "family_taxonomy_loci.tsv"
    loci_header = [
        "cohort", "locus_id", "chrom", "start_bp", "end_bp", "coldspot", "any_both", "prev_phase3",
        "n_defs", "primary_def_id",
        "tax_exact_any", "tax_consistent_any", "tax_core_exact", "tax_core_overlapping",
        "tax_a_exact", "tax_b_exact", "tax_both_exact", "tax_both_share_core", "tax_all_ext_covered", "tax_composite_ab",
        "p3_aligned_markers", "p3_tv", "p3_ti", "p3_flank",
        "mean_signed_r", "int_flank_r", "sign_flip_p",
        "branch_a_intact", "branch_b_intact", "recombinant_ab", "intermediate_other", "max_conserved_other",
        "orig_a_copies", "orig_b_copies", "orig_ab_copies", "orig_core_strict_zero", "orig_core_neither_full", "orig_core_residual",
    ]
    with loci_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(loci_header)
        for loc in sorted(d_all_list, key=lambda x: (x["chrom"], x["start_bp"], x["locus_id"])):
            lid = loc["locus_id"]
            tx = all_tax_d[lid]
            bd = tx["best_def"]
            ph = all_phased_d[lid]
            os_ = ph.get("orig_def_strict_copies", {})
            w.writerow([
                "stage_d_densified", lid, loc["chrom"], loc["start_bp"], loc["end_bp"],
                int(loc["coldspot"]), int(loc["any_both"]), int(loc["any_phase3_before"]),
                len(loc["defs"]), ph["primary_def_id"],
                int(tx["any_core_or_branch_exact"]), int(tx["any_core_or_branch_consistent"]),
                bd["n_core_exact"], bd["n_core_overlapping"],
                bd["n_branch_a_exact"], bd["n_branch_b_exact"],
                int(tx["any_both_branches_exact"]), int(tx["any_both_share_core"]),
                int(tx["any_all_ext_covered_any"]), bd["n_composite_ab"],
                ph.get("n_aligned", 0), ph.get("n_tv_aligned", 0), ph.get("n_ti_aligned", 0), ph.get("n_flank_aligned", 0),
                ph.get("mean_signed_r", ""), ph.get("int_flank_mean_r", ""), ph.get("sign_flip_p", ""),
                ph.get("branch_a_intact", ""), ph.get("branch_b_intact", ""),
                ph.get("recombinant_ab", ""), ph.get("intermediate_other", ""), ph.get("max_conserved_other_copies", ""),
                os_.get("CA_notB", ""), os_.get("CB_notA", ""), os_.get("CAB", ""),
                os_.get("C_strict_zero", ""), os_.get("C_neither_full", ""), os_.get("C_residual", ""),
            ])
        for loc in sorted(stage_e_loci, key=lambda x: (x["chrom"], x["start_bp"], x["locus_id"])):
            lid = loc["locus_id"]
            tx = all_tax_e[lid]
            bd = tx["best_def"]
            pe = all_phased_e[lid]["branch_phased"]
            w.writerow([
                "stage_e_novel", lid, loc["chrom"], loc["start_bp"], loc["end_bp"],
                int(any(d["coldspot"] for d in loc["defs"])), 0, int(pe["full_aligned"]),
                len(loc["defs"]), bd["def_id"],
                int(tx["any_core_or_branch_exact"]), int(tx["any_core_or_branch_consistent"]),
                bd["n_core_exact"], bd["n_core_overlapping"],
                bd["n_branch_a_exact"], bd["n_branch_b_exact"],
                int(tx["any_both_branches_exact"]), int(tx["any_both_share_core"]),
                int(tx["any_all_ext_covered_any"]), bd["n_composite_ab"],
                "", "", "", "", "", "", "",
                pe.get("CA_strict_notB", ""), pe.get("CB_strict_notA", ""), "", "", "",
                pe.get("CA_strict_notB", ""), pe.get("CB_strict_notA", ""), pe.get("CAB", ""),
                pe.get("C_strict_zero", ""), pe.get("C_neither_full", ""), pe.get("C_residual", ""),
            ])

    links_tsv = args.out / "family_core_links.tsv"
    link_rows = []
    with links_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["cohort", "locus_id", "chrom", "start_bp", "end_bp", "branch_def_id", "link_role", "tier1_core_id"])
        for cohort, loci_list, tax_map in (
            ("stage_d_densified", d_all_list, all_tax_d),
            ("stage_e_novel", stage_e_loci, all_tax_e),
        ):
            for loc in sorted(loci_list, key=lambda x: (x["chrom"], x["start_bp"], x["locus_id"])):
                bd = tax_map[loc["locus_id"]]["best_def"]
                for role, key in (
                    ("core_exact", "core_exact_ids"),
                    ("core_overlapping", "core_overlapping_ids"),
                    ("branch_a_exact", "exact_a_ids"),
                    ("branch_b_exact", "exact_b_ids"),
                    ("composite_ab", "composite_ab_ids"),
                ):
                    for cid in bd[key]:
                        row = [cohort, loc["locus_id"], loc["chrom"], loc["start_bp"], loc["end_bp"], bd["def_id"], role, cid]
                        w.writerow(row)
                        link_rows.append(row)

    # Archive full phased anatomy outside Git
    anatomy_gz = args.out / "phased_anatomy.json.gz"
    anatomy_payload = {
        "stage_d": {lid: {"taxonomy": all_tax_d[lid], "phased": all_phased_d[lid]} for lid in sorted(all_phased_d)},
        "stage_e": {lid: {"taxonomy": all_tax_e[lid], "phased": all_phased_e[lid]} for lid in sorted(all_phased_e)},
        "internal": {lid: {"taxonomy": all_tax_int[lid], "phased": all_phased_int[lid]} for lid in sorted(all_phased_int)},
    }
    with gzip.GzipFile(anatomy_gz, mode="wb", compresslevel=6, mtime=0) as raw_gz:
        raw_gz.write(canonical(anatomy_payload) + b"\n")

    # Build compact highlights for doubly-validated loci, Denisovan chr1:31.1 Mb, and unified Stage E loci
    highlights_d = {}
    for loc in sorted(d_both10 + [x for x in d_all_list if x["locus_id"] == "loc_03_c01_31062584"], key=lambda x: (x["chrom"], x["start_bp"])):
        lid = loc["locus_id"]
        ph = all_phased_d[lid]
        highlights_d[lid] = {
            "chrom": loc["chrom"],
            "start_bp": loc["start_bp"],
            "end_bp": loc["end_bp"],
            "prev_phase3": loc["any_phase3_before"],
            "primary_def_id": ph["primary_def_id"],
            "n_aligned": ph.get("n_aligned", 0),
            "n_tv_aligned": ph.get("n_tv_aligned", 0),
            "n_ti_aligned": ph.get("n_ti_aligned", 0),
            "n_flank_aligned": ph.get("n_flank_aligned", 0),
            "mean_signed_r": ph.get("mean_signed_r"),
            "int_flank_mean_r": ph.get("int_flank_mean_r"),
            "sign_flip_p": ph.get("sign_flip_p"),
            "branch_a_intact": ph.get("branch_a_intact"),
            "branch_b_intact": ph.get("branch_b_intact"),
            "branch_a_exact": ph.get("branch_a_exact"),
            "branch_b_exact": ph.get("branch_b_exact"),
            "recombinant_ab": ph.get("recombinant_ab"),
            "intermediate_other": ph.get("intermediate_other"),
            "max_conserved_other_copies": ph.get("max_conserved_other_copies"),
            "top_other_haps": ph.get("top_other_haps", [])[:3],
            "top_recomb_breakpoints": ph.get("top_recomb_breakpoints", [])[:3],
            "orig_defining_check": ph.get("orig_defining_check", {}),
            "orig_def_strict_copies": ph.get("orig_def_strict_copies", {}),
            "taxonomy_best": {k: v for k, v in all_tax_d[lid]["best_def"].items() if not k.endswith("_ids")},
        }

    highlights_e_unified = [
        {
            "locus_id": loc["locus_id"],
            "chrom": loc["chrom"],
            "start_bp": loc["start_bp"],
            "end_bp": loc["end_bp"],
            "best_def_id": all_tax_e[loc["locus_id"]]["best_def"]["def_id"],
            "all_ext_covered_any": all_tax_e[loc["locus_id"]]["any_all_ext_covered_any"],
            "branch_phased": all_phased_e[loc["locus_id"]]["branch_phased"],
            "linked_core_pair_phased": all_phased_e[loc["locus_id"]]["linked_core_pair_phased"],
        }
        for loc in sorted(stage_e_loci, key=lambda x: (x["chrom"], x["start_bp"]))
        if all_tax_e[loc["locus_id"]]["any_both_branches_exact"]
    ]

    summary = {
        "design_sha256": DESIGN_PIN,
        "inputs": {
            "catalog": catalog_pins(),
            "myf_ledger_sha256": MYF_LEDGER_PIN,
            "stage_e_ledger_sha256": _file_sha256(args.stage_e_ledger),
            "dens_loci_sha256": _file_sha256(args.dens_loci),
            "dens_markers_sha256": _file_sha256(args.dens_markers),
            "markers_snp_sha256": MARKERS_SNP_PIN,
            "phase3_manifest_sha256": phase3.MANIFEST,
        },
        "versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "h5py": h5py.__version__,
        },
        "reserve_spent": 0,
        "phase3_donors": len(clean_donors),
        "phase3_haplotypes": 2 * len(clean_donors),
        "polarity_self_checks": pol_checks,
        "serial_determinism": serial_digests,
        "taxonomy": {
            "stage_d_71_loci": _agg_tax(all_tax_d),
            "stage_e_30_novel_loci": _agg_tax(all_tax_e),
            "internal_reserve_ready": _agg_tax(all_tax_int) if all_tax_int else {"n_loci": 0},
        },
        "stage_d_phased_alignment": {
            "all_71_loci": _agg_phased_d(d_all_list),
            "prev_unaligned_44_loci": _agg_phased_d(d_un44),
            "doubly_validated_10_loci": _agg_phased_d(d_both10),
        },
        "stage_e_phased_alignment": {
            "n_loci": len(stage_e_loci),
            "full_aligned": len(e_full_al),
            "both_strict_present": len(e_both_strict),
            "zero_recombinant_ab": len(e_zero_ab),
            "linked_dual_core_pairs_aligned": len(e_linked_pairs),
            "linked_dual_core_pairs_zero_joint": len(e_linked_zero_joint),
        },
        "highlights_stage_d": highlights_d,
        "highlights_stage_e_unified": highlights_e_unified,
        "archive": {
            "loci_tsv": {"bytes": loci_tsv.stat().st_size, "sha256": _file_sha256(loci_tsv), "rows": len(d_all_list) + len(stage_e_loci)},
            "core_links_tsv": {"bytes": links_tsv.stat().st_size, "sha256": _file_sha256(links_tsv), "rows": len(link_rows)},
            "phased_anatomy_json_gz": {"bytes": anatomy_gz.stat().st_size, "sha256": _file_sha256(anatomy_gz)},
        },
        "runtime_s": round(time.monotonic() - started, 2),
    }
    (args.out / "family_taxonomy.json").write_bytes(canonical(summary) + b"\n")
    sd_un = summary["stage_d_phased_alignment"]["prev_unaligned_44_loci"]
    te = summary["taxonomy"]["stage_e_30_novel_loci"]
    print(
        f"Step 2 done in {summary['runtime_s']}s | "
        f"Stage E unified: any={te['any_core_or_branch_exact']}/30, both_exact={te['any_both_branches_exact']}/30, both_share_core={te['any_both_share_core']}/30 | "
        f"Unaligned 44 rescued: ge5={sd_un['aligned_ge5']}/44, both_intact={sd_un['both_branches_intact_ge5']}/{sd_un['aligned_ge5']}, "
        f"med_r={sd_un['median_mean_signed_r']}, orig_pol={summary['stage_d_phased_alignment']['all_71_loci']['orig_defining_polarity_concordant']}",
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "release-dir", "panel-dir",
        "myf-ledger", "stage-e-ledger", "dens-loci", "dens-markers",
        "markers-snp", "phase-root", "phase-manifest", "out",
    ):
        ap.add_argument("--" + name, required=True, type=Path)
    ap.add_argument("--workers", type=int, default=8)
    run(ap.parse_args())
