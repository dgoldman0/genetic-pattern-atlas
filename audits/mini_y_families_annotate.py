"""Join admitted geography-free lineage cores and branched families against orthogonal layers.

Reads the frozen admitted ledger (`mini_y_families_admitted.json.gz`) and summary JSON,
then joins read-only against:
  1. 1000 Genomes Phase 3 (`1,399` trio-screened donors, `phase-repeat/{c}.npz`),
  2. Ancient diploid & read-archive genomes (`68` DG + `33` read + Karasuk-3 trio),
  3. Prior frozen survey benchmarks (`47` clear cores, `16` coldspot cores,
     `33` modern-branch cores, and `2,183` modern-phased clear cores),
  4. Tier 1+2 archaic / EPO supplement (`audits/archaic_supplement.json`).

None of these annotation layers entered discovery, ranking, or ancient admission.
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
from pathlib import Path
import time
from typing import Any

import numpy as np

from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models import diploid_patterns as dp
from pattern_atlas.models.linked_cores import conditional, holm, phased

STATE: dict[str, Any] = {}

FAMILIES = (
    "tier1_clear",
    "tier2a_clear",
    "tier2b_clear",
    "coldspot_t1",
    "coldspot_t2a",
    "coldspot_t2b",
)


def file_sha256(path: Path) -> str:
    h = sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def maf_band(max_maf: float) -> str:
    if max_maf < 0.03:
        return "<3%"
    if max_maf < 0.05:
        return "3-5%"
    if max_maf < 0.10:
        return "5-10%"
    return "10-25%"


def span_bp_of(
    row: dict[str, Any],
    family: str,
    col_to_bp: dict[int, int] | None = None,
) -> tuple[int, int]:
    if family in ("tier1_clear", "coldspot_t1"):
        bps = row["bp"]
        return int(min(bps)), int(max(bps))
    if family in ("tier2a_clear", "coldspot_t2a"):
        bps = list(row.get("core_bp") or ())
        if not bps and col_to_bp is not None:
            bps = [col_to_bp[int(c)] for c in row["core_cols"]]
        ext = int(row["ext_bp"])
        if bps:
            return int(min(min(bps), ext)), int(max(max(bps), ext))
        return ext, ext
    bps = list(row["core_bp"]) + list(row["ext_a_bp"]) + list(row["ext_b_bp"])
    return int(min(bps)), int(max(bps))


def merge_intervals(spans: list[tuple[int, int, int]], pad: int = 0) -> list[tuple[int, int, int]]:
    """Merge (chrom, start_bp, end_bp) intervals overlapping within `pad` bp."""
    by_chr: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for c, lo, hi in spans:
        by_chr[int(c)].append((int(lo), int(hi)))
    merged: list[tuple[int, int, int]] = []
    for c in sorted(by_chr):
        cur_lo, cur_hi = None, None
        for lo, hi in sorted(by_chr[c]):
            if cur_lo is None:
                cur_lo, cur_hi = lo, hi
            elif lo <= cur_hi + pad:
                cur_hi = max(cur_hi, hi)
            else:
                merged.append((c, cur_lo, cur_hi))
                cur_lo, cur_hi = lo, hi
        if cur_lo is not None:
            merged.append((c, cur_lo, cur_hi))
    return merged


def intervals_overlap(
    a: list[tuple[int, int, int]],
    b: list[tuple[int, int, int]],
    pad: int = 0,
) -> tuple[int, int]:
    """Count intervals in `a` overlapping any in `b`, and vice versa."""
    b_by: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for c, lo, hi in b:
        b_by[c].append((lo, hi))
    a_by: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for c, lo, hi in a:
        a_by[c].append((lo, hi))
    hit_a = sum(
        1 for c, lo, hi in a
        if any(lo <= bhi + pad and hi >= blo - pad for blo, bhi in b_by.get(c, ()))
    )
    hit_b = sum(
        1 for c, lo, hi in b
        if any(lo <= ahi + pad and hi >= alo - pad for alo, ahi in a_by.get(c, ()))
    )
    return hit_a, hit_b


def index_intervals(
    rows: list[dict[str, Any]],
    family: str,
    col_to_bp: dict[int, int] | None = None,
) -> dict[int, list[tuple[int, int]]]:
    merged = merge_intervals([(int(r["chrom"]), *span_bp_of(r, family, col_to_bp)) for r in rows])
    out: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for c, lo, hi in merged:
        out[c].append((lo, hi))
    return out


def overlaps_indexed(indexed: dict[int, list[tuple[int, int]]], chrom: int, lo: int, hi: int) -> bool:
    for alo, ahi in indexed.get(int(chrom), ()):
        if lo <= ahi and hi >= alo:
            return True
    return False


def permute_modern_within_pop(rng: np.random.Generator, first: np.ndarray, pop: np.ndarray) -> np.ndarray:
    """Permute donor indices independently per marker within population strata."""
    out = np.empty_like(first)
    for p in np.unique(pop):
        idx = np.flatnonzero(pop == p)
        perm = rng.permuted(np.broadcast_to(idx, (first.shape[0], len(idx))), axis=1)
        out[:, idx] = np.take_along_axis(first, perm, axis=1)
    return out


def annotate_chrom(chrom: int) -> dict[str, Any]:
    """Annotate all admitted records on one chromosome against modern phase and ancient diploids."""
    st = STATE
    inputs_dir: Path = st["inputs_dir"]
    phase_dir: Path = st["phase_dir"]
    diploid_dir: Path = st["diploid_dir"]
    rep_mask: np.ndarray = st["rep_mask"]
    ext_mask: np.ndarray = st["ext_mask"]
    dg_rep_mask: np.ndarray = st["dg_rep_mask"]
    people_groups: np.ndarray = st["people_groups"]
    people_dates: np.ndarray = st["people_dates"]

    with np.load(inputs_dir / f"{chrom}.npz") as zin:
        in_cols = zin["cols"].astype(np.int64)
        in_minor = zin["minor"].astype(np.int8)
        in_bp = zin["bp"].astype(np.int64)
    in_lookup = {int(c): i for i, c in enumerate(in_cols)}

    with np.load(phase_dir / f"{chrom}.npz") as zph:
        ph_cols = zph["cols"].astype(np.int64)
        ph_first = zph["first"].astype(np.int8)
        ph_opp = zph["opposite"].astype(np.int8)
        ph_pop = zph["pop"].astype(np.int32)
    ph_lookup = {int(c): i for i, c in enumerate(ph_cols)}

    # Matched modern permutation control (within population strata, independent across markers)
    rng_mod = np.random.default_rng(70000 + chrom)
    ph_first_shuf = permute_modern_within_pop(rng_mod, ph_first, ph_pop)

    # Polarity self-checks on chr2 against frozen mini_y_cores.tsv values
    polarity_checks: list[dict[str, Any]] = []
    if chrom == 2:
        for cid, cols_chk, states_chk, exp_copies in (
            ("core_b70860c375c8b0c621c0", [114652, 114655, 114659], [1, 1, 1], 134),
            ("core_b81a32884080e788d146", [153726, 153727, 153729], [1, 1, 1], 120),
        ):
            t_first = np.array([int(in_minor[in_lookup[c]]) == s for c, s in zip(cols_chk, states_chk)], dtype=np.int8)
            pix = [ph_lookup[c] for c in cols_chk]
            calls = ph_first[pix] == t_first[:, None]
            other = ph_opp[pix] == t_first[:, None]
            res = phased(calls, other, ph_pop)
            if res["copies"] != exp_copies:
                raise ValueError(f"Polarity self-check failed on {cid}: got {res['copies']}, expected {exp_copies}")
            polarity_checks.append({"id": cid, "copies": res["copies"], "expected": exp_copies, "ok": True})

    with np.load(diploid_dir / f"{chrom}.npz") as zdp:
        dp_cols = zdp["cols"].astype(np.int64)
        if not np.array_equal(dp_cols, in_cols):
            raise ValueError(f"Diploid cols mismatch on chr{chrom}")
        direct_101 = np.column_stack((zdp["direct"], zdp["read"])).astype(np.int8)
        transmitted = zdp["transmitted"].astype(np.int8)  # (M, 2, 2)
        imputed = zdp["imputed"].astype(np.int8)  # (M, 33, 2)

    # Permuted-site diploid negative control (identical convention to mini_y_diploid.py)
    rng_dp = np.random.default_rng(50000 + chrom)
    perm_ix = dp.permute_sites(rng_dp, np.broadcast_to(people_groups, direct_101.shape))
    direct_101_shuf = np.take_along_axis(direct_101, perm_ix, axis=1)

    def target_first_bits(cols: list[int], states: list[int]) -> tuple[list[int], np.ndarray]:
        ix = [in_lookup[int(c)] for c in cols]
        tf = np.array([int(in_minor[i]) == int(s) for i, s in zip(ix, states)], dtype=bool)
        return ix, tf

    def diploid_cert_counts(dose_mat: np.ndarray, ix: list[int], tf: np.ndarray) -> dict[str, int]:
        od = dp.orient(dose_mat[ix], tf[:, None])
        b = dp.bounds(od)
        c_all = int((b[rep_mask] == dp.CERTAIN).sum())
        c_dg = int((b[dg_rep_mask] == dp.CERTAIN).sum())
        c_ext = int((b[ext_mask] == dp.CERTAIN).sum())
        p_all = int((b[rep_mask] >= dp.POSSIBLE).sum())
        return {"certain_rep97": c_all, "certain_dg68": c_dg, "certain_ext12": c_ext, "possible_rep97": p_all}

    def tr_copies_count(ix: list[int], tf: np.ndarray) -> int:
        v = dp.copies(transmitted[ix], tf.astype(np.int8))
        return int((v == 1).sum())

    def imp_copies_count(ix: list[int], tf: np.ndarray) -> int:
        v = dp.copies(imputed[ix], tf.astype(np.int8))
        return int((v == 1).sum())

    # 1. Annotate Tier 1 two-way cores (`tier1_clear` + `coldspot_t1`)
    t1_results: dict[str, list[dict[str, Any]]] = {"tier1_clear": [], "coldspot_t1": []}
    for fam in ("tier1_clear", "coldspot_t1"):
        for r in st["t1_twoway_by_chr"][fam].get(chrom, ()):
            cols = [int(c) for c in r["cols"]]
            states = [int(s) for s in r["states"]]
            ix, tf = target_first_bits(cols, states)
            band = maf_band(float(max(r["maf"])))
            mixed = bool(r["mixed_polarity"])

            d_real = diploid_cert_counts(direct_101, ix, tf)
            d_shuf = diploid_cert_counts(direct_101_shuf, ix, tf)
            tr_cnt = tr_copies_count(ix, tf)
            any_single = (d_real["certain_rep97"] > 0) or (tr_cnt > 0)
            any_single_shuf = d_shuf["certain_rep97"] > 0

            aligned = all(c in ph_lookup for c in cols)
            ph_rec: dict[str, Any] = {"aligned": aligned}
            if aligned:
                pix = [ph_lookup[c] for c in cols]
                tf_i = tf.astype(np.int8)[:, None]
                calls = ph_first[pix] == tf_i
                other = ph_opp[pix] == tf_i
                res = phased(calls, other, ph_pop)
                calls_s = ph_first_shuf[pix] == tf_i
                res_s = phased(calls_s, other, ph_pop)
                opp_complete = int(((ph_opp[pix] == tf_i).all(axis=0)).sum())
                ph_rec.update({
                    "copies": res["copies"],
                    "copies_2798": res["copies"] + opp_complete,
                    "populations": res["populations"],
                    "other_max": res["other_max"],
                    "p": float(res["p"]),
                    "shuf_copies": res_s["copies"],
                    "shuf_p": float(res_s["p"]),
                })

            t1_results[fam].append({
                "id": r["id"],
                "chrom": chrom,
                "size": len(cols),
                "band": band,
                "mixed": mixed,
                "diploid_real": d_real,
                "diploid_shuf": d_shuf,
                "transmitted": tr_cnt,
                "single_copy_real": any_single,
                "single_copy_shuf": any_single_shuf,
                "phase": ph_rec,
            })

    # 2. Annotate Tier 2A two-way nested/flanking extensions (`tier2a_clear` + `coldspot_t2a`)
    t2a_results: dict[str, list[dict[str, Any]]] = {"tier2a_clear": [], "coldspot_t2a": []}
    for fam in ("tier2a_clear", "coldspot_t2a"):
        for r in st["t2a_twoway_by_chr"][fam].get(chrom, ()):
            c_cols = [int(c) for c in r["core_cols"]]
            c_states = [int(s) for s in r["core_states"]]
            e_col = int(r["ext_col"])
            e_state = int(r["ext_state"])
            full_cols = c_cols + [e_col]
            full_states = c_states + [e_state]
            ix_full, tf_full = target_first_bits(full_cols, full_states)
            ix_core, tf_core = ix_full[:-1], tf_full[:-1]
            tf_non_ext = np.append(tf_core, ~tf_full[-1])

            d_full = diploid_cert_counts(direct_101, ix_full, tf_full)
            d_full_shuf = diploid_cert_counts(direct_101_shuf, ix_full, tf_full)
            d_anc = diploid_cert_counts(direct_101, ix_full, tf_non_ext)
            tr_full = tr_copies_count(ix_full, tf_full)
            tr_anc = tr_copies_count(ix_full, tf_non_ext)

            aligned = all(c in ph_lookup for c in full_cols)
            ph_rec = {"aligned": aligned}
            if aligned:
                pix_c = [ph_lookup[c] for c in c_cols]
                pix_e = ph_lookup[e_col]
                tf_c = tf_core.astype(np.int8)[:, None]
                tf_e = int(tf_full[-1])
                # Check across 1399 first copies (independent) and all 2798 copies
                c_f = (ph_first[pix_c] == tf_c).all(axis=0)
                e_f = ph_first[pix_e] == tf_e
                c_o = (ph_opp[pix_c] == tf_c).all(axis=0)
                e_o = ph_opp[pix_e] == tf_e
                n_core_1 = int(c_f.sum())
                n_ext_1 = int(e_f.sum())
                n_both_1 = int((c_f & e_f).sum())
                n_core_2 = n_core_1 + int(c_o.sum())
                n_ext_2 = n_ext_1 + int(e_o.sum())
                n_both_2 = n_both_1 + int((c_o & e_o).sum())
                cont = (n_both_2 / n_ext_2) if n_ext_2 > 0 else None
                core_frac = (n_both_2 / n_core_2) if n_core_2 > 0 else None
                ph_rec.update({
                    "n_core_1399": n_core_1,
                    "n_ext_1399": n_ext_1,
                    "n_both_1399": n_both_1,
                    "n_core_2798": n_core_2,
                    "n_ext_2798": n_ext_2,
                    "n_both_2798": n_both_2,
                    "containment_2798": round(cont, 4) if cont is not None else None,
                    "core_frac_2798": round(core_frac, 4) if core_frac is not None else None,
                })

            t2a_results[fam].append({
                "id": r["id"],
                "chrom": chrom,
                "tag": r["tag"],
                "core_size": len(c_cols),
                "ext_maf": float(r["ext_maf"]),
                "ext_state": e_state,
                "single_copy_full": (d_full["certain_rep97"] > 0) or (tr_full > 0),
                "single_copy_full_shuf": d_full_shuf["certain_rep97"] > 0,
                "single_copy_ext12": d_full["certain_ext12"] > 0,
                "both_anc_and_der_diploid": (
                    ((d_full["certain_rep97"] > 0) or (tr_full > 0))
                    and ((d_anc["certain_rep97"] > 0) or (tr_anc > 0))
                ),
                "phase": ph_rec,
            })

    # 3. Annotate ALL Tier 2B union branched families (`tier2b_clear` + `coldspot_t2b`) in full detail
    t2b_results: dict[str, list[dict[str, Any]]] = {"tier2b_clear": [], "coldspot_t2b": []}
    for fam in ("tier2b_clear", "coldspot_t2b"):
        for r in st["t2b_union_by_chr"][fam].get(chrom, ()):
            c_cols = [int(c) for c in r["core_cols"]]
            c_st = [int(s) for s in r["core_states"]]
            a_cols = [int(c) for c in r["ext_a_cols"]]
            a_st = [int(s) for s in r["ext_a_states"]]
            b_cols = [int(c) for c in r["ext_b_cols"]]
            b_st = [int(s) for s in r["ext_b_states"]]

            ix_c, tf_c = target_first_bits(c_cols, c_st)
            ix_a, tf_a = target_first_bits(a_cols, a_st)
            ix_b, tf_b = target_first_bits(b_cols, b_st)

            ix_ca, tf_ca = ix_c + ix_a, np.concatenate([tf_c, tf_a])
            ix_cb, tf_cb = ix_c + ix_b, np.concatenate([tf_c, tf_b])
            ix_cab, tf_cab = ix_c + ix_a + ix_b, np.concatenate([tf_c, tf_a, tf_b])
            # Branch A excluding B (all B markers in opposite state) and vice versa
            tf_ca_nob = np.concatenate([tf_c, tf_a, ~tf_b])
            tf_cb_noa = np.concatenate([tf_c, ~tf_a, tf_b])

            def dp_summary(dose_mat: np.ndarray) -> dict[str, Any]:
                dc = diploid_cert_counts(dose_mat, ix_c, tf_c)
                da = diploid_cert_counts(dose_mat, ix_ca, tf_ca)
                db = diploid_cert_counts(dose_mat, ix_cb, tf_cb)
                da_excl = diploid_cert_counts(dose_mat, ix_cab, tf_ca_nob)
                db_excl = diploid_cert_counts(dose_mat, ix_cab, tf_cb_noa)
                dab = diploid_cert_counts(dose_mat, ix_cab, tf_cab)
                return {
                    "core": dc,
                    "branch_a": da,
                    "branch_b": db,
                    "branch_a_excl_b": da_excl,
                    "branch_b_excl_a": db_excl,
                    "both_ab": dab,
                }

            dp_real = dp_summary(direct_101)
            dp_shuf = dp_summary(direct_101_shuf)
            tr_rec = {
                "core": tr_copies_count(ix_c, tf_c),
                "branch_a": tr_copies_count(ix_ca, tf_ca),
                "branch_b": tr_copies_count(ix_cb, tf_cb),
                "branch_a_excl_b": tr_copies_count(ix_cab, tf_ca_nob),
                "branch_b_excl_a": tr_copies_count(ix_cab, tf_cb_noa),
                "both_ab": tr_copies_count(ix_cab, tf_cab),
            }
            imp_rec = {
                "core": imp_copies_count(ix_c, tf_c),
                "branch_a_excl_b": imp_copies_count(ix_cab, tf_ca_nob),
                "branch_b_excl_a": imp_copies_count(ix_cab, tf_cb_noa),
                "both_ab": imp_copies_count(ix_cab, tf_cab),
            }
            # Dates of ancient diploid representatives with CERTAIN branch A or branch B
            od_a = dp.orient(direct_101[ix_ca], tf_ca[:, None])
            od_b = dp.orient(direct_101[ix_cb], tf_cb[:, None])
            ba_mask = (dp.bounds(od_a) == dp.CERTAIN) & rep_mask
            bb_mask = (dp.bounds(od_b) == dp.CERTAIN) & rep_mask
            dates_a = sorted(float(x) for x in people_dates[ba_mask] if np.isfinite(x))
            dates_b = sorted(float(x) for x in people_dates[bb_mask] if np.isfinite(x))

            # Modern Phase 3 check (both full alignment and partial alignment when >=1 marker per branch aligns)
            c_al = all(c in ph_lookup for c in c_cols)
            a_al_idx = [k for k, c in enumerate(a_cols) if c in ph_lookup]
            b_al_idx = [k for k, c in enumerate(b_cols) if c in ph_lookup]
            full_al = c_al and (len(a_al_idx) == len(a_cols)) and (len(b_al_idx) == len(b_cols))
            part_al = c_al and (len(a_al_idx) >= 1) and (len(b_al_idx) >= 1)

            ph_rec: dict[str, Any] = {
                "core_aligned": c_al,
                "full_aligned": full_al,
                "partial_aligned": part_al,
                "a_aligned": f"{len(a_al_idx)}/{len(a_cols)}",
                "b_aligned": f"{len(b_al_idx)}/{len(b_cols)}",
            }
            if part_al:
                pix_c = [ph_lookup[c] for c in c_cols]
                pix_a = [ph_lookup[a_cols[k]] for k in a_al_idx]
                pix_b = [ph_lookup[b_cols[k]] for k in b_al_idx]
                tf_c_i = tf_c.astype(np.int8)[:, None]
                tf_a_i = tf_a[a_al_idx].astype(np.int8)[:, None]
                tf_b_i = tf_b[b_al_idx].astype(np.int8)[:, None]

                def count_hap(mat: np.ndarray) -> dict[str, Any]:
                    mc = (mat[pix_c] == tf_c_i).all(axis=0)
                    ma = (mat[pix_a] == tf_a_i).all(axis=0)
                    mb = (mat[pix_b] == tf_b_i).all(axis=0)
                    a_only = mc & ma & (~mb)
                    b_only = mc & mb & (~ma)
                    both = mc & ma & mb
                    core_only = mc & (~ma) & (~mb)
                    return {
                        "core": int(mc.sum()),
                        "a_only": int(a_only.sum()),
                        "b_only": int(b_only.sum()),
                        "both_ab": int(both.sum()),
                        "core_only": int(core_only.sum()),
                        "mc": mc,
                        "ma": ma,
                        "mb": mb,
                        "a_only_mask": a_only,
                        "b_only_mask": b_only,
                    }

                c1 = count_hap(ph_first)
                c2 = count_hap(ph_opp)
                # Stratified incompatibility test on first copy (1 per donor) within core carriers:
                # test negative association between ma and mb (equivalently positive association between ma and ~mb)
                if c1["core"] >= 4 and (c1["a_only"] + c1["both_ab"]) > 0 and (c1["b_only"] + c1["both_ab"]) > 0:
                    mc1 = c1["mc"]
                    p_excl, floor_excl = conditional(c1["ma"][mc1], (~c1["mb"])[mc1], ph_pop[mc1])
                else:
                    p_excl, floor_excl = 1.0, 1.0

                pops_a = len(set(ph_pop[c1["a_only_mask"]].tolist()) | set(ph_pop[c2["a_only_mask"]].tolist()))
                pops_b = len(set(ph_pop[c1["b_only_mask"]].tolist()) | set(ph_pop[c2["b_only_mask"]].tolist()))

                ph_rec.update({
                    "first_1399": {k: c1[k] for k in ("core", "a_only", "b_only", "both_ab", "core_only")},
                    "all_2798": {
                        k: c1[k] + c2[k] for k in ("core", "a_only", "b_only", "both_ab", "core_only")
                    },
                    "pops_a": pops_a,
                    "pops_b": pops_b,
                    "p_excl_within_core": float(p_excl),
                    "floor_excl_within_core": float(floor_excl),
                })

            t2b_results[fam].append({
                "id": r["id"],
                "chrom": chrom,
                "start_bp": int(min(r["core_bp"] + r["ext_a_bp"] + r["ext_b_bp"])),
                "end_bp": int(max(r["core_bp"] + r["ext_a_bp"] + r["ext_b_bp"])),
                "core_size": len(c_cols),
                "a_size": len(a_cols),
                "b_size": len(b_cols),
                "core_cols": c_cols,
                "core_states": c_st,
                "ext_a_cols": a_cols,
                "ext_a_states": a_st,
                "ext_b_cols": b_cols,
                "ext_b_states": b_st,
                "directions": r["_directions"],
                "interval_two_way": r["_interval_two_way"],
                "weaker_gain_m1": float(r["weaker_gain_m1"]),
                "pooled_gain_m1": float(r["pooled_gain_m1"]),
                "core_gain_m0": float(r["core_gain_m0"]),
                "branch_hits": list(r["branch_hits"]),
                "branch_sites": list(r["branch_sites"]),
                "incompat_ratio": float(r["incompat_ratio"]),
                "span_cm": (
                    round(float(r["span_cm"][1] - r["span_cm"][0]), 6)
                    if isinstance(r["span_cm"], list)
                    else float(r["span_cm"])
                ),
                "diploid_real": dp_real,
                "diploid_shuf": dp_shuf,
                "transmitted": tr_rec,
                "imputed_read33": imp_rec,
                "diploid_dates_a": [dates_a[0], dates_a[-1]] if dates_a else [],
                "diploid_dates_b": [dates_b[0], dates_b[-1]] if dates_b else [],
                "phase": ph_rec,
            })

    return {
        "chrom": chrom,
        "polarity_checks": polarity_checks,
        "tier1": t1_results,
        "tier2a": t2a_results,
        "tier2b": t2b_results,
    }


def summarize_tier1(records: list[dict[str, Any]]) -> dict[str, Any]:
    aligned = [r for r in records if r["phase"]["aligned"]]
    if aligned:
        pvals = [r["phase"]["p"] for r in aligned]
        adj = holm(pvals)
        shuf_adj = holm([r["phase"]["shuf_p"] for r in aligned])
        for r, ap, sap in zip(aligned, adj, shuf_adj):
            r["phase"]["holm_p"] = float(ap)
            r["phase"]["shuf_holm_p"] = float(sap)

    def agg(sub: list[dict[str, Any]]) -> dict[str, Any]:
        al = [r for r in sub if r["phase"]["aligned"]]
        return {
            "n": len(sub),
            "phase_aligned": len(al),
            "phase_copies_ge1": sum(1 for r in al if r["phase"]["copies_2798"] >= 1),
            "phase_copies_ge4": sum(1 for r in al if r["phase"]["copies"] >= 4),
            "phase_holm_005": sum(1 for r in al if r["phase"]["copies"] >= 4 and r["phase"]["holm_p"] <= 0.005),
            "phase_raw_1e4": sum(1 for r in al if r["phase"]["copies"] >= 4 and r["phase"]["p"] <= 1e-4),
            "phase_shuf_holm_005": sum(
                1 for r in al if r["phase"]["shuf_copies"] >= 4 and r["phase"]["shuf_holm_p"] <= 0.005
            ),
            "diploid_single_copy": sum(1 for r in sub if r["single_copy_real"]),
            "diploid_single_copy_shuf": sum(1 for r in sub if r["single_copy_shuf"]),
            "diploid_dg68_certain": sum(1 for r in sub if r["diploid_real"]["certain_dg68"] > 0),
            "diploid_ext12_certain": sum(1 for r in sub if r["diploid_real"]["certain_ext12"] > 0),
            "diploid_ext12_shuf": sum(1 for r in sub if r["diploid_shuf"]["certain_ext12"] > 0),
            "karasuk3_transmitted": sum(1 for r in sub if r["transmitted"] > 0),
        }

    out = {"overall": agg(records), "by_maf_band": {}, "by_polarity": {}, "by_size": {}}
    for b in ("<3%", "3-5%", "5-10%", "10-25%"):
        out["by_maf_band"][b] = agg([r for r in records if r["band"] == b])
    out["by_polarity"]["minor_only"] = agg([r for r in records if not r["mixed"]])
    out["by_polarity"]["mixed_polarity"] = agg([r for r in records if r["mixed"]])
    out["by_size"]["m3"] = agg([r for r in records if r["size"] == 3])
    out["by_size"]["m4"] = agg([r for r in records if r["size"] == 4])
    out["by_size"]["m5_plus"] = agg([r for r in records if r["size"] >= 5])
    return out


def summarize_tier2a(records: list[dict[str, Any]]) -> dict[str, Any]:
    def agg(sub: list[dict[str, Any]]) -> dict[str, Any]:
        al = [r for r in sub if r["phase"]["aligned"]]
        obs_ext = [r for r in al if r["phase"]["n_ext_2798"] >= 4]
        cont_vals = [r["phase"]["containment_2798"] for r in obs_ext if r["phase"]["containment_2798"] is not None]
        nested_strict = sum(
            1 for r in obs_ext
            if r["phase"]["containment_2798"] >= 0.80
            and r["phase"]["core_frac_2798"] is not None
            and r["phase"]["core_frac_2798"] < 0.80
        )
        return {
            "n": len(sub),
            "phase_aligned": len(al),
            "phase_ext_ge4": len(obs_ext),
            "phase_both_ge1": sum(1 for r in al if r["phase"]["n_both_2798"] >= 1),
            "phase_containment_ge50": sum(1 for c in cont_vals if c >= 0.50),
            "phase_containment_ge80": sum(1 for c in cont_vals if c >= 0.80),
            "phase_strict_nested_subclade": nested_strict,
            "phase_median_containment": round(float(np.median(cont_vals)), 4) if cont_vals else None,
            "diploid_single_copy_full": sum(1 for r in sub if r["single_copy_full"]),
            "diploid_single_copy_shuf": sum(1 for r in sub if r["single_copy_full_shuf"]),
            "diploid_ext12_full": sum(1 for r in sub if r["single_copy_ext12"]),
            "diploid_both_anc_and_der": sum(1 for r in sub if r["both_anc_and_der_diploid"]),
        }

    return {
        "overall": agg(records),
        "by_tag": {
            t: agg([r for r in records if r["tag"] == t])
            for t in ("interior_nested", "flanking_extension")
        },
        "by_core_size": {
            "mc2": agg([r for r in records if r["core_size"] == 2]),
            "mc3_plus": agg([r for r in records if r["core_size"] >= 3]),
        },
        "by_ext_polarity": {
            "ext_minor_1": agg([r for r in records if r["ext_state"] == 1]),
            "ext_major_0": agg([r for r in records if r["ext_state"] == 0]),
        },
    }


def summarize_tier2b(records: list[dict[str, Any]]) -> dict[str, Any]:
    def has_branch_dp(r: dict[str, Any], side: str, excl: bool = False, shuf: bool = False) -> bool:
        key = f"branch_{side}_excl_{'b' if side == 'a' else 'a'}" if excl else f"branch_{side}"
        if shuf:
            return r["diploid_shuf"][key]["certain_rep97"] > 0
        return (r["diploid_real"][key]["certain_rep97"] > 0) or (r["transmitted"][key] > 0)

    def agg(sub: list[dict[str, Any]]) -> dict[str, Any]:
        full_al = [r for r in sub if r["phase"]["full_aligned"]]
        part_al = [r for r in sub if r["phase"]["partial_aligned"]]
        clean_2_2 = lambda lst: sum(
            1 for r in lst
            if r["phase"]["all_2798"]["a_only"] >= 2
            and r["phase"]["all_2798"]["b_only"] >= 2
            and (
                r["phase"]["all_2798"]["both_ab"] == 0
                or r["phase"]["all_2798"]["both_ab"] <= 0.10 * min(
                    r["phase"]["all_2798"]["a_only"], r["phase"]["all_2798"]["b_only"]
                )
            )
        )
        zero_ab_2 = lambda lst: sum(
            1 for r in lst
            if r["phase"]["all_2798"]["a_only"] >= 2
            and r["phase"]["all_2798"]["b_only"] >= 2
            and r["phase"]["all_2798"]["both_ab"] == 0
        )
        both_1_1 = lambda lst: sum(
            1 for r in lst
            if r["phase"]["all_2798"]["a_only"] >= 1 and r["phase"]["all_2798"]["b_only"] >= 1
        )
        return {
            "n": len(sub),
            "exact_two_way": sum(1 for r in sub if len(r["directions"]) == 2),
            "interval_two_way": sum(1 for r in sub if r["interval_two_way"]),
            "core_mc2": sum(1 for r in sub if r["core_size"] == 2),
            "core_mc3_plus": sum(1 for r in sub if r["core_size"] >= 3),
            "phase_full_aligned": len(full_al),
            "phase_full_both_ge1": both_1_1(full_al),
            "phase_full_clean_ge2": clean_2_2(full_al),
            "phase_full_zero_ab_ge2": zero_ab_2(full_al),
            "phase_partial_aligned": len(part_al),
            "phase_partial_both_ge1": both_1_1(part_al),
            "phase_partial_clean_ge2": clean_2_2(part_al),
            "phase_partial_zero_ab_ge2": zero_ab_2(part_al),
            "phase_p_excl_le_001": sum(
                1 for r in part_al if r["phase"]["p_excl_within_core"] <= 0.01
            ),
            "diploid_core_certain": sum(
                1 for r in sub if (r["diploid_real"]["core"]["certain_rep97"] > 0 or r["transmitted"]["core"] > 0)
            ),
            "diploid_both_branches_certain": sum(
                1 for r in sub if has_branch_dp(r, "a") and has_branch_dp(r, "b")
            ),
            "diploid_both_branches_excl_certain": sum(
                1 for r in sub if has_branch_dp(r, "a", excl=True) and has_branch_dp(r, "b", excl=True)
            ),
            "diploid_both_branches_excl_zero_ab": sum(
                1 for r in sub
                if has_branch_dp(r, "a", excl=True)
                and has_branch_dp(r, "b", excl=True)
                and r["diploid_real"]["both_ab"]["certain_rep97"] == 0
                and r["transmitted"]["both_ab"] == 0
            ),
            "diploid_both_branches_shuf": sum(
                1 for r in sub if has_branch_dp(r, "a", shuf=True) and has_branch_dp(r, "b", shuf=True)
            ),
            "diploid_ext12_any_branch": sum(
                1 for r in sub
                if r["diploid_real"]["branch_a"]["certain_ext12"] > 0
                or r["diploid_real"]["branch_b"]["certain_ext12"] > 0
            ),
            "diploid_ext12_both_branches": sum(
                1 for r in sub
                if r["diploid_real"]["branch_a"]["certain_ext12"] > 0
                and r["diploid_real"]["branch_b"]["certain_ext12"] > 0
            ),
            "karasuk3_any_branch": sum(
                1 for r in sub if r["transmitted"]["branch_a"] > 0 or r["transmitted"]["branch_b"] > 0
            ),
        }

    return {
        "overall": agg(records),
        "exact_two_way": agg([r for r in records if len(r["directions"]) == 2]),
        "interval_two_way": agg([r for r in records if r["interval_two_way"]]),
        "core_mc2": agg([r for r in records if r["core_size"] == 2]),
        "core_mc3_plus": agg([r for r in records if r["core_size"] >= 3]),
    }


def benchmark_recovery(
    admitted: dict[str, Any],
    prior_survey_dir: Path,
    prior_branches_tsv: Path,
    archaic_json: Path,
    col_to_bp: dict[int, int],
) -> dict[str, Any]:
    """Compare new admissions against frozen prior survey benchmarks and archaic annotations."""
    # Index new admissions by (chrom, cols_tuple, states_tuple) and by merged intervals
    def build_sets(fam: str) -> dict[str, Any]:
        ab = admitted["AB|real"][fam]
        ba = admitted["BA|real"][fam]
        ab_keys = {(int(r["chrom"]), tuple(int(c) for c in r["cols"]), tuple(int(s) for s in r["states"])) for r in ab}
        ba_keys = {(int(r["chrom"]), tuple(int(c) for c in r["cols"]), tuple(int(s) for s in r["states"])) for r in ba}
        return {
            "ab_keys": ab_keys,
            "ba_keys": ba_keys,
            "union_keys": ab_keys | ba_keys,
            "both_keys": ab_keys & ba_keys,
            "union_ivs": index_intervals(ab + ba, fam, col_to_bp),
            "both_ivs": index_intervals(
                [r for r in ab if (int(r["chrom"]), tuple(int(c) for c in r["cols"]), tuple(int(s) for s in r["states"])) in ba_keys],
                fam,
                col_to_bp,
            ),
        }

    t1_clear = build_sets("tier1_clear")
    cold_t1 = build_sets("coldspot_t1")
    t2a_ivs = index_intervals(admitted["AB|real"]["tier2a_clear"] + admitted["BA|real"]["tier2a_clear"], "tier2a_clear", col_to_bp)
    t2b_ivs = index_intervals(admitted["AB|real"]["tier2b_clear"] + admitted["BA|real"]["tier2b_clear"], "tier2b_clear", col_to_bp)
    c2b_ivs = index_intervals(admitted["AB|real"]["coldspot_t2b"] + admitted["BA|real"]["coldspot_t2b"], "coldspot_t2b", col_to_bp)

    # Read 33 modern-branch core IDs
    with prior_branches_tsv.open() as fh:
        branch_ids = {row["id"] for row in csv.DictReader(fh, delimiter="\t")}

    prior_clear_47 = []
    prior_cold_16 = []
    prior_phased_2183 = []
    prior_branch_33 = []
    for ch in CHROMS:
        with gzip.open(prior_survey_dir / f"cores-real-{ch}.json.gz", "rt") as fh:
            rows = json.load(fh)["rows"]
        for r in rows:
            item = {
                "id": r["id"],
                "chrom": int(r["chrom"]),
                "cols": tuple(int(c) for c in r["cols"]),
                "states": tuple(1 for _ in r["cols"]),
                "lo": int(min(r["bp"])),
                "hi": int(max(r["bp"])),
                "ancient": bool(r["ancient"]),
                "phase": bool(r["phase"]),
                "flag": r["flag"],
            }
            if r["flag"] == "":
                if r["ancient"]:
                    prior_clear_47.append(item)
                if r["phase"]:
                    prior_phased_2183.append(item)
                if r["id"] in branch_ids:
                    prior_branch_33.append(item)
            elif r["flag"] == "low_recombination" and r["ancient"]:
                prior_cold_16.append(item)

    def score_prior(items: list[dict[str, Any]], target_sets: dict[str, Any]) -> dict[str, Any]:
        ex_u = ex_b = iv_u = iv_b = iv_any_tier = 0
        missed_ids = []
        for it in items:
            key = (it["chrom"], it["cols"], it["states"])
            in_u = key in target_sets["union_keys"]
            in_b = key in target_sets["both_keys"]
            ov_u = overlaps_indexed(target_sets["union_ivs"], it["chrom"], it["lo"], it["hi"])
            ov_b = overlaps_indexed(target_sets["both_ivs"], it["chrom"], it["lo"], it["hi"])
            ov_any = (
                ov_u
                or overlaps_indexed(t2a_ivs, it["chrom"], it["lo"], it["hi"])
                or overlaps_indexed(t2b_ivs, it["chrom"], it["lo"], it["hi"])
            )
            ex_u += int(in_u)
            ex_b += int(in_b)
            iv_u += int(ov_u)
            iv_b += int(ov_b)
            iv_any_tier += int(ov_any)
            if not ov_u:
                missed_ids.append(it["id"])
        ivs = merge_intervals([(it["chrom"], it["lo"], it["hi"]) for it in items])
        iv_hit_u = sum(1 for c, lo, hi in ivs if overlaps_indexed(target_sets["union_ivs"], c, lo, hi))
        iv_hit_b = sum(1 for c, lo, hi in ivs if overlaps_indexed(target_sets["both_ivs"], c, lo, hi))
        return {
            "n_defs": len(items),
            "n_intervals": len(ivs),
            "exact_union": ex_u,
            "exact_two_way": ex_b,
            "def_interval_union": iv_u,
            "def_interval_two_way": iv_b,
            "def_interval_any_clear_tier": iv_any_tier,
            "merged_interval_union": iv_hit_u,
            "merged_interval_two_way": iv_hit_b,
            "missed_interval_ids": missed_ids[:20],
        }

    # Archaic companion patterns (73) and catalog annotations (231)
    arc = json.loads(archaic_json.read_text())
    comp = arc["companion_patterns"]
    ann = arc["annotations"]

    def overlap_archaic_list(items: list[dict[str, Any]]) -> dict[str, Any]:
        hits_t1_u = hits_t1_b = hits_cold = hits_t2a = hits_t2b = hits_c2b = 0
        t2b_overlaps = []
        for it in items:
            c, lo, hi = int(it["chrom"]), int(it["start_bp"]), int(it["end_bp"])
            h_t1_u = overlaps_indexed(t1_clear["union_ivs"], c, lo, hi)
            h_t1_b = overlaps_indexed(t1_clear["both_ivs"], c, lo, hi)
            h_cold = overlaps_indexed(cold_t1["union_ivs"], c, lo, hi)
            h_t2a = overlaps_indexed(t2a_ivs, c, lo, hi)
            h_t2b = overlaps_indexed(t2b_ivs, c, lo, hi)
            h_c2b = overlaps_indexed(c2b_ivs, c, lo, hi)
            hits_t1_u += int(h_t1_u)
            hits_t1_b += int(h_t1_b)
            hits_cold += int(h_cold)
            hits_t2a += int(h_t2a)
            hits_t2b += int(h_t2b)
            hits_c2b += int(h_c2b)
            if h_t2b or h_c2b:
                t2b_overlaps.append({
                    "id": it.get("pattern_id") or it.get("target_id"),
                    "category": it.get("category"),
                    "chrom": c,
                    "start_bp": lo,
                    "end_bp": hi,
                    "maf_band": it.get("metrics", {}).get("maf_band"),
                    "in_tier2b_clear": h_t2b,
                    "in_coldspot_t2b": h_c2b,
                })
        return {
            "n": len(items),
            "overlap_tier1_clear_union": hits_t1_u,
            "overlap_tier1_clear_two_way": hits_t1_b,
            "overlap_coldspot_t1_union": hits_cold,
            "overlap_any_t1_union": sum(
                1 for it in items
                if overlaps_indexed(t1_clear["union_ivs"], int(it["chrom"]), int(it["start_bp"]), int(it["end_bp"]))
                or overlaps_indexed(cold_t1["union_ivs"], int(it["chrom"]), int(it["start_bp"]), int(it["end_bp"]))
            ),
            "overlap_tier2a_clear_union": hits_t2a,
            "overlap_tier2b_clear_union": hits_t2b,
            "overlap_coldspot_t2b_union": hits_c2b,
            "t2b_overlapping_items": t2b_overlaps,
        }

    comp_ge5 = [x for x in comp if float(x["metrics"]["max_ref_maf"]) >= 0.05]
    comp_lt5 = [x for x in comp if float(x["metrics"]["max_ref_maf"]) < 0.05]

    return {
        "prior_clear_47": score_prior(prior_clear_47, t1_clear),
        "prior_coldspot_16": score_prior(prior_cold_16, cold_t1),
        "prior_modern_branch_33": score_prior(prior_branch_33, t1_clear),
        "prior_modern_phased_2183": score_prior(prior_phased_2183, t1_clear),
        "archaic_companions_all_73": overlap_archaic_list(comp),
        "archaic_companions_ge5_43": overlap_archaic_list(comp_ge5),
        "archaic_companions_lt5_30": overlap_archaic_list(comp_lt5),
        "archaic_catalog_annotations_231": overlap_archaic_list(ann),
    }


def compute_interval_replication(
    admitted: dict[str, Any],
    col_to_bp: dict[int, int],
) -> dict[str, Any]:
    """Compute exact and interval-level AB vs BA replication across all 6 real families."""
    out: dict[str, Any] = {}
    for fam in FAMILIES:
        ab = admitted["AB|real"][fam]
        ba = admitted["BA|real"][fam]
        ivs_ab = merge_intervals([(int(r["chrom"]), *span_bp_of(r, fam, col_to_bp)) for r in ab])
        ivs_ba = merge_intervals([(int(r["chrom"]), *span_bp_of(r, fam, col_to_bp)) for r in ba])
        ivs_union = merge_intervals(ivs_ab + ivs_ba)
        ov_ab, ov_ba = intervals_overlap(ivs_ab, ivs_ba, pad=0)
        ov_ab_50k, ov_ba_50k = intervals_overlap(ivs_ab, ivs_ba, pad=50_000)

        ab_ids = {r["id"] for r in ab}
        ba_ids = {r["id"] for r in ba}
        both_rows = [r for r in ab if r["id"] in ba_ids]
        ivs_exact_both = merge_intervals([(int(r["chrom"]), *span_bp_of(r, fam, col_to_bp)) for r in both_rows])

        entry: dict[str, Any] = {
            "defs_ab": len(ab),
            "defs_ba": len(ba),
            "defs_exact_both": len(ab_ids & ba_ids),
            "defs_union": len(ab_ids | ba_ids),
            "ivs_ab": len(ivs_ab),
            "ivs_ba": len(ivs_ba),
            "ivs_exact_both": len(ivs_exact_both),
            "ivs_union": len(ivs_union),
            "ivs_ab_overlapping_ba": ov_ab,
            "ivs_ba_overlapping_ab": ov_ba,
            "ivs_ab_within_50kb_ba": ov_ab_50k,
            "ivs_ba_within_50kb_ab": ov_ba_50k,
        }
        if fam in ("tier1_clear", "coldspot_t1"):
            entry["two_way_by_maf_band"] = dict(Counter(maf_band(float(max(r["maf"]))) for r in both_rows))
            entry["two_way_mixed_polarity"] = sum(1 for r in both_rows if r["mixed_polarity"])
            entry["two_way_by_route"] = dict(Counter("+".join(sorted(r["routes"])) for r in both_rows))
            entry["two_way_by_size"] = dict(Counter(str(len(r["cols"])) for r in both_rows))
        elif fam in ("tier2a_clear", "coldspot_t2a"):
            entry["two_way_by_tag"] = dict(Counter(r["tag"] for r in both_rows))
            entry["two_way_mc2"] = sum(1 for r in both_rows if len(r["core_cols"]) == 2)
            entry["two_way_ext_major_0"] = sum(1 for r in both_rows if int(r["ext_state"]) == 0)
        elif fam in ("tier2b_clear", "coldspot_t2b"):
            union_rows = {r["id"]: r for r in ab}
            for r in ba:
                union_rows.setdefault(r["id"], r)
            entry["union_mc2"] = sum(1 for r in union_rows.values() if len(r["core_cols"]) == 2)
            entry["union_mc3_plus"] = sum(1 for r in union_rows.values() if len(r["core_cols"]) >= 3)
            entry["exact_both_mc2"] = sum(1 for r in both_rows if len(r["core_cols"]) == 2)
        out[fam] = entry
    return out


def run(args: argparse.Namespace) -> None:
    t0 = time.monotonic()
    summary = json.loads(args.summary.read_text())
    ledger_sha = file_sha256(args.ledger)
    if summary.get("ledger", {}).get("sha256_gz") != ledger_sha:
        raise ValueError(f"Ledger SHA-256 mismatch: {ledger_sha} vs {summary.get('ledger', {}).get('sha256_gz')}")

    with gzip.open(args.ledger, "rt") as fh:
        admitted = json.load(fh)

    # Verify zero shuffled admissions across all 12 families
    for key in ("AB|shuffle", "BA|shuffle"):
        for fam in FAMILIES:
            if len(admitted[key][fam]) != 0:
                raise ValueError(f"Non-zero shuffled admission in {key}/{fam}")

    # Load marker bp map across all 22 chroms for exact Tier 2A core spans
    col_to_bp: dict[int, int] = {}
    for ch in CHROMS:
        with np.load(args.inputs_dir / f"{ch}.npz") as zin:
            for c, bp_val in zip(zin["cols"].tolist(), zin["bp"].tolist()):
                col_to_bp[int(c)] = int(bp_val)

    interval_rep = compute_interval_replication(admitted, col_to_bp)
    benchmarks = benchmark_recovery(admitted, args.prior_survey_dir, args.prior_branches_tsv, args.archaic_json, col_to_bp)

    # Load diploid people metadata
    dp_manifest = json.loads(args.diploid_manifest.read_text())
    people = dp_manifest["people"]
    if len(people) != 101:
        raise ValueError(f"Expected 101 diploid/read people, got {len(people)}")
    rep_mask = np.array([bool(p["representative"]) for p in people], dtype=bool)
    ext_mask = rep_mask & np.array([not bool(p["connected"]) for p in people], dtype=bool)
    dg_rep_mask = rep_mask & np.array([p["source"] == "DG" for p in people], dtype=bool)
    people_groups = np.array([f"{p['source']}|{p['period']}" for p in people])
    people_dates = np.array([float(p["date"]) if p.get("date") is not None else np.nan for p in people])

    # Prepare per-chrom worklists:
    # - Tier 1 two-way (`AB ∩ BA`) for `tier1_clear` and `coldspot_t1`
    # - Tier 2A two-way (`AB ∩ BA`) for `tier2a_clear` and `coldspot_t2a`
    # - Tier 2B union (`AB ∪ BA`, tagged with directions & interval two-way status) for `tier2b_clear` and `coldspot_t2b`
    t1_twoway_by_chr: dict[str, dict[int, list[dict[str, Any]]]] = {
        "tier1_clear": defaultdict(list), "coldspot_t1": defaultdict(list),
    }
    for fam in ("tier1_clear", "coldspot_t1"):
        ba_ids = {r["id"] for r in admitted["BA|real"][fam]}
        for r in admitted["AB|real"][fam]:
            if r["id"] in ba_ids:
                t1_twoway_by_chr[fam][int(r["chrom"])].append(r)

    t2a_twoway_by_chr: dict[str, dict[int, list[dict[str, Any]]]] = {
        "tier2a_clear": defaultdict(list), "coldspot_t2a": defaultdict(list),
    }
    for fam in ("tier2a_clear", "coldspot_t2a"):
        ba_ids = {r["id"] for r in admitted["BA|real"][fam]}
        for r in admitted["AB|real"][fam]:
            if r["id"] in ba_ids:
                t2a_twoway_by_chr[fam][int(r["chrom"])].append(r)

    t2b_union_by_chr: dict[str, dict[int, list[dict[str, Any]]]] = {
        "tier2b_clear": defaultdict(list), "coldspot_t2b": defaultdict(list),
    }
    for fam in ("tier2b_clear", "coldspot_t2b"):
        ab_list = admitted["AB|real"][fam]
        ba_list = admitted["BA|real"][fam]
        ab_ivs = index_intervals(ab_list, fam)
        ba_ivs = index_intervals(ba_list, fam)
        by_id: dict[str, dict[str, Any]] = {}
        for dlabel, lst in (("AB", ab_list), ("BA", ba_list)):
            for r in lst:
                rid = r["id"]
                if rid not in by_id:
                    rec = dict(r)
                    rec["_directions"] = [dlabel]
                    lo, hi = span_bp_of(r, fam)
                    rec["_interval_two_way"] = (
                        overlaps_indexed(ab_ivs, int(r["chrom"]), lo, hi)
                        and overlaps_indexed(ba_ivs, int(r["chrom"]), lo, hi)
                    )
                    by_id[rid] = rec
                else:
                    if dlabel not in by_id[rid]["_directions"]:
                        by_id[rid]["_directions"].append(dlabel)
        for rec in by_id.values():
            t2b_union_by_chr[fam][int(rec["chrom"])].append(rec)

    STATE.clear()
    STATE.update(
        inputs_dir=args.inputs_dir,
        phase_dir=args.phase_dir,
        diploid_dir=args.diploid_dir,
        rep_mask=rep_mask,
        ext_mask=ext_mask,
        dg_rep_mask=dg_rep_mask,
        people_groups=people_groups,
        people_dates=people_dates,
        t1_twoway_by_chr=t1_twoway_by_chr,
        t2a_twoway_by_chr=t2a_twoway_by_chr,
        t2b_union_by_chr=t2b_union_by_chr,
    )

    if args.workers > 1:
        with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            chr_out = list(pool.map(annotate_chrom, CHROMS))
    else:
        chr_out = [annotate_chrom(c) for c in CHROMS]

    polarity_checks = [chk for d in chr_out for chk in d["polarity_checks"]]
    if len(polarity_checks) != 2 or not all(c["ok"] for c in polarity_checks):
        raise ValueError("Missing or failed polarity self-checks")

    t1_all = {fam: [r for d in chr_out for r in d["tier1"][fam]] for fam in ("tier1_clear", "coldspot_t1")}
    t2a_all = {fam: [r for d in chr_out for r in d["tier2a"][fam]] for fam in ("tier2a_clear", "coldspot_t2a")}
    t2b_all = {fam: [r for d in chr_out for r in d["tier2b"][fam]] for fam in ("tier2b_clear", "coldspot_t2b")}

    # Sort Tier 2B catalog cleanly: exact two-way first, then interval two-way, then weaker_gain_m1 desc
    def t2b_sort_key(r: dict[str, Any]) -> tuple[int, int, float, str]:
        return (-len(r["directions"]), -int(r["interval_two_way"]), -r["weaker_gain_m1"], r["id"])

    t2b_clear_sorted = sorted(t2b_all["tier2b_clear"], key=t2b_sort_key)
    cold_t2b_sorted = sorted(t2b_all["coldspot_t2b"], key=t2b_sort_key)

    annotations = {
        "schema": "mini_y_families_annotations",
        "ledger_sha256_gz": ledger_sha,
        "runtime_s": round(time.monotonic() - t0, 3),
        "polarity_checks": polarity_checks,
        "diploid_roster": {
            "total": len(people),
            "dg_direct": int((np.array([p["source"] == "DG" for p in people])).sum()),
            "read_archive": int((np.array([p["source"] != "DG" for p in people])).sum()),
            "representative": int(rep_mask.sum()),
            "external_outside_atlas": int(ext_mask.sum()),
        },
        "interval_replication": interval_rep,
        "benchmarks_and_archaic": benchmarks,
        "tier1_two_way_annotations": {
            "tier1_clear": summarize_tier1(t1_all["tier1_clear"]),
            "coldspot_t1": summarize_tier1(t1_all["coldspot_t1"]),
        },
        "tier2a_two_way_annotations": {
            "tier2a_clear": summarize_tier2a(t2a_all["tier2a_clear"]),
            "coldspot_t2a": summarize_tier2a(t2a_all["coldspot_t2a"]),
        },
        "tier2b_union_annotations": {
            "tier2b_clear": summarize_tier2b(t2b_clear_sorted),
            "coldspot_t2b": summarize_tier2b(cold_t2b_sorted),
        },
        "tier2b_catalog": {
            "tier2b_clear": t2b_clear_sorted,
            "coldspot_t2b": cold_t2b_sorted,
        },
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(annotations, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(f"Annotation complete in {annotations['runtime_s']:.2f}s -> {args.out}", flush=True)

    if args.merged_out is not None:
        merged = {
            "design_sha256": summary["design_sha256"],
            "inputs": summary["inputs"],
            "chroms": summary["chroms"],
            "directions": summary["directions"],
            "max_maf": summary["max_maf"],
            "n_boot": summary["n_boot"],
            "split": summary["split"],
            "runtime": {k: v for k, v in summary["runtime"].items() if k != "per_chrom"},
            "serial_determinism": summary["serial_determinism"],
            "ledger": summary["ledger"],
            "decisions": summary["decisions"],
            "two_way": summary["two_way"],
            "interval_replication": interval_rep,
            "benchmarks_and_archaic": benchmarks,
            "polarity_checks": polarity_checks,
            "diploid_roster": annotations["diploid_roster"],
            "tier1_two_way_annotations": annotations["tier1_two_way_annotations"],
            "tier2a_two_way_annotations": annotations["tier2a_two_way_annotations"],
            "tier2b_union_annotations": annotations["tier2b_union_annotations"],
            "tier2b_top_clear": t2b_clear_sorted[:40],
            "tier2b_top_coldspot": cold_t2b_sorted[:15],
            "highlights": {
                "AB_top_tier1_mixed": summary["highlights"]["AB|real"]["top_tier1_mixed"][:10],
                "AB_top_tier1_all_lt03": summary["highlights"]["AB|real"]["top_tier1_all_lt03"][:10],
                "AB_top_tier2a_clear": summary["highlights"]["AB|real"]["top_tier2a_clear"][:10],
            },
        }
        args.merged_out.parent.mkdir(parents=True, exist_ok=True)
        args.merged_out.write_text(json.dumps(merged, indent=2, sort_keys=True, allow_nan=False) + "\n")
        print(f"Merged summary written -> {args.merged_out}", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--summary", type=Path, required=True)
    p.add_argument("--ledger", type=Path, required=True)
    p.add_argument("--inputs-dir", type=Path, required=True)
    p.add_argument("--phase-dir", type=Path, required=True)
    p.add_argument("--diploid-dir", type=Path, required=True)
    p.add_argument("--diploid-manifest", type=Path, required=True)
    p.add_argument("--prior-survey-dir", type=Path, required=True)
    p.add_argument("--prior-branches-tsv", type=Path, required=True)
    p.add_argument("--archaic-json", type=Path, required=True)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--merged-out", type=Path, default=None)
    run(p.parse_args())
