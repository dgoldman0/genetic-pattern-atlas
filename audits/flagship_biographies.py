"""Step 4: Deep Pattern-Biography Pilot on Four Flagship Resolved Autosomal Targets.

See FLAGSHIP_BIOGRAPHIES_DESIGN.md. Combines:
- Reconciled branch-marker-required ancient chronology (Step 1),
- Exact catalog unification and transition-aware 1000G Phase 3 haplotype anatomy (Step 2),
- Calibrated three-layer sparse recognition (Step 3), and
- High-coverage ancient diploid single-copy placements (`diploid-6116618`, 101 diploids)

for four standout targets:
1. `1-ba496115` (`br_ba496115aed33b617053`, chr1:101.44-101.65 Mb)
2. `20-61833610` / `20-3f91f318` (chr20:9.07-9.58 Mb, Stage E unified family)
3. `1-f7a37959` (`br_f7a379599765996e8024`, chr1:31.06-31.20 Mb, Denisovan-companion locus)
4. `core_d2aa7ce1340d6ebdfc98` (chr1:238.29-238.36 Mb, sole forced-diploid modern-absent core)

Zero Akbari reserve groups are accessed (`reserve_spent = 0`).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
import time
from typing import Any

import h5py
import numpy as np
import scipy

from pattern_atlas.adapters import phase3
from pattern_atlas.adapters.discovery import file_sha256, read_tsv, toolkit_versions, unpack_dosage
from pattern_atlas.builders.inputs import VERSIONS
from pattern_atlas.models import diploid_patterns as dp
from pattern_atlas.models.integrated_recognition import (
    branch_posterior_from_ll,
    calibrate_ld_temperature,
    fit_branch_marker_probs,
    kin_assisted_branch_posterior,
    raw_branch_logliks,
)
from pattern_atlas.models.kin_repair import flank_opposite_copy_check
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research import akbari as ak_lib
from pattern_atlas.research.akbari import canonical, check, verify
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "20dc73edb2a1722f099bf0f815261f28f94c81af7598238d552d59e49869fe93"
MYF_LEDGER_PIN = "a7e31e7707f12b4b11b9153b8db02acb01e3d314cf613bbb4039148d9b2fba7e"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
STAGE_C_PAIRS_PIN = "c95208f06dd813dd31375d23dc4e5c574fadb54f2ec41a985eee526fb5e2b300"

NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
EPOCH_LABELS = ("<-4000", "-4000..-2000", "-2000..-500", "-500..500", "500..1500", ">1500")
SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")


def _epoch(ce: float) -> str:
    if ce < -4000:
        return "<-4000"
    if ce < -2000:
        return "-4000..-2000"
    if ce < -500:
        return "-2000..-500"
    if ce < 500:
        return "-500..500"
    if ce < 1500:
        return "500..1500"
    return ">1500"


def _native_rows(path: Path, rows: list[int], cols: list[int], total_ind: int) -> np.ndarray:
    width = 308254
    check(path.stat().st_size == 48 + total_ind * width, "Unexpected TGENO.geno dimensions")
    mat = np.memmap(path, mode="r", dtype=np.uint8, offset=48, shape=(total_ind, width))
    ix = np.asarray(cols, dtype=np.int64)
    y = (mat[np.ix_(rows, ix >> 2)] >> (6 - 2 * (ix & 3)).astype(np.uint8)) & 3
    check(not (y == 1).any(), "Heterozygous call in capture TGENO")
    return single_draws(y).T


def _load_phase3_chrom(
    h5_path: Path,
    clean_donors: list[str],
    superpop_by_sample: dict[str, str],
    query_markers: dict[int, tuple[str, str]],
) -> tuple[dict[int, np.ndarray], list[str]]:
    """Return `({bp: hap_first_allele (2798,) int8}, hap_superpops)` for requested markers."""
    donor_keep = set(clean_donors)
    with h5py.File(h5_path, "r") as hf:
        raw_samples = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        s_to_i = {sm: i for i, sm in enumerate(raw_samples) if sm in donor_keep}
        ordered = [sm for sm in clean_donors if sm in s_to_i]
        check(len(ordered) == 1399, f"Expected 1,399 donors, got {len(ordered)}")
        col_ix = np.array([s_to_i[sm] for sm in ordered], dtype=np.int64)
        hap_sps = [sp for sm in ordered for sp in (superpop_by_sample[sm], superpop_by_sample[sm])]

        pos_h5 = hf["variants/POS"][:]
        ref_h5 = hf["variants/REF"][:]
        alt_h5 = hf["variants/ALT"][:]
        unique = np.r_[True, np.diff(pos_h5) > 0] & np.r_[np.diff(pos_h5) > 0, True]
        want = set(query_markers)
        pos_to_j = {int(pos_h5[j]): int(j) for j in np.flatnonzero(unique) if int(pos_h5[j]) in want}

        aligned: dict[int, tuple[int, int]] = {}
        for bp, (a1, a2) in sorted(query_markers.items()):
            if (a1, a2) not in NON_PAL or bp not in pos_to_j:
                continue
            j = pos_to_j[bp]
            if alt_h5[j, 1] != b"" or alt_h5[j, 2] != b"":
                continue
            rf = ref_h5[j].decode("ascii") if isinstance(ref_h5[j], bytes) else str(ref_h5[j])
            al = alt_h5[j, 0].decode("ascii") if isinstance(alt_h5[j, 0], bytes) else str(alt_h5[j, 0])
            if a1 == rf and a2 == al:
                aligned[bp] = (j, 0)
            elif a1 == al and a2 == rf:
                aligned[bp] = (j, 1)

        needed_j = sorted({j for j, _ in aligned.values()})
        j_to_r = {j: r for r, j in enumerate(needed_j)}
        gt_sub = hf["calldata/GT"][needed_j, :, :] if needed_j else np.zeros((0, len(raw_samples), 2), dtype=np.int8)
        gt_clean = gt_sub[:, col_ix, :].reshape(len(needed_j), -1).astype(np.int8)

    out: dict[int, np.ndarray] = {}
    for bp, (j, a1_is_alt) in aligned.items():
        out[bp] = (gt_clean[j_to_r[j]] == a1_is_alt).astype(np.int8)
    return out, hap_sps


def _sp_counts(mask: np.ndarray, hap_sps: list[str]) -> dict[str, int]:
    c = Counter(hap_sps[i] for i in np.flatnonzero(mask))
    return {sp: int(c.get(sp, 0)) for sp in SUPERPOPS}


def _atlas_branch_chronology(
    draws_at: np.ndarray,
    c_ix: list[int],
    a_ix: list[int],
    b_ix: list[int],
    c_fs: list[int],
    a_fs: list[int],
    b_fs: list[int],
    at_meta: list[dict[str, Any]],
) -> dict[str, Any]:
    """Compute branch-marker-required, complete-branch, and strict core-only Atlas chronologies."""
    def _ori(ixs, fss):
        sub = draws_at[ixs]
        fs = np.asarray(fss, dtype=np.int8)[:, None]
        obs = sub >= 0
        mat = sub == fs
        return obs, mat

    c_obs, c_mat = _ori(c_ix, c_fs)
    a_obs, a_mat = _ori(a_ix, a_fs)
    b_obs, b_mat = _ori(b_ix, b_fs)

    c_any_ok = (c_obs.sum(axis=0) >= 1) & ((c_obs & (~c_mat)).sum(axis=0) == 0)
    a_any_ok = (a_obs.sum(axis=0) >= 1) & ((a_obs & (~a_mat)).sum(axis=0) == 0)
    b_any_ok = (b_obs.sum(axis=0) >= 1) & ((b_obs & (~b_mat)).sum(axis=0) == 0)
    a_zero_match = (a_obs & a_mat).sum(axis=0) == 0
    b_zero_match = (b_obs & b_mat).sum(axis=0) == 0

    c_full = (c_obs & c_mat).all(axis=0)
    a_full = (a_obs & a_mat).all(axis=0)
    b_full = (b_obs & b_mat).all(axis=0)
    a_obs_any = a_obs.sum(axis=0) >= 1
    b_obs_any = b_obs.sum(axis=0) >= 1

    masks = {
        "branch_a_attr": c_any_ok & a_any_ok & b_zero_match,
        "branch_a_complete": c_full & a_full & b_zero_match,
        "branch_b_attr": c_any_ok & b_any_ok & a_zero_match,
        "branch_b_complete": c_full & b_full & a_zero_match,
        "core_only_strict": c_full & a_obs_any & b_obs_any & a_zero_match & b_zero_match,
    }
    out: dict[str, Any] = {}
    for name, m in masks.items():
        idxs = np.flatnonzero(m)
        by_ep = Counter()
        by_reg = Counter()
        sites = set()
        dated_list = []
        for i in idxs:
            rec = at_meta[int(i)]
            sites.add(rec["site_id"])
            by_reg[rec["macro_region"]] += 1
            if math.isfinite(rec["mean_ce"]):
                by_ep[_epoch(rec["mean_ce"])] += 1
                dated_list.append(rec)
        dated_list.sort(key=lambda r: (r["mean_ce"], r["genetic_id"]))
        out[name] = {
            "n_components": int(len(idxs)),
            "n_sites": len(sites),
            "min_ce": round(dated_list[0]["mean_ce"], 1) if dated_list else None,
            "median_ce": round(float(np.median([r["mean_ce"] for r in dated_list])), 1) if dated_list else None,
            "max_ce": round(dated_list[-1]["mean_ce"], 1) if dated_list else None,
            "by_epoch": {ep: int(by_ep.get(ep, 0)) for ep in EPOCH_LABELS},
            "by_macro_region": {rg: int(by_reg.get(rg, 0)) for rg in MACRO_REGIONS},
            "earliest_5": [
                {
                    "genetic_id": r["genetic_id"],
                    "country": r["country"],
                    "panel": r["panel"],
                    "macro_region": r["macro_region"],
                    "mean_ce": round(r["mean_ce"], 1),
                }
                for r in dated_list[:5]
            ],
        }
    return out


def _diploid_check(
    z_dp: dict[str, np.ndarray],
    dp_people: list[dict[str, Any]],
    cols: list[int],
    first_states: list[int],
    anti_cols: list[int] | None = None,
    anti_first_states: list[int] | None = None,
) -> dict[str, Any]:
    """Check 101 high-coverage ancient diploids for forced single-copy (CERTAIN) and POSSIBLE placements."""
    dp_cols = z_dp["cols"].astype(np.int64)
    lu = {int(c): i for i, c in enumerate(dp_cols)}
    if any(c not in lu for c in cols):
        return {"aligned": False}
    mat_101 = np.column_stack((z_dp["direct"], z_dp["read"])).astype(np.int8)
    ix = [lu[c] for c in cols]
    tf = np.array(first_states, dtype=bool)[:, None]
    od = dp.orient(mat_101[ix], tf)
    b = dp.bounds(od)

    # Optionally require rival-branch exclusion (no rival allele in homozygote match, or check anti_cols separately)
    cert_ix = np.flatnonzero(b == dp.CERTAIN)
    poss_ix = np.flatnonzero(b == dp.POSSIBLE)

    def _fmt(idx_arr):
        items = []
        for i in idx_arr:
            p = dp_people[int(i)]
            # Optional anti check: does individual have dosage==0 on every anti_col target allele?
            anti_excl = None
            if anti_cols and anti_first_states and all(c in lu for c in anti_cols):
                aix = [lu[c] for c in anti_cols]
                atf = np.array(anti_first_states, dtype=bool)[:, None]
                aod = dp.orient(mat_101[aix, int(i):int(i) + 1], atf)[:, 0]
                anti_excl = bool((aod >= 0).any() and (aod[aod >= 0] == 0).all())
            items.append({
                "idx": int(i),
                "source": p.get("source"),
                "date": p.get("date"),
                "period": p.get("period"),
                "representative": bool(p.get("representative")),
                "atlas": bool(p.get("atlas")),
                "dosages": [int(v) for v in od[:, int(i)].tolist()],
                "rival_excluded": anti_excl,
            })
        items.sort(key=lambda x: (x["date"] if x["date"] is not None else 99999, x["idx"]))
        return items

    cert_list = _fmt(cert_ix)
    poss_list = _fmt(poss_ix)
    return {
        "aligned": True,
        "certain_all": len(cert_list),
        "certain_rep97": sum(1 for x in cert_list if x["representative"]),
        "certain_rival_excluded": sum(1 for x in cert_list if x["rival_excluded"]),
        "possible_only": len(poss_list),
        "certain_carriers": cert_list[:10],
        "earliest_certain_ce": cert_list[0]["date"] if cert_list else None,
    }


def _major_templates(hap_mat: np.ndarray, mask: np.ndarray, *, min_frac: float = 0.05, max_k: int = 5) -> list[dict[str, Any]]:
    """Return all distinct living haplotype clusters >= `min_frac` of `mask` (at least top 1 if non-empty)."""
    idxs = np.flatnonzero(mask)
    if len(idxs) == 0:
        return []
    cnt = Counter(hap_mat[:, int(i)].tobytes() for i in idxs)
    out = []
    for rank, (key, c) in enumerate(cnt.most_common(max_k), start=1):
        if rank > 1 and (c / float(len(idxs))) < min_frac:
            break
        arr = np.frombuffer(key, dtype=np.int8).copy()
        out.append({"rank": rank, "copies": int(c), "frac": round(c / float(len(idxs)), 4), "vec": arr, "pattern": "".join("1" if v == 1 else "0" for v in arr)})
    return out


def _classify_multi_template(
    vec: np.ndarray,
    obs: np.ndarray,
    templates_by_class: dict[str, list[dict[str, Any]]],
) -> tuple[str, str, dict[str, float]]:
    """Nearest-template class assignment across multi-cluster templates with explicit tie reporting."""
    v = vec[obs]
    class_best: dict[str, tuple[float, str]] = {}
    for cls, tpls in templates_by_class.items():
        if not tpls:
            continue
        best_s = -1.0
        best_lbl = ""
        for t in tpls:
            s = float((v == t["vec"][obs]).mean())
            if s > best_s + 1e-12:
                best_s = s
                best_lbl = f"{cls}_rank{t['rank']}"
        class_best[cls] = (best_s, best_lbl)
    max_s = max(v[0] for v in class_best.values())
    winners = sorted(cls for cls, (sc, _) in class_best.items() if abs(sc - max_s) <= 1e-9)
    sims = {cls: round(sc, 4) for cls, (sc, _) in class_best.items()}
    if len(winners) == 1:
        w = winners[0]
        return w, class_best[w][1], sims
    return "tied_" + "_".join(winners), "tied_" + "_".join(winners), sims


def _akbari_densified_deep_dive(
    lid: str,
    chrom: int,
    lo: int,
    hi: int,
    def_native_cols: list[int],
    def_first_states: list[int],
    def_counts: tuple[int, int, int],
    dens_markers: list[dict[str, Any]],
    templates_by_class: dict[str, list[dict[str, Any]]],
    flank_tv_c: list[tuple[int, int, float, float]],
    native_geno: Path,
    native_total_ind: int,
    ak_state: dict[str, Any],
) -> dict[str, Any]:
    """Deep Akbari biography: resolve C+~A+~B core-only carriers + calibrated 3-layer sparse rescue (0 reserve)."""
    all_rows = ak_state["nonres_src_rows"]
    all_ids = ak_state["nonres_ids"]
    id_to_i = ak_state["nonres_id_to_i"]
    part_map = ak_state["part_map"]
    ak_people = ak_state["ak_people"]
    rel_adj = ak_state["rel_adj"]

    # Collect flanking TVs ±1.5 cM outside [lo, hi]
    fbps = np.array([x[1] for x in flank_tv_c], dtype=np.int64)
    fcms = np.array([x[2] for x in flank_tv_c], dtype=np.float64)
    fnats = [x[0] for x in flank_tv_c]
    fp1 = np.array([x[3] for x in flank_tv_c], dtype=np.float64)
    in_span = (fbps >= lo) & (fbps <= hi)
    cm_lo = float(fcms[in_span].min()) if in_span.any() else float(fcms[min(int(np.searchsorted(fbps, lo)), len(fcms) - 1)])
    cm_hi = float(fcms[in_span].max()) if in_span.any() else float(fcms[min(int(np.searchsorted(fbps, hi)), len(fcms) - 1)])
    f_ix = np.flatnonzero((~in_span) & (fcms >= cm_lo - 1.5) & (fcms <= cm_hi + 1.5))

    need_cols = sorted(set(def_native_cols) | {m["native_col"] for m in dens_markers} | {fnats[int(i)] for i in f_ix})
    c2r = {c: i for i, c in enumerate(need_cols)}
    mat = _native_rows(native_geno, all_rows, need_cols, native_total_ind)

    # Defining markers oriented (1 = target allele)
    d_def_raw = mat[[c2r[c] for c in def_native_cols]]
    d_def_ori = np.where(d_def_raw < 0, -1, (d_def_raw == np.asarray(def_first_states, dtype=np.int8)[:, None]).astype(np.int8))
    mc, ma, mb = def_counts
    b_start = mc + ma

    def_comp = (d_def_ori >= 0).all(axis=0)
    core_all = (d_def_ori[:mc] == 1).all(axis=0)
    a_all = (d_def_ori[mc:b_start] == 1).all(axis=0)
    a_zero = (d_def_ori[mc:b_start] == 0).all(axis=0)
    b_all = (d_def_ori[b_start:] == 1).all(axis=0)
    b_zero = (d_def_ori[b_start:] == 0).all(axis=0)

    m_a = def_comp & core_all & a_all & b_zero
    m_b = def_comp & core_all & b_all & a_zero
    m_c_only = def_comp & core_all & a_zero & b_zero
    m_ab = def_comp & core_all & a_all & b_all
    m_incomp = ~def_comp

    # Densified markers oriented (1 = Stage D Branch A-favored allele)
    dens_rows = [c2r[m["native_col"]] for m in dens_markers]
    dens_sign = np.array([m["eff_sign"] for m in dens_markers], dtype=np.int8)
    d_dens_raw = mat[dens_rows]
    d_dens_ori = np.where(d_dens_raw < 0, -1, np.where(dens_sign[:, None] > 0, d_dens_raw, 1 - d_dens_raw)).astype(np.int8)

    # Subset to aligned markers (those matching living_a_cons indices)
    al_sub = [i for i, m in enumerate(dens_markers) if m["p3_aligned"]]
    d_al = d_dens_ori[al_sub]

    # 1. Test-rep regional & era breakdown of A, B, C_only (0 reserve!)
    test_mask = np.array([part_map[g][1] == "test" for g in all_ids], dtype=bool)
    partial_mask = np.array([ak_people[g]["udg"] == "partial" and ak_people[g]["tv_only_guard"] == "0" for g in all_ids], dtype=bool)

    def _ak_strat(mask: np.ndarray) -> dict[str, Any]:
        idxs = np.flatnonzero(mask)
        by_reg = Counter(ak_people[all_ids[int(i)]]["region"] for i in idxs)
        by_ep = Counter(_epoch(float(ak_people[all_ids[int(i)]]["mean_ce"])) for i in idxs)
        return {"n": int(len(idxs)), "by_region": dict(sorted(by_reg.items())), "by_epoch": {ep: int(by_ep.get(ep, 0)) for ep in EPOCH_LABELS}}

    # 2. Direct densified resolution of the C+~A+~B (core-only) carriers on partial-UDG test reps!
    c_only_test_p = np.flatnonzero(m_c_only & test_mask & partial_mask)
    c_only_anatomy: dict[str, Any] = {"n_c_only_test_all": int((m_c_only & test_mask).sum()), "n_c_only_test_partial": int(len(c_only_test_p))}
    if len(c_only_test_p) > 0 and len(al_sub) >= 5:
        fa_vals = []
        a_like = b_like = inter_cnt = 0
        closest_cls = Counter()
        closest_sub = Counter()
        sim_lists: dict[str, list[float]] = defaultdict(list)
        al_bps = [dens_markers[i]["bp"] for i in al_sub]
        for idx_i in c_only_test_p:
            vec = d_al[:, int(idx_i)]
            obs = vec >= 0
            if int(obs.sum()) < 5:
                continue
            v = vec[obs]
            fa = float(v.mean())
            fa_vals.append(fa)
            if fa >= 0.85:
                a_like += 1
            elif fa <= 0.15:
                b_like += 1
            else:
                inter_cnt += 1
            w_cls, w_sub, sims = _classify_multi_template(vec, obs, templates_by_class)
            closest_cls[w_cls] += 1
            closest_sub[w_sub] += 1
            for ck, sv in sims.items():
                sim_lists[ck].append(sv)

        c_only_anatomy.update({
            "n_scored_ge5_aligned": len(fa_vals),
            "median_fa": round(float(np.median(fa_vals)), 4) if fa_vals else None,
            "q25_fa": round(float(np.quantile(fa_vals, 0.25)), 4) if fa_vals else None,
            "q75_fa": round(float(np.quantile(fa_vals, 0.75)), 4) if fa_vals else None,
            "a_like_ge85": a_like,
            "b_like_le15": b_like,
            "intermediate_15_85": inter_cnt,
            "median_max_sim_by_class": {ck: round(float(np.median(vs)), 4) for ck, vs in sorted(sim_lists.items()) if vs},
            "closest_living_class_multi_template": dict(sorted(closest_cls.items())),
            "closest_living_subtemplate": dict(sorted(closest_sub.items())),
        })
        # Check for 1-ba496115 specifically: split left (< 101655220) vs right (> 101664777)
        if lid == "loc_08_c01_101442367":
            left_m = np.array([p < 101655220 for p in al_bps], dtype=bool)
            right_m = np.array([p > 101664777 for p in al_bps], dtype=bool)
            rec_ab = 0
            for idx_i in c_only_test_p:
                vec = d_al[:, int(idx_i)]
                lo_obs = (vec >= 0) & left_m
                hi_obs = (vec >= 0) & right_m
                if int(lo_obs.sum()) >= 3 and int(hi_obs.sum()) >= 3:
                    fl = float(vec[lo_obs].mean())
                    fr = float(vec[hi_obs].mean())
                    if (fl >= 0.85 and fr <= 0.15) or (fl <= 0.15 and fr >= 0.85):
                        rec_ab += 1
            c_only_anatomy["ancient_recomb_at_101_66mb"] = rec_ab

    # 3. Three-layer calibrated sparse recognition audit on defining-incomplete partial-UDG non-reserve individuals!
    gt_y = np.full(len(all_ids), -1, dtype=np.int8)
    gt_y[def_comp] = 2
    gt_y[m_a] = 0
    gt_y[m_b] = 1

    # Fit strictly on disjoint Role 0 test reps, calibrate tau + <=5% FPR threshold strictly on Role 1 test reps
    eval_kin_comps = ak_state["eval_kin_comps"]
    tr_ix = np.array([
        i for i, g in enumerate(all_ids)
        if partial_mask[i] and part_map[g][1] == "test" and part_map[g][0] not in eval_kin_comps
        and ak_lib.role("akbari", part_map[g][0]) == 0 and gt_y[i] >= 0
    ], dtype=np.int64)
    ca_ix = np.array([
        i for i, g in enumerate(all_ids)
        if partial_mask[i] and part_map[g][1] == "test" and part_map[g][0] not in eval_kin_comps
        and ak_lib.role("akbari", part_map[g][0]) == 1 and gt_y[i] >= 0
    ], dtype=np.int64)

    three_layer: dict[str, Any] = {}
    if len(tr_ix) >= 20 and int((gt_y[tr_ix] == 0).sum()) >= 5 and int((gt_y[tr_ix] == 1).sum()) >= 5 and len(ca_ix) >= 20:
        fit = fit_branch_marker_probs(
            d_dens_ori[:, tr_ix[gt_y[tr_ix] == 0]],
            d_dens_ori[:, tr_ix[gt_y[tr_ix] == 1]],
            d_dens_ori[:, tr_ix[gt_y[tr_ix] == 2]],
        )
        ll_ca = raw_branch_logliks(d_dens_ori[:, ca_ix], fit["p_a"], fit["p_b"], fit["p_n"])
        tau = calibrate_ld_temperature(ll_ca, gt_y[ca_ix], fit["priors"])
        p_ca = branch_posterior_from_ll(ll_ca, fit["priors"], tau)

        def _fpr5_thr(scores_s, neg_m):
            neg = np.sort(scores_s[neg_m])
            return float(neg[min(int(math.ceil(0.95 * len(neg))), len(neg) - 1)]) + 1e-6

        thr_a = _fpr5_thr(p_ca[0], gt_y[ca_ix] != 0)
        thr_b = _fpr5_thr(p_ca[1], gt_y[ca_ix] != 1)

        ll_all = raw_branch_logliks(d_dens_ori, fit["p_a"], fit["p_b"], fit["p_n"])
        p_meas_all = branch_posterior_from_ll(ll_all, fit["priors"], tau)

        # Flanking matrix for copy-gated kin assistance (only on sparse individuals <= 10 densified markers!)
        f_mat = mat[[c2r[fnats[int(i)]] for i in f_ix]] if len(f_ix) else np.zeros((0, len(all_ids)), dtype=np.int8)
        f_pf = fp1[f_ix] if len(f_ix) else np.zeros(0, dtype=np.float64)

        inc_partial = np.flatnonzero(m_incomp & partial_mask)
        l1_a_ids, l1_b_ids = [], []
        l2_extra_a, l2_extra_b = [], []
        l1_a_comps, l1_b_comps = set(), set()
        l2_a_comps, l2_b_comps = set(), set()

        for i in inc_partial:
            g = all_ids[int(i)]
            comp = part_map[g][0]
            pa_i, pb_i = float(p_meas_all[0, i]), float(p_meas_all[1, i])
            called_a = pa_i >= thr_a
            called_b = pb_i >= thr_b
            if called_a and not called_b:
                l1_a_ids.append(g)
                l1_a_comps.add(comp)
            elif called_b and not called_a:
                l1_b_ids.append(g)
                l1_b_comps.add(comp)

            # Layer 2: selectively apply copy-gated kin ONLY when focal has <= 10 densified markers observed!
            n_dens_obs = int((d_dens_ori[:, i] >= 0).sum())
            if (not called_a) and (not called_b) and n_dens_obs <= 10 and g in rel_adj:
                rel_lls, rel_rhos = [], []
                for rg, rtype in rel_adj[g]:
                    if rg not in id_to_i:
                        continue
                    ri = id_to_i[rg]
                    if not partial_mask[ri]:
                        continue
                    if len(f_pf) >= 10:
                        chk = flank_opposite_copy_check(f_mat[:, i], f_mat[:, ri], f_pf, min_shared=10, max_mismatch_ratio=0.75)
                        if rtype == "PO":
                            ok = (not chk["tested"]) or (chk["obs_mismatch"] / max(chk["exp_unrel_mismatch"], 0.05) <= 0.85)
                        else:
                            ok = chk["tested"] and chk["compatible"]
                    else:
                        ok = rtype == "PO"
                    if ok:
                        rel_lls.append(ll_all[:, ri])
                        rel_rhos.append(0.5)
                if rel_lls:
                    pk = kin_assisted_branch_posterior(ll_all[:, i], rel_lls, rel_rhos, fit["priors"], tau)
                    if float(pk[0]) >= thr_a and float(pk[1]) < thr_b:
                        l2_extra_a.append(g)
                        l2_a_comps.add(comp)
                    elif float(pk[1]) >= thr_b and float(pk[0]) < thr_a:
                        l2_extra_b.append(g)
                        l2_b_comps.add(comp)

        # Layer 3: Component-deduplicated family totals across ALL non-reserve partial-UDG (defining + L1 + L2)
        def_a_comps = {part_map[all_ids[int(i)]][0] for i in np.flatnonzero(m_a & partial_mask)}
        def_b_comps = {part_map[all_ids[int(i)]][0] for i in np.flatnonzero(m_b & partial_mask)}

        def _partial_def_qc(rescued_ids: list[str], target_branch: str) -> dict[str, int]:
            # Check concordance on whichever defining markers were observed in these defining-incomplete individuals,
            # separating strict rival-branch hits (opposite branch) from non-target/het draws on core or target markers.
            n_tot = len(rescued_ids)
            n_obs_branch = 0
            n_concordant = 0
            n_rival_hit = 0
            n_nontarget_only = 0
            for g in rescued_ids:
                ii = id_to_i[g]
                c_vec = d_def_ori[:mc, ii]
                a_vec = d_def_ori[mc:b_start, ii]
                b_vec = d_def_ori[b_start:, ii]
                t_vec = a_vec if target_branch == "A" else b_vec
                o_vec = b_vec if target_branch == "A" else a_vec
                if (t_vec >= 0).any() or (o_vec >= 0).any():
                    n_obs_branch += 1
                    c_ok = (c_vec == 0).sum() == 0
                    t_bad = (t_vec == 0).sum() > 0
                    o_hit = (o_vec == 1).sum() > 0
                    if o_hit:
                        n_rival_hit += 1
                    elif t_bad or (not c_ok):
                        n_nontarget_only += 1
                    else:
                        n_concordant += 1
            return {
                "n_rescued": n_tot,
                "n_with_obs_branch_def": n_obs_branch,
                "n_concordant_def": n_concordant,
                "n_nontarget_het_or_noncarrier": n_nontarget_only,
                "n_rival_branch_hit": n_rival_hit,
            }

        # Also evaluate high-confidence Layer 1 thresholds (P >= 0.50 and P >= 0.80) and Layer 2 eligibility census
        l1_p50_a = [all_ids[int(i)] for i in inc_partial if float(p_meas_all[0, i]) >= 0.50 and float(p_meas_all[1, i]) < 0.50]
        l1_p50_b = [all_ids[int(i)] for i in inc_partial if float(p_meas_all[1, i]) >= 0.50 and float(p_meas_all[0, i]) < 0.50]
        l1_p80_a = [all_ids[int(i)] for i in inc_partial if float(p_meas_all[0, i]) >= 0.80 and float(p_meas_all[1, i]) < 0.80]
        l1_p80_b = [all_ids[int(i)] for i in inc_partial if float(p_meas_all[1, i]) >= 0.80 and float(p_meas_all[0, i]) < 0.80]
        l1_p50_a_comps = {part_map[g][0] for g in l1_p50_a}
        l1_p50_b_comps = {part_map[g][0] for g in l1_p50_b}
        l1_p80_a_comps = {part_map[g][0] for g in l1_p80_a}
        l1_p80_b_comps = {part_map[g][0] for g in l1_p80_b}
        n_inc_sparse_le10 = sum(1 for i in inc_partial if int((d_dens_ori[:, i] >= 0).sum()) <= 10)
        n_inc_sparse_le10_with_rel = sum(
            1 for i in inc_partial
            if int((d_dens_ori[:, i] >= 0).sum()) <= 10
            and any(rg in id_to_i and partial_mask[id_to_i[rg]] for rg, _ in rel_adj.get(all_ids[int(i)], ()))
        )

        three_layer = {
            "tau": tau,
            "fpr5_thr_a": round(thr_a, 4),
            "fpr5_thr_b": round(thr_b, 4),
            "defining_complete_partial_nonres_a": int((m_a & partial_mask).sum()),
            "defining_complete_partial_nonres_b": int((m_b & partial_mask).sum()),
            "defining_complete_comps_a": len(def_a_comps),
            "defining_complete_comps_b": len(def_b_comps),
            "defining_incomplete_partial_nonres_total": int(len(inc_partial)),
            "defining_incomplete_sparse_le10": int(n_inc_sparse_le10),
            "defining_incomplete_sparse_le10_with_partial_rel": int(n_inc_sparse_le10_with_rel),
            "layer1_fpr5_rescued_a": len(l1_a_ids),
            "layer1_fpr5_rescued_b": len(l1_b_ids),
            "layer1_fpr5_qc_a": _partial_def_qc(l1_a_ids, "A"),
            "layer1_fpr5_qc_b": _partial_def_qc(l1_b_ids, "B"),
            "layer1_fpr5_new_comps_a": len(l1_a_comps - def_a_comps),
            "layer1_fpr5_new_comps_b": len(l1_b_comps - def_b_comps),
            "layer1_p50_rescued_a": len(l1_p50_a),
            "layer1_p50_rescued_b": len(l1_p50_b),
            "layer1_p50_qc_a": _partial_def_qc(l1_p50_a, "A"),
            "layer1_p50_qc_b": _partial_def_qc(l1_p50_b, "B"),
            "layer1_p50_new_comps_a": len(l1_p50_a_comps - def_a_comps),
            "layer1_p50_new_comps_b": len(l1_p50_b_comps - def_b_comps),
            "layer1_p80_rescued_a": len(l1_p80_a),
            "layer1_p80_rescued_b": len(l1_p80_b),
            "layer1_p80_qc_a": _partial_def_qc(l1_p80_a, "A"),
            "layer1_p80_qc_b": _partial_def_qc(l1_p80_b, "B"),
            "layer1_p80_new_comps_a": len(l1_p80_a_comps - def_a_comps),
            "layer1_p80_new_comps_b": len(l1_p80_b_comps - def_b_comps),
            "layer2_sparse_kin_rescued_a": len(l2_extra_a),
            "layer2_sparse_kin_rescued_b": len(l2_extra_b),
            "layer2_qc_a": _partial_def_qc(l2_extra_a, "A"),
            "layer2_qc_b": _partial_def_qc(l2_extra_b, "B"),
            "layer2_new_comps_a": len(l2_a_comps - def_a_comps - l1_a_comps),
            "layer2_new_comps_b": len(l2_b_comps - def_b_comps - l1_b_comps),
            "layer3_total_unique_comps_fpr5_a": len(def_a_comps | l1_a_comps | l2_a_comps),
            "layer3_total_unique_comps_fpr5_b": len(def_b_comps | l1_b_comps | l2_b_comps),
            "layer3_total_unique_comps_p50_a": len(def_a_comps | l1_p50_a_comps),
            "layer3_total_unique_comps_p50_b": len(def_b_comps | l1_p50_b_comps),
        }

    return {
        "test_rep_defining_A": _ak_strat(m_a & test_mask),
        "test_rep_defining_B": _ak_strat(m_b & test_mask),
        "test_rep_defining_C_only": _ak_strat(m_c_only & test_mask),
        "test_rep_defining_AB": int((m_ab & test_mask).sum()),
        "c_only_densified_resolution": c_only_anatomy,
        "three_layer_sparse_rescue": three_layer,
    }


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(toolkit_versions() == VERSIONS, "Toolkit version mismatch")
    verify(HERE / "FLAGSHIP_BIOGRAPHIES_DESIGN.md", DESIGN_PIN)
    verify(args.myf_ledger, MYF_LEDGER_PIN)
    verify(args.partition, PARTITION_PIN)
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    verify(args.akbari_release_dir / "context/akbari/people.tsv", AKBARI_PEOPLE_PIN)
    verify(args.stage_c_pairs, STAGE_C_PAIRS_PIN)

    # 1. Load verified Phase 3 donors (1,399 clean = 2,798 chroms)
    _, clean_donors = phase3.donors(args.phase_root, args.phase_manifest, genomes=True)
    superpop_by_sample: dict[str, str] = {}
    with (args.phase_root / "population.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            superpop_by_sample[row["sample"]] = row["super_pop"]

    # 2. Load 45-panel Atlas (8,586 eval components + 2,069 reference minor_draw) strictly for chr 1 & 20
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    ref_rows = np.array([data.cohort.members[i].panel_row for i in data.cohort.reference], dtype=np.int64)
    minor_by_col: dict[int, int] = {}
    maf_by_col: dict[int, float] = {}
    p_first_by_col: dict[int, float] = {}
    for c in (1, 20):
        for v in reference_markers(data.packed, ref_rows, data.tv[c], data.positions, data.regions):
            minor_by_col[int(v.col)] = int(v.minor_draw)
            maf_by_col[int(v.col)] = float(v.maf)
            p_first_by_col[int(v.col)] = float(v.maf if v.minor_draw == 1 else (1.0 - v.maf))

    cat_idx, fit_idx = representatives(data.cohort, args.release_dir)
    at_members = [data.cohort.members[i] for i in np.r_[cat_idx, fit_idx]]
    at_rows = np.array([m.panel_row for m in at_members], dtype=np.int64)
    def _safe_mean_ce(m) -> float:
        if m.reviewed_burial is not None:
            return 0.5 * (m.reviewed_burial[0] + m.reviewed_burial[1])
        try:
            return float(m.mean_ce)
        except ValueError:
            return float("nan")

    at_meta = [
        {
            "genetic_id": m.genetic_id,
            "site_id": int(m.site_id),
            "country": m.country(prefer_registry=True),
            "panel": m.primary_panel,
            "macro_region": MACRO_REGIONS[m.region(prefer_registry=True)],
            "mean_ce": _safe_mean_ce(m),
        }
        for m in at_members
    ]

    # Map markers.snp & native map on chr 1 and 20
    markers_info: dict[int, tuple[int, int, str, str]] = {}
    hist_by_key: dict[tuple[bytes, bytes, bytes, bytes, bytes], int] = {}
    with args.markers_snp.open("rb") as f:
        for col, line in enumerate(f):
            sid, cs, _, bp, a1, a2 = line.split()
            if cs in (b"1", b"20"):
                ci = int(cs)
                markers_info[col] = (ci, int(bp), a1.decode(), a2.decode())
                hist_by_key[(sid, cs, bp, a1, a2)] = col

    native_by_cbp: dict[tuple[int, int], int] = {}
    flank_tv_by_c: dict[int, list[tuple[int, int, float, float]]] = {1: [], 20: []}
    with args.native_map.open("rb") as f:
        for nat_col, line in enumerate(f):
            sid, cs, cm, bp, a1, a2 = line.split()
            if cs in (b"1", b"20"):
                ci, bpi = int(cs), int(bp)
                native_by_cbp[(ci, bpi)] = nat_col
                hcol = hist_by_key.get((sid, cs, bp, a1, a2))
                if hcol is not None and hcol in p_first_by_col:
                    flank_tv_by_c[ci].append((nat_col, bpi, float(cm) * 100.0, p_first_by_col[hcol]))

    # 3. Load Akbari non-reserve people, partition, TGENO rows, and reconciled Stage C PO/FS pairs (0 reserve!)
    part_map = {r["assay"]: (r["component"], r["role"]) for r in read_tsv(args.partition)}
    ak_people = {r["genetic_id"]: r for r in read_tsv(args.akbari_release_dir / "context/akbari/people.tsv")}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs/capture.tsv")}
    native_ind_ids = [line.split()[0] for line in args.native_map.with_suffix(".ind").read_text(encoding="utf-8").splitlines()]
    native_total_ind = len(native_ind_ids)
    native_ind_row = {k: int(r["source_row"]) - 1 for k, r in capture.items()}
    check(all(native_ind_ids[row] == capture[k]["genetic_id"] for k, row in native_ind_row.items()), "Native order mismatch")

    rel_adj: dict[str, list[tuple[str, str]]] = defaultdict(list)
    with gzip.open(args.stage_c_pairs, "rt", encoding="utf-8") as gz:
        for r in csv.DictReader(gz, delimiter="\t"):
            a, b, cls = r["a"], r["b"], r["class"]
            check(part_map[a][1] != "reserve" and part_map[b][1] != "reserve", "Reserve found in Stage C pairs")
            if cls in ("PO", "FS"):
                rel_adj[a].append((b, cls))
                rel_adj[b].append((a, cls))

    nonres_ids = sorted(g for g, (_, role) in part_map.items() if role != "reserve" and g in native_ind_row and g in ak_people)
    ak_state = {
        "nonres_ids": nonres_ids,
        "nonres_id_to_i": {g: i for i, g in enumerate(nonres_ids)},
        "nonres_src_rows": [native_ind_row[g] for g in nonres_ids],
        "part_map": part_map,
        "ak_people": ak_people,
        "rel_adj": rel_adj,
        "eval_kin_comps": {part_map[g][0] for g in rel_adj if g in part_map},
    }

    # 4. Load ledgers & ancient diploids (chr 1 & 20)
    with gzip.open(args.myf_ledger, "rt", encoding="utf-8") as f:
        myf = json.loads(f.read())
    t1_map = {}
    t2b_map = {}
    for dname in ("AB|real", "BA|real"):
        for tier in ("tier1_clear", "coldspot_t1"):
            for r in myf[dname][tier]:
                t1_map.setdefault(r["id"], r)
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in myf[dname][tier]:
                t2b_map.setdefault(r["id"], r)

    with gzip.open(args.stage_e_ledger, "rt", encoding="utf-8") as f:
        se = json.loads(f.read())
    se_t1 = {r["id"]: r for fam in ("tier1_clear", "tier1_coldspot") for r in se["admitted_real"][fam]}
    se_t2b = {r["id"]: r for fam in ("tier2b_clear", "tier2b_coldspot") for r in se["admitted_real"][fam]}

    dens_by_loc: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with gzip.open(args.dens_markers, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["passed"] == "1" and r["non_palindromic"] == "1" and r["locus_id"] in ("loc_08_c01_101442367", "loc_03_c01_31062584"):
                al = r["alleles"].replace("/", "")
                dens_by_loc[r["locus_id"]].append({
                    "bp": int(r["bp"]),
                    "alleles": (al[0], al[1]),
                    "eff_sign": int(r["sign"]),
                    "arm": r["arm"],
                    "side": r["side"],
                    "native_col": native_by_cbp[(int(r["chrom"]), int(r["bp"]))],
                })

    dp_manifest = json.loads(args.diploid_manifest.read_text(encoding="utf-8"))
    dp_people = dp_manifest["people"]
    z_dp1 = dict(np.load(args.diploid_dir / "1.npz"))
    z_dp20 = dict(np.load(args.diploid_dir / "20.npz"))

    # Helper to convert (cols, states) -> (first_states, bps, query_dict)
    def _def_spec(cols: list[int], states: list[int]) -> tuple[list[int], list[int], dict[int, tuple[str, str]]]:
        fs = [int(int(s) == minor_by_col[int(c)]) for c, s in zip(cols, states, strict=True)]
        bps = [markers_info[int(c)][1] for c in cols]
        q = {markers_info[int(c)][1]: (markers_info[int(c)][2], markers_info[int(c)][3]) for c in cols}
        return fs, bps, q

    def _compute_all() -> tuple[dict[str, Any], list[list[Any]], list[list[Any]]]:
        chron_rows: list[list[Any]] = []
        hap_rows: list[list[Any]] = []
        out_fams: dict[str, Any] = {}

        # Gather Phase 3 query markers on chr1 and chr20
        q1: dict[int, tuple[str, str]] = {}
        q20: dict[int, tuple[str, str]] = {}

        br1 = t2b_map["br_ba496115aed33b617053"]
        br_den = t2b_map["br_f7a379599765996e8024"]
        br20_big = se_t2b["br_618336100e297d6e6a69"]
        br20_uni = se_t2b["br_3f91f3185df9a7d1774c"]
        c20_a = t1_map["core_1990d395d5342ed8445a"]
        c20_b = t1_map["core_373b13ba2b8728c47b6f"]
        core_abs = se_t1["core_d2aa7ce1340d6ebdfc98"]

        for r in (br1, br_den):
            for cols_k, st_k in (("core_cols", "core_states"), ("ext_a_cols", "ext_a_states"), ("ext_b_cols", "ext_b_states")):
                _, _, q = _def_spec(r[cols_k], r[st_k])
                q1.update(q)
        for lid in ("loc_08_c01_101442367", "loc_03_c01_31062584"):
            for m in dens_by_loc[lid]:
                q1[m["bp"]] = m["alleles"]
        _, _, q_abs = _def_spec(core_abs["cols"], core_abs["states"])
        q1.update(q_abs)

        for r in (br20_big, br20_uni):
            for cols_k, st_k in (("core_cols", "core_states"), ("ext_a_cols", "ext_a_states"), ("ext_b_cols", "ext_b_states")):
                _, _, q = _def_spec(r[cols_k], r[st_k])
                q20.update(q)
        for r in (c20_a, c20_b):
            _, _, q = _def_spec(r["cols"], r["states"])
            q20.update(q)

        p3_chr1, hap_sps = _load_phase3_chrom(args.phase_root / "ref/chr1.hdf5", clean_donors, superpop_by_sample, q1)
        p3_chr20, _ = _load_phase3_chrom(args.phase_root / "ref/chr20.hdf5", clean_donors, superpop_by_sample, q20)

        def _p3_mask(p3_map, cols, fs, *, allow_partial=False):
            m = np.ones(2798, dtype=bool)
            na = 0
            for c, f_req in zip(cols, fs, strict=True):
                bp = markers_info[int(c)][1]
                arr = p3_map.get(bp)
                if arr is None:
                    if not allow_partial:
                        return None, 0
                    continue
                na += 1
                m &= (arr == f_req)
            return (m, na) if na > 0 else (None, 0)

        # ---- TARGET 1 & TARGET 3: Densified chr1 flagship families (1-ba496115 & 1-f7a37959) ----
        for fname, lid, br in (
            ("1-ba496115", "loc_08_c01_101442367", br1),
            ("1-f7a37959_denisovan", "loc_03_c01_31062584", br_den),
        ):
            c_fs, c_bp, _ = _def_spec(br["core_cols"], br["core_states"])
            a_fs, a_bp, _ = _def_spec(br["ext_a_cols"], br["ext_a_states"])
            b_fs, b_bp, _ = _def_spec(br["ext_b_cols"], br["ext_b_states"])

            # Modern Phase 3 breakdown on aligned defining markers + aligned Stage D densified markers
            cm, c_na = _p3_mask(p3_chr1, br["core_cols"], c_fs, allow_partial=True)
            am, a_na = _p3_mask(p3_chr1, br["ext_a_cols"], a_fs, allow_partial=True)
            bm, b_na = _p3_mask(p3_chr1, br["ext_b_cols"], b_fs, allow_partial=True)
            na_m, _ = _p3_mask(p3_chr1, br["ext_a_cols"], [1 - x for x in a_fs], allow_partial=True)
            nb_m, _ = _p3_mask(p3_chr1, br["ext_b_cols"], [1 - x for x in b_fs], allow_partial=True)

            ca_m = cm & am & nb_m
            cb_m = cm & bm & na_m
            cab_m = cm & am & bm
            c_strict_zero_m = cm & na_m & nb_m
            c_neither_full_m = cm & (~am) & (~bm)
            c_residual_m = cm & (~ca_m) & (~cb_m)

            # Build aligned densified haplotype matrix (L, 2798) oriented so 1 = Branch A-favored
            dmks = sorted(dens_by_loc[lid], key=lambda x: x["bp"])
            al_rows = []
            for m in dmks:
                arr = p3_chr1.get(m["bp"])
                m["p3_aligned"] = arr is not None
                if arr is not None:
                    al_rows.append(arr if m["eff_sign"] > 0 else (1 - arr).astype(np.int8))
            hap_mat = np.stack(al_rows, axis=0)  # (L_al, 2798)

            # Consensus living Branch A, Branch B, and top conserved clusters across CA_notB, CB_notA, and C+~A+~B!
            cons_a = (hap_mat[:, ca_m].mean(axis=1) >= 0.5).astype(np.int8)
            cons_b = (hap_mat[:, cb_m].mean(axis=1) >= 0.5).astype(np.int8)

            def _top_clusters(mask_h: np.ndarray, prefix_h: str) -> tuple[list[dict[str, Any]], np.ndarray | None]:
                idxs_h = np.flatnonzero(mask_h)
                if len(idxs_h) == 0:
                    return [], None
                cnt_h = Counter()
                sp_h = defaultdict(Counter)
                for hi in idxs_h:
                    key = hap_mat[:, int(hi)].tobytes()
                    cnt_h[key] += 1
                    sp_h[key][hap_sps[int(hi)]] += 1
                clusters_out = []
                top_vec = None
                for rank, (key, cnt) in enumerate(cnt_h.most_common(5), start=1):
                    arr = np.frombuffer(key, dtype=np.int8)
                    if rank == 1:
                        top_vec = arr.copy()
                    sp_d = {sp: int(sp_h[key].get(sp, 0)) for sp in SUPERPOPS}
                    rec_h = {
                        "rank": rank,
                        "copies": int(cnt),
                        "f_a": round(float(arr.mean()), 4),
                        "sim_to_a": round(float((arr == cons_a).mean()), 4),
                        "sim_to_b": round(float((arr == cons_b).mean()), 4),
                        "superpops": sp_d,
                        "pattern": "".join("1" if v == 1 else "0" for v in arr),
                    }
                    clusters_out.append(rec_h)
                    hap_rows.append([fname, f"{prefix_h}_rank{rank}", cnt, rec_h["f_a"], sp_d["EUR"], sp_d["SAS"], sp_d["EAS"], sp_d["AMR"], sp_d["AFR"], rec_h["pattern"]])
                return clusters_out, top_vec

            ca_clusters, _ = _top_clusters(ca_m, "ca_notb")
            cb_clusters, _ = _top_clusters(cb_m, "cb_nota")
            c_strict_zero_clusters, _ = _top_clusters(c_strict_zero_m, "c_strict_zero")
            c_neither_clusters, _ = _top_clusters(c_neither_full_m, "c_neither_full")

            # Build multi-template reference sets (>=5% clusters per class) and run modern-reference self-classification audit!
            templates_by_class = {
                "branch_a": _major_templates(hap_mat, ca_m, min_frac=0.05, max_k=5),
                "branch_b": _major_templates(hap_mat, cb_m, min_frac=0.05, max_k=5),
                "c_strict_zero": _major_templates(hap_mat, c_strict_zero_m, min_frac=0.05, max_k=5),
            }
            all_obs = np.ones(hap_mat.shape[0], dtype=bool)
            modern_self_check: dict[str, dict[str, int]] = {}
            for cname_m, mask_m in (("branch_a", ca_m), ("branch_b", cb_m), ("c_strict_zero", c_strict_zero_m)):
                c_pred = Counter()
                for hi in np.flatnonzero(mask_m):
                    w_cls, _, _ = _classify_multi_template(hap_mat[:, int(hi)], all_obs, templates_by_class)
                    c_pred[w_cls] += 1
                modern_self_check[cname_m] = dict(sorted(c_pred.items()))

            # Also record Branch A & Branch B superpop summaries into hap_rows
            sp_ca = _sp_counts(ca_m, hap_sps)
            sp_cb = _sp_counts(cb_m, hap_sps)
            sp_csz = _sp_counts(c_strict_zero_m, hap_sps)
            sp_cnf = _sp_counts(c_neither_full_m, hap_sps)
            hap_rows.append([fname, "orig_CA_notB_all", int(ca_m.sum()), round(float(hap_mat[:, ca_m].mean()), 4), sp_ca["EUR"], sp_ca["SAS"], sp_ca["EAS"], sp_ca["AMR"], sp_ca["AFR"], "".join(map(str, cons_a.tolist()))])
            hap_rows.append([fname, "orig_CB_notA_all", int(cb_m.sum()), round(float(hap_mat[:, cb_m].mean()), 4), sp_cb["EUR"], sp_cb["SAS"], sp_cb["EAS"], sp_cb["AMR"], sp_cb["AFR"], "".join(map(str, cons_b.tolist()))])

            # Ancient 45-panel Atlas chronology (8,586 components)
            all_cols = br["core_cols"] + br["ext_a_cols"] + br["ext_b_cols"]
            at_draws = single_draws(unpack_dosage(data.packed, at_rows, all_cols)).T
            mc_f, ma_f, mb_f = len(br["core_cols"]), len(br["ext_a_cols"]), len(br["ext_b_cols"])
            at_chron = _atlas_branch_chronology(
                at_draws,
                list(range(mc_f)),
                list(range(mc_f, mc_f + ma_f)),
                list(range(mc_f + ma_f, mc_f + ma_f + mb_f)),
                c_fs, a_fs, b_fs, at_meta,
            )
            for label_k, obj_k in at_chron.items():
                chron_rows.append([
                    fname, label_k, obj_k["n_components"], obj_k["n_sites"],
                    obj_k["min_ce"], obj_k["median_ce"], obj_k["max_ce"],
                    *[obj_k["by_epoch"][ep] for ep in EPOCH_LABELS],
                    *[obj_k["by_macro_region"][rg] for rg in MACRO_REGIONS],
                ])

            # Ancient 101 diploids (chr1)
            dp_a = _diploid_check(z_dp1, dp_people, br["core_cols"] + br["ext_a_cols"], c_fs + a_fs, br["ext_b_cols"], b_fs)
            dp_b = _diploid_check(z_dp1, dp_people, br["core_cols"] + br["ext_b_cols"], c_fs + b_fs, br["ext_a_cols"], a_fs)
            dp_c = _diploid_check(z_dp1, dp_people, br["core_cols"], c_fs)

            # Akbari non-reserve deep dive (0 reserve!): keep shared defining markers on native map
            sh_c_nc, sh_c_fs = [], []
            for col, bp, fsv in zip(br["core_cols"], c_bp, c_fs, strict=True):
                if (1, bp) in native_by_cbp:
                    sh_c_nc.append(native_by_cbp[(1, bp)]); sh_c_fs.append(fsv)
            sh_a_nc, sh_a_fs = [], []
            for col, bp, fsv in zip(br["ext_a_cols"], a_bp, a_fs, strict=True):
                if (1, bp) in native_by_cbp:
                    sh_a_nc.append(native_by_cbp[(1, bp)]); sh_a_fs.append(fsv)
            sh_b_nc, sh_b_fs = [], []
            for col, bp, fsv in zip(br["ext_b_cols"], b_bp, b_fs, strict=True):
                if (1, bp) in native_by_cbp:
                    sh_b_nc.append(native_by_cbp[(1, bp)]); sh_b_fs.append(fsv)

            ak_deep = _akbari_densified_deep_dive(
                lid, 1, int(br["span_bp"][0]), int(br["span_bp"][1]),
                sh_c_nc + sh_a_nc + sh_b_nc, sh_c_fs + sh_a_fs + sh_b_fs,
                (len(sh_c_nc), len(sh_a_nc), len(sh_b_nc)),
                dmks, templates_by_class, flank_tv_by_c[1],
                args.native_map.with_suffix(".geno"), native_total_ind, ak_state,
            )

            out_fams[fname] = {
                "id": br["id"],
                "chrom": 1,
                "span_bp": [int(br["span_bp"][0]), int(br["span_bp"][1])],
                "phase3_living": {
                    "aligned_dens_markers": int(hap_mat.shape[0]),
                    "aligned_orig_counts": {"c": [c_na, mc_f], "a": [a_na, ma_f], "b": [b_na, mb_f]},
                    "CA_notB": {"copies": int(ca_m.sum()), "superpops": sp_ca, "top_clusters": ca_clusters},
                    "CB_notA": {"copies": int(cb_m.sum()), "superpops": sp_cb, "top_clusters": cb_clusters},
                    "CAB": int(cab_m.sum()),
                    "C_strict_zero": {"copies": int(c_strict_zero_m.sum()), "superpops": sp_csz, "top_clusters": c_strict_zero_clusters},
                    "C_neither_full": {"copies": int(c_neither_full_m.sum()), "superpops": sp_cnf, "top_clusters": c_neither_clusters},
                    "C_residual": int(c_residual_m.sum()),
                    "multi_template_reference_sizes": {k: len(v) for k, v in templates_by_class.items()},
                    "modern_reference_self_check": modern_self_check,
                },
                "ancient_diploid_101": {"core": dp_c, "branch_a": dp_a, "branch_b": dp_b},
                "atlas_chronology": at_chron,
                "akbari_deep_dive": ak_deep,
            }

        # ---- TARGET 2: chr20 unified Stage E family (20-61833610 / 20-3f91f318 + earlier cores) ----
        c20_big_cfs, _, _ = _def_spec(br20_big["core_cols"], br20_big["core_states"])
        c20_big_afs, _, _ = _def_spec(br20_big["ext_a_cols"], br20_big["ext_a_states"])
        c20_big_bfs, _, _ = _def_spec(br20_big["ext_b_cols"], br20_big["ext_b_states"])
        c20_uni_cfs, _, _ = _def_spec(br20_uni["core_cols"], br20_uni["core_states"])
        c20_uni_afs, _, _ = _def_spec(br20_uni["ext_a_cols"], br20_uni["ext_a_states"])
        c20_uni_bfs, _, _ = _def_spec(br20_uni["ext_b_cols"], br20_uni["ext_b_states"])
        ca_core_fs, _, _ = _def_spec(c20_a["cols"], c20_a["states"])
        cb_core_fs, _, _ = _def_spec(c20_b["cols"], c20_b["states"])

        # Phase 3 superpopulations for 20-3f91f318, 20-61833610, and earlier cores core_1990d395 & core_373b13ba
        p3_20: dict[str, Any] = {}
        for tag, br_x, cfs, afs, bfs in (
            ("br_3f91f318", br20_uni, c20_uni_cfs, c20_uni_afs, c20_uni_bfs),
            ("br_61833610", br20_big, c20_big_cfs, c20_big_afs, c20_big_bfs),
        ):
            cm, _ = _p3_mask(p3_chr20, br_x["core_cols"], cfs, allow_partial=False)
            am, _ = _p3_mask(p3_chr20, br_x["ext_a_cols"], afs, allow_partial=False)
            bm, _ = _p3_mask(p3_chr20, br_x["ext_b_cols"], bfs, allow_partial=False)
            nam, _ = _p3_mask(p3_chr20, br_x["ext_a_cols"], [1 - x for x in afs], allow_partial=False)
            nbm, _ = _p3_mask(p3_chr20, br_x["ext_b_cols"], [1 - x for x in bfs], allow_partial=False)
            ca = cm & am & nbm
            cb = cm & bm & nam
            cab = cm & am & bm
            csz = cm & nam & nbm
            cnf = cm & (~am) & (~bm)
            cres = cm & (~ca) & (~cb)
            p3_20[tag] = {
                "C": int(cm.sum()),
                "CA_notB": {"copies": int(ca.sum()), "superpops": _sp_counts(ca, hap_sps)},
                "CB_notA": {"copies": int(cb.sum()), "superpops": _sp_counts(cb, hap_sps)},
                "CAB": int(cab.sum()),
                "C_strict_zero": {"copies": int(csz.sum()), "superpops": _sp_counts(csz, hap_sps)},
                "C_neither_full": {"copies": int(cnf.sum()), "superpops": _sp_counts(cnf, hap_sps)},
                "C_residual": int(cres.sum()),
            }
            for sname, smask in (("CA_notB", ca), ("CB_notA", cb), ("C_strict_zero", csz), ("C_neither_full", cnf)):
                spd = _sp_counts(smask, hap_sps)
                hap_rows.append([f"20-{tag}", sname, int(smask.sum()), "", spd["EUR"], spd["SAS"], spd["EAS"], spd["AMR"], spd["AFR"], ""])

        ma_c20, _ = _p3_mask(p3_chr20, c20_a["cols"], ca_core_fs, allow_partial=False)
        mb_c20, _ = _p3_mask(p3_chr20, c20_b["cols"], cb_core_fs, allow_partial=False)
        p3_20["linked_earlier_cores"] = {
            "core_a_id": c20_a["id"],
            "core_b_id": c20_b["id"],
            "core_a": {"copies": int(ma_c20.sum()), "superpops": _sp_counts(ma_c20, hap_sps)},
            "core_b": {"copies": int(mb_c20.sum()), "superpops": _sp_counts(mb_c20, hap_sps)},
            "both_together": int((ma_c20 & mb_c20).sum()),
        }

        # Ancient diploids (chr20)
        dp20 = {
            "br_3f91f318_a": _diploid_check(z_dp20, dp_people, br20_uni["core_cols"] + br20_uni["ext_a_cols"], c20_uni_cfs + c20_uni_afs, br20_uni["ext_b_cols"], c20_uni_bfs),
            "br_3f91f318_b": _diploid_check(z_dp20, dp_people, br20_uni["core_cols"] + br20_uni["ext_b_cols"], c20_uni_cfs + c20_uni_bfs, br20_uni["ext_a_cols"], c20_uni_afs),
            "br_61833610_a": _diploid_check(z_dp20, dp_people, br20_big["core_cols"] + br20_big["ext_a_cols"], c20_big_cfs + c20_big_afs, br20_big["ext_b_cols"], c20_big_bfs),
            "br_61833610_b": _diploid_check(z_dp20, dp_people, br20_big["core_cols"] + br20_big["ext_b_cols"], c20_big_cfs + c20_big_bfs, br20_big["ext_a_cols"], c20_big_afs),
            "core_a_earlier": _diploid_check(z_dp20, dp_people, c20_a["cols"], ca_core_fs),
            "core_b_earlier": _diploid_check(z_dp20, dp_people, c20_b["cols"], cb_core_fs),
        }

        # Atlas site-dated chronology for br_61833610 & br_3f91f318
        at_chron_20 = {}
        for tag, br_x, cfs, afs, bfs in (
            ("br_61833610", br20_big, c20_big_cfs, c20_big_afs, c20_big_bfs),
            ("br_3f91f318", br20_uni, c20_uni_cfs, c20_uni_afs, c20_uni_bfs),
        ):
            cols_x = br_x["core_cols"] + br_x["ext_a_cols"] + br_x["ext_b_cols"]
            at_d = single_draws(unpack_dosage(data.packed, at_rows, cols_x)).T
            mc_x, ma_x, mb_x = len(br_x["core_cols"]), len(br_x["ext_a_cols"]), len(br_x["ext_b_cols"])
            ch_x = _atlas_branch_chronology(
                at_d, list(range(mc_x)), list(range(mc_x, mc_x + ma_x)), list(range(mc_x + ma_x, mc_x + ma_x + mb_x)),
                cfs, afs, bfs, at_meta,
            )
            at_chron_20[tag] = ch_x
            if tag == "br_61833610":
                for label_k, obj_k in ch_x.items():
                    chron_rows.append([
                        "20-61833610", label_k, obj_k["n_components"], obj_k["n_sites"],
                        obj_k["min_ce"], obj_k["median_ce"], obj_k["max_ce"],
                        *[obj_k["by_epoch"][ep] for ep in EPOCH_LABELS],
                        *[obj_k["by_macro_region"][rg] for rg in MACRO_REGIONS],
                    ])

        # Akbari 4,909 test reps regional/era breakdown on br_61833610 (0 reserve!)
        test_ids_only = [g for g in nonres_ids if part_map[g][1] == "test"]
        test_src_rows = [native_ind_row[g] for g in test_ids_only]
        b20_all_cols = br20_big["core_cols"] + br20_big["ext_a_cols"] + br20_big["ext_b_cols"]
        b20_all_fs = c20_big_cfs + c20_big_afs + c20_big_bfs
        b20_nat_cols = [native_by_cbp[(20, markers_info[c][1])] for c in b20_all_cols]
        ak20_raw = _native_rows(args.native_map.with_suffix(".geno"), test_src_rows, b20_nat_cols, native_total_ind)
        ak20_ori = np.where(ak20_raw < 0, -1, (ak20_raw == np.asarray(b20_all_fs, dtype=np.int8)[:, None]).astype(np.int8))
        mc20, ma20 = len(br20_big["core_cols"]), len(br20_big["ext_a_cols"])
        c_ok = ((ak20_ori[:mc20] >= 0).sum(axis=0) >= 1) & ((ak20_ori[:mc20] == 0).sum(axis=0) == 0)
        a_ok = ((ak20_ori[mc20:mc20 + ma20] >= 0).sum(axis=0) >= 1) & ((ak20_ori[mc20:mc20 + ma20] == 0).sum(axis=0) == 0)
        b_ok = ((ak20_ori[mc20 + ma20:] >= 0).sum(axis=0) >= 1) & ((ak20_ori[mc20 + ma20:] == 0).sum(axis=0) == 0)
        a_z = (ak20_ori[mc20:mc20 + ma20] == 1).sum(axis=0) == 0
        b_z = (ak20_ori[mc20 + ma20:] == 1).sum(axis=0) == 0
        ak20_a = c_ok & a_ok & b_z
        ak20_b = c_ok & b_ok & a_z
        ak20_summary = {
            "test_rep_branch_a_attr": {
                "n": int(ak20_a.sum()),
                "by_region": dict(sorted(Counter(ak_people[test_ids_only[i]]["region"] for i in np.flatnonzero(ak20_a)).items())),
            },
            "test_rep_branch_b_attr": {
                "n": int(ak20_b.sum()),
                "by_region": dict(sorted(Counter(ak_people[test_ids_only[i]]["region"] for i in np.flatnonzero(ak20_b)).items())),
            },
        }

        out_fams["20-61833610_unified"] = {
            "ids": [br20_big["id"], br20_uni["id"]],
            "chrom": 20,
            "span_bp": [9074304, 9576620],
            "phase3_living": p3_20,
            "ancient_diploid_101": dp20,
            "atlas_chronology": at_chron_20,
            "akbari_test_reps": ak20_summary,
        }

        # ---- TARGET 4: core_d2aa7ce1340d6ebdfc98 (sole forced-diploid modern-absent core, chr1:238.29-238.36 Mb) ----
        abs_cols = core_abs["cols"]
        abs_fs, abs_bps, _ = _def_spec(abs_cols, core_abs["states"])
        # Single-allele and pairwise (m-1) counts on Phase 3 across superpopulations!
        abs_arrs = [p3_chr1[bp] == f_req for bp, f_req in zip(abs_bps, abs_fs, strict=True)]
        single_p3 = []
        for idx_m, (col, bp, f_req, arr) in enumerate(zip(abs_cols, abs_bps, abs_fs, abs_arrs, strict=True)):
            _, _, a1, a2 = markers_info[col]
            single_p3.append({
                "marker_idx": idx_m,
                "bp": bp,
                "alleles": f"{a1}/{a2}",
                "target_allele": a1 if f_req == 1 else a2,
                "atlas_ref_maf": round(maf_by_col[col], 5),
                "p3_copies_2798": int(arr.sum()),
                "superpops": _sp_counts(arr, hap_sps),
            })
        pair_p3 = []
        for i in range(len(abs_arrs)):
            for j in range(i + 1, len(abs_arrs)):
                pm = abs_arrs[i] & abs_arrs[j]
                pair_p3.append({
                    "pair": [i, j],
                    "bps": [abs_bps[i], abs_bps[j]],
                    "copies_2798": int(pm.sum()),
                    "superpops": _sp_counts(pm, hap_sps),
                })
        intact_p3 = abs_arrs[0] & abs_arrs[1] & abs_arrs[2]

        # Ancient 101 diploids
        dp_abs = _diploid_check(z_dp1, dp_people, abs_cols, abs_fs)
        # Atlas 8,586 site-dated carriers (exact 3/3 complete match & >= 2/3 zero-mismatch)
        at_abs_raw = single_draws(unpack_dosage(data.packed, at_rows, abs_cols)).T
        at_abs_ori = np.where(at_abs_raw < 0, -1, (at_abs_raw == np.asarray(abs_fs, dtype=np.int8)[:, None]).astype(np.int8))
        abs_3of3 = (at_abs_ori == 1).all(axis=0)
        abs_2of3 = ((at_abs_ori >= 0).sum(axis=0) >= 2) & ((at_abs_ori == 0).sum(axis=0) == 0)

        def _summ_at_mask(msk: np.ndarray) -> dict[str, Any]:
            ixs = np.flatnonzero(msk)
            recs = sorted([at_meta[int(i)] for i in ixs], key=lambda r: (r["mean_ce"], r["genetic_id"]))
            return {
                "n_components": len(recs),
                "n_sites": len({r["site_id"] for r in recs}),
                "min_ce": round(recs[0]["mean_ce"], 1) if recs else None,
                "median_ce": round(float(np.median([r["mean_ce"] for r in recs])), 1) if recs else None,
                "max_ce": round(recs[-1]["mean_ce"], 1) if recs else None,
                "by_epoch": {ep: sum(1 for r in recs if _epoch(r["mean_ce"]) == ep) for ep in EPOCH_LABELS},
                "by_macro_region": {rg: sum(1 for r in recs if r["macro_region"] == rg) for rg in MACRO_REGIONS},
                "all_carriers_or_top15": [
                    {"genetic_id": r["genetic_id"], "country": r["country"], "panel": r["panel"], "mean_ce": round(r["mean_ce"], 1)}
                    for r in recs[:15]
                ],
                "latest_5": [
                    {"genetic_id": r["genetic_id"], "country": r["country"], "panel": r["panel"], "mean_ce": round(r["mean_ce"], 1)}
                    for r in recs[-5:]
                ],
            }

        at_abs_3 = _summ_at_mask(abs_3of3)
        at_abs_2 = _summ_at_mask(abs_2of3)
        at_abs_3["n_covered_all3"] = int((at_abs_ori >= 0).all(axis=0).sum())
        chron_rows.append([
            "core_d2aa7ce1340d6ebdfc98", "exact_3of3", at_abs_3["n_components"], at_abs_3["n_sites"],
            at_abs_3["min_ce"], at_abs_3["median_ce"], at_abs_3["max_ce"],
            *[at_abs_3["by_epoch"][ep] for ep in EPOCH_LABELS],
            *[at_abs_3["by_macro_region"][rg] for rg in MACRO_REGIONS],
        ])

        # Akbari 4,909 test reps exact 3/3 match (0 reserve!)
        abs_nat_cols = [native_by_cbp[(1, bp)] for bp in abs_bps]
        ak_abs_raw = _native_rows(args.native_map.with_suffix(".geno"), test_src_rows, abs_nat_cols, native_total_ind)
        ak_abs_ori = np.where(ak_abs_raw < 0, -1, (ak_abs_raw == np.asarray(abs_fs, dtype=np.int8)[:, None]).astype(np.int8))
        ak_3of3 = (ak_abs_ori == 1).all(axis=0)
        ak_3_ids = [test_ids_only[int(i)] for i in np.flatnonzero(ak_3of3)]
        ak_abs_summary = {
            "n_test_reps_covered_all3": int((ak_abs_ori >= 0).all(axis=0).sum()),
            "n_test_reps_exact_3of3": len(ak_3_ids),
            "by_region": dict(sorted(Counter(ak_people[g]["region"] for g in ak_3_ids).items())),
            "by_epoch": {ep: sum(1 for g in ak_3_ids if _epoch(float(ak_people[g]["mean_ce"])) == ep) for ep in EPOCH_LABELS},
            "date_range_ce": [
                min(int(ak_people[g]["mean_ce"]) for g in ak_3_ids),
                max(int(ak_people[g]["mean_ce"]) for g in ak_3_ids),
            ] if ak_3_ids else None,
        }

        out_fams["core_d2aa7ce1340d6ebdfc98"] = {
            "id": core_abs["id"],
            "chrom": 1,
            "span_bp": [min(abs_bps), max(abs_bps)],
            "phase3_living": {
                "superpop_chrom_totals": {sp: int(sum(1 for x in hap_sps if x == sp)) for sp in SUPERPOPS},
                "intact_3of3_copies_2798": int(intact_p3.sum()),
                "single_markers": single_p3,
                "pairwise_cis_2of3": pair_p3,
            },
            "ancient_diploid_101": dp_abs,
            "atlas_chronology": {"exact_3of3": at_abs_3, "partial_ge2of3": at_abs_2},
            "akbari_test_reps": ak_abs_summary,
        }

        return out_fams, chron_rows, hap_rows

    # Compute twice to assert exact repeat-run byte-identical determinism!
    fams1, chron1, hap1 = _compute_all()
    fams2, chron2, hap2 = _compute_all()
    b1 = canonical({"families": fams1, "chron": chron1, "haps": hap1})
    b2 = canonical({"families": fams2, "chron": chron2, "haps": hap2})
    check(b1 == b2, "Repeat-run determinism check failed")
    det_digest = sha256(b1).hexdigest()

    args.out.mkdir(parents=True, exist_ok=True)
    chron_tsv = args.out / "flagship_chronology.tsv"
    with chron_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["family", "category", "n_components", "n_sites", "min_ce", "median_ce", "max_ce", *EPOCH_LABELS, *MACRO_REGIONS])
        for r in chron1:
            w.writerow(["" if x is None else x for x in r])

    hap_tsv = args.out / "flagship_haplotypes.tsv"
    with hap_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["family", "haplotype", "copies_2798", "f_a", "EUR", "SAS", "EAS", "AMR", "AFR", "pattern"])
        for r in hap1:
            w.writerow(r)

    summary = {
        "design_sha256": DESIGN_PIN,
        "inputs": {
            "catalog": catalog_pins(),
            "myf_ledger_sha256": MYF_LEDGER_PIN,
            "stage_e_ledger_sha256": file_sha256(args.stage_e_ledger),
            "partition_sha256": PARTITION_PIN,
            "native_map_sha256": NATIVE_MAP_PIN,
            "intake_sha256": INTAKE_PIN,
            "akbari_people_sha256": AKBARI_PEOPLE_PIN,
            "stage_c_pairs_sha256": STAGE_C_PAIRS_PIN,
            "phase3_manifest_sha256": phase3.MANIFEST,
        },
        "versions": {
            **VERSIONS,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "h5py": h5py.__version__,
        },
        "reserve_spent": 0,
        "repeat_determinism_sha256": det_digest,
        "families": fams1,
        "archive": {
            "chronology_tsv": {"bytes": chron_tsv.stat().st_size, "sha256": file_sha256(chron_tsv), "rows": len(chron1)},
            "haplotypes_tsv": {"bytes": hap_tsv.stat().st_size, "sha256": file_sha256(hap_tsv), "rows": len(hap1)},
        },
        "runtime_s": round(time.monotonic() - started, 2),
    }
    (args.out / "flagship_biographies.json").write_bytes(canonical(summary) + b"\n")
    print(f"Step 4 done in {summary['runtime_s']}s | det={det_digest[:12]} | reserve_spent=0", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "release-dir", "panel-dir", "markers-snp", "akbari-release-dir",
        "source", "native-map", "partition", "stage-c-pairs",
        "myf-ledger", "stage-e-ledger", "dens-markers",
        "diploid-dir", "diploid-manifest", "phase-root", "phase-manifest", "out",
    ):
        ap.add_argument("--" + name, required=True, type=Path)
    run(ap.parse_args())
