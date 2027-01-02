"""Tier A Evolutionary-Order Rooting and Closed Pattern Biographies.

Implements `audits/EVOLUTIONARY_BIOGRAPHIES_DESIGN.md` across:
- Primary Cohort (`primary_30`): all 30 Stage D densified Tier 2B loci with doubly-validated
  Akbari transfer (`10`) or forced both-branch ancient diploids (`21`; 1 overlap `1-ba496115`),
  explicitly tracking the `26`-locus dense subset (`>= 20` Phase 3 aligned markers).
- Continuity Companions (`companions_2`, reported separately): `1-66002b23` (`chr1:198 Mb`,
  26-marker expanded/native grid) and `20-61833610`/`20-3f91f318` (Stage E unified flagship).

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
import math
import multiprocessing
import os
from pathlib import Path
import platform
import tarfile
import time
from typing import Any

import h5py
import numpy as np
import scipy

from pattern_atlas.adapters import phase3
from pattern_atlas.adapters.discovery import file_sha256, read_tsv, toolkit_versions, unpack_dosage
from pattern_atlas.builders.inputs import VERSIONS
from pattern_atlas.models import diploid_patterns as dp
from pattern_atlas.models.archaic import polarize_ancestral_tier1, validate_tier2_ancestral
from pattern_atlas.models.evolutionary_order import (
    classify_intermediate_haplotype,
    compound_het_pseudohaploid_baseline,
    holm_adjust,
    score_evolutionary_polarity,
    stratified_flank_decay_test,
    stratified_subclade_date_test,
    synthesize_family_closure,
)
from pattern_atlas.models.integrated_recognition import (
    branch_posterior_from_ll,
    calibrate_ld_temperature,
    fit_branch_marker_probs,
    raw_branch_logliks,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research import akbari as ak_lib
from pattern_atlas.research.akbari import canonical, check, verify
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "e7c9f0ecfc4c603906601c7794285bb4e78c56f4c425631cf24a31c472d61c36"
MYF_LEDGER_PIN = "a7e31e7707f12b4b11b9153b8db02acb01e3d314cf613bbb4039148d9b2fba7e"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
STAGE_C_PAIRS_PIN = "c95208f06dd813dd31375d23dc4e5c574fadb54f2ec41a985eee526fb5e2b300"
EPO_TAR_PIN = "5ec0d8bb169ea820f737492ee07e9a3d07063c0e4bc1449e65cc5588043e5a0f"

NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
TV_PAIRS = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")})
EPOCH_LABELS = ("<-4000", "-4000..-2000", "-2000..-500", "-500..500", "500..1500", ">1500")
SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
PRIMARY_NEAN = ("AltaiNeanderthal.DG", "Vindija.DG", "Chagyrskaya8.DG")
PRIMARY_DEN = ("Denisova3.DG", "Denisova25.SG")
CORE4_DIPLOID = ("Denisova3.DG", "AltaiNeanderthal.DG", "Vindija.DG", "Chagyrskaya8.DG")
N_NULL_REPLAYS = 5

_SHARED: dict[str, Any] = {}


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


def _extract_epo_for_sites(
    epo_tar_bz2: Path,
    sites_by_chrom: dict[int, list[tuple[int, str, str]]],
    cache_path: Path | None,
) -> dict[tuple[int, int], tuple[str, str]]:
    """Extract Ensembl GRCh37 e71 ancestral base `(highconf_base, anycase_base)` at queried `(chrom, bp)`."""
    tar_sha = file_sha256(epo_tar_bz2)
    check(tar_sha == EPO_TAR_PIN, f"EPO tar digest mismatch: {tar_sha}")
    want_keys = sorted((ch, bp) for ch, lst in sites_by_chrom.items() for bp, _, _ in lst)
    key_hash = sha256(json.dumps(want_keys).encode()).hexdigest()

    if cache_path is not None and cache_path.is_file():
        cached = json.loads(cache_path.read_text(encoding="utf-8"))
        if cached.get("tar_sha256") == tar_sha and cached.get("key_hash") == key_hash:
            return {(int(k.split(":")[0]), int(k.split(":")[1])): (v[0], v[1]) for k, v in cached["bases"].items()}

    out: dict[tuple[int, int], tuple[str, str]] = {}
    need_chroms = set(sites_by_chrom)
    found_chroms: set[int] = set()
    with tarfile.open(epo_tar_bz2, "r:bz2") as tf:
        for member in tf:
            if not member.isfile() or not member.name.endswith(".fa"):
                continue
            suffix = Path(member.name).stem.rsplit("_", 1)[-1]
            if not suffix.isdigit():
                continue
            ch = int(suffix)
            if ch not in need_chroms:
                continue
            fobj = tf.extractfile(member)
            if fobj is None:
                continue
            chunks = [line.strip() for line in fobj if not line.startswith(b">")]
            seq = b"".join(chunks)
            seq_len = len(seq)
            for bp, _, _ in sites_by_chrom[ch]:
                pos0 = bp - 1
                if 0 <= pos0 < seq_len:
                    raw = chr(seq[pos0])
                    hi = raw if raw in ("A", "C", "G", "T") else ""
                    anyc = raw.upper() if raw.upper() in ("A", "C", "G", "T") else ""
                    out[(ch, bp)] = (hi, anyc)
                else:
                    out[(ch, bp)] = ("", "")
            found_chroms.add(ch)
            del seq, chunks
    check(found_chroms == need_chroms, f"Missing EPO chromosomes: {sorted(need_chroms - found_chroms)}")

    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(
            json.dumps({
                "tar_sha256": tar_sha,
                "key_hash": key_hash,
                "bases": {f"{ch}:{bp}": [hi, anyc] for (ch, bp), (hi, anyc) in sorted(out.items())},
            }),
            encoding="utf-8",
        )
    return out


def _load_phase3_chrom(
    h5_path: Path,
    clean_donors: list[str],
    superpop_by_sample: dict[str, str],
    query_markers: dict[int, tuple[str, str]],
) -> tuple[dict[int, np.ndarray], list[str]]:
    """Return `({bp: hap_first_allele (2798,) int8}, hap_superpops)` for non-palindromic markers."""
    donor_keep = set(clean_donors)
    with h5py.File(h5_path, "r") as hf:
        raw_samples = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        s_to_i = {sm: i for i, sm in enumerate(raw_samples) if sm in donor_keep}
        ordered = [sm for sm in clean_donors if sm in s_to_i]
        check(len(ordered) == 1399, f"Expected 1,399 clean donors, got {len(ordered)}")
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
    def _ori(ixs: list[int], fss: list[int]) -> tuple[np.ndarray, np.ndarray]:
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
    a_zero = (a_obs & a_mat).sum(axis=0) == 0
    b_zero = (b_obs & b_mat).sum(axis=0) == 0

    c_full = (c_obs & c_mat).all(axis=0)
    a_full = (a_obs & a_mat).all(axis=0)
    b_full = (b_obs & b_mat).all(axis=0)
    a_obs_any = a_obs.sum(axis=0) >= 1
    b_obs_any = b_obs.sum(axis=0) >= 1

    masks = {
        "branch_a_attr": c_any_ok & a_any_ok & b_zero,
        "branch_a_complete": c_full & a_full & b_zero,
        "branch_b_attr": c_any_ok & b_any_ok & a_zero,
        "branch_b_complete": c_full & b_full & a_zero,
        "core_only_strict": c_full & a_obs_any & b_obs_any & a_zero & b_zero,
    }
    out: dict[str, Any] = {}
    for name, m in masks.items():
        idxs = np.flatnonzero(m)
        by_ep: Counter[str] = Counter()
        by_reg: Counter[str] = Counter()
        sites: set[int] = set()
        dated: list[dict[str, Any]] = []
        for i in idxs:
            rec = at_meta[int(i)]
            sites.add(rec["site_id"])
            by_reg[rec["macro_region"]] += 1
            if math.isfinite(rec["mean_ce"]):
                by_ep[_epoch(rec["mean_ce"])] += 1
                dated.append(rec)
        dated.sort(key=lambda r: (r["mean_ce"], r["genetic_id"]))
        out[name] = {
            "n_components": int(len(idxs)),
            "n_sites": len(sites),
            "min_ce": round(dated[0]["mean_ce"], 1) if dated else None,
            "median_ce": round(float(np.median([r["mean_ce"] for r in dated])), 1) if dated else None,
            "max_ce": round(dated[-1]["mean_ce"], 1) if dated else None,
            "by_epoch": {ep: int(by_ep.get(ep, 0)) for ep in EPOCH_LABELS},
            "by_macro_region": {rg: int(by_reg.get(rg, 0)) for rg in MACRO_REGIONS},
            "earliest_3": [
                {"genetic_id": r["genetic_id"], "country": r["country"], "macro_region": r["macro_region"], "mean_ce": round(r["mean_ce"], 1)}
                for r in dated[:3]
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
    dp_cols = z_dp["cols"].astype(np.int64)
    lu = {int(c): i for i, c in enumerate(dp_cols)}
    if any(c not in lu for c in cols):
        return {"aligned": False, "certain_all": 0, "certain_rep97": 0, "certain_rival_excluded": 0, "possible_only": 0, "earliest_certain_ce": None, "earliest_rival_excluded_ce": None, "certain_carriers": []}
    mat_101 = np.column_stack((z_dp["direct"], z_dp["read"])).astype(np.int8)
    ix = [lu[c] for c in cols]
    tf = np.array(first_states, dtype=bool)[:, None]
    od = dp.orient(mat_101[ix], tf)
    b = dp.bounds(od)

    def _fmt(idx_arr: np.ndarray) -> list[dict[str, Any]]:
        items = []
        for i in idx_arr:
            p = dp_people[int(i)]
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
                "representative": bool(p.get("representative")),
                "dosages": [int(v) for v in od[:, int(i)].tolist()],
                "rival_excluded": anti_excl,
            })
        items.sort(key=lambda x: (x["date"] if x["date"] is not None else 99999, x["idx"]))
        return items

    cert = _fmt(np.flatnonzero(b == dp.CERTAIN))
    poss = _fmt(np.flatnonzero(b == dp.POSSIBLE))
    cert_rx = [x for x in cert if x["rival_excluded"]]
    return {
        "aligned": True,
        "certain_all": len(cert),
        "certain_rep97": sum(1 for x in cert if x["representative"]),
        "certain_rival_excluded": len(cert_rx),
        "possible_only": len(poss),
        "earliest_certain_ce": cert[0]["date"] if cert else None,
        "earliest_rival_excluded_ce": cert_rx[0]["date"] if cert_rx else None,
        "certain_carriers": cert[:8],
    }


def _classify_multi_template(
    vec: np.ndarray,
    obs: np.ndarray,
    templates_by_class: dict[str, list[dict[str, Any]]],
) -> tuple[str, str]:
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
    max_s = max(val[0] for val in class_best.values())
    winners = sorted(cls for cls, (sc, _) in class_best.items() if abs(sc - max_s) <= 1e-9)
    if len(winners) == 1:
        return winners[0], class_best[winners[0]][1]
    return "tied_" + "_".join(winners), "tied_" + "_".join(winners)


def _major_templates(hap_mat: np.ndarray, mask: np.ndarray, *, min_frac: float = 0.05, max_k: int = 5) -> list[dict[str, Any]]:
    idxs = np.flatnonzero(mask)
    if len(idxs) == 0:
        return []
    cnt = Counter(hap_mat[:, int(i)].tobytes() for i in idxs)
    out = []
    for rank, (key, c) in enumerate(cnt.most_common(max_k), start=1):
        if rank > 1 and (c / float(len(idxs))) < min_frac:
            break
        arr = np.frombuffer(key, dtype=np.int8).copy()
        out.append({
            "rank": rank,
            "copies": int(c),
            "frac": round(c / float(len(idxs)), 4),
            "vec": arr,
            "pattern": "".join("1" if int(v) == 1 else "0" for v in arr),
        })
    return out


def _annotate_archaic_for_marker(
    hist_col: int | None,
    a1: str,
    a2: str,
    anc_a1_is_anc: int,  # 1 if a1 is ancestral (so a2 is derived), 0 if a1 is derived, -1 unpolarized
    p_afr_der: float,
    arch_dosages: np.ndarray,
    arch_idx: dict[str, int],
) -> tuple[bool, int, dict[str, Any]]:
    """Return `(is_arch_der_low_afr, lineage_code, detail)` for one marker.

    Requires EPO polarization, `p_afr_der < 0.02`, and either a transversion OR homozygous `dose == 2`
    in a high-coverage UDG-treated `Core4` diploid archaic (protecting transitions against archaic damage).
    """
    if hist_col is None or anc_a1_is_anc < 0 or not math.isfinite(p_afr_der):
        return False, 0, {"shared_1240k": hist_col is not None}
    is_tv = (a1, a2) in TV_PAIRS
    # Dosage in archaic_panel is copies of allele 1 (`a1`) in `{0, 1, 2}` or `-1`.
    # Derived count: if a1 is derived (`anc_a1_is_anc == 0`), der_cnt = dose; else `2 - dose`.
    def _der_cnt(name: str) -> int:
        d = int(arch_dosages[arch_idx[name], hist_col])
        if d < 0:
            return -1
        return d if anc_a1_is_anc == 0 else (2 - d)

    nean_d = {n: _der_cnt(n) for n in PRIMARY_NEAN}
    den_d = {n: _der_cnt(n) for n in PRIMARY_DEN}
    if is_tv:
        nean_pres = any(v >= 1 for v in nean_d.values())
        den_pres = any(v >= 1 for v in den_d.values())
    else:
        # Transition guard: require homozygous derived (2) in high-coverage UDG Core4 diploid or >= 2 archaics
        nean_pres = any(nean_d[n] == 2 for n in PRIMARY_NEAN) or sum(1 for v in nean_d.values() if v >= 1) >= 2
        den_pres = (den_d["Denisova3.DG"] == 2) or sum(1 for v in den_d.values() if v >= 1) >= 2

    lin = 0
    if nean_pres and den_pres:
        lin = 3
    elif nean_pres:
        lin = 1
    elif den_pres:
        lin = 2
    low_afr_arch = bool((lin > 0) and (p_afr_der < 0.02))
    return low_afr_arch, lin, {
        "shared_1240k": True,
        "is_tv": is_tv,
        "p_afr_der": round(p_afr_der, 4),
        "nean_der": nean_d,
        "den_der": den_d,
        "low_afr_archaic": low_afr_arch,
        "lineage": {0: "none", 1: "nean", 2: "den", 3: "shared"}[lin],
    }


def _score_chrom(chrom: int) -> dict[str, Any]:
    s = _SHARED
    loci_on_c = s["loci_by_chrom"][chrom]
    if not loci_on_c:
        return {"chrom": chrom, "loci": {}, "detail": {}, "hap_rows": [], "chron_rows": [], "epo_val_sites": []}

    markers_info = s["markers_info"]
    minor_by_col = s["minor_by_col"]
    epo_bases = s["epo_bases"]
    arch_dosages = s["arch_dosages"]
    arch_idx = s["arch_idx"]
    hist_by_cbp = s["hist_by_cbp"]
    native_by_cbp = s["native_by_cbp"]
    at_meta = s["at_meta"]
    at_rows = s["at_rows"]
    packed = s["packed"]
    dp_people = s["dp_people"]
    z_dp = dict(np.load(s["diploid_dir"] / f"{chrom}.npz"))
    ak_state = s["ak_state"]
    stage_c_tx = s["stage_c_tx"]
    tax_by_loc = s["tax_by_loc"]

    # 1. Gather all Phase 3 query markers on this chromosome
    query_markers: dict[int, tuple[str, str]] = {}
    all_atlas_cols: set[int] = set()
    for item in loci_on_c:
        for col in item["all_def_cols"]:
            _, bp, a1, a2 = markers_info[col]
            query_markers[bp] = (a1, a2)
            all_atlas_cols.add(col)
        for m in item["branch_markers"]:
            query_markers[m["bp"]] = m["alleles"]

    p3_map, hap_sps = _load_phase3_chrom(
        s["phase_root"] / f"ref/chr{chrom}.hdf5", s["clean_donors"], s["superpop_by_sample"], query_markers
    )
    donor_ids = [i // 2 for i in range(len(hap_sps))]
    sp_arr = np.asarray(hap_sps)
    eur_mask = sp_arr == "EUR"
    afr_mask = sp_arr == "AFR"

    # Unpack Atlas defining columns once for this chromosome
    at_cols_sorted = sorted(all_atlas_cols)
    at_col_to_r = {c: i for i, c in enumerate(at_cols_sorted)}
    draws_at_c = single_draws(unpack_dosage(packed, at_rows, np.array(at_cols_sorted, dtype=np.int64))).T if at_cols_sorted else np.zeros((0, len(at_rows)), dtype=np.int8)

    # EPO vs Chimp==Gorilla cross-validation records on 1240K TVs inside these loci
    epo_val_seen: set[int] = set()
    epo_val_sites: list[tuple[int, int, int]] = []  # (hist_col, t1_anc, t2_anc)

    def _epo_anc_for_first_allele(ch: int, bp: int, a1: str, a2: str, hcol: int | None) -> tuple[int, str]:
        """Return `(a1_is_anc in {-1, 0, 1}, source)` where `1` means `a1` is ancestral, `0` means `a2` is ancestral."""
        hi, _ = epo_bases.get((ch, bp), ("", ""))
        t2_dose = 2 if hi == a1 else (0 if hi == a2 else -1)
        t1_dose = -1
        if hcol is not None and (a1, a2) in TV_PAIRS:
            ch_d = int(arch_dosages[arch_idx["Chimp.REF"], hcol])
            go_d = int(arch_dosages[arch_idx["Gorilla.REF"], hcol])
            if (ch_d == 0 and go_d == 0) or (ch_d == 2 and go_d == 2):
                t1_dose = ch_d
            if hcol not in epo_val_seen:
                epo_val_seen.add(hcol)
                epo_val_sites.append((hcol, t1_dose, t2_dose))
        # Mask discordant sites where Tier 1 and Tier 2 disagree
        if t1_dose >= 0 and t2_dose >= 0 and t1_dose != t2_dose:
            return -1, "discordant_masked"
        use = t1_dose if t1_dose >= 0 else t2_dose
        if use == 2:
            return 1, ("tier1_ape" if t1_dose >= 0 else "tier2_epo")
        if use == 0:
            return 0, ("tier1_ape" if t1_dose >= 0 else "tier2_epo")
        return -1, "unpolarized"

    def _def_spec(cols: list[int], states: list[int]) -> tuple[list[int], list[int]]:
        fs = [int(int(st) == minor_by_col[int(c)]) for c, st in zip(cols, states, strict=True)]
        bps = [markers_info[int(c)][1] for c in cols]
        return fs, bps

    def _p3_mask(cols: list[int], fs: list[int]) -> tuple[np.ndarray | None, int]:
        m = np.ones(2798, dtype=bool)
        na = 0
        for c, f_req in zip(cols, fs, strict=True):
            arr = p3_map.get(markers_info[int(c)][1])
            if arr is None:
                continue
            na += 1
            m &= (arr == f_req)
        return (m, na) if na > 0 else (None, 0)

    out_loci: dict[str, Any] = {}
    out_detail: dict[str, Any] = {}
    hap_rows: list[list[Any]] = []
    chron_rows: list[list[Any]] = []

    for item in loci_on_c:
        lid = item["locus_id"]
        cohort = item["cohort"]
        prim_def = item["prim_def"]
        prim_id = prim_def["id"]
        c_cols = [int(c) for c in prim_def["core_cols"]]
        a_cols = [int(c) for c in prim_def["ext_a_cols"]]
        b_cols = [int(c) for c in prim_def["ext_b_cols"]]
        c_fs, c_bps = _def_spec(c_cols, prim_def["core_states"])
        a_fs, a_bps = _def_spec(a_cols, prim_def["ext_a_states"])
        b_fs, b_bps = _def_spec(b_cols, prim_def["ext_b_states"])

        # ---- LAYER 1A: Shared core EPO + archaic polarization ----
        core_pol_records = []
        n_core_pol = n_core_der = 0
        for col, req_a1 in zip(c_cols, c_fs, strict=True):
            _, bp, a1, a2 = markers_info[col]
            a1_is_anc, psrc = _epo_anc_for_first_allele(chrom, bp, a1, a2, col)
            target_is_der = None
            if a1_is_anc >= 0:
                n_core_pol += 1
                # target allele is a1 if req_a1==1 else a2. Derived bit of a1 is (1 - a1_is_anc).
                target_is_der = bool((req_a1 == 1 and a1_is_anc == 0) or (req_a1 == 0 and a1_is_anc == 1))
                if target_is_der:
                    n_core_der += 1
            core_pol_records.append({
                "bp": bp, "alleles": f"{a1}/{a2}", "target_allele": a1 if req_a1 == 1 else a2,
                "a1_is_anc": a1_is_anc, "target_is_derived": target_is_der, "source": psrc,
            })
        core_der_frac = round(n_core_der / float(n_core_pol), 4) if n_core_pol > 0 else None

        # ---- LAYER 1B: Build branch-differentiating aligned Phase 3 matrix + EPO + archaic annotations ----
        # Include all branch_markers (Stage D densified or companion markers) PLUS aligned ext_a (+1) & ext_b (-1)
        by_bp: dict[int, dict[str, Any]] = {}
        for m in item["branch_markers"]:
            by_bp[m["bp"]] = dict(m)
        # Add aligned ext_a / ext_b defining markers if not already present (always interior)
        for col, req_a1 in zip(a_cols, a_fs, strict=True):
            _, bp, a1, a2 = markers_info[col]
            if bp not in by_bp:
                by_bp[bp] = {
                    "bp": bp, "alleles": (a1, a2), "eff_sign": 1 if req_a1 == 1 else -1,
                    "arm": "def_a", "side": "inside", "native_col": native_by_cbp.get((chrom, bp)),
                }
        for col, req_a1 in zip(b_cols, b_fs, strict=True):
            _, bp, a1, a2 = markers_info[col]
            if bp not in by_bp:
                by_bp[bp] = {
                    "bp": bp, "alleles": (a1, a2), "eff_sign": -1 if req_a1 == 1 else 1,
                    "arm": "def_b", "side": "inside", "native_col": native_by_cbp.get((chrom, bp)),
                }

        al_markers: list[dict[str, Any]] = []
        hap_rows_list: list[np.ndarray] = []
        anc_is_a_list: list[int] = []
        is_flank_list: list[bool] = []
        arch_low_afr_list: list[bool] = []
        arch_lin_list: list[int] = []
        marker_detail: list[dict[str, Any]] = []

        for bp in sorted(by_bp):
            m = by_bp[bp]
            h_first = p3_map.get(bp)
            if h_first is None:
                continue
            a1, a2 = m["alleles"]
            eff_sign = int(m["eff_sign"])
            # 1 = Branch A-favored allele
            a_match = h_first if eff_sign > 0 else (1 - h_first).astype(np.int8)
            hcol = hist_by_cbp.get((chrom, bp, a1, a2))
            if hcol is None:
                hcol_rev = hist_by_cbp.get((chrom, bp, a2, a1))
            else:
                hcol_rev = None

            # Harmonize hcol allele orientation if reversed relative to (a1, a2)
            a1_is_anc, psrc = _epo_anc_for_first_allele(chrom, bp, a1, a2, hcol)
            if a1_is_anc < 0 and hcol_rev is not None:
                a2_is_anc, psrc_rev = _epo_anc_for_first_allele(chrom, bp, a2, a1, hcol_rev)
                if a2_is_anc >= 0:
                    a1_is_anc = 1 - a2_is_anc
                    psrc = psrc_rev

            # Convert a1_is_anc -> anc_is_a (1 if A-favored allele is ancestral, 0 if A-favored is derived)
            if a1_is_anc < 0:
                anc_is_a = -1
                p_afr_der = float("nan")
            else:
                # A-favored allele is a1 iff eff_sign > 0
                anc_is_a = a1_is_anc if eff_sign > 0 else (1 - a1_is_anc)
                der_vec = (h_first if a1_is_anc == 0 else (1 - h_first)).astype(np.int8)
                p_afr_der = float(der_vec[afr_mask].mean())

            # Archaic annotation (using exact allele orientation of hist_col)
            if hcol is not None:
                low_afr_arch, arch_lin, arch_det = _annotate_archaic_for_marker(
                    hcol, a1, a2, a1_is_anc, p_afr_der, arch_dosages, arch_idx
                )
            elif hcol_rev is not None and a1_is_anc >= 0:
                low_afr_arch, arch_lin, arch_det = _annotate_archaic_for_marker(
                    hcol_rev, a2, a1, 1 - a1_is_anc, p_afr_der, arch_dosages, arch_idx
                )
            else:
                low_afr_arch, arch_lin, arch_det = False, 0, {"shared_1240k": False}

            al_markers.append(m)
            hap_rows_list.append(a_match)
            anc_is_a_list.append(anc_is_a)
            is_flank_list.append(m["side"] != "inside")
            arch_low_afr_list.append(low_afr_arch)
            arch_lin_list.append(arch_lin)
            marker_detail.append({
                "bp": bp,
                "alleles": f"{a1}/{a2}",
                "arm": m["arm"],
                "side": m["side"],
                "eff_sign": eff_sign,
                "anc_is_a": anc_is_a,
                "pol_source": psrc,
                "archaic": arch_det,
            })

        hap_mat = np.stack(hap_rows_list, axis=0) if hap_rows_list else np.zeros((0, 2798), dtype=np.int8)
        al_bps = [m["bp"] for m in al_markers]
        anc_is_a_arr = np.asarray(anc_is_a_list, dtype=np.int8)
        is_flank_arr = np.asarray(is_flank_list, dtype=bool)
        f_a_all = hap_mat.mean(axis=0) if hap_mat.shape[0] > 0 else np.zeros(2798, dtype=np.float64)

        # ---- Defining masks on Phase 3 ----
        cm, c_na = _p3_mask(c_cols, c_fs)
        am, a_na = _p3_mask(a_cols, a_fs)
        bm, b_na = _p3_mask(b_cols, b_fs)
        na_m, _ = _p3_mask(a_cols, [1 - x for x in a_fs])
        nb_m, _ = _p3_mask(b_cols, [1 - x for x in b_fs])

        has_orig_masks = (cm is not None and am is not None and bm is not None and na_m is not None and nb_m is not None)
        if has_orig_masks:
            assert cm is not None and am is not None and bm is not None and na_m is not None and nb_m is not None
            orig_a_m = cm & am & nb_m
            orig_b_m = cm & bm & na_m
            orig_ab_m = cm & am & bm
            orig_c0_m = cm & na_m & nb_m
            orig_cnf_m = cm & (~am) & (~bm)
        else:
            orig_a_m = orig_b_m = orig_ab_m = orig_c0_m = orig_cnf_m = None

        # Polarity guard & branch mask selection
        if orig_a_m is not None and orig_b_m is not None and int(orig_a_m.sum()) >= 5 and int(orig_b_m.sum()) >= 5:
            defining_mode = "orig_strict_def"
            mask_a = orig_a_m
            mask_b = orig_b_m
            check(float(np.median(f_a_all[mask_a])) > float(np.median(f_a_all[mask_b])), f"Polarity inversion on {lid}")
            p3_ab_copies = int(orig_ab_m.sum()) if orig_ab_m is not None else None
            p3_c0_copies = int(orig_c0_m.sum()) if orig_c0_m is not None else None
            p3_cnf_copies = int(orig_cnf_m.sum()) if orig_cnf_m is not None else None
        else:
            m_a85 = f_a_all >= 0.85
            m_b85 = f_a_all <= 0.15
            if int(m_a85.sum()) >= 5 and int(m_b85.sum()) >= 5:
                defining_mode = "densified_intact_85"
                mask_a, mask_b = m_a85, m_b85
            else:
                m_a70 = f_a_all >= 0.70
                m_b30 = f_a_all <= 0.30
                if int(m_a70.sum()) >= 5 and int(m_b30.sum()) >= 5:
                    defining_mode = "densified_tail_70_30"
                    mask_a, mask_b = m_a70, m_b30
                else:
                    defining_mode = "densified_intact_85_sparse"
                    mask_a, mask_b = m_a85, m_b85
            p3_ab_copies = None
            p3_c0_copies = None
            p3_cnf_copies = None

        # ---- LAYER 2: Convergent Evolutionary Polarity ----
        polarity = score_evolutionary_polarity(
            hap_mat,
            anc_is_a_arr,
            is_flank_arr,
            mask_a,
            mask_b,
            hap_sps,
            donor_ids,
            archaic_der_low_afr=arch_low_afr_list,
            archaic_lineage=arch_lin_list,
            n_perm=1000,
            seed_label=f"evobio|{lid}",
        )
        # Also record strict TV-only archaic counts for transparency
        tv_arch_a = tv_arch_b = 0
        for j, md in enumerate(marker_detail):
            if md["archaic"].get("low_afr_archaic") and md["archaic"].get("is_tv"):
                pa = polarity["p_der_a"][j]
                pb = polarity["p_der_b"][j]
                if pa is not None and pb is not None:
                    if pa >= 0.50 and pb <= 0.15:
                        tv_arch_a += 1
                    elif pb >= 0.50 and pa <= 0.15:
                        tv_arch_b += 1
        polarity["n_arch_tv_only_a"] = tv_arch_a
        polarity["n_arch_tv_only_b"] = tv_arch_b

        # ---- LAYER 3: Living Haplotype Clusters & Intermediate Classification ----
        def _summarize_clusters(mask_h: np.ndarray, cls_label: str, *, max_k: int = 5, min_copies: int = 5, classify_inter: bool = False) -> list[dict[str, Any]]:
            idxs = np.flatnonzero(mask_h)
            if len(idxs) == 0 or hap_mat.shape[0] == 0:
                return []
            cnt = Counter(hap_mat[:, int(i)].tobytes() for i in idxs)
            out_cl = []
            for rank, (key, c) in enumerate(cnt.most_common(max_k), start=1):
                if rank > 1 and c < min_copies:
                    break
                if classify_inter and c < min_copies:
                    break
                vec = np.frombuffer(key, dtype=np.int8)
                hit_m = mask_h & (hap_mat == vec[:, None]).all(axis=0)
                spc = _sp_counts(hit_m, hap_sps)
                rec: dict[str, Any] = {
                    "rank": rank,
                    "class": cls_label,
                    "copies": int(c),
                    "f_a": round(float(vec.mean()), 4),
                    "superpops": spc,
                    "pattern": "".join("1" if int(v) == 1 else "0" for v in vec),
                }
                if classify_inter:
                    ic = classify_intermediate_haplotype(
                        vec, anc_is_a_arr, polarity["priv_a_indices"], polarity["priv_b_indices"],
                        polarity["trunk_indices"], al_bps,
                    )
                    rec["intermediate"] = ic
                else:
                    # Also report derived count on branch A/B clusters
                    der_v = np.where(anc_is_a_arr == 0, vec, np.where(anc_is_a_arr == 1, 1 - vec, -1))
                    rec["k_priv_a"] = int((der_v[polarity["priv_a_indices"]] == 1).sum()) if polarity["priv_a_indices"] else 0
                    rec["k_priv_b"] = int((der_v[polarity["priv_b_indices"]] == 1).sum()) if polarity["priv_b_indices"] else 0
                out_cl.append(rec)
                hap_rows.append([
                    lid, prim_id, f"{cls_label}_rank{rank}", int(c), rec["f_a"],
                    spc["EUR"], spc["SAS"], spc["EAS"], spc["AMR"], spc["AFR"],
                    rec["intermediate"]["classification"] if classify_inter else cls_label,
                    rec["intermediate"]["k_priv_a"] if classify_inter else rec["k_priv_a"],
                    rec["intermediate"]["k_priv_b"] if classify_inter else rec["k_priv_b"],
                    rec["pattern"],
                ])
            return out_cl

        clusters_a = _summarize_clusters(mask_a, "branch_a", max_k=4, min_copies=5, classify_inter=False)
        clusters_b = _summarize_clusters(mask_b, "branch_b", max_k=4, min_copies=5, classify_inter=False)

        # Intermediate pool: core-only / neither-full when aligned, else non-intact (0.15 < f_a < 0.85)
        if orig_cnf_m is not None and int(orig_cnf_m.sum()) > 0:
            inter_pool = orig_cnf_m
            inter_pool_label = "c_neither_full"
        else:
            inter_pool = (f_a_all > 0.15) & (f_a_all < 0.85)
            inter_pool_label = "inter_15_85"
        clusters_inter = _summarize_clusters(inter_pool, inter_pool_label, max_k=6, min_copies=5, classify_inter=True)

        # Special continuity check for 1-66002b23: classify the exact -6160 BCE forced ancient configuration!
        special_ancient_inter = None
        if lid == "comp_1_66002b23":
            # In br_66002b23: core (198351821, 198357721) + last 2 A markers (198457080, 198511122) = A,
            # first 6 A markers & both B markers = opposite! Match on Phase 3 among C+~B+last2A+~first6A.
            last2_bps = {198457080, 198511122}
            first6_bps = {198071724, 198210155, 198286105, 198360083, 198377600, 198417152}
            m_6160 = cm.copy() & nb_m.copy() if (cm is not None and nb_m is not None) else np.zeros(2798, dtype=bool)
            for col, req_a1 in zip(a_cols, a_fs, strict=True):
                bp_i = markers_info[col][1]
                arr = p3_map.get(bp_i)
                if arr is None:
                    continue
                if bp_i in last2_bps:
                    m_6160 &= (arr == req_a1)
                elif bp_i in first6_bps:
                    m_6160 &= (arr == (1 - req_a1))
            if int(m_6160.sum()) > 0:
                special_ancient_inter = _summarize_clusters(m_6160, "ancient_6160bce_form", max_k=3, min_copies=2, classify_inter=True)

        # ---- LAYER 4.1: Atlas Chronology & 101 Ancient Diploids & Stage C PO ----
        at_chron = _atlas_branch_chronology(
            draws_at_c,
            [at_col_to_r[c] for c in c_cols],
            [at_col_to_r[c] for c in a_cols],
            [at_col_to_r[c] for c in b_cols],
            c_fs, a_fs, b_fs, at_meta,
        )
        for cat_k in ("branch_a_attr", "branch_a_complete", "branch_b_attr", "branch_b_complete", "core_only_strict"):
            r = at_chron[cat_k]
            chron_rows.append([
                lid, prim_id, cat_k, r["n_components"], r["n_sites"], r["min_ce"], r["median_ce"], r["max_ce"],
                *[r["by_epoch"][ep] for ep in EPOCH_LABELS],
                *[r["by_macro_region"][rg] for rg in MACRO_REGIONS],
            ])

        dp_a = _diploid_check(z_dp, dp_people, c_cols + a_cols, c_fs + a_fs, anti_cols=b_cols, anti_first_states=b_fs)
        dp_b = _diploid_check(z_dp, dp_people, c_cols + b_cols, c_fs + b_fs, anti_cols=a_cols, anti_first_states=a_fs)
        dp_c0 = _diploid_check(z_dp, dp_people, c_cols + a_cols + b_cols, c_fs + [1 - x for x in a_fs] + [1 - x for x in b_fs])

        tx_row = stage_c_tx.get(prim_id)
        stage_c_summary = None
        if tx_row is not None:
            stage_c_summary = {
                "trio_tx_a": int(tx_row["trio_tx_a"]),
                "trio_tx_b": int(tx_row["trio_tx_b"]),
                "all_po_a": int(tx_row["all_po_a"]),
                "all_po_b": int(tx_row["all_po_b"]),
                "all_po_both": int(tx_row["all_po_both"]),
            }

        # ---- LAYER 4.2–4.5: Akbari Non-Reserve Compound-Het, Holocene Tests 4A/4B, & Calibrated Rescue 4C ----
        ak_block: dict[str, Any] = {"available": False}
        subclade_tests: list[dict[str, Any]] = []
        flank_tests: list[dict[str, Any]] = []
        null_subclade_inputs: list[dict[str, Any]] = []
        null_flank_inputs: list[dict[str, Any]] = []

        # Map defining cols to Akbari native_col (partial allowed if Stage B/E missed a site)
        c_nat = [(native_by_cbp.get((chrom, bp)), fs) for bp, fs in zip(c_bps, c_fs, strict=True)]
        a_nat = [(native_by_cbp.get((chrom, bp)), fs) for bp, fs in zip(a_bps, a_fs, strict=True)]
        b_nat = [(native_by_cbp.get((chrom, bp)), fs) for bp, fs in zip(b_bps, b_fs, strict=True)]
        c_nat = [(nc, fs) for nc, fs in c_nat if nc is not None]
        a_nat = [(nc, fs) for nc, fs in a_nat if nc is not None]
        b_nat = [(nc, fs) for nc, fs in b_nat if nc is not None]

        # Stage D native columns for this locus (exclude synthetic def_a/def_b placeholders)
        dens_only = [m for m in al_markers if m["arm"] in ("tv", "ti") and m.get("native_col") is not None]
        all_dens_nat = [m for m in item["branch_markers"] if m["arm"] in ("tv", "ti") and m.get("native_col") is not None]

        if c_nat and a_nat and b_nat:
            def_cols_nat = [x[0] for x in c_nat] + [x[0] for x in a_nat] + [x[0] for x in b_nat]
            def_fs_nat = [x[1] for x in c_nat] + [x[1] for x in a_nat] + [x[1] for x in b_nat]
            need_cols = sorted(set(def_cols_nat) | {m["native_col"] for m in all_dens_nat})
            c2r = {c: i for i, c in enumerate(need_cols)}
            mat_ak = _native_rows(s["native_geno"], ak_state["nonres_src_rows"], need_cols, ak_state["native_total_ind"])

            d_def_raw = mat_ak[[c2r[c] for c in def_cols_nat]]
            d_def_ori = np.where(d_def_raw < 0, -1, (d_def_raw == np.asarray(def_fs_nat, dtype=np.int8)[:, None]).astype(np.int8))
            mc_n, ma_n, mb_n = len(c_nat), len(a_nat), len(b_nat)
            b_st = mc_n + ma_n

            def_comp = (d_def_ori >= 0).all(axis=0)
            core_all = (d_def_ori[:mc_n] == 1).all(axis=0)
            a_all = (d_def_ori[mc_n:b_st] == 1).all(axis=0)
            a_zero = (d_def_ori[mc_n:b_st] == 0).all(axis=0)
            b_all = (d_def_ori[b_st:] == 1).all(axis=0)
            b_zero = (d_def_ori[b_st:] == 0).all(axis=0)

            m_a_ak = def_comp & core_all & a_all & b_zero
            m_b_ak = def_comp & core_all & b_all & a_zero
            m_c0_ak = def_comp & core_all & a_zero & b_zero
            m_ab_ak = def_comp & core_all & a_all & b_all

            test_m = ak_state["test_mask"]
            partial_m = ak_state["partial_mask"]
            comp_test = def_comp & test_m
            n_comp_test = int(comp_test.sum())
            obs_a_test = int((m_a_ak & test_m).sum())
            obs_b_test = int((m_b_ak & test_m).sum())
            obs_c0_test = int((m_c0_ak & test_m).sum())
            obs_ab_test = int((m_ab_ak & test_m).sum())

            q_a_eur = float((mask_a & eur_mask).sum()) / float(eur_mask.sum())
            q_b_eur = float((mask_b & eur_mask).sum()) / float(eur_mask.sum())
            comp_het = compound_het_pseudohaploid_baseline(
                n_comp_test, obs_ab_test, obs_c0_test, q_a_eur, q_b_eur, ma_n, mb_n
            )

            ak_block = {
                "available": True,
                "shared_def_counts": [mc_n, ma_n, mb_n],
                "n_complete_test_reps": n_comp_test,
                "obs_a_test": obs_a_test,
                "obs_b_test": obs_b_test,
                "obs_c_only_test": obs_c0_test,
                "obs_ab_test": obs_ab_test,
                "compound_het_baseline": comp_het,
            }

            # Stage D dense Holocene tests (Tests 4A, 4B, 4C) strictly on partial-UDG non-reserve captures
            if cohort == "primary_30" and len(dens_only) >= 5:
                # Build aligned dens_only matrix on Akbari (oriented 1 = Branch A-favored)
                d_al_rows = [c2r[m["native_col"]] for m in dens_only]
                d_al_signs = np.array([int(m["eff_sign"]) for m in dens_only], dtype=np.int8)
                d_al_raw = mat_ak[d_al_rows]
                d_al_ori = np.where(d_al_raw < 0, -1, np.where(d_al_signs[:, None] > 0, d_al_raw, 1 - d_al_raw)).astype(np.int8)

                # Corresponding Phase 3 rows for these exact dens_only markers
                al_bp_to_row = {bp: r for r, bp in enumerate(al_bps)}
                p3_sub_rows = [al_bp_to_row[m["bp"]] for m in dens_only]
                p3_dens_mat = hap_mat[p3_sub_rows]
                dens_is_flk = np.array([m["side"] != "inside" for m in dens_only], dtype=bool)

                # Test 4A: Holocene Sub-Clade Emergence on test-rep partial-UDG carriers
                for br_lbl, br_mask_p3, br_mask_ak in (("A", mask_a, m_a_ak), ("B", mask_b, m_b_ak)):
                    tpls = _major_templates(p3_dens_mat, br_mask_p3, min_frac=0.10, max_k=4)
                    tpls = [t for t in tpls if t["copies"] >= 10]
                    if len(tpls) < 2:
                        continue
                    # Find pairs differing at >= 3 aligned markers
                    tpl_map = {f"sub{t['rank']}": [t] for t in tpls}
                    cand_ix = np.flatnonzero(br_mask_ak & test_m & partial_m)
                    assigned_by_sub: dict[str, list[int]] = defaultdict(list)
                    for ii in cand_ix:
                        vec = d_al_ori[:, int(ii)]
                        obs = vec >= 0
                        if int(obs.sum()) < 5:
                            continue
                        w_cls, _ = _classify_multi_template(vec, obs, tpl_map)
                        if not w_cls.startswith("tied_"):
                            assigned_by_sub[w_cls].append(int(ii))

                    for ti_i in range(len(tpls)):
                        for ti_j in range(ti_i + 1, len(tpls)):
                            t0, t1 = tpls[ti_i], tpls[ti_j]
                            n_diff = int((t0["vec"] != t1["vec"]).sum())
                            if n_diff < 3:
                                continue
                            k0, k1 = f"sub{t0['rank']}", f"sub{t1['rank']}"
                            ix0, ix1 = assigned_by_sub[k0], assigned_by_sub[k1]
                            if len(ix0) < 10 or len(ix1) < 10:
                                continue
                            all_ix = ix0 + ix1
                            dates_sc = [ak_state["mean_ce"][i] for i in all_ix]
                            grp_sc = [False] * len(ix0) + [True] * len(ix1)
                            reg_sc = [ak_state["region"][i] for i in all_ix]
                            res_sc = stratified_subclade_date_test(
                                dates_sc, grp_sc, reg_sc, n_perm=2000, seed_label=f"sc|{lid}|{br_lbl}|{k0}|{k1}"
                            )
                            if res_sc.get("testable"):
                                rec_sc = {
                                    "locus_id": lid, "branch": br_lbl, "pair": f"rank{t0['rank']}_vs_rank{t1['rank']}",
                                    "n_diff_markers": n_diff,
                                    "p3_copies": [t0["copies"], t1["copies"]],
                                    **res_sc,
                                }
                                subclade_tests.append(rec_sc)
                                null_subclade_inputs.append({
                                    "key": f"{lid}|{br_lbl}|{k0}|{k1}",
                                    "indices": all_ix,
                                    "grp": grp_sc,
                                    "reg": reg_sc,
                                })

                # Test 4B: Holocene Flanking Breakdown (strictly interior-assigned test-rep partial-UDG carriers!)
                int_m = ~dens_is_flk
                flk_m = dens_is_flk
                if int(int_m.sum()) >= 5 and int(flk_m.sum()) >= 3:
                    cand_all = np.flatnonzero(test_m & partial_m)
                    d_int = d_al_ori[int_m][:, cand_all]
                    d_flk = d_al_ori[flk_m][:, cand_all]
                    int_obs = (d_int >= 0).sum(axis=0)
                    flk_obs = (d_flk >= 0).sum(axis=0)
                    int_sum = np.where(d_int >= 0, d_int, 0).sum(axis=0)
                    flk_sum = np.where(d_flk >= 0, d_flk, 0).sum(axis=0)
                    ok_cov = (int_obs >= 5) & (flk_obs >= 3)
                    f_int = np.where(ok_cov, int_sum / np.maximum(int_obs, 1), np.nan)
                    f_flk = np.where(ok_cov, flk_sum / np.maximum(flk_obs, 1), np.nan)

                    for br_lbl, sel_mask, is_b in (
                        ("A", ok_cov & (f_int >= 0.85), False),
                        ("B", ok_cov & (f_int <= 0.15), True),
                    ):
                        sel_pos = np.flatnonzero(sel_mask)
                        if len(sel_pos) < 20:
                            continue
                        orig_ix = [int(cand_all[p]) for p in sel_pos]
                        dates_fd = [ak_state["mean_ce"][i] for i in orig_ix]
                        if (max(dates_fd) - min(dates_fd)) < 1500.0:
                            continue
                        y_fd = [float(1.0 - f_flk[p]) if is_b else float(f_flk[p]) for p in sel_pos]
                        reg_fd = [ak_state["region"][i] for i in orig_ix]
                        res_fd = stratified_flank_decay_test(
                            dates_fd, y_fd, reg_fd, n_perm=2000, seed_label=f"fd|{lid}|{br_lbl}"
                        )
                        if res_fd.get("testable"):
                            flank_tests.append({
                                "locus_id": lid, "branch": br_lbl,
                                "n_int_markers": int(int_m.sum()), "n_flk_markers": int(flk_m.sum()),
                                **res_fd,
                            })
                            null_flank_inputs.append({
                                "key": f"{lid}|{br_lbl}",
                                "indices": orig_ix,
                                "y": y_fd,
                                "reg": reg_fd,
                            })

                # Test 4C: Calibrated Sparse Rescue (Role 0 fit, Role 1 tau, score defining-incomplete non-reserve partial-UDG)
                all_d_rows = [c2r[m["native_col"]] for m in all_dens_nat]
                all_d_signs = np.array([int(m["eff_sign"]) for m in all_dens_nat], dtype=np.int8)
                d_all_raw = mat_ak[all_d_rows]
                d_all_ori = np.where(d_all_raw < 0, -1, np.where(all_d_signs[:, None] > 0, d_all_raw, 1 - d_all_raw)).astype(np.int8)

                gt_y = np.full(len(ak_state["nonres_ids"]), -1, dtype=np.int8)
                gt_y[def_comp] = 2
                gt_y[m_a_ak] = 0
                gt_y[m_b_ak] = 1
                tr_ix = np.flatnonzero(ak_state["role0_eligible"] & (gt_y >= 0))
                ca_ix = np.flatnonzero(ak_state["role1_eligible"] & (gt_y >= 0))
                if len(tr_ix) >= 20 and int((gt_y[tr_ix] == 0).sum()) >= 5 and int((gt_y[tr_ix] == 1).sum()) >= 5 and len(ca_ix) >= 20:
                    fit = fit_branch_marker_probs(
                        d_all_ori[:, tr_ix[gt_y[tr_ix] == 0]],
                        d_all_ori[:, tr_ix[gt_y[tr_ix] == 1]],
                        d_all_ori[:, tr_ix[gt_y[tr_ix] == 2]],
                    )
                    ll_ca = raw_branch_logliks(d_all_ori[:, ca_ix], fit["p_a"], fit["p_b"], fit["p_n"])
                    tau = calibrate_ld_temperature(ll_ca, gt_y[ca_ix], fit["priors"])
                    ll_all = raw_branch_logliks(d_all_ori, fit["p_a"], fit["p_b"], fit["p_n"])
                    p_all = branch_posterior_from_ll(ll_all, fit["priors"], tau)

                    inc_p = np.flatnonzero((~def_comp) & partial_m)
                    def_a_comps = {ak_state["comp"][i] for i in np.flatnonzero(m_a_ak & partial_m)}
                    def_b_comps = {ak_state["comp"][i] for i in np.flatnonzero(m_b_ak & partial_m)}

                    def _rescue_tier(thr: float) -> dict[str, Any]:
                        ia = [int(i) for i in inc_p if float(p_all[0, i]) >= thr and float(p_all[1, i]) < thr]
                        ib = [int(i) for i in inc_p if float(p_all[1, i]) >= thr and float(p_all[0, i]) < thr]
                        ca_new = len({ak_state["comp"][i] for i in ia} - def_a_comps)
                        cb_new = len({ak_state["comp"][i] for i in ib} - def_b_comps)
                        # Strict partial-defining QC
                        qc_obs = qc_conc = qc_rival = 0
                        for ix_list, is_a in ((ia, True), (ib, False)):
                            for ii in ix_list:
                                cv = d_def_ori[:mc_n, ii]
                                av = d_def_ori[mc_n:b_st, ii]
                                bv = d_def_ori[b_st:, ii]
                                tv = av if is_a else bv
                                ov = bv if is_a else av
                                if (tv >= 0).any() or (ov >= 0).any():
                                    qc_obs += 1
                                    if (ov == 1).any():
                                        qc_rival += 1
                                    elif (tv == 0).any() or (cv == 0).any():
                                        pass
                                    else:
                                        qc_conc += 1
                        return {
                            "rescued_a": len(ia), "rescued_b": len(ib),
                            "new_comps_a": ca_new, "new_comps_b": cb_new,
                            "qc_obs": qc_obs, "qc_concordant": qc_conc, "qc_rival_hit": qc_rival,
                        }

                    ak_block["sparse_rescue"] = {
                        "tau": round(float(tau), 4),
                        "defining_comps_a": len(def_a_comps),
                        "defining_comps_b": len(def_b_comps),
                        "n_defining_incomplete_partial": int(len(inc_p)),
                        "p50": _rescue_tier(0.50),
                        "p80": _rescue_tier(0.80),
                    }

        tax_r = tax_by_loc.get(lid, {})
        out_loci[lid] = {
            "locus_id": lid,
            "cohort": cohort,
            "chrom": chrom,
            "start_bp": item["start_bp"],
            "end_bp": item["end_bp"],
            "primary_def_id": prim_id,
            "coldspot": bool(item["coldspot"]),
            "any_both": bool(item["any_both"]),
            "any_diploid_both": bool(item["any_diploid_both"]),
            "in_prev5": bool(item["in_prev5"]),
            "dense_ge20": bool(item["dense_ge20"]),
            "defining_mode": defining_mode,
            "tax_exact_any": bool(int(tax_r.get("tax_exact_any", 0))) if tax_r else (lid == "comp_20_61833610"),
            "tax_both_exact": bool(int(tax_r.get("tax_both_exact", 0))) if tax_r else (lid == "comp_20_61833610"),
            "core_polarity": {
                "n_core_markers": len(c_cols),
                "n_core_polarized": n_core_pol,
                "n_core_derived": n_core_der,
                "core_der_frac": core_der_frac,
            },
            "phase3_summary": {
                "a_copies": int(mask_a.sum()),
                "b_copies": int(mask_b.sum()),
                "ab_copies": p3_ab_copies,
                "c_strict_zero_copies": p3_c0_copies,
                "c_neither_full_copies": p3_cnf_copies,
                "a_superpops": _sp_counts(mask_a, hap_sps),
                "b_superpops": _sp_counts(mask_b, hap_sps),
                "c0_superpops": _sp_counts(orig_c0_m, hap_sps) if orig_c0_m is not None else None,
            },
            "polarity": {k: v for k, v in polarity.items() if not k.startswith("p_der_") and not k.endswith("_indices")},
            "top_clusters_a": clusters_a,
            "top_clusters_b": clusters_b,
            "recurring_intermediates": clusters_inter,
            "special_ancient_intermediate": special_ancient_inter,
            "atlas_chronology": at_chron,
            "ancient_diploid_101": {"branch_a": dp_a, "branch_b": dp_b, "core_only_strict": dp_c0},
            "stage_c_transmission": stage_c_summary,
            "akbari_nonreserve": ak_block,
            "holocene_subclade_tests": subclade_tests,
            "holocene_flank_tests": flank_tests,
            "_null_subclade_inputs": null_subclade_inputs,
            "_null_flank_inputs": null_flank_inputs,
        }
        out_detail[lid] = {
            "core_markers": core_pol_records,
            "aligned_markers": marker_detail,
            "polarity_vectors": {k: polarity[k] for k in ("priv_a_indices", "priv_b_indices", "trunk_indices", "p_der_a", "p_der_b", "p_der_bg", "p_der_afr")},
        }

    return {
        "chrom": chrom,
        "loci": out_loci,
        "detail": out_detail,
        "hap_rows": hap_rows,
        "chron_rows": chron_rows,
        "epo_val_sites": epo_val_sites,
    }


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(toolkit_versions() == VERSIONS, "Toolkit version mismatch")
    verify(HERE / "EVOLUTIONARY_BIOGRAPHIES_DESIGN.md", DESIGN_PIN)
    verify(args.myf_ledger, MYF_LEDGER_PIN)
    verify(args.partition, PARTITION_PIN)
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    verify(args.akbari_release_dir / "context/akbari/people.tsv", AKBARI_PEOPLE_PIN)
    verify(args.stage_c_pairs, STAGE_C_PAIRS_PIN)
    verify(args.epo_tar_bz2, EPO_TAR_PIN)

    # 1. Read cohort tables
    dens_loci = read_tsv(HERE / "branch_densification_loci.tsv")
    tax_by_loc = {r["locus_id"]: r for r in read_tsv(HERE / "family_taxonomy_loci.tsv")}
    stage_c_tx = {r["id"]: r for r in read_tsv(HERE / "akbari_branch_transmissions.tsv")}
    cfg_markers_chr1 = [r for r in read_tsv(HERE / "configuration_markers.tsv") if int(r["chrom"]) == 1 and r["status"] == "passed"]

    primary_rows = [r for r in dens_loci if int(r["any_both"]) == 1 or int(r["any_diploid_both"]) == 1]
    primary_rows.sort(key=lambda r: (int(r["chrom"]), int(r["start_bp"]), r["locus_id"]))
    check(len(primary_rows) == 30, f"Expected 30 primary Tier A loci, got {len(primary_rows)}")
    primary_lids = {r["locus_id"] for r in primary_rows}

    # 2. Load ledgers (MYF + Stage E + Stage D densification markers)
    with gzip.open(args.myf_ledger, "rt", encoding="utf-8") as f:
        myf = json.loads(f.read())
    t2b_map: dict[str, dict[str, Any]] = {}
    for dname in ("AB|real", "BA|real"):
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in myf[dname][tier]:
                t2b_map.setdefault(r["id"], r)

    with gzip.open(args.stage_e_ledger, "rt", encoding="utf-8") as f:
        se = json.loads(f.read())
    se_t2b = {r["id"]: r for fam in ("tier2b_clear", "tier2b_coldspot") for r in se["admitted_real"][fam]}

    raw_dens_by_loc: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with gzip.open(args.dens_markers, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["passed"] == "1" and r["non_palindromic"] == "1" and r["locus_id"] in primary_lids:
                al = r["alleles"].replace("/", "")
                raw_dens_by_loc[r["locus_id"]].append({
                    "bp": int(r["bp"]),
                    "alleles": (al[0], al[1]),
                    "sign": int(r["sign"]),
                    "def_id": r["def_id"],
                    "arm": r["arm"],
                    "side": r["side"],
                    "chrom": int(r["chrom"]),
                })

    # 3. Determine required chromosomes and load Atlas + marker maps + native maps strictly for those chroms
    need_chroms = sorted({int(r["chrom"]) for r in primary_rows} | {1, 20})
    need_chrom_bytes = {str(c).encode() for c in need_chroms}

    markers_info: dict[int, tuple[int, int, str, str]] = {}
    hist_by_cbp: dict[tuple[int, int, str, str], int] = {}
    with args.markers_snp.open("rb") as f:
        for col, line in enumerate(f):
            _, cs, _, bp, a1, a2 = line.split()
            if cs in need_chrom_bytes:
                ci, bpi = int(cs), int(bp)
                s1, s2 = a1.decode(), a2.decode()
                markers_info[col] = (ci, bpi, s1, s2)
                hist_by_cbp[(ci, bpi, s1, s2)] = col

    native_by_cbp: dict[tuple[int, int], int] = {}
    native_alleles_by_cbp: dict[tuple[int, int], tuple[str, str]] = {}
    with args.native_map.open("rb") as f:
        for nat_col, line in enumerate(f):
            _, cs, _, bp, a1, a2 = line.split()
            if cs in need_chrom_bytes:
                ci, bpi = int(cs), int(bp)
                native_by_cbp[(ci, bpi)] = nat_col
                native_alleles_by_cbp[(ci, bpi)] = (a1.decode(), a2.decode())

    # 4. Assemble exact locus specifications (30 primary + 2 continuity companions)
    # Harmonize secondary def signs to primary_def_id identically to family_taxonomy.py
    loci_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)

    def _def_allele_map(rec: dict[str, Any], minor_map: dict[int, int] | None = None) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
        return (
            {(int(c), int(s)) for c, s in zip(rec["ext_a_cols"], rec["ext_a_states"], strict=True)},
            {(int(c), int(s)) for c, s in zip(rec["ext_b_cols"], rec["ext_b_states"], strict=True)},
        )

    for row in primary_rows:
        lid = row["locus_id"]
        ch = int(row["chrom"])
        tax_r = tax_by_loc[lid]
        prim_id = tax_r["primary_def_id"]
        prim_def = t2b_map[prim_id]
        pa_set, pb_set = _def_allele_map(prim_def)

        # Harmonize any secondary def_id present in raw_dens_by_loc[lid]
        sec_orient: dict[str, int | None] = {prim_id: 1}
        for m in raw_dens_by_loc[lid]:
            did = m["def_id"]
            if did in sec_orient:
                continue
            d_rec = t2b_map.get(did)
            if d_rec is None:
                sec_orient[did] = None
                continue
            sa, sb = _def_allele_map(d_rec)
            same_sc = len(sa & pa_set) + len(sb & pb_set)
            flip_sc = len(sa & pb_set) + len(sb & pa_set)
            sec_orient[did] = 1 if same_sc > flip_sc else (-1 if flip_sc > same_sc else None)

        dedup_m: dict[int, dict[str, Any]] = {}
        for m in raw_dens_by_loc[lid]:
            ori = sec_orient.get(m["def_id"])
            if ori is None:
                continue
            bp = m["bp"]
            if bp in dedup_m and m["def_id"] != prim_id:
                continue
            dedup_m[bp] = {
                "bp": bp,
                "alleles": m["alleles"],
                "eff_sign": int(m["sign"]) * ori,
                "arm": m["arm"],
                "side": m["side"],
                "native_col": native_by_cbp.get((ch, bp)),
            }

        loci_by_chrom[ch].append({
            "locus_id": lid,
            "cohort": "primary_30",
            "chrom": ch,
            "start_bp": int(row["start_bp"]),
            "end_bp": int(row["end_bp"]),
            "coldspot": int(row["any_coldspot"]) == 1,
            "any_both": int(row["any_both"]) == 1,
            "any_diploid_both": int(row["any_diploid_both"]) == 1,
            "in_prev5": int(row["in_prev5"]) == 1,
            "dense_ge20": int(tax_r["p3_aligned_markers"]) >= 20,
            "prim_def": prim_def,
            "all_def_cols": [int(c) for c in prim_def["core_cols"] + prim_def["ext_a_cols"] + prim_def["ext_b_cols"]],
            "branch_markers": [dedup_m[bp] for bp in sorted(dedup_m)],
        })

    # Continuity Companion 1: 1-66002b23 (`chr1:198.07-198.54 Mb`, 26 native / 19 extended shared markers)
    br_6600 = t2b_map["br_66002b236f45fdd15809"]
    pa_6600, pb_6600 = _def_allele_map(br_6600)
    c6600_branch_m: list[dict[str, Any]] = []
    # Add all passed chr1 configuration_markers.tsv sites, aligned to br_66002b23's A/B polarity
    for mr in cfg_markers_chr1:
        bp = int(mr["bp"])
        al_str = mr["alleles"].strip()
        al = (al_str[0], al_str[1]) if len(al_str) == 2 else native_alleles_by_cbp.get((1, bp))
        if al is None:
            continue
        did = mr["definition"]
        ori = 1
        if did != "br_66002b236f45fdd15809" and did in t2b_map:
            sa, sb = _def_allele_map(t2b_map[did])
            same_sc = len(sa & pa_6600) + len(sb & pb_6600)
            flip_sc = len(sa & pb_6600) + len(sb & pa_6600)
            ori = 1 if same_sc >= flip_sc else -1
        fav = mr["first_favors"].strip()
        if fav not in ("A", "B"):
            continue
        c6600_branch_m.append({
            "bp": bp,
            "alleles": al,
            "eff_sign": (1 if fav == "A" else -1) * ori,
            "arm": "cfg_tv",
            "side": mr["side"].strip(),
            "native_col": native_by_cbp.get((1, bp)),
        })
    loci_by_chrom[1].append({
        "locus_id": "comp_1_66002b23",
        "cohort": "companions_2",
        "chrom": 1,
        "start_bp": 198071724,
        "end_bp": 198544313,
        "coldspot": False,
        "any_both": False,
        "any_diploid_both": True,
        "in_prev5": True,
        "dense_ge20": False,
        "prim_def": br_6600,
        "all_def_cols": [int(c) for c in br_6600["core_cols"] + br_6600["ext_a_cols"] + br_6600["ext_b_cols"]],
        "branch_markers": c6600_branch_m,
    })

    # Continuity Companion 2: 20-3f91f318 / 20-61833610 (Stage E unified flagship)
    br_3f91 = se_t2b["br_3f91f3185df9a7d1774c"]
    loci_by_chrom[20].append({
        "locus_id": "comp_20_61833610",
        "cohort": "companions_2",
        "chrom": 20,
        "start_bp": 9074304,
        "end_bp": 9576620,
        "coldspot": False,
        "any_both": False,
        "any_diploid_both": False,
        "in_prev5": False,
        "dense_ge20": False,
        "prim_def": br_3f91,
        "all_def_cols": [int(c) for c in br_3f91["core_cols"] + br_3f91["ext_a_cols"] + br_3f91["ext_b_cols"]],
        "branch_markers": [],
    })

    # 5. Extract Ensembl GRCh37 e71 EPO bases at all queried coordinates across our 32 loci
    sites_by_chrom: dict[int, list[tuple[int, str, str]]] = defaultdict(list)
    seen_cb: set[tuple[int, int]] = set()
    for ch, items in loci_by_chrom.items():
        for it in items:
            for col in it["all_def_cols"]:
                _, bp, a1, a2 = markers_info[col]
                if (ch, bp) not in seen_cb:
                    seen_cb.add((ch, bp))
                    sites_by_chrom[ch].append((bp, a1, a2))
            for m in it["branch_markers"]:
                bp = m["bp"]
                if (ch, bp) not in seen_cb:
                    seen_cb.add((ch, bp))
                    sites_by_chrom[ch].append((bp, m["alleles"][0], m["alleles"][1]))

    epo_bases = _extract_epo_for_sites(args.epo_tar_bz2, sites_by_chrom, args.epo_subset_cache)

    # 6. Load archaic_panel.npz (pinned AADR 2M archaics + Chimp/Gorilla)
    with np.load(args.archaic_panel, allow_pickle=False) as z_arch:
        arch_names = [str(x) for x in z_arch["names"].tolist()]
        arch_dosages = z_arch["dosages"]
    arch_idx = {n: i for i, n in enumerate(arch_names)}
    for req_n in (*PRIMARY_NEAN, *PRIMARY_DEN, "Chimp.REF", "Gorilla.REF"):
        check(req_n in arch_idx, f"Missing {req_n} in archaic_panel.npz")

    # 7. Load 45-panel Atlas cohort, reference minor_draw, Phase 3 donors, diploids, and non-reserve Akbari
    _, clean_donors = phase3.donors(args.phase_root, args.phase_manifest, genomes=True)
    superpop_by_sample = {r["sample"]: r["super_pop"] for r in read_tsv(args.phase_root / "population.tsv")}

    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    ref_rows = np.array([data.cohort.members[i].panel_row for i in data.cohort.reference], dtype=np.int64)
    minor_by_col: dict[int, int] = {}
    for ch in need_chroms:
        for v in reference_markers(data.packed, ref_rows, data.tv[ch], data.positions, data.regions):
            minor_by_col[int(v.col)] = int(v.minor_draw)

    cat_idx, fit_idx = representatives(data.cohort, args.release_dir)
    at_members = [data.cohort.members[i] for i in np.r_[cat_idx, fit_idx]]
    at_rows = np.array([m.panel_row for m in at_members], dtype=np.int64)

    def _safe_ce(m: Any) -> float:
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
            "macro_region": MACRO_REGIONS[m.region(prefer_registry=True)],
            "mean_ce": _safe_ce(m),
        }
        for m in at_members
    ]

    dp_manifest = json.loads(args.diploid_manifest.read_text(encoding="utf-8"))
    dp_people = dp_manifest["people"]

    # Akbari non-reserve cohort (strictly 0 reserve!)
    part_map = {r["assay"]: (r["component"], r["role"]) for r in read_tsv(args.partition)}
    ak_people = {r["genetic_id"]: r for r in read_tsv(args.akbari_release_dir / "context/akbari/people.tsv")}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs/capture.tsv")}
    native_ind_ids = [line.split()[0] for line in args.native_map.with_suffix(".ind").read_text(encoding="utf-8").splitlines()]
    native_total_ind = len(native_ind_ids)
    native_ind_row = {k: int(r["source_row"]) - 1 for k, r in capture.items()}
    check(all(native_ind_ids[row] == capture[k]["genetic_id"] for k, row in native_ind_row.items()), "Native ind mismatch")

    eval_kin_comps: set[str] = set()
    with gzip.open(args.stage_c_pairs, "rt", encoding="utf-8") as gz:
        for r in csv.DictReader(gz, delimiter="\t"):
            check(part_map[r["a"]][1] != "reserve" and part_map[r["b"]][1] != "reserve", "Reserve in Stage C pairs")
            if r["class"] in ("PO", "FS"):
                eval_kin_comps.add(part_map[r["a"]][0])
                eval_kin_comps.add(part_map[r["b"]][0])

    nonres_ids = sorted(g for g, (_, role) in part_map.items() if role != "reserve" and g in native_ind_row and g in ak_people)
    check(all(part_map[g][1] != "reserve" for g in nonres_ids), "Reserve leaked into nonres_ids")

    test_mask = np.array([part_map[g][1] == "test" for g in nonres_ids], dtype=bool)
    partial_mask = np.array([ak_people[g]["udg"] == "partial" and ak_people[g]["tv_only_guard"] == "0" for g in nonres_ids], dtype=bool)
    role0_elig = np.array([
        partial_mask[i] and test_mask[i] and part_map[g][0] not in eval_kin_comps and ak_lib.role("akbari", part_map[g][0]) == 0
        for i, g in enumerate(nonres_ids)
    ], dtype=bool)
    role1_elig = np.array([
        partial_mask[i] and test_mask[i] and part_map[g][0] not in eval_kin_comps and ak_lib.role("akbari", part_map[g][0]) == 1
        for i, g in enumerate(nonres_ids)
    ], dtype=bool)

    ak_state = {
        "nonres_ids": nonres_ids,
        "nonres_src_rows": [native_ind_row[g] for g in nonres_ids],
        "native_total_ind": native_total_ind,
        "test_mask": test_mask,
        "partial_mask": partial_mask,
        "role0_eligible": role0_elig,
        "role1_eligible": role1_elig,
        "comp": [part_map[g][0] for g in nonres_ids],
        "region": [ak_people[g]["region"] for g in nonres_ids],
        "mean_ce": [float(ak_people[g]["mean_ce"]) for g in nonres_ids],
    }

    _SHARED.clear()
    _SHARED.update({
        "loci_by_chrom": loci_by_chrom,
        "markers_info": markers_info,
        "minor_by_col": minor_by_col,
        "epo_bases": epo_bases,
        "arch_dosages": arch_dosages,
        "arch_idx": arch_idx,
        "hist_by_cbp": hist_by_cbp,
        "native_by_cbp": native_by_cbp,
        "at_meta": at_meta,
        "at_rows": at_rows,
        "packed": data.packed,
        "dp_people": dp_people,
        "diploid_dir": args.diploid_dir,
        "phase_root": args.phase_root,
        "clean_donors": clean_donors,
        "superpop_by_sample": superpop_by_sample,
        "native_geno": args.native_map.with_suffix(".geno"),
        "ak_state": ak_state,
        "stage_c_tx": stage_c_tx,
        "tax_by_loc": tax_by_loc,
    })

    # 8. Execute parallel across chromosomes (fork) + serial in-process determinism check on chr21 & chr22
    workers = max(1, min(args.workers, len(need_chroms)))
    if workers > 1:
        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
            results_by_c = {res["chrom"]: res for res in ex.map(_score_chrom, need_chroms)}
    else:
        results_by_c = {ch: _score_chrom(ch) for ch in need_chroms}

    serial_det: dict[str, Any] = {}
    for sch in (21, 22):
        if sch in results_by_c:
            ser = _score_chrom(sch)
            d_par = sha256(canonical(results_by_c[sch])).hexdigest()
            d_ser = sha256(canonical(ser)).hexdigest()
            check(d_par == d_ser, f"Serial determinism mismatch on chr{sch}: {d_par} != {d_ser}")
            serial_det[f"chr{sch}"] = {"sha256": d_ser, "byte_identical": True}

    # 9. Validate EPO vs Chimp==Gorilla gate across all queried 1240K TVs
    all_val_by_col: dict[int, tuple[int, int]] = {}
    for ch in need_chroms:
        for hcol, t1, t2 in results_by_c[ch]["epo_val_sites"]:
            all_val_by_col[hcol] = (t1, t2)
    t1_arr = np.array([v[0] for v in all_val_by_col.values()], dtype=np.int8)
    t2_arr = np.array([v[1] for v in all_val_by_col.values()], dtype=np.int8)
    _, _, epo_gate_stats = validate_tier2_ancestral(t1_arr, t2_arr, min_concordance=0.99)

    # 10. Aggregate loci, apply global Holm correction to Holocene Tests 4A & 4B, and run 5 shuffled null replays
    all_loci: dict[str, dict[str, Any]] = {}
    all_detail: dict[str, Any] = {}
    all_hap_rows: list[list[Any]] = []
    all_chron_rows: list[list[Any]] = []
    all_sc_tests: list[dict[str, Any]] = []
    all_fd_tests: list[dict[str, Any]] = []
    all_null_sc: list[dict[str, Any]] = []
    all_null_fd: list[dict[str, Any]] = []

    for ch in need_chroms:
        rc = results_by_c[ch]
        all_hap_rows.extend(rc["hap_rows"])
        all_chron_rows.extend(rc["chron_rows"])
        for lid in sorted(rc["loci"]):
            loc = rc["loci"][lid]
            all_null_sc.extend(loc.pop("_null_subclade_inputs"))
            all_null_fd.extend(loc.pop("_null_flank_inputs"))
            all_sc_tests.extend(loc["holocene_subclade_tests"])
            all_fd_tests.extend(loc["holocene_flank_tests"])
            all_loci[lid] = loc
            all_detail[lid] = rc["detail"][lid]

    # Holm adjustment across all testable Holocene sub-clade tests (4A) and flank-decay tests (4B)
    sc_holm = holm_adjust([t["perm_p_two_sided"] for t in all_sc_tests])
    for t, q in zip(all_sc_tests, sc_holm, strict=True):
        t["holm_p"] = round(float(q), 6)
        t["holm_pass"] = bool(q <= 0.05)

    fd_holm = holm_adjust([t["perm_p_one_sided_decay"] for t in all_fd_tests])
    for t, q in zip(all_fd_tests, fd_holm, strict=True):
        t["holm_p"] = round(float(q), 6)
        t["holm_pass"] = bool(q <= 0.05)

    # 5 full-cohort within-region date-permuted null replays for Tests 4A & 4B
    null_sc_passes: list[int] = []
    null_fd_passes: list[int] = []
    reg_to_indices: dict[str, list[int]] = defaultdict(list)
    for i, r in enumerate(ak_state["region"]):
        reg_to_indices[r].append(i)

    for rep in range(N_NULL_REPLAYS):
        rng_n = np.random.default_rng(deterministic_seed(f"evobio-holocene-null|{rep}"))
        perm_ce = list(ak_state["mean_ce"])
        for r, ixs in sorted(reg_to_indices.items()):
            vals = [ak_state["mean_ce"][i] for i in ixs]
            pvals = rng_n.permutation(vals)
            for i, pv in zip(ixs, pvals, strict=True):
                perm_ce[i] = float(pv)

        p_sc_rep = []
        for item_n in all_null_sc:
            d_n = [perm_ce[i] for i in item_n["indices"]]
            res_n = stratified_subclade_date_test(
                d_n, item_n["grp"], item_n["reg"], n_perm=500, seed_label=f"null-sc|{rep}|{item_n['key']}"
            )
            p_sc_rep.append(res_n["perm_p_two_sided"] if res_n.get("testable") else 1.0)
        null_sc_passes.append(sum(1 for q in holm_adjust(p_sc_rep) if q <= 0.05))

        p_fd_rep = []
        for item_n in all_null_fd:
            d_n = [perm_ce[i] for i in item_n["indices"]]
            res_n = stratified_flank_decay_test(
                d_n, item_n["y"], item_n["reg"], n_perm=500, seed_label=f"null-fd|{rep}|{item_n['key']}"
            )
            p_fd_rep.append(res_n["perm_p_one_sided_decay"] if res_n.get("testable") else 1.0)
        null_fd_passes.append(sum(1 for q in holm_adjust(p_fd_rep) if q <= 0.05))

    # 11. Layer 5: Synthesize deterministic closure records & summary TSV rows
    ordered_lids = [r["locus_id"] for r in primary_rows] + ["comp_1_66002b23", "comp_20_61833610"]
    summary_rows: list[list[Any]] = []

    for lid in ordered_lids:
        loc = all_loci[lid]
        sc_pass = any(t["holm_pass"] for t in loc["holocene_subclade_tests"])
        fd_pass = any(t["holm_pass"] for t in loc["holocene_flank_tests"])
        inter_for_closure = [x["intermediate"] for x in loc["recurring_intermediates"] if "intermediate" in x]
        if loc.get("special_ancient_intermediate"):
            inter_for_closure.extend(x["intermediate"] for x in loc["special_ancient_intermediate"] if "intermediate" in x)

        closure = synthesize_family_closure(
            locus_id=lid,
            primary_def_id=loc["primary_def_id"],
            diploid_a_certain=loc["ancient_diploid_101"]["branch_a"]["certain_rival_excluded"],
            diploid_b_certain=loc["ancient_diploid_101"]["branch_b"]["certain_rival_excluded"],
            diploid_a_earliest_ce=loc["ancient_diploid_101"]["branch_a"]["earliest_rival_excluded_ce"],
            diploid_b_earliest_ce=loc["ancient_diploid_101"]["branch_b"]["earliest_rival_excluded_ce"],
            atlas_a_complete_min_ce=loc["atlas_chronology"]["branch_a_complete"]["min_ce"],
            atlas_b_complete_min_ce=loc["atlas_chronology"]["branch_b_complete"]["min_ce"],
            atlas_a_attr_min_ce=loc["atlas_chronology"]["branch_a_attr"]["min_ce"],
            atlas_b_attr_min_ce=loc["atlas_chronology"]["branch_b_attr"]["min_ce"],
            p3_a_copies=loc["phase3_summary"]["a_copies"],
            p3_b_copies=loc["phase3_summary"]["b_copies"],
            p3_ab_copies=loc["phase3_summary"]["ab_copies"],
            tax_exact_any=loc["tax_exact_any"],
            tax_both_exact=loc["tax_both_exact"],
            core_der_frac=loc["core_polarity"]["core_der_frac"],
            polarity=loc["polarity"],
            intermediates=inter_for_closure,
            compound_het=loc["akbari_nonreserve"].get("compound_het_baseline"),
            holocene_subclade_holm_pass=sc_pass,
            holocene_decay_holm_pass=fd_pass,
        )
        loc["closure"] = closure

        pol = loc["polarity"]
        dp_a = loc["ancient_diploid_101"]["branch_a"]
        dp_b = loc["ancient_diploid_101"]["branch_b"]
        inter_counts = Counter(x["classification"] for x in inter_for_closure)
        inter_str = ";".join(f"{k}:{v}" for k, v in sorted(inter_counts.items())) if inter_counts else "none"
        summary_rows.append([
            loc["cohort"], lid, loc["primary_def_id"], loc["chrom"], loc["start_bp"], loc["end_bp"],
            int(loc["coldspot"]), int(loc["any_both"]), int(loc["any_diploid_both"]), int(loc["dense_ge20"]),
            loc["defining_mode"], pol["n_aligned"], pol["n_polarized"],
            loc["core_polarity"]["core_der_frac"],
            pol["n_priv_der_a"], pol["n_priv_der_b"], pol["n_shared_der_trunk"],
            pol["delta_der_diff"], pol["pi_a"], pol["pi_b"], pol["pi_perm_p"],
            pol["top1_share_a"], pol["top1_share_b"],
            pol["afr_share_a"], pol["afr_share_b"], pol["afr_fisher_p"],
            pol["n_arch_der_low_afr_a"], pol["n_arch_der_low_afr_b"], pol["archaic_status"],
            pol["split_topology"], pol["age_polarity"],
            dp_a["certain_all"], dp_a["certain_rival_excluded"], dp_a["earliest_rival_excluded_ce"],
            dp_b["certain_all"], dp_b["certain_rival_excluded"], dp_b["earliest_rival_excluded_ce"],
            loc["atlas_chronology"]["branch_a_attr"]["min_ce"],
            loc["atlas_chronology"]["branch_b_attr"]["min_ce"],
            loc["phase3_summary"]["a_copies"], loc["phase3_summary"]["b_copies"],
            loc["phase3_summary"]["ab_copies"], loc["phase3_summary"]["c_strict_zero_copies"],
            inter_str,
            int(sc_pass), int(fd_pass),
            closure["n_closed_core_questions"], int(closure["reserve_candidate"]),
        ])

    # 12. Cohort-level tallies (primary_30, dense_ge20_26, companions_2)
    def _tally_cohort(lids_sub: list[str]) -> dict[str, Any]:
        sub = [all_loci[lid] for lid in lids_sub]
        return {
            "n_loci": len(sub),
            "split_topology": dict(sorted(Counter(x["polarity"]["split_topology"] for x in sub).items())),
            "age_polarity": dict(sorted(Counter(x["polarity"]["age_polarity"] for x in sub).items())),
            "archaic_status": dict(sorted(Counter(x["polarity"]["archaic_status"] for x in sub).items())),
            "core_derived_trunk_ge50": sum(1 for x in sub if (x["core_polarity"]["core_der_frac"] or 0.0) >= 0.50),
            "core_ancestral_bg_lt50": sum(1 for x in sub if x["core_polarity"]["core_der_frac"] is not None and x["core_polarity"]["core_der_frac"] < 0.50),
            "both_diploid_certain": sum(1 for x in sub if x["ancient_diploid_101"]["branch_a"]["certain_all"] >= 1 and x["ancient_diploid_101"]["branch_b"]["certain_all"] >= 1),
            "both_diploid_rival_excluded": sum(1 for x in sub if x["ancient_diploid_101"]["branch_a"]["certain_rival_excluded"] >= 1 and x["ancient_diploid_101"]["branch_b"]["certain_rival_excluded"] >= 1),
            "intermediate_classes": dict(sorted(Counter(
                it["intermediate"]["classification"] for x in sub for it in x["recurring_intermediates"] if "intermediate" in it
            ).items())),
            "holocene_subclade_holm_pass_loci": sum(1 for x in sub if any(t["holm_pass"] for t in x["holocene_subclade_tests"])),
            "holocene_flank_decay_holm_pass_loci": sum(1 for x in sub if any(t["holm_pass"] for t in x["holocene_flank_tests"])),
            "reserve_candidate_loci": [x["locus_id"] for x in sub if x["closure"]["reserve_candidate"]],
            "closed_dimensions_counts": {
                dim: dict(sorted(Counter(x["closure"]["closed_dimensions"][dim] for x in sub).items()))
                for dim in ("physical_antiquity", "catalog_unification", "archaic_origin", "branch_topology", "age_polarity", "intermediate_resolution", "holocene_dynamics")
            },
        }

    p30_lids = [r["locus_id"] for r in primary_rows]
    g26_lids = [lid for lid in p30_lids if all_loci[lid]["dense_ge20"]]
    c2_lids = ["comp_1_66002b23", "comp_20_61833610"]

    # 13. Write outputs (compact TSVs, compact JSON, compressed detail archive)
    args.out.mkdir(parents=True, exist_ok=True)
    args.archive_dir.mkdir(parents=True, exist_ok=True)

    sum_tsv = args.out / "evolutionary_biographies_summary.tsv"
    with sum_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "cohort", "locus_id", "primary_def_id", "chrom", "start_bp", "end_bp",
            "coldspot", "any_both", "any_diploid_both", "dense_ge20",
            "defining_mode", "n_aligned", "n_polarized", "core_der_frac",
            "n_priv_der_a", "n_priv_der_b", "n_shared_der_trunk",
            "delta_der_diff", "pi_a", "pi_b", "pi_perm_p",
            "top1_share_a", "top1_share_b",
            "afr_share_a", "afr_share_b", "afr_fisher_p",
            "n_arch_a", "n_arch_b", "archaic_status",
            "split_topology", "age_polarity",
            "dp_a_certain", "dp_a_rival_excl", "dp_a_rx_min_ce", "dp_b_certain", "dp_b_rival_excl", "dp_b_rx_min_ce",
            "atlas_a_min_ce", "atlas_b_min_ce",
            "p3_a", "p3_b", "p3_ab", "p3_c_strict_zero",
            "intermediate_classes", "holocene_sc_pass", "holocene_fd_pass",
            "n_closed_dims", "reserve_candidate",
        ])
        for r in summary_rows:
            w.writerow(["" if x is None else x for x in r])

    hap_tsv = args.out / "evolutionary_biographies_haplotypes.tsv"
    with hap_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "locus_id", "primary_def_id", "haplotype", "copies_2798", "f_a",
            "EUR", "SAS", "EAS", "AMR", "AFR", "classification", "k_priv_a", "k_priv_b", "pattern",
        ])
        for r in sorted(all_hap_rows, key=lambda x: (ordered_lids.index(x[0]), x[2])):
            w.writerow(r)

    chron_tsv = args.out / "evolutionary_biographies_chronology.tsv"
    with chron_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "locus_id", "primary_def_id", "category", "n_components", "n_sites", "min_ce", "median_ce", "max_ce",
            *EPOCH_LABELS, *MACRO_REGIONS,
        ])
        for r in sorted(all_chron_rows, key=lambda x: (ordered_lids.index(x[0]), x[2])):
            w.writerow(["" if x is None else x for x in r])

    detail_gz = args.archive_dir / "evolutionary_biographies_detail.json.gz"
    detail_bytes = canonical({"design_sha256": DESIGN_PIN, "reserve_spent": 0, "loci_detail": all_detail}) + b"\n"
    with detail_gz.open("wb") as raw_f, gzip.GzipFile(filename="", mode="wb", fileobj=raw_f, mtime=0) as gz:
        gz.write(detail_bytes)

    summary = {
        "design_sha256": DESIGN_PIN,
        "inputs": {
            "catalog": catalog_pins(),
            "myf_ledger_sha256": MYF_LEDGER_PIN,
            "stage_e_ledger_sha256": file_sha256(args.stage_e_ledger),
            "dens_markers_sha256": file_sha256(args.dens_markers),
            "partition_sha256": PARTITION_PIN,
            "native_map_sha256": NATIVE_MAP_PIN,
            "intake_sha256": INTAKE_PIN,
            "akbari_people_sha256": AKBARI_PEOPLE_PIN,
            "stage_c_pairs_sha256": STAGE_C_PAIRS_PIN,
            "epo_tar_sha256": EPO_TAR_PIN,
            "archaic_panel_sha256": file_sha256(args.archaic_panel),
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
        "epo_vs_ape_gate": epo_gate_stats,
        "serial_determinism": serial_det,
        "holocene_controls": {
            "n_subclade_tests": len(all_sc_tests),
            "n_subclade_holm_pass": sum(1 for t in all_sc_tests if t["holm_pass"]),
            "null_subclade_holm_passes_5replays": null_sc_passes,
            "n_flank_decay_tests": len(all_fd_tests),
            "n_flank_decay_holm_pass": sum(1 for t in all_fd_tests if t["holm_pass"]),
            "null_flank_decay_holm_passes_5replays": null_fd_passes,
        },
        "cohort_summaries": {
            "primary_30": _tally_cohort(p30_lids),
            "dense_ge20_26": _tally_cohort(g26_lids),
            "companions_2": _tally_cohort(c2_lids),
        },
        "loci": {lid: all_loci[lid] for lid in ordered_lids},
        "archive": {
            "summary_tsv": {"bytes": sum_tsv.stat().st_size, "sha256": file_sha256(sum_tsv), "rows": len(summary_rows)},
            "haplotypes_tsv": {"bytes": hap_tsv.stat().st_size, "sha256": file_sha256(hap_tsv), "rows": len(all_hap_rows)},
            "chronology_tsv": {"bytes": chron_tsv.stat().st_size, "sha256": file_sha256(chron_tsv), "rows": len(all_chron_rows)},
            "detail_json_gz": {"bytes": detail_gz.stat().st_size, "sha256": file_sha256(detail_gz)},
        },
        "runtime_s": round(time.monotonic() - started, 2),
    }
    (args.out / "evolutionary_biographies.json").write_bytes(canonical(summary) + b"\n")
    print(
        f"Evolutionary biographies done in {summary['runtime_s']}s | primary_30={len(p30_lids)}, companions_2={len(c2_lids)} | "
        f"EPO conc={epo_gate_stats['concordance']} ({epo_gate_stats['n_agree']}/{epo_gate_stats['n_overlap']}) | "
        f"sc_pass={summary['holocene_controls']['n_subclade_holm_pass']}/{len(all_sc_tests)} | "
        f"fd_pass={summary['holocene_controls']['n_flank_decay_holm_pass']}/{len(all_fd_tests)} | reserve_spent=0",
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "release-dir", "panel-dir", "markers-snp", "akbari-release-dir",
        "source", "native-map", "partition", "stage-c-pairs",
        "myf-ledger", "stage-e-ledger", "dens-markers",
        "diploid-dir", "diploid-manifest", "phase-root", "phase-manifest",
        "epo-tar-bz2", "archaic-panel", "out", "archive-dir",
    ):
        ap.add_argument("--" + name, required=True, type=Path)
    ap.add_argument("--epo-subset-cache", type=Path, default=None)
    ap.add_argument("--workers", type=int, default=8)
    run(ap.parse_args())
