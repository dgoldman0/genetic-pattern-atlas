"""Historical biographies for all 200 near-clonal (`mini-Y`) trough families + wide-catalog cohesion backfill.

Implements `audits/MINI_Y_TROUGH_BIOGRAPHIES_DESIGN.md` strictly at `reserve_spent = 0`:
- Module 1: Across all `200` HWE-clean `mini-Y` near-limit branched families from
  `work/archives/mini-y-trough-search/mini_y_trough_detail.json.gz`, runs:
  (1) Prehistoric spatiotemporal trajectories and permutation-controlled divergence tests
      (`2,000` within-epoch geographic permutations; `2,000` within-region temporal
      permutations + `5` global within-region date-shuffled null replays, globally
      Holm-adjusted `<= 0.05`) across `4,204` unrelated `partial`-UDG non-reserve Akbari
      `test` captures (and across `8,586` site-dated 45-panel Atlas family components where
      shared defining transversions align).
  (2) Stage C non-reserve nuclear-trio (`36`) and first-degree (`382` PO, `471` FS)
      Mendelian co-segregation audit (`0` reserve pairs).
  (3) `101`-genome ancient diploid forced placement and forced-homozygous ancient-to-modern
      survival matching (`min_obs = 5`).
  (4) Systematic ancient-to-modern exact multi-marker haplotype survival on `4,204`
      `partial`-UDG non-reserve Akbari captures against `2,798` `1000G` Phase 3 living
      chromosomes (both full-span `min_obs = 10` and compact-island `100%` interior
      `min_obs = L_int`).
  (5) Uniform formal closure synthesis (`synthesize_family_closure`) combining `GRCh37 e71`
      EPO/archaic polarity, recurring (`>= 5`-copy) intermediate clusters, compound-het
      baseline, ancient chronology, and forced diploid placements.
- Module 2: Wide-catalog (`101` primary + `1` companion `comp_1_66002b23`) Recombination
  Cohesion Scale backfill (`br_full_f4_688` across all `102` loci + `hwe_paralog_audit`
  on interior branch markers across all `102` loci) at exact `N = 688` superpopulation
  matching (`1,399` clean `1000G` Phase 3 donors).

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
from pattern_atlas.builders.inputs import CHROMS, VERSIONS
from pattern_atlas.models import diploid_patterns as dp
from pattern_atlas.models.archaic import validate_tier2_ancestral
from pattern_atlas.models.evolutionary_order import (
    classify_intermediate_haplotype,
    compound_het_pseudohaploid_baseline,
    holm_adjust,
    score_evolutionary_polarity,
    synthesize_family_closure,
)
from pattern_atlas.models.historical_biographies import (
    match_ancient_to_modern_haplotypes,
    stratified_geographic_divergence_test,
    stratified_temporal_shift_test,
    summarize_epoch_trajectory,
)
from pattern_atlas.models.regime_calibration import compute_haplotype_regime_metrics
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.models.trough_search import hwe_paralog_audit
from pattern_atlas.research.akbari import canonical, check, verify
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "9cf6e283ff87fa48b88b8e3d13e92a7ff996b5152c6821e160726afe694ca79d"
TROUGH_DETAIL_PIN = "0e9ff8621d9366483b67bdac5b99b8df93328122fd57794e700c3c1091b9bc8a"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
PEDIGREE_TRIO_PIN = "928e236d1b8590471db2be661b65f00ef8200f2c180e40ce4071131502207fac"
FIRST_DEGREE_PIN = "c95208f06dd813dd31375d23dc4e5c574fadb54f2ec41a985eee526fb5e2b300"
CHRX_H5_PIN = "eae21921df71190b7f3be2c9669353092fc12ea4429f530cca9c25163ea2255a"
EPO_TAR_PIN = "5ec0d8bb169ea820f737492ee07e9a3d07063c0e4bc1449e65cc5588043e5a0f"
ARCHAIC_PANEL_PIN = "b8eb3382d1cb740c4a7145cd524646a0fb727c3ac408466b22bf36f89f1ebed0"
MARKERS_SNP_PIN = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"
MYF_LEDGER_PIN = "a7e31e7707f12b4b11b9153b8db02acb01e3d314cf613bbb4039148d9b2fba7e"
DENS_MARKERS_PIN = "fb114e5c9a241130ef567b60aa890a204b56229154fc6972d8960690700e459a"
STAGE_E_LEDGER_PIN = "b36443ac21846e85539319635d7f1c202782b385303dd68105a1c13c5db9263b"
STAGE_E_DENS_PIN = "7ab8ef0a6182dbdc067752fc96086a97c082e09c49711a15b370375762f8d9b2"

NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
TV_PAIRS = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")})
TV_NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G")})
EPOCH_LABELS = ("<-4000", "-4000..-2000", "-2000..-500", "-500..500", "500..1500", ">1500")
SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
PRIMARY_NEAN = ("AltaiNeanderthal.DG", "Vindija.DG", "Chagyrskaya8.DG")
PRIMARY_DEN = ("Denisova3.DG", "Denisova25.SG")
N_NULL_REPLAYS = 5
N_PERM_ST = 10000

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


def _parse_chroms(spec: str) -> list[int]:
    out: list[int] = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return sorted(set(out))


def _write_gz_deterministic(path: Path, raw_bytes: bytes) -> str:
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            gz.write(raw_bytes)
    return file_sha256(path)


def _native_rows(path: Path, rows: list[int], cols: list[int], total_ind: int) -> np.ndarray:
    width = 308254
    check(path.stat().st_size == 48 + total_ind * width, "Unexpected TGENO.geno dimensions")
    mat = np.memmap(path, mode="r", dtype=np.uint8, offset=48, shape=(total_ind, width))
    ix = np.asarray(cols, dtype=np.int64)
    y = (mat[np.ix_(rows, ix >> 2)] >> (6 - 2 * (ix & 3)).astype(np.uint8)) & 3
    check(not (y == 1).any(), "Heterozygous call in capture TGENO")
    return single_draws(y).T


def _load_epo_bases(
    epo_tar_bz2: Path,
    sites_by_chrom: dict[int, set[int]],
    cache_path: Path | None,
) -> dict[tuple[int, int], tuple[str, str]]:
    tar_sha = file_sha256(epo_tar_bz2)
    check(tar_sha == EPO_TAR_PIN, f"EPO tar digest mismatch: {tar_sha}")
    out: dict[tuple[int, int], tuple[str, str]] = {}
    if cache_path is not None and cache_path.is_file():
        cached = json.loads(cache_path.read_text(encoding="utf-8"))
        if cached.get("tar_sha256") == tar_sha:
            for k, v in cached["bases"].items():
                ch_s, bp_s = k.split(":")
                out[(int(ch_s), int(bp_s))] = (v[0], v[1])
    missing_by_c: dict[int, list[int]] = {}
    for ch, bps in sites_by_chrom.items():
        miss = sorted(bp for bp in bps if (ch, bp) not in out)
        if miss:
            missing_by_c[ch] = miss
    if missing_by_c:
        need = set(missing_by_c)
        with tarfile.open(epo_tar_bz2, "r:bz2") as tf:
            for member in tf:
                if not member.isfile() or not member.name.endswith(".fa"):
                    continue
                suf = Path(member.name).stem.rsplit("_", 1)[-1]
                if not suf.isdigit() or int(suf) not in need:
                    continue
                ch = int(suf)
                fobj = tf.extractfile(member)
                if fobj is None:
                    continue
                seq = b"".join(line.strip() for line in fobj if not line.startswith(b">"))
                seq_len = len(seq)
                for bp in missing_by_c[ch]:
                    pos0 = bp - 1
                    if 0 <= pos0 < seq_len:
                        raw = chr(seq[pos0])
                        hi = raw if raw in ("A", "C", "G", "T") else ""
                        anyc = raw.upper() if raw.upper() in ("A", "C", "G", "T") else ""
                        out[(ch, bp)] = (hi, anyc)
                    else:
                        out[(ch, bp)] = ("", "")
                del seq
    return out


def _diploid_check_and_survival(
    z_dp: dict[str, np.ndarray],
    dp_people: list[dict[str, Any]],
    c_cols: list[int], c_fs: list[int],
    a_cols: list[int], a_fs: list[int],
    b_cols: list[int], b_fs: list[int],
    al_hist_cols: list[int | None],
    al_eff_signs: list[int],
    p3_mat: np.ndarray,
    p3_classes: list[str],
    p3_superpops: list[str],
) -> tuple[dict[str, Any], dict[str, Any]]:
    dp_cols = z_dp["cols"].astype(np.int64)
    lu = {int(c): i for i, c in enumerate(dp_cols)}
    mat_101 = np.column_stack((z_dp["direct"], z_dp["read"])).astype(np.int8)

    def _one_branch(cols: list[int], fss: list[int], anti_c: list[int], anti_f: list[int]) -> dict[str, Any]:
        if not cols or any(c not in lu for c in cols):
            return {
                "aligned": False, "certain_all": 0, "certain_rep97": 0,
                "certain_rival_excluded": 0, "earliest_rival_excluded_ce": None, "certain_carriers": [],
            }
        ix = [lu[c] for c in cols]
        od = dp.orient(mat_101[ix], np.array(fss, dtype=bool)[:, None])
        b = dp.bounds(od)
        cert = []
        for i in np.flatnonzero(b == dp.CERTAIN):
            p = dp_people[int(i)]
            rx = None
            if anti_c and all(c in lu for c in anti_c):
                aix = [lu[c] for c in anti_c]
                aod = dp.orient(mat_101[aix, int(i):int(i) + 1], np.array(anti_f, dtype=bool)[:, None])[:, 0]
                rx = bool((aod >= 0).any() and (aod[aod >= 0] == 0).all())
            cert.append({
                "idx": int(i), "source": p.get("source"), "country": p.get("country"),
                "date": p.get("date"), "representative": bool(p.get("representative")), "rival_excluded": rx,
            })
        cert.sort(key=lambda x: (x["date"] if x["date"] is not None else 99999, x["idx"]))
        cert_rx = [x for x in cert if x["rival_excluded"]]
        return {
            "aligned": True,
            "certain_all": len(cert),
            "certain_rep97": sum(1 for x in cert if x["representative"]),
            "certain_rival_excluded": len(cert_rx),
            "earliest_rival_excluded_ce": cert_rx[0]["date"] if cert_rx else None,
            "certain_carriers": cert[:5],
        }

    if c_cols and a_cols and b_cols:
        dp_res = {
            "full_3part_aligned": True,
            "branch_a": _one_branch(c_cols + a_cols, c_fs + a_fs, b_cols, b_fs),
            "branch_b": _one_branch(c_cols + b_cols, c_fs + b_fs, a_cols, a_fs),
            "core_only_strict": _one_branch(
                c_cols + a_cols + b_cols,
                c_fs + [1 - x for x in a_fs] + [1 - x for x in b_fs], [], [],
            ),
        }
    else:
        dp_res = {
            "full_3part_aligned": False,
            "branch_a": {"aligned": False, "certain_all": 0, "certain_rep97": 0, "certain_rival_excluded": 0, "earliest_rival_excluded_ce": None, "certain_carriers": []},
            "branch_b": {"aligned": False, "certain_all": 0, "certain_rep97": 0, "certain_rival_excluded": 0, "earliest_rival_excluded_ce": None, "certain_carriers": []},
            "core_only_strict": {"aligned": False, "certain_all": 0, "certain_rep97": 0, "certain_rival_excluded": 0, "earliest_rival_excluded_ce": None, "certain_carriers": []},
        }

    L = len(al_hist_cols)
    n_dp_overlap = sum(1 for hc in al_hist_cols if hc is not None and hc in lu)
    if n_dp_overlap >= 5 and p3_mat.shape[0] == L:
        anc_hom = np.full((L, mat_101.shape[1]), -1, dtype=np.int8)
        for r_i, (hc, es) in enumerate(zip(al_hist_cols, al_eff_signs, strict=True)):
            if hc is None or hc not in lu:
                continue
            dos = mat_101[lu[hc]]
            h1 = np.where(dos == 2, 1, np.where(dos == 0, 0, -1)).astype(np.int8)
            anc_hom[r_i] = np.where(h1 < 0, -1, h1 if es > 0 else (1 - h1)).astype(np.int8)
        dp_meta = [
            {
                "genetic_id": f"dp_{i:03d}_{p.get('source') or 'dp'}",
                "country": str(p.get("country") or ""),
                "region": str(p.get("region") or ""),
                "mean_ce": float(p["date"]) if p.get("date") is not None else float("nan"),
            }
            for i, p in enumerate(dp_people)
        ]
        # Match on the subset of aligned markers present in the 101-diploid panel
        avail = [i for i, hc in enumerate(al_hist_cols) if hc is not None and hc in lu]
        dp_surv = match_ancient_to_modern_haplotypes(
            anc_hom[avail], dp_meta, p3_mat[avail], p3_classes, p3_superpops, min_obs=5, min_living_copies=2,
        )
        dp_surv["n_aligned_dp_sites"] = len(avail)
    else:
        dp_surv = {
            "n_markers": L, "n_aligned_dp_sites": n_dp_overlap,
            "n_eligible_ancient": 0, "n_matched_unique": 0, "n_matched_class_unanimous": 0, "by_class": {},
        }

    return dp_res, dp_surv


def _score_chrom(chrom: int) -> dict[str, Any]:
    """Run Module 1 (`mini-Y` biographies) and Module 2 (wide-catalog backfill) on one chromosome."""
    t0 = time.monotonic()
    s = _SHARED
    my_loci = s["my_loci_by_chrom"].get(chrom, [])
    wide_loci = s["wide_loci_by_chrom"].get(chrom, [])
    if not my_loci and not wide_loci:
        return {"chrom": chrom, "mini_y": {}, "detail": {}, "wide_backfill": {}, "epo_val_sites": [], "timing_s": 0.0}

    # Load clean Phase 3 chromosome once (1,399 donors = 2,798 haplotypes; plus donor-level 0/1/2 genotypes for HWE)
    h5_path = s["phase_root"] / "ref" / f"chr{chrom}.hdf5"
    clean_donors = s["clean_donors"]
    superpop_by_sample = s["superpop_by_sample"]
    donor_keep = set(clean_donors)
    with h5py.File(h5_path, "r") as hf:
        raw_sm = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        s2i = {sm: i for i, sm in enumerate(raw_sm) if sm in donor_keep}
        ordered = [sm for sm in clean_donors if sm in s2i]
        check(len(ordered) == 1399, f"Expected 1,399 clean donors on chr{chrom}")
        col_ix = np.array([s2i[sm] for sm in ordered], dtype=np.int64)
        donor_sp_1399 = [superpop_by_sample[sm] for sm in ordered]
        hap_sps = [sp for sp in donor_sp_1399 for _ in (0, 1)]
        donor_ids = [d_i for d_i in range(len(ordered)) for _ in (0, 1)]

        pos_h5 = hf["variants/POS"][:].astype(np.int64)
        cm_h5 = hf["variants/MAP"][:].astype(np.float64) * 100.0
        ref_h5 = hf["variants/REF"].asstr()[:]
        alt_h5 = hf["variants/ALT"].asstr()[:]
        unique = np.r_[True, np.diff(pos_h5) > 0] & np.r_[np.diff(pos_h5) > 0, True]
        biallelic = (alt_h5[:, 1] == "") & (alt_h5[:, 2] == "")
        nonpal = np.array([(ref_h5[j], alt_h5[j, 0]) in NON_PAL for j in range(len(pos_h5))], dtype=bool)
        keep_j = np.flatnonzero(unique & biallelic & nonpal & (cm_h5 >= 0))
        gt_raw = hf["calldata/GT"][:][keep_j][:, col_ix, :].astype(np.int8)  # (M, 1399, 2)

    gt_hap = gt_raw.reshape(len(keep_j), -1)  # (M, 2798)

    pos_k = pos_h5[keep_j]
    ref_k = ref_h5[keep_j]
    alt_k = alt_h5[keep_j, 0]
    p2i = {int(pos_k[r]): r for r in range(len(pos_k))}

    def _p3_first(bp: int, a1: str, a2: str) -> tuple[np.ndarray | None, np.ndarray | None]:
        r = p2i.get(bp)
        if r is None:
            return None, None
        rf, al = str(ref_k[r]), str(alt_k[r])
        if a1 == rf and a2 == al:
            return (gt_hap[r] == 0).astype(np.int8), (gt_raw[r] == 0).astype(np.int8)
        if a1 == al and a2 == rf:
            return (gt_hap[r] == 1).astype(np.int8), (gt_raw[r] == 1).astype(np.int8)
        return None, None

    male_sp_counts = s["male_sp_counts"]
    markers_info = s["markers_info"]
    minor_by_col = s["minor_by_col"]
    hist_by_cbp = s["hist_by_cbp"]
    native_by_cbp = s["native_by_cbp"]
    epo_bases = s["epo_bases"]
    arch_dosages = s["arch_dosages"]
    arch_idx = s["arch_idx"]
    at_meta = s["at_meta"]
    ak = s["ak_state"]
    ped = s["ped_state"]

    # Gather all native & Atlas columns needed on this chrom for Module 1
    need_nat_cols: set[int] = set()
    need_at_cols: set[int] = set()
    for item in my_loci:
        bd = item["detail"]
        for part in (bd["core"], bd["ext_a"], bd["ext_b"]):
            for m in part:
                need_nat_cols.add(int(m["nat_col"]))
                a1, a2 = m["alleles"]
                if (a1, a2) in TV_NON_PAL:
                    hc = hist_by_cbp.get((chrom, int(m["bp"]), a1, a2))
                    if hc is None:
                        hc = hist_by_cbp.get((chrom, int(m["bp"]), a2, a1))
                    if hc is not None:
                        need_at_cols.add(hc)
        for m in bd["densified_markers"]:
            need_nat_cols.add(int(m["nat_col"]))

    nat_cols_s = sorted(need_nat_cols)
    nat_c2r = {c: i for i, c in enumerate(nat_cols_s)}
    if nat_cols_s:
        draws_ak_par = _native_rows(s["native_geno"], ak["par_src_rows"], nat_cols_s, ak["native_total_ind"])
        draws_ped = _native_rows(s["native_geno"], ped["src_rows"], nat_cols_s, ak["native_total_ind"]) if ped["src_rows"] else np.zeros((len(nat_cols_s), 0), dtype=np.int8)
    else:
        draws_ak_par = np.zeros((0, len(ak["par_src_rows"])), dtype=np.int8)
        draws_ped = np.zeros((0, len(ped["src_rows"])), dtype=np.int8)

    at_cols_s = sorted(need_at_cols)
    at_c2r = {c: i for i, c in enumerate(at_cols_s)}
    draws_at = (
        single_draws(unpack_dosage(s["packed"], s["at_rows"], np.array(at_cols_s, dtype=np.int64))).T
        if at_cols_s
        else np.zeros((0, len(s["at_rows"])), dtype=np.int8)
    )

    with np.load(s["diploid_dir"] / f"{chrom}.npz", allow_pickle=False) as z_dp_f:
        z_dp = {k: z_dp_f[k].copy() for k in ("cols", "direct", "read")}

    sp_arr = np.asarray(hap_sps)
    eur_mask = sp_arr == "EUR"
    afr_mask = sp_arr == "AFR"

    epo_val_seen: set[int] = set()
    epo_val_sites: list[tuple[int, int, int]] = []

    def _epo_a1_anc(bp: int, a1: str, a2: str, hcol: int | None) -> tuple[int, str]:
        hi, anyc = epo_bases.get((chrom, bp), ("", ""))
        base = hi if hi else anyc
        t2 = 2 if base == a1 else (0 if base == a2 else -1)
        t1 = -1
        if hcol is not None and (a1, a2) in TV_NON_PAL:
            cd = int(arch_dosages[arch_idx["Chimp.REF"], hcol])
            gd = int(arch_dosages[arch_idx["Gorilla.REF"], hcol])
            if (cd == 0 and gd == 0) or (cd == 2 and gd == 2):
                t1 = cd
            if hcol not in epo_val_seen:
                epo_val_seen.add(hcol)
                epo_val_sites.append((hcol, t1, t2))
        if t1 >= 0 and t2 >= 0 and t1 != t2:
            return -1, "discordant_masked"
        use = t1 if t1 >= 0 else t2
        if use == 2:
            return 1, ("tier1_ape" if t1 >= 0 else "tier2_epo")
        if use == 0:
            return 0, ("tier1_ape" if t1 >= 0 else "tier2_epo")
        return -1, "unpolarized"

    def _arch_annot(hcol: int, a1_is_anc: int, p_afr_der: float) -> tuple[bool, int]:
        if a1_is_anc < 0 or not math.isfinite(p_afr_der) or p_afr_der >= 0.02:
            return False, 0
        der_is_a1 = (a1_is_anc == 0)
        nean_hit = any((int(arch_dosages[arch_idx[n], hcol]) > 0 if der_is_a1 else (0 <= int(arch_dosages[arch_idx[n], hcol]) < 2)) for n in PRIMARY_NEAN)
        den_hit = any((int(arch_dosages[arch_idx[d], hcol]) > 0 if der_is_a1 else (0 <= int(arch_dosages[arch_idx[d], hcol]) < 2)) for d in PRIMARY_DEN)
        if nean_hit and den_hit:
            return True, 3
        if nean_hit:
            return True, 1
        if den_hit:
            return True, 2
        return False, 0

    # =========================================================================
    # MODULE 1: Complete historical biographies for all 200 mini-Y trough loci
    # =========================================================================
    out_my: dict[str, Any] = {}
    out_detail: dict[str, Any] = {}

    for item in my_loci:
        sc = item["scored"]
        bd = item["detail"]
        did = sc["def_id"]
        lo_bp, hi_bp = int(sc["start_bp"]), int(sc["end_bp"])
        core_m = bd["core"]
        ext_a_m = bd["ext_a"]
        ext_b_m = bd["ext_b"]

        # Assemble exact aligned branch markers (defining ext_a/ext_b + Stage 2 densified markers)
        by_bp: dict[int, dict[str, Any]] = {}
        for m in bd["densified_markers"]:
            bp = int(m["bp"])
            by_bp[bp] = {
                "bp": bp, "alleles": tuple(m["alleles"]), "eff_sign": int(m["eff_sign"]),
                "arm": m["arm"], "side": m["side"], "nat_col": int(m["nat_col"]),
            }
        for m in ext_a_m:
            bp = int(m["bp"])
            if bp not in by_bp:
                by_bp[bp] = {
                    "bp": bp, "alleles": tuple(m["alleles"]), "eff_sign": 1 if int(m["req_a1"]) == 1 else -1,
                    "arm": "def_a", "side": "inside", "nat_col": int(m["nat_col"]),
                }
        for m in ext_b_m:
            bp = int(m["bp"])
            if bp not in by_bp:
                by_bp[bp] = {
                    "bp": bp, "alleles": tuple(m["alleles"]), "eff_sign": -1 if int(m["req_a1"]) == 1 else 1,
                    "arm": "def_b", "side": "inside", "nat_col": int(m["nat_col"]),
                }

        al_markers, hap_rows, anc_is_a_l, flk_l, arch_low_l, arch_lin_l, hist_cols_l = [], [], [], [], [], [], []
        for bp in sorted(by_bp):
            m = by_bp[bp]
            a1, a2 = m["alleles"]
            vec, _ = _p3_first(bp, a1, a2)
            if vec is None:
                continue
            es = int(m["eff_sign"])
            a_match = vec if es > 0 else (1 - vec).astype(np.int8)
            hcol = hist_by_cbp.get((chrom, bp, a1, a2))
            hcol_rev = hist_by_cbp.get((chrom, bp, a2, a1)) if hcol is None else None
            a1_anc, _ = _epo_a1_anc(bp, a1, a2, hcol)
            if a1_anc < 0 and hcol_rev is not None:
                a2_anc, _ = _epo_a1_anc(bp, a2, a1, hcol_rev)
                if a2_anc >= 0:
                    a1_anc = 1 - a2_anc
            if a1_anc < 0:
                anc_a = -1
                p_afr_d = float("nan")
            else:
                anc_a = a1_anc if es > 0 else (1 - a1_anc)
                der_v = vec if a1_anc == 0 else (1 - vec)
                p_afr_d = float(der_v[afr_mask].mean())

            if hcol is not None:
                alow, alin = _arch_annot(hcol, a1_anc, p_afr_d)
            elif hcol_rev is not None and a1_anc >= 0:
                alow, alin = _arch_annot(hcol_rev, 1 - a1_anc, p_afr_d)
            else:
                alow, alin = False, 0

            al_markers.append(m)
            hap_rows.append(a_match)
            anc_is_a_l.append(anc_a)
            flk_l.append(m["side"] != "inside")
            arch_low_l.append(alow)
            arch_lin_l.append(alin)
            # Align hcol polarity to a1/a2 order of m
            hist_cols_l.append(hcol if hcol is not None else None)

        hap_mat = np.stack(hap_rows, axis=0) if hap_rows else np.zeros((0, 2798), dtype=np.int8)
        al_bps = [int(m["bp"]) for m in al_markers]
        anc_arr = np.asarray(anc_is_a_l, dtype=np.int8)
        flk_arr = np.asarray(flk_l, dtype=bool)
        int_ix = np.flatnonzero(~flk_arr)

        # Defining masks on Phase 3
        def _def_p3_mask(mlist: list[dict[str, Any]], invert: bool = False) -> np.ndarray | None:
            mk = np.ones(2798, dtype=bool)
            na = 0
            for m in mlist:
                a1, a2 = m["alleles"]
                v, _ = _p3_first(int(m["bp"]), a1, a2)
                if v is None:
                    continue
                na += 1
                req = (1 - int(m["req_a1"])) if invert else int(m["req_a1"])
                mk &= (v == req)
            return mk if na > 0 else None

        cm = _def_p3_mask(core_m, False)
        am = _def_p3_mask(ext_a_m, False)
        bm = _def_p3_mask(ext_b_m, False)
        nam = _def_p3_mask(ext_a_m, True)
        nbm = _def_p3_mask(ext_b_m, True)
        orig_a_m = cm & am & nbm if (cm is not None and am is not None and nbm is not None) else np.zeros(2798, dtype=bool)
        orig_b_m = cm & bm & nam if (cm is not None and bm is not None and nam is not None) else np.zeros(2798, dtype=bool)
        orig_ab_m = cm & am & bm if (cm is not None and am is not None and bm is not None) else np.zeros(2798, dtype=bool)
        orig_c0_m = cm & nam & nbm if (cm is not None and nam is not None and nbm is not None) else np.zeros(2798, dtype=bool)
        oa, ob, oab, oc0 = int(orig_a_m.sum()), int(orig_b_m.sum()), int(orig_ab_m.sum()), int(orig_c0_m.sum())
        mask_a, mask_b = orig_a_m, orig_b_m

        # Recompute polarity (exact match to Stage 3, also returning priv_a/b/trunk indices for p3_classes)
        pol = score_evolutionary_polarity(
            hap_mat, anc_arr, flk_arr, mask_a, mask_b, hap_sps, donor_ids,
            archaic_der_low_afr=arch_low_l, archaic_lineage=arch_lin_l,
            n_perm=1000, seed_label=f"trpol|{did}",
        )

        # Label every living 1000G chromosome into its exact class
        p3_classes = ["background_non_core" if cm is not None else "other"] * 2798
        rec_inters: list[dict[str, Any]] = []
        if hap_mat.shape[0] >= 2:
            for h_i in np.flatnonzero(mask_a):
                p3_classes[int(h_i)] = "A_intact"
            for h_i in np.flatnonzero(mask_b):
                p3_classes[int(h_i)] = "B_intact"
            inter_pool = (cm & (~mask_a) & (~mask_b)) if cm is not None else ((~mask_a) & (~mask_b))
            hap_to_idx: dict[bytes, list[int]] = defaultdict(list)
            for h_i in np.flatnonzero(inter_pool):
                hap_to_idx[hap_mat[:, int(h_i)].tobytes()].append(int(h_i))
            for hb, ixs in sorted(hap_to_idx.items(), key=lambda kv: (-len(kv[1]), kv[0])):
                hv = np.frombuffer(hb, dtype=np.int8)
                cl = classify_intermediate_haplotype(
                    hv, anc_arr, pol["priv_a_indices"], pol["priv_b_indices"], pol["trunk_indices"], al_bps,
                )
                cname = cl["classification"]
                for h_i in ixs:
                    p3_classes[h_i] = cname
                if len(ixs) >= 5 and cname not in ("branch_a_like", "branch_b_like") and len(rec_inters) < 12:
                    rec_inters.append({"copies": len(ixs), "intermediate": cl})

        # --- Layer A1: Akbari 4,204 partial-UDG non-reserve spatiotemporal trajectories & tests ---
        def _ak_part(mat: np.ndarray, mlist: list[dict[str, Any]]) -> tuple[np.ndarray, np.ndarray]:
            rows_idx = [nat_c2r[int(m["nat_col"])] for m in mlist]
            reqs = np.array([int(m["req_a1"]) for m in mlist], dtype=np.int8)[:, None]
            sub = mat[rows_idx]
            return (sub >= 0), (sub == reqs)

        co, ch_m = _ak_part(draws_ak_par, core_m)
        ao, ah_m = _ak_part(draws_ak_par, ext_a_m)
        bo, bh_m = _ak_part(draws_ak_par, ext_b_m)

        ak_c_ok = (co.sum(axis=0) >= 1) & ((co & (~ch_m)).sum(axis=0) == 0)
        ak_a_ok = (ao.sum(axis=0) >= 1) & ((ao & (~ah_m)).sum(axis=0) == 0)
        ak_b_ok = (bo.sum(axis=0) >= 1) & ((bo & (~bh_m)).sum(axis=0) == 0)
        ak_az = (ao & ah_m).sum(axis=0) == 0
        ak_bz = (bo & bh_m).sum(axis=0) == 0
        ak_c_full = (co & ch_m).all(axis=0)
        ak_a_full = (ao & ah_m).all(axis=0)
        ak_b_full = (bo & bh_m).all(axis=0)

        ak_ma = ak_c_ok & ak_a_ok & ak_bz
        ak_mb = ak_c_ok & ak_b_ok & ak_az
        ak_mac = ak_c_full & ak_a_full & ak_bz
        ak_mbc = ak_c_full & ak_b_full & ak_az

        def _ak_chron_sum(mask: np.ndarray) -> dict[str, Any]:
            ixs = np.flatnonzero(mask)
            dated = [ak["par_meta"][int(i)] for i in ixs if math.isfinite(ak["par_meta"][int(i)]["mean_ce"])]
            dated.sort(key=lambda r: (r["mean_ce"], r["genetic_id"]))
            return {
                "n_components": int(len(ixs)),
                "n_regions": len({ak["par_meta"][int(i)]["region"] for i in ixs}),
                "min_ce": round(dated[0]["mean_ce"], 1) if dated else None,
                "median_ce": round(float(np.median([r["mean_ce"] for r in dated])), 1) if dated else None,
                "earliest": dated[0] if dated else None,
            }

        ak_chron = {
            "a_attr": _ak_chron_sum(ak_ma),
            "b_attr": _ak_chron_sum(ak_mb),
            "a_complete": _ak_chron_sum(ak_mac),
            "b_complete": _ak_chron_sum(ak_mbc),
        }
        ak_traj = summarize_epoch_trajectory(
            [r["mean_ce"] for r in ak["par_meta"]], ak_ma.tolist(), ak_mb.tolist(),
            [r["region"] for r in ak["par_meta"]], EPOCH_LABELS, _epoch,
        )

        ab_ak_ix = [int(i) for i in np.flatnonzero(ak_ma | ak_mb) if math.isfinite(ak["par_meta"][int(i)]["mean_ce"])]
        ak_is_a = [bool(ak_ma[i]) for i in ab_ak_ix]
        ak_regs = [ak["par_meta"][i]["region"] for i in ab_ak_ix]
        ak_eps = [_epoch(ak["par_meta"][i]["mean_ce"]) for i in ab_ak_ix]
        ak_dates = [ak["par_meta"][i]["mean_ce"] for i in ab_ak_ix]

        geo_test_ak = stratified_geographic_divergence_test(ak_is_a, ak_regs, ak_eps, n_perm=N_PERM_ST, seed_label=f"trgeo|{did}")
        temp_test_ak = stratified_temporal_shift_test(ak_dates, ak_is_a, ak_regs, n_perm=N_PERM_ST, seed_label=f"trtemp|{did}")

        # Complete-marker compound het baseline in Akbari partial-UDG test
        comp_m = co.all(axis=0) & ao.all(axis=0) & bo.all(axis=0)
        c_f = comp_m & ch_m.all(axis=0)
        obs_ab = int((c_f & ah_m.all(axis=0) & bh_m.all(axis=0)).sum())
        obs_c0 = int((c_f & ak_az & ak_bz).sum())
        q_a_eur = float((mask_a & eur_mask).sum()) / float(eur_mask.sum())
        q_b_eur = float((mask_b & eur_mask).sum()) / float(eur_mask.sum())
        comp_het = compound_het_pseudohaploid_baseline(
            int(comp_m.sum()), obs_ab, obs_c0, q_a_eur, q_b_eur, len(ext_a_m), len(ext_b_m),
        )

        # --- Layer A2: Stage C non-reserve nuclear trios & first-degree PO/FS transmission ---
        p_co, p_ch = _ak_part(draws_ped, core_m)
        p_ao, p_ah = _ak_part(draws_ped, ext_a_m)
        p_bo, p_bh = _ak_part(draws_ped, ext_b_m)
        p_c_ok = (p_co.sum(axis=0) >= 1) & ((p_co & (~p_ch)).sum(axis=0) == 0)
        p_a_ok = (p_ao.sum(axis=0) >= 1) & ((p_ao & (~p_ah)).sum(axis=0) == 0)
        p_b_ok = (p_bo.sum(axis=0) >= 1) & ((p_bo & (~p_bh)).sum(axis=0) == 0)
        p_az = (p_ao & p_ah).sum(axis=0) == 0
        p_bz = (p_bo & p_bh).sum(axis=0) == 0
        p_a_call = p_c_ok & p_a_ok & p_bz
        p_b_call = p_c_ok & p_b_ok & p_az

        trio_tx_a = trio_tx_b = 0
        for ci, fi, mi in ped["trio_idx"]:
            if p_a_call[ci]:
                f_a, m_a = bool(p_a_call[fi]), bool(p_a_call[mi])
                if (f_a and not m_a and bool(p_az[mi])) or (m_a and not f_a and bool(p_az[fi])):
                    trio_tx_a += 1
            if p_b_call[ci]:
                f_b, m_b = bool(p_b_call[fi]), bool(p_b_call[mi])
                if (f_b and not m_b and bool(p_bz[mi])) or (m_b and not f_b and bool(p_bz[fi])):
                    trio_tx_b += 1

        po_both_a = po_both_b = po_opp = 0
        for ia, ib in ped["po_idx"]:
            if p_a_call[ia] and p_a_call[ib]:
                po_both_a += 1
            if p_b_call[ia] and p_b_call[ib]:
                po_both_b += 1
            if (p_a_call[ia] and p_b_call[ib]) or (p_b_call[ia] and p_a_call[ib]):
                po_opp += 1

        fs_both_a = fs_both_b = fs_opp = 0
        for ia, ib in ped["fs_idx"]:
            if p_a_call[ia] and p_a_call[ib]:
                fs_both_a += 1
            if p_b_call[ia] and p_b_call[ib]:
                fs_both_b += 1
            if (p_a_call[ia] and p_b_call[ib]) or (p_b_call[ia] and p_a_call[ib]):
                fs_opp += 1

        ped_sum = {
            "trio_tx_a": trio_tx_a, "trio_tx_b": trio_tx_b,
            "po_both_a": po_both_a, "po_both_b": po_both_b, "po_opp": po_opp,
            "fs_both_a": fs_both_a, "fs_both_b": fs_both_b, "fs_opp_seg": fs_opp,
        }

        # --- Layer A3: 45-panel Atlas site-dated check (strictly shared transversions on all 3 defining parts) ---
        def _hist_part(mlist: list[dict[str, Any]]) -> tuple[list[int], list[int]]:
            cols_l, fs_l = [], []
            for m in mlist:
                a1, a2 = m["alleles"]
                if (a1, a2) not in TV_NON_PAL:
                    continue
                bp = int(m["bp"])
                req = int(m["req_a1"])
                hc = hist_by_cbp.get((chrom, bp, a1, a2))
                if hc is not None:
                    cols_l.append(hc)
                    fs_l.append(req)
                else:
                    hc_rev = hist_by_cbp.get((chrom, bp, a2, a1))
                    if hc_rev is not None:
                        cols_l.append(hc_rev)
                        fs_l.append(1 - req)
            return cols_l, fs_l

        at_cc, at_cf = _hist_part(core_m)
        at_ac, at_af = _hist_part(ext_a_m)
        at_bc, at_bf = _hist_part(ext_b_m)

        if at_cc and at_ac and at_bc:
            def _at_o(cl: list[int], fl: list[int]) -> tuple[np.ndarray, np.ndarray]:
                sub = draws_at[[at_c2r[c] for c in cl]]
                req = np.asarray(fl, dtype=np.int8)[:, None]
                return (sub >= 0), (sub == req)
            aco, ach = _at_o(at_cc, at_cf)
            aao, aah = _at_o(at_ac, at_af)
            abo, abh = _at_o(at_bc, at_bf)
            ac_ok = (aco.sum(axis=0) >= 1) & ((aco & (~ach)).sum(axis=0) == 0)
            aa_ok = (aao.sum(axis=0) >= 1) & ((aao & (~aah)).sum(axis=0) == 0)
            ab_ok = (abo.sum(axis=0) >= 1) & ((abo & (~abh)).sum(axis=0) == 0)
            aaz = (aao & aah).sum(axis=0) == 0
            abz = (abo & abh).sum(axis=0) == 0
            m_a_at = ac_ok & aa_ok & abz
            m_b_at = ac_ok & ab_ok & aaz
            m_ac_at = (aco & ach).all(axis=0) & (aao & aah).all(axis=0) & abz
            m_bc_at = (aco & ach).all(axis=0) & (abo & abh).all(axis=0) & aaz

            def _at_chron_sum(mask: np.ndarray) -> dict[str, Any]:
                ixs = np.flatnonzero(mask)
                dated = [at_meta[int(i)] for i in ixs if math.isfinite(at_meta[int(i)]["mean_ce"])]
                dated.sort(key=lambda r: (r["mean_ce"], r["genetic_id"]))
                return {
                    "n_components": int(len(ixs)),
                    "n_sites": len({at_meta[int(i)]["site_id"] for i in ixs}),
                    "min_ce": round(dated[0]["mean_ce"], 1) if dated else None,
                    "median_ce": round(float(np.median([r["mean_ce"] for r in dated])), 1) if dated else None,
                    "earliest": dated[0] if dated else None,
                }

            at_chron: dict[str, Any] = {
                "full_3part_aligned": True,
                "n_tv_c_a_b": [len(at_cc), len(at_ac), len(at_bc)],
                "a_attr": _at_chron_sum(m_a_at),
                "b_attr": _at_chron_sum(m_b_at),
                "a_complete": _at_chron_sum(m_ac_at),
                "b_complete": _at_chron_sum(m_bc_at),
            }
            ab_at_ix = [int(i) for i in np.flatnonzero(m_a_at | m_b_at) if math.isfinite(at_meta[int(i)]["mean_ce"])]
            geo_test_at = stratified_geographic_divergence_test(
                [bool(m_a_at[i]) for i in ab_at_ix],
                [at_meta[i]["macro_region"] for i in ab_at_ix],
                [_epoch(at_meta[i]["mean_ce"]) for i in ab_at_ix],
                n_perm=N_PERM_ST, seed_label=f"tratgeo|{did}",
            )
            temp_test_at = stratified_temporal_shift_test(
                [at_meta[i]["mean_ce"] for i in ab_at_ix],
                [bool(m_a_at[i]) for i in ab_at_ix],
                [at_meta[i]["macro_region"] for i in ab_at_ix],
                n_perm=N_PERM_ST, seed_label=f"trattemp|{did}",
            )
        else:
            at_chron = {
                "full_3part_aligned": False,
                "n_tv_c_a_b": [len(at_cc), len(at_ac), len(at_bc)],
                "a_attr": {"n_components": 0, "n_sites": 0, "min_ce": None, "median_ce": None, "earliest": None},
                "b_attr": {"n_components": 0, "n_sites": 0, "min_ce": None, "median_ce": None, "earliest": None},
                "a_complete": {"n_components": 0, "n_sites": 0, "min_ce": None, "median_ce": None, "earliest": None},
                "b_complete": {"n_components": 0, "n_sites": 0, "min_ce": None, "median_ce": None, "earliest": None},
            }
            geo_test_at = {"testable": False}
            temp_test_at = {"testable": False}

        # --- Layer A4 & B2: 101-genome ancient diploids + homozygous diploid survival ---
        dp_res, dp_surv = _diploid_check_and_survival(
            z_dp, s["dp_people"], at_cc, at_cf, at_ac, at_af, at_bc, at_bf,
            hist_cols_l, [int(m["eff_sign"]) for m in al_markers],
            hap_mat, p3_classes, hap_sps,
        )

        # --- Layer B1: Ancient-to-modern exact survival (full-span min_obs=10 + compact interior 100%) ---
        anc_rows_full = [nat_c2r[int(m["nat_col"])] for m in al_markers]
        anc_signs_full = np.array([int(m["eff_sign"]) for m in al_markers], dtype=np.int8)
        raw_full = draws_ak_par[anc_rows_full]
        ori_full = np.where(raw_full < 0, -1, np.where(anc_signs_full[:, None] > 0, raw_full, 1 - raw_full)).astype(np.int8)

        if len(al_markers) >= 10:
            ak_surv_full = match_ancient_to_modern_haplotypes(
                ori_full, ak["par_meta"], hap_mat, p3_classes, hap_sps, min_obs=10, min_living_copies=2,
            )
        else:
            ak_surv_full = {"n_markers": len(al_markers), "n_eligible_ancient": 0, "n_matched_unique": 0, "n_matched_class_unanimous": 0, "by_class": {}}

        # Compact-island interior survival: strictly interior branch markers, requiring 100% observed (min_obs = L_int >= 5)
        L_int = int(len(int_ix))
        if L_int >= 5:
            ak_surv_int = match_ancient_to_modern_haplotypes(
                ori_full[int_ix], ak["par_meta"], hap_mat[int_ix], p3_classes, hap_sps, min_obs=L_int, min_living_copies=2,
            )
        else:
            ak_surv_int = {"n_markers": L_int, "n_eligible_ancient": 0, "n_matched_unique": 0, "n_matched_class_unanimous": 0, "by_class": {}}

        # --- Layer C: Formal closure synthesis (using earliest confirmed ancient date across Atlas + Akbari) ---
        def _min_ce(x: float | None, y: float | None) -> float | None:
            vals = [v for v in (x, y) if v is not None]
            return min(vals) if vals else None

        closure = synthesize_family_closure(
            locus_id=did,
            primary_def_id=did,
            diploid_a_certain=dp_res["branch_a"]["certain_rival_excluded"],
            diploid_b_certain=dp_res["branch_b"]["certain_rival_excluded"],
            diploid_a_earliest_ce=dp_res["branch_a"]["earliest_rival_excluded_ce"],
            diploid_b_earliest_ce=dp_res["branch_b"]["earliest_rival_excluded_ce"],
            atlas_a_complete_min_ce=_min_ce(at_chron["a_complete"]["min_ce"], ak_chron["a_complete"]["min_ce"]),
            atlas_b_complete_min_ce=_min_ce(at_chron["b_complete"]["min_ce"], ak_chron["b_complete"]["min_ce"]),
            atlas_a_attr_min_ce=_min_ce(at_chron["a_attr"]["min_ce"], ak_chron["a_attr"]["min_ce"]),
            atlas_b_attr_min_ce=_min_ce(at_chron["b_attr"]["min_ce"], ak_chron["b_attr"]["min_ce"]),
            p3_a_copies=oa,
            p3_b_copies=ob,
            p3_ab_copies=oab,
            tax_exact_any=True,
            tax_both_exact=True,
            core_der_frac=sc.get("core_der_frac"),
            polarity=pol,
            intermediates=[x["intermediate"] for x in rec_inters],
            compound_het=comp_het,
            holocene_subclade_holm_pass=False,
            holocene_decay_holm_pass=False,
        )

        out_my[did] = {
            "def_id": did,
            "chrom": chrom,
            "start_bp": lo_bp,
            "end_bp": hi_bp,
            "span_bp": int(sc["span_bp"]),
            "trough_class": sc["trough_class"],
            "catalog_overlap": sc["catalog_overlap"],
            "overlap_loci": sc["overlap_loci"],
            "trough_rate_native": sc["trough_rate_native"],
            "trough_rate_atlas": sc["trough_rate_atlas"],
            "n_br_int": L_int,
            "n_br_full": len(al_markers),
            "metrics_688": sc["metrics_688"],
            "hwe_paralog_audit": sc["hwe_paralog_audit"],
            "core_der_frac": sc.get("core_der_frac"),
            "phase3": {
                "a_copies": oa, "b_copies": ob, "ab_copies": oab, "c0_copies": oc0,
                "a_sp": {sp: int((mask_a & (sp_arr == sp)).sum()) for sp in SUPERPOPS},
                "b_sp": {sp: int((mask_b & (sp_arr == sp)).sum()) for sp in SUPERPOPS},
            },
            "polarity": {k: v for k, v in pol.items() if not k.startswith("p_der_") and not k.endswith("_indices")},
            "intermediate_classes": sorted({x["intermediate"]["classification"] for x in rec_inters}),
            "akbari_chronology": ak_chron,
            "akbari_trajectory": ak_traj,
            "akbari_geo_test": geo_test_ak,
            "akbari_temp_test": temp_test_ak,
            "atlas_chronology": at_chron,
            "atlas_geo_test": geo_test_at,
            "atlas_temp_test": temp_test_at,
            "stage_c_pedigree": ped_sum,
            "ancient_diploid_101": dp_res,
            "akbari_survival_full": ak_surv_full,
            "akbari_survival_interior": ak_surv_int,
            "diploid_survival": dp_surv,
            "genes": sc["genes"],
            "archaic_supp_overlaps": sc["archaic_supp_overlaps"],
            "sweep_overlaps": sc["sweep_overlaps"],
            "closure": closure,
            "_null_temp_ak": {"indices": ab_ak_ix, "is_a": ak_is_a, "regs": ak_regs} if temp_test_ak.get("testable") else None,
        }
        out_detail[did] = {
            "al_bps": al_bps,
            "rec_inters": rec_inters,
            "akbari_trajectory": ak_traj,
            "akbari_survival_full": ak_surv_full,
            "akbari_survival_interior": ak_surv_int,
            "diploid_survival": dp_surv,
        }

    # =========================================================================
    # MODULE 2: Wide-catalog cohesion backfill (`br_full_f4_688` + HWE paralog)
    # =========================================================================
    wide_backfill: dict[str, Any] = {}
    for witem in wide_loci:
        lid = witem["locus_id"]
        pd = witem["prim_def"]
        a_cols = [int(c) for c in pd["ext_a_cols"]]
        b_cols = [int(c) for c in pd["ext_b_cols"]]
        a_fs = [int(int(st) == minor_by_col[c]) for c, st in zip(a_cols, pd["ext_a_states"], strict=True)]
        b_fs = [int(int(st) == minor_by_col[c]) for c, st in zip(b_cols, pd["ext_b_states"], strict=True)]

        by_bp_w: dict[int, dict[str, Any]] = {int(m["bp"]): dict(m) for m in witem["branch_markers"]}
        for col, req_a1 in zip(a_cols, a_fs, strict=True):
            _, bp, a1, a2 = markers_info[col]
            if bp not in by_bp_w:
                by_bp_w[bp] = {"bp": bp, "alleles": (a1, a2), "eff_sign": 1 if req_a1 == 1 else -1, "side": "inside"}
        for col, req_a1 in zip(b_cols, b_fs, strict=True):
            _, bp, a1, a2 = markers_info[col]
            if bp not in by_bp_w:
                by_bp_w[bp] = {"bp": bp, "alleles": (a1, a2), "eff_sign": -1 if req_a1 == 1 else 1, "side": "inside"}

        full_rows, int_gts, int_bps = [], [], []
        for bp in sorted(by_bp_w):
            m = by_bp_w[bp]
            a1, a2 = m["alleles"]
            vec, dos = _p3_first(bp, a1, a2)
            if vec is None or dos is None:
                continue
            es = int(m["eff_sign"])
            a_match = vec if es > 0 else (1 - vec).astype(np.int8)
            full_rows.append(a_match)
            if m["side"] == "inside":
                int_gts.append(dos)
                int_bps.append(bp)

        if len(full_rows) >= 2:
            full_mat = np.stack(full_rows, axis=0)
            full_reg = compute_haplotype_regime_metrics(
                full_mat, superpops=hap_sps, target_sp_counts=male_sp_counts,
                min_maf=0.02, min_gamete=2, seed_label=f"brfull|{lid}",
            )
            br_full_f4_688 = full_reg["matched_n"]["f_4gam"]
            br_full_dp_688 = full_reg["matched_n"]["mean_dprime"]
        else:
            br_full_f4_688 = None
            br_full_dp_688 = None

        hwe_w = (
            hwe_paralog_audit(np.stack(int_gts, axis=0), donor_sp_1399, int_bps)
            if int_gts
            else {
                "n_markers": 0, "n_tested_markers": 0, "min_fis": None, "min_p_hwe_excess": None,
                "n_flagged_markers": 0, "paralog_hwe_flag": False, "flagged_markers": [],
            }
        )
        wide_backfill[lid] = {
            "locus_id": lid,
            "cohort": witem["cohort"],
            "chrom": chrom,
            "n_br_full_aligned": len(full_rows),
            "n_br_int_aligned": len(int_gts),
            "br_full_f4_688": br_full_f4_688,
            "br_full_dprime_688": br_full_dp_688,
            "hwe_min_fis": hwe_w["min_fis"],
            "hwe_min_p_excess": hwe_w["min_p_hwe_excess"],
            "hwe_n_tested": hwe_w["n_tested_markers"],
            "hwe_n_flagged": hwe_w["n_flagged_markers"],
            "paralog_hwe_flag": bool(hwe_w["paralog_hwe_flag"]),
        }

    return {
        "chrom": chrom,
        "mini_y": out_my,
        "detail": out_detail,
        "wide_backfill": wide_backfill,
        "epo_val_sites": epo_val_sites,
        "timing_s": round(time.monotonic() - t0, 3),
    }


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(1 <= args.workers <= 16, "Choose 1..16 workers")
    check(toolkit_versions() == VERSIONS, "Toolkit version mismatch")

    verify(HERE / "MINI_Y_TROUGH_BIOGRAPHIES_DESIGN.md", DESIGN_PIN)
    verify(args.trough_detail, TROUGH_DETAIL_PIN)
    verify(args.partition, PARTITION_PIN)
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    for item in read_tsv(args.source / "checksums.tsv"):
        verify(args.source / "outputs" / item["file"], item["sha256"])
    verify(args.akbari_release_dir / "context/akbari/people.tsv", AKBARI_PEOPLE_PIN)
    verify(HERE / "akbari_pedigree_summary.tsv", PEDIGREE_TRIO_PIN)
    verify(args.first_degree_pairs, FIRST_DEGREE_PIN)
    verify(args.chrx_h5, CHRX_H5_PIN)
    verify(args.epo_tar_bz2, EPO_TAR_PIN)
    verify(args.archaic_panel, ARCHAIC_PANEL_PIN)
    verify(args.markers_snp, MARKERS_SNP_PIN)
    verify(args.myf_ledger, MYF_LEDGER_PIN)
    verify(args.dens_markers, DENS_MARKERS_PIN)
    verify(args.stage_e_ledger, STAGE_E_LEDGER_PIN)
    verify(args.stage_e_dens_markers, STAGE_E_DENS_PIN)

    chroms = _parse_chroms(args.chroms)
    serial_chroms = _parse_chroms(args.verify_serial_chroms) if args.verify_serial_chroms else []
    chrom_set = set(chroms)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.archive_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load 1000G clean donors + exact N=688 male superpop counts
    _, clean_donors = phase3.donors(args.phase_root, args.phase_manifest, genomes=True)
    superpop_by_sample = {r["sample"]: r["super_pop"] for r in read_tsv(args.phase_root / "population.tsv")}
    with h5py.File(args.chrx_h5, "r") as hf:
        raw_sm = [x.decode("ascii") if isinstance(x, bytes) else str(x) for x in hf["samples"][:]]
        s2i = {sm: i for i, sm in enumerate(raw_sm)}
        gt100 = hf["calldata/GT"][100]
        male_sp_counts = {sp: 0 for sp in SUPERPOPS}
        for sm in clean_donors:
            if gt100[s2i[sm], 1] == -1:
                male_sp_counts[superpop_by_sample[sm]] += 1
    check(sum(male_sp_counts.values()) == 688, "Unexpected clean male count")

    # 2. Load frozen 200 mini-Y near-limit trough families
    with gzip.open(args.trough_detail, "rt", encoding="utf-8") as f:
        td = json.loads(f.read())
    my_scored = [x for x in td["branched_scored"] if x["regime"]["regime"] == "mini_y_near_limit"]
    check(len(my_scored) == 200, f"Expected 200 mini-Y trough families, got {len(my_scored)}")

    my_loci_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    epo_sites_by_chrom: dict[int, set[int]] = defaultdict(set)
    for sc in sorted(my_scored, key=lambda x: (int(x["chrom"]), int(x["start_bp"]), x["def_id"])):
        ch = int(sc["chrom"])
        if ch not in chrom_set:
            continue
        bd = td["branched_detail"][sc["def_id"]]
        my_loci_by_chrom[ch].append({"scored": sc, "detail": bd})
        for m in bd["ext_a"] + bd["ext_b"] + bd["densified_markers"]:
            epo_sites_by_chrom[ch].add(int(m["bp"]))

    # 3. Load Atlas markers.snp, native map, catalog, reference minor_by_col, and 8,586 Atlas representatives
    markers_info: dict[int, tuple[int, int, str, str]] = {}
    hist_by_cbp: dict[tuple[int, int, str, str], int] = {}
    with args.markers_snp.open("rb") as f:
        for col, line in enumerate(f):
            _, cs, _, bp, a1, a2 = line.split()
            if cs.isdigit():
                ci = int(cs)
                if ci in chrom_set:
                    bpi, s1, s2 = int(bp), a1.decode(), a2.decode()
                    markers_info[col] = (ci, bpi, s1, s2)
                    hist_by_cbp[(ci, bpi, s1, s2)] = col

    native_by_cbp: dict[tuple[int, int], int] = {}
    with args.native_map.open("rb") as f:
        for nc, line in enumerate(f):
            _, cs, _, bp, _, _ = line.split()
            if cs.isdigit() and int(cs) in chrom_set:
                native_by_cbp[(int(cs), int(bp))] = nc

    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    ref_rows = np.array([data.cohort.members[i].panel_row for i in data.cohort.reference], dtype=np.int64)
    minor_by_col: dict[int, int] = {}
    for ch in chroms:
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

    # 4. Load non-reserve Akbari partial-UDG test representatives (4,204) AND Stage C non-reserve pedigree members (0 reserve!)
    part_rows = read_tsv(args.partition)
    part_map = {r["assay"]: (r["component"], r["role"]) for r in part_rows}
    reserve_assays = {r["assay"] for r in part_rows if r["role"] == "reserve"}
    reserve_comps = {r["component"] for r in part_rows if r["role"] == "reserve"}
    check(len(reserve_comps) == 1637, f"Expected 1,637 reserve components, got {len(reserve_comps)}")

    ak_people = {r["genetic_id"]: r for r in read_tsv(args.akbari_release_dir / "context/akbari/people.tsv")}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs/capture.tsv")}
    native_ind_ids = [line.split()[0] for line in args.native_map.with_suffix(".ind").read_text(encoding="utf-8").splitlines()]
    native_total_ind = len(native_ind_ids)
    native_ind_row = {k: int(r["source_row"]) - 1 for k, r in capture.items()}
    check(all(native_ind_ids[row] == capture[k]["genetic_id"] for k, row in native_ind_row.items()), "Native ind mismatch")

    test_ids = sorted(g for g, (_, role) in part_map.items() if role == "test" and g in native_ind_row and g in ak_people)
    check(len(test_ids) == 4909, f"Expected 4,909 test reps, got {len(test_ids)}")
    check(not any(g in reserve_assays for g in test_ids), "Reserve leaked into test_ids")
    par_ids = [g for g in test_ids if ak_people[g]["udg"] == "partial" and ak_people[g]["tv_only_guard"] == "0"]
    check(len(par_ids) == 4204, f"Expected 4,204 partial-UDG test reps, got {len(par_ids)}")

    ak_state = {
        "native_total_ind": native_total_ind,
        "par_ids": par_ids,
        "par_src_rows": [native_ind_row[g] for g in par_ids],
        "par_meta": [
            {
                "genetic_id": g,
                "country": ak_people[g].get("site", ""),
                "region": ak_people[g]["region"],
                "mean_ce": float(ak_people[g]["mean_ce"]),
            }
            for g in par_ids
        ],
    }

    # Stage C non-reserve pedigrees (trios, PO, FS) strictly filtered to partial-UDG & zero reserve!
    def _is_nonres_par(gid: str) -> bool:
        if gid in reserve_assays:
            raise RuntimeError(f"Reserve member found in Stage C pedigree: {gid}")
        p = ak_people.get(gid)
        return (gid in native_ind_row) and (p is not None) and (p["udg"] == "partial") and (p["tv_only_guard"] == "0")

    trio_rows = read_tsv(HERE / "akbari_pedigree_summary.tsv")
    with gzip.open(args.first_degree_pairs, "rt", encoding="utf-8") as f:
        fd_rows = list(csv.DictReader(f, delimiter="\t"))

    ped_gids_set: set[str] = set()
    valid_trios: list[tuple[str, str, str]] = []
    for r in trio_rows:
        c, fa, mo = r["child"], r["father"], r["mother"]
        check(c not in reserve_assays and fa not in reserve_assays and mo not in reserve_assays, "Reserve member in trio")
        if _is_nonres_par(c) and _is_nonres_par(fa) and _is_nonres_par(mo):
            valid_trios.append((c, fa, mo))
            ped_gids_set.update((c, fa, mo))

    valid_po: list[tuple[str, str]] = []
    valid_fs: list[tuple[str, str]] = []
    for r in fd_rows:
        a, b, cl = r["a"], r["b"], r["class"]
        check(a not in reserve_assays and b not in reserve_assays, "Reserve member in first_degree_pairs")
        if cl not in ("PO", "FS"):
            continue
        if _is_nonres_par(a) and _is_nonres_par(b):
            if cl == "PO":
                valid_po.append((a, b))
            else:
                valid_fs.append((a, b))
            ped_gids_set.update((a, b))

    ped_gids = sorted(ped_gids_set)
    ped_g2i = {g: i for i, g in enumerate(ped_gids)}
    ped_state = {
        "n_ped_individuals": len(ped_gids),
        "n_partial_trios": len(valid_trios),
        "n_partial_po": len(valid_po),
        "n_partial_fs": len(valid_fs),
        "src_rows": [native_ind_row[g] for g in ped_gids],
        "trio_idx": [(ped_g2i[c], ped_g2i[fa], ped_g2i[mo]) for c, fa, mo in valid_trios],
        "po_idx": [(ped_g2i[a], ped_g2i[b]) for a, b in valid_po],
        "fs_idx": [(ped_g2i[a], ped_g2i[b]) for a, b in valid_fs],
    }

    # 5. Assemble all 102 wide-catalog loci for Module 2 backfill (verbatim from historical_biographies.py)
    dens_loci = read_tsv(HERE / "branch_densification_loci.tsv")
    tax_rows = read_tsv(HERE / "family_taxonomy_loci.tsv")
    tax_by_loc = {r["locus_id"]: r for r in tax_rows}
    cfg_chr1 = [r for r in read_tsv(HERE / "configuration_markers.tsv") if int(r["chrom"]) == 1 and r["status"] == "passed"]

    with gzip.open(args.myf_ledger, "rt", encoding="utf-8") as f:
        myf = json.loads(f.read())
    t2b_myf: dict[str, dict[str, Any]] = {}
    for dname in ("AB|real", "BA|real"):
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in myf[dname][tier]:
                t2b_myf.setdefault(r["id"], r)

    with gzip.open(args.stage_e_ledger, "rt", encoding="utf-8") as f:
        se_led = json.loads(f.read())
    t2b_se: dict[str, dict[str, Any]] = {
        r["id"]: r for fam in ("tier2b_clear", "tier2b_coldspot") for r in se_led["admitted_real"][fam]
    }

    raw_dens_d: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with gzip.open(args.dens_markers, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["passed"] == "1" and r["non_palindromic"] == "1":
                al = r["alleles"].replace("/", "")
                raw_dens_d[r["locus_id"]].append({
                    "bp": int(r["bp"]), "alleles": (al[0], al[1]), "sign": int(r["sign"]),
                    "def_id": r["def_id"], "arm": r["arm"], "side": r["side"], "chrom": int(r["chrom"]),
                })

    raw_dens_e: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with gzip.open(args.stage_e_dens_markers, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            al = r["alleles"].replace("/", "")
            raw_dens_e[r["locus_id"]].append({
                "bp": int(r["bp"]), "alleles": (al[0], al[1]), "eff_sign": int(r["sign"]),
                "arm": r["arm"], "side": r["side"],
            })

    def _def_ab_sets(rec: dict[str, Any]) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
        return (
            {(int(c), int(s)) for c, s in zip(rec["ext_a_cols"], rec["ext_a_states"], strict=True)},
            {(int(c), int(s)) for c, s in zip(rec["ext_b_cols"], rec["ext_b_states"], strict=True)},
        )

    wide_loci_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for row in sorted(dens_loci, key=lambda r: (int(r["chrom"]), int(r["start_bp"]), r["locus_id"])):
        ch = int(row["chrom"])
        if ch not in chrom_set:
            continue
        lid = row["locus_id"]
        is_tiera = (int(row["any_both"]) == 1 or int(row["any_diploid_both"]) == 1)
        prim_id = tax_by_loc[lid]["primary_def_id"]
        prim_def = t2b_myf[prim_id]
        pa_s, pb_s = _def_ab_sets(prim_def)
        sec_orient: dict[str, int | None] = {prim_id: 1}
        for m in raw_dens_d[lid]:
            did_m = m["def_id"]
            if did_m in sec_orient:
                continue
            dr = t2b_myf.get(did_m)
            if dr is None:
                sec_orient[did_m] = None
                continue
            sa, sb = _def_ab_sets(dr)
            same_sc = len(sa & pa_s) + len(sb & pb_s)
            flip_sc = len(sa & pb_s) + len(sb & pa_s)
            sec_orient[did_m] = 1 if same_sc > flip_sc else (-1 if flip_sc > same_sc else None)
        dedup: dict[int, dict[str, Any]] = {}
        for m in raw_dens_d[lid]:
            ori = sec_orient.get(m["def_id"])
            if ori is None:
                continue
            bp = m["bp"]
            if bp in dedup and m["def_id"] != prim_id:
                continue
            dedup[bp] = {"bp": bp, "alleles": m["alleles"], "eff_sign": int(m["sign"]) * ori, "side": m["side"]}
        wide_loci_by_chrom[ch].append({
            "locus_id": lid,
            "cohort": "tier_a_30" if is_tiera else "stage_d_other_41",
            "prim_def": prim_def,
            "branch_markers": [dedup[bp] for bp in sorted(dedup)],
        })

    for row in sorted([r for r in tax_rows if r["cohort"] == "stage_e_novel"], key=lambda r: (int(r["chrom"]), int(r["start_bp"]), r["locus_id"])):
        ch = int(row["chrom"])
        if ch not in chrom_set:
            continue
        lid = row["locus_id"]
        wide_loci_by_chrom[ch].append({
            "locus_id": lid,
            "cohort": "stage_e_novel_30",
            "prim_def": t2b_se[row["primary_def_id"]],
            "branch_markers": raw_dens_e[lid],
        })

    if 1 in chrom_set:
        br_6600 = t2b_myf["br_66002b236f45fdd15809"]
        pa_66, pb_66 = _def_ab_sets(br_6600)
        c66_m: list[dict[str, Any]] = []
        for mr in cfg_chr1:
            al_s = mr["alleles"].strip()
            if len(al_s) != 2:
                continue
            did_m = mr["definition"]
            ori = 1
            if did_m != "br_66002b236f45fdd15809" and did_m in t2b_myf:
                sa, sb = _def_ab_sets(t2b_myf[did_m])
                ori = 1 if (len(sa & pa_66) + len(sb & pb_66)) >= (len(sa & pb_66) + len(sb & pa_66)) else -1
            fav = mr["first_favors"].strip()
            if fav in ("A", "B"):
                c66_m.append({"bp": int(mr["bp"]), "alleles": (al_s[0], al_s[1]), "eff_sign": (1 if fav == "A" else -1) * ori, "side": mr["side"].strip()})
        wide_loci_by_chrom[1].append({
            "locus_id": "comp_1_66002b23",
            "cohort": "companion_1",
            "prim_def": br_6600,
            "branch_markers": c66_m,
        })

    # 6. Load warm EPO bases, archaic panel, and 101-diploid manifest
    epo_bases = _load_epo_bases(args.epo_tar_bz2, epo_sites_by_chrom, args.epo_cache)
    with np.load(args.archaic_panel, allow_pickle=False) as za:
        arch_names = [str(x) for x in za["names"].tolist()]
        arch_dosages = za["dosages"]
    arch_idx = {n: i for i, n in enumerate(arch_names)}
    dp_people = json.loads(args.diploid_manifest.read_text(encoding="utf-8"))["people"]

    _SHARED.clear()
    _SHARED.update(
        my_loci_by_chrom=my_loci_by_chrom,
        wide_loci_by_chrom=wide_loci_by_chrom,
        phase_root=args.phase_root,
        clean_donors=clean_donors,
        superpop_by_sample=superpop_by_sample,
        male_sp_counts=male_sp_counts,
        markers_info=markers_info,
        minor_by_col=minor_by_col,
        hist_by_cbp=hist_by_cbp,
        native_by_cbp=native_by_cbp,
        epo_bases=epo_bases,
        arch_dosages=arch_dosages,
        arch_idx=arch_idx,
        packed=data.packed,
        at_rows=at_rows,
        at_meta=at_meta,
        ak_state=ak_state,
        ped_state=ped_state,
        native_geno=args.native_map.with_suffix(".geno"),
        diploid_dir=args.diploid_dir,
        dp_people=dp_people,
    )

    # 7. Execute across chromosomes (parallel fork pool + byte-identical serial parity check)
    workers = max(1, min(args.workers, len(chroms)))
    if workers > 1 and len(chroms) > 1:
        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
            res_list = list(ex.map(_score_chrom, chroms))
    else:
        res_list = [_score_chrom(c) for c in chroms]
    res_by_c = {r["chrom"]: r for r in res_list}

    serial_check: dict[str, Any] = {}
    for sc_ch in serial_chroms:
        if sc_ch not in res_by_c:
            continue
        ser = _score_chrom(sc_ch)
        par_norm = {k: v for k, v in res_by_c[sc_ch].items() if k != "timing_s"}
        ser_norm = {k: v for k, v in ser.items() if k != "timing_s"}
        par_sha = sha256(canonical(par_norm)).hexdigest()
        ser_sha = sha256(canonical(ser_norm)).hexdigest()
        check(par_sha == ser_sha, f"Serial vs worker mismatch on chr{sc_ch}: {par_sha} != {ser_sha}")
        serial_check[f"chr{sc_ch}"] = {"match": True, "sha256": ser_sha}

    # 8. Aggregate results, apply global Holm corrections & 5 global date-shuffled null replays
    all_my: dict[str, Any] = {}
    all_detail: dict[str, Any] = {}
    all_wide_bf: dict[str, Any] = {}
    epo_val_all: list[tuple[int, int, int]] = []
    for ch in chroms:
        rc = res_by_c[ch]
        all_my.update(rc["mini_y"])
        all_detail.update(rc["detail"])
        all_wide_bf.update(rc["wide_backfill"])
        epo_val_all.extend(rc["epo_val_sites"])

    ordered_dids = sorted(all_my, key=lambda d: (all_my[d]["chrom"], all_my[d]["start_bp"], d))

    # Global Holm on Akbari geo + temp tests
    geo_dids = [d for d in ordered_dids if all_my[d]["akbari_geo_test"].get("testable")]
    geo_ps = [float(all_my[d]["akbari_geo_test"]["perm_p"]) for d in geo_dids]
    for d, hp in zip(geo_dids, holm_adjust(geo_ps), strict=True):
        all_my[d]["akbari_geo_test"]["holm_p"] = round(hp, 6)
        all_my[d]["akbari_geo_test"]["holm_pass"] = bool(hp <= 0.05)

    tmp_dids = [d for d in ordered_dids if all_my[d]["akbari_temp_test"].get("testable")]
    tmp_ps = [float(all_my[d]["akbari_temp_test"]["perm_p_two_sided"]) for d in tmp_dids]
    for d, hp in zip(tmp_dids, holm_adjust(tmp_ps), strict=True):
        all_my[d]["akbari_temp_test"]["holm_p"] = round(hp, 6)
        all_my[d]["akbari_temp_test"]["holm_pass"] = bool(hp <= 0.05)

    # 5 global within-region date-shuffled null replays across Akbari partial-UDG test reps
    reg_to_ak_ix: dict[str, list[int]] = defaultdict(list)
    ak_par_dates = [r["mean_ce"] for r in ak_state["par_meta"]]
    for i, r in enumerate(ak_state["par_meta"]):
        if math.isfinite(r["mean_ce"]):
            reg_to_ak_ix[r["region"]].append(i)

    null_temp_holm_passes: list[int] = []
    for rep in range(N_NULL_REPLAYS):
        rng_n = np.random.default_rng(deterministic_seed(f"mini-y-trough-bio-null-temp|{rep}"))
        shuf_dates = list(ak_par_dates)
        for rg, ixs in sorted(reg_to_ak_ix.items()):
            perm = rng_n.permutation(len(ixs))
            orig_d = [ak_par_dates[i] for i in ixs]
            for pos_k, target_i in enumerate(ixs):
                shuf_dates[target_i] = orig_d[int(perm[pos_k])]
        rep_ps: list[float] = []
        for d in tmp_dids:
            nt = all_my[d]["_null_temp_ak"]
            res_n = stratified_temporal_shift_test(
                [shuf_dates[i] for i in nt["indices"]], nt["is_a"], nt["regs"],
                n_perm=N_PERM_ST, seed_label=f"trnulltmp|{rep}|{d}",
            )
            rep_ps.append(float(res_n["perm_p_two_sided"]) if res_n.get("testable") else 1.0)
        null_temp_holm_passes.append(sum(1 for hp in holm_adjust(rep_ps) if hp <= 0.05))

    # Strip internal scratch field
    for d in ordered_dids:
        all_my[d].pop("_null_temp_ak", None)

    # Global Holm on Atlas geo + temp tests (for the 9 Atlas-testable loci)
    at_geo_dids = [d for d in ordered_dids if all_my[d]["atlas_geo_test"].get("testable")]
    for d, hp in zip(at_geo_dids, holm_adjust([float(all_my[d]["atlas_geo_test"]["perm_p"]) for d in at_geo_dids]), strict=True):
        all_my[d]["atlas_geo_test"]["holm_p"] = round(hp, 6)
        all_my[d]["atlas_geo_test"]["holm_pass"] = bool(hp <= 0.05)
    at_tmp_dids = [d for d in ordered_dids if all_my[d]["atlas_temp_test"].get("testable")]
    for d, hp in zip(at_tmp_dids, holm_adjust([float(all_my[d]["atlas_temp_test"]["perm_p_two_sided"]) for d in at_tmp_dids]), strict=True):
        all_my[d]["atlas_temp_test"]["holm_p"] = round(hp, 6)
        all_my[d]["atlas_temp_test"]["holm_pass"] = bool(hp <= 0.05)

    # EPO concordance gate
    epo_dedup = {c: (t1, t2) for c, t1, t2 in epo_val_all}
    t1_arr = np.array([v[0] for v in epo_dedup.values()], dtype=np.int8) if epo_dedup else np.zeros(0, dtype=np.int8)
    t2_arr = np.array([v[1] for v in epo_dedup.values()], dtype=np.int8) if epo_dedup else np.zeros(0, dtype=np.int8)
    if int(((t1_arr >= 0) & (t2_arr >= 0)).sum()) > 0:
        _, _, epo_val = validate_tier2_ancestral(t1_arr, t2_arr)
    else:
        epo_val = {"n_both": 0, "concordance": None}

    # Cross-check Module 2 backfill against mini_x_autosomal_loci.tsv on the 71 Stage D loci
    mx_ref = {r["locus_id"]: float(r["br_full_f4_688"]) for r in read_tsv(HERE / "mini_x_autosomal_loci.tsv") if r.get("br_full_f4_688")}
    bf_deltas = [
        abs(float(all_wide_bf[lid]["br_full_f4_688"]) - mx_ref[lid])
        for lid in all_wide_bf
        if lid in mx_ref and all_wide_bf[lid]["br_full_f4_688"] is not None
    ]

    # 9. Write compact TSVs, compressed detail archive, and JSON summary
    cat_tsv = args.out_dir / "mini_y_trough_biographies_catalog.tsv"
    sp_tsv = args.out_dir / "mini_y_trough_biographies_spatiotemporal.tsv"
    surv_tsv = args.out_dir / "mini_y_trough_biographies_survival.tsv"
    bf_tsv = args.out_dir / "wide_catalog_cohesion_backfill.tsv"

    with cat_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "def_id", "chrom", "start_bp", "end_bp", "span_bp", "trough_class", "catalog_overlap",
            "overlap_loci", "trough_rate_native", "n_br_int", "n_br_full", "br_int_f4_688",
            "br_int_dprime_688", "recomb_frac_int", "ab_frac", "win_f4_688", "br_full_f4_688",
            "p3_a", "p3_b", "p3_ab", "core_der_frac", "split_topology", "archaic_status",
            "age_polarity", "n_closed_core_questions", "ak_a_n", "ak_b_n", "ak_a_min_ce", "ak_b_min_ce",
            "at_3part", "at_a_sites", "at_b_sites", "at_a_min_ce", "at_b_min_ce",
            "dp_a_certain", "dp_b_certain", "dp_a_min_ce", "dp_b_min_ce",
            "trio_tx_a", "trio_tx_b", "po_both_a", "po_both_b", "fs_opp_seg",
            "ak_geo_holm_pass", "ak_temp_holm_pass", "surv_full_a_min_ce", "surv_full_b_min_ce",
            "surv_int_a_min_ce", "surv_int_b_min_ce", "genes",
        ])
        for d in ordered_dids:
            r = all_my[d]
            m6 = r["metrics_688"]
            pol = r["polarity"]
            akc = r["akbari_chronology"]
            atc = r["atlas_chronology"]
            dpr = r["ancient_diploid_101"]
            ped_r = r["stage_c_pedigree"]
            sf = r["akbari_survival_full"]["by_class"]
            si = r["akbari_survival_interior"]["by_class"]
            w.writerow([
                d, r["chrom"], r["start_bp"], r["end_bp"], r["span_bp"], r["trough_class"],
                r["catalog_overlap"], ",".join(r["overlap_loci"]), r["trough_rate_native"],
                r["n_br_int"], r["n_br_full"], m6["br_int_f4"], m6["br_int_dprime"],
                m6["recomb_frac_int"], m6["ab_frac"], m6["win_f4"], m6["br_full_f4"],
                r["phase3"]["a_copies"], r["phase3"]["b_copies"], r["phase3"]["ab_copies"],
                "" if r["core_der_frac"] is None else r["core_der_frac"],
                pol["split_topology"], pol["archaic_status"], pol["age_polarity"],
                r["closure"]["n_closed_core_questions"],
                akc["a_attr"]["n_components"], akc["b_attr"]["n_components"],
                "" if akc["a_attr"]["min_ce"] is None else akc["a_attr"]["min_ce"],
                "" if akc["b_attr"]["min_ce"] is None else akc["b_attr"]["min_ce"],
                int(atc["full_3part_aligned"]), atc["a_attr"]["n_sites"], atc["b_attr"]["n_sites"],
                "" if atc["a_attr"]["min_ce"] is None else atc["a_attr"]["min_ce"],
                "" if atc["b_attr"]["min_ce"] is None else atc["b_attr"]["min_ce"],
                dpr["branch_a"]["certain_rival_excluded"], dpr["branch_b"]["certain_rival_excluded"],
                "" if dpr["branch_a"]["earliest_rival_excluded_ce"] is None else dpr["branch_a"]["earliest_rival_excluded_ce"],
                "" if dpr["branch_b"]["earliest_rival_excluded_ce"] is None else dpr["branch_b"]["earliest_rival_excluded_ce"],
                ped_r["trio_tx_a"], ped_r["trio_tx_b"], ped_r["po_both_a"], ped_r["po_both_b"], ped_r["fs_opp_seg"],
                int(bool(r["akbari_geo_test"].get("holm_pass"))),
                int(bool(r["akbari_temp_test"].get("holm_pass"))),
                sf["A_intact"]["earliest_ce"] if "A_intact" in sf else "",
                sf["B_intact"]["earliest_ce"] if "B_intact" in sf else "",
                si["A_intact"]["earliest_ce"] if "A_intact" in si else "",
                si["B_intact"]["earliest_ce"] if "B_intact" in si else "",
                ",".join(r["genes"]["genes"][:8]),
            ])

    with sp_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "def_id", "chrom", "start_bp", "end_bp", "archaic_status", "ak_a_n", "ak_b_n",
            "ak_a_min_ce", "ak_a_earliest_id", "ak_a_earliest_region",
            "ak_b_min_ce", "ak_b_earliest_id", "ak_b_earliest_region",
            "ak_geo_chi2", "ak_geo_p", "ak_geo_holm", "ak_geo_pass",
            "ak_temp_shift_yr", "ak_temp_p", "ak_temp_holm", "ak_temp_pass",
            "at_3part", "at_a_min_ce", "at_b_min_ce", "at_geo_holm", "at_temp_holm",
            "trio_tx_a", "trio_tx_b", "po_both_a", "po_both_b", "fs_opp_seg",
        ])
        for d in ordered_dids:
            r = all_my[d]
            akc = r["akbari_chronology"]
            atc = r["atlas_chronology"]
            gt = r["akbari_geo_test"]
            tt = r["akbari_temp_test"]
            agt = r["atlas_geo_test"]
            att = r["atlas_temp_test"]
            ped_r = r["stage_c_pedigree"]
            ea = akc["a_attr"]["earliest"] or {}
            eb = akc["b_attr"]["earliest"] or {}
            w.writerow([
                d, r["chrom"], r["start_bp"], r["end_bp"], r["polarity"]["archaic_status"],
                akc["a_attr"]["n_components"], akc["b_attr"]["n_components"],
                "" if akc["a_attr"]["min_ce"] is None else akc["a_attr"]["min_ce"],
                ea.get("genetic_id", ""), ea.get("region", ""),
                "" if akc["b_attr"]["min_ce"] is None else akc["b_attr"]["min_ce"],
                eb.get("genetic_id", ""), eb.get("region", ""),
                gt.get("chi2_stat") if gt.get("chi2_stat") is not None else "",
                gt.get("perm_p") if gt.get("perm_p") is not None else "",
                gt.get("holm_p", ""), int(bool(gt.get("holm_pass"))),
                tt.get("delta_ce_a_minus_b") if tt.get("delta_ce_a_minus_b") is not None else "",
                tt.get("perm_p_two_sided") if tt.get("perm_p_two_sided") is not None else "",
                tt.get("holm_p", ""), int(bool(tt.get("holm_pass"))),
                int(atc["full_3part_aligned"]),
                "" if atc["a_attr"]["min_ce"] is None else atc["a_attr"]["min_ce"],
                "" if atc["b_attr"]["min_ce"] is None else atc["b_attr"]["min_ce"],
                agt.get("holm_p", ""), att.get("holm_p", ""),
                ped_r["trio_tx_a"], ped_r["trio_tx_b"], ped_r["po_both_a"], ped_r["po_both_b"], ped_r["fs_opp_seg"],
            ])

    with surv_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "def_id", "chrom", "tier", "haplotype_class", "n_ancient_matches", "n_unique_hap_matches",
            "n_regions", "earliest_ce", "earliest_id", "earliest_region", "earliest_n_obs",
            "earliest_n_total", "earliest_living_copies", "earliest_het_bound",
        ])
        for d in ordered_dids:
            r = all_my[d]
            for tname, surv in (
                ("akbari_full_span", r["akbari_survival_full"]),
                ("akbari_interior_island", r["akbari_survival_interior"]),
                ("diploid_101_forced", r["diploid_survival"]),
            ):
                for cls, info in sorted(surv.get("by_class", {}).items()):
                    ex = info["earliest_examples"][0] if info.get("earliest_examples") else {}
                    w.writerow([
                        d, r["chrom"], tname, cls, info["n_ancient_matches"], info["n_unique_hap_matches"],
                        info["n_regions"], info["earliest_ce"], ex.get("genetic_id", ""), ex.get("region", ""),
                        ex.get("n_obs", ""), ex.get("n_total", ""), ex.get("living_copies", ""),
                        ex.get("het_chance_bound", ""),
                    ])

    ordered_wids = sorted(all_wide_bf, key=lambda l: (all_wide_bf[l]["chrom"], l))
    with bf_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow([
            "locus_id", "cohort", "chrom", "n_br_full_aligned", "n_br_int_aligned",
            "br_full_f4_688", "br_full_dprime_688", "hwe_min_fis", "hwe_min_p_excess",
            "hwe_n_tested", "hwe_n_flagged", "paralog_hwe_flag",
        ])
        for lid in ordered_wids:
            b = all_wide_bf[lid]
            w.writerow([
                lid, b["cohort"], b["chrom"], b["n_br_full_aligned"], b["n_br_int_aligned"],
                "" if b["br_full_f4_688"] is None else b["br_full_f4_688"],
                "" if b["br_full_dprime_688"] is None else b["br_full_dprime_688"],
                "" if b["hwe_min_fis"] is None else b["hwe_min_fis"],
                "" if b["hwe_min_p_excess"] is None else b["hwe_min_p_excess"],
                b["hwe_n_tested"], b["hwe_n_flagged"], int(b["paralog_hwe_flag"]),
            ])

    detail_gz = args.archive_dir / "mini_y_trough_biographies_detail.json.gz"
    detail_sha = _write_gz_deterministic(
        detail_gz,
        canonical({"design_sha256": DESIGN_PIN, "reserve_spent": 0, "loci_detail": all_detail}),
    )

    # Aggregate summary metrics
    closure_counts = dict(sorted(Counter(str(all_my[d]["closure"]["n_closed_core_questions"]) for d in ordered_dids).items()))
    topo_counts = dict(sorted(Counter(all_my[d]["polarity"]["split_topology"] for d in ordered_dids).items()))
    arch_counts = dict(sorted(Counter(all_my[d]["polarity"]["archaic_status"] for d in ordered_dids).items()))
    age_counts = dict(sorted(Counter(all_my[d]["polarity"]["age_polarity"] for d in ordered_dids).items()))

    ak_geo_passes = [d for d in ordered_dids if all_my[d]["akbari_geo_test"].get("holm_pass")]
    ak_tmp_passes = [d for d in ordered_dids if all_my[d]["akbari_temp_test"].get("holm_pass")]

    surv_full_both = sum(
        1 for d in ordered_dids
        if "A_intact" in all_my[d]["akbari_survival_full"]["by_class"]
        and "B_intact" in all_my[d]["akbari_survival_full"]["by_class"]
    )
    surv_full_any = sum(
        1 for d in ordered_dids
        if any(k in all_my[d]["akbari_survival_full"]["by_class"] for k in ("A_intact", "B_intact"))
    )
    surv_int_both = sum(
        1 for d in ordered_dids
        if "A_intact" in all_my[d]["akbari_survival_interior"]["by_class"]
        and "B_intact" in all_my[d]["akbari_survival_interior"]["by_class"]
    )
    surv_int_any = sum(
        1 for d in ordered_dids
        if any(k in all_my[d]["akbari_survival_interior"]["by_class"] for k in ("A_intact", "B_intact"))
    )
    surv_dp_any = sum(1 for d in ordered_dids if all_my[d]["diploid_survival"]["n_matched_class_unanimous"] > 0)

    ped_totals = {
        "n_partial_trios": ped_state["n_partial_trios"],
        "n_partial_po": ped_state["n_partial_po"],
        "n_partial_fs": ped_state["n_partial_fs"],
        "loci_with_trio_tx_any": sum(1 for d in ordered_dids if (all_my[d]["stage_c_pedigree"]["trio_tx_a"] + all_my[d]["stage_c_pedigree"]["trio_tx_b"]) > 0),
        "loci_with_trio_tx_both": sum(1 for d in ordered_dids if all_my[d]["stage_c_pedigree"]["trio_tx_a"] > 0 and all_my[d]["stage_c_pedigree"]["trio_tx_b"] > 0),
        "total_trio_tx_a": sum(all_my[d]["stage_c_pedigree"]["trio_tx_a"] for d in ordered_dids),
        "total_trio_tx_b": sum(all_my[d]["stage_c_pedigree"]["trio_tx_b"] for d in ordered_dids),
        "loci_with_po_both_branches": sum(1 for d in ordered_dids if all_my[d]["stage_c_pedigree"]["po_both_a"] > 0 and all_my[d]["stage_c_pedigree"]["po_both_b"] > 0),
        "total_po_both_a": sum(all_my[d]["stage_c_pedigree"]["po_both_a"] for d in ordered_dids),
        "total_po_both_b": sum(all_my[d]["stage_c_pedigree"]["po_both_b"] for d in ordered_dids),
        "loci_with_fs_opp_seg": sum(1 for d in ordered_dids if all_my[d]["stage_c_pedigree"]["fs_opp_seg"] > 0),
        "total_fs_opp_seg": sum(all_my[d]["stage_c_pedigree"]["fs_opp_seg"] for d in ordered_dids),
    }

    wide_bf_summary = {
        "n_loci": len(ordered_wids),
        "n_br_full_f4_populated": sum(1 for b in all_wide_bf.values() if b["br_full_f4_688"] is not None),
        "n_hwe_flagged": sum(1 for b in all_wide_bf.values() if b["paralog_hwe_flag"]),
        "hwe_flagged_loci": sorted(lid for lid, b in all_wide_bf.items() if b["paralog_hwe_flag"]),
        "stage_d_crosscheck_n": len(bf_deltas),
        "stage_d_crosscheck_max_abs_diff": round(max(bf_deltas), 6) if bf_deltas else None,
    }

    summary = {
        "design_sha256": DESIGN_PIN,
        "reserve_spent": 0,
        "chroms": chroms,
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "toolkit": toolkit_versions(),
            "workers": workers,
            "elapsed_s": round(time.monotonic() - started, 3),
        },
        "pins": {
            "trough_detail_gz": TROUGH_DETAIL_PIN,
            "partition_tsv": PARTITION_PIN,
            "native_map": NATIVE_MAP_PIN,
            "pedigree_trios": PEDIGREE_TRIO_PIN,
            "first_degree_pairs": FIRST_DEGREE_PIN,
            "epo_tar_bz2": EPO_TAR_PIN,
            "archaic_panel": ARCHAIC_PANEL_PIN,
        },
        "serial_determinism": serial_check,
        "epo_validation": epo_val,
        "module1_summary": {
            "n_mini_y_loci": len(ordered_dids),
            "closure_counts": closure_counts,
            "topology_counts": topo_counts,
            "archaic_counts": arch_counts,
            "age_polarity_counts": age_counts,
            "akbari_geo_testable": len(geo_dids),
            "akbari_geo_holm_pass": len(ak_geo_passes),
            "akbari_temp_testable": len(tmp_dids),
            "akbari_temp_holm_pass": len(ak_tmp_passes),
            "akbari_temp_null_replays": null_temp_holm_passes,
            "atlas_3part_loci": sum(1 for d in ordered_dids if all_my[d]["atlas_chronology"]["full_3part_aligned"]),
            "diploid_both_branches": sum(
                1 for d in ordered_dids
                if all_my[d]["ancient_diploid_101"]["branch_a"]["certain_rival_excluded"] > 0
                and all_my[d]["ancient_diploid_101"]["branch_b"]["certain_rival_excluded"] > 0
            ),
            "pedigree_stage_c": ped_totals,
            "survival_summary": {
                "full_span_both_intact": surv_full_both,
                "full_span_any_intact": surv_full_any,
                "interior_island_both_intact": surv_int_both,
                "interior_island_any_intact": surv_int_any,
                "diploid_101_any_unanimous": surv_dp_any,
            },
        },
        "module2_wide_backfill_summary": wide_bf_summary,
        "artifacts": {
            "catalog_tsv_sha256": file_sha256(cat_tsv),
            "spatiotemporal_tsv_sha256": file_sha256(sp_tsv),
            "survival_tsv_sha256": file_sha256(surv_tsv),
            "wide_backfill_tsv_sha256": file_sha256(bf_tsv),
            "detail_json_gz_bytes": detail_gz.stat().st_size,
            "detail_json_gz_sha256": detail_sha,
        },
        "loci": all_my,
        "wide_backfill": all_wide_bf,
    }

    out_json = args.out_dir / "mini_y_trough_biographies.json"
    out_json.write_bytes(canonical(summary))
    print(
        f"DONE in {summary['runtime']['elapsed_s']}s | mini_y={len(ordered_dids)} | "
        f"closure={closure_counts} | geo_pass={len(ak_geo_passes)}/{len(geo_dids)} "
        f"temp_pass={len(ak_tmp_passes)}/{len(tmp_dids)} null={null_temp_holm_passes} | "
        f"surv_full_both={surv_full_both} surv_int_both={surv_int_both} | "
        f"wide_bf={wide_bf_summary['n_br_full_f4_populated']}/{wide_bf_summary['n_loci']} "
        f"hwe_flagged={wide_bf_summary['n_hwe_flagged']}"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--trough-detail", type=Path, required=True)
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--akbari-release-dir", type=Path, required=True)
    ap.add_argument("--partition", type=Path, required=True)
    ap.add_argument("--source", type=Path, required=True)
    ap.add_argument("--native-map", type=Path, required=True)
    ap.add_argument("--first-degree-pairs", type=Path, required=True)
    ap.add_argument("--phase-root", type=Path, required=True)
    ap.add_argument("--phase-manifest", type=Path, required=True)
    ap.add_argument("--chrx-h5", type=Path, required=True)
    ap.add_argument("--epo-tar-bz2", type=Path, required=True)
    ap.add_argument("--epo-cache", type=Path, default=None)
    ap.add_argument("--archaic-panel", type=Path, required=True)
    ap.add_argument("--markers-snp", type=Path, required=True)
    ap.add_argument("--diploid-dir", type=Path, required=True)
    ap.add_argument("--diploid-manifest", type=Path, required=True)
    ap.add_argument("--myf-ledger", type=Path, required=True)
    ap.add_argument("--dens-markers", type=Path, required=True)
    ap.add_argument("--stage-e-ledger", type=Path, required=True)
    ap.add_argument("--stage-e-dens-markers", type=Path, required=True)
    ap.add_argument("--chroms", type=str, default="1-22")
    ap.add_argument("--verify-serial-chroms", type=str, default="21,22")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--archive-dir", type=Path, required=True)
    run(ap.parse_args())


if __name__ == "__main__":
    main()
