"""Complete 101-family autosomal historical biographies (+ 1 non-overlapping continuity companion).

Implements `audits/HISTORICAL_BIOGRAPHIES_DESIGN.md`:
- Layer 0: Stage E `±100 kb` native-map TV + `partial`-UDG transition densification across
  all `30` Stage E novel Akbari-discovered branched loci (`Roles 0+1` -> `Role 2` Holm <= 0.05
  + `5` within-role marker-shuffled null replays).
- Layer 1: Canonical `DEFINITIONS.md` haplotype regime classification (`mini_y_near_limit`,
  `mini_x`, `broad_window` + `local_branch_island`) at exact `N = 688` superpopulation matching.
- Layer 2: Outgroup rooting (Ensembl GRCh37 `e71` EPO + `Chimp.REF == Gorilla.REF` >= 0.99 gate
  + archaic hominins), 3-clock relative age polarity, recurring intermediate classification,
  and family closure synthesis across all `101` primary loci (`30` Tier A + `41` other Stage D
  + `30` Stage E novel) plus `1` additional companion (`comp_1_66002b23`).
- Layer 3: Prehistoric spatiotemporal trajectories and stratified within-epoch geographic
  divergence + within-region temporal shift permutation tests (globally Holm-adjusted +
  `5` date-shuffled null replays), forced `101`-genome ancient diploids, and Stage C
  Mendelian transmissions.
- Layer 4: Systematic ancient-to-modern exact multi-marker haplotype survival matching
  (dense `partial`-UDG non-reserve Akbari captures + forced homozygous `101`-genome ancient
  diploids), GRCh37 RefSeq protein-coding genes, and archaic/sweep cross-links.

Zero Akbari reserve groups are accessed (`reserve_spent = 0`).
"""
from __future__ import annotations

import argparse
from bisect import bisect_left, bisect_right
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
from scipy.stats import fisher_exact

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
from pattern_atlas.models.family_taxonomy import score_phased_densified_locus
from pattern_atlas.models.historical_biographies import (
    classify_haplotype_regime,
    match_ancient_to_modern_haplotypes,
    stratified_geographic_divergence_test,
    stratified_temporal_shift_test,
    summarize_epoch_trajectory,
)
from pattern_atlas.models.regime_calibration import compute_haplotype_regime_metrics
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research import akbari as ak_lib
from pattern_atlas.research.akbari import canonical, check, verify
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "c6613dfd855178d58b29fb5a21fa5cc6a47898c704ac2372e655766d463b41ae"
MYF_LEDGER_PIN = "a7e31e7707f12b4b11b9153b8db02acb01e3d314cf613bbb4039148d9b2fba7e"
DENS_MARKERS_PIN = "fb114e5c9a241130ef567b60aa890a204b56229154fc6972d8960690700e459a"
STAGE_E_LEDGER_PIN = "b36443ac21846e85539319635d7f1c202782b385303dd68105a1c13c5db9263b"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
CHRX_H5_PIN = "eae21921df71190b7f3be2c9669353092fc12ea4429f530cca9c25163ea2255a"
EPO_TAR_PIN = "5ec0d8bb169ea820f737492ee07e9a3d07063c0e4bc1449e65cc5588043e5a0f"
ARCHAIC_PANEL_PIN = "b8eb3382d1cb740c4a7145cd524646a0fb727c3ac408466b22bf36f89f1ebed0"
REFSEQ_PIN = "25d7be987073d8ecadb042da87837bfc469e432ec044353a5f28c8e9fa893238"
MARKERS_SNP_PIN = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"

NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
TV_PAIRS = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G"), ("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")})
TV_NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G")})
EPOCH_LABELS = ("<-4000", "-4000..-2000", "-2000..-500", "-500..500", "500..1500", ">1500")
SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
PRIMARY_NEAN = ("AltaiNeanderthal.DG", "Vindija.DG", "Chagyrskaya8.DG")
PRIMARY_DEN = ("Denisova3.DG", "Denisova25.SG")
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


def _load_refseq(path: Path) -> dict[int, dict[str, Any]]:
    gene_spans: dict[int, dict[str, tuple[int, int]]] = defaultdict(dict)
    coding: dict[int, set[tuple[int, int]]] = defaultdict(set)
    chrom_strs = {str(c) for c in CHROMS}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if not t[1].startswith("NM_") or t[2][3:] not in chrom_strs:
                continue
            ch, sym = int(t[2][3:]), t[12]
            start, end = int(t[4]) + 1, int(t[5])
            a, b = gene_spans[ch].get(sym, (start, end))
            gene_spans[ch][sym] = (min(start, a), max(end, b))
            for lo, hi in zip(t[9].strip(",").split(","), t[10].strip(",").split(","), strict=True):
                s, e = max(int(lo), int(t[6])) + 1, min(int(hi), int(t[7]))
                if s <= e:
                    coding[ch].add((s, e))
    out: dict[int, dict[str, Any]] = {}
    for ch in CHROMS:
        genes = sorted((a, b, s) for s, (a, b) in gene_spans[ch].items())
        starts = [a for a, _, _ in genes]
        ends = np.maximum.accumulate([b for _, b, _ in genes]).tolist() if genes else []
        c_list = sorted(coding[ch])
        cstart = np.array([a for a, _ in c_list], dtype=np.int64) if c_list else np.zeros(0, dtype=np.int64)
        cend = np.maximum.accumulate([b for _, b in c_list]) if c_list else np.zeros(0, dtype=np.int64)
        out[ch] = {"genes": genes, "starts": starts, "ends": ends, "cstart": cstart, "cend": cend}
    return out


def _refseq_overlap(ann: dict[str, Any], lo: int, hi: int, marker_bps: list[int]) -> dict[str, Any]:
    genes = ann["genes"]
    if not genes:
        return {"n_genes": 0, "genes": [], "n_coding_markers": 0}
    left = bisect_left(ann["ends"], lo)
    right = bisect_right(ann["starts"], hi)
    syms = sorted({s for a, b, s in genes[left:right] if b >= lo and a <= hi})
    n_cod = 0
    cs, ce = ann["cstart"], ann["cend"]
    if len(cs) > 0 and marker_bps:
        p = np.asarray(marker_bps, dtype=np.int64)
        idx = np.searchsorted(cs, p, side="right") - 1
        n_cod = int(((idx >= 0) & (ce[np.maximum(idx, 0)] >= p)).sum())
    return {"n_genes": len(syms), "genes": syms[:15], "n_coding_markers": n_cod}


def _extract_epo_for_sites(
    epo_tar_bz2: Path,
    sites_by_chrom: dict[int, list[tuple[int, str, str]]],
    cache_path: Path | None,
) -> dict[tuple[int, int], tuple[str, str]]:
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


def _densify_stage_e_chrom(chrom: int) -> dict[str, Any]:
    """Layer 0: `±100 kb` TV + `partial`-UDG transition densification for Stage E loci on one chromosome."""
    s = _SHARED
    se_loci = s["stage_e_loci_by_chrom"].get(chrom, [])
    if not se_loci:
        return {"chrom": chrom, "passed_by_loc": {}, "null_counts": [0] * N_NULL_REPLAYS, "rows": []}

    ak = s["ak_state"]
    native_by_c = s["native_snps_by_chrom"][chrom]  # sorted list of (bp, nat_col, a1, a2)
    nat_bps = np.array([x[0] for x in native_by_c], dtype=np.int64)
    markers_info = s["markers_info"]
    minor_by_col = s["minor_by_col"]

    # Gather all needed native columns (defining + +-100 kb candidates) on this chrom
    need_nat_cols: set[int] = set()
    loc_cand_indices: dict[str, list[int]] = {}
    loc_def_specs: dict[str, dict[str, Any]] = {}
    bp_to_nat_idx = {x[0]: i for i, x in enumerate(native_by_c)}

    for item in se_loci:
        lid = item["locus_id"]
        pd = item["prim_def"]
        c_cols = [int(c) for c in pd["core_cols"]]
        a_cols = [int(c) for c in pd["ext_a_cols"]]
        b_cols = [int(c) for c in pd["ext_b_cols"]]
        c_fs = [int(int(st) == minor_by_col[c]) for c, st in zip(c_cols, pd["core_states"], strict=True)]
        a_fs = [int(int(st) == minor_by_col[c]) for c, st in zip(a_cols, pd["ext_a_states"], strict=True)]
        b_fs = [int(int(st) == minor_by_col[c]) for c, st in zip(b_cols, pd["ext_b_states"], strict=True)]

        def _nat_match(cols: list[int], fs: list[int]) -> tuple[list[int], list[int], set[int]]:
            n_cols, n_fs, bps_s = [], [], set()
            for col, req in zip(cols, fs, strict=True):
                _, bp, a1, a2 = markers_info[col]
                bps_s.add(bp)
                ni = bp_to_nat_idx.get(bp)
                if ni is None:
                    continue
                _, nc, na1, na2 = native_by_c[ni]
                if na1 == a1 and na2 == a2:
                    n_cols.append(nc)
                    n_fs.append(req)
                    need_nat_cols.add(nc)
                elif na1 == a2 and na2 == a1:
                    n_cols.append(nc)
                    n_fs.append(1 - req)
                    need_nat_cols.add(nc)
            return n_cols, n_fs, bps_s

        cn_c, cn_f, cbps = _nat_match(c_cols, c_fs)
        an_c, an_f, abps = _nat_match(a_cols, a_fs)
        bn_c, bn_f, bbps = _nat_match(b_cols, b_fs)
        def_bps = cbps | abps | bbps
        loc_def_specs[lid] = {"c_nc": cn_c, "c_f": cn_f, "a_nc": an_c, "a_f": an_f, "b_nc": bn_c, "b_f": bn_f}

        j0 = int(np.searchsorted(nat_bps, item["start_bp"] - 100_000, side="left"))
        j1 = int(np.searchsorted(nat_bps, item["end_bp"] + 100_000, side="right"))
        cands = []
        for idx in range(j0, j1):
            bp, nc, a1, a2 = native_by_c[idx]
            if bp in def_bps or (a1, a2) not in NON_PAL:
                continue
            cands.append(idx)
            need_nat_cols.add(nc)
        loc_cand_indices[lid] = cands

    sorted_nc = sorted(need_nat_cols)
    nc_to_r = {nc: i for i, nc in enumerate(sorted_nc)}
    # Read strictly unrelated non-reserve test reps (4,909 components; 0 reserve!)
    mat_test = _native_rows(s["native_geno"], ak["test_src_rows"], sorted_nc, ak["native_total_ind"])
    r0_all, r1_all, r2_all = ak["test_r0_all"], ak["test_r1_all"], ak["test_r2_all"]
    r0_par, r1_par, r2_par = ak["test_r0_par"], ak["test_r1_par"], ak["test_r2_par"]

    passed_by_loc: dict[str, list[dict[str, Any]]] = {}
    all_rows: list[list[Any]] = []
    null_counts = [0] * N_NULL_REPLAYS

    for item in se_loci:
        lid = item["locus_id"]
        spec = loc_def_specs[lid]
        if not spec["c_nc"] or not spec["a_nc"] or not spec["b_nc"]:
            passed_by_loc[lid] = []
            continue

        def _attr(ncs: list[int], fs: list[int]) -> tuple[np.ndarray, np.ndarray]:
            sub = mat_test[[nc_to_r[nc] for nc in ncs]]
            req = np.asarray(fs, dtype=np.int8)[:, None]
            obs = sub >= 0
            hit = sub == req
            any_ok = (obs.sum(axis=0) >= 1) & ((obs & (~hit)).sum(axis=0) == 0)
            zero = (obs & hit).sum(axis=0) == 0
            return any_ok, zero

        c_ok, _ = _attr(spec["c_nc"], spec["c_f"])
        a_ok, a_z = _attr(spec["a_nc"], spec["a_f"])
        b_ok, b_z = _attr(spec["b_nc"], spec["b_f"])

        y_br = np.full(mat_test.shape[1], -1, dtype=np.int8)
        y_br[c_ok & a_ok & b_z] = 1
        y_br[c_ok & b_ok & a_z] = 0

        cands = loc_cand_indices[lid]

        def _screen_cands(perm_rng: np.random.Generator | None) -> tuple[list[dict[str, Any]], int]:
            nom: list[dict[str, Any]] = []
            p2s: list[float] = []
            for idx in cands:
                bp, nc, a1, a2 = native_by_c[idx]
                is_tv = (a1, a2) in TV_NON_PAL
                i0, i1, i2 = (r0_all, r1_all, r2_all) if is_tv else (r0_par, r1_par, r2_par)
                row_x = mat_test[nc_to_r[nc]]
                x0 = row_x[i0] if perm_rng is None else perm_rng.permutation(row_x[i0])
                x1 = row_x[i1] if perm_rng is None else perm_rng.permutation(row_x[i1])
                y0, y1 = y_br[i0], y_br[i1]
                ok0 = (y0 >= 0) & (x0 >= 0)
                ok1 = (y1 >= 0) & (x1 >= 0)
                if int(ok0.sum()) < 20 or int(ok1.sum()) < 20:
                    continue
                y0s, x0s = y0[ok0].astype(np.float64), x0[ok0].astype(np.float64)
                y1s, x1s = y1[ok1].astype(np.float64), x1[ok1].astype(np.float64)
                if y0s.var() <= 1e-12 or x0s.var() <= 1e-12 or y1s.var() <= 1e-12 or x1s.var() <= 1e-12:
                    continue
                z0 = float(((y0s - y0s.mean()) * (x0s - x0s.mean())).mean() / math.sqrt(y0s.var() * x0s.var())) * math.sqrt(len(y0s))
                z1 = float(((y1s - y1s.mean()) * (x1s - x1s.mean())).mean() / math.sqrt(y1s.var() * x1s.var())) * math.sqrt(len(y1s))
                if abs(z0) < 3.0 or abs(z1) < 3.0 or (z0 * z1 <= 0.0):
                    continue
                eff_sign = 1 if z0 > 0 else -1

                x2 = row_x[i2] if perm_rng is None else perm_rng.permutation(row_x[i2])
                y2 = y_br[i2]
                ok2 = (y2 >= 0) & (x2 >= 0)
                if int(ok2.sum()) < 10:
                    continue
                n11 = int(((y2[ok2] == 1) & (x2[ok2] == 1)).sum())
                n10 = int(((y2[ok2] == 1) & (x2[ok2] == 0)).sum())
                n01 = int(((y2[ok2] == 0) & (x2[ok2] == 1)).sum())
                n00 = int(((y2[ok2] == 0) & (x2[ok2] == 0)).sum())
                _, fp2 = fisher_exact([[n11, n10], [n01, n00]], alternative="greater" if eff_sign > 0 else "less")
                side = "inside" if (item["start_bp"] <= bp <= item["end_bp"]) else ("left" if bp < item["start_bp"] else "right")
                nom.append({
                    "bp": bp,
                    "alleles": (a1, a2),
                    "eff_sign": eff_sign,
                    "arm": "tv" if is_tv else "ti",
                    "side": side,
                    "native_col": nc,
                    "z0": round(z0, 3),
                    "z1": round(z1, 3),
                    "r2_p": float(fp2),
                })
                p2s.append(float(fp2))

            qs = holm_adjust(p2s)
            passed = []
            for rec, qv in zip(nom, qs, strict=True):
                rec["r2_holm"] = round(float(qv), 6)
                if qv <= 0.05:
                    passed.append(rec)
            return passed, len(nom)

        passed_real, _ = _screen_cands(None)
        passed_by_loc[lid] = passed_real
        for m in passed_real:
            all_rows.append([
                lid, chrom, m["bp"], f"{m['alleles'][0]}/{m['alleles'][1]}", m["arm"], m["side"],
                m["eff_sign"], m["z0"], m["z1"], round(m["r2_p"], 6), m["r2_holm"],
            ])

        for rep in range(N_NULL_REPLAYS):
            rng_n = np.random.default_rng(deterministic_seed(f"stage-e-dens-null|{lid}|{rep}"))
            p_null, _ = _screen_cands(rng_n)
            null_counts[rep] += len(p_null)

    return {"chrom": chrom, "passed_by_loc": passed_by_loc, "null_counts": null_counts, "rows": all_rows}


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
    """Run forced diploid branch check AND homozygous ancient-to-modern exact survival on the 101 diploids."""
    dp_cols = z_dp["cols"].astype(np.int64)
    lu = {int(c): i for i, c in enumerate(dp_cols)}
    mat_101 = np.column_stack((z_dp["direct"], z_dp["read"])).astype(np.int8)

    def _one_branch(cols: list[int], fss: list[int], anti_c: list[int], anti_f: list[int]) -> dict[str, Any]:
        if any(c not in lu for c in cols):
            return {"aligned": False, "certain_all": 0, "certain_rep97": 0, "certain_rival_excluded": 0, "earliest_rival_excluded_ce": None, "certain_carriers": []}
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
            cert.append({"idx": int(i), "source": p.get("source"), "date": p.get("date"), "representative": bool(p.get("representative")), "rival_excluded": rx})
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

    dp_res = {
        "branch_a": _one_branch(c_cols + a_cols, c_fs + a_fs, b_cols, b_fs),
        "branch_b": _one_branch(c_cols + b_cols, c_fs + b_fs, a_cols, a_fs),
        "core_only_strict": _one_branch(c_cols + a_cols + b_cols, c_fs + [1 - x for x in a_fs] + [1 - x for x in b_fs], [], []),
    }

    # Homozygous forced diploid ancient-to-modern survival (dosage 2 -> 1st allele; dosage 0 -> 2nd allele; het 1 -> -1)
    L = len(al_hist_cols)
    if L >= 5 and p3_mat.shape[0] == L:
        anc_hom = np.full((L, mat_101.shape[1]), -1, dtype=np.int8)
        for r_i, (hc, es) in enumerate(zip(al_hist_cols, al_eff_signs, strict=True)):
            if hc is None or hc not in lu:
                continue
            dos = mat_101[lu[hc]]
            # In diploid_patterns / 1240K dosage: 2 = homozygous first allele, 0 = homozygous second allele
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
        dp_surv = match_ancient_to_modern_haplotypes(
            anc_hom, dp_meta, p3_mat, p3_classes, p3_superpops, min_obs=5, min_living_copies=2
        )
    else:
        dp_surv = {"n_markers": L, "n_eligible_ancient": 0, "n_matched_unique": 0, "n_matched_class_unanimous": 0, "by_class": {}}

    return dp_res, dp_surv


def _score_chrom(chrom: int) -> dict[str, Any]:
    """Run Layers 1–4 across all loci on one autosome."""
    s = _SHARED
    loci_on_c = s["loci_by_chrom"].get(chrom, [])
    if not loci_on_c:
        return {"chrom": chrom, "loci": {}, "detail": {}, "epo_val_sites": []}

    # Load full clean Phase 3 chromosome (all non-palindromic unique biallelic SNPs for 1,399 clean donors)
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
        hap_sps = [sp for sm in ordered for sp in (superpop_by_sample[sm], superpop_by_sample[sm])]
        donor_ids = [d_i for d_i in range(len(ordered)) for _ in (0, 1)]

        pos_h5 = hf["variants/POS"][:].astype(np.int64)
        cm_h5 = hf["variants/MAP"][:].astype(np.float64) * 100.0
        ref_h5 = hf["variants/REF"].asstr()[:]
        alt_h5 = hf["variants/ALT"].asstr()[:]
        unique = np.r_[True, np.diff(pos_h5) > 0] & np.r_[np.diff(pos_h5) > 0, True]
        biallelic = (alt_h5[:, 1] == "") & (alt_h5[:, 2] == "")
        nonpal = np.array([(ref_h5[j], alt_h5[j, 0]) in NON_PAL for j in range(len(pos_h5))], dtype=bool)
        keep_j = np.flatnonzero(unique & biallelic & nonpal & (cm_h5 >= 0))
        gt_clean = hf["calldata/GT"][:][keep_j][:, col_ix, :].reshape(len(keep_j), -1).astype(np.int8)

    pos_k = pos_h5[keep_j]
    cm_k = cm_h5[keep_j]
    ref_k = ref_h5[keep_j]
    alt_k = alt_h5[keep_j, 0]
    p_alt = gt_clean.mean(axis=1, dtype=np.float64)
    mafs_k = np.minimum(p_alt, 1.0 - p_alt)
    poly_idx = np.flatnonzero(mafs_k >= 0.02)
    poly_pos = pos_k[poly_idx]
    poly_cm = cm_k[poly_idx]
    p2i = {int(pos_k[r]): r for r in range(len(pos_k))}

    def _p3_first(bp: int, a1: str, a2: str) -> tuple[np.ndarray | None, float | None]:
        r = p2i.get(bp)
        if r is None:
            return None, None
        rf, al = str(ref_k[r]), str(alt_k[r])
        if a1 == rf and a2 == al:
            return (gt_clean[r] == 0).astype(np.int8), float(cm_k[r])
        if a1 == al and a2 == rf:
            return (gt_clean[r] == 1).astype(np.int8), float(cm_k[r])
        return None, None

    # Unpack Atlas defining markers & Akbari non-reserve test markers once for this chrom
    markers_info = s["markers_info"]
    minor_by_col = s["minor_by_col"]
    hist_by_cbp = s["hist_by_cbp"]
    native_by_cbp = s["native_by_cbp"]
    epo_bases = s["epo_bases"]
    arch_dosages = s["arch_dosages"]
    arch_idx = s["arch_idx"]
    at_meta = s["at_meta"]
    ak = s["ak_state"]
    male_sp_counts = s["male_sp_counts"]
    refseq_c = s["refseq"][chrom]
    asup_c = s["archaic_supp_by_chrom"].get(chrom, [])
    sweeps_c = s["sweeps_by_chrom"].get(chrom, [])
    stage_c_tx = s["stage_c_tx"]
    tax_by_loc = s["tax_by_loc"]

    all_at_cols: set[int] = set()
    all_nat_cols: set[int] = set()
    for it in loci_on_c:
        pd = it["prim_def"]
        for c in pd["core_cols"] + pd["ext_a_cols"] + pd["ext_b_cols"]:
            all_at_cols.add(int(c))
            _, bp, _, _ = markers_info[int(c)]
            nc = native_by_cbp.get((chrom, bp))
            if nc is not None:
                all_nat_cols.add(nc)
        for m in it["branch_markers"]:
            if m.get("native_col") is not None:
                all_nat_cols.add(int(m["native_col"]))

    at_cols_s = sorted(all_at_cols)
    at_c2r = {c: i for i, c in enumerate(at_cols_s)}
    draws_at = single_draws(unpack_dosage(s["packed"], s["at_rows"], np.array(at_cols_s, dtype=np.int64))).T if at_cols_s else np.zeros((0, len(s["at_rows"])), dtype=np.int8)

    nat_cols_s = sorted(all_nat_cols)
    nat_c2r = {c: i for i, c in enumerate(nat_cols_s)}
    draws_ak_test = _native_rows(s["native_geno"], ak["test_src_rows"], nat_cols_s, ak["native_total_ind"]) if nat_cols_s else np.zeros((0, len(ak["test_src_rows"])), dtype=np.int8)

    with np.load(s["diploid_dir"] / f"{chrom}.npz", allow_pickle=False) as z_dp_f:
        z_dp = {k: z_dp_f[k].copy() for k in ("cols", "direct", "read")}

    sp_arr = np.asarray(hap_sps)
    eur_mask = sp_arr == "EUR"
    afr_mask = sp_arr == "AFR"

    epo_val_seen: set[int] = set()
    epo_val_sites: list[tuple[int, int, int]] = []

    def _epo_a1_anc(bp: int, a1: str, a2: str, hcol: int | None) -> tuple[int, str]:
        hi, _ = epo_bases.get((chrom, bp), ("", ""))
        t2 = 2 if hi == a1 else (0 if hi == a2 else -1)
        t1 = -1
        if hcol is not None and (a1, a2) in TV_PAIRS:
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

    out_loci: dict[str, Any] = {}
    out_detail: dict[str, Any] = {}

    for item in loci_on_c:
        lid = item["locus_id"]
        cohort = item["cohort"]
        lo_bp, hi_bp = int(item["start_bp"]), int(item["end_bp"])
        pd = item["prim_def"]
        prim_id = pd["id"]
        c_cols = [int(c) for c in pd["core_cols"]]
        a_cols = [int(c) for c in pd["ext_a_cols"]]
        b_cols = [int(c) for c in pd["ext_b_cols"]]
        c_fs = [int(int(st) == minor_by_col[c]) for c, st in zip(c_cols, pd["core_states"], strict=True)]
        a_fs = [int(int(st) == minor_by_col[c]) for c, st in zip(a_cols, pd["ext_a_states"], strict=True)]
        b_fs = [int(int(st) == minor_by_col[c]) for c, st in zip(b_cols, pd["ext_b_states"], strict=True)]

        # --- Layer 1A: Unascertained physical window [start_bp, end_bp] ---
        i_lo = int(np.searchsorted(poly_pos, lo_bp, side="left"))
        i_hi = int(np.searchsorted(poly_pos, hi_bp, side="right"))
        win_rows = poly_idx[i_lo:i_hi]
        if len(win_rows) >= 2:
            win_reg = compute_haplotype_regime_metrics(
                gt_clean[win_rows], superpops=hap_sps, target_sp_counts=male_sp_counts, min_maf=0.02, min_gamete=2, seed_label=f"autowin|{lid}"
            )
            win_span_mb = (int(poly_pos[i_hi - 1]) - int(poly_pos[i_lo])) / 1e6
            win_cm_rate = round(max(0.0, float(poly_cm[i_hi - 1] - poly_cm[i_lo])) / win_span_mb, 4) if win_span_mb > 0 else None
            win_f4_688 = win_reg["matched_n"]["f_4gam"]
            win_dp_688 = win_reg["matched_n"]["mean_dprime"]
        else:
            win_reg = None
            win_cm_rate = None
            win_f4_688 = None
            win_dp_688 = None

        # --- Layer 2A: Shared core EPO polarization ---
        n_c_pol = n_c_der = 0
        for col, req_a1 in zip(c_cols, c_fs, strict=True):
            _, bp, a1, a2 = markers_info[col]
            a1_anc, _ = _epo_a1_anc(bp, a1, a2, col)
            if a1_anc >= 0:
                n_c_pol += 1
                if (req_a1 == 1 and a1_anc == 0) or (req_a1 == 0 and a1_anc == 1):
                    n_c_der += 1
        core_der_frac = round(n_c_der / float(n_c_pol), 4) if n_c_pol > 0 else None

        # --- Assemble aligned branch markers (densified + defining ext_a/ext_b) ---
        by_bp: dict[int, dict[str, Any]] = {int(m["bp"]): dict(m) for m in item["branch_markers"]}
        for col, req_a1 in zip(a_cols, a_fs, strict=True):
            _, bp, a1, a2 = markers_info[col]
            if bp not in by_bp:
                by_bp[bp] = {"bp": bp, "alleles": (a1, a2), "eff_sign": 1 if req_a1 == 1 else -1, "arm": "def_a", "side": "inside", "native_col": native_by_cbp.get((chrom, bp))}
        for col, req_a1 in zip(b_cols, b_fs, strict=True):
            _, bp, a1, a2 = markers_info[col]
            if bp not in by_bp:
                by_bp[bp] = {"bp": bp, "alleles": (a1, a2), "eff_sign": -1 if req_a1 == 1 else 1, "arm": "def_b", "side": "inside", "native_col": native_by_cbp.get((chrom, bp))}

        al_markers, hap_rows, anc_is_a_l, flk_l, tv_l, arch_low_l, arch_lin_l, hist_cols_l = [], [], [], [], [], [], [], []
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
            tv_l.append(m["arm"] in ("tv", "def_a", "def_b", "cfg_tv"))
            arch_low_l.append(alow)
            arch_lin_l.append(alin)
            hist_cols_l.append(hcol)

        hap_mat = np.stack(hap_rows, axis=0) if hap_rows else np.zeros((0, 2798), dtype=np.int8)
        al_bps = [int(m["bp"]) for m in al_markers]
        anc_arr = np.asarray(anc_is_a_l, dtype=np.int8)
        flk_arr = np.asarray(flk_l, dtype=bool)
        f_a_all = hap_mat.mean(axis=0) if hap_mat.shape[0] > 0 else np.zeros(2798, dtype=np.float64)

        # Defining masks on Phase 3
        def _def_p3_mask(cols: list[int], fs: list[int]) -> np.ndarray | None:
            m = np.ones(2798, dtype=bool)
            na = 0
            for c, req in zip(cols, fs, strict=True):
                _, bp, a1, a2 = markers_info[c]
                v, _ = _p3_first(bp, a1, a2)
                if v is None:
                    continue
                na += 1
                m &= (v == req)
            return m if na > 0 else None

        cm = _def_p3_mask(c_cols, c_fs)
        am = _def_p3_mask(a_cols, a_fs)
        bm = _def_p3_mask(b_cols, b_fs)
        nam = _def_p3_mask(a_cols, [1 - x for x in a_fs])
        nbm = _def_p3_mask(b_cols, [1 - x for x in b_fs])

        if cm is not None and am is not None and bm is not None and nam is not None and nbm is not None:
            orig_a_m = cm & am & nbm
            orig_b_m = cm & bm & nam
            orig_ab_m = cm & am & bm
            orig_c0_m = cm & nam & nbm
            oa, ob, oab, oc0 = int(orig_a_m.sum()), int(orig_b_m.sum()), int(orig_ab_m.sum()), int(orig_c0_m.sum())
            ab_frac = round(oab / float(oa + ob + oab), 5) if (oa + ob + oab) > 0 else None
        else:
            orig_a_m = orig_b_m = orig_ab_m = orig_c0_m = None
            oa = ob = oab = oc0 = None
            ab_frac = None

        if orig_a_m is not None and orig_b_m is not None and int(orig_a_m.sum()) >= 5 and int(orig_b_m.sum()) >= 5:
            def_mode = "orig_strict_def"
            mask_a, mask_b = orig_a_m, orig_b_m
        elif hap_mat.shape[0] > 0 and int((f_a_all >= 0.85).sum()) >= 5 and int((f_a_all <= 0.15).sum()) >= 5:
            def_mode = "densified_intact_85"
            mask_a, mask_b = (f_a_all >= 0.85), (f_a_all <= 0.15)
        elif hap_mat.shape[0] > 0:
            def_mode = "densified_tail_70_30"
            mask_a, mask_b = (f_a_all >= 0.70), (f_a_all <= 0.30)
        else:
            def_mode = "no_aligned_markers"
            mask_a = np.zeros(2798, dtype=bool)
            mask_b = np.zeros(2798, dtype=bool)

        # --- Layer 1B: Branch-interior vs full-span regime metrics ---
        int_ix = np.flatnonzero(~flk_arr)
        if len(int_ix) >= 2:
            mat_i = hap_mat[int_ix]
            pos_i = [al_bps[i] for i in int_ix]
            tv_i = [tv_l[i] for i in int_ix]
            int_reg = compute_haplotype_regime_metrics(mat_i, superpops=hap_sps, target_sp_counts=male_sp_counts, min_maf=0.02, min_gamete=2, seed_label=f"brint|{lid}")
            int_sc = score_phased_densified_locus(mat_i, pos_i, [False] * len(pos_i), tv_i, superpops=hap_sps, intact_thresh=0.85, n_sign_flips=0)
            bi_f4 = int_reg["matched_n"]["f_4gam"]
            bi_dp = int_reg["matched_n"]["mean_dprime"]
            rec_i_den = int(int_sc["branch_a_intact"]) + int(int_sc["branch_b_intact"]) + int(int_sc["recombinant_ab"])
            rec_frac_int = round(int(int_sc["recombinant_ab"]) / float(rec_i_den), 5) if (len(int_ix) >= 4 and rec_i_den > 0) else None
        else:
            bi_f4 = bi_dp = rec_frac_int = None

        if hap_mat.shape[0] >= 4:
            full_sc = score_phased_densified_locus(hap_mat, al_bps, flk_l, tv_l, superpops=hap_sps, intact_thresh=0.85, n_sign_flips=0)
            rec_f_den = int(full_sc["branch_a_intact"]) + int(full_sc["branch_b_intact"]) + int(full_sc["recombinant_ab"])
            rec_frac_full = round(int(full_sc["recombinant_ab"]) / float(rec_f_den), 5) if rec_f_den > 0 else None
        else:
            rec_frac_full = None

        # --- Layer 2B: Outgroup polarity + living haplotype class labeling + recurring intermediates ---
        pol = score_evolutionary_polarity(
            hap_mat, anc_arr, flk_arr, mask_a, mask_b, hap_sps, donor_ids,
            archaic_der_low_afr=arch_low_l, archaic_lineage=arch_lin_l,
            n_perm=1000, seed_label=f"hbpol|{lid}",
        )

        # Label every living 1000G chromosome into its exact class for Layer 4 ancient-to-modern matching:
        # strictly separate `background_non_core` (~cm) from core-carrying intermediates (`cm & ~A & ~B`)!
        p3_classes = ["background_non_core" if cm is not None else "other"] * 2798
        n_int_xover_clusters = 0
        rec_inters: list[dict[str, Any]] = []
        if hap_mat.shape[0] >= 2:
            for h_i in np.flatnonzero(mask_a):
                p3_classes[int(h_i)] = "A_intact"
            for h_i in np.flatnonzero(mask_b):
                p3_classes[int(h_i)] = "B_intact"
            # Only classify core-carrying non-A/non-B chromosomes (or all non-A/non-B when core unaligned)
            inter_pool = (cm & (~mask_a) & (~mask_b)) if cm is not None else ((~mask_a) & (~mask_b))
            hap_to_idx: dict[bytes, list[int]] = defaultdict(list)
            for h_i in np.flatnonzero(inter_pool):
                hap_to_idx[hap_mat[:, int(h_i)].tobytes()].append(int(h_i))
            for hb, ixs in sorted(hap_to_idx.items(), key=lambda kv: (-len(kv[1]), kv[0])):
                hv = np.frombuffer(hb, dtype=np.int8)
                cl = classify_intermediate_haplotype(
                    hv, anc_arr, pol["priv_a_indices"], pol["priv_b_indices"], pol["trunk_indices"], al_bps
                )
                cname = cl["classification"]
                for h_i in ixs:
                    p3_classes[h_i] = cname
                if len(ixs) >= 5 and cname not in ("branch_a_like", "branch_b_like"):
                    if len(rec_inters) < 12:
                        rec_inters.append({"copies": len(ixs), "intermediate": cl})
                    if cname == "single_crossover_recombinant" and cl.get("xover") is not None:
                        xo = cl["xover"]
                        if lo_bp <= xo["left_bp"] <= hi_bp and lo_bp <= xo["right_bp"] <= hi_bp:
                            n_int_xover_clusters += 1

        regime_cls = classify_haplotype_regime(
            win_f4=win_f4_688,
            n_br_int=int(len(int_ix)),
            br_int_f4=bi_f4,
            br_int_dprime=bi_dp,
            recomb_frac_int=rec_frac_int,
            ab_frac=ab_frac,
            n_internal_crossover_clusters=n_int_xover_clusters,
        )

        # --- Layer 3A: 45-panel Atlas chronology & spatiotemporal divergence tests ---
        def _at_attr(cols: list[int], fs: list[int]) -> tuple[np.ndarray, np.ndarray]:
            sub = draws_at[[at_c2r[c] for c in cols]]
            req = np.asarray(fs, dtype=np.int8)[:, None]
            obs = sub >= 0
            hit = sub == req
            return obs, hit

        c_o, c_h = _at_attr(c_cols, c_fs)
        a_o, a_h = _at_attr(a_cols, a_fs)
        b_o, b_h = _at_attr(b_cols, b_fs)

        c_any_ok = (c_o.sum(axis=0) >= 1) & ((c_o & (~c_h)).sum(axis=0) == 0)
        a_any_ok = (a_o.sum(axis=0) >= 1) & ((a_o & (~a_h)).sum(axis=0) == 0)
        b_any_ok = (b_o.sum(axis=0) >= 1) & ((b_o & (~b_h)).sum(axis=0) == 0)
        a_zero = (a_o & a_h).sum(axis=0) == 0
        b_zero = (b_o & b_h).sum(axis=0) == 0
        c_full = (c_o & c_h).all(axis=0)
        a_full = (a_o & a_h).all(axis=0)
        b_full = (b_o & b_h).all(axis=0)

        m_a_at = c_any_ok & a_any_ok & b_zero
        m_b_at = c_any_ok & b_any_ok & a_zero
        m_ac_at = c_full & a_full & b_zero
        m_bc_at = c_full & b_full & a_zero

        def _chron_sum(mask: np.ndarray) -> dict[str, Any]:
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

        at_chron = {
            "a_attr": _chron_sum(m_a_at),
            "b_attr": _chron_sum(m_b_at),
            "a_complete": _chron_sum(m_ac_at),
            "b_complete": _chron_sum(m_bc_at),
        }
        at_traj = summarize_epoch_trajectory(
            [r["mean_ce"] for r in at_meta], m_a_at.tolist(), m_b_at.tolist(),
            [r["macro_region"] for r in at_meta], EPOCH_LABELS, _epoch,
        )

        # Stratified within-epoch geographic divergence & within-region temporal shift on 45-panel Atlas
        ab_at_ix = [int(i) for i in np.flatnonzero(m_a_at | m_b_at) if math.isfinite(at_meta[int(i)]["mean_ce"])]
        at_is_a = [bool(m_a_at[i]) for i in ab_at_ix]
        at_regs = [at_meta[i]["macro_region"] for i in ab_at_ix]
        at_eps = [_epoch(at_meta[i]["mean_ce"]) for i in ab_at_ix]
        at_dates = [at_meta[i]["mean_ce"] for i in ab_at_ix]

        geo_test_at = stratified_geographic_divergence_test(at_is_a, at_regs, at_eps, n_perm=2000, seed_label=f"atgeo|{lid}")
        temp_test_at = stratified_temporal_shift_test(at_dates, at_is_a, at_regs, n_perm=2000, seed_label=f"attemp|{lid}")

        # --- Layer 3B: Akbari non-reserve test reps spatiotemporal + compound het + Layer 4A ancient-to-modern ---
        def _ak_def_cols(cols: list[int], fs: list[int]) -> tuple[list[int], list[int]]:
            r_l, f_l = [], []
            for c, req in zip(cols, fs, strict=True):
                _, bp, _, _ = markers_info[c]
                nc = native_by_cbp.get((chrom, bp))
                if nc is not None and nc in nat_c2r:
                    r_l.append(nat_c2r[nc])
                    f_l.append(req)
            return r_l, f_l

        ak_cr, ak_cf = _ak_def_cols(c_cols, c_fs)
        ak_ar, ak_af = _ak_def_cols(a_cols, a_fs)
        ak_br, ak_bf = _ak_def_cols(b_cols, b_fs)

        comp_het = None
        geo_test_ak = {"testable": False}
        temp_test_ak = {"testable": False}
        if ak_cr and ak_ar and ak_br:
            def _ak_o(rl: list[int], fl: list[int]) -> tuple[np.ndarray, np.ndarray]:
                sub = draws_ak_test[rl]
                req = np.asarray(fl, dtype=np.int8)[:, None]
                return (sub >= 0), (sub == req)
            co, ch_m = _ak_o(ak_cr, ak_cf)
            ao, ah_m = _ak_o(ak_ar, ak_af)
            bo, bh_m = _ak_o(ak_br, ak_bf)
            ak_c_ok = (co.sum(axis=0) >= 1) & ((co & (~ch_m)).sum(axis=0) == 0)
            ak_a_ok = (ao.sum(axis=0) >= 1) & ((ao & (~ah_m)).sum(axis=0) == 0)
            ak_b_ok = (bo.sum(axis=0) >= 1) & ((bo & (~bh_m)).sum(axis=0) == 0)
            ak_az = (ao & ah_m).sum(axis=0) == 0
            ak_bz = (bo & bh_m).sum(axis=0) == 0
            ak_ma = ak_c_ok & ak_a_ok & ak_bz
            ak_mb = ak_c_ok & ak_b_ok & ak_az

            ab_ak_ix = [int(i) for i in np.flatnonzero(ak_ma | ak_mb) if math.isfinite(ak["test_mean_ce"][int(i)])]
            if ab_ak_ix:
                ak_ia = [bool(ak_ma[i]) for i in ab_ak_ix]
                ak_rg = [ak["test_region"][i] for i in ab_ak_ix]
                ak_ep = [_epoch(ak["test_mean_ce"][i]) for i in ab_ak_ix]
                ak_dt = [ak["test_mean_ce"][i] for i in ab_ak_ix]
                geo_test_ak = stratified_geographic_divergence_test(ak_ia, ak_rg, ak_ep, n_perm=2000, seed_label=f"akgeo|{lid}")
                temp_test_ak = stratified_temporal_shift_test(ak_dt, ak_ia, ak_rg, n_perm=2000, seed_label=f"aktemp|{lid}")

            # Complete-marker compound het baseline
            comp_m = co.all(axis=0) & ao.all(axis=0) & bo.all(axis=0)
            c_f = comp_m & ch_m.all(axis=0)
            obs_ab = int((c_f & ah_m.all(axis=0) & bh_m.all(axis=0)).sum())
            obs_c0 = int((c_f & ak_az & ak_bz).sum())
            q_a_eur = float((mask_a & eur_mask).sum()) / float(eur_mask.sum())
            q_b_eur = float((mask_b & eur_mask).sum()) / float(eur_mask.sum())
            comp_het = compound_het_pseudohaploid_baseline(int(comp_m.sum()), obs_ab, obs_c0, q_a_eur, q_b_eur, len(ak_ar), len(ak_br))

        # --- Layer 3C & 4B: 101-genome ancient diploids + homozygous diploid ancient-to-modern survival ---
        dp_res, dp_surv = _diploid_check_and_survival(
            z_dp, s["dp_people"], c_cols, c_fs, a_cols, a_fs, b_cols, b_fs,
            hist_cols_l, [int(m["eff_sign"]) for m in al_markers],
            hap_mat, p3_classes, hap_sps,
        )

        # --- Layer 4A: Dense `partial`-UDG non-reserve Akbari ancient-to-modern exact survival ---
        par_ix = ak["test_all_par"]
        if len(al_markers) >= 10 and all(m.get("native_col") in nat_c2r for m in al_markers):
            anc_rows = [nat_c2r[int(m["native_col"])] for m in al_markers]
            anc_signs = np.array([int(m["eff_sign"]) for m in al_markers], dtype=np.int8)
            raw_p = draws_ak_test[anc_rows][:, par_ix]
            ori_p = np.where(raw_p < 0, -1, np.where(anc_signs[:, None] > 0, raw_p, 1 - raw_p)).astype(np.int8)
            ak_surv = match_ancient_to_modern_haplotypes(
                ori_p, ak["test_par_meta"], hap_mat, p3_classes, hap_sps, min_obs=10, min_living_copies=2
            )
        else:
            # Use subset of aligned markers present in native_map if >= 10
            avail_idx = [i for i, m in enumerate(al_markers) if m.get("native_col") in nat_c2r]
            if len(avail_idx) >= 10:
                anc_rows = [nat_c2r[int(al_markers[i]["native_col"])] for i in avail_idx]
                anc_signs = np.array([int(al_markers[i]["eff_sign"]) for i in avail_idx], dtype=np.int8)
                raw_p = draws_ak_test[anc_rows][:, par_ix]
                ori_p = np.where(raw_p < 0, -1, np.where(anc_signs[:, None] > 0, raw_p, 1 - raw_p)).astype(np.int8)
                ak_surv = match_ancient_to_modern_haplotypes(
                    ori_p, ak["test_par_meta"], hap_mat[avail_idx], p3_classes, hap_sps, min_obs=10, min_living_copies=2
                )
            else:
                ak_surv = {"n_markers": len(avail_idx), "n_eligible_ancient": 0, "n_matched_unique": 0, "n_matched_class_unanimous": 0, "by_class": {}}

        # --- Layer 4C: RefSeq protein-coding genes + archaic_supplement + sweeps cross-links ---
        gene_ov = _refseq_overlap(refseq_c, lo_bp, hi_bp, al_bps)
        asup_hits = [r["category"] for r in asup_c if r["start_bp"] <= hi_bp and r["end_bp"] >= lo_bp]
        sweep_hits = sorted({r["locus"] for r in sweeps_c if r["start_bp"] <= hi_bp and r["end_bp"] >= lo_bp})

        # Stage C Mendelian transmission summary (if present in akbari_branch_transmissions.tsv)
        tx_r = stage_c_tx.get(prim_id)
        stage_c_sum = (
            {
                "trio_tx_a": int(tx_r["trio_tx_a"]),
                "trio_tx_b": int(tx_r["trio_tx_b"]),
                "all_po_a": int(tx_r["all_po_a"]),
                "all_po_b": int(tx_r["all_po_b"]),
                "sib_opp_seg": int(tx_r["sib_opp_seg"]),
            }
            if tx_r
            else None
        )

        # Closure synthesis
        tax_r = tax_by_loc.get(lid, {})
        tax_exact_any = bool(int(tax_r.get("tax_exact_any", 0))) if tax_r else True
        tax_both_exact = bool(int(tax_r.get("tax_both_exact", 0))) if tax_r else False
        closure = synthesize_family_closure(
            locus_id=lid,
            primary_def_id=prim_id,
            diploid_a_certain=dp_res["branch_a"]["certain_rival_excluded"],
            diploid_b_certain=dp_res["branch_b"]["certain_rival_excluded"],
            diploid_a_earliest_ce=dp_res["branch_a"]["earliest_rival_excluded_ce"],
            diploid_b_earliest_ce=dp_res["branch_b"]["earliest_rival_excluded_ce"],
            atlas_a_complete_min_ce=at_chron["a_complete"]["min_ce"],
            atlas_b_complete_min_ce=at_chron["b_complete"]["min_ce"],
            atlas_a_attr_min_ce=at_chron["a_attr"]["min_ce"],
            atlas_b_attr_min_ce=at_chron["b_attr"]["min_ce"],
            p3_a_copies=int(mask_a.sum()),
            p3_b_copies=int(mask_b.sum()),
            p3_ab_copies=oab,
            tax_exact_any=tax_exact_any,
            tax_both_exact=tax_both_exact,
            core_der_frac=core_der_frac,
            polarity=pol,
            intermediates=[x["intermediate"] for x in rec_inters],
            compound_het=comp_het,
            holocene_subclade_holm_pass=False,
            holocene_decay_holm_pass=False,
        )

        out_loci[lid] = {
            "locus_id": lid,
            "cohort": cohort,
            "chrom": chrom,
            "start_bp": lo_bp,
            "end_bp": hi_bp,
            "span_bp": hi_bp - lo_bp,
            "coldspot": bool(item["coldspot"]),
            "primary_def_id": prim_id,
            "defining_mode": def_mode,
            "n_br_int": int(len(int_ix)),
            "n_br_full": len(al_markers),
            "regime": regime_cls,
            "window_metrics": {"n_win_poly": int(len(win_rows)), "win_f4_688": win_f4_688, "win_dprime_688": win_dp_688, "win_cm_per_mb": win_cm_rate},
            "branch_metrics": {"br_int_f4_688": bi_f4, "br_int_dprime_688": bi_dp, "recomb_frac_int": rec_frac_int, "recomb_frac_full": rec_frac_full, "ab_frac": ab_frac, "n_int_xover_clusters": n_int_xover_clusters},
            "core_der_frac": core_der_frac,
            "phase3": {
                "a_copies": int(mask_a.sum()), "b_copies": int(mask_b.sum()),
                "orig_a": oa, "orig_b": ob, "orig_ab": oab, "orig_c0": oc0,
                "a_sp": {sp: int((mask_a & (sp_arr == sp)).sum()) for sp in SUPERPOPS},
                "b_sp": {sp: int((mask_b & (sp_arr == sp)).sum()) for sp in SUPERPOPS},
            },
            "polarity": {k: v for k, v in pol.items() if not k.startswith("p_der_") and not k.endswith("_indices")},
            "intermediate_classes": sorted({x["intermediate"]["classification"] for x in rec_inters}),
            "atlas_chronology": at_chron,
            "atlas_trajectory": at_traj,
            "atlas_geo_test": geo_test_at,
            "atlas_temp_test": temp_test_at,
            "akbari_geo_test": geo_test_ak,
            "akbari_temp_test": temp_test_ak,
            "ancient_diploid_101": dp_res,
            "stage_c_transmission": stage_c_sum,
            "akbari_survival": ak_surv,
            "diploid_survival": dp_surv,
            "genes": gene_ov,
            "archaic_supplement_overlaps": dict(Counter(asup_hits)),
            "sweep_overlaps": sweep_hits,
            "closure": closure,
            "_null_temp_at": {"indices": ab_at_ix, "is_a": at_is_a, "regs": at_regs} if temp_test_at.get("testable") else None,
        }
        out_detail[lid] = {
            "al_bps": al_bps,
            "rec_inters": rec_inters,
            "atlas_trajectory": at_traj,
            "akbari_survival": ak_surv,
            "diploid_survival": dp_surv,
        }

    return {"chrom": chrom, "loci": out_loci, "detail": out_detail, "epo_val_sites": epo_val_sites}


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(toolkit_versions() == VERSIONS, "Toolkit version mismatch")
    verify(HERE / "HISTORICAL_BIOGRAPHIES_DESIGN.md", DESIGN_PIN)
    verify(args.myf_ledger, MYF_LEDGER_PIN)
    verify(args.dens_markers, DENS_MARKERS_PIN)
    verify(args.stage_e_ledger, STAGE_E_LEDGER_PIN)
    verify(args.partition, PARTITION_PIN)
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    verify(args.akbari_release_dir / "context/akbari/people.tsv", AKBARI_PEOPLE_PIN)
    verify(args.chrx_h5, CHRX_H5_PIN)
    verify(args.epo_tar_bz2, EPO_TAR_PIN)
    verify(args.archaic_panel, ARCHAIC_PANEL_PIN)
    verify(args.refseq_gz, REFSEQ_PIN)
    verify(args.markers_snp, MARKERS_SNP_PIN)

    # 1. Load metadata tables & ledgers
    dens_loci = read_tsv(HERE / "branch_densification_loci.tsv")
    tax_rows = read_tsv(HERE / "family_taxonomy_loci.tsv")
    tax_by_loc = {r["locus_id"]: r for r in tax_rows}
    stage_c_tx = {r["id"]: r for r in read_tsv(HERE / "akbari_branch_transmissions.tsv")}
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

    # Markers SNP & Native Map (all autosomes 1..22)
    markers_info: dict[int, tuple[int, int, str, str]] = {}
    hist_by_cbp: dict[tuple[int, int, str, str], int] = {}
    with args.markers_snp.open("rb") as f:
        for col, line in enumerate(f):
            _, cs, _, bp, a1, a2 = line.split()
            if cs.isdigit():
                ci = int(cs)
                if 1 <= ci <= 22:
                    bpi, s1, s2 = int(bp), a1.decode(), a2.decode()
                    markers_info[col] = (ci, bpi, s1, s2)
                    hist_by_cbp[(ci, bpi, s1, s2)] = col

    native_by_cbp: dict[tuple[int, int], int] = {}
    native_snps_by_chrom: dict[int, list[tuple[int, int, str, str]]] = defaultdict(list)
    with args.native_map.open("rb") as f:
        for nc, line in enumerate(f):
            _, cs, _, bp, a1, a2 = line.split()
            if cs.isdigit():
                ci = int(cs)
                if 1 <= ci <= 22:
                    bpi, s1, s2 = int(bp), a1.decode(), a2.decode()
                    native_by_cbp[(ci, bpi)] = nc
                    native_snps_by_chrom[ci].append((bpi, nc, s1, s2))
    for ci in native_snps_by_chrom:
        native_snps_by_chrom[ci].sort()

    # Load Atlas catalog + reference minor_by_col + 1000G clean donors + male_sp_counts + non-reserve Akbari test reps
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

    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    ref_rows = np.array([data.cohort.members[i].panel_row for i in data.cohort.reference], dtype=np.int64)
    minor_by_col: dict[int, int] = {}
    for ch in CHROMS:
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

    # Non-reserve Akbari test representatives (4,909 distinct family components; 0 reserve!)
    part_map = {r["assay"]: (r["component"], r["role"]) for r in read_tsv(args.partition)}
    ak_people = {r["genetic_id"]: r for r in read_tsv(args.akbari_release_dir / "context/akbari/people.tsv")}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs/capture.tsv")}
    native_ind_ids = [line.split()[0] for line in args.native_map.with_suffix(".ind").read_text(encoding="utf-8").splitlines()]
    native_total_ind = len(native_ind_ids)
    native_ind_row = {k: int(r["source_row"]) - 1 for k, r in capture.items()}
    check(all(native_ind_ids[row] == capture[k]["genetic_id"] for k, row in native_ind_row.items()), "Native ind mismatch")

    test_ids = sorted(g for g, (_, role) in part_map.items() if role == "test" and g in native_ind_row and g in ak_people)
    check(all(part_map[g][1] == "test" for g in test_ids), "Reserve leaked into test_ids")
    test_roles = np.array([ak_lib.role("akbari", part_map[g][0]) for g in test_ids], dtype=np.int8)
    test_par = np.array([ak_people[g]["udg"] == "partial" and ak_people[g]["tv_only_guard"] == "0" for g in test_ids], dtype=bool)
    test_par_ix = np.flatnonzero(test_par)
    ak_state = {
        "native_total_ind": native_total_ind,
        "test_ids": test_ids,
        "test_src_rows": [native_ind_row[g] for g in test_ids],
        "test_r0_all": np.flatnonzero(test_roles == 0),
        "test_r1_all": np.flatnonzero(test_roles == 1),
        "test_r2_all": np.flatnonzero(test_roles == 2),
        "test_r0_par": np.flatnonzero((test_roles == 0) & test_par),
        "test_r1_par": np.flatnonzero((test_roles == 1) & test_par),
        "test_r2_par": np.flatnonzero((test_roles == 2) & test_par),
        "test_all_par": test_par_ix,
        "test_region": [ak_people[g]["region"] for g in test_ids],
        "test_mean_ce": [float(ak_people[g]["mean_ce"]) for g in test_ids],
        "test_par_meta": [
            {
                "genetic_id": test_ids[int(i)],
                "country": ak_people[test_ids[int(i)]].get("site", ""),
                "region": ak_people[test_ids[int(i)]]["region"],
                "mean_ce": float(ak_people[test_ids[int(i)]]["mean_ce"]),
            }
            for i in test_par_ix
        ],
    }

    # 2. Assemble all 102 loci (30 Tier A + 41 Stage D other + 30 Stage E novel + 1 companion)
    def _def_ab_sets(rec: dict[str, Any]) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
        return (
            {(int(c), int(s)) for c, s in zip(rec["ext_a_cols"], rec["ext_a_states"], strict=True)},
            {(int(c), int(s)) for c, s in zip(rec["ext_b_cols"], rec["ext_b_states"], strict=True)},
        )

    loci_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    stage_e_loci_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    ordered_lids: list[str] = []

    dens_loci.sort(key=lambda r: (int(r["chrom"]), int(r["start_bp"]), r["locus_id"]))
    check(len(dens_loci) == 71, f"Expected 71 Stage D loci, got {len(dens_loci)}")
    for row in dens_loci:
        lid = row["locus_id"]
        ch = int(row["chrom"])
        is_tiera = (int(row["any_both"]) == 1 or int(row["any_diploid_both"]) == 1)
        prim_id = tax_by_loc[lid]["primary_def_id"]
        prim_def = t2b_myf[prim_id]
        pa_s, pb_s = _def_ab_sets(prim_def)

        sec_orient: dict[str, int | None] = {prim_id: 1}
        for m in raw_dens_d[lid]:
            did = m["def_id"]
            if did in sec_orient:
                continue
            dr = t2b_myf.get(did)
            if dr is None:
                sec_orient[did] = None
                continue
            sa, sb = _def_ab_sets(dr)
            same_sc = len(sa & pa_s) + len(sb & pb_s)
            flip_sc = len(sa & pb_s) + len(sb & pa_s)
            sec_orient[did] = 1 if same_sc > flip_sc else (-1 if flip_sc > same_sc else None)

        dedup: dict[int, dict[str, Any]] = {}
        for m in raw_dens_d[lid]:
            ori = sec_orient.get(m["def_id"])
            if ori is None:
                continue
            bp = m["bp"]
            if bp in dedup and m["def_id"] != prim_id:
                continue
            dedup[bp] = {
                "bp": bp, "alleles": m["alleles"], "eff_sign": int(m["sign"]) * ori,
                "arm": m["arm"], "side": m["side"], "native_col": native_by_cbp.get((ch, bp)),
            }

        loci_by_chrom[ch].append({
            "locus_id": lid,
            "cohort": "tier_a_30" if is_tiera else "stage_d_other_41",
            "chrom": ch,
            "start_bp": int(row["start_bp"]),
            "end_bp": int(row["end_bp"]),
            "coldspot": int(row["any_coldspot"]) == 1,
            "prim_def": prim_def,
            "branch_markers": [dedup[bp] for bp in sorted(dedup)],
        })
        ordered_lids.append(lid)

    # Stage E novel loci (30)
    se_rows = [r for r in tax_rows if r["cohort"] == "stage_e_novel"]
    se_rows.sort(key=lambda r: (int(r["chrom"]), int(r["start_bp"]), r["locus_id"]))
    check(len(se_rows) == 30, f"Expected 30 Stage E loci, got {len(se_rows)}")
    for row in se_rows:
        lid = row["locus_id"]
        ch = int(row["chrom"])
        prim_def = t2b_se[row["primary_def_id"]]
        spec = {
            "locus_id": lid,
            "cohort": "stage_e_novel_30",
            "chrom": ch,
            "start_bp": int(row["start_bp"]),
            "end_bp": int(row["end_bp"]),
            "coldspot": int(row["coldspot"]) == 1,
            "prim_def": prim_def,
            "branch_markers": [],
        }
        loci_by_chrom[ch].append(spec)
        stage_e_loci_by_chrom[ch].append(spec)
        ordered_lids.append(lid)

    # Companion 1: comp_1_66002b23
    br_6600 = t2b_myf["br_66002b236f45fdd15809"]
    pa_66, pb_66 = _def_ab_sets(br_6600)
    c66_m: list[dict[str, Any]] = []
    for mr in cfg_chr1:
        bp = int(mr["bp"])
        al_s = mr["alleles"].strip()
        if len(al_s) != 2:
            continue
        did = mr["definition"]
        ori = 1
        if did != "br_66002b236f45fdd15809" and did in t2b_myf:
            sa, sb = _def_ab_sets(t2b_myf[did])
            ori = 1 if (len(sa & pa_66) + len(sb & pb_66)) >= (len(sa & pb_66) + len(sb & pa_66)) else -1
        fav = mr["first_favors"].strip()
        if fav in ("A", "B"):
            c66_m.append({
                "bp": bp, "alleles": (al_s[0], al_s[1]), "eff_sign": (1 if fav == "A" else -1) * ori,
                "arm": "cfg_tv", "side": mr["side"].strip(), "native_col": native_by_cbp.get((1, bp)),
            })
    loci_by_chrom[1].append({
        "locus_id": "comp_1_66002b23",
        "cohort": "companion_1",
        "chrom": 1,
        "start_bp": 198071724,
        "end_bp": 198544313,
        "coldspot": False,
        "prim_def": br_6600,
        "branch_markers": c66_m,
    })
    ordered_lids.append("comp_1_66002b23")

    # 3. LAYER 0: Run Stage E +-100 kb densification across Stage E chroms (parallel fork + 5 null replays)
    _SHARED.clear()
    _SHARED.update({
        "stage_e_loci_by_chrom": stage_e_loci_by_chrom,
        "native_snps_by_chrom": native_snps_by_chrom,
        "markers_info": markers_info,
        "minor_by_col": minor_by_col,
        "native_geno": args.native_map.with_suffix(".geno"),
        "ak_state": ak_state,
    })
    se_chroms = sorted(stage_e_loci_by_chrom)
    workers = max(1, min(args.workers, 22))
    if workers > 1 and len(se_chroms) > 1:
        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=min(workers, len(se_chroms)), mp_context=ctx) as ex:
            se_res_by_c = {r["chrom"]: r for r in ex.map(_densify_stage_e_chrom, se_chroms)}
    else:
        se_res_by_c = {ch: _densify_stage_e_chrom(ch) for ch in se_chroms}

    se_dens_rows: list[list[Any]] = []
    se_null_tot = [0] * N_NULL_REPLAYS
    for ch in se_chroms:
        rc = se_res_by_c[ch]
        se_dens_rows.extend(rc["rows"])
        for rep in range(N_NULL_REPLAYS):
            se_null_tot[rep] += rc["null_counts"][rep]
        for spec in stage_e_loci_by_chrom[ch]:
            spec["branch_markers"] = rc["passed_by_loc"].get(spec["locus_id"], [])

    # 4. Extract EPO bases ONCE for all 102 loci (including newly densified Stage E markers!)
    sites_by_chrom: dict[int, list[tuple[int, str, str]]] = defaultdict(list)
    seen_cb: set[tuple[int, int]] = set()
    for ch, items in loci_by_chrom.items():
        for it in items:
            pd = it["prim_def"]
            for c in pd["core_cols"] + pd["ext_a_cols"] + pd["ext_b_cols"]:
                _, bp, a1, a2 = markers_info[int(c)]
                if (ch, bp) not in seen_cb:
                    seen_cb.add((ch, bp))
                    sites_by_chrom[ch].append((bp, a1, a2))
            for m in it["branch_markers"]:
                bp = int(m["bp"])
                if (ch, bp) not in seen_cb:
                    seen_cb.add((ch, bp))
                    sites_by_chrom[ch].append((bp, m["alleles"][0], m["alleles"][1]))

    epo_bases = _extract_epo_for_sites(args.epo_tar_bz2, sites_by_chrom, args.epo_cache)

    # Load archaic_panel.npz, RefSeq genes, archaic_supplement.json, sweeps.json, diploid manifest
    with np.load(args.archaic_panel, allow_pickle=False) as za:
        arch_names = [str(x) for x in za["names"].tolist()]
        arch_dosages = za["dosages"]
    arch_idx = {n: i for i, n in enumerate(arch_names)}
    refseq = _load_refseq(args.refseq_gz)
    dp_people = json.loads(args.diploid_manifest.read_text(encoding="utf-8"))["people"]

    asup_doc = json.loads((HERE / "archaic_supplement.json").read_text(encoding="utf-8"))
    asup_by_c: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for r in asup_doc.get("annotations", []) + asup_doc.get("companion_patterns", []):
        asup_by_c[int(r["chrom"])].append({"start_bp": int(r["start_bp"]), "end_bp": int(r["end_bp"]), "category": r["category"]})

    sw_doc = json.loads((HERE / "sweeps.json").read_text(encoding="utf-8"))["module_s1_enrichment"]
    sweeps_by_c: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for r in sw_doc.get("tier_a_inventory", []) + sw_doc.get("tier_b_inventory", []):
        sweeps_by_c[int(r["chrom"])].append({"start_bp": int(r["start_bp"]), "end_bp": int(r["end_bp"]), "locus": r["locus"]})

    # 5. Execute Layers 1–4 across all active autosomes (parallel fork + byte-identical serial check on chr21 & chr22)
    _SHARED.clear()
    _SHARED.update({
        "loci_by_chrom": loci_by_chrom,
        "markers_info": markers_info,
        "minor_by_col": minor_by_col,
        "hist_by_cbp": hist_by_cbp,
        "native_by_cbp": native_by_cbp,
        "epo_bases": epo_bases,
        "arch_dosages": arch_dosages,
        "arch_idx": arch_idx,
        "phase_root": args.phase_root,
        "clean_donors": clean_donors,
        "superpop_by_sample": superpop_by_sample,
        "male_sp_counts": male_sp_counts,
        "packed": data.packed,
        "at_rows": at_rows,
        "at_meta": at_meta,
        "native_geno": args.native_map.with_suffix(".geno"),
        "ak_state": ak_state,
        "diploid_dir": args.diploid_dir,
        "dp_people": dp_people,
        "refseq": refseq,
        "archaic_supp_by_chrom": asup_by_c,
        "sweeps_by_chrom": sweeps_by_c,
        "stage_c_tx": stage_c_tx,
        "tax_by_loc": tax_by_loc,
    })

    active_chroms = sorted(loci_by_chrom)
    if workers > 1:
        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=min(workers, len(active_chroms)), mp_context=ctx) as ex:
            res_by_c = {r["chrom"]: r for r in ex.map(_score_chrom, active_chroms)}
    else:
        res_by_c = {ch: _score_chrom(ch) for ch in active_chroms}

    serial_det: dict[str, Any] = {}
    for sch in (21, 22):
        if sch in res_by_c:
            ser = _score_chrom(sch)
            d_par = sha256(canonical(res_by_c[sch])).hexdigest()
            d_ser = sha256(canonical(ser)).hexdigest()
            check(d_par == d_ser, f"Serial determinism mismatch on chr{sch}: {d_par} != {d_ser}")
            serial_det[f"chr{sch}"] = {"sha256": d_ser, "byte_identical": True}

    # 6. Validate EPO vs Chimp==Gorilla gate across all queried 1240K TVs
    val_by_col: dict[int, tuple[int, int]] = {}
    all_loci: dict[str, Any] = {}
    all_detail: dict[str, Any] = {}
    null_temp_inputs: list[tuple[str, dict[str, Any]]] = []
    for ch in active_chroms:
        rc = res_by_c[ch]
        for hc, t1, t2 in rc["epo_val_sites"]:
            val_by_col[hc] = (t1, t2)
        for lid, loc in rc["loci"].items():
            ni = loc.pop("_null_temp_at")
            if ni is not None and loc["cohort"] != "companion_1":
                null_temp_inputs.append((lid, ni))
            all_loci[lid] = loc
            all_detail[lid] = rc["detail"][lid]

    t1_arr = np.array([v[0] for v in val_by_col.values()], dtype=np.int8)
    t2_arr = np.array([v[1] for v in val_by_col.values()], dtype=np.int8)
    _, _, epo_gate = validate_tier2_ancestral(t1_arr, t2_arr, min_concordance=0.99)

    # 7. Global Holm adjustment on spatiotemporal divergence tests across the 101 primary loci + 5 date-shuffled nulls
    prim_lids = [lid for lid in ordered_lids if all_loci[lid]["cohort"] != "companion_1"]
    check(len(prim_lids) == 101, f"Expected 101 primary loci, got {len(prim_lids)}")

    for key_t, p_field in (
        ("atlas_geo_test", "perm_p"),
        ("atlas_temp_test", "perm_p_two_sided"),
        ("akbari_geo_test", "perm_p"),
        ("akbari_temp_test", "perm_p_two_sided"),
    ):
        t_lids = [lid for lid in prim_lids if all_loci[lid][key_t].get("testable")]
        ps = [float(all_loci[lid][key_t][p_field]) for lid in t_lids]
        qs = holm_adjust(ps)
        for lid, qv in zip(t_lids, qs, strict=True):
            all_loci[lid][key_t]["holm_p"] = round(float(qv), 6)
            all_loci[lid][key_t]["holm_pass"] = bool(qv <= 0.05)

    # 5 global within-region date-shuffled null replays for Atlas temporal shift across all testable primary loci
    reg_to_at_ix: dict[str, list[int]] = defaultdict(list)
    for i, r in enumerate(at_meta):
        if math.isfinite(r["mean_ce"]):
            reg_to_at_ix[r["macro_region"]].append(i)
    temp_null_passes: list[int] = []
    for rep in range(N_NULL_REPLAYS):
        rng_n = np.random.default_rng(deterministic_seed(f"hb-temp-null|{rep}"))
        perm_ce = [r["mean_ce"] for r in at_meta]
        for rg, ixs in sorted(reg_to_at_ix.items()):
            vals = [at_meta[i]["mean_ce"] for i in ixs]
            pvals = rng_n.permutation(vals)
            for i, pv in zip(ixs, pvals, strict=True):
                perm_ce[i] = float(pv)
        p_rep = []
        for lid, ni in null_temp_inputs:
            ds = [perm_ce[i] for i in ni["indices"]]
            rn = stratified_temporal_shift_test(ds, ni["is_a"], ni["regs"], n_perm=500, seed_label=f"tshnull|{rep}|{lid}")
            p_rep.append(rn["perm_p_two_sided"] if rn.get("testable") else 1.0)
        temp_null_passes.append(sum(1 for q in holm_adjust(p_rep) if q <= 0.05))

    # 8. Write outputs (3 compact TSVs + stage_e_densification_markers.tsv.gz + detail_json_gz + main JSON)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.archive_dir.mkdir(parents=True, exist_ok=True)

    def _f(v: Any) -> Any:
        return "" if v is None else v

    # Table 1: historical_biographies_catalog.tsv (101 primary + 1 companion)
    cat_tsv = args.out_dir / "historical_biographies_catalog.tsv"
    cat_cols = [
        "cohort", "locus_id", "primary_def_id", "chrom", "start_bp", "end_bp", "span_bp", "coldspot",
        "regime", "local_branch_island", "win_f4_688", "win_dprime_688", "win_cm_per_mb",
        "n_br_int", "n_br_full", "br_int_f4_688", "br_int_dprime_688", "recomb_frac_int", "recomb_frac_full", "ab_frac",
        "core_der_frac", "n_priv_der_a", "n_priv_der_b", "archaic_status", "n_arch_a", "n_arch_b",
        "split_topology", "age_polarity", "pi_a", "pi_b", "pi_perm_p", "afr_share_a", "afr_share_b",
        "p3_a", "p3_b", "p3_ab", "dp_a_rx", "dp_a_rx_min_ce", "dp_b_rx", "dp_b_rx_min_ce",
        "atlas_a_n", "atlas_a_min_ce", "atlas_b_n", "atlas_b_min_ce",
        "n_closed_dims", "n_genes", "genes", "sweep_overlaps", "archaic_supp_overlaps",
    ]
    with cat_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cat_cols)
        for lid in ordered_lids:
            r = all_loci[lid]
            pol = r["polarity"]
            wm, bm = r["window_metrics"], r["branch_metrics"]
            dpa, dpb = r["ancient_diploid_101"]["branch_a"], r["ancient_diploid_101"]["branch_b"]
            ac = r["atlas_chronology"]
            w.writerow([
                r["cohort"], lid, r["primary_def_id"], r["chrom"], r["start_bp"], r["end_bp"], r["span_bp"], int(r["coldspot"]),
                r["regime"]["regime"], int(r["regime"]["local_branch_island"]),
                _f(wm["win_f4_688"]), _f(wm["win_dprime_688"]), _f(wm["win_cm_per_mb"]),
                r["n_br_int"], r["n_br_full"], _f(bm["br_int_f4_688"]), _f(bm["br_int_dprime_688"]),
                _f(bm["recomb_frac_int"]), _f(bm["recomb_frac_full"]), _f(bm["ab_frac"]),
                _f(r["core_der_frac"]), pol["n_priv_der_a"], pol["n_priv_der_b"],
                pol["archaic_status"], pol["n_arch_der_low_afr_a"], pol["n_arch_der_low_afr_b"],
                pol["split_topology"], pol["age_polarity"], _f(pol["pi_a"]), _f(pol["pi_b"]), _f(pol["pi_perm_p"]),
                _f(pol["afr_share_a"]), _f(pol["afr_share_b"]),
                r["phase3"]["a_copies"], r["phase3"]["b_copies"], _f(r["phase3"]["orig_ab"]),
                dpa["certain_rival_excluded"], _f(dpa["earliest_rival_excluded_ce"]),
                dpb["certain_rival_excluded"], _f(dpb["earliest_rival_excluded_ce"]),
                ac["a_attr"]["n_components"], _f(ac["a_attr"]["min_ce"]),
                ac["b_attr"]["n_components"], _f(ac["b_attr"]["min_ce"]),
                r["closure"]["n_closed_core_questions"],
                r["genes"]["n_genes"], ",".join(r["genes"]["genes"][:8]),
                ",".join(r["sweep_overlaps"]),
                ",".join(f"{k}:{v}" for k, v in sorted(r["archaic_supplement_overlaps"].items())),
            ])

    # Table 2: historical_biographies_spatiotemporal.tsv (102 loci)
    st_tsv = args.out_dir / "historical_biographies_spatiotemporal.tsv"
    st_cols = [
        "cohort", "locus_id", "regime", "archaic_status", "age_polarity",
        "at_geo_testable", "at_geo_n", "at_geo_v", "at_geo_p", "at_geo_holm", "at_geo_pass", "at_top_a_reg", "at_top_b_reg",
        "at_temp_testable", "at_temp_delta_ce", "at_temp_p", "at_temp_holm", "at_temp_pass", "at_temp_dir",
        "ak_geo_testable", "ak_geo_v", "ak_geo_holm", "ak_geo_pass",
        "ak_temp_testable", "ak_temp_delta_ce", "ak_temp_holm", "ak_temp_pass", "ak_temp_dir",
        "at_a_earliest_id", "at_a_earliest_country", "at_a_earliest_ce",
        "at_b_earliest_id", "at_b_earliest_country", "at_b_earliest_ce",
        "stage_c_po_a", "stage_c_po_b", "stage_c_sib_opp",
    ]
    with st_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(st_cols)
        for lid in ordered_lids:
            r = all_loci[lid]
            ag, at = r["atlas_geo_test"], r["atlas_temp_test"]
            kg, kt = r["akbari_geo_test"], r["akbari_temp_test"]
            ea = r["atlas_chronology"]["a_attr"]["earliest"] or {}
            eb = r["atlas_chronology"]["b_attr"]["earliest"] or {}
            tx = r["stage_c_transmission"] or {}
            ta = ag.get("top_a_region") or {}
            tb = ag.get("top_b_region") or {}
            w.writerow([
                r["cohort"], lid, r["regime"]["regime"], r["polarity"]["archaic_status"], r["polarity"]["age_polarity"],
                int(bool(ag.get("testable"))), _f(ag.get("n_used")), _f(ag.get("cramers_v")), _f(ag.get("perm_p")), _f(ag.get("holm_p")), int(bool(ag.get("holm_pass"))),
                f"{ta['region']}({ta['a_share']})" if ta else "", f"{tb['region']}({tb['a_share']})" if tb else "",
                int(bool(at.get("testable"))), _f(at.get("delta_ce_a_minus_b")), _f(at.get("perm_p_two_sided")), _f(at.get("holm_p")), int(bool(at.get("holm_pass"))), _f(at.get("direction")),
                int(bool(kg.get("testable"))), _f(kg.get("cramers_v")), _f(kg.get("holm_p")), int(bool(kg.get("holm_pass"))),
                int(bool(kt.get("testable"))), _f(kt.get("delta_ce_a_minus_b")), _f(kt.get("holm_p")), int(bool(kt.get("holm_pass"))), _f(kt.get("direction")),
                ea.get("genetic_id", ""), ea.get("country", ""), _f(ea.get("mean_ce")),
                eb.get("genetic_id", ""), eb.get("country", ""), _f(eb.get("mean_ce")),
                _f(tx.get("all_po_a")), _f(tx.get("all_po_b")), _f(tx.get("sib_opp_seg")),
            ])

    # Table 3: historical_biographies_survival.tsv (family haplotypes only; excludes background_non_core!)
    surv_tsv = args.out_dir / "historical_biographies_survival.tsv"
    surv_cols = [
        "cohort", "locus_id", "regime", "source", "haplotype_class",
        "n_ancient_matches", "n_unique_hap_matches", "n_regions", "earliest_ce",
        "earliest_id", "earliest_site_or_country", "earliest_region", "earliest_n_obs", "n_markers",
        "living_copies", "het_chance_bound",
    ]
    FAMILY_CLASSES = frozenset({
        "A_intact", "B_intact", "ancestral_trunk_precursor", "single_crossover_recombinant",
        "mutational_nested_precursor_A", "mutational_nested_precursor_B",
        "spatial_partial_or_clipped_A", "spatial_partial_or_clipped_B", "mosaic_or_third_lineage",
    })
    INTER_CLASSES = FAMILY_CLASSES - {"A_intact", "B_intact"}
    surv_row_cnt = 0
    with surv_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(surv_cols)
        for lid in ordered_lids:
            r = all_loci[lid]
            for src_lbl, sdoc in (("akbari_partial_udg", r["akbari_survival"]), ("ancient_diploid_hom", r["diploid_survival"])):
                for cls, info in sorted(sdoc.get("by_class", {}).items()):
                    if cls not in FAMILY_CLASSES:
                        continue
                    ex0 = info["earliest_examples"][0]
                    w.writerow([
                        r["cohort"], lid, r["regime"]["regime"], src_lbl, cls,
                        info["n_ancient_matches"], info["n_unique_hap_matches"], info["n_regions"], info["earliest_ce"],
                        ex0["genetic_id"], ex0["country"], ex0["region"], ex0["n_obs"], ex0["n_total"],
                        ex0["living_copies"], ex0["het_chance_bound"],
                    ])
                    surv_row_cnt += 1

    # Archive Stage E densification markers + full detail JSON.gz outside Git
    se_gz = args.archive_dir / "stage_e_densification_markers.tsv.gz"
    with se_gz.open("wb") as raw_f, gzip.GzipFile(filename="stage_e_densification_markers.tsv", mode="wb", fileobj=raw_f, mtime=0) as gz:
        buf = ["\t".join(["locus_id", "chrom", "bp", "alleles", "arm", "side", "sign", "z0", "z1", "r2_p", "r2_holm"])]
        for row in sorted(se_dens_rows, key=lambda x: (x[1], x[2], x[0])):
            buf.append("\t".join(str(v) for v in row))
        gz.write(("\n".join(buf) + "\n").encode("utf-8"))

    detail_gz = args.archive_dir / "historical_biographies_detail.json.gz"
    with detail_gz.open("wb") as raw_f, gzip.GzipFile(filename="historical_biographies_detail.json", mode="wb", fileobj=raw_f, mtime=0) as gz:
        gz.write(canonical({"design_sha256": DESIGN_PIN, "reserve_spent": 0, "loci_detail": all_detail}) + b"\n")

    # Cohort summaries
    def _summarize(lids: list[str]) -> dict[str, Any]:
        sub = [all_loci[k] for k in lids]
        return {
            "n_loci": len(sub),
            "n_coldspots": sum(1 for x in sub if x["coldspot"]),
            "regimes": dict(sorted(Counter(x["regime"]["regime"] for x in sub).items())),
            "n_local_branch_islands": sum(1 for x in sub if x["regime"]["local_branch_island"]),
            "split_topologies": dict(sorted(Counter(x["polarity"]["split_topology"] for x in sub).items())),
            "archaic_status": dict(sorted(Counter(x["polarity"]["archaic_status"] for x in sub).items())),
            "age_polarity": dict(sorted(Counter(x["polarity"]["age_polarity"] for x in sub).items())),
            "n_atlas_geo_holm_pass": sum(1 for x in sub if x["atlas_geo_test"].get("holm_pass")),
            "n_atlas_temp_holm_pass": sum(1 for x in sub if x["atlas_temp_test"].get("holm_pass")),
            "n_akbari_geo_holm_pass": sum(1 for x in sub if x["akbari_geo_test"].get("holm_pass")),
            "n_akbari_temp_holm_pass": sum(1 for x in sub if x["akbari_temp_test"].get("holm_pass")),
            "n_loci_akbari_exact_survival": sum(
                1 for x in sub if any(k in FAMILY_CLASSES for k in x["akbari_survival"].get("by_class", {}))
            ),
            "n_loci_akbari_recomb_survival": sum(
                1 for x in sub if any(k in INTER_CLASSES for k in x["akbari_survival"].get("by_class", {}))
            ),
            "n_loci_diploid_hom_survival": sum(
                1 for x in sub if any(k in FAMILY_CLASSES for k in x["diploid_survival"].get("by_class", {}))
            ),
            "n_loci_with_refseq_genes": sum(1 for x in sub if x["genes"]["n_genes"] > 0),
            "n_loci_with_sweep_overlap": sum(1 for x in sub if len(x["sweep_overlaps"]) > 0),
            "archaic_branch_loci": [x["locus_id"] for x in sub if x["polarity"]["archaic_status"] in ("archaic_A", "archaic_B")],
            "younger_expansion_loci": [x["locus_id"] for x in sub if x["polarity"]["age_polarity"] in ("A_younger_expansion", "B_younger_expansion")],
        }

    tiera_lids = [k for k in prim_lids if all_loci[k]["cohort"] == "tier_a_30"]
    stgd_lids = [k for k in prim_lids if all_loci[k]["cohort"] == "stage_d_other_41"]
    stge_lids = [k for k in prim_lids if all_loci[k]["cohort"] == "stage_e_novel_30"]

    summary_doc = {
        "audit": "historical_biographies",
        "design_sha256": DESIGN_PIN,
        "reserve_spent": 0,
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "h5py": h5py.__version__,
            "toolkit_versions": toolkit_versions(),
            "workers": workers,
            "elapsed_seconds": round(time.monotonic() - started, 2),
        },
        "input_pins": {
            "catalog": catalog_pins(),
            "myf_ledger": MYF_LEDGER_PIN,
            "dens_markers": DENS_MARKERS_PIN,
            "stage_e_ledger": STAGE_E_LEDGER_PIN,
            "partition": PARTITION_PIN,
            "native_map": NATIVE_MAP_PIN,
            "intake": INTAKE_PIN,
            "akbari_people": AKBARI_PEOPLE_PIN,
            "chrx_h5": CHRX_H5_PIN,
            "epo_tar_bz2": EPO_TAR_PIN,
            "archaic_panel": ARCHAIC_PANEL_PIN,
            "refseq_gz": REFSEQ_PIN,
            "markers_snp": MARKERS_SNP_PIN,
            "phase3_manifest": phase3.MANIFEST,
        },
        "cohorts": {
            "n_primary_101": len(prim_lids),
            "n_tier_a_30": len(tiera_lids),
            "n_stage_d_other_41": len(stgd_lids),
            "n_stage_e_novel_30": len(stge_lids),
            "n_companions": 1,
        },
        "epo_vs_ape_gate": epo_gate,
        "serial_determinism": serial_det,
        "stage_e_densification": {
            "n_loci": len(stge_lids),
            "n_total_passed": len(se_dens_rows),
            "n_loci_with_added": sum(1 for k in stge_lids if len([r for r in se_dens_rows if r[0] == k]) > 0),
            "n_tv_passed": sum(1 for r in se_dens_rows if r[4] == "tv"),
            "n_ti_passed": sum(1 for r in se_dens_rows if r[4] == "ti"),
            "n_flank_passed": sum(1 for r in se_dens_rows if r[5] != "inside"),
            "null_passed_5replays": se_null_tot,
            "null_max_passed": max(se_null_tot) if se_null_tot else 0,
        },
        "spatiotemporal_controls": {
            "n_geo_tests": sum(1 for k in prim_lids if all_loci[k]["atlas_geo_test"].get("testable")),
            "n_geo_holm_pass": sum(1 for k in prim_lids if all_loci[k]["atlas_geo_test"].get("holm_pass")),
            "n_temp_tests": sum(1 for k in prim_lids if all_loci[k]["atlas_temp_test"].get("testable")),
            "n_temp_holm_pass": sum(1 for k in prim_lids if all_loci[k]["atlas_temp_test"].get("holm_pass")),
            "temp_null_passes_5replays": temp_null_passes,
            "temp_null_max_pass": max(temp_null_passes) if temp_null_passes else 0,
            "n_akbari_geo_tests": sum(1 for k in prim_lids if all_loci[k]["akbari_geo_test"].get("testable")),
            "n_akbari_geo_holm_pass": sum(1 for k in prim_lids if all_loci[k]["akbari_geo_test"].get("holm_pass")),
            "n_akbari_temp_tests": sum(1 for k in prim_lids if all_loci[k]["akbari_temp_test"].get("testable")),
            "n_akbari_temp_holm_pass": sum(1 for k in prim_lids if all_loci[k]["akbari_temp_test"].get("holm_pass")),
        },
        "summary_primary_101": _summarize(prim_lids),
        "summary_tier_a_30": _summarize(tiera_lids),
        "summary_stage_d_other_41": _summarize(stgd_lids),
        "summary_stage_e_novel_30": _summarize(stge_lids),
        "summary_companion_1": _summarize(["comp_1_66002b23"]),
        "archive": {
            "catalog_tsv": {"rows": len(ordered_lids), "bytes": cat_tsv.stat().st_size, "sha256": file_sha256(cat_tsv)},
            "spatiotemporal_tsv": {"rows": len(ordered_lids), "bytes": st_tsv.stat().st_size, "sha256": file_sha256(st_tsv)},
            "survival_tsv": {"rows": surv_row_cnt, "bytes": surv_tsv.stat().st_size, "sha256": file_sha256(surv_tsv)},
            "stage_e_densification_tsv_gz": {"rows": len(se_dens_rows), "bytes": se_gz.stat().st_size, "sha256": file_sha256(se_gz)},
            "detail_json_gz": {"bytes": detail_gz.stat().st_size, "sha256": file_sha256(detail_gz)},
        },
    }
    (args.out_dir / "historical_biographies.json").write_text(json.dumps(summary_doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        f"DONE historical_biographies in {summary_doc['runtime']['elapsed_seconds']}s: "
        f"101 primary + 1 companion | EPO={epo_gate['n_agree']}/{epo_gate['n_overlap']} ({epo_gate['concordance']:.5f}) | "
        f"StageE_dens={len(se_dens_rows)} (null_max={max(se_null_tot) if se_null_tot else 0}) | "
        f"regimes={summary_doc['summary_primary_101']['regimes']} | "
        f"geo={summary_doc['spatiotemporal_controls']['n_geo_holm_pass']}/{summary_doc['spatiotemporal_controls']['n_geo_tests']} | "
        f"temp={summary_doc['spatiotemporal_controls']['n_temp_holm_pass']}/{summary_doc['spatiotemporal_controls']['n_temp_tests']} (null_max={max(temp_null_passes) if temp_null_passes else 0}) | "
        f"det=chr21+chr22, reserve_spent=0",
        flush=True,
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "panel-dir", "release-dir", "markers-snp",
        "myf-ledger", "dens-markers", "stage-e-ledger",
        "phase-root", "phase-manifest", "chrx-h5",
        "epo-tar-bz2", "archaic-panel", "refseq-gz",
        "diploid-dir", "diploid-manifest",
        "partition", "native-map", "source", "akbari-release-dir",
        "out-dir", "archive-dir",
    ):
        ap.add_argument("--" + name, required=True, type=Path)
    ap.add_argument("--epo-cache", type=Path, default=None)
    ap.add_argument("--workers", type=int, default=8)
    run(ap.parse_args())


if __name__ == "__main__":
    main()
