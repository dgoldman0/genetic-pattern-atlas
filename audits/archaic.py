"""Pre-registered audit: Archaic hominin and ancestral outgroup patterns in Pattern Atlas.

Implements Modules A1 and A2 specified in `audits/ARCHAIC_DESIGN.md` read-only on frozen
`atlas-catalog` (`91f503e7...`) and pinned AADR v66.p1 `2M` archaic/ape genotypes plus
optional Tier 2 Ensembl GRCh37 e71 6-primate EPO ancestral polarization:
- Module A1: Archaic vs. retained-ancestral (ILS) vs. modern-derived classification across
  all 3,131 rare clusters, 47 admitted mini-Y cores, 67 regional extensions, and 919
  `local_combination`s (Tier 1 and Tier 1+2 separately), with 200-draw MAF-matched shuffled
  nulls, 999-draw bait-ascertainment-stratified 500 kb bin enrichment, and worked dossiers
  (including EPAS1/TMEM247, GPHN, and Karasuk-3 chr12).
- Module A2: 22-autosome companion archaic-guided haplotype discovery across MAF 0.5%-50%
  (reporting strictly unpeeked 18 autosomes separately from all 22 autosomes), evaluated
  strictly out-of-sample on `held_all` and `fit_only` with `non-SSA` + `LOCO PC1..PC10`
  controls, MAF-matched `Ctrl 1`, spacing+MAF-matched `Ctrl 2`, and 1240K bait stratification.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
import json
import math
import multiprocessing
from pathlib import Path
import subprocess
import tarfile
import time
from typing import Any

import numpy as np

from pattern_atlas import __version__, canonical_json
from pattern_atlas.adapters.discovery import (
    file_sha256,
    in_masked_region,
    load_panel_marker_axes,
    read_intervals,
    related_components,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, COLLECTION, GRID
from pattern_atlas.components import rare_components
from pattern_atlas.models.archaic import (
    classify_archaic_pattern,
    classify_archaic_sites,
    connected_components_from_pairs,
    discover_replicated_pairs,
    match_spacing_control_pairs,
    polarize_ancestral_tier1,
    score_two_half_pair,
    stratified_bin_enrichment,
    validate_tier2_ancestral,
)
from pattern_atlas.models.baselines import fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.recognition import (
    fit_rare_cluster,
    polarize_minor_diploid,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns

DESIGN_FILE = Path(__file__).with_name("ARCHAIC_DESIGN.md")
DESIGN_SHA256 = "e3a71a937446457f9bae96f13d9726f446bb60d3cc88660ed5ef1c2190b8c157"
PIN_STUDY73_TSV = "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58"

CORE4_DIPLOID = ("Denisova3.DG", "AltaiNeanderthal.DG", "Vindija.DG", "Chagyrskaya8.DG")
CORE4_REPLICATES = ("Denisova3_snpAD.DG", "Denisova.SG", "AltaiNeanderthal_snpAD.DG", "Chagyrskaya8.SG")
EXT4_ARCHAIC = ("Denisova11.SG", "Denisova25.SG", "Mandrin_1600.WGC.SG", "Mezmaiskaya1.SG")
SENS5_QUESTIONABLE = ("Goyet_final.SG", "Les_Cottes_final.SG", "Mezmaiskaya2_final.SG", "VindijaG1_final.SG", "Spy_final.SG")
OUTGROUPS = ("Chimp.REF", "Gorilla.REF")
HUMAN_CONTROLS = ("Ust_Ishim.DG", "I3950.DG")
ALL_EXTRACT = list(CORE4_DIPLOID + CORE4_REPLICATES + EXT4_ARCHAIC + SENS5_QUESTIONABLE + OUTGROUPS + HUMAN_CONTROLS)

PRIMARY_NEAN = ("AltaiNeanderthal.DG", "Vindija.DG", "Chagyrskaya8.DG")
PRIMARY_DEN = ("Denisova3.DG", "Denisova25.SG")
PRIMARY_ARCHAICS = PRIMARY_NEAN + PRIMARY_DEN
PILOT_CHROMS = frozenset({2, 9, 12, 22})

# GRCh37 centromere gaps (matching SWEEPS_DESIGN.md / Study 73)
GRCH37_CENTROMERES: dict[int, tuple[int, int]] = {
    1: (121_300_000, 144_650_000), 2: (92_150_000, 95_450_000), 3: (90_400_000, 93_550_000),
    4: (49_050_000, 52_750_000), 5: (46_250_000, 49_600_000), 6: (58_750_000, 62_000_000),
    7: (57_800_000, 61_900_000), 8: (43_750_000, 46_950_000), 9: (39_100_000, 71_050_000),
    10: (39_100_000, 42_500_000), 11: (51_500_000, 54_900_000), 12: (34_800_000, 37_900_000),
    13: (0, 19_250_000), 14: (0, 20_250_000), 15: (0, 22_800_000), 16: (35_200_000, 46_550_000),
    17: (22_150_000, 25_400_000), 18: (15_200_000, 18_600_000), 19: (24_450_000, 27_850_000),
    20: (26_300_000, 29_550_000), 21: (0, 14_650_000), 22: (0, 16_900_000),
}

# Exact SWEEPS.md Tier A archaic (15), balancing (3), and key sweep loci for calibration
TIER_A_ARCHAIC: tuple[tuple[str, int, int, int], ...] = (
    ("EPAS1/TMEM247", 2, 46_520_806, 46_711_564),
    ("MUC19/LRRK2", 12, 40_590_546, 40_964_632),
    ("BNC2", 9, 16_409_501, 16_870_841),
    ("OAS1/3", 12, 113_344_582, 113_411_054),
    ("HYAL2", 3, 50_355_221, 50_360_337),
    ("POU2F3", 11, 120_107_349, 120_190_653),
    ("TBX15/WARS2", 1, 119_425_669, 119_683_294),
    ("STAT2", 12, 56_735_381, 56_753_939),
    ("TNFAIP3", 6, 138_188_351, 138_204_449),
    ("SLC30A9", 4, 41_992_489, 42_092_474),
    ("IFIH1", 2, 163_123_589, 163_175_213),
    ("CCR5/LZTFL1", 3, 45_864_808, 46_417_697),
    ("MC1R", 16, 89_978_527, 89_987_385),
    ("SIPA1L2", 1, 232_533_711, 232_697_304),
    ("PNPLA3", 22, 44_319_619, 44_360_368),
)
TIER_A_BALANCING: tuple[tuple[str, int, int, int], ...] = (
    ("GPHN", 14, 66_974_125, 67_648_520),
    ("MAPT/17q21.31", 17, 43_971_748, 44_105_700),
    ("SIGLEC12/6", 19, 51_994_611, 52_035_110),
)

SSA_COUNTRIES = frozenset({
    "Cameroon", "Ethiopia", "Kenya", "Malawi", "South Africa", "Tanzania", "Uganda",
    "Botswana", "Zambia", "Congo", "Democratic Republic of the Congo", "Nigeria",
    "Sudan", "Somalia", "Mali", "Ghana", "Senegal", "Angola", "Namibia", "Zimbabwe",
    "Mozambique", "Sierra Leone", "Gambia", "Burkina Faso", "Benin", "Rwanda",
})
NON_SSA_AFRICA = frozenset({"Egypt", "Morocco", "Tunisia", "Algeria", "Libya", "Spain", "Canary Islands"})
EA_COUNTRIES = frozenset({
    "China", "Japan", "Mongolia", "South Korea", "North Korea", "Taiwan", "Vietnam",
    "Thailand", "Laos", "Cambodia", "Myanmar", "Nepal", "Bhutan", "Indonesia",
    "Philippines", "Malaysia", "Brunei", "Singapore",
})

_A2_CTX: dict[str, Any] = {}


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, np.floating):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, dict):
        return {k: _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    return obj


def _parse_chroms(spec: str | None) -> list[int]:
    if not spec:
        return list(CHROMS)
    out: list[int] = []
    for tok in spec.split(","):
        tok = tok.strip()
        if not tok:
            continue
        if "-" in tok:
            a, b = map(int, tok.split("-", 1))
            out.extend(range(a, b + 1))
        else:
            out.append(int(tok))
    return sorted(set(out))


def extract_archaic_panel(aadr_dir: Path, cache_npz: Path) -> tuple[list[str], np.ndarray, dict[str, str]]:
    """Stream AADR v66.p1 2M.geno.zst once (or verify cache) on exact atlas GRID."""
    snp_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    geno_path = aadr_dir / "2M.geno.zst"
    snp_sha = file_sha256(snp_path)
    if snp_sha != GRID:
        raise ValueError(f"AADR 2M .snp digest mismatch: {snp_sha} != {GRID}")
    pins = {"aadr_2m_snp": snp_sha, "aadr_2m_ind": file_sha256(ind_path)}

    if cache_npz.is_file():
        with np.load(cache_npz, allow_pickle=False) as z:
            names = [str(x) for x in z["names"].tolist()]
            if names == ALL_EXTRACT:
                return names, z["dosages"], pins

    ids = [r.split()[0] for r in ind_path.read_text(encoding="utf-8").splitlines() if r.strip()]
    wanted = set(ALL_EXTRACT)
    missing = wanted - set(ids)
    if missing:
        raise ValueError(f"Missing in AADR .ind: {sorted(missing)}")

    extracted: dict[str, np.ndarray] = {}
    with subprocess.Popen(["zstd", "-qdc", str(geno_path)], stdout=subprocess.PIPE) as proc:
        assert proc.stdout is not None
        header = proc.stdout.read(48).split(b"\x00", 1)[0].decode().split()
        size = int(header[2])
        if header[0] != "TGENO" or int(header[1]) != len(ids) or size != 1_243_531:
            raise ValueError(f"Unexpected TGENO header: {header}")
        width = (size + 3) // 4
        for name in ids:
            line = proc.stdout.read(width)
            if len(line) != width:
                raise ValueError("Truncated TGENO record")
            if name in wanted:
                x = np.frombuffer(line, dtype=np.uint8)
                dose = ((x[:, None] >> np.array([6, 4, 2, 0], np.uint8)) & 3).ravel()[:size]
                extracted[name] = np.where(dose < 3, dose.astype(np.int8), -1)
        tail = proc.stdout.read(1)
        rc = proc.wait()
        if tail != b"" or rc != 0:
            raise ValueError(f"TGENO stream error: tail={len(tail)}, rc={rc}")

    mat = np.stack([extracted[n] for n in ALL_EXTRACT], axis=0)
    cache_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache_npz, names=np.array(ALL_EXTRACT), dosages=mat)
    return list(ALL_EXTRACT), mat, pins


def extract_epo_ancestral_grid(
    aadr_snp_path: Path,
    epo_tar_bz2: Path,
    cache_npz: Path,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Stream Ensembl GRCh37 e71 ancestral FASTAs and extract alleles at all 1,243,531 GRID SNPs.

    Returns `(anc_highconf, anc_anycase, meta)` where each array has length 1,243,531 and values
    in `{-1, 0, 2}` (`2` = allele 1 in `.snp`, `0` = allele 2 in `.snp`, `-1` = missing/ambiguous).
    High-confidence requires UPPERCASE `A/C/G/T` in the Ensembl 6-primate EPO FASTA.
    """
    tar_sha = file_sha256(epo_tar_bz2)
    if cache_npz.is_file():
        with np.load(cache_npz, allow_pickle=False) as z:
            if str(z["tar_sha256"].item()) == tar_sha:
                return z["anc_highconf"], z["anc_anycase"], {"epo_tar_sha256": tar_sha, "cached": True}

    # Index 1-based GRCh37 coordinates and alleles per autosome from verified AADR 2M .snp (== GRID)
    if file_sha256(aadr_snp_path) != GRID:
        raise ValueError("SNP grid mismatch while extracting EPO ancestral alleles")
    by_chrom: dict[int, list[tuple[int, int, str, str]]] = defaultdict(list)
    n_total = 0
    with aadr_snp_path.open(encoding="utf-8") as f:
        for col, line in enumerate(f):
            n_total += 1
            _, ch_s, _, bp_s, a1, a2 = line.split()
            if ch_s.isdigit():
                ch = int(ch_s)
                if 1 <= ch <= 22:
                    by_chrom[ch].append((col, int(bp_s), a1.upper(), a2.upper()))

    anc_hi = np.full(n_total, -1, dtype=np.int8)
    anc_any = np.full(n_total, -1, dtype=np.int8)
    chroms_found: list[int] = []

    with tarfile.open(epo_tar_bz2, "r:bz2") as tf:
        for member in tf:
            if not member.isfile() or not member.name.endswith(".fa"):
                continue
            # Match `homo_sapiens_ancestor_<ch>.fa`
            stem = Path(member.name).stem
            suffix = stem.rsplit("_", 1)[-1]
            if not suffix.isdigit():
                continue
            ch = int(suffix)
            if ch not in by_chrom:
                continue
            fobj = tf.extractfile(member)
            if fobj is None:
                continue
            # Read chromosome sequence into contiguous bytes (~50-250 MB peak, freed each chrom)
            chunks = []
            for raw_line in fobj:
                if raw_line.startswith(b">"):
                    continue
                chunks.append(raw_line.strip())
            seq = b"".join(chunks)
            seq_len = len(seq)
            for col, bp, a1, a2 in by_chrom[ch]:
                pos0 = bp - 1
                if pos0 < 0 or pos0 >= seq_len:
                    continue
                base = chr(seq[pos0])
                b_up = base.upper()
                if b_up == a1:
                    anc_any[col] = 2
                    if base.isupper():
                        anc_hi[col] = 2
                elif b_up == a2:
                    anc_any[col] = 0
                    if base.isupper():
                        anc_hi[col] = 0
            chroms_found.append(ch)
            del seq, chunks

    if sorted(chroms_found) != list(CHROMS):
        raise ValueError(f"Incomplete Ensembl EPO chromosomes extracted: {sorted(chroms_found)}")

    cache_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache_npz, tar_sha256=np.array(tar_sha), anc_highconf=anc_hi, anc_anycase=anc_any)
    return anc_hi, anc_any, {"epo_tar_sha256": tar_sha, "cached": False, "chroms_extracted": sorted(chroms_found)}


def _verify_archaic_qc(names: list[str], dosages: np.ndarray, cat: Any, all_tv_cols: np.ndarray) -> dict[str, Any]:
    idx_n = {n: i for i, n in enumerate(names)}
    gid_map = {m.genetic_id: m for m in cat.cohort.members}
    mid_map = {m.master_id: m for m in cat.cohort.members}
    ctrl_checks = {}
    for cid in HUMAN_CONTROLS:
        m = gid_map.get(cid) or mid_map.get(cid.split(".")[0])
        if m is None:
            ctrl_checks[cid] = {"found": False}
            continue
        raw_p = unpack_dosage(cat.packed, np.array([m.panel_row]), all_tv_cols)[0]
        dr_p = single_draws(raw_p)
        d_aadr = dosages[idx_n[cid], all_tv_cols]
        both_hom = (dr_p >= 0) & ((d_aadr == 0) | (d_aadr == 2))
        agree = int(((dr_p[both_hom] == 1) == (d_aadr[both_hom] == 2)).sum())
        opp = int(((dr_p[both_hom] == 1) != (d_aadr[both_hom] == 2)).sum())
        ctrl_checks[cid] = {
            "cohort_genetic_id": m.genetic_id,
            "both_hom": int(both_hom.sum()),
            "hom_agree": agree,
            "hom_opp": opp,
            "hom_agree_frac": round(agree / max(int(both_hom.sum()), 1), 6),
        }

    rep_checks = {}
    for a, b in (
        ("Denisova3.DG", "Denisova3_snpAD.DG"),
        ("Denisova3.DG", "Denisova.SG"),
        ("AltaiNeanderthal.DG", "AltaiNeanderthal_snpAD.DG"),
        ("Chagyrskaya8.DG", "Chagyrskaya8.SG"),
    ):
        da, db = dosages[idx_n[a], all_tv_cols], dosages[idx_n[b], all_tv_cols]
        both = (da >= 0) & (db >= 0)
        nb = int(both.sum())
        exact = int((da[both] == db[both]).sum())
        opp = int((((da[both] == 0) & (db[both] == 2)) | ((da[both] == 2) & (db[both] == 0))).sum())
        rep_checks[f"{a}__vs__{b}"] = {
            "n_both": nb,
            "exact_concordance": round(exact / max(nb, 1), 6),
            "opposite_homozygotes": opp,
        }

    callability = {
        n: {
            "called_tv": int((dosages[idx_n[n], all_tv_cols] >= 0).sum()),
            "call_frac": round(float((dosages[idx_n[n], all_tv_cols] >= 0).mean()), 4),
            "het_frac": round(
                float((dosages[idx_n[n], all_tv_cols] == 1).sum())
                / max(int((dosages[idx_n[n], all_tv_cols] >= 0).sum()), 1),
                4,
            ),
        }
        for n in names
    }
    return {"orientation_controls": ctrl_checks, "replicate_concordance": rep_checks, "tv_callability": callability}


def _a2_chrom_worker(chrom: int) -> dict[str, Any]:
    """Run Module A2 companion archaic-guided discovery + Ctrl 1 + Ctrl 2 on one chromosome."""
    ctx = _A2_CTX
    packed = ctx["packed"]
    all_tv_cols = ctx["all_tv_cols"]
    all_tv_chroms = ctx["all_tv_chroms"]
    all_tv_bps = ctx["all_tv_bps"]
    all_tv_cms = ctx["all_tv_cms"]
    cat_rows = ctx["cat_rows"]
    held_idx = ctx["held_idx"]
    held_non_ssa = ctx["held_non_ssa"]
    fit_only_idx = ctx["fit_only_idx"]
    cat_idx = ctx["cat_idx"]
    cat_cc_idx = ctx["cat_cc_idx"]
    all_panel_rows = ctx["all_panel_rows"]
    cat_h1 = ctx["cat_h1"]
    cat_h2 = ctx["cat_h2"]
    pcs_ch = ctx["pcs_by_ch"][chrom]
    gcov_ch = ctx["gcov_by_ch"][chrom]
    dosages = ctx["dosages"]
    idx_n = ctx["idx_n"]
    rp_spans_ch = ctx["rp_spans_by_ch"].get(chrom, [])
    lc_spans_ch = ctx["lc_spans_by_ch"].get(chrom, [])
    my_spans_ch = ctx["my_spans_by_ch"].get(chrom, [])
    members = ctx["members"]
    region_names = ctx["region_names"]
    member_regions = ctx["member_regions"]

    X_nuis = np.column_stack([np.ones(len(all_panel_rows)), pcs_ch, gcov_ch])
    cmask = all_tv_chroms == chrom
    c_idx = np.flatnonzero(cmask)

    tier_outputs: dict[str, Any] = {}
    for tier_name in ctx["tier_names"]:
        tdata = ctx["tiers"][tier_name]
        arch_flag = tdata["archaic_derived"]
        hum_flag = tdata["human_derived"]
        der_bit = tdata["derived_bit"]
        p_ref_der = tdata["p_ref_derived"]
        p_ssa_der = tdata["p_ssa_derived"]
        lineage = tdata["lineage"]
        both_lin = tdata["both_lineages_callable"]
        bin_arch_tv = tdata["bin_arch_tv"]
        p90_bait = float(tdata["p90_bait"])

        arch_sel = c_idx[arch_flag[c_idx]]
        ctrl_pool = c_idx[hum_flag[c_idx] & (p_ssa_der[c_idx] < 0.01)]
        bin_all_tv = ctx["bin_all_tv"]

        # Ctrl 1: strict 1:1 MAF-matched human-derived SNPs on the same chromosome (|delta_maf| <= 0.02)
        c1_max_diff = 0.0
        if len(ctrl_pool) > 0 and len(arch_sel) > 0:
            p_c = p_ref_der[ctrl_pool]
            order_c = np.argsort(p_c)
            csort = ctrl_pool[order_c]
            psort = p_c[order_c]
            used = set()
            matched_c1 = []
            for a_i in arch_sel:
                pa = float(p_ref_der[a_i])
                lo = int(np.searchsorted(psort, pa - 0.02, side="left"))
                hi = int(np.searchsorted(psort, pa + 0.02, side="right"))
                best_k = None
                best_d = 1.0
                for cand in range(lo, hi):
                    if cand in used:
                        continue
                    d_m = abs(float(psort[cand]) - pa)
                    if d_m < best_d:
                        best_d = d_m
                        best_k = cand
                if best_k is not None:
                    used.add(best_k)
                    matched_c1.append(int(csort[best_k]))
                    if best_d > c1_max_diff:
                        c1_max_diff = best_d
            ctrl1_sel = np.sort(np.array(matched_c1, dtype=np.int64))
        else:
            ctrl1_sel = np.empty(0, dtype=np.int64)

        def _eval_clusters(sel_idx: np.ndarray, label: str) -> tuple[list[dict[str, Any]], dict[str, Any], list[tuple[int, int, int, float]], set[tuple[int, int]]]:
            if len(sel_idx) < 2:
                return [], {
                    "n_snps": int(len(sel_idx)), "n_pairs_tested": 0, "n_pairs_pass": 0,
                    "n_clusters_m3": 0, "n_rep_pc10_nonssa_ge03": 0,
                }, [], set()
            cols = all_tv_cols[sel_idx]
            bps = all_tv_bps[sel_idx]
            cms = all_tv_cms[sel_idx]
            dbits = der_bit[sel_idx]
            prefs = p_ref_der[sel_idx]
            lin = lineage[sel_idx]
            blin = both_lin[sel_idx]

            dr_cat = polarize_minor_draws(single_draws(unpack_dosage(packed, cat_rows, cols)), dbits)
            tested, passed = discover_replicated_pairs(dr_cat, cat_h1, cat_h2, bps, cms, min_z=4.0)
            comps = connected_components_from_pairs(passed, min_size=3)

            clusters: list[dict[str, Any]] = []
            if comps:
                # Unpack only columns belonging to discovered clusters across full cohort once
                used_local = sorted({u for comp in comps for u in comp})
                loc_map = {u: k for k, u in enumerate(used_local)}
                dr_all_sub = polarize_minor_draws(
                    single_draws(unpack_dosage(packed, all_panel_rows, cols[used_local])),
                    dbits[used_local],
                )

                for comp in comps:
                    c_arr = np.array(comp, dtype=np.int64)
                    sub_pos = np.array([loc_map[u] for u in comp], dtype=np.int64)
                    ev_p = sub_pos[::2]
                    od_p = sub_pos[1::2]
                    ev_pr = prefs[c_arr[::2]]
                    od_pr = prefs[c_arr[1::2]]

                    def _half_post(sp: np.ndarray, pr: np.ndarray) -> np.ndarray:
                        sub_a = dr_all_sub[:, sp]
                        sub_c = sub_a[cat_idx]
                        if len(sp) == 1:
                            return np.where(sub_a[:, 0] >= 0, (sub_a[:, 0] == 1).astype(np.float64), np.nan)
                        mod = fit_rare_cluster(sub_c, np.clip(pr, 1e-4, 0.5), max_k=1)
                        obs = (sub_a >= 0).any(axis=1)
                        if mod.n_states > 1:
                            p = two_copy_carrier_posterior(sub_a, mod, mode="pseudohaploid")[:, 0]
                        else:
                            no = (sub_a >= 0).sum(axis=1)
                            p = np.where(no > 0, (sub_a == 1).sum(axis=1) / np.maximum(no, 1), np.nan)
                        return np.where(obs, p, np.nan)

                    pe, po = _half_post(ev_p, ev_pr), _half_post(od_p, od_pr)

                    def _resid_cat(y: np.ndarray) -> np.ndarray:
                        ok_c = np.isfinite(y[cat_cc_idx])
                        if int(ok_c.sum()) < 30:
                            return np.full_like(y, np.nan)
                        Xc, yc = X_nuis[cat_cc_idx][ok_c], y[cat_cc_idx][ok_c]
                        # Ridge penalty 10.0 on non-intercept columns (matching persistence_scale)
                        eye = np.eye(Xc.shape[1])
                        eye[0, 0] = 0.0
                        beta = np.linalg.solve(Xc.T @ Xc + 10.0 * eye, Xc.T @ yc)
                        return y - X_nuis @ beta

                    re, ro = _resid_cat(pe), _resid_cat(po)

                    def _corr_stats(a: np.ndarray, b: np.ndarray, idxs: np.ndarray) -> tuple[float | None, int, float | None]:
                        m_ok = np.isfinite(a[idxs]) & np.isfinite(b[idxs])
                        n_ok = int(m_ok.sum())
                        if n_ok < 50:
                            return None, n_ok, None
                        va, vb = a[idxs][m_ok], b[idxs][m_ok]
                        if np.std(va) < 1e-8 or np.std(vb) < 1e-8:
                            return None, n_ok, None
                        r = float(np.corrcoef(va, vb)[0, 1])
                        # Fisher z two-sided p
                        rc = max(min(r, 0.999999), -0.999999)
                        z = 0.5 * math.log((1.0 + rc) / (1.0 - rc)) * math.sqrt(max(n_ok - 3, 1))
                        p_val = math.erfc(abs(z) / math.sqrt(2.0))
                        return round(r, 4), n_ok, p_val

                    r_raw, n_h, _ = _corr_stats(pe, po, held_idx)
                    r_nonssa, n_ns, _ = _corr_stats(pe, po, held_non_ssa)
                    r_pc10_all, _, _ = _corr_stats(re, ro, held_idx)
                    r_pc10_ns, _, p_pc10_ns = _corr_stats(re, ro, held_non_ssa)
                    r_fit_pc10, n_fit, _ = _corr_stats(re, ro, fit_only_idx)

                    replicated = bool(
                        n_ns >= 50
                        and r_pc10_ns is not None
                        and r_pc10_ns >= 0.30
                        and p_pc10_ns is not None
                        and p_pc10_ns <= 0.001
                        and r_fit_pc10 is not None
                        and r_fit_pc10 > 0.0
                    )

                    # Full-cluster carrier stats on held_all (for archaic discovered clusters)
                    s_bp, e_bp = int(bps[c_arr[0]]), int(bps[c_arr[-1]])
                    max_maf = float(prefs[c_arr].max())
                    med_maf = float(np.median(prefs[c_arr]))
                    maf_band = "<3%" if max_maf < 0.03 else ("3-5%" if max_maf < 0.05 else ">=5%_new_regime")
                    mid_bin = (chrom, ((s_bp + e_bp) // 2) // 500_000)
                    bait_val = int(bin_arch_tv.get(mid_bin, 0))
                    elevated_bait = bait_val > p90_bait

                    ov_rp = sum(1 for s2, e2 in rp_spans_ch if s2 <= e_bp and e2 >= s_bp)
                    ov_lc = sum(1 for s2, e2 in lc_spans_ch if s2 <= e_bp and e2 >= s_bp)
                    ov_my = sum(1 for s2, e2 in my_spans_ch if s2 <= e_bp and e2 >= s_bp)
                    ov_ta = [nm for nm, lc, ls, le in TIER_A_ARCHAIC if lc == chrom and ls - 100_000 <= e_bp and le + 100_000 >= s_bp]
                    ov_tb = [nm for nm, lc, ls, le in TIER_A_BALANCING if lc == chrom and ls - 100_000 <= e_bp and le + 100_000 >= s_bp]

                    # Diploid forced check in Primary Archaics + earliest/peak held-out carriers for replicating archaic clusters
                    forced_nean = forced_den = False
                    peak_region = None
                    earliest_held = None
                    n_conf_held = 0
                    if label == "archaic_derived":
                        pol_a = polarize_minor_diploid(dosages[:, cols[c_arr]], dbits[c_arr])
                        for nm in PRIMARY_NEAN:
                            row = pol_a[idx_n[nm]]
                            if int((row >= 0).sum()) == len(c_arr) and int((row == 0).sum()) == 0 and int((row == 1).sum()) <= 1:
                                forced_nean = True
                        for nm in PRIMARY_DEN:
                            row = pol_a[idx_n[nm]]
                            if int((row >= 0).sum()) == len(c_arr) and int((row == 0).sum()) == 0 and int((row == 1).sum()) <= 1:
                                forced_den = True
                        if replicated:
                            mod_full = fit_rare_cluster(dr_all_sub[cat_idx][:, sub_pos], np.clip(prefs[c_arr], 1e-4, 0.5), max_k=1)
                            if mod_full.n_states > 1:
                                pf_full = two_copy_carrier_posterior(dr_all_sub[:, sub_pos], mod_full, mode="pseudohaploid")[:, 0]
                                nmin_full = (dr_all_sub[:, sub_pos] == 1).sum(axis=1)
                                conf_h = [int(i) for i in held_idx if pf_full[int(i)] >= 0.80 and nmin_full[int(i)] >= 2]
                                n_conf_held = len(conf_h)
                                if conf_h:
                                    reg_c = Counter(region_names[member_regions[i]] for i in conf_h)
                                    peak_region = reg_c.most_common(1)[0][0]
                                    dated = []
                                    for i in conf_h:
                                        m_obj = members[i]
                                        try:
                                            dt = m_obj.mean_ce
                                        except ValueError:
                                            dt = None
                                        if dt is not None:
                                            dated.append((dt, m_obj.master_id, m_obj.country(prefer_registry=False)))
                                    if dated:
                                        dated.sort()
                                        earliest_held = f"{dated[0][1]}|{dated[0][2]}|{int(round(dated[0][0]))}"

                    lc_cnt = Counter(int(x) for x in lin[c_arr])
                    clusters.append({
                        "set": label,
                        "tier": tier_name,
                        "chrom": chrom,
                        "start_bp": s_bp,
                        "end_bp": e_bp,
                        "span_bp": e_bp - s_bp,
                        "span_cm": round(float(cms[c_arr[-1]] - cms[c_arr[0]]), 5),
                        "n_markers": len(comp),
                        "n_both_lineages_callable": int(blin[c_arr].sum()),
                        "lineage_counts": {"nean": lc_cnt.get(1, 0), "den": lc_cnt.get(2, 0), "shared": lc_cnt.get(3, 0)},
                        "forced_nean": forced_nean,
                        "forced_den": forced_den,
                        "med_ref_maf": round(med_maf, 4),
                        "max_ref_maf": round(max_maf, 4),
                        "maf_band": maf_band,
                        "bin_arch_tv_500kb": bait_val,
                        "elevated_bait_gt_p90": elevated_bait,
                        "raw_r": r_raw,
                        "nonssa_r": r_nonssa,
                        "pc10_all_r": r_pc10_all,
                        "pc10_nonssa_r": r_pc10_ns,
                        "pc10_nonssa_p": p_pc10_ns,
                        "fit_pc10_r": r_fit_pc10,
                        "n_held_nonssa": n_ns,
                        "n_fit": n_fit,
                        "replicated": replicated,
                        "n_conf_held_carriers": n_conf_held,
                        "peak_region_held": peak_region,
                        "earliest_held_carrier": earliest_held,
                        "ov_atlas_rare_pair": ov_rp,
                        "ov_atlas_local_comb": ov_lc,
                        "ov_mini_y_47": ov_my,
                        "novel_vs_atlas": (ov_rp == 0 and ov_lc == 0 and ov_my == 0),
                        "tier_a_archaic_overlap": ov_ta,
                        "tier_a_balancing_overlap": ov_tb,
                    })

            summary = {
                "n_snps": int(len(sel_idx)),
                "n_pairs_tested": len(tested),
                "n_pairs_pass": len(passed),
                "pair_pass_rate": round(len(passed) / max(len(tested), 1), 5),
                "n_clusters_m3": len(clusters),
                "n_rep_pc10_nonssa_ge03": sum(1 for x in clusters if x["replicated"]),
            }
            passed_set = {(int(u), int(v)) for u, v, _, _ in passed}
            return clusters, summary, tested, passed_set

        a_cl, a_sum, a_tested, a_passed_set = _eval_clusters(arch_sel, "archaic_derived")
        c1_cl, c1_sum, _, _ = _eval_clusters(ctrl1_sel, "ctrl1_maf_matched")
        c1_sum["max_abs_maf_diff"] = round(c1_max_diff, 5)

        # Ctrl 2: Strictly registered spacing + MAF + local-density matched human-derived pairs
        # (|log(bp'/bp)| <= 0.25, |cm' - cm| <= 0.05, |maf' - maf| <= 0.02; zero MAF fallback)
        c2_matched = 0
        c2_arch_pass = 0
        c2_ctrl_pass = 0
        c2_both_pass = 0
        c2_arch_only = 0
        c2_ctrl_only = 0
        max_dlbp = max_dcm = max_dmaf = 0.0
        sum_dlbp = sum_dcm = sum_dmaf = 0.0
        arch_pair_rs: list[float] = []
        ctrl2_pair_rs: list[float] = []
        if a_tested and len(ctrl_pool) >= 2:
            arch_dens = np.array([bin_all_tv.get((chrom, int(bp) // 500_000), 0) for bp in all_tv_bps[arch_sel]], dtype=np.float64)
            ctrl_dens = np.array([bin_all_tv.get((chrom, int(bp) // 500_000), 0) for bp in all_tv_bps[ctrl_pool]], dtype=np.float64)
            c2_triples = match_spacing_control_pairs(
                a_tested, p_ref_der[arch_sel],
                all_tv_bps[ctrl_pool], all_tv_cms[ctrl_pool], p_ref_der[ctrl_pool],
                target_local_density=arch_dens,
                ctrl_local_density=ctrl_dens,
                max_log_bp_diff=0.25,
                max_cm_diff=0.05,
                max_maf_diff=0.02,
                return_target_indices=True,
                seed_label=f"{tier_name}:chr{chrom}",
            )
            c2_matched = len(c2_triples)
            if c2_triples:
                used_c2 = sorted({u for _, ci, cj in c2_triples for u in (ci, cj)})
                c2_map = {u: k for k, u in enumerate(used_c2)}
                dr_c2_all = polarize_minor_draws(
                    single_draws(unpack_dosage(packed, all_panel_rows, all_tv_cols[ctrl_pool[used_c2]])),
                    der_bit[ctrl_pool[used_c2]],
                )
                dr_c2_cat = dr_c2_all[cat_idx]

                used_a = sorted({u for t_idx, _, _ in c2_triples for u in (a_tested[t_idx][0], a_tested[t_idx][1])})
                a_map = {u: k for k, u in enumerate(used_a)}
                dr_a_all = polarize_minor_draws(
                    single_draws(unpack_dosage(packed, all_panel_rows, all_tv_cols[arch_sel[used_a]])),
                    der_bit[arch_sel[used_a]],
                )

                # Cache LOCO PC1..PC10 residualized allele draws for held-out pair-level correlation audit
                eye_n = np.eye(X_nuis.shape[1])
                eye_n[0, 0] = 0.0

                def _resid_single_col(col_all: np.ndarray) -> np.ndarray:
                    y = np.where(col_all >= 0, col_all.astype(np.float64), np.nan)
                    ok_c = np.isfinite(y[cat_cc_idx])
                    if int(ok_c.sum()) < 30:
                        return np.full_like(y, np.nan)
                    Xc, yc = X_nuis[cat_cc_idx][ok_c], y[cat_cc_idx][ok_c]
                    beta = np.linalg.solve(Xc.T @ Xc + 10.0 * eye_n, Xc.T @ yc)
                    return y - X_nuis @ beta

                def _pair_pc10_r(ra: np.ndarray, rb: np.ndarray) -> float | None:
                    ok = np.isfinite(ra[held_non_ssa]) & np.isfinite(rb[held_non_ssa])
                    if int(ok.sum()) < 50:
                        return None
                    va, vb = ra[held_non_ssa][ok], rb[held_non_ssa][ok]
                    if np.std(va) < 1e-8 or np.std(vb) < 1e-8:
                        return None
                    return float(np.corrcoef(va, vb)[0, 1])

                res_a_cache = {u: _resid_single_col(dr_a_all[:, a_map[u]]) for u in used_a}
                res_c_cache = {u: _resid_single_col(dr_c2_all[:, c2_map[u]]) for u in used_c2}

                for t_idx, ci, cj in c2_triples:
                    ai, aj, a_bp, a_cm = a_tested[t_idx]
                    c_bp = int(all_tv_bps[ctrl_pool[cj]] - all_tv_bps[ctrl_pool[ci]])
                    c_cm = float(all_tv_cms[ctrl_pool[cj]] - all_tv_cms[ctrl_pool[ci]])
                    a_maf = 0.5 * float(p_ref_der[arch_sel[ai]] + p_ref_der[arch_sel[aj]])
                    c_maf = 0.5 * float(p_ref_der[ctrl_pool[ci]] + p_ref_der[ctrl_pool[cj]])
                    dlbp = abs(math.log(max(float(c_bp), 1.0)) - math.log(max(float(a_bp), 1.0)))
                    dcm = abs(c_cm - a_cm)
                    dmaf = abs(c_maf - a_maf)
                    max_dlbp = max(max_dlbp, dlbp)
                    max_dcm = max(max_dcm, dcm)
                    max_dmaf = max(max_dmaf, dmaf)
                    sum_dlbp += dlbp
                    sum_dcm += dcm
                    sum_dmaf += dmaf

                    a_ok = (ai, aj) in a_passed_set
                    c_ok, _, _ = score_two_half_pair(dr_c2_cat[:, c2_map[ci]], dr_c2_cat[:, c2_map[cj]], cat_h1, cat_h2, min_z=4.0)
                    if a_ok:
                        c2_arch_pass += 1
                    if c_ok:
                        c2_ctrl_pass += 1
                    if a_ok and c_ok:
                        c2_both_pass += 1
                    elif a_ok and not c_ok:
                        c2_arch_only += 1
                    elif c_ok and not a_ok:
                        c2_ctrl_only += 1

                    ra_val = _pair_pc10_r(res_a_cache[ai], res_a_cache[aj])
                    rc_val = _pair_pc10_r(res_c_cache[ci], res_c_cache[cj])
                    if ra_val is not None and rc_val is not None:
                        arch_pair_rs.append(round(ra_val, 5))
                        ctrl2_pair_rs.append(round(rc_val, 5))

        tier_outputs[tier_name] = {
            "archaic_summary": a_sum,
            "ctrl1_summary": c1_sum,
            "ctrl2_spacing_matched": {
                "n_pairs_tested": len(a_tested),
                "n_pairs_matched": c2_matched,
                "match_rate": round(c2_matched / max(len(a_tested), 1), 5),
                "arch_matched_pass": c2_arch_pass,
                "n_pairs_pass": c2_ctrl_pass,
                "both_pass": c2_both_pass,
                "arch_only_pass": c2_arch_only,
                "ctrl2_only_pass": c2_ctrl_only,
                "pair_pass_rate": round(c2_ctrl_pass / max(c2_matched, 1), 5),
                "max_abs_log_bp_diff": round(max_dlbp, 5),
                "max_abs_cm_diff": round(max_dcm, 5),
                "max_abs_maf_diff": round(max_dmaf, 5),
                "sum_abs_log_bp_diff": round(sum_dlbp, 5),
                "sum_abs_cm_diff": round(sum_dcm, 5),
                "sum_abs_maf_diff": round(sum_dmaf, 5),
                "arch_matched_pc10_nonssa_rs": arch_pair_rs,
                "ctrl2_matched_pc10_nonssa_rs": ctrl2_pair_rs,
            },
            "archaic_clusters": a_cl,
            "ctrl1_clusters": c1_cl,
        }

    return {"chrom": chrom, "tiers": tier_outputs}


def _exact_one_sided_binom_ge(k: int, n: int) -> float:
    """Exact one-sided Binomial(n, 0.5) upper-tail probability P(X >= k)."""
    if n <= 0:
        return 1.0
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    if n <= 1000:
        # Exact log-space sum for complete numerical stability
        log2n = n * math.log(2.0)
        tot = 0.0
        for i in range(k, n + 1):
            tot += math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) - log2n)
        return min(max(tot, 0.0), 1.0)
    z = (k - 0.5 - 0.5 * n) / (0.5 * math.sqrt(n))
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def _aggregate_a2(
    chrom_results: dict[int, dict[str, Any]],
    tier_name: str,
    chrom_subset: list[int],
) -> dict[str, Any]:
    """Aggregate Module A2 discovery + Ctrl 1 + strictly matched Ctrl 2 counts over a chrom subset."""
    a_snps = a_tested = a_pass = 0
    c1_snps = c1_tested = c1_pass = 0
    c1_max_maf = 0.0
    c2_matched = c2_arch_pass = c2_pass = c2_both = c2_a_only = c2_c_only = 0
    c2_max_lbp = c2_max_cm = c2_max_maf = 0.0
    c2_sum_lbp = c2_sum_cm = c2_sum_maf = 0.0
    all_arch_rs: list[float] = []
    all_ctrl2_rs: list[float] = []
    a_clusters: list[dict[str, Any]] = []
    c1_clusters: list[dict[str, Any]] = []

    for ch in chrom_subset:
        tr = chrom_results[ch]["tiers"][tier_name]
        a_snps += tr["archaic_summary"]["n_snps"]
        a_tested += tr["archaic_summary"]["n_pairs_tested"]
        a_pass += tr["archaic_summary"]["n_pairs_pass"]
        c1_snps += tr["ctrl1_summary"]["n_snps"]
        c1_tested += tr["ctrl1_summary"]["n_pairs_tested"]
        c1_pass += tr["ctrl1_summary"]["n_pairs_pass"]
        c1_max_maf = max(c1_max_maf, float(tr["ctrl1_summary"].get("max_abs_maf_diff", 0.0)))
        c2r = tr["ctrl2_spacing_matched"]
        c2_matched += c2r["n_pairs_matched"]
        c2_arch_pass += c2r["arch_matched_pass"]
        c2_pass += c2r["n_pairs_pass"]
        c2_both += c2r["both_pass"]
        c2_a_only += c2r["arch_only_pass"]
        c2_c_only += c2r["ctrl2_only_pass"]
        c2_max_lbp = max(c2_max_lbp, float(c2r["max_abs_log_bp_diff"]))
        c2_max_cm = max(c2_max_cm, float(c2r["max_abs_cm_diff"]))
        c2_max_maf = max(c2_max_maf, float(c2r["max_abs_maf_diff"]))
        c2_sum_lbp += float(c2r["sum_abs_log_bp_diff"])
        c2_sum_cm += float(c2r["sum_abs_cm_diff"])
        c2_sum_maf += float(c2r["sum_abs_maf_diff"])
        all_arch_rs.extend(c2r["arch_matched_pc10_nonssa_rs"])
        all_ctrl2_rs.extend(c2r["ctrl2_matched_pc10_nonssa_rs"])
        a_clusters.extend(tr["archaic_clusters"])
        c1_clusters.extend(tr["ctrl1_clusters"])

    a_rep = [x for x in a_clusters if x["replicated"]]
    c1_rep = [x for x in c1_clusters if x["replicated"]]
    a_rep.sort(key=lambda x: (-(x["pc10_nonssa_r"] or -1.0), -x["n_markers"]))

    # Two-proportion normal z-test on matched archaic vs matched Ctrl 2 pairs (and overall tested)
    p1_matched = c2_arch_pass / max(c2_matched, 1)
    p1_all = a_pass / max(a_tested, 1)
    p2 = c2_pass / max(c2_matched, 1)
    pp = (c2_arch_pass + c2_pass) / max(2 * c2_matched, 1)
    se = math.sqrt(max(pp * (1.0 - pp) * (2.0 / max(c2_matched, 1)), 1e-12))
    z_c2 = (p1_matched - p2) / se if c2_matched > 0 else 0.0
    p_c2 = 0.5 * math.erfc(z_c2 / math.sqrt(2.0)) if z_c2 > 0 else 1.0
    # Exact paired McNemar binomial test on 1:1 matched pairs
    p_mcnemar = _exact_one_sided_binom_ge(c2_a_only, c2_a_only + c2_c_only)

    # Paired per-chromosome bootstrap on matched pair-pass difference AND cluster count difference
    rng = np.random.default_rng(deterministic_seed(f"a2_boot:{tier_name}:{len(chrom_subset)}"))
    c2_ch_diffs = np.array(
        [
            chrom_results[ch]["tiers"][tier_name]["ctrl2_spacing_matched"]["arch_matched_pass"]
            - chrom_results[ch]["tiers"][tier_name]["ctrl2_spacing_matched"]["n_pairs_pass"]
            for ch in chrom_subset
        ],
        dtype=np.float64,
    )
    c1_ch_diffs = np.array(
        [
            chrom_results[ch]["tiers"][tier_name]["archaic_summary"]["n_rep_pc10_nonssa_ge03"]
            - chrom_results[ch]["tiers"][tier_name]["ctrl1_summary"]["n_rep_pc10_nonssa_ge03"]
            for ch in chrom_subset
        ],
        dtype=np.float64,
    )
    if len(c1_ch_diffs) > 0:
        b_idx = rng.integers(0, len(c1_ch_diffs), size=(2000, len(c1_ch_diffs)))
        p_boot_c1 = float((1 + int((c1_ch_diffs[b_idx].sum(axis=1) <= 0.0).sum())) / 2001)
        p_boot_c2 = float((1 + int((c2_ch_diffs[b_idx].sum(axis=1) <= 0.0).sum())) / 2001)
    else:
        p_boot_c1 = p_boot_c2 = 1.0

    # Paired held-out LOCO PC1..PC10 non-SSA correlation comparison on matched pairs
    if all_arch_rs:
        ra_arr = np.array(all_arch_rs, dtype=np.float64)
        rc_arr = np.array(all_ctrl2_rs, dtype=np.float64)
        rd_arr = ra_arr - rc_arr
        b_r = rng.integers(0, len(rd_arr), size=(2000, len(rd_arr)))
        p_boot_r = float((1 + int((rd_arr[b_r].mean(axis=1) <= 0.0).sum())) / 2001)
        held_pair_r_stats = {
            "n_scored_matched_pairs": len(all_arch_rs),
            "arch_mean_pc10_nonssa_r": round(float(ra_arr.mean()), 5),
            "ctrl2_mean_pc10_nonssa_r": round(float(rc_arr.mean()), 5),
            "arch_median_pc10_nonssa_r": round(float(np.median(ra_arr)), 5),
            "ctrl2_median_pc10_nonssa_r": round(float(np.median(rc_arr)), 5),
            "arch_ge_030": int((ra_arr >= 0.30).sum()),
            "ctrl2_ge_030": int((rc_arr >= 0.30).sum()),
            "p_boot_arch_r_gt_ctrl2_r": round(p_boot_r, 5),
        }
    else:
        held_pair_r_stats = {"n_scored_matched_pairs": 0}

    return {
        "n_chroms": len(chrom_subset),
        "archaic": {
            "n_snps": a_snps,
            "n_pairs_tested": a_tested,
            "n_pairs_pass": a_pass,
            "pair_pass_rate": round(p1_all, 5),
            "n_clusters_m3": len(a_clusters),
            "n_replicated": len(a_rep),
            "replicated_by_maf_band": dict(Counter(x["maf_band"] for x in a_rep)),
            "replicated_novel_vs_atlas": sum(1 for x in a_rep if x["novel_vs_atlas"]),
            "replicated_new_maf_ge5_and_novel": sum(1 for x in a_rep if x["maf_band"] == ">=5%_new_regime" and x["novel_vs_atlas"]),
            "replicated_normal_bait_le_p90": sum(1 for x in a_rep if not x["elevated_bait_gt_p90"]),
            "replicated_elevated_bait_gt_p90": sum(1 for x in a_rep if x["elevated_bait_gt_p90"]),
            "replicated_forced_nean": sum(1 for x in a_rep if x["forced_nean"]),
            "replicated_forced_den": sum(1 for x in a_rep if x["forced_den"]),
            "tier_a_archaic_recovered": sorted({t for x in a_rep for t in x["tier_a_archaic_overlap"]}),
            "tier_a_balancing_recovered": sorted({t for x in a_rep for t in x["tier_a_balancing_overlap"]}),
        },
        "ctrl1_maf_matched": {
            "n_snps": c1_snps,
            "max_abs_maf_diff": round(c1_max_maf, 5),
            "n_pairs_tested": c1_tested,
            "n_pairs_pass": c1_pass,
            "pair_pass_rate": round(c1_pass / max(c1_tested, 1), 5),
            "n_clusters_m3": len(c1_clusters),
            "n_replicated": len(c1_rep),
        },
        "ctrl2_spacing_matched": {
            "tolerances": {"max_log_bp_diff": 0.25, "max_cm_diff": 0.05, "max_maf_diff": 0.02},
            "n_pairs_tested": a_tested,
            "n_pairs_matched": c2_matched,
            "match_rate": round(c2_matched / max(a_tested, 1), 5),
            "balance": {
                "max_abs_log_bp_diff": round(c2_max_lbp, 5),
                "max_abs_cm_diff": round(c2_max_cm, 5),
                "max_abs_maf_diff": round(c2_max_maf, 5),
                "mean_abs_log_bp_diff": round(c2_sum_lbp / max(c2_matched, 1), 5),
                "mean_abs_cm_diff": round(c2_sum_cm / max(c2_matched, 1), 5),
                "mean_abs_maf_diff": round(c2_sum_maf / max(c2_matched, 1), 5),
            },
            "arch_matched_pass": c2_arch_pass,
            "arch_matched_pass_rate": round(p1_matched, 5),
            "n_pairs_pass": c2_pass,
            "pair_pass_rate": round(p2, 5),
            "both_pass": c2_both,
            "arch_only_pass": c2_a_only,
            "ctrl2_only_pass": c2_c_only,
            "archaic_vs_ctrl2_fold": round(p1_matched / max(p2, 1e-9), 3),
            "z_archaic_gt_ctrl2": round(z_c2, 3),
            "p_archaic_gt_ctrl2": round(p_c2, 8),
            "p_mcnemar_matched": round(p_mcnemar, 8),
            "p_paired_boot_chrom": round(p_boot_c2, 5),
            "held_out_pair_pc10_nonssa_r": held_pair_r_stats,
        },
        "p_boot_archaic_gt_ctrl1_clusters": round(p_boot_c1, 5),
        "replicated_clusters": a_rep,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--aadr-dir", type=Path, required=True)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--study73-tsv", type=Path, required=True)
    parser.add_argument("--core-triage-tsv", type=Path, required=True)
    parser.add_argument("--epas1-pairs-tsv", type=Path, default=None)
    parser.add_argument("--epo-tar-bz2", type=Path, default=None)
    parser.add_argument("--archaic-cache", type=Path, required=True)
    parser.add_argument("--epo-cache", type=Path, default=None)
    parser.add_argument("--chroms", type=str, default="1-22")
    parser.add_argument("--verify-serial-chroms", type=str, default="21,22")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--n-shuffle", type=int, default=200)
    parser.add_argument("--n-perm", type=int, default=999)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    t0 = time.monotonic()
    design_sha = file_sha256(DESIGN_FILE)
    if design_sha != DESIGN_SHA256:
        raise ValueError(f"ARCHAIC_DESIGN.md digest mismatch: {design_sha} != {DESIGN_SHA256}")
    if file_sha256(args.study73_tsv) != PIN_STUDY73_TSV:
        raise ValueError("Study 73 all_rare_haplotypes.tsv digest mismatch")

    chroms = _parse_chroms(args.chroms)
    serial_chroms = [c for c in _parse_chroms(args.verify_serial_chroms) if c in chroms]

    print(f"[{time.monotonic() - t0:.1f}s] Extracting/loading AADR v66.p1 archaic + outgroup panel...", flush=True)
    names, dosages, aadr_pins = extract_archaic_panel(args.aadr_dir, args.archaic_cache)
    idx_n = {n: i for i, n in enumerate(names)}

    print(f"[{time.monotonic() - t0:.1f}s] Loading frozen 5b5f6c49 atlas-catalog...", flush=True)
    cat = load_catalog(args.store, args.panel_dir, args.release_dir, collection=COLLECTION)
    src = read_intervals(args.release_dir, COLLECTION)
    cohort = cat.cohort
    members = cohort.members
    positions = cat.positions
    axes = load_panel_marker_axes(args.panel_dir)

    # Assemble all unmasked autosomal transversions on the 1240K grid
    tv_cols_l, tv_ch_l, tv_bp_l, tv_cm_l = [], [], [], []
    for ch in CHROMS:
        cms_c, cols_c = cat.tv[ch]
        bps_c = np.array([positions[int(c)] for c in cols_c], dtype=np.int64)
        keep = np.array([not in_masked_region(ch, int(bp), int(bp)) for bp in bps_c], dtype=bool)
        tv_cols_l.append(cols_c[keep])
        tv_ch_l.append(np.full(int(keep.sum()), ch, dtype=np.int32))
        tv_bp_l.append(bps_c[keep])
        tv_cm_l.append(cms_c[keep])
    all_tv_cols = np.concatenate(tv_cols_l)
    all_tv_chroms = np.concatenate(tv_ch_l)
    all_tv_bps = np.concatenate(tv_bp_l)
    all_tv_cms = np.concatenate(tv_cm_l)
    col_to_tv_idx = {int(c): i for i, c in enumerate(all_tv_cols)}
    n_tv = len(all_tv_cols)

    qc = _verify_archaic_qc(names, dosages, cat, all_tv_cols)
    if qc["orientation_controls"].get("Ust_Ishim.DG", {}).get("hom_opp", 1) != 0:
        raise RuntimeError(f"Orientation QC failed: {qc['orientation_controls']}")

    # Compute human reference, SSA (strictly catalog + reference, NEVER fit!), and East/SE Asian allele-1 frequencies
    print(f"[{time.monotonic() - t0:.1f}s] Computing reference/SSA/EA allele frequencies across {n_tv} TVs...", flush=True)
    is_ssa = np.array([
        (m.country(prefer_registry=False) in SSA_COUNTRIES or "africa" in m.primary_panel.lower() or "swahili" in m.primary_panel.lower())
        and m.country(prefer_registry=False) not in NON_SSA_AFRICA
        for m in members
    ], dtype=bool)
    in_cat_ref = np.zeros(len(members), dtype=bool)
    in_cat_ref[cohort.catalog] = True
    in_cat_ref[cohort.reference] = True
    is_ssa_cat_ref = is_ssa & in_cat_ref
    is_ea = np.array([
        m.country(prefer_registry=False) in EA_COUNTRIES or "east_asia" in m.primary_panel.lower() or "tibet" in m.primary_panel.lower()
        for m in members
    ], dtype=bool)
    ref_rows = cohort.panel_rows[cohort.reference]
    ssa_rows = cohort.panel_rows[is_ssa_cat_ref]
    ea_rows = cohort.panel_rows[is_ea]

    p_ref_a1 = np.full(n_tv, np.nan, dtype=np.float64)
    p_ssa_a1 = np.full(n_tv, np.nan, dtype=np.float64)
    n_ssa_obs = np.zeros(n_tv, dtype=np.int64)
    p_ea_a1 = np.full(n_tv, np.nan, dtype=np.float64)
    for s in range(0, n_tv, 30_000):
        e = min(s + 30_000, n_tv)
        csub = all_tv_cols[s:e]
        dr_r = single_draws(unpack_dosage(cat.packed, ref_rows, csub))
        no_r = (dr_r >= 0).sum(axis=0)
        p_ref_a1[s:e] = np.where(no_r > 0, (dr_r == 1).sum(axis=0) / np.maximum(no_r, 1), np.nan)
        dr_s = single_draws(unpack_dosage(cat.packed, ssa_rows, csub))
        no_s = (dr_s >= 0).sum(axis=0)
        n_ssa_obs[s:e] = no_s
        p_ssa_a1[s:e] = np.where(no_s > 0, (dr_s == 1).sum(axis=0) / np.maximum(no_s, 1), np.nan)
        dr_e = single_draws(unpack_dosage(cat.packed, ea_rows, csub))
        no_e = (dr_e >= 0).sum(axis=0)
        p_ea_a1[s:e] = np.where(no_e > 0, (dr_e == 1).sum(axis=0) / np.maximum(no_e, 1), np.nan)

    # Build Tier 1 (strict Chimp==Gorilla) and optional Tier 1+2 (Ensembl GRCh37 e71 EPO high-conf) ancestral arrays
    d_tv = dosages[:, all_tv_cols]
    anc_t1_full, _ = polarize_ancestral_tier1(dosages[idx_n["Chimp.REF"]], dosages[idx_n["Gorilla.REF"]])
    anc_t1_tv = anc_t1_full[all_tv_cols]

    anc_tiers_full: dict[str, np.ndarray] = {"tier1_ape_strict": anc_t1_full}
    anc_tiers_tv: dict[str, np.ndarray] = {"tier1_ape_strict": anc_t1_tv}
    tier2_meta: dict[str, Any] = {"included": False}

    if args.epo_tar_bz2 and args.epo_tar_bz2.is_file():
        print(f"[{time.monotonic() - t0:.1f}s] Extracting & cross-validating Tier 2 Ensembl GRCh37 e71 EPO ancestral bases...", flush=True)
        epo_cache = args.epo_cache or (args.archaic_cache.parent / "epo_e71_grid.npz")
        anc_hi_full, _anc_any_full, epo_info = extract_epo_ancestral_grid(
            args.aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp",
            args.epo_tar_bz2,
            epo_cache,
        )
        # Validate concordance strictly on unmasked autosomal transversions (>= 99.0% gate!)
        merged_tv, _, t2_stats_tv = validate_tier2_ancestral(anc_t1_tv, anc_hi_full[all_tv_cols], min_concordance=0.99)
        merged_full, _, t2_stats_full = validate_tier2_ancestral(anc_t1_full, anc_hi_full, min_concordance=0.99)
        anc_tiers_full["tier12_epo_e71"] = merged_full
        anc_tiers_tv["tier12_epo_e71"] = merged_tv
        tier2_meta = {
            "included": True,
            **epo_info,
            "concordance_on_unmasked_tv": t2_stats_tv,
            "concordance_on_full_grid": t2_stats_full,
        }
        print(
            f"[{time.monotonic() - t0:.1f}s] Tier 2 EPO gate PASSED: "
            f"{t2_stats_tv['n_agree']}/{t2_stats_tv['n_overlap']} ({t2_stats_tv['concordance']:.5f}), "
            f"+{t2_stats_tv['n_tier2_added']} polarized TVs -> {t2_stats_tv['n_merged_total']} total.",
            flush=True,
        )

    # Classify sites and build 500 kb bait-density maps per tier
    nean_tv = np.stack([d_tv[idx_n[n]] for n in PRIMARY_NEAN], axis=0)
    den_tv = np.stack([d_tv[idx_n[n]] for n in PRIMARY_DEN], axis=0)
    den_core4_only_tv = d_tv[idx_n["Denisova3.DG"] : idx_n["Denisova3.DG"] + 1]
    ext_extra_names = [n for n in EXT4_ARCHAIC if n not in PRIMARY_ARCHAICS]
    ext_extra_tv = np.stack([d_tv[idx_n[n]] for n in ext_extra_names], axis=0)

    tier_site_data: dict[str, dict[str, Any]] = {}
    site_summaries: dict[str, Any] = {}
    bin_all_tv: dict[tuple[int, int], int] = Counter()
    bin_cm_bounds: dict[tuple[int, int], list[float]] = defaultdict(list)
    for ch, bp, cm in zip(all_tv_chroms.tolist(), all_tv_bps.tolist(), all_tv_cms.tolist()):
        bk = (ch, bp // 500_000)
        bin_all_tv[bk] += 1
        bin_cm_bounds[bk].append(cm)
    all_bins = sorted(bin_all_tv)

    for tname, anc_tv in anc_tiers_tv.items():
        sd = classify_archaic_sites(
            anc_tv, nean_tv, den_tv, p_ssa_a1, p_ref_a1,
            extra_archaic_doses=ext_extra_tv,
            max_ssa=0.01, min_ref_maf=0.005, max_ref_maf=0.50,
            min_ssa_obs=n_ssa_obs, min_ssa_n=20,
        )
        sd_core4 = classify_archaic_sites(
            anc_tv, nean_tv, den_core4_only_tv, p_ssa_a1, p_ref_a1,
            extra_archaic_doses=ext_extra_tv,
            max_ssa=0.01, min_ref_maf=0.005, max_ref_maf=0.50,
            min_ssa_obs=n_ssa_obs, min_ssa_n=20,
        )
        sd_ssa02 = classify_archaic_sites(
            anc_tv, nean_tv, den_tv, p_ssa_a1, p_ref_a1,
            extra_archaic_doses=ext_extra_tv,
            max_ssa=0.02, min_ref_maf=0.005, max_ref_maf=0.50,
            min_ssa_obs=n_ssa_obs, min_ssa_n=20,
        )
        bin_arch: dict[tuple[int, int], int] = Counter()
        for ch, bp, ok in zip(all_tv_chroms.tolist(), all_tv_bps.tolist(), sd["archaic_derived"].tolist()):
            if ok:
                bin_arch[(ch, bp // 500_000)] += 1
        bg_arch = np.array([bin_arch.get(b, 0) for b in all_bins], dtype=np.float64)
        p90_bait = float(np.percentile(bg_arch, 90))
        sd["bin_arch_tv"] = bin_arch
        sd["p90_bait"] = p90_bait
        tier_site_data[tname] = sd

        ad = sd["archaic_derived"]
        pr = sd["p_ref_derived"]
        lin = sd["lineage"]
        blc = sd["both_lineages_callable"]
        site_summaries[tname] = {
            "n_polarized_tv": int((anc_tv >= 0).sum()),
            "n_archaic_derived_ssa01": int(ad.sum()),
            "n_archaic_derived_core4_only_ssa01": int(sd_core4["archaic_derived"].sum()),
            "n_archaic_derived_ssa02": int(sd_ssa02["archaic_derived"].sum()),
            "n_archaic_derived_both_lineages_callable": int((ad & blc).sum()),
            "by_lineage_ssa01": {
                "neanderthal_only": int((lin == 1).sum()),
                "denisovan_only": int((lin == 2).sum()),
                "shared_nean_den": int((lin == 3).sum()),
            },
            "by_human_maf_band": {
                "0.005_0.03": int((ad & (pr < 0.03)).sum()),
                "0.03_0.05": int((ad & (pr >= 0.03) & (pr < 0.05)).sum()),
                "0.05_0.15": int((ad & (pr >= 0.05) & (pr < 0.15)).sum()),
                "0.15_0.50": int((ad & (pr >= 0.15) & (pr <= 0.50)).sum()),
            },
            "bait_500kb": {
                "n_bins": len(all_bins),
                "median_arch_tv": float(np.median(bg_arch)),
                "p90_arch_tv": p90_bait,
                "p99_arch_tv": float(np.percentile(bg_arch, 99)),
            },
        }

    # =========================================================================
    # MODULE A1: Score existing atlas-catalog patterns across Tier 1 & Tier 1+2
    # =========================================================================
    print(f"[{time.monotonic() - t0:.1f}s] Running Module A1 across rare clusters, mini-Y cores, extensions, and local_combinations...", flush=True)
    rare_comps = rare_components(cat.store)
    s73_rows = _read_tsv(args.study73_tsv)
    s73_reg_ids = {r["cluster_id"] for r in s73_rows if r.get("primary_class") == "regional_lineage_marker"}
    s73_t1_ids = {r["cluster_id"] for r in s73_rows if r.get("regional_tier") == "tier1_mini_y"}
    triage_rows = _read_tsv(args.core_triage_tsv)
    pat_idx = index_patterns(cat.store)

    # Extract consensus minor-allele calls for unmasked local_combinations (using short_ld template profile >= 0.70 vs background)
    lc_defs: list[dict[str, Any]] = []
    lc_spans_by_ch: dict[int, list[tuple[int, int]]] = defaultdict(list)
    # Map short_ld vertex_id -> (chrom, cols, seq, p_ref)
    sld_lookup: dict[str, tuple[int, np.ndarray, np.ndarray, np.ndarray]] = {}
    for ch in CHROMS:
        for w in pat_idx.windows.get(ch, ()):
            cols_w = np.asarray(w["cols"], dtype=np.int64)
            p_w = np.asarray(w["p_ref"], dtype=np.float64)
            seqs_w = np.asarray(w["seq"], dtype=np.float64)  # (K, M)
            for rnk, vid in enumerate(w["vids"]):
                sld_lookup[vid] = (ch, cols_w, seqs_w[rnk], p_w)

    for ch in CHROMS:
        for lc in pat_idx.combinations.get(ch, ()):
            pvs = lc["parts"]
            if len(pvs) < 2 or not all(pv in sld_lookup for pv in pvs):
                continue
            # Pick defining rare/enriched markers in each constituent template (|seq - p_ref| >= 0.30, seq >= 0.75 or <= 0.25)
            sel_cols: list[int] = []
            sel_bits: list[int] = []
            bps_all: list[int] = []
            for pv in pvs:
                _, cw, sw, pw = sld_lookup[pv]
                bps_all.extend([int(positions[int(cw[0])]), int(positions[int(cw[-1])])])
                # Markers where template strongly prefers the minor allele relative to p_ref
                for col_i, sv, pv_f in zip(cw.tolist(), sw.tolist(), pw.tolist()):
                    if pv_f <= 0.25 and sv >= 0.75:
                        sel_cols.append(col_i)
                        sel_bits.append(1)
                    elif pv_f >= 0.75 and sv <= 0.25:
                        sel_cols.append(col_i)
                        sel_bits.append(0)
            s_bp, e_bp = min(bps_all), max(bps_all)
            lc_spans_by_ch[ch].append((s_bp, e_bp))
            if in_masked_region(ch, s_bp, e_bp) or len(sel_cols) < 3:
                continue
            lc_defs.append({
                "id": f"lc:{lc['vid']}",
                "chrom": ch,
                "start_bp": s_bp,
                "end_bp": e_bp,
                "cols": np.array(sel_cols, dtype=np.int64),
                "minor": np.array(sel_bits, dtype=np.int8),
            })

    # Pre-index per-chrom MAF-binned rare TV pools (< 3% MAF) for 200-draw MAF- and chrom-matched shuffled null
    maf_edges = (0.002, 0.005, 0.01, 0.02)
    rare_tv_by_ch_bin: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]] = {}
    rare_tv_by_ch: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for ch in CHROMS:
        sub_i = np.flatnonzero((all_tv_chroms == ch) & np.isfinite(p_ref_a1))
        maf_s = np.minimum(p_ref_a1[sub_i], 1.0 - p_ref_a1[sub_i])
        rok = sub_i[maf_s < 0.03]
        maf_r = maf_s[maf_s < 0.03]
        bins_r = np.digitize(maf_r, maf_edges)
        rare_tv_by_ch[ch] = (all_tv_cols[rok], (p_ref_a1[rok] < 0.5).astype(np.int8))
        for b_id in range(len(maf_edges) + 1):
            m_b = bins_r == b_id
            rare_tv_by_ch_bin[(ch, b_id)] = (all_tv_cols[rok[m_b]], (p_ref_a1[rok[m_b]] < 0.5).astype(np.int8))

    arch_score_names = list(PRIMARY_ARCHAICS) + [n for n in EXT4_ARCHAIC if n not in PRIMARY_ARCHAICS] + list(SENS5_QUESTIONABLE)
    arch_score_rows = np.array([idx_n[n] for n in arch_score_names], dtype=np.int64)
    arch_dos_subset = dosages[arch_score_rows]

    def _p_ssa_for_cols(cols_arr: np.ndarray, mb_arr: np.ndarray) -> np.ndarray:
        out = np.full(len(cols_arr), np.nan, dtype=np.float64)
        for j, (col_j, b_j) in enumerate(zip(cols_arr.tolist(), mb_arr.tolist())):
            ti = col_to_tv_idx.get(col_j)
            if ti is not None and math.isfinite(p_ssa_a1[ti]) and n_ssa_obs[ti] >= 20:
                out[j] = p_ssa_a1[ti] if b_j == 1 else (1.0 - p_ssa_a1[ti])
        return out

    def _maf_bins_for_cols(cols_arr: np.ndarray, mb_arr: np.ndarray) -> list[int]:
        out: list[int] = []
        for col_j, b_j in zip(cols_arr.tolist(), mb_arr.tolist()):
            ti = col_to_tv_idx.get(col_j)
            if ti is not None and math.isfinite(p_ref_a1[ti]):
                pm = p_ref_a1[ti] if b_j == 1 else (1.0 - p_ref_a1[ti])
                out.append(int(np.digitize(min(pm, 1.0 - pm), maf_edges)))
            else:
                out.append(2)
        return out

    module_a1: dict[str, Any] = {}
    for tname, anc_full in anc_tiers_full.items():
        rc_all_cnt = Counter()
        rc_m3_cnt = Counter()
        rc_m3_cnt_ssa02 = Counter()
        rc_s73_reg_cnt = Counter()
        rc_s73_t1_cnt = Counter()
        rc_m3_arch_list: list[dict[str, Any]] = []
        rc_m3_objs = []
        bin_arch_cluster_cnt: dict[tuple[int, int], int] = Counter()
        bin_arch_or_comp_cnt: dict[tuple[int, int], int] = Counter()

        for c in rare_comps:
            cols = np.asarray(c.cols, dtype=np.int64)
            mb = np.asarray(c.minor_draws, dtype=np.int8)
            pssa_c = _p_ssa_for_cols(cols, mb)
            res = classify_archaic_pattern(
                mb, arch_dos_subset[:, cols], arch_score_names, PRIMARY_NEAN, PRIMARY_DEN,
                anc_full[cols], pssa_c, primary_names=PRIMARY_ARCHAICS, max_ssa=0.01,
            )
            pcls = res["pattern_class"]
            rc_all_cnt[pcls] += 1
            if len(cols) >= 3:
                rc_m3_cnt[pcls] += 1
                rc_m3_objs.append((c, res, _maf_bins_for_cols(cols, mb)))
                res02 = classify_archaic_pattern(
                    mb, arch_dos_subset[:, cols], arch_score_names, PRIMARY_NEAN, PRIMARY_DEN,
                    anc_full[cols], pssa_c, primary_names=PRIMARY_ARCHAICS, max_ssa=0.02,
                )
                rc_m3_cnt_ssa02[res02["pattern_class"]] += 1
            if c.cluster_id in s73_reg_ids:
                rc_s73_reg_cnt[pcls] += 1
            if c.cluster_id in s73_t1_ids:
                rc_s73_t1_cnt[pcls] += 1
            if len(cols) >= 3 and (pcls.startswith("archaic_derived") or pcls == "mixed_archaic_composite"):
                s_bp, e_bp = int(min(c.bps)), int(max(c.bps))
                if pcls.startswith("archaic_derived"):
                    bin_arch_cluster_cnt[(c.chrom, ((s_bp + e_bp) // 2) // 500_000)] += 1
                    bin_arch_or_comp_cnt[(c.chrom, ((s_bp + e_bp) // 2) // 500_000)] += 1
                elif res["n_arch_derived_low_ssa"] >= 2:
                    bin_arch_or_comp_cnt[(c.chrom, ((s_bp + e_bp) // 2) // 500_000)] += 1
                ov_ta = [nm for nm, lc, ls, le in TIER_A_ARCHAIC if lc == c.chrom and ls - 100_000 <= e_bp and le + 100_000 >= s_bp]
                ov_tb = [nm for nm, lc, ls, le in TIER_A_BALANCING if lc == c.chrom and ls - 100_000 <= e_bp and le + 100_000 >= s_bp]
                sens5_forced = [nm for nm in SENS5_QUESTIONABLE if res["per_archaic"][nm]["forced"]]
                rc_m3_arch_list.append({
                    "cluster_id": c.cluster_id,
                    "chrom": c.chrom,
                    "start_bp": s_bp,
                    "end_bp": e_bp,
                    "n_markers": len(cols),
                    "n_pairs": len(c.pair_local_indices),
                    "in_s73_regional": c.cluster_id in s73_reg_ids,
                    "in_s73_tier1": c.cluster_id in s73_t1_ids,
                    "tier_a_archaic_overlap": ov_ta,
                    "tier_a_balancing_overlap": ov_tb,
                    "bin_arch_tv_500kb": int(tier_site_data[tname]["bin_arch_tv"].get((c.chrom, ((s_bp + e_bp) // 2) // 500_000), 0)),
                    "sens5_questionable_forced": sens5_forced,
                    **{k: v for k, v in res.items() if k != "per_archaic"},
                })

        rc_m3_arch_list.sort(key=lambda x: (-x["n_arch_derived_low_ssa"], -x["n_markers"]))

        # 200-draw MAF-bin- and chrom-matched shuffled-allele null on m>=3 rare clusters
        rng_sh = np.random.default_rng(deterministic_seed(f"a1_shuffle:{tname}"))
        obs_m3_arch = sum(rc_m3_cnt[k] for k in ("archaic_derived_neanderthal", "archaic_derived_denisovan", "archaic_derived_shared"))
        obs_m3_forced = sum(1 for _, r, _ in rc_m3_objs if r["forced_any_primary"] and r["pattern_class"].startswith("archaic_derived"))
        null_a = []
        null_f = []
        for _ in range(args.n_shuffle):
            na = nf = 0
            for c, _, mbins in rc_m3_objs:
                bin_counts = Counter(mbins)
                pcols_l: list[int] = []
                pbits_l: list[int] = []
                used_cols: set[int] = set()
                for b_id, cnt in sorted(bin_counts.items()):
                    pc, pm = rare_tv_by_ch_bin[(c.chrom, b_id)]
                    if len(pc) < cnt + len(used_cols):
                        pc, pm = rare_tv_by_ch[c.chrom]
                    picks = rng_sh.choice(len(pc), size=min(cnt + 4, len(pc)), replace=False)
                    added = 0
                    for pk in picks:
                        col_v = int(pc[pk])
                        if col_v not in used_cols:
                            used_cols.add(col_v)
                            pcols_l.append(col_v)
                            pbits_l.append(int(pm[pk]))
                            added += 1
                            if added == cnt:
                                break
                pcols = np.array(pcols_l, dtype=np.int64)
                pbits = np.array(pbits_l, dtype=np.int8)
                rn = classify_archaic_pattern(
                    pbits, arch_dos_subset[:, pcols], arch_score_names, PRIMARY_NEAN, PRIMARY_DEN,
                    anc_full[pcols], _p_ssa_for_cols(pcols, pbits), primary_names=PRIMARY_ARCHAICS, max_ssa=0.01,
                )
                if rn["pattern_class"].startswith("archaic_derived"):
                    na += 1
                    if rn["forced_any_primary"]:
                        nf += 1
            null_a.append(na)
            null_f.append(nf)

        # Bait-ascertainment-stratified 500 kb bin enrichment for Tier A archaic loci
        tv_counts_bin = np.array([bin_all_tv[b] for b in all_bins], dtype=np.float64)
        arch_tv_bin = np.array([tier_site_data[tname]["bin_arch_tv"].get(b, 0) for b in all_bins], dtype=np.float64)
        cm_rate_bin = np.array([
            (max(bin_cm_bounds[b]) - min(bin_cm_bounds[b])) / 0.5 if len(bin_cm_bounds[b]) >= 2 else 1.0
            for b in all_bins
        ], dtype=np.float64)
        tv_q = np.digitize(tv_counts_bin, np.quantile(tv_counts_bin, [0.2, 0.4, 0.6, 0.8]))
        cm_q = np.digitize(cm_rate_bin, np.quantile(cm_rate_bin, [0.2, 0.4, 0.6, 0.8]))
        # Bin archaic-derived TV density into exact 0, 1, 2, 3+ strata to control bait density directly!
        arch_q = np.minimum(arch_tv_bin.astype(int), 3)
        peri_flag = [
            int(GRCH37_CENTROMERES[b[0]][0] - 3_000_000 <= b[1] * 500_000 + 250_000 <= GRCH37_CENTROMERES[b[0]][1] + 3_000_000)
            for b in all_bins
        ]
        strata_with_bait = [(peri_flag[i], int(tv_q[i]), int(arch_q[i]), int(cm_q[i])) for i in range(len(all_bins))]
        strata_no_bait = [(peri_flag[i], int(tv_q[i]), int(cm_q[i])) for i in range(len(all_bins))]

        tier_a_mask = np.zeros(len(all_bins), dtype=bool)
        for i, (ch, bi) in enumerate(all_bins):
            bs, be = bi * 500_000, (bi + 1) * 500_000
            for _, lc, ls, le in TIER_A_ARCHAIC:
                if lc == ch and ls - 100_000 <= be and le + 100_000 >= bs:
                    tier_a_mask[i] = True
                    break
        bin_vals_arch_cl = np.array([1.0 if bin_arch_cluster_cnt.get(b, 0) > 0 else 0.0 for b in all_bins], dtype=np.float64)
        bin_vals_arch_comp = np.array([1.0 if bin_arch_or_comp_cnt.get(b, 0) > 0 else 0.0 for b in all_bins], dtype=np.float64)
        enr_with_bait = stratified_bin_enrichment(bin_vals_arch_cl, tier_a_mask, strata_with_bait, n_perm=args.n_perm, seed_label=f"{tname}:with_bait")
        enr_no_bait = stratified_bin_enrichment(bin_vals_arch_cl, tier_a_mask, strata_no_bait, n_perm=args.n_perm, seed_label=f"{tname}:no_bait")
        enr_comp_with_bait = stratified_bin_enrichment(bin_vals_arch_comp, tier_a_mask, strata_with_bait, n_perm=args.n_perm, seed_label=f"{tname}:comp_with_bait")
        enr_comp_no_bait = stratified_bin_enrichment(bin_vals_arch_comp, tier_a_mask, strata_no_bait, n_perm=args.n_perm, seed_label=f"{tname}:comp_no_bait")

        # Classify 47 mini-Y cores + 67 regional extensions (strict max_ssa=0.01 primary)
        core_summary: dict[str, Counter] = defaultdict(Counter)
        core_hits: list[dict[str, Any]] = []
        for r in triage_rows:
            cols = np.array([int(x) for x in r["cols"].split(",")], dtype=np.int64)
            mb = np.array([int(ch) for ch in r["minor_bits"]], dtype=np.int8)
            res = classify_archaic_pattern(
                mb, arch_dos_subset[:, cols], arch_score_names, PRIMARY_NEAN, PRIMARY_DEN,
                anc_full[cols], _p_ssa_for_cols(cols, mb), primary_names=PRIMARY_ARCHAICS, max_ssa=0.01,
            )
            core_summary[f"{r['definition_set']}__{r['primary_class']}"][res["pattern_class"]] += 1
            if res["pattern_class"].startswith("archaic") or res["pattern_class"] == "mixed_archaic_composite" or res["forced_any_primary"]:
                core_hits.append({
                    "id": r["id"],
                    "definition_set": r["definition_set"],
                    "study91_class": r["primary_class"],
                    "peak_region": r["peak_region"],
                    "chrom": int(r["chrom"]),
                    "bp_start": int(r["bp_start"]),
                    "bp_end": int(r["bp_end"]),
                    **{k: v for k, v in res.items() if k != "per_archaic"},
                })

        # Classify unmasked local_combinations (defining rare/enriched template alleles, max_ssa=0.01)
        lc_cnt = Counter()
        lc_arch_list: list[dict[str, Any]] = []
        for ld in lc_defs:
            cols, mb = ld["cols"], ld["minor"]
            res = classify_archaic_pattern(
                mb, arch_dos_subset[:, cols], arch_score_names, PRIMARY_NEAN, PRIMARY_DEN,
                anc_full[cols], _p_ssa_for_cols(cols, mb), primary_names=PRIMARY_ARCHAICS, max_ssa=0.01,
            )
            lc_cnt[res["pattern_class"]] += 1
            if res["pattern_class"].startswith("archaic_derived") or (res["pattern_class"] == "mixed_archaic_composite" and res["n_arch_derived_low_ssa"] >= 2):
                ov_ta = [nm for nm, lc, ls, le in TIER_A_ARCHAIC if lc == ld["chrom"] and ls - 100_000 <= ld["end_bp"] and le + 100_000 >= ld["start_bp"]]
                lc_arch_list.append({
                    "id": ld["id"],
                    "chrom": ld["chrom"],
                    "start_bp": ld["start_bp"],
                    "end_bp": ld["end_bp"],
                    "tier_a_archaic_overlap": ov_ta,
                    **{k: v for k, v in res.items() if k != "per_archaic"},
                })
        lc_arch_list.sort(key=lambda x: (-x["n_arch_derived_low_ssa"], -x["n_markers"]))

        module_a1[tname] = {
            "rare_clusters_3131": {
                "counts_all": dict(rc_all_cnt),
                "counts_m_ge_3": dict(rc_m3_cnt),
                "counts_m_ge_3_ssa02_sensitivity": dict(rc_m3_cnt_ssa02),
                "counts_s73_regional_452": dict(rc_s73_reg_cnt),
                "counts_s73_tier1_123": dict(rc_s73_t1_cnt),
                "shuffled_null_m3": {
                    "n_draws": args.n_shuffle,
                    "obs_archaic_derived": obs_m3_arch,
                    "null_mean_archaic_derived": round(float(np.mean(null_a)), 3),
                    "null_max_archaic_derived": int(np.max(null_a)),
                    "p_archaic_derived": round((1 + int(sum(1 for x in null_a if x >= obs_m3_arch))) / (args.n_shuffle + 1), 5),
                    "obs_forced_primary": obs_m3_forced,
                    "null_mean_forced_primary": round(float(np.mean(null_f)), 3),
                    "null_max_forced_primary": int(np.max(null_f)),
                    "p_forced_primary": round((1 + int(sum(1 for x in null_f if x >= obs_m3_forced))) / (args.n_shuffle + 1), 5),
                },
                "bait_stratified_enrichment_tier_a_archaic": {
                    "controlling_bait_density": enr_with_bait,
                    "without_bait_density": enr_no_bait,
                    "including_composites_ge2_controlling_bait_density": enr_comp_with_bait,
                    "including_composites_ge2_without_bait_density": enr_comp_no_bait,
                },
                "n_m3_archaic_or_mixed": len(rc_m3_arch_list),
                "archaic_and_mixed_clusters_m3": rc_m3_arch_list,
            },
            "mini_y_and_extensions": {
                "counts_by_set_and_class": {k: dict(v) for k, v in sorted(core_summary.items())},
                "archaic_or_forced_hits": core_hits,
            },
            "local_combinations": {
                "n_evaluated_with_ge3_defining_alleles": len(lc_defs),
                "counts": dict(lc_cnt),
                "top25_archaic_or_composite": lc_arch_list[:25],
            },
        }

    # Worked EPAS1/TMEM247 20-site dossier (both Tier 1 and Tier 2 EPO polarization side-by-side!)
    zg_positions: set[int] = set()
    if args.epas1_pairs_tsv and args.epas1_pairs_tsv.is_file():
        for r in _read_tsv(args.epas1_pairs_tsv):
            if r.get("shared") == "1":
                for k in ("left", "right"):
                    if k in r and r[k].isdigit():
                        zg_positions.add(int(r[k]))
    epas1_dossier: list[dict[str, Any]] = []
    epas1_comp = next((c for c in rare_comps if c.cluster_id == "rcl_25978aeb469536e4"), None)
    if epas1_comp is not None:
        cols_e = np.asarray(epas1_comp.cols, dtype=np.int64)
        bps_e = np.asarray(epas1_comp.bps, dtype=np.int64)
        md_e = np.asarray(epas1_comp.minor_draws, dtype=np.int8)
        pol_e = polarize_minor_diploid(dosages[:, cols_e], md_e)
        anc1_e = polarize_minor_diploid(anc_t1_full[cols_e][None, :], md_e)[0]
        anc2_e = (
            polarize_minor_diploid(anc_tiers_full["tier12_epo_e71"][cols_e][None, :], md_e)[0]
            if "tier12_epo_e71" in anc_tiers_full
            else np.full(len(cols_e), -1, dtype=np.int8)
        )
        for j in range(len(cols_e)):
            col_j, bp_j = int(cols_e[j]), int(bps_e[j])
            ti = col_to_tv_idx.get(col_j)
            p_ssa_m = float(p_ssa_a1[ti] if md_e[j] == 1 else (1.0 - p_ssa_a1[ti])) if ti is not None else None
            p_ea_m = float(p_ea_a1[ti] if md_e[j] == 1 else (1.0 - p_ea_a1[ti])) if ti is not None else None
            epas1_dossier.append({
                "bp": bp_j,
                "col": col_j,
                "tract": "EPAS1_core" if bp_j <= 46_620_000 else "downstream_TMEM247",
                "in_zg9": bp_j in zg_positions,
                "p_ssa_minor": round(p_ssa_m, 4) if p_ssa_m is not None and math.isfinite(p_ssa_m) else None,
                "p_ea_minor": round(p_ea_m, 4) if p_ea_m is not None and math.isfinite(p_ea_m) else None,
                "anc_tier1_minor_dose": int(anc1_e[j]),
                "anc_tier2_epo_minor_dose": int(anc2_e[j]),
                "Denisova3": int(pol_e[idx_n["Denisova3.DG"], j]),
                "Denisova25": int(pol_e[idx_n["Denisova25.SG"], j]),
                "Altai": int(pol_e[idx_n["AltaiNeanderthal.DG"], j]),
                "Vindija": int(pol_e[idx_n["Vindija.DG"], j]),
                "Chagyrskaya8": int(pol_e[idx_n["Chagyrskaya8.DG"], j]),
                "Denisova11": int(pol_e[idx_n["Denisova11.SG"], j]),
                "Mandrin": int(pol_e[idx_n["Mandrin_1600.WGC.SG"], j]),
                "Mezmaiskaya1": int(pol_e[idx_n["Mezmaiskaya1.SG"], j]),
            })

    # =========================================================================
    # MODULE A2: 22-autosome companion archaic-guided discovery (Tier 1 & Tier 1+2)
    # =========================================================================
    print(f"[{time.monotonic() - t0:.1f}s] Fitting LOCO PC1..PC10 on reference ({len(cohort.reference)})...", flush=True)
    loco_models = fit_loco_pca_suite(cat.packed, cat.tv, cohort.panel_rows[cohort.reference], chroms)
    pcs_by_ch: dict[int, np.ndarray] = {}
    gcov_by_ch: dict[int, np.ndarray] = {}
    for ch in chroms:
        pc_c, gc_c = project_pca_ridge(cat.packed, cohort.panel_rows, loco_models[ch])
        pcs_by_ch[ch] = pc_c
        gcov_by_ch[ch] = gc_c

    # Conservative connected-component representatives in catalog for nuisance residualization
    by_fam: dict[str, list[str]] = defaultdict(list)
    for m in members:
        by_fam[m.family].append(m.genetic_id)
    fam_edges = [(gids[0], gids[j]) for gids in by_fam.values() for j in range(1, len(gids))]
    raw_comps = related_components(src, fam_edges)
    seen_cc: set[Any] = set()
    cat_cc_list: list[int] = []
    for i in sorted(int(x) for x in cohort.catalog):
        ck = raw_comps.get(members[i].genetic_id, f"s:{members[i].master_id}")
        if ck not in seen_cc:
            seen_cc.add(ck)
            cat_cc_list.append(i)
    cat_cc_idx = np.array(cat_cc_list, dtype=np.int64)

    # Disjoint site-half split on catalog
    cat_sites = np.array([members[int(i)].site_id for i in cohort.catalog], dtype=np.int64)
    uniq_sites = np.unique(cat_sites)
    half_a_sites = set(uniq_sites[::2].tolist())
    cat_h1 = np.array([s in half_a_sites for s in cat_sites], dtype=bool)
    cat_h2 = ~cat_h1

    # Index existing atlas-catalog rare clusters, local_combinations, and mini_y_47 spans for novelty check
    rp_spans_by_ch: dict[int, list[tuple[int, int]]] = defaultdict(list)
    my_spans_by_ch: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for c in rare_comps:
        rp_spans_by_ch[c.chrom].append((int(min(c.bps)), int(max(c.bps))))
    for r in triage_rows:
        if r["definition_set"] == "admitted_core":
            my_spans_by_ch[int(r["chrom"])].append((int(r["bp_start"]), int(r["bp_end"])))

    # Canonical macro-region labels from pattern_atlas.research.cohorts.MACRO_REGIONS
    member_regions = [m.region(prefer_registry=False) for m in members]
    region_names = {i: nm for i, nm in enumerate(MACRO_REGIONS)}
    for r_id in set(member_regions):
        region_names.setdefault(r_id, f"region_{r_id}")

    tier_names = list(anc_tiers_tv.keys())
    _A2_CTX.clear()
    _A2_CTX.update({
        "packed": cat.packed,
        "all_tv_cols": all_tv_cols,
        "all_tv_chroms": all_tv_chroms,
        "all_tv_bps": all_tv_bps,
        "all_tv_cms": all_tv_cms,
        "cat_rows": cohort.panel_rows[cohort.catalog],
        "held_idx": cohort.held_all,
        "held_non_ssa": cohort.held_all[~is_ssa[cohort.held_all]],
        "fit_only_idx": cohort.fit_only,
        "cat_idx": cohort.catalog,
        "cat_cc_idx": cat_cc_idx,
        "all_panel_rows": cohort.panel_rows,
        "cat_h1": cat_h1,
        "cat_h2": cat_h2,
        "pcs_by_ch": pcs_by_ch,
        "gcov_by_ch": gcov_by_ch,
        "dosages": dosages,
        "idx_n": idx_n,
        "rp_spans_by_ch": rp_spans_by_ch,
        "lc_spans_by_ch": lc_spans_by_ch,
        "my_spans_by_ch": my_spans_by_ch,
        "members": members,
        "region_names": region_names,
        "member_regions": member_regions,
        "tier_names": tier_names,
        "tiers": tier_site_data,
        "bin_all_tv": bin_all_tv,
    })

    print(f"[{time.monotonic() - t0:.1f}s] Running Module A2 across {len(chroms)} chroms ({args.workers} workers)...", flush=True)
    a2_by_ch: dict[int, dict[str, Any]] = {}
    if args.workers > 1 and len(chroms) > 1:
        mp_ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp_ctx) as ex:
            for res in ex.map(_a2_chrom_worker, chroms):
                a2_by_ch[int(res["chrom"])] = res
    else:
        for ch in chroms:
            a2_by_ch[ch] = _a2_chrom_worker(ch)

    # In-process serial determinism check on chr 21, 22 before freeing loaded arrays
    serial_checks: dict[str, Any] = {}
    all_byte_identical = True
    for ch in serial_chroms:
        ser = _a2_chrom_worker(ch)
        h_par = sha256(canonical_json(_sanitize_json(a2_by_ch[ch])).encode("utf-8")).hexdigest()
        h_ser = sha256(canonical_json(_sanitize_json(ser)).encode("utf-8")).hexdigest()
        eq = h_par == h_ser
        all_byte_identical &= eq
        serial_checks[f"chr{ch}"] = {"worker_sha256": h_par, "serial_sha256": h_ser, "byte_identical": eq}
    if not all_byte_identical:
        raise RuntimeError(f"Serial determinism failure: {serial_checks}")
    print(f"[{time.monotonic() - t0:.1f}s] Serial determinism verified byte-identical on {serial_chroms}.", flush=True)

    unpeeked_18 = [c for c in chroms if c not in PILOT_CHROMS]
    module_a2: dict[str, Any] = {}
    gates: dict[str, Any] = {}
    for tname in tier_names:
        agg_18 = _aggregate_a2(a2_by_ch, tname, unpeeked_18) if unpeeked_18 else {}
        agg_22 = _aggregate_a2(a2_by_ch, tname, chroms)
        module_a2[tname] = {
            "unpeeked_18_autosomes": agg_18,
            "all_22_autosomes": agg_22,
        }
        if agg_18:
            c2_18 = agg_18["ctrl2_spacing_matched"]
            gates[f"gate_a2a_{tname}_unpeeked18"] = {
                "passed": bool(
                    c2_18["p_mcnemar_matched"] <= 0.005
                    and c2_18["p_paired_boot_chrom"] <= 0.005
                    and c2_18["p_archaic_gt_ctrl2"] <= 0.005
                    and agg_18["p_boot_archaic_gt_ctrl1_clusters"] <= 0.005
                    and agg_18["archaic"]["replicated_normal_bait_le_p90"] > 0
                    and agg_18["archaic"]["replicated_new_maf_ge5_and_novel"] > 0
                ),
                "p_mcnemar_matched": c2_18["p_mcnemar_matched"],
                "p_paired_boot_chrom": c2_18["p_paired_boot_chrom"],
                "p_vs_ctrl2_spacing": c2_18["p_archaic_gt_ctrl2"],
                "fold_vs_ctrl2_spacing": c2_18["archaic_vs_ctrl2_fold"],
                "ctrl2_match_rate": c2_18["match_rate"],
                "p_vs_ctrl1_clusters": agg_18["p_boot_archaic_gt_ctrl1_clusters"],
                "n_replicated_unpeeked18": agg_18["archaic"]["n_replicated"],
                "n_ctrl1_replicated_unpeeked18": agg_18["ctrl1_maf_matched"]["n_replicated"],
                "n_new_maf_ge5_and_novel": agg_18["archaic"]["replicated_new_maf_ge5_and_novel"],
                "n_normal_bait_le_p90": agg_18["archaic"]["replicated_normal_bait_le_p90"],
            }
    if tier2_meta.get("included"):
        gates["gate_a2b_tier2_epo_concordance"] = {
            "passed": tier2_meta["concordance_on_unmasked_tv"]["concordance"] >= 0.99,
            "concordance": tier2_meta["concordance_on_unmasked_tv"]["concordance"],
            "n_agree": tier2_meta["concordance_on_unmasked_tv"]["n_agree"],
            "n_overlap": tier2_meta["concordance_on_unmasked_tv"]["n_overlap"],
        }

    payload = _sanitize_json({
        "pattern_atlas_version": __version__,
        "design_file": DESIGN_FILE.name,
        "design_sha256": design_sha,
        "elapsed_sec": round(time.monotonic() - t0, 2),
        "pins": {
            **catalog_pins(COLLECTION),
            **aadr_pins,
            "study73_all_rare_haplotypes_tsv": file_sha256(args.study73_tsv),
            "study91_core_triage_tsv": file_sha256(args.core_triage_tsv),
        },
        "toolkit_versions": cat.versions,
        "config": {
            "chroms": chroms,
            "unpeeked_18_chroms": unpeeked_18,
            "workers": args.workers,
            "n_shuffle": args.n_shuffle,
            "n_perm": args.n_perm,
            "ssa_cohort_n_all": int(is_ssa.sum()),
            "ssa_cohort_n_cat_ref": int(is_ssa_cat_ref.sum()),
            "ea_cohort_n": int(is_ea.sum()),
        },
        "qc": qc,
        "tier2_epo_e71": tier2_meta,
        "serial_determinism": {
            "checked_chroms": serial_chroms,
            "all_byte_identical": all_byte_identical,
            "chrom_digests": serial_checks,
        },
        "decision_gates": gates,
        "site_polarization_summary": site_summaries,
        "epas1_tmem247_20_sites": epas1_dossier,
        "module_a1": module_a1,
        "module_a2": module_a2,
    })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(payload) + "\n", encoding="utf-8")
    print(f"[{time.monotonic() - t0:.1f}s] Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
