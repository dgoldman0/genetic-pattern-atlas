"""Read-only gene annotation, clean-review audit, and ancient spatio-temporal trajectories
for the 73 replicating Tier 1+2 archaic-guided companion haplotypes (spotlighting the 15
completely novel haplotypes with zero overlap against frozen `atlas-catalog`).

Also exports the manifest-pinned generic external supplement JSON (`supplement_schema: 1`)
via `pattern_atlas.research.supplements.build_archaic_supplement`.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import time
from typing import Any

import numpy as np

from pattern_atlas import __version__, canonical_json
from pattern_atlas.adapters.discovery import (
    file_sha256,
    in_masked_region,
    read_intervals,
    related_components,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, COLLECTION, GRID
from pattern_atlas.models.archaic import (
    classify_archaic_sites,
    connected_components_from_pairs,
    discover_replicated_pairs,
    polarize_ancestral_tier1,
    validate_tier2_ancestral,
)
from pattern_atlas.models.baselines import fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.recognition import (
    fit_rare_cluster,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.supplements import build_archaic_supplement

PIN_ARCHAIC_JSON = "a85b71ddd99551a64220a2a89412d90d6fabcc9555b98bedaf2a51caf9947d98"
PIN_NCBI_REFSEQ_GZ = "25d7be987073d8ecadb042da87837bfc469e432ec044353a5f28c8e9fa893238"

PRIMARY_NEAN = ("AltaiNeanderthal.DG", "Vindija.DG", "Chagyrskaya8.DG")
PRIMARY_DEN = ("Denisova3.DG", "Denisova25.SG")
EXT_EXTRA = ("Denisova11.SG", "Mandrin_1600.WGC.SG", "Mezmaiskaya1.SG")

SSA_COUNTRIES = frozenset({
    "Cameroon", "Ethiopia", "Kenya", "Malawi", "South Africa", "Tanzania", "Uganda",
    "Botswana", "Zambia", "Congo", "Democratic Republic of the Congo", "Nigeria",
    "Sudan", "Somalia", "Mali", "Ghana", "Senegal", "Angola", "Namibia", "Zimbabwe",
    "Mozambique", "Sierra Leone", "Gambia", "Burkina Faso", "Benin", "Rwanda",
})
NON_SSA_AFRICA = frozenset({"Egypt", "Morocco", "Tunisia", "Algeria", "Libya", "Spain", "Canary Islands"})

EPOCHS: tuple[tuple[str, float, float], ...] = (
    ("UP_le_-15000", -1e9, -15000.0),
    ("LP_-15000_-8000", -15000.0, -8000.0),
    ("MN_-8000_-4000", -8000.0, -4000.0),
    ("BA_-4000_-1000", -4000.0, -1000.0),
    ("IA_-1000_+500", -1000.0, 500.0),
    ("MED_gt_+500", 500.0, 1e9),
)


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


def _load_grch37_refseq(refseq_gz: Path) -> dict[int, tuple[list[tuple[int, int, str]], list[tuple[int, int, str]]]]:
    """Parse UCSC hg19 ncbiRefSeq.txt.gz into canonical curated coding (NM_) and non-coding (NR_) gene spans."""
    coding_spans: dict[tuple[int, str], list[int]] = {}
    noncoding_spans: dict[tuple[int, str], list[int]] = {}
    with gzip.open(refseq_gz, "rt", encoding="utf-8") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 13:
                continue
            acc = parts[1]
            ch_s = parts[2]
            if not ch_s.startswith("chr") or not ch_s[3:].isdigit():
                continue
            ch = int(ch_s[3:])
            if not (1 <= ch <= 22):
                continue
            tx_start = int(parts[4]) + 1  # UCSC 0-based -> 1-based GRCh37
            tx_end = int(parts[5])
            sym = parts[12]
            if acc.startswith("NM_"):
                cur = coding_spans.get((ch, sym))
                if cur is None:
                    coding_spans[(ch, sym)] = [tx_start, tx_end]
                else:
                    cur[0] = min(cur[0], tx_start)
                    cur[1] = max(cur[1], tx_end)
            elif acc.startswith("NR_"):
                cur = noncoding_spans.get((ch, sym))
                if cur is None:
                    noncoding_spans[(ch, sym)] = [tx_start, tx_end]
                else:
                    cur[0] = min(cur[0], tx_start)
                    cur[1] = max(cur[1], tx_end)

    by_ch: dict[int, tuple[list[tuple[int, int, str]], list[tuple[int, int, str]]]] = {}
    for ch in CHROMS:
        cod = sorted((s, e, sym) for (c, sym), (s, e) in coding_spans.items() if c == ch)
        ncod = sorted((s, e, sym) for (c, sym), (s, e) in noncoding_spans.items() if c == ch)
        by_ch[ch] = (cod, ncod)
    return by_ch


def _annotate_interval(
    genes_by_ch: dict[int, tuple[list[tuple[int, int, str]], list[tuple[int, int, str]]]],
    chrom: int,
    start_bp: int,
    end_bp: int,
) -> dict[str, Any]:
    cod, ncod = genes_by_ch[chrom]
    ov_cod = sorted({sym for s, e, sym in cod if s <= end_bp and e >= start_bp})
    ov_ncod = sorted({sym for s, e, sym in ncod if s <= end_bp and e >= start_bp and sym not in ov_cod})
    nearest_cod = None
    nearest_dist_bp = None
    if not ov_cod and cod:
        best_d = 10**12
        best_sym = None
        for s, e, sym in cod:
            d = 0 if (s <= end_bp and e >= start_bp) else min(abs(start_bp - e), abs(s - end_bp))
            if d < best_d:
                best_d = d
                best_sym = sym
        nearest_cod = best_sym
        nearest_dist_bp = int(best_d)
    return {
        "overlapping_protein_coding": ov_cod,
        "overlapping_noncoding_rna": ov_ncod,
        "is_genic_protein_coding": bool(ov_cod),
        "nearest_protein_coding": nearest_cod,
        "nearest_protein_coding_dist_kb": round(nearest_dist_bp / 1000.0, 1) if nearest_dist_bp is not None else 0.0,
    }


def _epoch_of(mean_ce: float | None) -> str | None:
    if mean_ce is None:
        return None
    for label, lo, hi in EPOCHS:
        if lo < mean_ce <= hi:
            return label
    return None


def _corr_stats(a: np.ndarray, b: np.ndarray, idxs: np.ndarray) -> tuple[float | None, int, float | None]:
    m_ok = np.isfinite(a[idxs]) & np.isfinite(b[idxs])
    n_ok = int(m_ok.sum())
    if n_ok < 30:
        return None, n_ok, None
    va, vb = a[idxs][m_ok], b[idxs][m_ok]
    if np.std(va) < 1e-8 or np.std(vb) < 1e-8:
        return None, n_ok, None
    r = float(np.corrcoef(va, vb)[0, 1])
    rc = max(min(r, 0.999999), -0.999999)
    z = 0.5 * math.log((1.0 + rc) / (1.0 - rc)) * math.sqrt(max(n_ok - 3, 1))
    p_val = math.erfc(abs(z) / math.sqrt(2.0))
    return round(r, 4), n_ok, round(p_val, 8)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archaic-json", type=Path, required=True)
    parser.add_argument("--refseq-gz", type=Path, required=True)
    parser.add_argument("--archaic-cache", type=Path, required=True)
    parser.add_argument("--epo-cache", type=Path, required=True)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--out-supplement", type=Path, required=True)
    args = parser.parse_args()

    t0 = time.monotonic()
    arch_sha = file_sha256(args.archaic_json)
    if arch_sha != PIN_ARCHAIC_JSON:
        raise ValueError(f"archaic.json SHA-256 mismatch: {arch_sha} != {PIN_ARCHAIC_JSON}")
    refseq_sha = file_sha256(args.refseq_gz)
    if refseq_sha != PIN_NCBI_REFSEQ_GZ:
        raise ValueError(f"ncbiRefSeq.txt.gz SHA-256 mismatch: {refseq_sha} != {PIN_NCBI_REFSEQ_GZ}")

    arch_data = json.loads(args.archaic_json.read_text(encoding="utf-8"))
    reps_73 = arch_data["module_a2"]["tier12_epo_e71"]["all_22_autosomes"]["replicated_clusters"]

    print(f"[{time.monotonic() - t0:.1f}s] Loading GRCh37 RefSeq genes and frozen 5b5f6c49 catalog...", flush=True)
    genes_by_ch = _load_grch37_refseq(args.refseq_gz)
    cat = load_catalog(args.store, args.panel_dir, args.release_dir, collection=COLLECTION)
    src = read_intervals(args.release_dir, COLLECTION)
    cohort = cat.cohort
    members = cohort.members
    positions = cat.positions

    with np.load(args.archaic_cache, allow_pickle=False) as z:
        names = [str(x) for x in z["names"].tolist()]
        dosages = z["dosages"]
    idx_n = {n: i for i, n in enumerate(names)}
    with np.load(args.epo_cache, allow_pickle=False) as z:
        anc_hi_full = z["anc_highconf"]

    # Reconstruct exact Tier 1+2 archaic-derived site set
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
    n_tv = len(all_tv_cols)

    is_ssa = np.array([
        (m.country(prefer_registry=False) in SSA_COUNTRIES or "africa" in m.primary_panel.lower() or "swahili" in m.primary_panel.lower())
        and m.country(prefer_registry=False) not in NON_SSA_AFRICA
        for m in members
    ], dtype=bool)
    in_cat_ref = np.zeros(len(members), dtype=bool)
    in_cat_ref[cohort.catalog] = True
    in_cat_ref[cohort.reference] = True
    ssa_rows = cohort.panel_rows[is_ssa & in_cat_ref]
    ref_rows = cohort.panel_rows[cohort.reference]

    p_ref_a1 = np.full(n_tv, np.nan, dtype=np.float64)
    p_ssa_a1 = np.full(n_tv, np.nan, dtype=np.float64)
    n_ssa_obs = np.zeros(n_tv, dtype=np.int64)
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

    anc_t1_full, _ = polarize_ancestral_tier1(dosages[idx_n["Chimp.REF"]], dosages[idx_n["Gorilla.REF"]])
    merged_tv, _, _ = validate_tier2_ancestral(anc_t1_full[all_tv_cols], anc_hi_full[all_tv_cols], min_concordance=0.99)
    d_tv = dosages[:, all_tv_cols]
    sd = classify_archaic_sites(
        merged_tv,
        np.stack([d_tv[idx_n[n]] for n in PRIMARY_NEAN], axis=0),
        np.stack([d_tv[idx_n[n]] for n in PRIMARY_DEN], axis=0),
        p_ssa_a1, p_ref_a1,
        extra_archaic_doses=np.stack([d_tv[idx_n[n]] for n in EXT_EXTRA], axis=0),
        max_ssa=0.01, min_ref_maf=0.005, max_ref_maf=0.50,
        min_ssa_obs=n_ssa_obs, min_ssa_n=20,
    )

    # Disjoint site-half split on catalog, CC reps, and LOCO PC1..PC10
    cat_sites = np.array([members[int(i)].site_id for i in cohort.catalog], dtype=np.int64)
    uniq_sites = np.unique(cat_sites)
    half_a_sites = set(uniq_sites[::2].tolist())
    cat_h1 = np.array([s in half_a_sites for s in cat_sites], dtype=bool)
    cat_h2 = ~cat_h1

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

    need_chroms = sorted({int(c["chrom"]) for c in reps_73})
    print(f"[{time.monotonic() - t0:.1f}s] Fitting LOCO PC1..PC10 across {len(need_chroms)} chroms...", flush=True)
    loco_models = fit_loco_pca_suite(cat.packed, cat.tv, cohort.panel_rows[cohort.reference], need_chroms)
    X_nuis_by_ch: dict[int, np.ndarray] = {}
    for ch in need_chroms:
        pc_c, gc_c = project_pca_ridge(cat.packed, cohort.panel_rows, loco_models[ch])
        X_nuis_by_ch[ch] = np.column_stack([np.ones(len(members)), pc_c, gc_c])

    # Member review status, regions, and dates
    member_reviews = [str(m.registry.get("review") or "none") for m in members]
    is_clean_review = np.array([rv == "none" for rv in member_reviews], dtype=bool)
    member_regions = [MACRO_REGIONS[m.region(prefer_registry=False)] for m in members]
    member_dates: list[float | None] = []
    for m in members:
        try:
            member_dates.append(float(m.mean_ce))
        except ValueError:
            member_dates.append(None)

    # Precompute genome-wide 500 kb total-TV and 1 Mb archaic-TV baselines for non-circular bait diagnostics
    bin_tot_tv: dict[tuple[int, int], int] = Counter()
    bin_1mb_arch_tv: dict[tuple[int, int], int] = Counter()
    arch_bps_by_ch: dict[int, np.ndarray] = {}
    all_bps_by_ch: dict[int, np.ndarray] = {}
    for ch in CHROMS:
        m_ch = all_tv_chroms == ch
        all_bps_by_ch[ch] = all_tv_bps[m_ch]
        arch_bps_by_ch[ch] = all_tv_bps[m_ch & sd["archaic_derived"]]
    for ch, bp, is_a in zip(all_tv_chroms.tolist(), all_tv_bps.tolist(), sd["archaic_derived"].tolist()):
        bin_tot_tv[(ch, bp // 500_000)] += 1
        if is_a:
            bin_1mb_arch_tv[(ch, bp // 1_000_000)] += 1
    tot_tv_vals = np.array(list(bin_tot_tv.values()), dtype=np.float64)
    p50_tot_tv = float(np.percentile(tot_tv_vals, 50))
    p90_tot_tv = float(np.percentile(tot_tv_vals, 90))
    p99_tot_tv = float(np.percentile(tot_tv_vals, 99))
    all_1mb_bins = {(ch, bp // 1_000_000) for ch, bp in zip(all_tv_chroms.tolist(), all_tv_bps.tolist())}
    arch_1mb_vals = np.array([bin_1mb_arch_tv.get(b, 0) for b in all_1mb_bins], dtype=np.float64)
    p50_1mb_arch = float(np.percentile(arch_1mb_vals, 50))
    p90_1mb_arch = float(np.percentile(arch_1mb_vals, 90))

    held_all = cohort.held_all
    held_non_ssa = held_all[~is_ssa[held_all]]
    held_non_ssa_clean = held_all[(~is_ssa[held_all]) & is_clean_review[held_all]]
    fit_only = cohort.fit_only
    fit_only_clean = fit_only[is_clean_review[fit_only]]

    # Recover exact components per chromosome and score gene annotations + trajectories + clean-review sensitivity
    print(f"[{time.monotonic() - t0:.1f}s] Scoring trajectories & clean-review sensitivity across all 73 haplotypes...", flush=True)
    rep_by_key = {(int(r["chrom"]), int(r["start_bp"]), int(r["end_bp"])): r for r in reps_73}
    cat_rows = cohort.panel_rows[cohort.catalog]
    all_panel_rows = cohort.panel_rows

    records: list[dict[str, Any]] = []
    gene_ann_map: dict[str, dict[str, Any]] = {}

    for ch in need_chroms:
        c_idx = np.flatnonzero((all_tv_chroms == ch) & sd["archaic_derived"])
        cols = all_tv_cols[c_idx]
        bps = all_tv_bps[c_idx]
        cms = all_tv_cms[c_idx]
        dbits = sd["derived_bit"][c_idx]
        prefs = sd["p_ref_derived"][c_idx]
        dr_cat = polarize_minor_draws(single_draws(unpack_dosage(cat.packed, cat_rows, cols)), dbits)
        _, passed = discover_replicated_pairs(dr_cat, cat_h1, cat_h2, bps, cms, min_z=4.0)
        comps = connected_components_from_pairs(passed, min_size=3)
        X_nuis = X_nuis_by_ch[ch]
        eye = np.eye(X_nuis.shape[1])
        eye[0, 0] = 0.0

        def _resid_cat(y: np.ndarray) -> np.ndarray:
            ok_c = np.isfinite(y[cat_cc_idx])
            Xc, yc = X_nuis[cat_cc_idx][ok_c], y[cat_cc_idx][ok_c]
            beta = np.linalg.solve(Xc.T @ Xc + 10.0 * eye, Xc.T @ yc)
            return y - X_nuis @ beta

        for comp in comps:
            c_arr = np.array(comp, dtype=np.int64)
            s_bp, e_bp = int(bps[c_arr[0]]), int(bps[c_arr[-1]])
            base = rep_by_key.get((ch, s_bp, e_bp))
            if base is None:
                continue
            if len(comp) != int(base["n_markers"]):
                raise RuntimeError(f"Marker count mismatch on chr{ch}:{s_bp}-{e_bp}")

            dr_sub = polarize_minor_draws(single_draws(unpack_dosage(cat.packed, all_panel_rows, cols[c_arr])), dbits[c_arr])
            pr_sub = np.clip(prefs[c_arr], 1e-4, 0.5)

            # Half-split scores for clean-review replication check
            def _half_p(sub_a: np.ndarray, pr: np.ndarray) -> np.ndarray:
                if sub_a.shape[1] == 1:
                    return np.where(sub_a[:, 0] >= 0, (sub_a[:, 0] == 1).astype(np.float64), np.nan)
                mod_h = fit_rare_cluster(sub_a[cohort.catalog], pr, max_k=1)
                obs = (sub_a >= 0).any(axis=1)
                if mod_h.n_states > 1:
                    p = two_copy_carrier_posterior(sub_a, mod_h, mode="pseudohaploid")[:, 0]
                else:
                    no = (sub_a >= 0).sum(axis=1)
                    p = np.where(no > 0, (sub_a == 1).sum(axis=1) / np.maximum(no, 1), np.nan)
                return np.where(obs, p, np.nan)

            pe = _half_p(dr_sub[:, ::2], pr_sub[::2])
            po = _half_p(dr_sub[:, 1::2], pr_sub[1::2])
            re, ro = _resid_cat(pe), _resid_cat(po)
            r_all_ns, n_all_ns, p_all_ns = _corr_stats(re, ro, held_non_ssa)
            r_cln_ns, n_cln_ns, p_cln_ns = _corr_stats(re, ro, held_non_ssa_clean)
            r_fit_all, _, _ = _corr_stats(re, ro, fit_only)
            r_fit_cln, n_fit_cln, _ = _corr_stats(re, ro, fit_only_clean)
            rep_clean = bool(
                n_cln_ns >= 50 and r_cln_ns is not None and r_cln_ns >= 0.30
                and p_cln_ns is not None and p_cln_ns <= 0.001
                and r_fit_cln is not None and r_fit_cln > 0.0
            )

            # Full-cluster carrier posteriors on held_all for spatio-temporal trajectory
            mod_full = fit_rare_cluster(dr_sub[cohort.catalog], pr_sub, max_k=1)
            pf_full = two_copy_carrier_posterior(dr_sub, mod_full, mode="pseudohaploid")[:, 0]
            nobs_full = (dr_sub >= 0).sum(axis=1)
            nmin_full = (dr_sub == 1).sum(axis=1)
            min_call = math.ceil(len(comp) / 2.0)

            reg_car = Counter()
            reg_den = Counter()
            ep_car = Counter()
            ep_den = Counter()
            rev_car = Counter()
            dated_carriers = []
            dated_clean_carriers = []

            for i in held_all.tolist():
                if nobs_full[i] < min_call:
                    continue
                reg = member_regions[i]
                reg_den[reg] += 1
                ep = _epoch_of(member_dates[i]) if not is_ssa[i] else None
                if ep is not None:
                    ep_den[ep] += 1
                if pf_full[i] >= 0.80 and nmin_full[i] >= 2:
                    reg_car[reg] += 1
                    rv = member_reviews[i]
                    rev_car[rv] += 1
                    if ep is not None:
                        ep_car[ep] += 1
                    if member_dates[i] is not None:
                        tup = (member_dates[i], members[i].master_id, members[i].country(prefer_registry=False), rv)
                        dated_carriers.append(tup)
                        if rv == "none":
                            dated_clean_carriers.append(tup)

            dated_carriers.sort()
            dated_clean_carriers.sort()
            gene_info = _annotate_interval(genes_by_ch, ch, s_bp, e_bp)
            locus_key = f"chr{ch}:{s_bp}-{e_bp}"

            # Non-circular centered & excluding-self flanking 1240K capture-density diagnostics
            mid_bp = (s_bp + e_bp) // 2
            ch_all_b = all_bps_by_ch[ch]
            ch_arch_b = arch_bps_by_ch[ch]
            c500_tot = int(np.searchsorted(ch_all_b, mid_bp + 250_000, side="right") - np.searchsorted(ch_all_b, mid_bp - 250_000, side="left"))
            c500_arch = int(np.searchsorted(ch_arch_b, mid_bp + 250_000, side="right") - np.searchsorted(ch_arch_b, mid_bp - 250_000, side="left"))
            c_bps_set = set(int(x) for x in bps[c_arr].tolist())
            in_c500 = ch_arch_b[(ch_arch_b >= mid_bp - 250_000) & (ch_arch_b <= mid_bp + 250_000)]
            c500_arch_excl = int(sum(1 for x in in_c500.tolist() if x not in c_bps_set))
            flank_arch_excl = int(
                ((ch_arch_b >= s_bp - 500_000) & (ch_arch_b < s_bp)).sum()
                + ((ch_arch_b > e_bp) & (ch_arch_b <= e_bp + 500_000)).sum()
            )
            bait_diag = {
                "fixed_bin_straddles_500kb": (s_bp // 500_000) != (e_bp // 500_000),
                "centered_500kb_arch_tv": c500_arch,
                "centered_500kb_arch_tv_excl_self": c500_arch_excl,
                "flank_1mb_arch_tv_excl_self": flank_arch_excl,
                "flank_1mb_arch_tv_le_p90": bool(flank_arch_excl <= p90_1mb_arch),
                "centered_500kb_total_1240k_tv": c500_tot,
                "centered_500kb_total_1240k_tv_le_p90": bool(c500_tot <= p90_tot_tv),
            }
            gene_ann_map[locus_key] = {
                **gene_info,
                "clean_review_replicated": rep_clean,
                "clean_review_pc10_nonssa_r": r_cln_ns,
                **bait_diag,
            }

            rec = {
                "locus": locus_key,
                "chrom": ch,
                "start_bp": s_bp,
                "end_bp": e_bp,
                "span_bp": e_bp - s_bp,
                "span_cm": base["span_cm"],
                "n_markers": len(comp),
                "marker_bps": [int(x) for x in bps[c_arr].tolist()],
                "med_ref_maf": base["med_ref_maf"],
                "max_ref_maf": base["max_ref_maf"],
                "maf_band": base["maf_band"],
                "novel_vs_atlas": bool(base["novel_vs_atlas"]),
                "elevated_bait_gt_p90": bool(base["elevated_bait_gt_p90"]),
                "bin_arch_tv_500kb": int(base["bin_arch_tv_500kb"]),
                "bait_diagnostics": bait_diag,
                "lineage_counts": base["lineage_counts"],
                "forced_nean": bool(base["forced_nean"]),
                "forced_den": bool(base["forced_den"]),
                "tier_a_archaic_overlap": base["tier_a_archaic_overlap"],
                "tier_a_balancing_overlap": base["tier_a_balancing_overlap"],
                "gene_annotation": gene_info,
                "replication": {
                    "all_pc10_nonssa_r": r_all_ns,
                    "all_n_nonssa": n_all_ns,
                    "all_fit_pc10_r": r_fit_all,
                    "clean_review_pc10_nonssa_r": r_cln_ns,
                    "clean_review_n_nonssa": n_cln_ns,
                    "clean_review_p": p_cln_ns,
                    "clean_review_fit_pc10_r": r_fit_cln,
                    "clean_review_n_fit": n_fit_cln,
                    "clean_review_replicated": rep_clean,
                },
                "carrier_review_breakdown": dict(sorted(rev_car.items())),
                "n_conf_carriers_held_callable": int(sum(reg_car.values())),
                "region_trajectories": {
                    reg: {
                        "carriers": int(reg_car[reg]),
                        "callable": int(reg_den[reg]),
                        "freq": round(reg_car[reg] / max(reg_den[reg], 1), 4),
                    }
                    for reg in MACRO_REGIONS
                },
                "epoch_trajectories_nonssa": {
                    ep: {
                        "carriers": int(ep_car[ep]),
                        "callable": int(ep_den[ep]),
                        "freq": round(ep_car[ep] / max(ep_den[ep], 1), 4) if ep_den[ep] > 0 else None,
                    }
                    for ep, _, _ in EPOCHS
                },
                "earliest_carrier": (
                    f"{dated_carriers[0][1]}|{dated_carriers[0][2]}|{int(round(dated_carriers[0][0]))}|{dated_carriers[0][3]}"
                    if dated_carriers else None
                ),
                "earliest_clean_review_carrier": (
                    f"{dated_clean_carriers[0][1]}|{dated_clean_carriers[0][2]}|{int(round(dated_clean_carriers[0][0]))}"
                    if dated_clean_carriers else None
                ),
                "latest_carrier": (
                    f"{dated_carriers[-1][1]}|{dated_carriers[-1][2]}|{int(round(dated_carriers[-1][0]))}|{dated_carriers[-1][3]}"
                    if dated_carriers else None
                ),
            }
            records.append(rec)

    if len(records) != len(reps_73):
        raise RuntimeError(f"Expected {len(reps_73)} recovered clusters, got {len(records)}")
    records.sort(key=lambda r: (not r["novel_vs_atlas"], -(r["replication"]["all_pc10_nonssa_r"] or -1.0)))
    novel_15 = [r for r in records if r["novel_vs_atlas"]]

    supp_info = build_archaic_supplement(
        args.archaic_json,
        args.out_supplement,
        tier="tier12_epo_e71",
        gene_annotations=gene_ann_map,
    )

    payload = _sanitize_json({
        "pattern_atlas_version": __version__,
        "elapsed_sec": round(time.monotonic() - t0, 2),
        "pins": {
            **catalog_pins(COLLECTION),
            "archaic_json": arch_sha,
            "ncbi_refseq_hg19_txt_gz": refseq_sha,
        },
        "toolkit_versions": cat.versions,
        "summary": {
            "n_total_replicated": len(records),
            "n_total_clean_review_replicated": sum(1 for r in records if r["replication"]["clean_review_replicated"]),
            "n_total_genic_protein_coding": sum(1 for r in records if r["gene_annotation"]["is_genic_protein_coding"]),
            "n_novel_15": len(novel_15),
            "n_novel_clean_review_replicated": sum(1 for r in novel_15 if r["replication"]["clean_review_replicated"]),
            "n_novel_genic_protein_coding": sum(1 for r in novel_15 if r["gene_annotation"]["is_genic_protein_coding"]),
            "bait_baselines": {
                "total_1240k_tv_500kb_p50": p50_tot_tv,
                "total_1240k_tv_500kb_p90": p90_tot_tv,
                "total_1240k_tv_500kb_p99": p99_tot_tv,
                "arch_tv_1mb_p50": p50_1mb_arch,
                "arch_tv_1mb_p90": p90_1mb_arch,
            },
            "non_circular_bait_counts_all_73": {
                "centered_500kb_total_1240k_tv_le_p90": sum(1 for r in records if r["bait_diagnostics"]["centered_500kb_total_1240k_tv_le_p90"]),
                "centered_500kb_arch_tv_excl_self_eq_0": sum(1 for r in records if r["bait_diagnostics"]["centered_500kb_arch_tv_excl_self"] == 0),
                "flank_1mb_arch_tv_excl_self_le_p90": sum(1 for r in records if r["bait_diagnostics"]["flank_1mb_arch_tv_le_p90"]),
                "centered_500kb_arch_tv_le_2": sum(1 for r in records if r["bait_diagnostics"]["centered_500kb_arch_tv"] <= 2),
            },
            "non_circular_bait_counts_novel_15": {
                "centered_500kb_total_1240k_tv_le_p90": sum(1 for r in novel_15 if r["bait_diagnostics"]["centered_500kb_total_1240k_tv_le_p90"]),
                "centered_500kb_arch_tv_excl_self_eq_0": sum(1 for r in novel_15 if r["bait_diagnostics"]["centered_500kb_arch_tv_excl_self"] == 0),
                "flank_1mb_arch_tv_excl_self_le_p90": sum(1 for r in novel_15 if r["bait_diagnostics"]["flank_1mb_arch_tv_le_p90"]),
                "centered_500kb_arch_tv_le_2": sum(1 for r in novel_15 if r["bait_diagnostics"]["centered_500kb_arch_tv"] <= 2),
            },
            "supplement_export": {k: v for k, v in supp_info.items() if k != "out_path"},
        },
        "novel_15_dossiers": novel_15,
        "all_73_dossiers": records,
    })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(payload) + "\n", encoding="utf-8")
    print(f"[{time.monotonic() - t0:.1f}s] Wrote {args.out} and {args.out_supplement}", flush=True)


if __name__ == "__main__":
    main()
