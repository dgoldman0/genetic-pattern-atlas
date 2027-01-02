"""Track 6 autosomal pattern-coherence QC forensics across all 9,371 Akbari captures.

See AKBARI_COHERENCE_DESIGN.md for frozen inputs, split isolation, metrics, and thresholds.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
import io
import json
import math
import multiprocessing
import os
from pathlib import Path
import platform
import time

import numpy as np
import scipy
from scipy.special import ndtr

from pattern_atlas.adapters.discovery import (
    classify_review,
    file_sha256,
    load_packed_panel,
    read_tsv,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, VERSIONS
from pattern_atlas.models.baselines import auc_score, fit_loco_pca, project_pca_ridge
from pattern_atlas.models.coherence import (
    LooAccumulator,
    accumulate_loo,
    apply_ridge_residualizer,
    bh_fdr,
    fit_ridge_residualizer,
    project_model,
    robust_stratum_z,
    summarize_loo,
    three_vs_two_copy_llr,
)
from pattern_atlas.models.recognition import (
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws
from pattern_atlas.research.akbari import canonical, check, shared as shared_tv_map, verify
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "53ab26c8f7e8625c6feb9a302b44ff81292d62556d9040890d494677823d8f5d"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
AKBARI_PEOPLE_PIN = "f6a1a6824b78c6d5404759ac43cac09df230d538eda43476e215d8e7247e2331"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
CLEAN_REVIEWS = frozenset({"none", "pass", "lineage_unknown", "damage_unknown"})

STATE: dict = {}


def _assay_group(raw: str) -> str:
    txt = (raw or "").lower()
    if "twist" in txt:
        return "twist"
    if "1240k" in txt:
        return "1240k"
    return "other"


def _cov_bin(cov: float) -> str:
    if cov < 2.0:
        return "<2x"
    if cov < 5.0:
        return "2-5x"
    if cov < 10.0:
        return "5-10x"
    return ">=10x"


def _era_bin(mean_ce: int) -> str:
    if mean_ce <= -3000:
        return "<=-3000"
    if mean_ce <= -1000:
        return "-3000..-1000"
    if mean_ce <= 0:
        return "-1000..0"
    if mean_ce <= 1000:
        return "1..1000"
    return ">1000"


def _spike_draws(clean_draws: np.ndarray, chrom: int, seed_tag: str, pairs_a, pairs_b, errs_idx):
    """Synthesize 150 positive-control rows from clean Atlas fit draws on identical markers.

    50 at 10% contamination, 50 at 25% contamination, 50 at 3% symmetric base error.
    """
    rng = np.random.default_rng(deterministic_seed(f"akbari-coherence|spike|{chrom}|{seed_tag}"))
    n_c = len(pairs_a)
    m = clean_draws.shape[1]
    out = np.full((3 * n_c, m), -1, dtype=np.int8)

    # 10% and 25% contamination by mixing real clean Atlas fit pair (host, contaminant)
    for block, alpha in ((0, 0.10), (1, 0.25)):
        host = clean_draws[pairs_a]
        cont = clean_draws[pairs_b]
        u = rng.random((n_c, m))
        # Where host is observed, contaminant replaces call with prob alpha (if cont observed);
        # where host is missing and cont observed, contaminant call leaks in with prob alpha.
        mixed = host.copy()
        both = (host >= 0) & (cont >= 0)
        swap = both & (u < alpha)
        mixed[swap] = cont[swap]
        leak = (host < 0) & (cont >= 0) & (u < alpha)
        mixed[leak] = cont[leak]
        out[block * n_c:(block + 1) * n_c] = mixed

    # 3% symmetric base error on clean Atlas fit profiles
    base = clean_draws[errs_idx].copy()
    obs = base >= 0
    flip = obs & (rng.random((n_c, m)) < 0.03)
    base[flip] = 1 - base[flip]
    out[2 * n_c:3 * n_c] = base
    return out


def score_chrom(chrom: int) -> dict:
    """Fit frozen catalog models on one chromosome and score Atlas fit, spike-ins, and Akbari."""
    s = STATE
    shared_cols = s["shared_cols"]
    cat_rows = s["cat_rows"]
    fit_rows = s["fit_rows"]
    ak_rows = s["ak_rows"]
    n_fit = len(fit_rows)
    n_spike = 3 * len(s["spike_a"])
    n_ak = len(ak_rows)
    n_tot = n_fit + n_spike + n_ak

    rare_acc = LooAccumulator.zeros(n_tot)
    sld_acc = LooAccumulator.zeros(n_tot)
    tri_wins = np.zeros(n_tot, dtype=np.int64)
    tri_pos_sum = np.zeros(n_tot, dtype=np.float64)
    tri_gt05 = np.zeros(n_tot, dtype=np.int64)
    tri_gt10 = np.zeros(n_tot, dtype=np.int64)

    n_clusters_used = 0
    n_cluster_markers = 0
    n_windows_used = 0
    n_window_markers = 0
    n_tri_windows = 0

    def _assemble_target(fit_d: np.ndarray, ak_d: np.ndarray, tag: str) -> np.ndarray:
        sp_d = _spike_draws(fit_d, chrom, tag, s["spike_a"], s["spike_b"], s["spike_e"])
        return np.vstack([fit_d, sp_d, ak_d])

    # 1. Connected rare_pair clusters (m_shared >= 2)
    for cl in s["clusters"][chrom]:
        keep = [i for i, col in enumerate(cl.cols.tolist()) if col in shared_cols]
        if len(keep) < 2:
            continue
        cols_full = cl.cols
        cat_raw = single_draws(unpack_dosage(s["atlas_packed"], cat_rows, cols_full))
        cat_min = polarize_minor_draws(cat_raw, cl.minor_draws)
        full_mod = fit_rare_cluster(cat_min, cl.p_ref_minor, max_k=2, error=ERROR_RATE)
        idx = np.array(keep, dtype=np.int64)
        sub_mod = project_model(full_mod, idx)
        sub_cols = cols_full[idx]
        sub_minor = cl.minor_draws[idx]

        fit_min = polarize_minor_draws(single_draws(unpack_dosage(s["atlas_packed"], fit_rows, sub_cols)), sub_minor)
        ak_min = polarize_minor_draws(single_draws(unpack_dosage(s["ak_packed"], ak_rows, sub_cols)), sub_minor)
        draws = _assemble_target(fit_min, ak_min, f"rare|{cl.cluster_id}")
        accumulate_loo(rare_acc, draws, sub_mod)
        n_clusters_used += 1
        n_cluster_markers += len(keep)

    # 2. Local short_ld windows (m_shared >= 3)
    for w_idx, win in enumerate(s["windows"][chrom]):
        cols_full = np.asarray(win["cols"], dtype=np.int64)
        keep = [i for i, col in enumerate(cols_full.tolist()) if col in shared_cols]
        if len(keep) < 3 or win["seq"].shape[0] < 2:
            continue
        cat_d = single_draws(unpack_dosage(s["atlas_packed"], cat_rows, cols_full))
        full_mod = fit_short_ld_two_copy(cat_d, win["seq"], win["p_ref"], error=ERROR_RATE)
        idx = np.array(keep, dtype=np.int64)
        sub_mod = project_model(full_mod, idx)
        sub_cols = cols_full[idx]

        fit_d = single_draws(unpack_dosage(s["atlas_packed"], fit_rows, sub_cols))
        ak_d = single_draws(unpack_dosage(s["ak_packed"], ak_rows, sub_cols))
        draws = _assemble_target(fit_d, ak_d, f"sld|{w_idx}")
        accumulate_loo(sld_acc, draws, sub_mod)
        n_windows_used += 1
        n_window_markers += len(keep)

        if len(keep) >= 4 and sub_mod.n_states >= 4:
            llr = three_vs_two_copy_llr(draws, sub_mod, min_obs=4)
            ok = np.isfinite(llr)
            if ok.any():
                tri_wins[ok] += 1
                tri_pos_sum[ok] += np.maximum(0.0, llr[ok])
                tri_gt05[ok] += (llr[ok] > 0.5).astype(np.int64)
                tri_gt10[ok] += (llr[ok] > 1.0).astype(np.int64)
            n_tri_windows += 1

    return {
        "chrom": chrom,
        "n_clusters": n_clusters_used,
        "n_cluster_markers": n_cluster_markers,
        "n_windows": n_windows_used,
        "n_window_markers": n_window_markers,
        "n_tri_windows": n_tri_windows,
        "rare": rare_acc,
        "sld": sld_acc,
        "tri_wins": tri_wins,
        "tri_pos_sum": tri_pos_sum,
        "tri_gt05": tri_gt05,
        "tri_gt10": tri_gt10,
    }


def _chrom_digest(res: dict) -> str:
    payload = {
        "chrom": res["chrom"],
        "n_clusters": res["n_clusters"],
        "n_cluster_markers": res["n_cluster_markers"],
        "n_windows": res["n_windows"],
        "n_window_markers": res["n_window_markers"],
        "n_tri_windows": res["n_tri_windows"],
        "rare_calls_sum": int(res["rare"].calls.sum()),
        "rare_obs_loss_sum": round(float(res["rare"].obs_loss.sum()), 9),
        "rare_exp_loss_sum": round(float(res["rare"].exp_loss.sum()), 9),
        "sld_calls_sum": int(res["sld"].calls.sum()),
        "sld_obs_loss_sum": round(float(res["sld"].obs_loss.sum()), 9),
        "sld_hi_errs_sum": int(res["sld"].hi_errs.sum()),
        "tri_wins_sum": int(res["tri_wins"].sum()),
        "tri_pos_sum": round(float(res["tri_pos_sum"].sum()), 9),
        "tri_gt05_sum": int(res["tri_gt05"].sum()),
        "rare_hash": sha256(res["rare"].obs_loss.tobytes()).hexdigest(),
        "sld_hash": sha256(res["sld"].obs_loss.tobytes()).hexdigest(),
        "tri_hash": sha256(res["tri_pos_sum"].tobytes()).hexdigest(),
    }
    return sha256(canonical(payload)).hexdigest()


def _quantile_summary(arr: np.ndarray) -> dict:
    v = arr[np.isfinite(arr)]
    if len(v) == 0:
        return {"n": 0}
    q05, q25, q50, q75, q95, q99 = np.quantile(v, [0.05, 0.25, 0.50, 0.75, 0.95, 0.99])
    return {
        "n": int(len(v)),
        "mean": round(float(np.mean(v)), 6),
        "std": round(float(np.std(v)), 6),
        "p05": round(float(q05), 6),
        "p25": round(float(q25), 6),
        "median": round(float(q50), 6),
        "p75": round(float(q75), 6),
        "p95": round(float(q95), 6),
        "p99": round(float(q99), 6),
        "max": round(float(np.max(v)), 6),
    }


def _safe_auc(pos: np.ndarray, neg: np.ndarray) -> float | None:
    p = pos[np.isfinite(pos)]
    n = neg[np.isfinite(neg)]
    if len(p) == 0 or len(n) == 0:
        return None
    y = np.concatenate([np.ones(len(p), dtype=int), np.zeros(len(n), dtype=int)])
    s = np.concatenate([p, n])
    return round(float(auc_score(y, s)), 6)


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(2 <= args.workers <= 16, "Choose 2..16 workers")
    versions = toolkit_versions()
    check(versions == VERSIONS, f"Toolkit version mismatch: {versions}")
    verify(HERE / "AKBARI_COHERENCE_DESIGN.md", DESIGN_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    for item in read_tsv(args.source / "checksums.tsv"):
        verify(args.source / "outputs" / item["file"], item["sha256"])
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.partition, PARTITION_PIN)
    people_path = args.akbari_release_dir / "context" / "akbari" / "people.tsv"
    verify(people_path, AKBARI_PEOPLE_PIN)

    args.out.mkdir(parents=True, exist_ok=False)

    # 1. Load frozen 45-panel catalog and pattern index
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    patterns = index_patterns(data.store)
    shared_cols = set(shared_tv_map(args.native_map, args.panel_dir / "markers.snp").keys())
    check(len(shared_cols) == 139195, "Expected 139,195 shared transversions")

    cat_rows = data.cohort.panel_rows[data.cohort.catalog]
    ref_rows = data.cohort.panel_rows[data.cohort.reference]
    fit_members = [data.cohort.members[i] for i in data.cohort.fit]
    fit_rows = data.cohort.panel_rows[data.cohort.fit]
    fit_reviews = [classify_review(str(m.registry.get("review") or "")) for m in fit_members]
    clean_fit_mask = np.array([r in CLEAN_REVIEWS for r in fit_reviews], dtype=bool)
    clean_fit_idx = np.flatnonzero(clean_fit_mask)
    check(len(fit_members) == 2810 and len(clean_fit_idx) >= 500, "Unexpected Atlas fit cohort")

    # Deterministic spike-in index pairs from clean Atlas fit (distinct families)
    spike_rng = np.random.default_rng(deterministic_seed("akbari-coherence|spike-roster"))
    perm = spike_rng.permutation(clean_fit_idx)
    pairs_a: list[int] = []
    pairs_b: list[int] = []
    for k in range(0, len(perm) - 1, 2):
        ia, ib = int(perm[k]), int(perm[k + 1])
        if fit_members[ia].family != fit_members[ib].family:
            pairs_a.append(ia)
            pairs_b.append(ib)
            if len(pairs_a) == 50:
                break
    check(len(pairs_a) == 50, "Could not select 50 disjoint-family spike-in pairs")
    spike_a = np.array(pairs_a, dtype=np.int64)
    spike_b = np.array(pairs_b, dtype=np.int64)
    spike_e = spike_rng.choice(clean_fit_idx, size=50, replace=False)

    # 2. Load packed Akbari capture panel and align to the 9,371 integrated profiles
    bundle_pins = {r["name"]: r for r in read_tsv(args.source / "outputs" / "bundle.tsv")}
    ak_packed, ak_roster, _ = load_packed_panel(args.capture_panel, pins=bundle_pins)
    ak_lookup = {r["genetic_id"]: i for i, r in enumerate(ak_roster)}
    ak_people = read_tsv(people_path)
    check(len(ak_people) == 9371, f"Expected 9,371 integrated Akbari profiles, got {len(ak_people)}")
    ak_rows = np.array([ak_lookup[r["genetic_id"]] for r in ak_people], dtype=np.int64)
    part_rows = {r["assay"]: (r["component"], r["role"]) for r in read_tsv(args.partition)}

    # 3. Fit genome-wide 10-PC reference PCA on shared transversions only (zero chromosome mismatch!)
    shared_tv = {}
    for c in CHROMS:
        cols_c, bps_c = data.tv[c]
        keep = np.array([int(col) in shared_cols for col in cols_c], dtype=bool)
        shared_tv[c] = (cols_c[keep], bps_c[keep])
    pca_model = fit_loco_pca(data.packed, shared_tv, ref_rows, exclude_chroms=(), n_components=10)
    fit_pcs, fit_cov = project_pca_ridge(data.packed, fit_rows, pca_model)
    ak_pcs, ak_cov = project_pca_ridge(ak_packed, ak_rows, pca_model)
    check(np.isfinite(fit_pcs).all() and np.isfinite(ak_pcs).all(), "Non-finite PCA projections")

    # Spike-in PCs approximate host (or 0.75/0.25 mix) so residualizer applies cleanly
    sp_pcs = np.vstack([
        0.90 * fit_pcs[spike_a] + 0.10 * fit_pcs[spike_b],
        0.75 * fit_pcs[spike_a] + 0.25 * fit_pcs[spike_b],
        fit_pcs[spike_e],
    ])
    sp_cov = np.concatenate([
        0.90 * fit_cov[spike_a] + 0.10 * fit_cov[spike_b],
        0.75 * fit_cov[spike_a] + 0.25 * fit_cov[spike_b],
        fit_cov[spike_e],
    ])

    # 4. Run 22-autosome coherence scoring in parallel + chr21,22 in-process serial check
    STATE.clear()
    STATE.update(
        shared_cols=shared_cols,
        atlas_packed=data.packed,
        ak_packed=ak_packed,
        cat_rows=cat_rows,
        fit_rows=fit_rows,
        ak_rows=ak_rows,
        spike_a=spike_a,
        spike_b=spike_b,
        spike_e=spike_e,
        clusters=patterns.clusters,
        windows=patterns.windows,
    )
    print(f"Loaded inputs and fitted shared-TV PCA in {time.monotonic() - started:.1f}s", flush=True)

    with ProcessPoolExecutor(
        max_workers=args.workers,
        mp_context=multiprocessing.get_context("fork"),
    ) as pool:
        chrom_results = dict(zip(CHROMS, pool.map(score_chrom, CHROMS), strict=True))

    serial_digests = {}
    for sc in (21, 22):
        d_par = _chrom_digest(chrom_results[sc])
        d_ser = _chrom_digest(score_chrom(sc))
        check(d_par == d_ser, f"Worker-count determinism failed on chr{sc}: {d_par} vs {d_ser}")
        serial_digests[str(sc)] = d_ser
    print(f"Scored all 22 autosomes + verified chr21,22 serial determinism in {time.monotonic() - started:.1f}s", flush=True)

    # 5. Aggregate genome-wide accumulators
    n_fit = len(fit_rows)
    n_spike = 3 * len(spike_a)
    n_ak = len(ak_rows)
    n_tot = n_fit + n_spike + n_ak

    rare_tot = LooAccumulator.zeros(n_tot)
    sld_tot = LooAccumulator.zeros(n_tot)
    tri_wins = np.zeros(n_tot, dtype=np.int64)
    tri_pos_sum = np.zeros(n_tot, dtype=np.float64)
    tri_gt05 = np.zeros(n_tot, dtype=np.int64)
    tri_gt10 = np.zeros(n_tot, dtype=np.int64)

    locus_totals = Counter()
    for c in CHROMS:
        r = chrom_results[c]
        rare_tot.add_inplace(r["rare"])
        sld_tot.add_inplace(r["sld"])
        tri_wins += r["tri_wins"]
        tri_pos_sum += r["tri_pos_sum"]
        tri_gt05 += r["tri_gt05"]
        tri_gt10 += r["tri_gt10"]
        for k in ("n_clusters", "n_cluster_markers", "n_windows", "n_window_markers", "n_tri_windows"):
            locus_totals[k] += r[k]

    rare_sum = summarize_loo(rare_tot)
    sld_sum = summarize_loo(sld_tot)
    tri_pos_mean = np.where(tri_wins > 0, tri_pos_sum / np.maximum(tri_wins.astype(np.float64), 1.0), np.nan)
    tri_frac05 = np.where(tri_wins > 0, tri_gt05 / np.maximum(tri_wins.astype(np.float64), 1.0), np.nan)

    # 6. Fit covariate residualizers strictly on clean Atlas fit profiles
    all_pcs = np.vstack([fit_pcs, sp_pcs, ak_pcs])
    all_cov = np.concatenate([fit_cov, sp_cov, ak_cov])

    def _design(calls_vec: np.ndarray) -> np.ndarray:
        return np.column_stack([np.log1p(np.maximum(calls_vec.astype(np.float64), 0.0)), all_cov, all_pcs])

    metrics_spec = {
        "rare_excess": (rare_sum["mean_excess"], rare_tot.calls),
        "sld_excess": (sld_sum["mean_excess"], sld_tot.calls),
        "sld_hi_err": (sld_sum["hi_err"], sld_tot.hi_calls),
        "tri_pos": (tri_pos_mean, tri_wins),
    }

    fit_slice = slice(0, n_fit)
    sp_slice = slice(n_fit, n_fit + n_spike)
    ak_slice = slice(n_fit + n_spike, n_tot)

    resid_raw: dict[str, np.ndarray] = {}
    atlas_z: dict[str, np.ndarray] = {}
    ak_stratum_z: dict[str, np.ndarray] = {}
    resid_params: dict[str, dict] = {}

    ak_strata = np.array([f"{_assay_group(r['assay'])}|{r['region']}" for r in ak_people], dtype=object)

    for name, (y_all, calls_vec) in metrics_spec.items():
        x_all = _design(calls_vec)
        beta, med, scale = fit_ridge_residualizer(x_all[fit_slice][clean_fit_mask], y_all[fit_slice][clean_fit_mask], ridge=10.0)
        resid, az = apply_ridge_residualizer(x_all, y_all, beta, med, scale)
        resid_raw[name] = resid
        atlas_z[name] = az
        ak_stratum_z[name] = robust_stratum_z(resid[ak_slice], ak_strata, min_stratum=25)
        resid_params[name] = {"med": round(med, 8), "scale": round(scale, 8), "beta": [round(float(v), 8) for v in beta]}

    # 7. Composite Akbari outlier scoring (BH-FDR on 1-sided normal tail of max stratum Z)
    z_mat_ak = np.column_stack([
        ak_stratum_z["rare_excess"],
        ak_stratum_z["sld_excess"],
        ak_stratum_z["sld_hi_err"],
        ak_stratum_z["tri_pos"],
    ])
    # Primary 3-axis score (rare_excess, sld_hi_err, tri_pos) + sld_excess for diagnostics
    prim_ak = np.column_stack([
        ak_stratum_z["rare_excess"],
        ak_stratum_z["sld_hi_err"],
        ak_stratum_z["tri_pos"],
    ])
    max_z_ak = np.nanmax(prim_ak, axis=1)
    n_ge3_ak = np.sum(np.where(np.isfinite(prim_ak), prim_ak >= 3.0, False), axis=1)
    # Bonf-union upper bound across 3 primary axes, then BH-FDR across 9,371 profiles
    p_comp_ak = np.clip(3.0 * (1.0 - ndtr(max_z_ak)), 0.0, 1.0)
    q_comp_ak = bh_fdr(p_comp_ak)

    ak_tier = []
    for i in range(n_ak):
        if (np.isfinite(max_z_ak[i]) and max_z_ak[i] >= 4.0) or q_comp_ak[i] <= 0.01:
            ak_tier.append("qc_alert")
        elif (np.isfinite(max_z_ak[i]) and max_z_ak[i] >= 3.5) or int(n_ge3_ak[i]) >= 2:
            ak_tier.append("qc_watch")
        else:
            ak_tier.append("pass")

    # 8. Spike-in empirical calibration on Atlas fit
    az_prim_all = np.column_stack([
        atlas_z["rare_excess"],
        atlas_z["sld_hi_err"],
        atlas_z["tri_pos"],
    ])
    az_max_all = np.nanmax(az_prim_all, axis=1)

    clean_az = {k: atlas_z[k][fit_slice][clean_fit_mask] for k in metrics_spec}
    clean_az["max_prim"] = az_max_all[fit_slice][clean_fit_mask]
    spike_summary = {}
    for b_idx, label in enumerate(("contam_10pct", "contam_25pct", "error_3pct")):
        sl = slice(n_fit + b_idx * 50, n_fit + (b_idx + 1) * 50)
        entry = {"n": 50}
        for k in ("rare_excess", "sld_excess", "sld_hi_err", "tri_pos", "max_prim"):
            vals = az_max_all[sl] if k == "max_prim" else atlas_z[k][sl]
            entry[k] = {
                "median_atlas_z": round(float(np.nanmedian(vals)), 4),
                "frac_ge_3p5": round(float(np.nanmean(vals >= 3.5)), 4),
                "frac_ge_4p0": round(float(np.nanmean(vals >= 4.0)), 4),
                "auc_vs_clean_fit": _safe_auc(vals, clean_az[k]),
            }
        spike_summary[label] = entry

    # Atlas fit internal review-tier comparison
    atlas_by_review = {}
    for rev in sorted(set(fit_reviews)):
        m = np.array([r == rev for r in fit_reviews], dtype=bool)
        atlas_by_review[rev] = {
            "n": int(m.sum()),
            "rare_atlas_z": _quantile_summary(atlas_z["rare_excess"][fit_slice][m]),
            "sld_hi_err_atlas_z": _quantile_summary(atlas_z["sld_hi_err"][fit_slice][m]),
            "tri_atlas_z": _quantile_summary(atlas_z["tri_pos"][fit_slice][m]),
            "max_prim_ge_4p0": int(np.sum(az_max_all[fit_slice][m] >= 4.0)),
        }

    # 9. Stratified Akbari summaries
    def _group_stats(keys: list[str]) -> dict:
        out = {}
        for g in sorted(set(keys)):
            idx = np.array([i for i, k in enumerate(keys) if k == g], dtype=np.int64)
            tiers_g = Counter(ak_tier[i] for i in idx)
            out[g] = {
                "n": int(len(idx)),
                "qc_alert": int(tiers_g["qc_alert"]),
                "qc_watch": int(tiers_g["qc_watch"]),
                "pass": int(tiers_g["pass"]),
                "rare_lift_med": round(float(np.nanmedian(rare_sum["lift"][ak_slice][idx])), 6),
                "sld_lift_med": round(float(np.nanmedian(sld_sum["lift"][ak_slice][idx])), 6),
                "sld_hi_err_med": round(float(np.nanmedian(sld_sum["hi_err"][ak_slice][idx])), 6),
                "rare_atlas_z_med": round(float(np.nanmedian(atlas_z["rare_excess"][ak_slice][idx])), 4),
                "sld_hi_err_atlas_z_med": round(float(np.nanmedian(atlas_z["sld_hi_err"][ak_slice][idx])), 4),
                "tri_atlas_z_med": round(float(np.nanmedian(atlas_z["tri_pos"][ak_slice][idx])), 4),
                "max_ak_z_p95": round(float(np.nanquantile(max_z_ak[idx], 0.95)), 4),
            }
        return out

    ak_breakdowns = {
        "assay_group": _group_stats([_assay_group(r["assay"]) for r in ak_people]),
        "udg": _group_stats([r["udg"] for r in ak_people]),
        "tv_only_guard": _group_stats([r["tv_only_guard"] for r in ak_people]),
        "coverage_bin": _group_stats([_cov_bin(float(r["mean_coverage"])) for r in ak_people]),
        "region": _group_stats([r["region"] for r in ak_people]),
        "era": _group_stats([_era_bin(int(r["mean_ce"])) for r in ak_people]),
        "partition_role": _group_stats([part_rows.get(r["genetic_id"], ("", "unmapped"))[1] for r in ak_people]),
    }

    # 10. Write complete per-sample QC ledger (outside Git) and compact flagged table (for Git)
    header = [
        "cohort", "genetic_id", "partition_role", "component", "assay", "udg", "tv_only_guard",
        "region", "mean_ce", "mean_coverage", "shared_tv_cov",
        "rare_calls", "rare_z", "rare_lift", "rare_car_calls", "rare_car_z",
        "sld_calls", "sld_z", "sld_lift", "sld_hi_calls", "sld_hi_err",
        "tri_wins", "tri_pos_mean", "tri_frac05",
        "atlas_z_rare", "atlas_z_sld", "atlas_z_hi_err", "atlas_z_tri",
        "ak_z_rare", "ak_z_sld", "ak_z_hi_err", "ak_z_tri", "max_ak_z", "q_bh", "qc_tier",
    ]
    sample_qc_path = args.out / "sample_qc.tsv.gz"
    flags_path = args.out / "akbari_coherence_flags.tsv"

    def _fmt(v) -> str:
        if v is None:
            return ""
        if isinstance(v, (float, np.floating)):
            return "" if not math.isfinite(float(v)) else f"{float(v):.6g}"
        return str(v)

    flagged_rows = []
    with gzip.GzipFile(sample_qc_path, mode="wb", compresslevel=6, mtime=0) as raw_gz:
        with io.TextIOWrapper(raw_gz, encoding="utf-8", newline="") as gz:
            w = csv.writer(gz, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            # Atlas fit rows
            for i, m in enumerate(fit_members):
                w.writerow([
                    "atlas_fit", m.genetic_id, fit_reviews[i], m.family, str(m.registry.get("assay") or ""),
                    "", "", str(m.registry.get("country") or ""), _fmt(m.mean_ce), "", _fmt(fit_cov[i]),
                    int(rare_tot.calls[i]), _fmt(rare_sum["z"][i]), _fmt(rare_sum["lift"][i]),
                    int(rare_tot.car_calls[i]), _fmt(rare_sum["car_z"][i]),
                    int(sld_tot.calls[i]), _fmt(sld_sum["z"][i]), _fmt(sld_sum["lift"][i]),
                    int(sld_tot.hi_calls[i]), _fmt(sld_sum["hi_err"][i]),
                    int(tri_wins[i]), _fmt(tri_pos_mean[i]), _fmt(tri_frac05[i]),
                    _fmt(atlas_z["rare_excess"][i]), _fmt(atlas_z["sld_excess"][i]),
                    _fmt(atlas_z["sld_hi_err"][i]), _fmt(atlas_z["tri_pos"][i]),
                    "", "", "", "", "", "", "atlas_fit",
                ])
            # Spike-in rows
            spike_labels = ["contam_10pct"] * 50 + ["contam_25pct"] * 50 + ["error_3pct"] * 50
            for s_i in range(n_spike):
                idx = n_fit + s_i
                w.writerow([
                    f"spike_{spike_labels[s_i]}", f"{spike_labels[s_i]}_{s_i % 50:02d}", spike_labels[s_i],
                    "", "", "", "", "", "", "", _fmt(sp_cov[s_i]),
                    int(rare_tot.calls[idx]), _fmt(rare_sum["z"][idx]), _fmt(rare_sum["lift"][idx]),
                    int(rare_tot.car_calls[idx]), _fmt(rare_sum["car_z"][idx]),
                    int(sld_tot.calls[idx]), _fmt(sld_sum["z"][idx]), _fmt(sld_sum["lift"][idx]),
                    int(sld_tot.hi_calls[idx]), _fmt(sld_sum["hi_err"][idx]),
                    int(tri_wins[idx]), _fmt(tri_pos_mean[idx]), _fmt(tri_frac05[idx]),
                    _fmt(atlas_z["rare_excess"][idx]), _fmt(atlas_z["sld_excess"][idx]),
                    _fmt(atlas_z["sld_hi_err"][idx]), _fmt(atlas_z["tri_pos"][idx]),
                    "", "", "", "", "", "", "spike",
                ])
            # Akbari 9,371 rows
            for a_i, r in enumerate(ak_people):
                idx = n_fit + n_spike + a_i
                gid = r["genetic_id"]
                comp, prole = part_rows.get(gid, ("", "unmapped"))
                row = [
                    "akbari", gid, prole, comp, r["assay"], r["udg"], r["tv_only_guard"],
                    r["region"], r["mean_ce"], r["mean_coverage"], _fmt(ak_cov[a_i]),
                    int(rare_tot.calls[idx]), _fmt(rare_sum["z"][idx]), _fmt(rare_sum["lift"][idx]),
                    int(rare_tot.car_calls[idx]), _fmt(rare_sum["car_z"][idx]),
                    int(sld_tot.calls[idx]), _fmt(sld_sum["z"][idx]), _fmt(sld_sum["lift"][idx]),
                    int(sld_tot.hi_calls[idx]), _fmt(sld_sum["hi_err"][idx]),
                    int(tri_wins[idx]), _fmt(tri_pos_mean[idx]), _fmt(tri_frac05[idx]),
                    _fmt(atlas_z["rare_excess"][idx]), _fmt(atlas_z["sld_excess"][idx]),
                    _fmt(atlas_z["sld_hi_err"][idx]), _fmt(atlas_z["tri_pos"][idx]),
                    _fmt(ak_stratum_z["rare_excess"][a_i]), _fmt(ak_stratum_z["sld_excess"][a_i]),
                    _fmt(ak_stratum_z["sld_hi_err"][a_i]), _fmt(ak_stratum_z["tri_pos"][a_i]),
                    _fmt(max_z_ak[a_i]), _fmt(q_comp_ak[a_i]), ak_tier[a_i],
                ]
                w.writerow(row)
                if ak_tier[a_i] != "pass":
                    flagged_rows.append((float(max_z_ak[a_i]), gid, row))

    flagged_rows.sort(key=lambda t: (-t[0], t[1]))
    with flags_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for _, _, row in flagged_rows:
            w.writerow(row)

    tier_counts = Counter(ak_tier)
    # Also report how many alerts trigger each axis
    axis_alerts = {
        "rare_ge_4": int(np.sum(ak_stratum_z["rare_excess"] >= 4.0)),
        "sld_excess_ge_4": int(np.sum(ak_stratum_z["sld_excess"] >= 4.0)),
        "sld_hi_err_ge_4": int(np.sum(ak_stratum_z["sld_hi_err"] >= 4.0)),
        "tri_pos_ge_4": int(np.sum(ak_stratum_z["tri_pos"] >= 4.0)),
        "bh_fdr_le_0p01": int(np.sum(q_comp_ak <= 0.01)),
        "multi_axis_ge_3": int(np.sum(n_ge3_ak >= 2)),
    }

    summary = {
        "design_sha256": DESIGN_PIN,
        "inputs": {
            "catalog": catalog_pins(),
            "intake_sha256": INTAKE_PIN,
            "akbari_people_sha256": AKBARI_PEOPLE_PIN,
            "partition_sha256": PARTITION_PIN,
            "native_map_sha256": NATIVE_MAP_PIN,
            "capture_bundle": bundle_pins,
        },
        "versions": {
            **versions,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "serial_determinism": serial_digests,
        "loci": dict(locus_totals),
        "cohorts": {
            "atlas_catalog": int(len(cat_rows)),
            "atlas_reference": int(len(ref_rows)),
            "atlas_fit_total": int(n_fit),
            "atlas_fit_clean": int(clean_fit_mask.sum()),
            "spike_in_total": int(n_spike),
            "akbari_integrated": int(n_ak),
        },
        "residualizers": resid_params,
        "spike_in_calibration": spike_summary,
        "atlas_fit_by_review": atlas_by_review,
        "akbari_overall": {
            "tier_counts": dict(tier_counts),
            "axis_alerts": axis_alerts,
            "rare_lift": _quantile_summary(rare_sum["lift"][ak_slice]),
            "sld_lift": _quantile_summary(sld_sum["lift"][ak_slice]),
            "sld_hi_err": _quantile_summary(sld_sum["hi_err"][ak_slice]),
            "tri_pos_mean": _quantile_summary(tri_pos_mean[ak_slice]),
            "atlas_z_rare": _quantile_summary(atlas_z["rare_excess"][ak_slice]),
            "atlas_z_sld": _quantile_summary(atlas_z["sld_excess"][ak_slice]),
            "atlas_z_hi_err": _quantile_summary(atlas_z["sld_hi_err"][ak_slice]),
            "atlas_z_tri": _quantile_summary(atlas_z["tri_pos"][ak_slice]),
            "ak_z_rare": _quantile_summary(ak_stratum_z["rare_excess"]),
            "ak_z_hi_err": _quantile_summary(ak_stratum_z["sld_hi_err"]),
            "ak_z_tri": _quantile_summary(ak_stratum_z["tri_pos"]),
        },
        "akbari_breakdowns": ak_breakdowns,
        "top_alerts": [
            {
                "genetic_id": row[1],
                "partition_role": row[2],
                "assay": row[4],
                "udg": row[5],
                "tv_only_guard": row[6],
                "region": row[7],
                "mean_ce": int(row[8]),
                "mean_coverage": float(row[9]),
                "ak_z_rare": float(row[28]) if row[28] else None,
                "ak_z_hi_err": float(row[30]) if row[30] else None,
                "ak_z_tri": float(row[31]) if row[31] else None,
                "max_ak_z": float(row[32]) if row[32] else None,
                "q_bh": float(row[33]) if row[33] else None,
                "qc_tier": row[34],
            }
            for _, _, row in flagged_rows[:25]
        ],
        "archive": {
            "sample_qc_tsv_gz": {
                "bytes": sample_qc_path.stat().st_size,
                "sha256": file_sha256(sample_qc_path),
            },
            "flags_tsv": {
                "bytes": flags_path.stat().st_size,
                "sha256": file_sha256(flags_path),
                "rows": len(flagged_rows),
            },
        },
        "runtime_s": round(time.monotonic() - started, 2),
    }
    (args.out / "akbari_coherence.json").write_bytes(canonical(summary) + b"\n")
    print(
        f"Done in {summary['runtime_s']}s: alerts={tier_counts['qc_alert']}, "
        f"watch={tier_counts['qc_watch']}, pass={tier_counts['pass']}",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in (
        "store", "release-dir", "panel-dir", "akbari-release-dir",
        "source", "native-map", "capture-panel", "partition", "out",
    ):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--workers", type=int, default=12)
    run(p.parse_args())
