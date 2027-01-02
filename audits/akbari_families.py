"""Out-of-sample Akbari transfer of remaining Atlas Tier 1, Tier 2A, and partial Tier 2B families.

See AKBARI_FAMILIES_DESIGN.md for frozen inputs, test families, FWER budget, and controls.
Zero Akbari reserve groups are accessed.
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
import multiprocessing
import os
from pathlib import Path
import platform
import time

import numpy as np
import scipy

from pattern_atlas.adapters.discovery import (
    file_sha256,
    load_packed_panel,
    read_tsv,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, VERSIONS
from pattern_atlas.models.baselines import (
    build_pc_strata,
    fit_loco_pca_suite,
    fit_logistic_ridge_prior,
    predict_logistic_ridge_prior,
    project_pca_ridge,
    tech_design_matrix,
)
from pattern_atlas.models.branch_transfer import blocks, choose_single, competition, score_masks
from pattern_atlas.models.coherence import project_model
from pattern_atlas.models.family_transfer import (
    fit_core_transfer,
    fit_nested_transfer,
    score_core_transfer,
    score_nested_transfer,
)
from pattern_atlas.models.lineage_families import balanced_site_split, fit_branch_templates
from pattern_atlas.models.linked_cores import holm, shuffle_rows
from pattern_atlas.models.recognition import polarize_minor_draws
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws
from pattern_atlas.research.akbari import canonical, check, shared as shared_tv_map, verify
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.chronology import horizon_index
from pattern_atlas.research.cohorts import classify_assay
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import catalog_pins, load_catalog

HERE = Path(__file__).resolve().parent
DESIGN_PIN = "254ac8a8c03134767391fdc2f2b4fba597914b19871c1345d1bc64e4d09397e5"
SURVEY_PIN = "e473e0b0e98e00b484f8cdf54d0f1e5d236eb8f966a437ca47344068f0a9980a"
INTAKE_PIN = "f180b64764f96ba637d90f2ecbd3f563f2133bd144721aea4e12047e0f51ee02"
PARTITION_PIN = "b2bfe54e85d154800983709d486e66333bd9dac5632a48207df31d220f0e0bd7"
NATIVE_MAP_PIN = "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"
COHERENCE_FLAGS_PIN = "815a4e3ba200c1c6aa10a9cf386186c4c3eb067c3cf361c527fef85a074f24fa"

ALPHA_T2B_PRED = 0.010
ALPHA_T2B_COMP = 0.010
ALPHA_T1 = 0.015
ALPHA_T2A = 0.015

STATE: dict = {}


def _orient(draws: np.ndarray, states: np.ndarray) -> np.ndarray:
    return np.where(draws < 0, -1, draws == states[:, None]).astype(np.int8)


def _orient_probs(p_minor: np.ndarray, states: np.ndarray) -> np.ndarray:
    return np.clip(np.where(states[:, None] == 1, p_minor, 1.0 - p_minor), ERROR_RATE, 1.0 - ERROR_RATE)


def _merge_intervals(ivs: list[tuple[int, int, int]]) -> int:
    out: list[tuple[int, int, int]] = []
    for c, s, e in sorted(ivs):
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1] = (c, out[-1][1], max(out[-1][2], e))
        else:
            out.append((c, s, e))
    return len(out)


def _select_families(ledger_path: Path, shared_cols: set[int], ledger_pin: dict) -> dict:
    check(
        file_sha256(ledger_path) == ledger_pin["sha256_gz"]
        and ledger_path.stat().st_size == ledger_pin["bytes_gz"],
        "Family ledger digest or size mismatch",
    )
    with gzip.open(ledger_path) as f:
        raw = f.read()
    check(sha256(raw).hexdigest() == ledger_pin["sha256_raw"], "Uncompressed ledger digest mismatch")
    ledger = json.loads(raw)

    # 1. Partial-map Tier 2B definitions (NOT full 100%, retaining >=1 core, >=1 A, >=1 B)
    t2b_all: dict[str, dict] = {}
    for direction in ("AB", "BA"):
        for tier in ("tier2b_clear", "coldspot_t2b"):
            for r in ledger[f"{direction}|real"][tier]:
                rid = r["id"]
                if rid in t2b_all:
                    t2b_all[rid]["both_directions"] = True
                else:
                    t2b_all[rid] = dict(r, direction=direction, both_directions=False, tier=tier)
    check(len(t2b_all) == 256, "Expected 256 union Tier 2B definitions")

    t2b_partial: dict[int, list[dict]] = defaultdict(list)
    full_count = 0
    for r in sorted(t2b_all.values(), key=lambda v: (v["chrom"], v["span_bp"], v["id"])):
        cc, ca, cb = r["core_cols"], r["ext_a_cols"], r["ext_b_cols"]
        hc = [i for i, col in enumerate(cc) if col in shared_cols]
        ha = [i for i, col in enumerate(ca) if col in shared_cols]
        hb = [i for i, col in enumerate(cb) if col in shared_cols]
        if len(hc) == len(cc) and len(ha) == len(ca) and len(hb) == len(cb):
            full_count += 1
            continue
        if len(hc) >= 1 and len(ha) >= 1 and len(hb) >= 1:
            t2b_partial[r["chrom"]].append(r)
    check(full_count == 36, f"Expected 36 full-map Tier 2B definitions, got {full_count}")

    # 2. Tier 1 exact two-way AB ∩ BA rare (<5% MAF) or mixed-polarity cores with >=3 shared TVs
    t1_primary: dict[int, list[dict]] = defaultdict(list)
    seen_t1: set[str] = set()
    for tier in ("tier1_clear", "coldspot_t1"):
        ab = {r["id"]: r for r in ledger["AB|real"][tier]}
        ba_ids = {r["id"] for r in ledger["BA|real"][tier]}
        for rid in sorted(set(ab) & ba_ids):
            if rid in seen_t1:
                continue
            r = ab[rid]
            max_maf = max(r["maf"])
            is_mixed = bool(r.get("mixed_polarity"))
            if not (max_maf < 0.05 or is_mixed):
                continue
            shared_n = sum(1 for col in r["cols"] if col in shared_cols)
            if shared_n < 3:
                continue
            seen_t1.add(rid)
            t1_primary[r["chrom"]].append(dict(r, tier=tier, max_maf=max_maf, shared_n=shared_n))

    # 3. Tier 2A exact two-way AB ∩ BA nested/flank extensions with core_shared >= 2 and ext on map
    t2a_all: dict[int, list[dict]] = defaultdict(list)
    seen_t2a: set[str] = set()
    for tier in ("tier2a_clear", "coldspot_t2a"):
        ab = {r["id"]: r for r in ledger["AB|real"][tier]}
        ba_ids = {r["id"] for r in ledger["BA|real"][tier]}
        for rid in sorted(set(ab) & ba_ids):
            if rid in seen_t2a:
                continue
            r = ab[rid]
            if r["ext_col"] not in shared_cols:
                continue
            c_shared = sum(1 for col in r["core_cols"] if col in shared_cols)
            if c_shared < 2:
                continue
            seen_t2a.add(rid)
            t2a_all[r["chrom"]].append(dict(r, tier=tier, core_shared=c_shared))

    return {
        "t2b_partial": {c: t2b_partial.get(c, []) for c in CHROMS},
        "t1_primary": {c: t1_primary.get(c, []) for c in CHROMS},
        "t2a_all": {c: t2a_all.get(c, []) for c in CHROMS},
    }


def process_chrom(chrom: int) -> dict:
    """Reconstruct frozen historical models and score Akbari + shuffled controls on one chromosome."""
    s = STATE
    t2b_defs = s["families"]["t2b_partial"][chrom]
    t1_defs = s["families"]["t1_primary"][chrom]
    t2a_defs = s["families"]["t2a_all"][chrom]
    shared_cols = s["shared_cols"]

    # Collect every unique historical marker needed on this chromosome
    needed_hist: set[int] = set()
    needed_shared: set[int] = set()
    for r in t2b_defs:
        cols = r["core_cols"] + r["ext_a_cols"] + r["ext_b_cols"]
        needed_hist.update(cols)
        needed_shared.update(c for c in cols if c in shared_cols)
    for r in t1_defs:
        needed_hist.update(r["cols"])
        needed_shared.update(c for c in r["cols"] if c in shared_cols)
    for r in t2a_defs:
        needed_hist.update(r["core_cols"])
        needed_hist.add(r["ext_col"])
        needed_shared.update(c for c in r["core_cols"] if c in shared_cols)
        needed_shared.add(r["ext_col"])

    if not needed_hist:
        return {"chrom": chrom, "t2b": [], "t1": [], "t2a": []}

    hist_cols = sorted(needed_hist)
    hist_idx = {c: i for i, c in enumerate(hist_cols)}
    sh_cols = sorted(needed_shared)
    sh_idx = {c: i for i, c in enumerate(sh_cols)}

    # Historical reference metadata + LOCO ancestry design matrices
    data = s["data"]
    ref_mks = {
        m.col: m
        for m in reference_markers(data.packed, s["reference"], data.tv[chrom], data.positions, data.regions)
        if m.maf < 0.25
    }
    minor_arr = np.array([ref_mks[c].minor_draw for c in hist_cols], dtype=np.int8)
    maf_arr = np.array([ref_mks[c].maf for c in hist_cols], dtype=np.float64)

    pcs_h, cov_h = project_pca_ridge(data.packed, s["hist_rows"], s["axes"][chrom])
    x_h = tech_design_matrix(pcs_h, s["hist_assays"], cov_h)
    first = s["first"]
    groups_val_ab, _ = build_pc_strata(pcs_h[~first], s["hist_assays"][~first], cov_h[~first])
    groups_val_ba, _ = build_pc_strata(pcs_h[first], s["hist_assays"][first], cov_h[first])

    # Unpack historical minor-polarized single draws ONCE for all needed columns
    raw_h = single_draws(unpack_dosage(data.packed, s["hist_rows"], hist_cols))
    d_h = polarize_minor_draws(raw_h, minor_arr).T  # (M_hist, N_hist)

    # Unpack Akbari test single draws ONCE for all needed shared columns + 1 matched shuffle
    pcs_ak, cov_ak = project_pca_ridge(s["ak_packed"], s["eval_rows"], s["axes"][chrom])
    check(np.isfinite(pcs_ak).all() and (cov_ak > 0).all(), f"Incomplete Akbari PCA on chr{chrom}")
    x_ak = tech_design_matrix(pcs_ak, s["eval_assay"], cov_ak)
    groups_ak, _ = build_pc_strata(pcs_ak, s["eval_assay"], cov_ak)

    raw_ak = unpack_dosage(s["ak_packed"], s["eval_rows"], sh_cols)
    check(not (raw_ak == 1).any(), f"Heterozygous capture call on chr{chrom}")
    real_ak_raw = single_draws(raw_ak).T  # (M_sh, N_ak)
    rng = np.random.default_rng(deterministic_seed(f"akbari-families|{chrom}"))
    shuf_ak_raw = shuffle_rows(rng, real_ak_raw, groups_ak)
    sh_minor = np.array([ref_mks[c].minor_draw for c in sh_cols], dtype=np.int8)
    real_ak = polarize_minor_draws(real_ak_raw.T, sh_minor).T
    shuf_ak = polarize_minor_draws(shuf_ak_raw.T, sh_minor).T

    # Cache M0 logistic ridge fits per (col, train_is_first) -> (p_val_minor, p_ak_minor, p_tr_minor)
    m0_cache: dict[tuple[int, bool], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

    def get_m0(col: int, use_first: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        key = (col, use_first)
        if key not in m0_cache:
            hi = hist_idx[col]
            mask = first if use_first else ~first
            y = d_h[hi, mask]
            seen = y >= 0
            prior = float(np.clip(maf_arr[hi], 1e-4, 0.49))
            if int(seen.sum()) < 20 or int((y == 1).sum()) < 2:
                p_tr = np.full(int(mask.sum()), prior, dtype=np.float64)
                p_val = np.full(int((~mask).sum()), prior, dtype=np.float64)
                p_ak = np.full(len(x_ak), prior, dtype=np.float64)
            else:
                a, b = fit_logistic_ridge_prior(x_h[mask][seen], y[seen].astype(float), prior)
                p_tr = predict_logistic_ridge_prior(x_h[mask], a, b, error=ERROR_RATE)
                p_val = predict_logistic_ridge_prior(x_h[~mask], a, b, error=ERROR_RATE)
                p_ak = predict_logistic_ridge_prior(x_ak, a, b, error=ERROR_RATE)
            m0_cache[key] = (p_tr, p_val, p_ak)
        return m0_cache[key]

    qc_keep = s["qc_clean_mask"]  # (4909,) bool excluding 9 Stage A test alerts
    groups_ak_clean = groups_ak[qc_keep]

    # --- Family 1: Partial-map Tier 2B branched families ---
    t2b_out = []
    for r in t2b_defs:
        cols_all = r["core_cols"] + r["ext_a_cols"] + r["ext_b_cols"]
        st_all = np.array(r["core_states"] + r["ext_a_states"] + r["ext_b_states"], dtype=np.int8)
        bp_all = r["core_bp"] + r["ext_a_bp"] + r["ext_b_bp"]
        mc, ma = len(r["core_cols"]), len(r["ext_a_cols"])
        mb = len(r["ext_b_cols"])
        use_first = r["direction"] == "AB"
        mask = first if use_first else ~first
        g_val = groups_val_ab if use_first else groups_val_ba

        h_ix = [hist_idx[c] for c in cols_all]
        maf_sub = maf_arr[h_ix]
        priors = np.clip(np.where(st_all == 1, maf_sub, 1.0 - maf_sub), 1e-4, 1.0 - 1e-4)
        o_tr = _orient(d_h[h_ix][:, mask], st_all)
        o_val = _orient(d_h[h_ix][:, ~mask], st_all)
        bg_val_m = np.array([get_m0(c, use_first)[1] for c in cols_all])
        bg_val_o = _orient_probs(bg_val_m, st_all)

        # Replay historical fit on FULL markers and verify gain matches archived survey exactly
        full_models = fit_branch_templates(o_tr, priors, mc, ma)
        full_single_cuts = blocks(bp_all, mc, paired=False)
        full_singles = [choose_single(c, cols_all, o_tr, o_val, bg_val_o) for c in full_single_cuts]
        old = score_masks(o_val, bg_val_o, full_models, full_single_cuts, full_singles, mc + ma, g_val)
        replay_err = sum(old[t]["vs_one"]["nats"] for t in ("a", "b")) - r["pooled_gain_m1"]
        check(abs(replay_err) <= 0.0001, f"Historical Tier 2B replay mismatch {r['id']}: {replay_err}")

        # Project frozen full models onto shared Akbari subset
        keep = [i for i, c in enumerate(cols_all) if c in shared_cols]
        keep_arr = np.array(keep, dtype=np.int64)
        mc_s = sum(1 for i in keep if i < mc)
        ma_s = sum(1 for i in keep if mc <= i < mc + ma)
        mb_s = sum(1 for i in keep if i >= mc + ma)
        cols_s = [cols_all[i] for i in keep]
        bp_s = [bp_all[i] for i in keep]
        st_s = st_all[keep_arr]

        sub_models = (project_model(full_models[0], keep_arr), project_model(full_models[1], keep_arr))
        plans = {k: blocks(bp_s, mc_s, paired=(k == "block")) for k in ("block", "single")}
        singles = {
            k: [choose_single(c, cols_s, o_tr[keep_arr], o_val[keep_arr], bg_val_o[keep_arr]) for c in cuts]
            for k, cuts in plans.items()
        }
        bg_ak_o = _orient_probs(np.array([get_m0(c, use_first)[2] for c in cols_s]), st_s)
        s_ix = [sh_idx[c] for c in cols_s]

        rec = {
            "id": r["id"],
            "chrom": chrom,
            "start_bp": int(r["span_bp"][0]),
            "end_bp": int(r["span_bp"][1]),
            "coldspot": bool(r["flag"]),
            "direction": r["direction"],
            "both_directions": bool(r["both_directions"]),
            "orig_counts": [mc, ma, mb],
            "shared_counts": [mc_s, ma_s, mb_s],
            "missing_snps": (mc + ma + mb) - len(keep),
            "source_gain": round(float(r["pooled_gain_m1"]), 6),
            "replay_error": round(float(replay_err), 8),
        }
        for arm, mat in (("observed", real_ak), ("shuffled", shuf_ak)):
            d_ak = _orient(mat[s_ix], st_s)
            rec[arm] = {
                k: score_masks(d_ak, bg_ak_o, sub_models, cuts, singles[k], mc_s + ma_s, groups_ak)
                for k, cuts in plans.items()
            }
            rec[arm]["competition"] = competition(d_ak, mc_s, mc_s + ma_s, groups_ak)

        # QC-clean sensitivity arm (drop 9 Stage A test alerts)
        d_clean = _orient(real_ak[s_ix][:, qc_keep], st_s)
        bg_clean = bg_ak_o[:, qc_keep]
        rec["qc_clean"] = {
            "block": score_masks(d_clean, bg_clean, sub_models, plans["block"], singles["block"], mc_s + ma_s, groups_ak_clean),
            "competition": competition(d_clean, mc_s, mc_s + ma_s, groups_ak_clean),
        }
        t2b_out.append(rec)

    # --- Family 2: Tier 1 exact two-way rare (<5% MAF) & mixed-polarity cores ---
    t1_out = []
    for r in t1_defs:
        cols_all = r["cols"]
        st_all = np.array(r["states"], dtype=np.int8)
        h_ix = [hist_idx[c] for c in cols_all]
        maf_sub = maf_arr[h_ix]
        priors = np.clip(np.where(st_all == 1, maf_sub, 1.0 - maf_sub), 1e-4, 1.0 - 1e-4)
        o_tr = _orient(d_h[h_ix][:, first], st_all)
        o_val = _orient(d_h[h_ix][:, ~first], st_all)

        keep = [i for i, c in enumerate(cols_all) if c in shared_cols]
        cols_s = [cols_all[i] for i in keep]
        st_s = st_all[keep]
        bg_val_s = _orient_probs(np.array([get_m0(c, True)[1] for c in cols_s]), st_s)
        bg_ak_s = _orient_probs(np.array([get_m0(c, True)[2] for c in cols_s]), st_s)
        fit = fit_core_transfer(o_tr, o_val, bg_val_s, priors, keep, cols_s)

        s_ix = [sh_idx[c] for c in cols_s]
        d_real = _orient(real_ak[s_ix], st_s)
        d_shuf = _orient(shuf_ak[s_ix], st_s)
        t1_out.append({
            "id": r["id"],
            "chrom": chrom,
            "start_bp": int(min(r["bp"])),
            "end_bp": int(max(r["bp"])),
            "coldspot": bool(r["flag"]),
            "max_maf": round(float(r["max_maf"]), 6),
            "mixed_polarity": bool(r.get("mixed_polarity")),
            "orig_m": len(cols_all),
            "shared_m": len(cols_s),
            "full_map": len(cols_s) == len(cols_all),
            "pi_full": round(float(fit.pi_full), 6),
            "observed": score_core_transfer(d_real, bg_ak_s, fit, groups_ak),
            "shuffled": score_core_transfer(d_shuf, bg_ak_s, fit, groups_ak),
        })

    # --- Family 3: Tier 2A exact two-way nested subclades & flanking extensions ---
    t2a_out = []
    for r in t2a_defs:
        c_cols = r["core_cols"]
        c_st = np.array(r["core_states"], dtype=np.int8)
        e_col = r["ext_col"]
        e_st = int(r["ext_state"])
        ch_ix = [hist_idx[c] for c in c_cols]
        eh_ix = hist_idx[e_col]

        c_priors = np.clip(np.where(c_st == 1, maf_arr[ch_ix], 1.0 - maf_arr[ch_ix]), 1e-4, 1.0 - 1e-4)
        oc_tr = _orient(d_h[ch_ix][:, first], c_st)
        od_tr = np.where(d_h[eh_ix, first] < 0, -1, (d_h[eh_ix, first] == e_st)).astype(np.int8)

        keep_c = [i for i, c in enumerate(c_cols) if c in shared_cols]
        c_cols_s = [c_cols[i] for i in keep_c]
        c_st_s = c_st[keep_c]
        bgc_tr_s = _orient_probs(np.array([get_m0(c, True)[0] for c in c_cols_s]), c_st_s)
        bgc_ak_s = _orient_probs(np.array([get_m0(c, True)[2] for c in c_cols_s]), c_st_s)
        p_e_ak = get_m0(e_col, True)[2]
        bgd_ak = np.clip(p_e_ak if e_st == 1 else (1.0 - p_e_ak), ERROR_RATE, 1.0 - ERROR_RATE)

        fit = fit_nested_transfer(oc_tr, od_tr, bgc_tr_s, c_priors, keep_c)
        cs_ix = [sh_idx[c] for c in c_cols_s]
        es_ix = sh_idx[e_col]
        oc_real = _orient(real_ak[cs_ix], c_st_s)
        od_real = np.where(real_ak[es_ix] < 0, -1, (real_ak[es_ix] == e_st)).astype(np.int8)
        oc_shuf = _orient(shuf_ak[cs_ix], c_st_s)
        od_shuf = np.where(shuf_ak[es_ix] < 0, -1, (shuf_ak[es_ix] == e_st)).astype(np.int8)

        t2a_out.append({
            "id": r["id"],
            "chrom": chrom,
            "ext_bp": int(r["ext_bp"]),
            "ext_maf": round(float(r["ext_maf"]), 6),
            "tag": r["tag"],
            "coldspot": bool(r["flag"]),
            "orig_core_m": len(c_cols),
            "shared_core_m": len(c_cols_s),
            "full_map": len(c_cols_s) == len(c_cols),
            "observed": score_nested_transfer(oc_real, od_real, bgc_ak_s, bgd_ak, fit, groups_ak),
            "shuffled": score_nested_transfer(oc_shuf, od_shuf, bgc_ak_s, bgd_ak, fit, groups_ak),
        })

    return {"chrom": chrom, "t2b": t2b_out, "t1": t1_out, "t2a": t2a_out}


def _apply_holm(rows: list[dict], arm: str, alpha: float, *, subkey: str | None = None, pkey: str = "p") -> int:
    if not rows:
        return 0
    targets = [r[arm][subkey] if subkey else r[arm] for r in rows]
    ps = [float(t[pkey]) for t in targets]
    adjs = holm(ps)
    passed = 0
    hkey = "holm" if pkey == "p" else f"holm_{pkey}"
    passkey = "passed" if pkey == "p" else f"passed_{pkey}"
    for t, q in zip(targets, adjs, strict=True):
        t[hkey] = float(q)
        ok = q <= alpha
        t[passkey] = bool(ok)
        passed += int(ok)
    return passed


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    check(os.environ.get("OPENBLAS_NUM_THREADS") == "1", "Set OPENBLAS_NUM_THREADS=1")
    check(2 <= args.workers <= 16, "Choose 2..16 workers")
    versions = toolkit_versions()
    check(versions == VERSIONS, f"Toolkit version mismatch: {versions}")
    verify(HERE / "AKBARI_FAMILIES_DESIGN.md", DESIGN_PIN)
    verify(HERE / "mini_y_families.json", SURVEY_PIN)
    verify(HERE / "akbari_coherence_flags.tsv", COHERENCE_FLAGS_PIN)
    verify(args.source / "checksums.tsv", INTAKE_PIN)
    for item in read_tsv(args.source / "checksums.tsv"):
        verify(args.source / "outputs" / item["file"], item["sha256"])
    verify(args.native_map, NATIVE_MAP_PIN)
    verify(args.partition, PARTITION_PIN)

    survey = json.loads((HERE / "mini_y_families.json").read_bytes())
    check(survey["inputs"] == catalog_pins(), "Catalog pin mismatch")

    args.out.mkdir(parents=True, exist_ok=False)

    # 1. Load catalog, shared map, and family selections
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    shared_cols = set(shared_tv_map(args.native_map, args.panel_dir / "markers.snp").keys())
    check(len(shared_cols) == 139195, "Expected 139,195 shared transversions")
    families = _select_families(args.ledger, shared_cols, survey["ledger"])

    # Historical 50/50 site-isolated split matching MINI_Y_FAMILIES & AKBARI_BRANCHES
    cat, fit_rep = representatives(data.cohort, args.release_dir)
    order = np.r_[cat, fit_rep]
    members = [data.cohort.members[i] for i in order]
    sites = np.array([m.site_id for m in members], dtype=object)
    assays = np.array([m.assay for m in members], dtype=object)
    bins = [horizon_index(m.mean_ce) for m in members]
    first = balanced_site_split(sites, assays, bins, seed_key="mini-y-families-split")
    check(int(first.sum()) == 4293 and set(sites[first]).isdisjoint(sites[~first]), "Historical split mismatch")
    reference = data.cohort.panel_rows[data.cohort.reference]
    axes = fit_loco_pca_suite(data.packed, data.tv, reference, list(CHROMS), n_components=10)

    # Load Akbari packed panel and exact 4,909 test reps (zero reserve access!)
    bundle_pins = {r["name"]: r for r in read_tsv(args.source / "outputs" / "bundle.tsv")}
    ak_packed, ak_roster, _ = load_packed_panel(args.capture_panel, pins=bundle_pins)
    ak_lookup = {r["genetic_id"]: i for i, r in enumerate(ak_roster)}
    capture = {"akbari4:" + r["genetic_id"]: r for r in read_tsv(args.source / "outputs" / "capture.tsv")}
    part_rows = read_tsv(args.partition)
    test_ids = sorted(r["assay"] for r in part_rows if r["role"] == "test")
    check(len(test_ids) == 4909, f"Expected 4,909 test reps, got {len(test_ids)}")
    eval_rows = np.array([ak_lookup[k] for k in test_ids], dtype=np.int64)
    eval_assay = np.array([classify_assay(capture[k]["assay"]) for k in test_ids], dtype=np.int64)

    # Stage A QC alerts among the 4,909 test reps (sensitivity arm)
    alert_ids = {r["genetic_id"] for r in read_tsv(HERE / "akbari_coherence_flags.tsv") if r["qc_tier"] == "qc_alert"}
    qc_clean_mask = np.array([k not in alert_ids for k in test_ids], dtype=bool)
    check(int((~qc_clean_mask).sum()) == 9, f"Expected 9 Stage A alerts in test reps, got {int((~qc_clean_mask).sum())}")

    STATE.clear()
    STATE.update(
        data=data,
        hist_rows=data.cohort.panel_rows[order],
        hist_assays=assays,
        reference=reference,
        axes=axes,
        first=first,
        ak_packed=ak_packed,
        eval_rows=eval_rows,
        eval_assay=eval_assay,
        qc_clean_mask=qc_clean_mask,
        shared_cols=shared_cols,
        families=families,
    )
    print(
        f"Loaded inputs in {time.monotonic() - started:.1f}s "
        f"(t2b_partial={sum(len(v) for v in families['t2b_partial'].values())}, "
        f"t1_primary={sum(len(v) for v in families['t1_primary'].values())}, "
        f"t2a={sum(len(v) for v in families['t2a_all'].values())})",
        flush=True,
    )

    with ProcessPoolExecutor(
        max_workers=args.workers,
        mp_context=multiprocessing.get_context("fork"),
    ) as pool:
        scored = dict(zip(CHROMS, pool.map(process_chrom, CHROMS), strict=True))

    serial_digests = {}
    for sc in (21, 22):
        enc_par = canonical(scored[sc])
        enc_ser = canonical(process_chrom(sc))
        check(enc_par == enc_ser, f"Worker-count determinism failed on chr{sc}")
        serial_digests[str(sc)] = sha256(enc_ser).hexdigest()
    print(f"Scored all 22 autosomes + chr21,22 serial check in {time.monotonic() - started:.1f}s", flush=True)

    t2b_rows = [r for c in CHROMS for r in scored[c]["t2b"]]
    t1_rows = [r for c in CHROMS for r in scored[c]["t1"]]
    t2a_rows = [r for c in CHROMS for r in scored[c]["t2a"]]

    # Apply pre-registered Holm FWER allocations
    for arm in ("observed", "shuffled"):
        _apply_holm(t2b_rows, arm, ALPHA_T2B_PRED, subkey="block")
        _apply_holm(t2b_rows, arm, ALPHA_T2B_COMP, subkey="competition")
        _apply_holm(t1_rows, arm, ALPHA_T1)
        _apply_holm(t1_rows, arm, ALPHA_T1, pkey="p_vs_bg")
        _apply_holm(t2a_rows, arm, ALPHA_T2A)
    _apply_holm(t2b_rows, "qc_clean", ALPHA_T2B_PRED, subkey="block")
    _apply_holm(t2b_rows, "qc_clean", ALPHA_T2B_COMP, subkey="competition")

    suspended = {
        "t2b_pred": any(r["shuffled"]["block"]["passed"] for r in t2b_rows),
        "t2b_comp": any(r["shuffled"]["competition"]["passed"] for r in t2b_rows),
        "t1_full": any(r["shuffled"]["passed"] for r in t1_rows),
        "t1_vs_bg": any(r["shuffled"]["passed_p_vs_bg"] for r in t1_rows),
        "t2a": any(r["shuffled"]["passed"] for r in t2a_rows),
    }

    # Summarize Tier 2B partial-map results
    def _t2b_stats(rows, arm="observed"):
        pred = [r for r in rows if r[arm]["block"]["passed"]]
        comp = [r for r in rows if r[arm]["competition"]["passed"]]
        both = [r for r in rows if r[arm]["block"]["passed"] and r[arm]["competition"]["passed"]]
        vs1_both = [
            r for r in rows
            if r[arm]["block"]["a"]["vs_one"]["nats"] > 0 and r[arm]["block"]["b"]["vs_one"]["nats"] > 0
        ]
        vsbg_both = [
            r for r in rows
            if r[arm]["block"]["a"]["vs_background"]["nats"] > 0 and r[arm]["block"]["b"]["vs_background"]["nats"] > 0
        ]
        vssingle_pos = [r for r in rows if r[arm]["block"]["vs_single"]["nats"] > 0]
        return {
            "tested": len(rows),
            "intervals": _merge_intervals([(r["chrom"], r["start_bp"], r["end_bp"]) for r in rows]),
            "pred_passed": len(pred),
            "pred_intervals": _merge_intervals([(r["chrom"], r["start_bp"], r["end_bp"]) for r in pred]),
            "comp_passed": len(comp),
            "comp_intervals": _merge_intervals([(r["chrom"], r["start_bp"], r["end_bp"]) for r in comp]),
            "both_passed": len(both),
            "both_intervals": _merge_intervals([(r["chrom"], r["start_bp"], r["end_bp"]) for r in both]),
            "either_passed": sum(1 for r in rows if r[arm]["block"]["passed"] or r[arm]["competition"]["passed"]),
            "either_intervals": _merge_intervals([
                (r["chrom"], r["start_bp"], r["end_bp"])
                for r in rows if r[arm]["block"]["passed"] or r[arm]["competition"]["passed"]
            ]),
            "gain_vs_one_both": len(vs1_both),
            "gain_vs_bg_both": len(vsbg_both),
            "gain_vs_single_pos": len(vssingle_pos),
        }

    # Summarize Tier 1 by MAF/polarity/coldspot slices
    def _t1_slice(sub):
        return {
            "tested": len(sub),
            "full_map": sum(1 for r in sub if r["full_map"]),
            "passed_full": sum(1 for r in sub if r["observed"]["passed"]),
            "passed_vs_bg": sum(1 for r in sub if r["observed"]["passed_p_vs_bg"]),
            "sufficient": sum(1 for r in sub if r["observed"]["sufficient"]),
            "shuf_passed_full": sum(1 for r in sub if r["shuffled"]["passed"]),
            "shuf_passed_vs_bg": sum(1 for r in sub if r["shuffled"]["passed_p_vs_bg"]),
            "intervals_passed_full": _merge_intervals([
                (r["chrom"], r["start_bp"], r["end_bp"]) for r in sub if r["observed"]["passed"]
            ]),
            "intervals_passed_vs_bg": _merge_intervals([
                (r["chrom"], r["start_bp"], r["end_bp"]) for r in sub if r["observed"]["passed_p_vs_bg"]
            ]),
        }

    t1_summary = {
        "all_primary": _t1_slice(t1_rows),
        "clear_all": _t1_slice([r for r in t1_rows if not r["coldspot"]]),
        "coldspot_all": _t1_slice([r for r in t1_rows if r["coldspot"]]),
        "rare_lt3_clear": _t1_slice([r for r in t1_rows if not r["coldspot"] and r["max_maf"] < 0.03]),
        "rare_lt3_cold": _t1_slice([r for r in t1_rows if r["coldspot"] and r["max_maf"] < 0.03]),
        "low_3to5_clear": _t1_slice([r for r in t1_rows if not r["coldspot"] and 0.03 <= r["max_maf"] < 0.05]),
        "low_3to5_cold": _t1_slice([r for r in t1_rows if r["coldspot"] and 0.03 <= r["max_maf"] < 0.05]),
        "mixed_clear": _t1_slice([r for r in t1_rows if not r["coldspot"] and r["mixed_polarity"]]),
        "mixed_cold": _t1_slice([r for r in t1_rows if r["coldspot"] and r["mixed_polarity"]]),
    }

    # Summarize Tier 2A
    def _t2a_slice(sub):
        cont = [r["observed"]["chrom_containment"] for r in sub if r["observed"]["passed"]]
        return {
            "tested": len(sub),
            "full_map": sum(1 for r in sub if r["full_map"]),
            "sufficient": sum(1 for r in sub if r["observed"]["sufficient"]),
            "passed": sum(1 for r in sub if r["observed"]["passed"]),
            "shuf_passed": sum(1 for r in sub if r["shuffled"]["passed"]),
            "median_containment_passed": round(float(np.median(cont)), 4) if cont else None,
            "strict_nested_ge80": sum(1 for r in sub if r["observed"]["passed"] and r["observed"]["chrom_containment"] >= 0.80),
            "rival_branch_candidates": sum(1 for r in sub if r["observed"]["passed"] and r["observed"]["rival_branch_candidate"]),
        }

    t2a_summary = {
        "all": _t2a_slice(t2a_rows),
        "clear": _t2a_slice([r for r in t2a_rows if not r["coldspot"]]),
        "coldspot": _t2a_slice([r for r in t2a_rows if r["coldspot"]]),
        "interior_nested": _t2a_slice([r for r in t2a_rows if r["tag"] == "interior_nested"]),
        "flanking_extension": _t2a_slice([r for r in t2a_rows if r["tag"] == "flanking_extension"]),
    }

    # Write partial-map Tier 2B TSV decision table (mirrors akbari_branches.tsv!)
    t2b_tsv = args.out / "akbari_partial_branches.tsv"
    t2b_header = [
        "id", "chrom", "start_bp", "end_bp", "coldspot",
        "orig_c", "orig_a", "orig_b", "shared_c", "shared_a", "shared_b", "missing_snps",
        "people_scored", "calls", "a_vs_one_nats", "b_vs_one_nats",
        "a_vs_background_nats", "b_vs_background_nats", "vs_best_marker_nats",
        "prediction_holm", "prediction_pass",
        "complete", "core_signal", "a_only", "b_only", "neither", "joint", "expected_joint",
        "competition_holm", "competition_pass",
        "qc_clean_pred_pass", "qc_clean_comp_pass",
        "shuffle_prediction_holm", "shuffle_competition_holm",
    ]
    with t2b_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(t2b_header)
        for r in t2b_rows:
            ob = r["observed"]["block"]
            oc = r["observed"]["competition"]
            sb = r["shuffled"]["block"]
            sc_ = r["shuffled"]["competition"]
            qb = r["qc_clean"]["block"]
            qc = r["qc_clean"]["competition"]
            w.writerow([
                r["id"], r["chrom"], r["start_bp"], r["end_bp"], int(r["coldspot"]),
                *r["orig_counts"], *r["shared_counts"], r["missing_snps"],
                ob["scored_people"], ob["a"]["calls"] + ob["b"]["calls"],
                f"{ob['a']['vs_one']['nats']:.9g}", f"{ob['b']['vs_one']['nats']:.9g}",
                f"{ob['a']['vs_background']['nats']:.9g}", f"{ob['b']['vs_background']['nats']:.9g}",
                f"{ob['vs_single']['nats']:.9g}",
                f"{ob['holm']:.9g}", int(ob["passed"]),
                oc["complete"], oc["core"], oc["a_only"], oc["b_only"], oc["neither"], oc["joint"],
                f"{oc['expected']:.9g}", f"{oc['holm']:.9g}", int(oc["passed"]),
                int(qb["passed"]), int(qc["passed"]),
                f"{sb['holm']:.9g}", f"{sc_['holm']:.9g}",
            ])

    # Archive complete compressed ledger outside Git
    ledger_gz = args.out / "akbari_families_ledger.json.gz"
    raw_ledger = canonical({"t2b_partial": t2b_rows, "t1_primary": t1_rows, "t2a": t2a_rows}) + b"\n"
    with gzip.GzipFile(ledger_gz, mode="wb", compresslevel=6, mtime=0) as gz:
        gz.write(raw_ledger)

    # Top highlights for compact JSON
    top_t2b = sorted(
        [r for r in t2b_rows if r["observed"]["block"]["passed"] or r["observed"]["competition"]["passed"]],
        key=lambda r: (
            -(int(r["observed"]["block"]["passed"]) + int(r["observed"]["competition"]["passed"])),
            min(r["observed"]["block"]["holm"], r["observed"]["competition"]["holm"]),
            r["id"],
        ),
    )
    top_rival = sorted(
        [r for r in t2a_rows if r["observed"]["passed"] and r["observed"]["rival_branch_candidate"]],
        key=lambda r: (-r["observed"]["core_without_d"], -r["observed"]["hits"], r["id"]),
    )[:30]

    summary = {
        "design_sha256": DESIGN_PIN,
        "inputs": {
            "catalog": catalog_pins(),
            "survey_sha256": SURVEY_PIN,
            "ledger": survey["ledger"],
            "intake_sha256": INTAKE_PIN,
            "partition_sha256": PARTITION_PIN,
            "native_map_sha256": NATIVE_MAP_PIN,
            "coherence_flags_sha256": COHERENCE_FLAGS_PIN,
            "capture_bundle": bundle_pins,
        },
        "versions": {
            **versions,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "cohort": {"test_reps": len(test_ids), "qc_clean_test_reps": int(qc_clean_mask.sum()), "reserve_spent": 0},
        "serial_determinism": serial_digests,
        "suspended": suspended,
        "t2b_partial": {
            "all": _t2b_stats(t2b_rows, "observed"),
            "clear": _t2b_stats([r for r in t2b_rows if not r["coldspot"]], "observed"),
            "coldspot": _t2b_stats([r for r in t2b_rows if r["coldspot"]], "observed"),
            "qc_clean_all": _t2b_stats(t2b_rows, "qc_clean"),
            "shuffled_all": _t2b_stats(t2b_rows, "shuffled"),
            "qc_clean_discordant_pred": [
                r["id"] for r in t2b_rows if r["observed"]["block"]["passed"] != r["qc_clean"]["block"]["passed"]
            ],
            "qc_clean_discordant_comp": [
                r["id"] for r in t2b_rows if r["observed"]["competition"]["passed"] != r["qc_clean"]["competition"]["passed"]
            ],
        },
        "t1_primary": t1_summary,
        "t2a": t2a_summary,
        "top_t2b_passed": [
            {
                "id": r["id"],
                "chrom": r["chrom"],
                "start_bp": r["start_bp"],
                "end_bp": r["end_bp"],
                "coldspot": r["coldspot"],
                "orig_counts": r["orig_counts"],
                "shared_counts": r["shared_counts"],
                "pred_pass": r["observed"]["block"]["passed"],
                "pred_holm": r["observed"]["block"]["holm"],
                "vs_single_nats": round(float(r["observed"]["block"]["vs_single"]["nats"]), 3),
                "comp_pass": r["observed"]["competition"]["passed"],
                "comp_holm": r["observed"]["competition"]["holm"],
                "joint": r["observed"]["competition"]["joint"],
                "expected_joint": round(float(r["observed"]["competition"]["expected"]), 2),
                "a_only": r["observed"]["competition"]["a_only"],
                "b_only": r["observed"]["competition"]["b_only"],
            }
            for r in top_t2b[:40]
        ],
        "top_t2a_rival_candidates": [
            {
                "id": r["id"],
                "chrom": r["chrom"],
                "ext_bp": r["ext_bp"],
                "ext_maf": r["ext_maf"],
                "tag": r["tag"],
                "coldspot": r["coldspot"],
                "hits": r["observed"]["hits"],
                "core_without_d": r["observed"]["core_without_d"],
                "unexplained_core_frac": r["observed"]["unexplained_core_frac"],
                "chrom_containment": r["observed"]["chrom_containment"],
                "holm": r["observed"]["holm"],
            }
            for r in top_rival
        ],
        "archive": {
            "partial_branches_tsv": {
                "bytes": t2b_tsv.stat().st_size,
                "sha256": file_sha256(t2b_tsv),
                "rows": len(t2b_rows),
            },
            "ledger_json_gz": {
                "bytes": ledger_gz.stat().st_size,
                "sha256": file_sha256(ledger_gz),
                "sha256_raw": sha256(raw_ledger).hexdigest(),
            },
        },
        "runtime_s": round(time.monotonic() - started, 2),
    }
    (args.out / "akbari_families.json").write_bytes(canonical(summary) + b"\n")
    print(
        f"Done in {summary['runtime_s']}s | T2B partial: pred={summary['t2b_partial']['all']['pred_passed']}, "
        f"comp={summary['t2b_partial']['all']['comp_passed']}, both={summary['t2b_partial']['all']['both_passed']} | "
        f"T1 primary: full={summary['t1_primary']['all_primary']['passed_full']}/{summary['t1_primary']['all_primary']['tested']}, "
        f"vs_bg={summary['t1_primary']['all_primary']['passed_vs_bg']} | "
        f"T2A: passed={summary['t2a']['all']['passed']}/{summary['t2a']['all']['tested']} | "
        f"suspended={suspended}",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("store", "release-dir", "panel-dir", "source", "native-map", "capture-panel", "partition", "ledger", "out"):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--workers", type=int, default=12)
    run(p.parse_args())
