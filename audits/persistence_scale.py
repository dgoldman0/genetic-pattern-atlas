"""Pre-registered audit: The scale at which a genetic pattern persists (Modules A, B, D).

Implements `audits/PERSISTENCE_SCALE_DESIGN.md` read-only on frozen `atlas-catalog`
(`91f503e7...`) and `genetic-networks` release `5b5f6c49...`:
- Module A: Global nested cross-constituent scale profile (`S0`..`S5`) across four
  pattern regimes (`mini_y_47`, `study73_tier1`, `local_comb_cis`, `trans_constellations`,
  `matched_null_trans`) plus multi-site kin-vs-cemetery decoupling (`S3_cross_site` vs `S4`).
- Module B: Distributed pedigree persistence vs. exact marker-level Mendelian gene-dropping
  (`Null 1` single child, `Null 2` matched disjoint held-out unrelated k-groups, `Null 3a`
  random local spouses, `Null 3b` observed recorded spouses) plus pre-unblinding 3+-gen
  reassembly power gate.
- Module D: Worked community-transition dossier for Rákóczifalva and the four-cemetery
  Carpathian contrast (`Rákóczifalva`, `Kunszállás`, `Leobersdorf`, `Mödling`), including
  review-flag sensitivity and the read-only Study 37/66 date-gap sensitivity layer.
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
import re
import time
from typing import Any

import numpy as np

from pattern_atlas import __version__, canonical_json
from pattern_atlas.adapters.discovery import (
    file_sha256,
    in_masked_region,
    read_intervals,
    read_pedigree_network,
    read_tsv,
    related_components,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, COLLECTION
from pattern_atlas.components import catalog_members
from pattern_atlas.history import Catalog, HistoryGraph
from pattern_atlas.models.baselines import fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.persistence_scale import (
    ScalePairSet,
    aggregate_weighted_cases,
    bootstrap_scale_profile,
    build_cluster_equalized_weights,
    build_sparse_scale_cache,
    chain_diploid_posteriors,
    classify_characteristic_scale,
    cluster_sufficient_stats,
    component_bootstrap_mean,
    distributed_case_metrics,
    evaluate_multigen_power_gate,
    fit_residualize_catalog,
    permute_site_labels_s4_vs_s5,
    permute_within_strata_contrast,
    sample_matched_unrelated_groups,
    simulate_mendelian_chain,
    simulate_mendelian_twocopy,
    two_copy_diploid_posteriors,
)
from pattern_atlas.models.recognition import (
    chain_target_posterior,
    fit_chain_model,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import MIN_OBS_WINDOW, single_draws
from pattern_atlas.research.cohorts import MACRO_REGIONS
from pattern_atlas.research.inputs import STORE_MANIFEST_PIN, catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns

DESIGN_FILE = Path(__file__).with_name("PERSISTENCE_SCALE_DESIGN.md")
DESIGN_SHA256 = "78ce1ed32f6402dd49e07c10d6b76678b7b453e10c0e37ace1ef594ff3997466"
PIN_HISTORY_GRAPH = "f77344056d877460301d2c17b28b0122cee5df5254a5ff83a65c8658a02c0f6f"
PIN_HIERARCHICAL_JSON = "c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168"
PIN_MINI_Y_CORES = "98c18d1c5fd50f8a57dc6a11fac9e65f142ff02ac56856d6b2549ab110c737f6"
PIN_STUDY73_TSV = "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58"
PIN_STUDY37_LEADS = "65220e00f2f3f40ff197c9dc2d5d3d8c8c5eba9a06bc577bb5c7b63f40361aa2"
PIN_STUDY37_WINDOWS = "1d1ea1bff04f488b19efaf898ebc4eea94b5a575ca73da5a68d0b26570383071"

CARPATHIAN_CORE_ID = "hpat_45081b20fea5"
AVAR_SITE_PREFIXES = {
    "Rákóczifalva": "Rákóczifalva",
    "Kunszállás": "Kunszállás",
    "Leobersdorf": "Leobersdorf",
    "Mödling": "Mödling",
}

_WORKER_CTX: dict[str, Any] = {}
_MODA_CTX: dict[str, Any] = {}


def _sanitize_json(obj: Any) -> Any:
    """Recursively convert non-finite floats (NaN/Inf) to None for strict canonical JSON."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, (np.floating,)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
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


def _site_bucket(raw: str) -> str:
    for prefix, label in AVAR_SITE_PREFIXES.items():
        if raw.startswith(prefix):
            return label
    return raw


def _holm_adjust(pvals: list[float | None]) -> list[float | None]:
    valid = [(i, float(p)) for i, p in enumerate(pvals) if p is not None and math.isfinite(p)]
    out: list[float | None] = [None] * len(pvals)
    if not valid:
        return out
    valid.sort(key=lambda kv: kv[1])
    m = len(valid)
    running = 0.0
    for rank, (idx, p) in enumerate(valid):
        adj = min(1.0, (m - rank) * p)
        running = max(running, adj)
        out[idx] = running
    return out


def _bh_adjust(pvals: list[float | None]) -> list[float | None]:
    valid = [(i, float(p)) for i, p in enumerate(pvals) if p is not None and math.isfinite(p)]
    out: list[float | None] = [None] * len(pvals)
    if not valid:
        return out
    valid.sort(key=lambda kv: kv[1], reverse=True)
    m = len(valid)
    running = 1.0
    for rev_rank, (idx, p) in enumerate(valid):
        rank = m - rev_rank
        adj = min(1.0, p * m / float(rank))
        running = min(running, adj)
        out[idx] = running
    return out


def _half_rare_posterior(
    draws: np.ndarray,
    p_ref_minor: np.ndarray,
    train_idx: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Score a disjoint half of a rare cluster or mini-Y core strictly fitted on `train_idx`."""
    m = draws.shape[1]
    obs = (draws >= 0).any(axis=1)
    if m == 1:
        # Exact single-marker coverage-unbiased pseudohaploid minor-allele indicator
        post = np.where(obs, (draws[:, 0] == 1).astype(np.float64), np.nan)
        return post.astype(np.float32), obs
    mod = fit_rare_cluster(draws[train_idx], p_ref_minor, max_k=1)
    if mod.n_states > 1:
        post = two_copy_carrier_posterior(draws, mod, mode="pseudohaploid")[:, 0]
    else:
        # Fallback if single-half EM collapses to background: mean minor fraction across observed markers
        n_obs = (draws >= 0).sum(axis=1)
        n_min = (draws == 1).sum(axis=1)
        post = np.where(n_obs > 0, n_min / np.maximum(n_obs, 1), np.nan)
    return np.where(obs, post, np.nan).astype(np.float32), obs


def _score_chrom_worker(chrom: int) -> dict[str, Any]:
    """Fit catalog-only two-copy & chain models on one chromosome and score all 13,152 people."""
    ctx = _WORKER_CTX
    packed = ctx["packed"]
    panel_rows = ctx["panel_rows"]
    cat_idx = ctx["cat_idx"]
    positions = ctx["positions"]
    bio_sld_needed: set[str] = ctx["bio_sld_needed"]
    bio_lc_needed: set[str] = ctx["bio_lc_needed"]
    bio_rare_needed: set[str] = ctx["bio_rare_needed"]
    s73_tier1_ids: set[str] = ctx["s73_tier1_ids"]
    mini_y_rows: list[dict[str, Any]] = ctx["mini_y_by_chrom"].get(chrom, [])
    gdrop_rows: np.ndarray = ctx["gdrop_rows"]
    ref_idx: np.ndarray = ctx["ref_idx"]

    n = len(panel_rows)
    sld_vid_map: dict[str, tuple[dict[str, Any], int]] = {}
    bio_sld_out: dict[str, dict[str, Any]] = {}

    # 1. short_ld windows
    for w in ctx["windows_by_chrom"][chrom]:
        cols = np.asarray(w["cols"], dtype=np.int64)
        s_bp = int(positions[int(cols[0])])
        e_bp = int(positions[int(cols[-1])])
        if in_masked_region(chrom, s_bp, e_bp):
            continue
        dr = single_draws(unpack_dosage(packed, panel_rows, cols))
        mod = fit_short_ld_two_copy(dr[cat_idx], w["seq"], w["p_ref"])
        post = two_copy_carrier_posterior(dr, mod, mode="pseudohaploid")
        obs = (dr >= 0).sum(axis=1) >= MIN_OBS_WINDOW
        obs_any = (dr >= 0).any(axis=1)
        cf = (dr >= 0).mean(axis=1).astype(np.float32)
        w_rec = {
            "vids": w["vids"],
            "model": mod,
            "draws": dr,
            "post": post,
            "obs": obs,
            "obs_any": obs_any,
            "cf": cf,
            "start_bp": s_bp,
            "end_bp": e_bp,
            "start_cm": float(w["start_cm"]),
            "end_cm": float(w["end_cm"]),
            "n_markers": int(len(cols)),
        }
        for rnk, vid in enumerate(w["vids"]):
            sld_vid_map[vid] = (w_rec, rnk)
            bio_tok = f"sld:{w['vids'][0]}:s{rnk + 1}"
            if bio_tok in bio_sld_needed:
                p_vec = np.where(obs_any, post[:, rnk], np.nan).astype(np.float32)
                dip_gd = two_copy_diploid_posteriors(dr[gdrop_rows], mod, state_idx=rnk + 1)
                bio_sld_out[bio_tok] = {
                    "pattern_id": bio_tok,
                    "chrom": chrom,
                    "tier": "short_ld",
                    "start_bp": s_bp,
                    "end_bp": e_bp,
                    "n_markers": int(len(cols)),
                    "pi_cat": float(mod.pi[rnk + 1]),
                    "p": p_vec,
                    "cf": cf,
                    "n_minor": None,
                    "gdrop": {
                        "kind": "twocopy",
                        "model": mod,
                        "state_idx": rnk + 1,
                        "diploid": dip_gd.astype(np.float32),
                        "obs_mask": (dr[gdrop_rows] >= 0),
                    },
                }

    # 2. local_combination chains (full chain + disjoint endpoint windows for Class 2!)
    lc_out: dict[str, dict[str, Any]] = {}
    lc_cis_pairs: list[dict[str, Any]] = []
    for lc in ctx["lc_by_chrom"][chrom]:
        pvs = lc["parts"]
        if len(pvs) < 2 or not all(pv in sld_vid_map for pv in pvs):
            continue
        pms, pds, tss, scs, ecs, bps, part_obs, part_posts, part_cfs = [], [], [], [], [], [], [], [], []
        n_mk = 0
        for pv in pvs:
            w_rec, rnk = sld_vid_map[pv]
            pms.append(w_rec["model"])
            pds.append(w_rec["draws"])
            tss.append(rnk + 1)
            scs.append(w_rec["start_cm"])
            ecs.append(w_rec["end_cm"])
            bps.extend([w_rec["start_bp"], w_rec["end_bp"]])
            part_obs.append(w_rec["obs"])
            part_posts.append(np.where(w_rec["obs"], w_rec["post"][:, rnk], np.nan).astype(np.float32))
            part_cfs.append(w_rec["cf"])
            n_mk += w_rec["n_markers"]
        s_bp, e_bp = min(bps), max(bps)
        if in_masked_region(chrom, s_bp, e_bp):
            continue
        gaps = [max(0.05, scs[i + 1] - ecs[i]) for i in range(len(pms) - 1)]
        ch_mod = fit_chain_model([d[cat_idx] for d in pds], pms, gaps)
        p_vec = chain_target_posterior(pds, ch_mod, tss, mode="pseudohaploid")
        obs = (np.sum(part_obs, axis=0) >= 2) & np.isfinite(p_vec)
        cf = np.mean([(d >= 0).mean(axis=1) for d in pds], axis=0).astype(np.float32)
        p_path = float(ch_mod.part_models[0].pi[tss[0]])
        for ti in range(len(pms) - 1):
            p_path *= float(ch_mod.transitions[ti][tss[ti], tss[ti + 1]])
        pid = f"lc:{lc['vid']}"
        rec: dict[str, Any] = {
            "pattern_id": pid,
            "chrom": chrom,
            "tier": "local_combination",
            "start_bp": s_bp,
            "end_bp": e_bp,
            "span_cm": float(max(ecs) - min(scs)),
            "n_markers": int(n_mk),
            "pi_cat": p_path,
            "p": np.where(obs, p_vec, np.nan).astype(np.float32),
            "cf": cf,
            "n_minor": None,
        }
        if pid in bio_lc_needed:
            gd_parts = [d[gdrop_rows] for d in pds]
            dip_gd = chain_diploid_posteriors(gd_parts, ch_mod, tss)
            rec["gdrop"] = {
                "kind": "chain",
                "model": ch_mod,
                "target_states": tuple(tss),
                "diploid": dip_gd.astype(np.float32),
                "part_obs_masks": [(d >= 0) for d in gd_parts],
            }
        lc_out[pid] = rec
        # Class 2 disjoint cis endpoints (part 0 vs part -1)
        lc_cis_pairs.append({
            "id": pid,
            "chrom": chrom,
            "start_bp": s_bp,
            "end_bp": e_bp,
            "span_cm": float(max(ecs) - min(scs)),
            "p_a": part_posts[0],
            "cf_a": part_cfs[0],
            "p_b": part_posts[-1],
            "cf_b": part_cfs[-1],
        })

    # 3. rare_pair clusters (all 3,204 haplotypes + disjoint physical halves for Study 73 Tier-1)
    rare_out: dict[str, dict[str, Any]] = {}
    s73_cis_pairs: list[dict[str, Any]] = []
    for cl in ctx["clusters_by_chrom"][chrom]:
        s_bp, e_bp = int(cl.bps[0]), int(cl.bps[-1])
        if in_masked_region(chrom, s_bp, e_bp):
            continue
        dr = polarize_minor_draws(single_draws(unpack_dosage(packed, panel_rows, cl.cols)), cl.minor_draws)
        mod = fit_rare_cluster(dr[cat_idx], cl.p_ref_minor, max_k=2)
        post = two_copy_carrier_posterior(dr, mod, mode="pseudohaploid")
        obs = (dr >= 0).any(axis=1)
        cf = (dr >= 0).mean(axis=1).astype(np.float32)
        n_minor = (dr == 1).sum(axis=1).astype(np.int16)

        # Check if any state in this cluster is Study 73 Tier-1 (m >= 3) for Class 1b disjoint halves
        has_t1 = any(f"{cl.cluster_id}:h{k_i + 1}" in s73_tier1_ids for k_i in range(mod.n_states - 1))
        half_a_p = half_b_p = half_a_cf = half_b_cf = None
        if has_t1 and len(cl.cols) >= 3:
            split = (len(cl.cols) + 1) // 2
            dr_a, dr_b = dr[:, :split], dr[:, split:]
            half_a_p, _ = _half_rare_posterior(dr_a, cl.p_ref_minor[:split], cat_idx)
            half_b_p, _ = _half_rare_posterior(dr_b, cl.p_ref_minor[split:], cat_idx)
            half_a_cf = (dr_a >= 0).mean(axis=1).astype(np.float32)
            half_b_cf = (dr_b >= 0).mean(axis=1).astype(np.float32)

        for k_i in range(mod.n_states - 1):
            pid = f"{cl.cluster_id}:h{k_i + 1}"
            p_vec = np.where(obs, post[:, k_i], np.nan).astype(np.float32)
            rec = {
                "pattern_id": pid,
                "chrom": chrom,
                "tier": "rare_pair",
                "start_bp": s_bp,
                "end_bp": e_bp,
                "span_cm": float(cl.span_cm),
                "n_markers": int(len(cl.cols)),
                "pi_cat": float(mod.pi[k_i + 1]),
                "p": p_vec,
                "cf": cf,
                "n_minor": n_minor,
            }
            if pid in bio_rare_needed or pid in s73_tier1_ids:
                dip_gd = two_copy_diploid_posteriors(dr[gdrop_rows], mod, state_idx=k_i + 1)
                rec["gdrop"] = {
                    "kind": "twocopy",
                    "model": mod,
                    "state_idx": k_i + 1,
                    "diploid": dip_gd.astype(np.float32),
                    "obs_mask": (dr[gdrop_rows] >= 0),
                }
            rare_out[pid] = rec
            if pid in s73_tier1_ids and half_a_p is not None and half_b_p is not None:
                s73_cis_pairs.append({
                    "id": pid,
                    "chrom": chrom,
                    "start_bp": s_bp,
                    "end_bp": e_bp,
                    "span_cm": float(cl.span_cm),
                    "n_markers": int(len(cl.cols)),
                    "p_a": half_a_p,
                    "cf_a": half_a_cf,
                    "p_b": half_b_p,
                    "cf_b": half_b_cf,
                })

    # 4. Class 1a: 47 admitted predictive mini-Y cores (even vs odd disjoint marker halves)
    mini_y_cis_pairs: list[dict[str, Any]] = []
    for row in mini_y_rows:
        cols = np.asarray([int(x) for x in row["cols"].split(",")], dtype=np.int64)
        state = np.asarray([int(x) for x in row["first_allele"]], dtype=np.int8)
        raw_dr = single_draws(unpack_dosage(packed, panel_rows, cols))
        dr = polarize_minor_draws(raw_dr, state)
        # Reference minor frequency estimate strictly on `reference` split
        ref_dr = dr[ref_idx]
        ref_obs = np.maximum((ref_dr >= 0).sum(axis=0), 1)
        p_ref_min = np.clip(((ref_dr == 1).sum(axis=0) + 0.5) / (ref_obs + 1.0), 1e-4, 0.49)

        idx_even = np.arange(0, len(cols), 2)
        idx_odd = np.arange(1, len(cols), 2)
        dr_a, dr_b = dr[:, idx_even], dr[:, idx_odd]
        pa, _ = _half_rare_posterior(dr_a, p_ref_min[idx_even], cat_idx)
        pb, _ = _half_rare_posterior(dr_b, p_ref_min[idx_odd], cat_idx)
        mini_y_cis_pairs.append({
            "id": row["id"],
            "chrom": chrom,
            "start_bp": int(row["start_bp"]),
            "end_bp": int(row["end_bp"]),
            "n_markers": int(len(cols)),
            "p_a": pa,
            "cf_a": (dr_a >= 0).mean(axis=1).astype(np.float32),
            "p_b": pb,
            "cf_b": (dr_b >= 0).mean(axis=1).astype(np.float32),
        })

    return {
        "chrom": chrom,
        "bio_sld": bio_sld_out,
        "lc": lc_out,
        "rare": rare_out,
        "lc_cis_pairs": lc_cis_pairs,
        "s73_cis_pairs": s73_cis_pairs,
        "mini_y_cis_pairs": mini_y_cis_pairs,
    }


def _chrom_determinism_digest(chrom_res: dict[str, Any]) -> str:
    """Canonical SHA-256 summary of all numerical outputs from one scored chromosome."""
    h = sha256()

    def _feed_arr(name: str, arr: np.ndarray | None) -> None:
        h.update(name.encode("utf-8"))
        if arr is None:
            h.update(b"NONE")
            return
        a = np.ascontiguousarray(arr)
        h.update(str(a.shape).encode("utf-8"))
        h.update(str(a.dtype).encode("utf-8"))
        h.update(a.tobytes())

    for bucket in ("bio_sld", "lc", "rare"):
        for pid in sorted(chrom_res[bucket]):
            rec = chrom_res[bucket][pid]
            _feed_arr(f"{bucket}:{pid}:p", rec["p"])
            _feed_arr(f"{bucket}:{pid}:cf", rec["cf"])
    for bucket in ("lc_cis_pairs", "s73_cis_pairs", "mini_y_cis_pairs"):
        for rec in sorted(chrom_res[bucket], key=lambda x: x["id"]):
            _feed_arr(f"{bucket}:{rec['id']}:pa", rec["p_a"])
            _feed_arr(f"{bucket}:{rec['id']}:pb", rec["p_b"])
    return h.hexdigest()


def _build_pair_sets(
    cohort,
    comp_id_by_idx: np.ndarray,
    site_by_idx: list[str],
    region_by_idx: np.ndarray,
    mean_ce_by_idx: np.ndarray,
    ped_net: dict[str, Any],
    *,
    exclude_panel: str | None = None,
    fit_only_s4_s5: bool = False,
    max_date_gap: float = 250.0,
    max_s5_neighbors: int = 32,
    seed_tag: str = "pairs-v1",
) -> dict[str, ScalePairSet]:
    """Construct disjoint held-out scale pair sets (`S1`..`S5`, `S2_pc`, `S2_fs`, `S3_same/cross`).

    Strictly excludes `catalog` individuals from every scale.
    """
    n = len(cohort.members)
    idx_by_mid = cohort.index_by_person

    eligible_fit = np.zeros(n, dtype=bool)
    eligible_s45 = np.zeros(n, dtype=bool)
    for i, m in enumerate(cohort.members):
        if exclude_panel is not None and m.primary_panel == exclude_panel:
            continue
        if m.role == "fit":
            eligible_fit[i] = True
            eligible_s45[i] = True
        elif m.role == "reference" and not fit_only_s4_s5:
            eligible_s45[i] = True

    def _pack(name: str, pairs: list[tuple[int, int]], cluster_mode: str = "comp_a") -> ScalePairSet:
        if not pairs:
            e = np.zeros(0, dtype=np.int32)
            return ScalePairSet(name, e, e, np.zeros(0, dtype=np.float64), e, e, e)
        ia = np.array([a for a, _ in pairs], dtype=np.int32)
        ib = np.array([b for _, b in pairs], dtype=np.int32)
        ca = comp_id_by_idx[ia].astype(np.int32)
        cb = comp_id_by_idx[ib].astype(np.int32)
        if cluster_mode == "comp_a":
            cids = ca
        elif cluster_mode == "site_a":
            # Map distinct site strings deterministically to integer IDs
            uniq_s = {s: k for k, s in enumerate(sorted({site_by_idx[int(x)] for x in ia}))}
            cids = np.array([uniq_s[site_by_idx[int(x)]] for x in ia], dtype=np.int32)
        elif cluster_mode == "region_a":
            cids = region_by_idx[ia].astype(np.int32)
        else:
            raise ValueError(f"Unknown cluster_mode {cluster_mode}")
        _, w = build_cluster_equalized_weights(cids, min_pairs_per_cluster=1)
        return ScalePairSet(name, ia, ib, w, cids, ca, cb)

    # S1: fit individuals (i, i)
    fit_idxs = np.flatnonzero(eligible_fit)
    s1_pairs = [(int(i), int(i)) for i in fit_idxs]

    # S2: verified PC (directed + undirected) and FS pairs strictly inside fit
    s2_pc_set: set[tuple[int, int]] = set()
    for p, c, _ in ped_net["directed_pc"]:
        if p in idx_by_mid and c in idx_by_mid:
            i, j = idx_by_mid[p], idx_by_mid[c]
            if eligible_fit[i] and eligible_fit[j]:
                s2_pc_set.add((min(i, j), max(i, j)))
    for a, b in ped_net["undirected_pc"]:
        if a in idx_by_mid and b in idx_by_mid:
            i, j = idx_by_mid[a], idx_by_mid[b]
            if eligible_fit[i] and eligible_fit[j]:
                s2_pc_set.add((min(i, j), max(i, j)))
    s2_fs_set: set[tuple[int, int]] = set()
    for a, b, _ in ped_net["full_sibs"]:
        if a in idx_by_mid and b in idx_by_mid:
            i, j = idx_by_mid[a], idx_by_mid[b]
            if eligible_fit[i] and eligible_fit[j]:
                s2_fs_set.add((min(i, j), max(i, j)))
    s2_all_set = s2_pc_set | s2_fs_set

    s2_pc_pairs = [(a, b) for u, v in sorted(s2_pc_set) for a, b in ((u, v), (v, u))]
    s2_fs_pairs = [(a, b) for u, v in sorted(s2_fs_set) for a, b in ((u, v), (v, u))]
    s2_pairs = [(a, b) for u, v in sorted(s2_all_set) for a, b in ((u, v), (v, u))]

    # S3: same conservative component in fit, excluding S2 (split into same_site vs cross_site)
    by_comp_fit: dict[int, list[int]] = defaultdict(list)
    for i in fit_idxs:
        by_comp_fit[int(comp_id_by_idx[i])].append(int(i))

    s3_pairs: list[tuple[int, int]] = []
    s3_same_site: list[tuple[int, int]] = []
    s3_cross_site: list[tuple[int, int]] = []
    for cid in sorted(by_comp_fit):
        mems = by_comp_fit[cid]
        if len(mems) < 2:
            continue
        for p1 in range(len(mems)):
            u = mems[p1]
            su = site_by_idx[u]
            for p2 in range(p1 + 1, len(mems)):
                v = mems[p2]
                if (u, v) in s2_all_set:
                    continue
                sv = site_by_idx[v]
                s3_pairs.extend([(u, v), (v, u)])
                if su and sv:
                    if su == sv:
                        s3_same_site.extend([(u, v), (v, u)])
                    else:
                        s3_cross_site.extend([(u, v), (v, u)])

    # S4: different components, same burial site, |mean_ce_u - mean_ce_v| <= max_date_gap (fit+ref only!)
    s45_idxs = np.flatnonzero(eligible_s45)
    by_site: dict[str, list[int]] = defaultdict(list)
    by_region: dict[int, list[int]] = defaultdict(list)
    for i in s45_idxs:
        ii = int(i)
        s = site_by_idx[ii]
        if s:
            by_site[s].append(ii)
            by_region[int(region_by_idx[ii])].append(ii)

    s4_pairs: list[tuple[int, int]] = []
    for site in sorted(by_site):
        mems = by_site[site]
        if len(mems) < 2:
            continue
        for p1 in range(len(mems)):
            u = mems[p1]
            cu, tu = int(comp_id_by_idx[u]), float(mean_ce_by_idx[u])
            for p2 in range(p1 + 1, len(mems)):
                v = mems[p2]
                if int(comp_id_by_idx[v]) == cu:
                    continue
                if abs(tu - float(mean_ce_by_idx[v])) <= max_date_gap:
                    s4_pairs.extend([(u, v), (v, u)])

    # S5: different components, different sites, same macro-region, |mean_ce_u - mean_ce_v| <= max_date_gap
    # Deterministic balanced cross-site neighbor sampling per individual so runtime stays O(N)
    # while preserving exact equal representation across every region, site, and component.
    rng = np.random.default_rng(deterministic_seed(f"s5-{seed_tag}-{exclude_panel}-{fit_only_s4_s5}"))
    s5_pairs: list[tuple[int, int]] = []
    for reg in sorted(by_region):
        mems = np.asarray(by_region[reg], dtype=np.int64)
        if len(mems) < 2:
            continue
        ce_r = mean_ce_by_idx[mems]
        comp_r = comp_id_by_idx[mems]
        site_r = np.array([site_by_idx[int(x)] for x in mems], dtype=object)
        for pos, u in enumerate(mems):
            ok = (
                (comp_r != comp_r[pos])
                & (site_r != site_r[pos])
                & (np.abs(ce_r - ce_r[pos]) <= max_date_gap)
            )
            cands = mems[ok]
            if len(cands) == 0:
                continue
            if len(cands) > max_s5_neighbors:
                chosen = rng.choice(cands, size=max_s5_neighbors, replace=False)
            else:
                chosen = cands
            for v in chosen:
                s5_pairs.append((int(u), int(v)))

    return {
        "S1": _pack("S1", s1_pairs, "comp_a"),
        "S2": _pack("S2", s2_pairs, "comp_a"),
        "S2_pc": _pack("S2_pc", s2_pc_pairs, "comp_a"),
        "S2_fs": _pack("S2_fs", s2_fs_pairs, "comp_a"),
        "S3": _pack("S3", s3_pairs, "comp_a"),
        "S3_same_site": _pack("S3_same_site", s3_same_site, "comp_a"),
        "S3_cross_site": _pack("S3_cross_site", s3_cross_site, "comp_a"),
        "S4": _pack("S4", s4_pairs, "site_a"),
        "S5": _pack("S5", s5_pairs, "region_a"),
    }


def _build_cis_ibd_pair_sets(
    chrom: int,
    start_bp: int,
    end_bp: int,
    ibd_by_chrom: dict[int, list[tuple[int, int, int, int]]],
    sc_arrays: tuple[np.ndarray, np.ndarray, np.ndarray, dict[tuple[int, int], int]],
    eligible_fit: np.ndarray,
) -> tuple[ScalePairSet, ScalePairSet]:
    """Partition same-component `fit` pairs at one `cis` locus into IBD-overlapping vs non-IBD."""
    sc_a, sc_b, sc_ca, sc_pos = sc_arrays
    m_sc = len(sc_a)
    if m_sc == 0:
        e = np.zeros(0, dtype=np.int32)
        empty = ScalePairSet("empty", e, e, np.zeros(0, dtype=np.float64), e, e, e)
        return empty, empty

    ibd_mask = np.zeros(m_sc, dtype=bool)
    for a, b, s_bp, e_bp in ibd_by_chrom.get(chrom, ()):
        if s_bp <= end_bp and e_bp >= start_bp:
            if eligible_fit[a] and eligible_fit[b]:
                key = (min(a, b), max(a, b))
                pos = sc_pos.get(key)
                if pos is not None:
                    ibd_mask[pos] = True

    def _pack_mask(name: str, mask: np.ndarray) -> ScalePairSet:
        if not mask.any():
            e = np.zeros(0, dtype=np.int32)
            return ScalePairSet(name, e, e, np.zeros(0, dtype=np.float64), e, e, e)
        ua, ub, uc = sc_a[mask], sc_b[mask], sc_ca[mask]
        ia = np.concatenate([ua, ub])
        ib = np.concatenate([ub, ua])
        ca = np.concatenate([uc, uc])
        _, w = build_cluster_equalized_weights(ca)
        return ScalePairSet(name, ia, ib, w, ca, ca, ca)

    return _pack_mask("S0_ibd", ibd_mask), _pack_mask("S0_non_ibd", ~ibd_mask)


def _cis_chunk_worker(chunk_indices: list[int]) -> dict[str, Any]:
    """Score one fixed deterministic chunk of `cis` items in parallel (fork read-only context)."""
    ctx = _MODA_CTX
    items = ctx["items"]
    z_a_mat = ctx["z_a_mat"]
    z_b_mat = ctx["z_b_mat"]
    pair_sets = ctx["pair_sets"]
    sparse_cache = ctx["sparse_cache"]
    ibd_by_chrom = ctx["ibd_by_chrom"]
    sc_arrays = ctx["sc_arrays"]
    eligible_fit = ctx["eligible_fit"]
    n_comps = ctx["n_comps"]
    use_pair_uniform = ctx["use_pair_uniform"]

    scale_names = ("S0_self", "S0_ibd", "S0_non_ibd", "S2", "S3", "S3_cross_site", "S4", "S5")
    acc_cross = {s: [np.zeros(n_comps), np.zeros(n_comps), np.zeros(n_comps)] for s in scale_names}
    acc_same = {s: [np.zeros(n_comps), np.zeros(n_comps), np.zeros(n_comps)] for s in scale_names}
    n_used = {s: 0 for s in scale_names}
    ibd_diffs: list[float] = []

    for idx in chunk_indices:
        it = items[idx]
        z_ab = np.column_stack([z_a_mat[:, idx], z_b_mat[:, idx]])
        ps_ibd, ps_non = _build_cis_ibd_pair_sets(
            it["chrom"], it["start_bp"], it["end_bp"],
            ibd_by_chrom, sc_arrays, eligible_fit,
        )
        local_sets = {
            "S0_self": (pair_sets["S1"], sparse_cache["S1"]),
            "S0_ibd": (ps_ibd, None),
            "S0_non_ibd": (ps_non, None),
            "S2": (pair_sets["S2"], sparse_cache["S2"]),
            "S3": (pair_sets["S3"], sparse_cache["S3"]),
            "S3_cross_site": (pair_sets["S3_cross_site"], sparse_cache["S3_cross_site"]),
            "S4": (pair_sets["S4"], sparse_cache["S4"]),
            "S5": (pair_sets["S5"], sparse_cache["S5"]),
        }
        r_ibd = r_non = math.nan
        for s_name, (ps, sp_pre) in local_sets.items():
            c_xy, c_xx, c_yy, n_act = cluster_sufficient_stats(
                z_ab, [(0, 1), (1, 0)], ps, n_comps,
                use_pair_uniform=use_pair_uniform, precomputed_sparse=sp_pre,
            )
            if n_act >= 2:
                acc_cross[s_name][0] += c_xy
                acc_cross[s_name][1] += c_xx
                acc_cross[s_name][2] += c_yy
                n_used[s_name] += 1
                if s_name == "S0_ibd":
                    den = math.sqrt(max(float(c_xx.sum()), 0.0) * max(float(c_yy.sum()), 0.0))
                    r_ibd = float(c_xy.sum() / den) if den > 1e-10 else math.nan
                elif s_name == "S0_non_ibd":
                    den = math.sqrt(max(float(c_xx.sum()), 0.0) * max(float(c_yy.sum()), 0.0))
                    r_non = float(c_xy.sum() / den) if den > 1e-10 else math.nan
            s_xy, s_xx, s_yy, n_act_s = cluster_sufficient_stats(
                z_ab, [(0, 0), (1, 1)], ps, n_comps,
                use_pair_uniform=use_pair_uniform, precomputed_sparse=sp_pre,
            )
            if n_act_s >= 2:
                acc_same[s_name][0] += s_xy
                acc_same[s_name][1] += s_xx
                acc_same[s_name][2] += s_yy
        if math.isfinite(r_ibd) and math.isfinite(r_non):
            ibd_diffs.append(r_ibd - r_non)
    return {"acc_cross": acc_cross, "acc_same": acc_same, "n_used": n_used, "ibd_diffs": ibd_diffs}


def _perm_target_worker(task: tuple[str, str, list[int]]) -> tuple[str, str, dict[str, Any]]:
    """Run within-stratum permutations for one `(mode_label, pattern_id)` in parallel."""
    mode_label, pat_id, cols = task
    ctx = _MODA_CTX
    z_tr = ctx["z_tr_by_mode"][mode_label]
    psets = ctx["psets"]
    site_era = ctx["site_era"]
    reg_era = ctx["reg_era"]
    h_idx = ctx["h_idx"]
    comp_h = ctx["comp_h"]
    site_h = ctx["site_h"]
    ce_h = ctx["ce_h"]
    n_nodes = ctx["n_nodes"]
    n_perm = ctx["n_perm"]

    xp = [(a, b) for a in cols for b in cols if a != b]
    p_s2_s4 = permute_within_strata_contrast(
        z_tr, xp, psets["S2"], psets["S4"], site_era, np.arange(n_nodes, dtype=np.int64),
        n_perm=n_perm, seed_key=f"perm-s2s4-{mode_label}-{pat_id}",
    )
    p_s3_s4 = permute_within_strata_contrast(
        z_tr, xp, psets["S3"], psets["S4"], site_era, np.arange(n_nodes, dtype=np.int64),
        n_perm=n_perm, seed_key=f"perm-s3s4-{mode_label}-{pat_id}",
    )
    p_s4_s5 = permute_site_labels_s4_vs_s5(
        z_tr[h_idx], xp, comp_h, site_h, reg_era[h_idx], ce_h,
        n_perm=n_perm, seed_key=f"perm-s4s5-{mode_label}-{pat_id}",
    )
    return mode_label, pat_id, {
        "S2_vs_S4_within_site_era": p_s2_s4,
        "S3_vs_S4_within_site_era": p_s3_s4,
        "S4_vs_S5_site_label_perm": p_s4_s5,
    }


def _evaluate_cis_class(
    class_name: str,
    items: list[dict[str, Any]],
    z_a_mat: np.ndarray,
    z_b_mat: np.ndarray,
    pair_sets: dict[str, ScalePairSet],
    sparse_cache: dict[str, Any],
    ibd_by_chrom: dict[int, list[tuple[int, int, int, int]]],
    sc_arrays: tuple[np.ndarray, np.ndarray, np.ndarray, dict[tuple[int, int], int]],
    eligible_fit: np.ndarray,
    n_comps: int,
    *,
    n_boot: int = 1000,
    use_pair_uniform: bool = False,
    workers: int = 1,
    seed_tag: str = "cis",
) -> dict[str, Any]:
    """Aggregate exact cluster-level sufficient stats across all items of a `cis` anchor class."""
    scale_names = ("S0_self", "S0_ibd", "S0_non_ibd", "S2", "S3", "S3_cross_site", "S4", "S5")
    acc_cross = {s: [np.zeros(n_comps), np.zeros(n_comps), np.zeros(n_comps)] for s in scale_names}
    acc_same = {s: [np.zeros(n_comps), np.zeros(n_comps), np.zeros(n_comps)] for s in scale_names}
    n_used = {s: 0 for s in scale_names}
    per_item_ibd_diff: list[float] = []

    # Fixed chunk size (64) summed in deterministic order ensures worker-count-invariant results
    chunk_size = 64
    chunks = [list(range(i, min(len(items), i + chunk_size))) for i in range(0, len(items), chunk_size)]
    _MODA_CTX.clear()
    _MODA_CTX.update({
        "items": items,
        "z_a_mat": z_a_mat,
        "z_b_mat": z_b_mat,
        "pair_sets": pair_sets,
        "sparse_cache": sparse_cache,
        "ibd_by_chrom": ibd_by_chrom,
        "sc_arrays": sc_arrays,
        "eligible_fit": eligible_fit,
        "n_comps": n_comps,
        "use_pair_uniform": use_pair_uniform,
    })
    if workers > 1 and len(chunks) > 1:
        mp_ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=min(workers, len(chunks)), mp_context=mp_ctx) as ex:
            chunk_results = list(ex.map(_cis_chunk_worker, chunks))
    else:
        chunk_results = [_cis_chunk_worker(ch) for ch in chunks]

    for ch_res in chunk_results:
        for s_name in scale_names:
            acc_cross[s_name][0] += ch_res["acc_cross"][s_name][0]
            acc_cross[s_name][1] += ch_res["acc_cross"][s_name][1]
            acc_cross[s_name][2] += ch_res["acc_cross"][s_name][2]
            acc_same[s_name][0] += ch_res["acc_same"][s_name][0]
            acc_same[s_name][1] += ch_res["acc_same"][s_name][1]
            acc_same[s_name][2] += ch_res["acc_same"][s_name][2]
            n_used[s_name] += ch_res["n_used"][s_name]
        per_item_ibd_diff.extend(ch_res["ibd_diffs"])

    cross_stats = {}
    same_stats = {}
    for s_name in scale_names:
        cnt = max(n_used[s_name], 1)
        cx, cxx, cyy = acc_cross[s_name][0] / cnt, acc_cross[s_name][1] / cnt, acc_cross[s_name][2] / cnt
        sx, sxx, syy = acc_same[s_name][0] / cnt, acc_same[s_name][1] / cnt, acc_same[s_name][2] / cnt
        cross_stats[s_name] = (cx, cxx, cyy, int(((cxx > 0) | (cyy > 0)).sum()))
        same_stats[s_name] = (sx, sxx, syy, int(((sxx > 0) | (syy > 0)).sum()))

    contrasts = [
        ("S0_ibd", "S0_non_ibd"),
        ("S0_self", "S2"),
        ("S0_ibd", "S4"),
        ("S2", "S3"),
        ("S2", "S4"),
        ("S3", "S4"),
        ("S3_cross_site", "S4"),
        ("S4", "S5"),
    ]
    boot_cross = bootstrap_scale_profile(cross_stats, contrasts, n_boot=n_boot, seed_key=f"{seed_tag}-{class_name}-x")
    boot_same = bootstrap_scale_profile(same_stats, contrasts, n_boot=n_boot, seed_key=f"{seed_tag}-{class_name}-s")
    scale_call = classify_characteristic_scale(boot_cross, is_cis=True, alpha=0.01, min_clusters=5)
    return {
        "class_name": class_name,
        "n_patterns": len(items),
        "n_patterns_scored_by_scale": n_used,
        "n_ibd_paired_patterns": len(per_item_ibd_diff),
        "frac_ibd_gt_non_ibd": float(np.mean([d > 0 for d in per_item_ibd_diff])) if per_item_ibd_diff else None,
        "cross": boot_cross,
        "same": boot_same,
        "scale_call": scale_call,
    }


def _evaluate_trans_pattern(
    pat_id: str,
    member_cols: list[int],
    z_mat: np.ndarray,
    pair_sets: dict[str, ScalePairSet],
    sparse_cache: dict[str, Any],
    n_comps: int,
    *,
    n_boot: int = 1000,
    use_pair_uniform: bool = False,
    seed_tag: str = "trans",
) -> tuple[dict[str, Any], dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, int]], dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, int]]]:
    """Evaluate one multi-chromosome `trans` pattern across `S1`..`S5` + sub-scales."""
    scale_names = ("S1", "S2", "S2_pc", "S2_fs", "S3", "S3_same_site", "S3_cross_site", "S4", "S5")
    cross_pairs = [(a, b) for a in member_cols for b in member_cols if a != b]
    same_pairs = [(a, a) for a in member_cols]

    cross_stats = {
        s: cluster_sufficient_stats(
            z_mat, cross_pairs, pair_sets[s], n_comps,
            use_pair_uniform=use_pair_uniform, precomputed_sparse=sparse_cache[s],
        )
        for s in scale_names
    }
    same_stats = {
        s: cluster_sufficient_stats(
            z_mat, same_pairs, pair_sets[s], n_comps,
            use_pair_uniform=use_pair_uniform, precomputed_sparse=sparse_cache[s],
        )
        for s in scale_names
    }
    contrasts = [
        ("S1", "S2"),
        ("S1", "S4"),
        ("S2", "S3"),
        ("S2", "S4"),
        ("S3", "S4"),
        ("S3_cross_site", "S4"),
        ("S4", "S3_cross_site"),
        ("S4", "S5"),
    ]
    boot_cross = bootstrap_scale_profile(cross_stats, contrasts, n_boot=n_boot, seed_key=f"{seed_tag}-{pat_id}-x")
    boot_same = bootstrap_scale_profile(same_stats, contrasts, n_boot=n_boot, seed_key=f"{seed_tag}-{pat_id}-s")
    call = classify_characteristic_scale(boot_cross, is_cis=False, alpha=0.01, min_clusters=5)
    res = {
        "pattern_id": pat_id,
        "n_constituents": len(member_cols),
        "cross": boot_cross,
        "same": boot_same,
        "scale_call": call,
    }
    return res, cross_stats, same_stats


def _pool_trans_stats(
    pool_name: str,
    stat_list: list[tuple[dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, int]], dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, int]]]],
    n_comps: int,
    *,
    n_boot: int = 1000,
    seed_tag: str = "trans-pool",
) -> dict[str, Any]:
    """Pool cluster sufficient statistics evenly across a set of multi-chromosome patterns."""
    scale_names = ("S1", "S2", "S2_pc", "S2_fs", "S3", "S3_same_site", "S3_cross_site", "S4", "S5")
    acc_x = {s: [np.zeros(n_comps), np.zeros(n_comps), np.zeros(n_comps)] for s in scale_names}
    acc_s = {s: [np.zeros(n_comps), np.zeros(n_comps), np.zeros(n_comps)] for s in scale_names}
    n_used = {s: 0 for s in scale_names}
    for cx_map, sx_map in stat_list:
        for s in scale_names:
            cxy, cxx, cyy, na = cx_map[s]
            if na >= 2:
                acc_x[s][0] += cxy
                acc_x[s][1] += cxx
                acc_x[s][2] += cyy
                n_used[s] += 1
            sxy, sxx, syy, nas = sx_map[s]
            if nas >= 2:
                acc_s[s][0] += sxy
                acc_s[s][1] += sxx
                acc_s[s][2] += syy

    pooled_x, pooled_s = {}, {}
    for s in scale_names:
        cnt = max(n_used[s], 1)
        px, pxx, pyy = acc_x[s][0] / cnt, acc_x[s][1] / cnt, acc_x[s][2] / cnt
        sx, sxx, syy = acc_s[s][0] / cnt, acc_s[s][1] / cnt, acc_s[s][2] / cnt
        pooled_x[s] = (px, pxx, pyy, int(((pxx > 0) | (pyy > 0)).sum()))
        pooled_s[s] = (sx, sxx, syy, int(((sxx > 0) | (syy > 0)).sum()))

    contrasts = [
        ("S1", "S2"),
        ("S1", "S4"),
        ("S2", "S3"),
        ("S2", "S4"),
        ("S3", "S4"),
        ("S3_cross_site", "S4"),
        ("S4", "S3_cross_site"),
        ("S4", "S5"),
    ]
    boot_x = bootstrap_scale_profile(pooled_x, contrasts, n_boot=n_boot, seed_key=f"{seed_tag}-{pool_name}-x")
    boot_s = bootstrap_scale_profile(pooled_s, contrasts, n_boot=n_boot, seed_key=f"{seed_tag}-{pool_name}-s")
    call = classify_characteristic_scale(boot_x, is_cis=False, alpha=0.01, min_clusters=5)
    return {
        "pool_name": pool_name,
        "n_patterns": len(stat_list),
        "n_patterns_by_scale": n_used,
        "cross": boot_x,
        "same": boot_s,
        "scale_call": call,
    }


def _build_matched_null_constellations(
    target_patterns: list[dict[str, Any]],
    all_pat_meta: dict[str, dict[str, Any]],
    z_adj_by_pid: dict[str, np.ndarray],
    cat_cc_mask: np.ndarray,
    *,
    n_nulls_per_pat: int = 5,
    seed_key: str = "class4-null",
) -> list[dict[str, Any]]:
    """Construct deterministic Class 4 matched null constellations strictly on `catalog`."""
    rng = np.random.default_rng(deterministic_seed(seed_key))
    # Index candidate pool by (tier, chrom)
    by_tier: dict[str, list[tuple[str, int, float]]] = defaultdict(list)
    for pid, meta in sorted(all_pat_meta.items()):
        if pid in z_adj_by_pid:
            by_tier[meta["tier"]].append((pid, int(meta["chrom"]), float(meta["pi_cat"])))

    def _cat_corr(pid_a: str, pid_b: str) -> float:
        za = z_adj_by_pid[pid_a][cat_cc_mask]
        zb = z_adj_by_pid[pid_b][cat_cc_mask]
        ok = np.isfinite(za) & np.isfinite(zb)
        if int(ok.sum()) < 30:
            return 0.0
        xa, xb = za[ok], zb[ok]
        den = math.sqrt(max(float(np.dot(xa, xa)), 0.0) * max(float(np.dot(xb, xb)), 0.0))
        return float(np.dot(xa, xb) / den) if den > 1e-10 else 0.0

    out: list[dict[str, Any]] = []
    for pat in target_patterns:
        excl_set = set(pat["members"])
        for rep in range(n_nulls_per_pat):
            chosen: list[str] = []
            used_chroms: set[int] = set()
            for m_pid in pat["members"]:
                if m_pid not in all_pat_meta:
                    continue
                m_meta = all_pat_meta[m_pid]
                tier = m_meta["tier"]
                pi_t = float(m_meta["pi_cat"])
                cands = [
                    (pid, ch, abs(pi_c - pi_t))
                    for pid, ch, pi_c in by_tier.get(tier, ())
                    if pid not in excl_set and pid not in chosen and ch not in used_chroms
                ]
                if not cands:
                    # Fallback to local_combination if short_ld pool is small
                    cands = [
                        (pid, ch, abs(pi_c - pi_t))
                        for pid, ch, pi_c in by_tier.get("local_combination", ())
                        if pid not in excl_set and pid not in chosen and ch not in used_chroms
                    ]
                if not cands:
                    continue
                cands.sort(key=lambda x: (x[2], x[0]))
                # Select from prevalence-matched band (<= 0.02 diff, or top 25 closest)
                band = [x for x in cands if x[2] <= 0.02]
                if len(band) < 10:
                    band = cands[:25]
                order = rng.permutation(len(band))
                picked = None
                for oi in order:
                    cand_pid, cand_ch, _ = band[int(oi)]
                    if all(abs(_cat_corr(cand_pid, prev)) < 0.05 for prev in chosen):
                        picked = (cand_pid, cand_ch)
                        break
                if picked is None:
                    picked = (band[int(order[0])][0], band[int(order[0])][1])
                chosen.append(picked[0])
                used_chroms.add(picked[1])
            if len(chosen) >= 4:
                out.append({
                    "pattern_id": f"null_{pat['pattern_id']}_r{rep + 1}",
                    "source_pattern_id": pat["pattern_id"],
                    "members": chosen,
                })
    return out


def _run_module_b(
    cohort,
    pat_records: dict[str, dict[str, Any]],
    z_adj_by_pid: dict[str, np.ndarray],
    target_patterns: list[dict[str, Any]],
    null_patterns: list[dict[str, Any]],
    ped_net: dict[str, Any],
    comp_id_by_idx: np.ndarray,
    site_by_idx: list[str],
    mean_ce_by_idx: np.ndarray,
    match_features: np.ndarray,
    gdrop_pos_by_idx: dict[int, int],
    *,
    n_rep: int = 1000,
    exclude_panel: str | None = None,
    only_site_prefix: str | None = None,
    clean_review_only: bool = False,
    seed_tag: str = "modb",
) -> dict[str, Any]:
    """Module B: Distributed persistence vs Null 1, Null 2, Null 3a, Null 3b + 3+-gen power gate."""
    idx_by_mid = cohort.index_by_person
    n = len(cohort.members)

    # Identify strictly held-out (`fit`) parents & directed children
    children_of: dict[int, list[int]] = defaultdict(list)
    parents_of: dict[int, list[int]] = defaultdict(list)
    for p_mid, c_mid, _ in ped_net["directed_pc"]:
        if p_mid not in idx_by_mid or c_mid not in idx_by_mid:
            continue
        pi, ci = idx_by_mid[p_mid], idx_by_mid[c_mid]
        mp, mc = cohort.members[pi], cohort.members[ci]
        if mp.role != "fit" or mc.role != "fit":
            continue
        if exclude_panel is not None and (mp.primary_panel == exclude_panel or mc.primary_panel == exclude_panel):
            continue
        if only_site_prefix is not None and not site_by_idx[pi].startswith(only_site_prefix):
            continue
        if clean_review_only:
            if (mp.registry.get("review") or "none") != "none" or (mc.registry.get("review") or "none") != "none":
                continue
        children_of[pi].append(ci)
        parents_of[ci].append(pi)
    for k in children_of:
        children_of[k] = sorted(set(children_of[k]))
    for k in parents_of:
        parents_of[k] = sorted(set(parents_of[k]))

    multi_child_parents = sorted(p for p, cs in children_of.items() if len(cs) >= 2)

    # Held-out (`fit` + `reference`, NEVER `catalog`) comparator pools indexed by site and panel
    held_by_site: dict[str, list[int]] = defaultdict(list)
    held_by_panel: dict[str, list[int]] = defaultdict(list)
    for i, m in enumerate(cohort.members):
        if m.role not in ("fit", "reference"):
            continue
        if clean_review_only and (m.registry.get("review") or "none") != "none":
            continue
        if site_by_idx[i]:
            held_by_site[site_by_idx[i]].append(i)
        held_by_panel[m.primary_panel].append(i)

    def _carrier_flag(pid: str, rows: np.ndarray) -> np.ndarray:
        rec = pat_records[pid]
        p = rec["p"][rows]
        fl = np.isfinite(p) & (p >= 0.80)
        if rec["n_minor"] is not None:
            fl = fl | (np.isfinite(p) & (rec["n_minor"][rows] >= 2))
        return fl

    def _local_q_estimate(pid: str, site: str, panel: str, excl_comp: int) -> float:
        """Estimate local chromosome frequency `q = 1 - sqrt(1 - carrier_rate)` on disjoint held-out peers."""
        rec = pat_records[pid]
        cands = [x for x in held_by_site.get(site, ()) if int(comp_id_by_idx[x]) != excl_comp]
        if len(cands) < 10:
            cands = [x for x in held_by_panel.get(panel, ()) if int(comp_id_by_idx[x]) != excl_comp]
        if not cands:
            return float(np.clip(rec["pi_cat"], 1e-4, 0.50))
        p_vals = rec["p"][np.asarray(cands, dtype=np.int64)]
        fin = p_vals[np.isfinite(p_vals)]
        if len(fin) < 5:
            return float(np.clip(rec["pi_cat"], 1e-4, 0.50))
        carry_rate = float(np.clip(fin.mean(), 1e-4, 0.99))
        return float(np.clip(1.0 - math.sqrt(max(1.0 - carry_rate, 1e-6)), 1e-4, 0.85))

    def _eval_pattern_set(pat_list: list[dict[str, Any]], label: str, run_gdrop: bool) -> dict[str, Any]:
        cases: list[dict[str, Any]] = []
        n_site_matched = 0
        n_panel_fallback = 0
        n_couple_cases = 0

        # Precompute matched unrelated draws per parent once across patterns
        parent_null2: dict[int, tuple[np.ndarray, str]] = {}
        for p_idx in multi_child_parents:
            kids = children_of[p_idx]
            k = len(kids)
            p_comp = int(comp_id_by_idx[p_idx])
            p_site = site_by_idx[p_idx]
            p_panel = cohort.members[p_idx].primary_panel
            p_ce = float(mean_ce_by_idx[p_idx])

            pool_site = [
                x for x in held_by_site.get(p_site, ())
                if int(comp_id_by_idx[x]) != p_comp and abs(float(mean_ce_by_idx[x]) - p_ce) <= 250.0
            ]
            if len(pool_site) >= k:
                src = "site"
                pool = np.asarray(pool_site, dtype=np.int64)
            else:
                pool_panel = [
                    x for x in held_by_panel.get(p_panel, ())
                    if int(comp_id_by_idx[x]) != p_comp and abs(float(mean_ce_by_idx[x]) - p_ce) <= 250.0
                ]
                if len(pool_panel) < k:
                    pool_panel = [x for x in held_by_panel.get(p_panel, ()) if int(comp_id_by_idx[x]) != p_comp]
                src = "panel_fallback"
                pool = np.asarray(pool_panel, dtype=np.int64)
            draws = sample_matched_unrelated_groups(
                kids, pool, match_features, n_rep=n_rep, seed_key=f"{seed_tag}-{label}-n2-{p_idx}",
            )
            parent_null2[p_idx] = (draws, src)

        # Cache exact marker-level gene-dropping per (mode, parent_idx, constituent_id)
        # so shared constituents across overlapping biographies are simulated once.
        gdrop_cache: dict[tuple[str, int, str], tuple[np.ndarray, np.ndarray]] = {}

        def _get_gdrop(
            mode_tag: str,
            p_idx: int,
            m_pid: str,
            kids: list[int],
            co_parents: list[int],
            p_site: str,
            p_panel: str,
            p_comp: int,
        ) -> tuple[np.ndarray, np.ndarray]:
            key = (mode_tag, p_idx, m_pid)
            cached = gdrop_cache.get(key)
            if cached is not None:
                return cached
            gd = pat_records[m_pid]["gdrop"]
            sub_nodes = [p_idx] + kids
            gd_idx = [gdrop_pos_by_idx[x] for x in sub_nodes]
            edges_a = [(1 + ci, 0, -1) for ci in range(len(kids))]
            q_loc = _local_q_estimate(m_pid, p_site, p_panel, p_comp)
            fp = gd["diploid"][gd_idx].astype(np.float64)
            sp_obs_map = None
            if mode_tag == "3b":
                sp_obs_map = {
                    1 + ci: gd["diploid"][gdrop_pos_by_idx[co_parents[ci]]].astype(np.float64)
                    for ci in range(len(kids))
                }
            if gd["kind"] == "twocopy":
                masks = gd["obs_mask"][gd_idx]
                pa, ma = simulate_mendelian_twocopy(
                    fp, q_loc, edges_a, masks, gd["model"], gd["state_idx"],
                    observed_spouse_probs=sp_obs_map,
                    n_rep=n_rep, seed_key=f"{seed_tag}-{mode_tag}-{p_idx}-{m_pid}",
                )
                is_rare = pat_records[m_pid]["tier"] == "rare_pair"
                fa = (np.isfinite(pa) & (pa >= 0.80)) | (is_rare & (ma >= 2))
            else:
                pmasks = [pm[gd_idx] for pm in gd["part_obs_masks"]]
                pa = simulate_mendelian_chain(
                    fp, q_loc, edges_a, pmasks, gd["model"], gd["target_states"],
                    observed_spouse_probs=sp_obs_map,
                    n_rep=n_rep, seed_key=f"{seed_tag}-{mode_tag}-{p_idx}-{m_pid}",
                )
                fa = np.isfinite(pa) & (pa >= 0.80)
            gdrop_cache[key] = (pa, fa)
            return pa, fa

        # Arrays of shape (n_cases,) for obs and (n_rep, n_cases) for null replicates
        obs_s_single, obs_s_union, obs_delta, obs_spec, obs_spec_s, obs_spec_adj = [], [], [], [], [], []
        n2_s_union_mat, n2_spec_mat, n2_spec_adj_mat = [], [], []
        n3a_s_single_mat, n3a_s_union_mat, n3a_spec_mat, n3a_spec_s_mat = [], [], [], []
        n3b_case_indices: list[int] = []
        n3b_s_single_mat, n3b_s_union_mat, n3b_spec_mat, n3b_spec_s_mat = [], [], [], []
        case_comps: list[int] = []

        for pat in pat_list:
            mems = [m for m in pat["members"] if m in pat_records]
            if len(mems) < 4:
                continue
            p_mat_all = np.column_stack([pat_records[m]["p"] for m in mems])
            fl_mat_all = np.column_stack([_carrier_flag(m, np.arange(n, dtype=np.int64)) for m in mems])
            exc_mat_all = np.column_stack([z_adj_by_pid[m] for m in mems])

            for p_idx in multi_child_parents:
                carried = fl_mat_all[p_idx]
                n_car = int(carried.sum())
                n_non = int((~carried).sum())
                if n_car < 2 or n_non < 2:
                    continue
                kids = children_of[p_idx]
                k_arr = np.asarray(kids, dtype=np.int64)
                p_comp = int(comp_id_by_idx[p_idx])
                p_site = site_by_idx[p_idx]
                p_panel = cohort.members[p_idx].primary_panel

                obs_m = distributed_case_metrics(
                    p_mat_all[k_arr], fl_mat_all[k_arr], carried, exc_mat_all[k_arr],
                )
                case_idx = len(cases)
                case_comps.append(p_comp)
                obs_s_single.append(obs_m["s_single"])
                obs_s_union.append(obs_m["s_union"])
                obs_delta.append(obs_m["delta_dist"])
                obs_spec.append(obs_m["spec_raw"])
                obs_spec_s.append(obs_m["spec_single"])
                obs_spec_adj.append(obs_m["spec_adj"])

                # Null 2: matched unrelated k-groups
                n2_draws, n2_src = parent_null2[p_idx]
                if n2_src == "site":
                    n_site_matched += 1
                else:
                    n_panel_fallback += 1
                if len(n2_draws) == n_rep:
                    u_n2 = np.empty(n_rep, dtype=np.float64)
                    sp_n2 = np.empty(n_rep, dtype=np.float64)
                    spa_n2 = np.empty(n_rep, dtype=np.float64)
                    for r in range(n_rep):
                        rr = n2_draws[r]
                        mm = distributed_case_metrics(
                            p_mat_all[rr], fl_mat_all[rr], carried, exc_mat_all[rr],
                        )
                        u_n2[r] = mm["s_union"]
                        sp_n2[r] = mm["spec_raw"]
                        spa_n2[r] = mm["spec_adj"]
                else:
                    u_n2 = np.full(n_rep, np.nan)
                    sp_n2 = np.full(n_rep, np.nan)
                    spa_n2 = np.full(n_rep, np.nan)
                n2_s_union_mat.append(u_n2)
                n2_spec_mat.append(sp_n2)
                n2_spec_adj_mat.append(spa_n2)

                # Null 3a & 3b: exact marker-level Mendelian gene-dropping
                n3a_ss_mean = n3a_su_mean = n3a_sp_mean = None
                n3b_su_mean = n3b_sp_mean = None
                has_obs_spouse = False
                if run_gdrop and all("gdrop" in pat_records[m] for m in mems):
                    # Check if every child has a second recorded parent (Null 3b eligible!)
                    co_parents = []
                    for c_idx in kids:
                        others = [x for x in parents_of[c_idx] if x != p_idx]
                        co_parents.append(others[0] if others else -1)
                    has_obs_spouse = all(cp >= 0 for cp in co_parents)

                    sim_p_3a = np.empty((n_rep, len(kids), len(mems)), dtype=np.float32)
                    sim_f_3a = np.empty((n_rep, len(kids), len(mems)), dtype=bool)
                    sim_p_3b = np.empty((n_rep, len(kids), len(mems)), dtype=np.float32) if has_obs_spouse else None
                    sim_f_3b = np.empty((n_rep, len(kids), len(mems)), dtype=bool) if has_obs_spouse else None

                    for mi, m_pid in enumerate(mems):
                        pa, fa = _get_gdrop("3a", p_idx, m_pid, kids, co_parents, p_site, p_panel, p_comp)
                        sim_p_3a[:, :, mi] = pa
                        sim_f_3a[:, :, mi] = fa
                        if has_obs_spouse and sim_p_3b is not None and sim_f_3b is not None:
                            pb, fb = _get_gdrop("3b", p_idx, m_pid, kids, co_parents, p_site, p_panel, p_comp)
                            sim_p_3b[:, :, mi] = pb
                            sim_f_3b[:, :, mi] = fb

                    ss_3a = np.empty(n_rep, dtype=np.float64)
                    su_3a = np.empty(n_rep, dtype=np.float64)
                    sp_3a = np.empty(n_rep, dtype=np.float64)
                    sps_3a = np.empty(n_rep, dtype=np.float64)
                    for r in range(n_rep):
                        mm = distributed_case_metrics(sim_p_3a[r], sim_f_3a[r], carried)
                        ss_3a[r] = mm["s_single"]
                        su_3a[r] = mm["s_union"]
                        sp_3a[r] = mm["spec_raw"]
                        sps_3a[r] = mm["spec_single"]
                    n3a_s_single_mat.append(ss_3a)
                    n3a_s_union_mat.append(su_3a)
                    n3a_spec_mat.append(sp_3a)
                    n3a_spec_s_mat.append(sps_3a)
                    n3a_ss_mean = float(ss_3a[np.isfinite(ss_3a)].mean()) if np.isfinite(ss_3a).any() else None
                    n3a_su_mean = float(su_3a[np.isfinite(su_3a)].mean()) if np.isfinite(su_3a).any() else None
                    n3a_sp_mean = float(sp_3a[np.isfinite(sp_3a)].mean()) if np.isfinite(sp_3a).any() else None

                    if has_obs_spouse and sim_p_3b is not None and sim_f_3b is not None:
                        n_couple_cases += 1
                        n3b_case_indices.append(case_idx)
                        ss_3b = np.empty(n_rep, dtype=np.float64)
                        su_3b = np.empty(n_rep, dtype=np.float64)
                        sp_3b = np.empty(n_rep, dtype=np.float64)
                        sps_3b = np.empty(n_rep, dtype=np.float64)
                        for r in range(n_rep):
                            mm = distributed_case_metrics(sim_p_3b[r], sim_f_3b[r], carried)
                            ss_3b[r] = mm["s_single"]
                            su_3b[r] = mm["s_union"]
                            sp_3b[r] = mm["spec_raw"]
                            sps_3b[r] = mm["spec_single"]
                        n3b_s_single_mat.append(ss_3b)
                        n3b_s_union_mat.append(su_3b)
                        n3b_spec_mat.append(sp_3b)
                        n3b_spec_s_mat.append(sps_3b)
                        n3b_su_mean = float(su_3b[np.isfinite(su_3b)].mean()) if np.isfinite(su_3b).any() else None
                        n3b_sp_mean = float(sp_3b[np.isfinite(sp_3b)].mean()) if np.isfinite(sp_3b).any() else None

                cases.append({
                    "parent_id": cohort.members[p_idx].master_id,
                    "site": p_site,
                    "panel": p_panel,
                    "comp_id": p_comp,
                    "pattern_id": pat["pattern_id"],
                    "n_children": len(kids),
                    "children": [cohort.members[x].master_id for x in kids],
                    "n_carried": n_car,
                    "carried_chroms": [pat_records[mems[i]]["chrom"] for i in range(len(mems)) if carried[i]],
                    "s_single": obs_m["s_single"],
                    "s_union": obs_m["s_union"],
                    "delta_dist": obs_m["delta_dist"],
                    "spec_raw": obs_m["spec_raw"],
                    "spec_single": obs_m["spec_single"],
                    "spec_adj": obs_m["spec_adj"],
                    "null2_src": n2_src,
                    "null2_s_union_mean": float(u_n2[np.isfinite(u_n2)].mean()) if np.isfinite(u_n2).any() else None,
                    "null2_spec_mean": float(sp_n2[np.isfinite(sp_n2)].mean()) if np.isfinite(sp_n2).any() else None,
                    "null3a_s_single_mean": n3a_ss_mean,
                    "null3a_s_union_mean": n3a_su_mean,
                    "null3a_spec_mean": n3a_sp_mean,
                    "has_obs_spouse": has_obs_spouse,
                    "null3b_s_union_mean": n3b_su_mean,
                    "null3b_spec_mean": n3b_sp_mean,
                })

        n_cases = len(cases)
        if n_cases == 0:
            return {"label": label, "n_cases": 0, "n_components": 0, "cases": []}

        c_arr = np.asarray(case_comps, dtype=np.int64)
        arr_ss = np.asarray(obs_s_single, dtype=np.float64)
        arr_su = np.asarray(obs_s_union, dtype=np.float64)
        arr_dd = np.asarray(obs_delta, dtype=np.float64)
        arr_sp = np.asarray(obs_spec, dtype=np.float64)
        arr_sps = np.asarray(obs_spec_s, dtype=np.float64)
        arr_spa = np.asarray(obs_spec_adj, dtype=np.float64)

        def _summarize_against_null(
            obs_vec: np.ndarray,
            null_mat_list: list[np.ndarray],
            sub_comps: np.ndarray,
            eq: bool,
        ) -> dict[str, Any]:
            if not null_mat_list:
                return {"obs": None, "null_mean": None, "p_gt": None, "p_two_sided": None}
            null_mat = np.column_stack(null_mat_list)  # (n_rep, n_sub)
            obs_val = aggregate_weighted_cases(obs_vec, sub_comps, equalize_components=eq)
            null_vals = np.array(
                [aggregate_weighted_cases(null_mat[r], sub_comps, equalize_components=eq) for r in range(null_mat.shape[0])],
                dtype=np.float64,
            )
            fin = null_vals[np.isfinite(null_vals)]
            if not math.isfinite(obs_val) or len(fin) == 0:
                return {"obs": None, "null_mean": None, "p_gt": None, "p_two_sided": None}
            p_gt = float((int((fin >= obs_val - 1e-12).sum()) + 1) / (len(fin) + 1))
            p_lt = float((int((fin <= obs_val + 1e-12).sum()) + 1) / (len(fin) + 1))
            return {
                "obs": float(obs_val),
                "null_mean": float(fin.mean()),
                "null_ci95": [float(np.percentile(fin, 2.5)), float(np.percentile(fin, 97.5))],
                "diff": float(obs_val - fin.mean()),
                "p_gt": p_gt,
                "p_two_sided": float(min(1.0, 2.0 * min(p_gt, p_lt))),
            }

        summary = {}
        for mode_name, eq in (("component_equalized", True), ("unweighted", False)):
            res_m: dict[str, Any] = {
                "s_single": component_bootstrap_mean(arr_ss, c_arr, equalize_components=eq, n_boot=n_rep, seed_key=f"{seed_tag}-{label}-ss-{eq}"),
                "s_union": component_bootstrap_mean(arr_su, c_arr, equalize_components=eq, n_boot=n_rep, seed_key=f"{seed_tag}-{label}-su-{eq}"),
                "delta_dist": component_bootstrap_mean(arr_dd, c_arr, equalize_components=eq, n_boot=n_rep, seed_key=f"{seed_tag}-{label}-dd-{eq}"),
                "spec_raw": component_bootstrap_mean(arr_sp, c_arr, equalize_components=eq, n_boot=n_rep, seed_key=f"{seed_tag}-{label}-sp-{eq}"),
                "spec_single": component_bootstrap_mean(arr_sps, c_arr, equalize_components=eq, n_boot=n_rep, seed_key=f"{seed_tag}-{label}-sps-{eq}"),
                "spec_adj": component_bootstrap_mean(arr_spa, c_arr, equalize_components=eq, n_boot=n_rep, seed_key=f"{seed_tag}-{label}-spa-{eq}"),
                "vs_null2_s_union": _summarize_against_null(arr_su, n2_s_union_mat, c_arr, eq),
                "vs_null2_spec_raw": _summarize_against_null(arr_sp, n2_spec_mat, c_arr, eq),
                "vs_null2_spec_adj": _summarize_against_null(arr_spa, n2_spec_adj_mat, c_arr, eq),
            }
            if n3a_spec_mat:
                res_m["vs_null3a_s_single"] = _summarize_against_null(arr_ss, n3a_s_single_mat, c_arr, eq)
                res_m["vs_null3a_s_union"] = _summarize_against_null(arr_su, n3a_s_union_mat, c_arr, eq)
                res_m["vs_null3a_spec_raw"] = _summarize_against_null(arr_sp, n3a_spec_mat, c_arr, eq)
                res_m["vs_null3a_spec_single"] = _summarize_against_null(arr_sps, n3a_spec_s_mat, c_arr, eq)
            if n3b_case_indices:
                idx3b = np.asarray(n3b_case_indices, dtype=np.int64)
                c3b = c_arr[idx3b]
                res_m["n_couple_cases"] = int(len(idx3b))
                res_m["n_couple_components"] = int(len(np.unique(c3b)))
                res_m["vs_null3a_on_couples_spec_raw"] = _summarize_against_null(arr_sp[idx3b], [n3a_spec_mat[i] for i in idx3b], c3b, eq)
                res_m["vs_null3a_on_couples_s_single"] = _summarize_against_null(arr_ss[idx3b], [n3a_s_single_mat[i] for i in idx3b], c3b, eq)
                res_m["vs_null3b_s_single"] = _summarize_against_null(arr_ss[idx3b], n3b_s_single_mat, c3b, eq)
                res_m["vs_null3b_s_union"] = _summarize_against_null(arr_su[idx3b], n3b_s_union_mat, c3b, eq)
                res_m["vs_null3b_spec_raw"] = _summarize_against_null(arr_sp[idx3b], n3b_spec_mat, c3b, eq)
                res_m["vs_null3b_spec_single"] = _summarize_against_null(arr_sps[idx3b], n3b_spec_s_mat, c3b, eq)
            summary[mode_name] = res_m

        return {
            "label": label,
            "n_cases": int(n_cases),
            "n_unique_parents": int(len({c["parent_id"] for c in cases})),
            "n_components": int(len(np.unique(c_arr))),
            "n_site_matched_null2": int(n_site_matched),
            "n_panel_fallback_null2": int(n_panel_fallback),
            "n_couple_cases": int(n_couple_cases),
            "raw_counts": {
                "single_child_ge2_sum": float(arr_ss.sum()),
                "sibship_union_ge2_count": int(arr_su.sum()),
                "cases_gained_by_union": int(((arr_su >= 1.0) & (arr_ss < 1.0)).sum()),
            },
            "summary": summary,
            "cases": cases if len(cases) <= 200 else cases[:50],
        }

    # Evaluate primary target patterns (active wired biographies + Carpathian core) and Class 4 nulls
    primary_res = _eval_pattern_set(target_patterns, "active_biographies", run_gdrop=True)
    null_res = _eval_pattern_set(null_patterns, "matched_null_trans", run_gdrop=False)

    # Pre-unblinding power gate & descriptive 3+-generation chains (G0 -> G1 -> G2)
    chains3: list[tuple[int, int, int, int]] = []
    for p_idx, cs in sorted(children_of.items()):
        for c_idx in cs:
            for gc_idx in children_of.get(c_idx, ()):
                chains3.append((int(comp_id_by_idx[p_idx]), p_idx, c_idx, gc_idx))

    g0_counts: list[int] = []
    chain_g0_records: list[tuple[int, int, int, int, str, int, int, int, bool]] = []
    # Collect G0 carrier counts strictly from G0 first (for pre-unblinding power gate)
    for pat in target_patterns:
        mems = [m for m in pat["members"] if m in pat_records]
        if len(mems) < 4:
            continue
        fl_mat = np.column_stack([_carrier_flag(m, np.arange(n, dtype=np.int64)) for m in mems])
        for comp_id, g0, g1, g2 in chains3:
            car0 = fl_mat[g0]
            m0 = int(car0.sum())
            if m0 >= 2:
                g0_counts.append(m0)
                h1 = int(fl_mat[g1, car0].sum())
                h2 = int(fl_mat[g2, car0].sum())
                # Distributed G2 recovery across all G2 grandchildren of G0 via this G1 or any G1
                reasm = (h1 < 2) and (h2 >= 2)
                chain_g0_records.append((comp_id, g0, g1, g2, pat["pattern_id"], m0, h1, h2, reasm))

    # Empirical detection probability calibrated strictly from Study 74 (~0.32) & mean local q from catalog
    mean_q_target = float(np.mean([
        pat_records[m]["pi_cat"]
        for pat in target_patterns
        for m in pat["members"]
        if m in pat_records
    ])) if target_patterns else 0.08
    power_gate = evaluate_multigen_power_gate(
        chains3, g0_counts, p_detect_per_copy=0.32, local_q=max(0.01, min(0.40, mean_q_target)),
        odds_multipliers=(2.0, 3.0), n_trials=n_rep, alpha=0.05, seed_key=f"{seed_tag}-power-gate",
    )

    # Descriptive 3-generation trajectory ledger (always labeled descriptive if power_gate fails!)
    n_c3_cases = len(chain_g0_records)
    n_g1_stay = sum(1 for r in chain_g0_records if r[6] >= 2)
    n_g1_drop = sum(1 for r in chain_g0_records if r[6] < 2)
    n_g2_stay = sum(1 for r in chain_g0_records if r[7] >= 2)
    n_g2_reasm = sum(1 for r in chain_g0_records if r[8])
    n_g2_survivor = sum(1 for r in chain_g0_records if r[6] < 2 and r[7] == 1)

    return {
        "n_multi_child_parents": len(multi_child_parents),
        "n_children_of_multi_parents": sum(len(children_of[p]) for p in multi_child_parents),
        "active_biographies": primary_res,
        "matched_null_trans": null_res,
        "multigen_3gen": {
            "status": "confirmatory" if power_gate["passed_80pct"] else "underpowered_descriptive_only",
            "power_gate": power_gate,
            "n_chains3_total": len(chains3),
            "n_unique_components": len({r[0] for r in chain_g0_records}),
            "n_qualifying_g0_ge2_cases": n_c3_cases,
            "g1_ge2_count": n_g1_stay,
            "g1_lt2_count": n_g1_drop,
            "g2_ge2_count": n_g2_stay,
            "g2_reassembly_g1lt2_g2ge2_count": n_g2_reasm,
            "g2_single_constituent_survivor_after_g1_drop": n_g2_survivor,
        },
    }


def _run_module_d(
    cohort,
    pat_records: dict[str, dict[str, Any]],
    z_raw_by_pid: dict[str, np.ndarray],
    z_adj_by_pid: dict[str, np.ndarray],
    mini_y_rows: list[dict[str, Any]],
    carpathian_target_patterns: list[dict[str, Any]],
    ped_net: dict[str, Any],
    comp_id_by_idx: np.ndarray,
    site_by_idx: list[str],
    mean_ce_by_idx: np.ndarray,
    match_features: np.ndarray,
    gdrop_pos_by_idx: dict[int, int],
    n_comps: int,
    *,
    study37_leads_path: Path | None,
    study37_windows_path: Path | None,
    n_rep: int = 1000,
) -> dict[str, Any]:
    """Module D: Carpathian 4-cemetery contrast, Rákóczifalva dossier, & Study 37/66 sensitivity."""
    idx_by_mid = cohort.index_by_person
    n = len(cohort.members)

    # D1. Carpathian 4-cemetery contrast (Rákóczifalva, Kunszállás, Leobersdorf, Mödling)
    avar_contrast: dict[str, Any] = {}
    carp_patterns = [p for p in carpathian_target_patterns if p["pattern_id"] in ("hpat_685c92bd9ef3", CARPATHIAN_CORE_ID)]
    for site_label in ("Rákóczifalva", "Kunszállás", "Leobersdorf", "Mödling"):
        s_rows = [i for i in range(n) if site_by_idx[i].startswith(site_label)]
        fit_rows = [i for i in s_rows if cohort.members[i].role == "fit"]
        cat_rows = [i for i in s_rows if cohort.members[i].role == "catalog"]
        ref_rows = [i for i in s_rows if cohort.members[i].role == "reference"]
        held_rows = fit_rows + ref_rows

        site_pat_stats: dict[str, Any] = {}
        for pat in carp_patterns:
            mems = [m for m in pat["members"] if m in pat_records]
            if len(mems) < 2:
                continue
            fl = np.column_stack([
                (np.isfinite(pat_records[m]["p"][held_rows]) & (pat_records[m]["p"][held_rows] >= 0.80))
                | ((pat_records[m]["n_minor"][held_rows] >= 2) if pat_records[m]["n_minor"] is not None else False)
                for m in mems
            ]) if held_rows else np.zeros((0, len(mems)), dtype=bool)
            cnts = fl.sum(axis=1) if len(held_rows) else np.zeros(0, dtype=np.int64)
            # Compute within-site S1, S2, S3, S4 cross-constituent correlation strictly on held-out
            z_sub_raw = np.column_stack([z_raw_by_pid[m] for m in mems])
            z_sub_adj = np.column_stack([z_adj_by_pid[m] for m in mems])
            cross_pairs = [(a, b) for a in range(len(mems)) for b in range(len(mems)) if a != b]

            s1_p = [(i, i) for i in fit_rows]
            # Build S2, S3, S4 restricted strictly to this cemetery
            fit_set = set(fit_rows)
            s2_edges = set()
            for p, c, _ in ped_net["directed_pc"]:
                if p in idx_by_mid and c in idx_by_mid:
                    u, v = idx_by_mid[p], idx_by_mid[c]
                    if u in fit_set and v in fit_set:
                        s2_edges.add((min(u, v), max(u, v)))
            for a, b, _ in ped_net["full_sibs"]:
                if a in idx_by_mid and b in idx_by_mid:
                    u, v = idx_by_mid[a], idx_by_mid[b]
                    if u in fit_set and v in fit_set:
                        s2_edges.add((min(u, v), max(u, v)))
            s2_p = [(x, y) for u, v in sorted(s2_edges) for x, y in ((u, v), (v, u))]
            s3_p, s4_p = [], []
            for p1 in range(len(held_rows)):
                u = held_rows[p1]
                for p2 in range(p1 + 1, len(held_rows)):
                    v = held_rows[p2]
                    if int(comp_id_by_idx[u]) == int(comp_id_by_idx[v]):
                        if u in fit_set and v in fit_set and (min(u, v), max(u, v)) not in s2_edges:
                            s3_p.extend([(u, v), (v, u)])
                    elif abs(float(mean_ce_by_idx[u]) - float(mean_ce_by_idx[v])) <= 250.0:
                        s4_p.extend([(u, v), (v, u)])

            def _site_r(zm: np.ndarray, plist: list[tuple[int, int]]) -> float | None:
                if len(plist) < 2:
                    return None
                ia = np.array([a for a, _ in plist], dtype=np.int32)
                ib = np.array([b for _, b in plist], dtype=np.int32)
                ca = comp_id_by_idx[ia].astype(np.int32)
                cb = comp_id_by_idx[ib].astype(np.int32)
                _, w = build_cluster_equalized_weights(ca)
                ps = ScalePairSet("site", ia, ib, w, ca, ca, cb)
                sxy, sxx, syy, nact = cluster_sufficient_stats(zm, cross_pairs, ps, n_comps)
                den = math.sqrt(max(float(sxx.sum()), 0.0) * max(float(syy.sum()), 0.0))
                if den < 1e-10 or nact < 2:
                    return None
                return float(np.clip(float(sxy.sum()) / den, -1.0, 1.0))

            site_pat_stats[pat["pattern_id"]] = {
                "n_held": len(held_rows),
                "n_ge2_held": int((cnts >= 2).sum()),
                "n_ge4_held": int((cnts >= 4).sum()),
                "max_chroms_held": int(cnts.max()) if len(cnts) else 0,
                "r_cross_raw": {
                    "S1": _site_r(z_sub_raw, s1_p),
                    "S2": _site_r(z_sub_raw, s2_p),
                    "S3": _site_r(z_sub_raw, s3_p),
                    "S4": _site_r(z_sub_raw, s4_p),
                },
                "r_cross_adj": {
                    "S1": _site_r(z_sub_adj, s1_p),
                    "S2": _site_r(z_sub_adj, s2_p),
                    "S3": _site_r(z_sub_adj, s3_p),
                    "S4": _site_r(z_sub_adj, s4_p),
                },
            }

        avar_contrast[site_label] = {
            "n_total_atlas": len(s_rows),
            "n_fit": len(fit_rows),
            "n_catalog": len(cat_rows),
            "n_reference": len(ref_rows),
            "n_distinct_held_components": len({int(comp_id_by_idx[i]) for i in held_rows}),
            "patterns": site_pat_stats,
        }

    # D2. Rákóczifalva worked dossier: all records vs review=="none" sensitivity + early/late chronology
    rkf_modb_all = _run_module_b(
        cohort, pat_records, z_adj_by_pid, carpathian_target_patterns, [],
        ped_net, comp_id_by_idx, site_by_idx, mean_ce_by_idx, match_features, gdrop_pos_by_idx,
        n_rep=n_rep, only_site_prefix="Rákóczifalva", clean_review_only=False, seed_tag="modd-rkf-all",
    )
    rkf_modb_clean = _run_module_b(
        cohort, pat_records, z_adj_by_pid, carpathian_target_patterns, [],
        ped_net, comp_id_by_idx, site_by_idx, mean_ce_by_idx, match_features, gdrop_pos_by_idx,
        n_rep=n_rep, only_site_prefix="Rákóczifalva", clean_review_only=True, seed_tag="modd-rkf-clean",
    )

    # Early (<= 650 CE / pre-transition) vs Late (> 650 CE) Rákóczifalva held-out breakdown
    rkf_all_rows = [i for i in range(n) if site_by_idx[i].startswith("Rákóczifalva")]
    rkf_early_held = [i for i in rkf_all_rows if cohort.members[i].role in ("fit", "reference") and mean_ce_by_idx[i] <= 650.0]
    rkf_late_held = [i for i in rkf_all_rows if cohort.members[i].role in ("fit", "reference") and mean_ce_by_idx[i] > 650.0]
    rkf_pre_avar = [i for i in rkf_all_rows if cohort.members[i].role in ("fit", "reference") and mean_ce_by_idx[i] < 550.0]
    rkf_transition: dict[str, Any] = {
        "counts_held_out": {
            "pre_550_ce": len(rkf_pre_avar),
            "early_le_650_ce": len(rkf_early_held),
            "late_gt_650_ce": len(rkf_late_held),
        },
        "patterns": {},
    }
    for pat in carp_patterns:
        mems = [m for m in pat["members"] if m in pat_records]
        if not mems:
            continue
        def _period_summary(rows: list[int]) -> dict[str, Any]:
            if not rows:
                return {"n": 0, "n_ge2": 0, "mean_constituents": 0.0, "n_comps_ge2": 0}
            fl = np.column_stack([
                (np.isfinite(pat_records[m]["p"][rows]) & (pat_records[m]["p"][rows] >= 0.80))
                | ((pat_records[m]["n_minor"][rows] >= 2) if pat_records[m]["n_minor"] is not None else False)
                for m in mems
            ])
            cnt = fl.sum(axis=1)
            ge2_rows = [rows[k] for k in range(len(rows)) if cnt[k] >= 2]
            return {
                "n": len(rows),
                "n_ge2": len(ge2_rows),
                "mean_constituents": float(cnt.mean()),
                "n_comps_ge2": len({int(comp_id_by_idx[r]) for r in ge2_rows}),
            }
        rkf_transition["patterns"][pat["pattern_id"]] = {
            "pre_550_ce": _period_summary(rkf_pre_avar),
            "early_le_650_ce": _period_summary(rkf_early_held),
            "late_gt_650_ce": _period_summary(rkf_late_held),
        }

    # D3. Read-only Study 37 / Study 66 date-gap sensitivity check (without modifying any upstream release!)
    study37_sensitivity: dict[str, Any] = {"available": False}
    if study37_leads_path and study37_windows_path and study37_leads_path.is_file() and study37_windows_path.is_file():
        if file_sha256(study37_leads_path) != PIN_STUDY37_LEADS:
            raise ValueError("Study 37 main_leads.tsv digest mismatch")
        if file_sha256(study37_windows_path) != PIN_STUDY37_WINDOWS:
            raise ValueError("Study 37 main_windows.tsv digest mismatch")
        leads = read_tsv(study37_leads_path)
        wins = read_tsv(study37_windows_path)
        win_by_pair = {
            tuple(sorted((w["a"], w["b"]))): w
            for w in wins if w.get("pair_role") == "focal"
        }
        panel_mean_ce_by_mid = ped_net["panel_mean_ce_by_mid"]
        dir_pc_undir = {tuple(sorted((p, c))) for p, c, _ in ped_net["directed_pc"]}

        def _repro(row: dict[str, str]) -> bool:
            vf = row.get("priority_votes_fwd", "")
            vr = row.get("priority_votes_rev", "")
            return vf == vr and vf not in ("", "NA", "-") and int(vf) >= 11

        def _half_width(date_str: str) -> float:
            m = re.search(r"(\d+)\s*-\s*(\d+)", date_str or "")
            return abs(int(m.group(2)) - int(m.group(1))) / 2.0 if m else 0.0

        def _dates_overlap_corrected(ma: str, mb: str, date_a: str, date_b: str) -> bool:
            ca, cb = panel_mean_ce_by_mid.get(ma), panel_mean_ce_by_mid.get(mb)
            if ca is None or cb is None:
                return False
            hwa, hwb = _half_width(date_a), _half_width(date_b)
            return max(ca - hwa, cb - hwb) <= min(ca + hwa, cb + hwb)

        orig_rkf_exported: list[tuple[str, str]] = []
        newly_qualifying: list[dict[str, Any]] = []
        for row in leads:
            if row.get("pair_role") != "focal":
                continue
            if not ("kóczifalva" in row.get("site_a", "") and "kóczifalva" in row.get("site_b", "")):
                continue
            pk = tuple(sorted((row["a"], row["b"])))
            if pk not in win_by_pair:
                continue
            w = win_by_pair[pk]
            genetic_ok = (
                int(row["trigger"]) == 1
                and int(row["joint"]) == 1
                and _repro(row)
                and float(w["all_observed"]) < float(w["all_expected"])
                and float(w["tv_observed"]) < float(w["tv_expected"])
                and int(w["both_alleles_excess"]) == 1
            )
            if not genetic_ok:
                continue
            if int(row["date_gap_yr"]) == 0:
                orig_rkf_exported.append(pk)
            elif _dates_overlap_corrected(row["a"], row["b"], row.get("date_a", ""), row.get("date_b", "")):
                chrom_w = int(w["window"].split(":")[0])
                s_bp, e_bp = int(w["start_bp"]), int(w["end_bp"])
                in_atlas = (pk[0] in idx_by_mid) and (pk[1] in idx_by_mid)
                crosses_comp = (
                    in_atlas and int(comp_id_by_idx[idx_by_mid[pk[0]]]) != int(comp_id_by_idx[idx_by_mid[pk[1]]])
                )
                newly_qualifying.append({
                    "a": pk[0],
                    "b": pk[1],
                    "chrom": chrom_w,
                    "start_bp": s_bp,
                    "end_bp": e_bp,
                    "orig_date_gap_yr": int(row["date_gap_yr"]),
                    "in_atlas": in_atlas,
                    "roles": [cohort.members[idx_by_mid[pk[0]]].role, cohort.members[idx_by_mid[pk[1]]].role] if in_atlas else None,
                    "is_known_directed_pc": pk in dir_pc_undir,
                    "connects_distinct_frozen_components": crosses_comp,
                    "priority_votes": int(row["priority_votes_fwd"]),
                })

        # Check exact catalog pattern & mini-Y overlaps with RKC021-RKC039 chr3 interval (and all newly qualifying)
        rkc_bridge = [x for x in newly_qualifying if {x["a"], x["b"]} == {"RKC021", "RKC039"}]
        bridge_overlaps: list[dict[str, Any]] = []
        if rkc_bridge:
            br = rkc_bridge[0]
            b_ch, b_s, b_e = br["chrom"], br["start_bp"], br["end_bp"]
            ia, ib = idx_by_mid.get("RKC021"), idx_by_mid.get("RKC039")
            # Catalog rare_pair & local_combination overlaps
            for pid, rec in sorted(pat_records.items()):
                if rec["chrom"] == b_ch and rec["start_bp"] <= b_e and rec["end_bp"] >= b_s:
                    pa = float(rec["p"][ia]) if (ia is not None and np.isfinite(rec["p"][ia])) else None
                    pb = float(rec["p"][ib]) if (ib is not None and np.isfinite(rec["p"][ib])) else None
                    bridge_overlaps.append({
                        "pattern_id": pid,
                        "tier": rec["tier"],
                        "start_bp": int(rec["start_bp"]),
                        "end_bp": int(rec["end_bp"]),
                        "p_RKC021": pa,
                        "p_RKC039": pb,
                    })
            for mr in mini_y_rows:
                if int(mr["chrom"]) == b_ch and int(mr["start_bp"]) <= b_e and int(mr["end_bp"]) >= b_s:
                    bridge_overlaps.append({
                        "pattern_id": mr["id"],
                        "tier": "mini_y_core",
                        "start_bp": int(mr["start_bp"]),
                        "end_bp": int(mr["end_bp"]),
                    })

        study37_sensitivity = {
            "available": True,
            "reproduced_orig_rkf_exported_pairs": len(orig_rkf_exported),
            "newly_qualifying_after_study66_dates": len(newly_qualifying),
            "newly_qualifying_both_in_atlas": sum(1 for x in newly_qualifying if x["in_atlas"]),
            "newly_qualifying_known_pc": sum(1 for x in newly_qualifying if x["is_known_directed_pc"]),
            "newly_qualifying_connecting_distinct_frozen_components": sum(1 for x in newly_qualifying if x["connects_distinct_frozen_components"]),
            "newly_qualifying_role_pairs": dict(
                Counter("+".join(sorted(x["roles"])) for x in newly_qualifying if x["roles"])
            ),
            "rkc021_rkc039_bridge": rkc_bridge[0] if rkc_bridge else None,
            "rkc021_rkc039_catalog_overlaps": bridge_overlaps,
            "note": "Read-only sensitivity check; chromosome-copy identity remains unresolved and zero upstream edges were promoted.",
        }

    return {
        "carpathian_four_cemetery_contrast": avar_contrast,
        "rakoczifalva_transition_heldout": rkf_transition,
        "rakoczifalva_module_b_all_records": rkf_modb_all["active_biographies"],
        "rakoczifalva_module_b_clean_review_none": rkf_modb_clean["active_biographies"],
        "study37_study66_date_gap_sensitivity": study37_sensitivity,
    }


def run_audit(args: argparse.Namespace) -> dict[str, Any]:
    t0 = time.monotonic()
    chroms = _parse_chroms(args.chroms)
    serial_check_chroms = _parse_chroms(args.verify_serial_chroms) if args.verify_serial_chroms else []

    # 1. Verify design and all external frozen input pins BEFORE loading arrays
    if file_sha256(DESIGN_FILE) != DESIGN_SHA256:
        raise ValueError(f"Design file digest mismatch: {file_sha256(DESIGN_FILE)} != {DESIGN_SHA256}")
    if file_sha256(args.history_dir / "graph.json") != PIN_HISTORY_GRAPH:
        raise ValueError("History graph.json digest mismatch")
    if file_sha256(args.hierarchical_json) != PIN_HIERARCHICAL_JSON:
        raise ValueError("hierarchical.json digest mismatch")
    if file_sha256(args.mini_y_cores_tsv) != PIN_MINI_Y_CORES:
        raise ValueError("mini_y_cores.tsv digest mismatch")
    if file_sha256(args.study73_tsv) != PIN_STUDY73_TSV:
        raise ValueError("Study 73 all_rare_haplotypes.tsv digest mismatch")

    data = load_catalog(args.store, args.panel_dir, args.release_dir, load_incidences=False)
    cohort = data.cohort
    n = len(cohort.members)
    patterns = index_patterns(data.store)
    source = read_intervals(args.release_dir, COLLECTION)
    ped_net = read_pedigree_network(source)

    # Conservative connected components via Discovery adapter (exact parity with SWEEPS / MINI_Y)
    fam_edges = []
    by_fam: dict[str, list[str]] = defaultdict(list)
    for m in cohort.members:
        by_fam[m.family].append(m.genetic_id)
    for gids in by_fam.values():
        for j in range(1, len(gids)):
            fam_edges.append((gids[0], gids[j]))
    raw_comps = related_components(source, fam_edges)
    if not isinstance(raw_comps, dict):
        raise TypeError(f"Expected dict from related_components, got {type(raw_comps)}")
    # Remap to contiguous 0..G-1 over catalog members deterministically by smallest master_id
    comp_members: dict[str, list[int]] = defaultdict(list)
    for i, m in enumerate(cohort.members):
        comp_key = str(raw_comps.get(m.genetic_id, m.genetic_id))
        comp_members[comp_key].append(i)
    ordered_comps = sorted(comp_members.values(), key=lambda idxs: min(cohort.members[i].master_id for i in idxs))
    comp_id_by_idx = np.empty(n, dtype=np.int32)
    for new_cid, idxs in enumerate(ordered_comps):
        for i in idxs:
            comp_id_by_idx[i] = new_cid
    n_comps = len(ordered_comps)
    if n_comps >= n:
        raise RuntimeError(f"Conservative components failed to merge relatives: n_comps={n_comps}, n={n}")
    ped_net["panel_mean_ce_by_mid"] = {
        str(v["master_id"]): float(v["mean_ce"])
        for v in source.panel.people.values()
        if v.get("master_id") and v.get("mean_ce") not in (None, "")
    }

    # Catalog connected-component representatives (`cat_cc`) for leak-free nuisance model fitting
    cat_cc_mask = np.zeros(n, dtype=bool)
    for idxs in ordered_comps:
        cat_in = [i for i in idxs if cohort.members[i].role == "catalog"]
        if len(cat_in) == len(idxs) and cat_in:
            rep = min(cat_in, key=lambda i: cohort.members[i].master_id)
            cat_cc_mask[rep] = True

    # Metadata arrays in cohort order
    site_by_idx = [str(m.registry.get("site") or m.roster.get("site") or "") for m in cohort.members]
    region_by_idx = np.array([m.region(prefer_registry=True) for m in cohort.members], dtype=np.int32)
    mean_ce_by_idx = np.array([m.mean_ce for m in cohort.members], dtype=np.float64)
    assay_by_idx = np.array([m.assay for m in cohort.members], dtype=np.int32)

    # 2. Load frozen multi-chromosome definitions (28 biographies + Carpathian 6-chr core + Study 73 + mini-Y 47)
    cat_view = Catalog(STORE_MANIFEST_PIN, catalog_members(data.store))
    history = HistoryGraph.load(args.history_dir, cat_view)
    bio_timelines = sorted(
        [t for t in history.timelines.values() if t.context.startswith("biographies:")],
        key=lambda t: (t.context, t.pattern_id),
    )
    if len(bio_timelines) != 28:
        raise ValueError(f"Expected 28 wired biographies, got {len(bio_timelines)}")
    biographies: list[dict[str, Any]] = []
    bio_members_all: set[str] = set()
    for t in bio_timelines:
        mems = sorted(history.patterns[t.pattern_id], key=lambda m: history.catalog.members[m].chrom)
        bio_members_all.update(mems)
        biographies.append({
            "pattern_id": t.pattern_id,
            "context": t.context,
            "scope": t.context.split(":", 1)[1],
            "members": mems,
        })

    # Load 6-chromosome Carpathian shared core hpat_45081b20fea5 from hierarchical.json
    hier_data = json.loads(args.hierarchical_json.read_text(encoding="utf-8"))
    carp_core_members: list[str] = []

    def _find_core(obj: Any) -> None:
        nonlocal carp_core_members
        if carp_core_members:
            return
        if isinstance(obj, dict):
            if obj.get("node_id") == CARPATHIAN_CORE_ID and "pattern_ids" in obj:
                carp_core_members = list(obj["pattern_ids"])
                return
            for v in obj.values():
                _find_core(v)
        elif isinstance(obj, list):
            for v in obj:
                _find_core(v)

    _find_core(hier_data)
    if len(carp_core_members) != 6:
        raise ValueError(f"Expected 6 constituents in {CARPATHIAN_CORE_ID}, got {len(carp_core_members)}")
    bio_members_all.update(carp_core_members)
    carp_core_def = {
        "pattern_id": CARPATHIAN_CORE_ID,
        "context": "hierarchical:WestEurasia_shared_core",
        "scope": "WestEurasia",
        "members": carp_core_members,
    }

    # Study 73 Tier-1 markers & regional multi-chromosome rare constellations
    s73_rows = read_tsv(args.study73_tsv)
    if len(s73_rows) != 3204:
        raise ValueError(f"Expected 3,204 Study 73 rows, got {len(s73_rows)}")
    s73_tier1_ids = {r["hap_id"] for r in s73_rows if r["regional_tier"] == "tier1_mini_y"}
    s73_by_region: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in s73_rows:
        if r["regional_tier"] == "tier1_mini_y":
            s73_by_region[r["peak_region"]].append(r)
    study73_regional_trans: list[dict[str, Any]] = []
    for reg_name, rlist in sorted(s73_by_region.items()):
        # Pick highest-marker-count Tier-1 representative per chromosome (up to 12 distinct chroms)
        best_by_chr: dict[int, dict[str, str]] = {}
        for r in rlist:
            ch = int(r["chrom"])
            prev = best_by_chr.get(ch)
            if prev is None or (int(r["n_markers"]), r["hap_id"]) > (int(prev["n_markers"]), prev["hap_id"]):
                best_by_chr[ch] = r
        chosen = sorted(best_by_chr.values(), key=lambda r: (-int(r["n_markers"]), int(r["chrom"])))[:12]
        if len(chosen) >= 3:
            study73_regional_trans.append({
                "pattern_id": f"s73_reg:{reg_name}",
                "scope": reg_name,
                "members": [r["hap_id"] for r in sorted(chosen, key=lambda r: int(r["chrom"]))],
            })

    # Mini-Y 47 admitted cores
    mini_y_rows = read_tsv(args.mini_y_cores_tsv)
    if len(mini_y_rows) != 47:
        raise ValueError(f"Expected 47 admitted mini-Y cores, got {len(mini_y_rows)}")
    mini_y_by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for r in mini_y_rows:
        mini_y_by_chrom[int(r["chrom"])].append(r)

    # Identify all nodes appearing in directed fit pedigrees (for exact gene-dropping diploid posteriors)
    idx_by_mid = cohort.index_by_person
    gdrop_node_set: set[int] = set()
    for p_mid, c_mid, _ in ped_net["directed_pc"]:
        if p_mid in idx_by_mid and c_mid in idx_by_mid:
            pi, ci = idx_by_mid[p_mid], idx_by_mid[c_mid]
            if cohort.members[pi].role == "fit" and cohort.members[ci].role == "fit":
                gdrop_node_set.add(pi)
                gdrop_node_set.add(ci)
    gdrop_rows = np.asarray(sorted(gdrop_node_set), dtype=np.int64)
    gdrop_pos_by_idx = {int(idx): pos for pos, idx in enumerate(gdrop_rows)}

    # 3. Fit LOCO PC1..PC10 strictly on `reference` (`2,069`) and project all `13,152` individuals
    print(f"[{time.monotonic() - t0:.1f}s] Fitting LOCO PC1..PC10 on reference ({len(cohort.reference)})...", flush=True)
    ref_panel_rows = cohort.panel_rows[cohort.reference]
    loco_models = fit_loco_pca_suite(data.packed, data.tv, ref_panel_rows, chroms)
    loco_pcs: dict[int, np.ndarray] = {}
    loco_gcov: dict[int, np.ndarray] = {}
    for c in chroms:
        pcs_c, gcov_c = project_pca_ridge(data.packed, cohort.panel_rows, loco_models[c])
        loco_pcs[c] = pcs_c
        loco_gcov[c] = gcov_c
    # Global call rate & autosomal PCs (use chrom 22 LOCO as general matching feature for Module B Null 2 matching)
    match_pc_chrom = 22 if 22 in loco_pcs else chroms[-1]
    global_call_rates = loco_gcov[match_pc_chrom]
    match_raw = np.column_stack([global_call_rates, loco_pcs[match_pc_chrom]])
    match_mu = match_raw.mean(axis=0)
    match_sd = np.where(match_raw.std(axis=0) > 1e-8, match_raw.std(axis=0), 1.0)
    match_features = (match_raw - match_mu) / match_sd

    # 4. Score all requested chromosomes in parallel (+ optional in-process serial determinism check!)
    bio_sld_needed = {m for m in bio_members_all if m.startswith("sld:")}
    bio_lc_needed = {m for m in bio_members_all if m.startswith("lc:")}
    bio_rare_needed = {m for m in bio_members_all if m.startswith("rcl_")}
    _WORKER_CTX.clear()
    _WORKER_CTX.update({
        "packed": data.packed,
        "panel_rows": cohort.panel_rows,
        "cat_idx": cohort.catalog,
        "ref_idx": cohort.reference,
        "positions": data.positions,
        "windows_by_chrom": patterns.windows,
        "lc_by_chrom": patterns.combinations,
        "clusters_by_chrom": patterns.clusters,
        "bio_sld_needed": bio_sld_needed,
        "bio_lc_needed": bio_lc_needed,
        "bio_rare_needed": bio_rare_needed,
        "s73_tier1_ids": s73_tier1_ids,
        "mini_y_by_chrom": mini_y_by_chrom,
        "gdrop_rows": gdrop_rows,
    })

    print(f"[{time.monotonic() - t0:.1f}s] Scoring {len(chroms)} chromosome(s) with workers={args.workers}...", flush=True)
    chrom_results: dict[int, dict[str, Any]] = {}
    if args.workers > 1 and len(chroms) > 1:
        mp_ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=min(args.workers, len(chroms)), mp_context=mp_ctx) as ex:
            for res in ex.map(_score_chrom_worker, chroms):
                chrom_results[res["chrom"]] = res
    else:
        for c in chroms:
            chrom_results[c] = _score_chrom_worker(c)

    # In-process serial determinism check on requested small chromosomes (e.g. chr21,22)
    serial_determinism: dict[str, Any] = {"checked_chroms": [], "all_byte_identical": True, "digests": {}}
    for c in serial_check_chroms:
        if c not in chrom_results:
            continue
        d_par = _chrom_determinism_digest(chrom_results[c])
        ser_res = _score_chrom_worker(c)
        d_ser = _chrom_determinism_digest(ser_res)
        ok = (d_par == d_ser)
        serial_determinism["checked_chroms"].append(c)
        serial_determinism["digests"][str(c)] = {"worker": d_par, "serial": d_ser, "identical": ok}
        if not ok:
            serial_determinism["all_byte_identical"] = False
            raise RuntimeError(f"Worker vs serial determinism mismatch on chr{c}: {d_par} != {d_ser}")

    # Merge scored patterns across chromosomes
    pat_records: dict[str, dict[str, Any]] = {}
    lc_cis_items: list[dict[str, Any]] = []
    s73_cis_items: list[dict[str, Any]] = []
    mini_y_cis_items: list[dict[str, Any]] = []
    for c in chroms:
        cr = chrom_results[c]
        pat_records.update(cr["bio_sld"])
        pat_records.update(cr["lc"])
        pat_records.update(cr["rare"])
        lc_cis_items.extend(cr["lc_cis_pairs"])
        s73_cis_items.extend(cr["s73_cis_pairs"])
        mini_y_cis_items.extend(cr["mini_y_cis_pairs"])

    print(
        f"[{time.monotonic() - t0:.1f}s] Scored {len(pat_records)} patterns "
        f"(cis anchors: mini_y={len(mini_y_cis_items)}, s73_t1={len(s73_cis_items)}, lc={len(lc_cis_items)})",
        flush=True,
    )

    # 5. Catalog-only standardization & LOCO PC1..PC10 residualization
    assay_oh = np.column_stack([(assay_by_idx == a).astype(np.float64) for a in (1, 2, 3)])

    def _cov_matrix(chrom: int, cf: np.ndarray) -> np.ndarray:
        return np.column_stack([loco_pcs[chrom], assay_oh, cf.astype(np.float64), loco_gcov[chrom]])

    z_raw_by_pid: dict[str, np.ndarray] = {}
    z_adj_by_pid: dict[str, np.ndarray] = {}
    for pid, rec in pat_records.items():
        zr, za, _, _ = fit_residualize_catalog(rec["p"], _cov_matrix(rec["chrom"], rec["cf"]), cat_cc_mask, lam=10.0)
        z_raw_by_pid[pid] = zr
        z_adj_by_pid[pid] = za

    def _standardize_cis_list(items: list[dict[str, Any]]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        m = len(items)
        if m == 0:
            e = np.zeros((n, 0), dtype=np.float64)
            return e, e, e, e
        zra, zrb = np.empty((n, m), dtype=np.float64), np.empty((n, m), dtype=np.float64)
        zaa, zab = np.empty((n, m), dtype=np.float64), np.empty((n, m), dtype=np.float64)
        for j, it in enumerate(items):
            zra[:, j], zaa[:, j], _, _ = fit_residualize_catalog(it["p_a"], _cov_matrix(it["chrom"], it["cf_a"]), cat_cc_mask, lam=10.0)
            zrb[:, j], zab[:, j], _, _ = fit_residualize_catalog(it["p_b"], _cov_matrix(it["chrom"], it["cf_b"]), cat_cc_mask, lam=10.0)
        return zra, zrb, zaa, zab

    my_ra, my_rb, my_aa, my_ab = _standardize_cis_list(mini_y_cis_items)
    s73_ra, s73_rb, s73_aa, s73_ab = _standardize_cis_list(s73_cis_items)
    lc_ra, lc_rb, lc_aa, lc_ab = _standardize_cis_list(lc_cis_items)

    # 6. Identify active wired biographies (>= 5 fit individuals carrying >= 2 constituents)
    fit_rows_arr = cohort.fit
    active_bios: list[dict[str, Any]] = []
    rare_bios: list[dict[str, Any]] = []
    bio_fit_carrier_counts: dict[str, int] = {}
    for bio in biographies:
        avail = [m for m in bio["members"] if m in pat_records]
        if len(avail) < 2:
            bio_fit_carrier_counts[bio["pattern_id"]] = 0
            rare_bios.append(bio)
            continue
        fl = np.column_stack([
            (np.isfinite(pat_records[m]["p"][fit_rows_arr]) & (pat_records[m]["p"][fit_rows_arr] >= 0.80))
            | ((pat_records[m]["n_minor"][fit_rows_arr] >= 2) if pat_records[m]["n_minor"] is not None else False)
            for m in avail
        ])
        n_ge2 = int((fl.sum(axis=1) >= 2).sum())
        bio_fit_carrier_counts[bio["pattern_id"]] = n_ge2
        if n_ge2 >= 5:
            active_bios.append({**bio, "members": avail, "fit_ge2_carriers": n_ge2})
        else:
            rare_bios.append({**bio, "members": avail, "fit_ge2_carriers": n_ge2})

    carp_core_avail = [m for m in carp_core_def["members"] if m in pat_records]
    active_trans_targets = list(active_bios)
    if len(carp_core_avail) >= 2:
        active_trans_targets.append({**carp_core_def, "members": carp_core_avail})

    matched_nulls = _build_matched_null_constellations(
        active_trans_targets, pat_records, z_adj_by_pid, cat_cc_mask,
        n_nulls_per_pat=5, seed_key="class4-matched-nulls-v1",
    )
    print(
        f"[{time.monotonic() - t0:.1f}s] Active trans targets={len(active_trans_targets)} "
        f"(active_bios={len(active_bios)}, rare_bios={len(rare_bios)}), "
        f"s73_reg_trans={len(study73_regional_trans)}, matched_nulls={len(matched_nulls)}",
        flush=True,
    )

    # 7. Build IBD overlap index & same-component fit pair list for Scale 0 cis testing
    ibd_by_chrom: dict[int, list[tuple[int, int, int, int]]] = defaultdict(list)
    for seg in ped_net["ibd_segments"]:
        if seg["a"] in idx_by_mid and seg["b"] in idx_by_mid:
            ibd_by_chrom[seg["chrom"]].append(
                (idx_by_mid[seg["a"]], idx_by_mid[seg["b"]], seg["start_bp"], seg["end_bp"])
            )

    def _same_comp_fit_pairs(
        excl_panel: str | None = None,
    ) -> tuple[tuple[np.ndarray, np.ndarray, np.ndarray, dict[tuple[int, int], int]], np.ndarray]:
        elig = np.zeros(n, dtype=bool)
        by_c: dict[int, list[int]] = defaultdict(list)
        for i in cohort.fit:
            ii = int(i)
            if excl_panel is not None and cohort.members[ii].primary_panel == excl_panel:
                continue
            elig[ii] = True
            by_c[int(comp_id_by_idx[ii])].append(ii)
        ua_l, ub_l, uc_l = [], [], []
        pos_map: dict[tuple[int, int], int] = {}
        for cid, mems in sorted(by_c.items()):
            for p1 in range(len(mems)):
                u = mems[p1]
                for p2 in range(p1 + 1, len(mems)):
                    v = mems[p2]
                    pos_map[(u, v)] = len(ua_l)
                    ua_l.append(u)
                    ub_l.append(v)
                    uc_l.append(cid)
        return (
            np.asarray(ua_l, dtype=np.int32),
            np.asarray(ub_l, dtype=np.int32),
            np.asarray(uc_l, dtype=np.int32),
            pos_map,
        ), elig

    # 8. MODULE A: Nested cross-constituent scale profile across all regimes & sensitivity slices
    print(f"[{time.monotonic() - t0:.1f}s] Running Module A (n_boot={args.n_boot}, n_perm={args.n_perm})...", flush=True)
    pair_sets_full = _build_pair_sets(cohort, comp_id_by_idx, site_by_idx, region_by_idx, mean_ce_by_idx, ped_net)
    pair_sets_fitonly = _build_pair_sets(
        cohort, comp_id_by_idx, site_by_idx, region_by_idx, mean_ce_by_idx, ped_net, fit_only_s4_s5=True,
    )
    pair_sets_nocarp = _build_pair_sets(
        cohort, comp_id_by_idx, site_by_idx, region_by_idx, mean_ce_by_idx, ped_net,
        exclude_panel="carpathian_migration",
    )
    sc_full, elig_full = _same_comp_fit_pairs(None)
    sc_nocarp, elig_nocarp = _same_comp_fit_pairs("carpathian_migration")

    # Pack all trans patterns' constituents into a single aligned matrix for fast Module A scoring
    trans_pids_used = sorted({
        m
        for plist in (active_trans_targets, rare_bios, study73_regional_trans, matched_nulls)
        for p in plist
        for m in p["members"]
        if m in z_raw_by_pid
    })
    t_col = {pid: idx for idx, pid in enumerate(trans_pids_used)}
    z_trans_raw = np.column_stack([z_raw_by_pid[pid] for pid in trans_pids_used]) if trans_pids_used else np.zeros((n, 0))
    z_trans_adj = np.column_stack([z_adj_by_pid[pid] for pid in trans_pids_used]) if trans_pids_used else np.zeros((n, 0))

    def _run_module_a_slice(
        slice_name: str,
        psets: dict[str, ScalePairSet],
        sc_arrays: tuple[np.ndarray, np.ndarray, np.ndarray, dict[tuple[int, int], int]],
        elig_fit: np.ndarray,
        *,
        use_pair_uniform: bool = False,
        run_perms: bool = False,
    ) -> dict[str, Any]:
        print(f"[{time.monotonic() - t0:.1f}s]   Module A slice={slice_name}...", flush=True)
        sparse_cache = build_sparse_scale_cache(psets, n, use_pair_uniform=use_pair_uniform)
        out_slice: dict[str, Any] = {
            "pair_counts": {k: len(v.idx_a) for k, v in psets.items()},
            "cis_classes": {},
            "trans_pools": {},
            "trans_individual": {},
        }
        for mode_label, z_my_a, z_my_b, z_s73_a, z_s73_b, z_lc_a, z_lc_b, z_tr in (
            ("raw", my_ra, my_rb, s73_ra, s73_rb, lc_ra, lc_rb, z_trans_raw),
            ("adj", my_aa, my_ab, s73_aa, s73_ab, lc_aa, lc_ab, z_trans_adj),
        ):
            cis_res = {}
            for cname, items, za, zb in (
                ("mini_y_47", mini_y_cis_items, z_my_a, z_my_b),
                ("study73_tier1", s73_cis_items, z_s73_a, z_s73_b),
                ("local_comb_cis", lc_cis_items, z_lc_a, z_lc_b),
            ):
                if items:
                    cis_res[cname] = _evaluate_cis_class(
                        cname, items, za, zb, psets, sparse_cache, ibd_by_chrom, sc_arrays,
                        elig_fit, n_comps,
                        n_boot=args.n_boot, use_pair_uniform=use_pair_uniform,
                        workers=args.workers,
                        seed_tag=f"moda-{slice_name}-{mode_label}",
                    )
            out_slice["cis_classes"][mode_label] = cis_res

            # Evaluate trans pools and individual active biographies
            pools_out: dict[str, Any] = {}
            indiv_out: dict[str, Any] = {}
            for pool_name, plist, keep_indiv in (
                ("active_wired_biographies", active_bios, True),
                ("carpathian_6chr_core", [p for p in active_trans_targets if p["pattern_id"] == CARPATHIAN_CORE_ID], True),
                ("rare_wired_biographies", rare_bios, False),
                ("study73_regional_trans", study73_regional_trans, True),
                ("matched_null_trans", matched_nulls, False),
            ):
                stat_list = []
                null_fp_counts = Counter()
                for p in plist:
                    cols = [t_col[m] for m in p["members"] if m in t_col]
                    if len(cols) < 2:
                        continue
                    res_p, cx, sx = _evaluate_trans_pattern(
                        p["pattern_id"], cols, z_tr, psets, sparse_cache, n_comps,
                        n_boot=args.n_boot, use_pair_uniform=use_pair_uniform,
                        seed_tag=f"moda-{slice_name}-{mode_label}-{pool_name}",
                    )
                    stat_list.append((cx, sx))
                    if keep_indiv:
                        indiv_out[p["pattern_id"]] = res_p
                    if pool_name == "matched_null_trans":
                        for ck, cv in res_p["cross"]["contrasts"].items():
                            if cv["p_boot_gt_zero"] is not None and cv["delta"] is not None and cv["delta"] > 0 and cv["p_boot_gt_zero"] <= 0.05:
                                null_fp_counts[ck] += 1
                if stat_list:
                    pooled = _pool_trans_stats(
                        pool_name, stat_list, n_comps, n_boot=args.n_boot,
                        seed_tag=f"moda-{slice_name}-{mode_label}",
                    )
                    if pool_name == "matched_null_trans":
                        pooled["false_positive_rate_at_005"] = {
                            ck: float(cnt / len(stat_list)) for ck, cnt in sorted(null_fp_counts.items())
                        }
                    pools_out[pool_name] = pooled

            # Apply BH-FDR across individual trans targets on key contrasts
            for ck in ("S2_vs_S4", "S3_vs_S4", "S3_cross_site_vs_S4", "S4_vs_S5"):
                ids = sorted(indiv_out)
                ps = [indiv_out[pid]["cross"]["contrasts"][ck]["p_boot_gt_zero"] for pid in ids]
                qs = _bh_adjust(ps)
                for pid, q in zip(ids, qs):
                    indiv_out[pid]["cross"]["contrasts"][ck]["bh_q"] = q

            out_slice["trans_pools"][mode_label] = pools_out
            out_slice["trans_individual"][mode_label] = indiv_out

        # Within-stratum permutation checks on primary slice parallelized across all workers
        if run_perms and active_bios:
            era_bin = np.floor(mean_ce_by_idx / 500.0).astype(np.int32)
            site_era = np.array([f"{site_by_idx[i]}|{era_bin[i]}" for i in range(n)], dtype=object)
            reg_era = np.array([f"{region_by_idx[i]}|{era_bin[i]}" for i in range(n)], dtype=object)
            held_mask = np.array([m.role in ("fit", "reference") for m in cohort.members], dtype=bool)
            h_idx = np.flatnonzero(held_mask)
            perm_tasks: list[tuple[str, str, list[int]]] = []
            for mode_label in ("raw", "adj"):
                for p in active_trans_targets:
                    cols = [t_col[m] for m in p["members"] if m in t_col]
                    if len(cols) >= 2:
                        perm_tasks.append((mode_label, p["pattern_id"], cols))
            _MODA_CTX.clear()
            _MODA_CTX.update({
                "z_tr_by_mode": {"raw": z_trans_raw, "adj": z_trans_adj},
                "psets": psets,
                "site_era": site_era,
                "reg_era": reg_era,
                "h_idx": h_idx,
                "comp_h": comp_id_by_idx[h_idx],
                "site_h": np.array([site_by_idx[i] for i in h_idx], dtype=object),
                "ce_h": mean_ce_by_idx[h_idx],
                "n_nodes": n,
                "n_perm": args.n_perm,
            })
            if args.workers > 1 and len(perm_tasks) > 1:
                mp_ctx = multiprocessing.get_context("fork")
                with ProcessPoolExecutor(max_workers=min(args.workers, len(perm_tasks)), mp_context=mp_ctx) as ex:
                    perm_results = list(ex.map(_perm_target_worker, perm_tasks))
            else:
                perm_results = [_perm_target_worker(tk) for tk in perm_tasks]
            perms_out: dict[str, dict[str, Any]] = {"raw": {}, "adj": {}}
            for mode_label, pat_id, res_dict in perm_results:
                perms_out[mode_label][pat_id] = res_dict
            out_slice["permutations"] = perms_out
        return out_slice

    mod_a = {
        "primary_component_equalized": _run_module_a_slice(
            "primary", pair_sets_full, sc_full, elig_full, use_pair_uniform=False, run_perms=True,
        ),
        "sensitivity_pair_uniform": _run_module_a_slice(
            "pair_uniform", pair_sets_full, sc_full, elig_full, use_pair_uniform=True, run_perms=False,
        ),
        "sensitivity_fit_only_s4_s5": _run_module_a_slice(
            "fit_only", pair_sets_fitonly, sc_full, elig_full, use_pair_uniform=False, run_perms=False,
        ),
        "sensitivity_leave_carpathian_out": _run_module_a_slice(
            "leave_carpathian", pair_sets_nocarp, sc_nocarp, elig_nocarp, use_pair_uniform=False, run_perms=False,
        ),
    }

    # Apply Holm correction across primary class-level step-down ladder per mode
    for mode_label in ("raw", "adj"):
        prim = mod_a["primary_component_equalized"]
        for cname, cdata in prim["cis_classes"][mode_label].items():
            keys = list(cdata["cross"]["contrasts"].keys())
            adj_p = _holm_adjust([cdata["cross"]["contrasts"][k]["p_boot_gt_zero"] for k in keys])
            for k, p in zip(keys, adj_p):
                cdata["cross"]["contrasts"][k]["holm_p"] = p
        for pname, pdata in prim["trans_pools"][mode_label].items():
            keys = list(pdata["cross"]["contrasts"].keys())
            adj_p = _holm_adjust([pdata["cross"]["contrasts"][k]["p_boot_gt_zero"] for k in keys])
            for k, p in zip(keys, adj_p):
                pdata["cross"]["contrasts"][k]["holm_p"] = p

    # 9. MODULE B: Distributed pedigree persistence vs exact Mendelian gene-dropping
    print(f"[{time.monotonic() - t0:.1f}s] Running Module B (n_rep={args.n_rep})...", flush=True)
    mod_b_full = _run_module_b(
        cohort, pat_records, z_adj_by_pid, active_trans_targets, matched_nulls,
        ped_net, comp_id_by_idx, site_by_idx, mean_ce_by_idx, match_features, gdrop_pos_by_idx,
        n_rep=args.n_rep, exclude_panel=None, seed_tag="modb-full",
    )
    mod_b_nocarp = _run_module_b(
        cohort, pat_records, z_adj_by_pid, active_trans_targets, matched_nulls,
        ped_net, comp_id_by_idx, site_by_idx, mean_ce_by_idx, match_features, gdrop_pos_by_idx,
        n_rep=args.n_rep, exclude_panel="carpathian_migration", seed_tag="modb-nocarp",
    )
    # Also evaluate Study 73 regional rare constellations on multi-child parents
    mod_b_s73 = _run_module_b(
        cohort, pat_records, z_adj_by_pid, study73_regional_trans, [],
        ped_net, comp_id_by_idx, site_by_idx, mean_ce_by_idx, match_features, gdrop_pos_by_idx,
        n_rep=args.n_rep, exclude_panel=None, seed_tag="modb-s73",
    )
    mod_b = {
        "full_archive": mod_b_full,
        "leave_carpathian_out": mod_b_nocarp,
        "study73_regional_rare_trans": mod_b_s73["active_biographies"],
    }

    # 10. MODULE D: Worked community-transition dossier (Rákóczifalva + Carpathian 4-cemetery contrast)
    print(f"[{time.monotonic() - t0:.1f}s] Running Module D (Rákóczifalva & Carpathian contrast)...", flush=True)
    mod_d = _run_module_d(
        cohort, pat_records, z_raw_by_pid, z_adj_by_pid, mini_y_rows,
        active_trans_targets, ped_net, comp_id_by_idx, site_by_idx, mean_ce_by_idx,
        match_features, gdrop_pos_by_idx, n_comps,
        study37_leads_path=args.study37_leads,
        study37_windows_path=args.study37_windows,
        n_rep=args.n_rep,
    )

    elapsed = time.monotonic() - t0
    print(f"[{elapsed:.1f}s] Completed persistence_scale audit.", flush=True)

    return {
        "audit": "persistence_scale",
        "package_version": __version__,
        "design_file": DESIGN_FILE.name,
        "design_sha256": DESIGN_SHA256,
        "chroms": chroms,
        "workers": int(args.workers),
        "n_boot": int(args.n_boot),
        "n_perm": int(args.n_perm),
        "n_rep": int(args.n_rep),
        "elapsed_sec": round(elapsed, 2),
        "inputs": {
            **catalog_pins(),
            "history_graph_sha256": PIN_HISTORY_GRAPH,
            "hierarchical_json_sha256": PIN_HIERARCHICAL_JSON,
            "mini_y_cores_tsv_sha256": PIN_MINI_Y_CORES,
            "study73_tsv_sha256": PIN_STUDY73_TSV,
            "study37_leads_sha256": PIN_STUDY37_LEADS if args.study37_leads else None,
            "study37_windows_sha256": PIN_STUDY37_WINDOWS if args.study37_windows else None,
            "toolkit_versions": data.versions,
        },
        "cohort_inventory": {
            "n_total_atlas": n,
            "n_catalog": int(len(cohort.catalog)),
            "n_catalog_cc_reps": int(cat_cc_mask.sum()),
            "n_reference": int(len(cohort.reference)),
            "n_fit": int(len(cohort.fit)),
            "n_conservative_components": n_comps,
            "n_directed_pc_fit": sum(
                1 for p, c, _ in ped_net["directed_pc"]
                if p in idx_by_mid and c in idx_by_mid
                and cohort.members[idx_by_mid[p]].role == "fit"
                and cohort.members[idx_by_mid[c]].role == "fit"
            ),
            "n_full_sibs_fit": sum(
                1 for a, b, _ in ped_net["full_sibs"]
                if a in idx_by_mid and b in idx_by_mid
                and cohort.members[idx_by_mid[a]].role == "fit"
                and cohort.members[idx_by_mid[b]].role == "fit"
            ),
            "n_ibd_segments_atlas": sum(
                1 for seg in ped_net["ibd_segments"]
                if seg["a"] in idx_by_mid and seg["b"] in idx_by_mid
            ),
            "n_gdrop_nodes": int(len(gdrop_rows)),
            "bio_fit_ge2_carriers": bio_fit_carrier_counts,
        },
        "serial_determinism": serial_determinism,
        "module_a": mod_a,
        "module_b": mod_b,
        "module_d": mod_d,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run pre-registered Pattern Persistence Scale audit (Modules A, B, D).")
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--history-dir", type=Path, required=True)
    parser.add_argument("--hierarchical-json", type=Path, default=Path(__file__).with_name("hierarchical.json"))
    parser.add_argument("--mini-y-cores-tsv", type=Path, default=Path(__file__).with_name("mini_y_cores.tsv"))
    parser.add_argument("--study73-tsv", type=Path, required=True)
    parser.add_argument("--study37-leads", type=Path, default=None)
    parser.add_argument("--study37-windows", type=Path, default=None)
    parser.add_argument("--chroms", type=str, default=None, help="Comma/range list e.g. 21,22 or 1-22")
    parser.add_argument("--verify-serial-chroms", type=str, default="21,22")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--n-boot", type=int, default=1000)
    parser.add_argument("--n-perm", type=int, default=1000)
    parser.add_argument("--n-rep", type=int, default=1000)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)

    result = _sanitize_json(run_audit(args))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(result) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
