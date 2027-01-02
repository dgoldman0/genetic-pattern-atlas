"""Run geography-free discovery of autosomal lineage cores and branched families.

Implements `audits/MINI_Y_FAMILIES_DESIGN.md` read-only on pinned public archives.
Supports pilot scaling (`--chroms 21,22`), full 22-autosome execution (`--chroms 1-22`),
in-process serial worker-count determinism (`--verify-serial-chroms 21,22`), and
symmetric A->B / B->A site-isolated splits with matched-stratum shuffled controls.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
import multiprocessing
from pathlib import Path
import resource
import time
from typing import Any

import numpy as np

from pattern_atlas.adapters.discovery import unpack_dosage
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models.baselines import (
    build_pc_strata,
    fit_loco_pca_suite,
    fit_logistic_ridge_prior,
    predict_logistic_ridge_prior,
    project_pca_ridge,
    tech_design_matrix,
)
from pattern_atlas.models.lineage_families import (
    balanced_site_split,
    discover_branched_families,
    evaluate_branched_family,
    evaluate_core,
    evaluate_nested_extension,
    nominate_asymmetric_extensions,
    nominate_compact_mixed,
    nominate_wider_collective,
    signed_band_moments,
    tarone_holm,
)
from pattern_atlas.models.linked_cores import shuffle_rows
from pattern_atlas.models.recognition import polarize_minor_draws
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import ERROR_RATE, single_draws
from pattern_atlas.research.chromosomes import reference_markers
from pattern_atlas.research.chronology import horizon_index
from pattern_atlas.research.core_inputs import representatives
from pattern_atlas.research.inputs import catalog_pins, load_catalog

DESIGN_PATH = Path(__file__).with_name("MINI_Y_FAMILIES_DESIGN.md")
DESIGN_SHA256 = "a282d14bcdf3e7be54d0f222b6c291452478a67822f66797c5610095a89d3c40"

# Study 73 GRCh37 centromere gaps in kilobases, ordered chr 1..22.
CENTROMERE_KB = [
    (121300, 144650), (92150, 95450), (90400, 93550), (49050, 52750), (46250, 49600),
    (58750, 62000), (57800, 61900), (43750, 46950), (39100, 71050), (39100, 42500),
    (51500, 54900), (34800, 37900), (0, 19250), (0, 20250), (0, 22800), (35200, 46550),
    (22150, 25400), (15200, 18600), (24450, 27850), (26300, 29550), (0, 14650), (0, 16900),
]

ALPHA_BUDGET = {
    "tier1_core": 0.020,
    "tier2a_nested": 0.010,
    "tier2b_branched": 0.010,
    "coldspot": 0.005,
}

STATE: dict[str, Any] = {}


def parse_chroms(spec: str) -> list[int]:
    out: list[int] = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            lo, hi = map(int, part.split("-", 1))
            out.extend(range(lo, hi + 1))
        else:
            out.append(int(part))
    uniq = sorted(set(out))
    if not uniq or any(c not in CHROMS for c in uniq):
        raise ValueError(f"Invalid chromosome specification: {spec}")
    return uniq


def structural_flag(chrom: int, bp_lo: int, bp_hi: int, cm_lo: float, cm_hi: float) -> str:
    lo_kb, hi_kb = CENTROMERE_KB[chrom - 1]
    if bp_lo <= hi_kb * 1000 + 3_000_000 and bp_hi >= lo_kb * 1000 - 3_000_000:
        return "centromere"
    if chrom == 17 and bp_lo <= 45_000_000 and bp_hi >= 43_500_000:
        return "inversion"
    if bp_hi - bp_lo >= 50_000 and (cm_hi - cm_lo) * 1e6 < 0.20 * (bp_hi - bp_lo):
        return "low_recombination"
    return ""


def canonical_id(prefix: str, chrom: int, cols: list[int], states: list[int]) -> str:
    body = f"{prefix}|{chrom}|" + ",".join(f"{c}={s}" for c, s in zip(cols, states, strict=True))
    return f"{prefix}_" + sha256(body.encode()).hexdigest()[:20]


def precompute_m0(
    draws_tr: np.ndarray,
    x_tr: np.ndarray,
    x_ev: np.ndarray,
    maf: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit M0 ridge logistic baseline once per eligible marker on training half."""
    m, n_tr = draws_tr.shape
    n_ev = x_ev.shape[0]
    p_tr = np.empty((m, n_tr), dtype=np.float64)
    p_ev = np.empty((m, n_ev), dtype=np.float64)
    for j in range(m):
        y = draws_tr[j]
        obs = y >= 0
        prior = float(np.clip(maf[j], 1e-4, 0.49))
        if int(obs.sum()) < 20 or int((y[obs] == 1).sum()) < 2:
            p_tr[j] = prior
            p_ev[j] = prior
            continue
        inter, coef = fit_logistic_ridge_prior(x_tr[obs], (y[obs] == 1).astype(np.float64), prior)
        p_tr[j] = predict_logistic_ridge_prior(x_tr, inter, coef, error=ERROR_RATE)
        p_ev[j] = predict_logistic_ridge_prior(x_ev, inter, coef, error=ERROR_RATE)
    return p_tr, p_ev


def _strong_pair_seeds(
    draws_tr: np.ndarray,
    cm: np.ndarray,
    bp: np.ndarray,
    maf: np.ndarray,
    *,
    max_maf: float = 0.10,
    width: float = 0.5,
    min_joint: int = 8,
    min_z: float = 3.5,
    max_seeds: int = 500,
) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    """Extract strong 2-marker seeds on training half for Route 4 asymmetric extensions."""
    sub_ix = np.flatnonzero(maf < max_maf)
    if len(sub_ix) < 2:
        return []
    d_sub = draws_tr[sub_ix]
    cm_sub = cm[sub_ix]
    bp_sub = bp[sub_ix]
    n_ab, n1_a, n1_b, x11, stop = signed_band_moments(d_sub, cm_sub, width)
    e11 = n1_a * n1_b / np.maximum(1.0, n_ab)
    c11 = x11 + e11
    scored: list[tuple[float, tuple[int, int]]] = []
    for a, end in enumerate(stop):
        if end - a < 2:
            continue
        b = np.arange(a + 1, end)
        off = b - a
        valid = (bp_sub[a] != bp_sub[b]) & (c11[a, off] >= min_joint) & (x11[a, off] > 0.0)
        if not valid.any():
            continue
        b = b[valid]
        off = b - a
        z = x11[a, off] / np.sqrt(1.0 + e11[a, off])
        ok = z >= min_z
        for k in np.flatnonzero(ok):
            scored.append((float(z[k]), (int(sub_ix[a]), int(sub_ix[b[k]]))))
    scored.sort(key=lambda t: (-t[0], t[1]))
    return [(pair, (1, 1)) for _, pair in scored[:max_seeds]]


def process_chromosome(chrom: int) -> dict[str, Any]:
    t0 = time.monotonic()
    data = STATE["data"]
    rows_all = STATE["panel_rows"]
    half_a = STATE["half_a"]
    assays_all = STATE["assays"]
    sites_all = STATE["sites"]
    directions = STATE["directions"]
    n_boot = STATE["n_boot"]
    max_maf = STATE["max_maf"]

    # 1. Project LOCO PCs on this chromosome
    t_pca0 = time.monotonic()
    pcs, cov = project_pca_ridge(data.packed, rows_all, STATE["axes"][chrom])
    if not np.isfinite(pcs).all() or not np.isfinite(cov).all():
        raise ValueError(f"Non-finite LOCO PCA projection on chr{chrom}")
    x_design = tech_design_matrix(pcs, assays_all, cov)
    t_pca = time.monotonic() - t_pca0

    # 2. Eligible < max_maf transversions on this chromosome (strictly from reference)
    ref_rows = data.cohort.panel_rows[data.cohort.reference]
    all_mm = reference_markers(data.packed, ref_rows, data.tv[chrom], data.positions, data.regions)
    mm = sorted([v for v in all_mm if v.maf < max_maf], key=lambda v: (v.cm, v.bp, v.col))
    cols = np.array([v.col for v in mm], dtype=np.int64)
    bp = np.array([v.bp for v in mm], dtype=np.int64)
    cm = np.array([v.cm for v in mm], dtype=np.float64)
    maf = np.array([v.maf for v in mm], dtype=np.float64)
    minor = np.array([v.minor_draw for v in mm], dtype=np.int8)
    side = np.array([v.side for v in mm], dtype=np.int8)

    # Unpack pseudohaploid minor-polarized draws (M, N_all)
    t_unp0 = time.monotonic()
    m_tot = len(cols)
    draws_all = np.empty((m_tot, len(rows_all)), dtype=np.int8)
    for lo in range(0, m_tot, 512):
        sl = slice(lo, lo + 512)
        raw = single_draws(unpack_dosage(data.packed, rows_all, cols[sl]))
        draws_all[sl] = polarize_minor_draws(raw, minor[sl]).T
    t_unp = time.monotonic() - t_unp0

    # Build strata independently within half A and half B
    idx_a = np.flatnonzero(half_a)
    idx_b = np.flatnonzero(~half_a)
    strata_a, _ = build_pc_strata(pcs[idx_a], assays_all[idx_a], cov[idx_a])
    strata_b, _ = build_pc_strata(pcs[idx_b], assays_all[idx_b], cov[idx_b])

    # Pre-generate matched-stratum shuffled draws independently in half A and half B
    rng_a = np.random.default_rng(deterministic_seed(f"mini-y-families-shuf-A|{chrom}"))
    rng_b = np.random.default_rng(deterministic_seed(f"mini-y-families-shuf-B|{chrom}"))
    shuf_a = shuffle_rows(rng_a, draws_all[:, idx_a], strata_a)
    shuf_b = shuffle_rows(rng_b, draws_all[:, idx_b], strata_b)

    out_chr: dict[str, Any] = {
        "chrom": chrom,
        "n_markers": int(m_tot),
        "n_rare_lt05": int((maf < 0.05).sum()),
        "n_mod_lt10": int((maf < 0.10).sum()),
        "timing": {"pca_s": round(t_pca, 3), "unpack_s": round(t_unp, 3)},
        "runs": {},
    }

    for direction in directions:
        if direction == "AB":
            tr_idx, ev_idx = idx_a, idx_b
            ev_strata = strata_b
            shuf_tr, shuf_ev = shuf_a, shuf_b
        else:
            tr_idx, ev_idx = idx_b, idx_a
            ev_strata = strata_a
            shuf_tr, shuf_ev = shuf_b, shuf_a

        x_tr, x_ev = x_design[tr_idx], x_design[ev_idx]
        ev_sites = sites_all[ev_idx]
        uniq_ev_sites = sorted(set(ev_sites.tolist()))
        ev_site_map = {s: i for i, s in enumerate(uniq_ev_sites)}
        ev_site_codes = np.array([ev_site_map[s] for s in ev_sites], dtype=np.int64)
        n_ev_sites = len(uniq_ev_sites)

        for arm in ("real", "shuffle"):
            ta0 = time.monotonic()
            d_tr = draws_all[:, tr_idx] if arm == "real" else shuf_tr
            d_ev = draws_all[:, ev_idx] if arm == "real" else shuf_ev

            # Precompute M0 once per marker
            tm0 = time.monotonic()
            p_m0_tr, p_m0_ev = precompute_m0(d_tr, x_tr, x_ev, maf)
            t_m0 = time.monotonic() - tm0

            # Discovery strictly on training half, per masked arm
            t_disc0 = time.monotonic()
            core_map: dict[tuple[tuple[int, ...], tuple[int, ...]], dict[str, Any]] = {}
            counts: Counter = Counter()

            for arm_side in sorted(set(side.tolist())):
                s_ix = np.flatnonzero(side == arm_side)
                if len(s_ix) < 3:
                    continue
                d_s = d_tr[s_ix]
                cm_s, bp_s, maf_s = cm[s_ix], bp[s_ix], maf[s_ix]

                r1, c1 = nominate_compact_mixed(d_s, cm_s, bp_s, maf_s)
                counts.update(c1)
                for (loc_code, st), sc in r1.items():
                    chr_code = tuple(int(s_ix[i]) for i in loc_code)
                    rec = core_map.setdefault((chr_code, st), {"routes": set(), "train_score": sc})
                    rec["routes"].add("compact_mixed")
                    rec["train_score"] = max(rec["train_score"], sc)

                r2, c2 = nominate_wider_collective(d_s, cm_s, bp_s, maf_s)
                counts.update(c2)
                for (loc_code, st), sc in r2.items():
                    chr_code = tuple(int(s_ix[i]) for i in loc_code)
                    rec = core_map.setdefault((chr_code, st), {"routes": set(), "train_score": sc})
                    rec["routes"].add("wider_collective")
                    rec["train_score"] = max(rec["train_score"], sc)

            # Route 3: K=2 branched & nested families on dual 0.9 cM grids
            r3_noms, c3 = discover_branched_families(d_tr, chrom, cols, bp, cm, maf, side)
            counts.update(c3)

            # Route 4: asymmetric extensions around top qualifying core seeds + strong 2-marker pairs
            # Use top core seeds (size 3..5) plus strong 2-marker pairs
            top_cores = sorted(
                ((k, v["train_score"]) for k, v in core_map.items() if len(k[0]) <= 5),
                key=lambda kv: (-kv[1], kv[0]),
            )
            seed_cores = [k for k, _ in top_cores[:400]] + _strong_pair_seeds(d_tr, cm, bp, maf, max_seeds=300)
            r4_exts, c4 = nominate_asymmetric_extensions(d_tr, cm, bp, maf, side, seed_cores)
            counts.update(c4)
            # Merge Route 3 nested_k2 nominations into Tier 2A list
            ext_candidates: dict[tuple[tuple[int, ...], tuple[int, ...], int, int], set[str]] = {}
            for c_ix, c_st, d_j, d_s, _ in r4_exts:
                ext_candidates.setdefault((c_ix, c_st, d_j, d_s), set()).add("asymmetric_ext")
            for bn in r3_noms:
                if bn.kind == "nested_k2":
                    for d_j, d_s in zip(bn.ext_a_indices, bn.ext_a_states):
                        ext_candidates.setdefault((bn.core_indices, bn.core_states, d_j, d_s), set()).add("nested_k2")
            t_disc = time.monotonic() - t_disc0

            # --- Tier 1 evaluation ---
            t_t1_0 = time.monotonic()
            tier1_rows: list[dict[str, Any]] = []
            for (chr_code, st), meta in sorted(core_map.items()):
                ix = list(chr_code)
                flag = structural_flag(chrom, int(bp[ix[0]]), int(bp[ix[-1]]), float(cm[ix[0]]), float(cm[ix[-1]]))
                if flag in ("centromere", "inversion"):
                    counts[f"excluded_{flag}"] += 1
                    continue
                ev = evaluate_core(
                    d_tr[ix], d_ev[ix], st,
                    p_m0_tr[ix], p_m0_ev[ix], maf[ix],
                    ev_strata, ev_sites,
                    n_boot=n_boot,
                    boot_seed=f"{direction}|{arm}|{chrom}|{chr_code}|{st}",
                    eval_site_codes=ev_site_codes,
                    n_eval_sites=n_ev_sites,
                    max_pi_train=0.15,
                )
                if ev.get("skipped_pi") or ev["pi_full"] > 0.15:
                    counts["excluded_pi_gt_0.15"] += 1
                    continue
                cid = canonical_id("core", chrom, cols[ix].tolist(), list(st))
                tier1_rows.append({
                    "id": cid,
                    "chrom": chrom,
                    "cols": cols[ix].tolist(),
                    "bp": bp[ix].tolist(),
                    "cm": [round(float(x), 6) for x in cm[ix]],
                    "maf": [round(float(x), 6) for x in maf[ix]],
                    "states": list(st),
                    "mixed_polarity": any(s == 0 for s in st),
                    "flag": flag,
                    "routes": sorted(meta["routes"]),
                    "pi_full": round(ev["pi_full"], 6),
                    "all_sufficient": ev["all_sufficient"],
                    "max_floor": ev["max_floor"],
                    "max_p": ev["max_p"],
                    "pooled_gain_m0": round(ev["pooled_gain_m0"], 6),
                    "pooled_ci_lo": None if not np.isfinite(ev["pooled_ci_lo"]) else round(ev["pooled_ci_lo"], 6),
                    "pooled_over_single": round(ev["pooled_over_single"], 6),
                    "min_hits": min(c["hits"] for c in ev["cuts"]),
                    "min_sites": min(c["sites"] for c in ev["cuts"]),
                })
            t_t1 = time.monotonic() - t_t1_0

            # --- Tier 2A evaluation ---
            t_t2a_0 = time.monotonic()
            tier2a_rows: list[dict[str, Any]] = []
            for (c_ix, c_st, d_j, d_s), rts in sorted(ext_candidates.items()):
                all_ix = sorted(set(c_ix) | {d_j})
                flag = structural_flag(
                    chrom, int(bp[all_ix[0]]), int(bp[all_ix[-1]]), float(cm[all_ix[0]]), float(cm[all_ix[-1]]),
                )
                if flag in ("centromere", "inversion"):
                    continue
                is_int = c_ix[0] < d_j < c_ix[-1]
                ev = evaluate_nested_extension(
                    d_tr[list(c_ix)], d_ev[list(c_ix)], c_st,
                    d_tr[d_j], d_ev[d_j], d_s,
                    p_m0_tr[list(c_ix)], p_m0_ev[list(c_ix)],
                    p_m0_tr[d_j], p_m0_ev[d_j],
                    maf[list(c_ix)], ev_strata, ev_sites, is_interior=is_int,
                )
                eid = canonical_id("nest", chrom, cols[list(c_ix)].tolist() + [int(cols[d_j])], list(c_st) + [int(d_s)])
                tier2a_rows.append({
                    "id": eid,
                    "chrom": chrom,
                    "core_cols": cols[list(c_ix)].tolist(),
                    "core_states": list(c_st),
                    "ext_col": int(cols[d_j]),
                    "ext_bp": int(bp[d_j]),
                    "ext_state": int(d_s),
                    "ext_maf": round(float(maf[d_j]), 6),
                    "flag": flag,
                    "routes": sorted(rts),
                    "tag": ev["tag"],
                    "sufficient": ev["sufficient"],
                    "hits_fwd": ev["hits_fwd"],
                    "sites_fwd": ev["sites_fwd"],
                    "gain_fwd_m0": round(ev["gain_fwd_m0"], 6),
                    "hits_rev": ev["hits_rev"],
                    "sites_rev": ev["sites_rev"],
                    "gain_rev_m0": round(ev["gain_rev_m0"], 6),
                    "chrom_containment": round(ev["chrom_containment"], 4),
                    "containment_ratio": round(ev["containment_ratio"], 3),
                    "floor_rev": ev["floor_rev"],
                    "p_rev": ev["p_rev"],
                })
            t_t2a = time.monotonic() - t_t2a_0

            # --- Tier 2B evaluation ---
            t_t2b_0 = time.monotonic()
            tier2b_rows: list[dict[str, Any]] = []
            for bn in r3_noms:
                if bn.kind != "branched":
                    continue
                all_ix = sorted(set(bn.core_indices) | set(bn.ext_a_indices) | set(bn.ext_b_indices))
                flag = structural_flag(
                    chrom, int(bp[all_ix[0]]), int(bp[all_ix[-1]]), float(cm[all_ix[0]]), float(cm[all_ix[-1]]),
                )
                if flag in ("centromere", "inversion"):
                    continue
                ev = evaluate_branched_family(
                    d_tr, d_ev,
                    bn.core_indices, bn.ext_a_indices, bn.ext_b_indices,
                    bn.core_states, bn.ext_a_states, bn.ext_b_states,
                    p_m0_tr, p_m0_ev, maf, ev_strata, ev_sites,
                    n_boot=n_boot,
                    boot_seed=f"{direction}|{arm}|{chrom}|{bn.core_indices}|{bn.ext_a_indices}|{bn.ext_b_indices}",
                )
                bid = canonical_id(
                    "br", chrom,
                    cols[list(bn.core_indices)].tolist() + cols[list(bn.ext_a_indices)].tolist() + cols[list(bn.ext_b_indices)].tolist(),
                    list(bn.core_states) + list(bn.ext_a_states) + list(bn.ext_b_states),
                )
                tier2b_rows.append({
                    "id": bid,
                    "chrom": chrom,
                    "interval_id": bn.interval_id,
                    "core_cols": cols[list(bn.core_indices)].tolist(),
                    "core_bp": bp[list(bn.core_indices)].tolist(),
                    "core_states": list(bn.core_states),
                    "ext_a_cols": cols[list(bn.ext_a_indices)].tolist(),
                    "ext_a_bp": bp[list(bn.ext_a_indices)].tolist(),
                    "ext_a_states": list(bn.ext_a_states),
                    "ext_b_cols": cols[list(bn.ext_b_indices)].tolist(),
                    "ext_b_bp": bp[list(bn.ext_b_indices)].tolist(),
                    "ext_b_states": list(bn.ext_b_states),
                    "span_bp": [int(bp[all_ix[0]]), int(bp[all_ix[-1]])],
                    "span_cm": [round(float(cm[all_ix[0]]), 6), round(float(cm[all_ix[-1]]), 6)],
                    "flag": flag,
                    "bic_gain_train": round(bn.bic_gain, 4),
                    "sufficient": ev["sufficient"],
                    "core_gain_m0": round(ev["core_gain_m0"], 6),
                    "core_ci_lo": None if not np.isfinite(ev["core_ci_lo"]) else round(ev["core_ci_lo"], 6),
                    "branch_hits": ev["branch_hits"],
                    "branch_sites": ev["branch_sites"],
                    "weaker_gain_m1": round(ev["weaker_gain_m1"], 6),
                    "pooled_gain_m1": round(ev["pooled_gain_m1"], 6),
                    "pooled_ci_lo": None if not np.isfinite(ev["pooled_ci_lo"]) else round(ev["pooled_ci_lo"], 6),
                    "incompat_ratio": round(ev["incompat_ratio"], 4),
                    "max_floor": ev["max_floor"],
                    "max_p": ev["max_p"],
                })
            t_t2b = time.monotonic() - t_t2b_0

            out_chr["runs"][f"{direction}|{arm}"] = {
                "counts": dict(sorted(counts.items())),
                "timing": {
                    "m0_s": round(t_m0, 3),
                    "disc_s": round(t_disc, 3),
                    "tier1_s": round(t_t1, 3),
                    "tier2a_s": round(t_t2a, 3),
                    "tier2b_s": round(t_t2b, 3),
                    "total_s": round(time.monotonic() - ta0, 3),
                },
                "tier1": tier1_rows,
                "tier2a": tier2a_rows,
                "tier2b": tier2b_rows,
            }
            print(f"  chr{chrom:02d} {direction}|{arm}: m0={t_m0:.1f}s disc={t_disc:.1f}s "
                  f"t1={t_t1:.1f}s({len(tier1_rows)}) t2a={t_t2a:.1f}s({len(tier2a_rows)}) "
                  f"t2b={t_t2b:.1f}s({len(tier2b_rows)})", flush=True)

    out_chr["timing"]["chrom_total_s"] = round(time.monotonic() - t0, 3)
    print(f"chr{chrom:02d} done in {out_chr['timing']['chrom_total_s']:.2f}s "
          f"(M={m_tot}, AB|real T1={len(out_chr['runs']['AB|real']['tier1'])}, "
          f"T2A={len(out_chr['runs']['AB|real']['tier2a'])}, "
          f"T2B={len(out_chr['runs']['AB|real']['tier2b'])})", flush=True)
    return out_chr


def apply_tarone_decisions(
    chrom_docs: list[dict[str, Any]],
    directions: list[str],
) -> dict[str, Any]:
    """Apply exact Tarone discrete FWER across all chromosomes per direction and arm."""
    dir_scale = 0.5 if len(directions) == 2 else 1.0
    summary: dict[str, Any] = {}

    for direction in directions:
        for arm in ("real", "shuffle"):
            key = f"{direction}|{arm}"
            t1_clear, t1_cold = [], []
            t2a_clear, t2a_cold = [], []
            t2b_clear, t2b_cold = [], []
            for doc in chrom_docs:
                run = doc["runs"][key]
                for r in run["tier1"]:
                    (t1_cold if r["flag"] == "low_recombination" else t1_clear).append(r)
                for r in run["tier2a"]:
                    (t2a_cold if r["flag"] == "low_recombination" else t2a_clear).append(r)
                for r in run["tier2b"]:
                    (t2b_cold if r["flag"] == "low_recombination" else t2b_clear).append(r)

            def _score_family(rows: list[dict[str, Any]], floor_k: str, p_k: str, extra_ok, alpha: float):
                if not rows:
                    return {"n": 0, "testable": 0, "k_star": 0, "cutoff": alpha, "admitted": 0, "rows": []}
                floors = [r[floor_k] for r in rows]
                ps = [r[p_k] if extra_ok(r) else 1.0 for r in rows]
                res = tarone_holm(floors, ps, alpha)
                admitted = []
                for i, r in enumerate(rows):
                    r["tarone_testable"] = bool(res.testable[i])
                    r["tarone_adjusted"] = float(res.adjusted[i])
                    r["admitted"] = bool(res.passed[i])
                    if r["admitted"]:
                        admitted.append(r)
                return {
                    "n": len(rows),
                    "testable": res.n_testable,
                    "k_star": res.k_star,
                    "cutoff": res.floor_cutoff,
                    "admitted": len(admitted),
                    "admitted_mixed": sum(1 for r in admitted if r.get("mixed_polarity")),
                    "admitted_maf_ge05": sum(1 for r in admitted if any(m >= 0.05 for m in r.get("maf", [r.get("ext_maf", 0.0)]))),
                    "admitted_all_lt03": sum(1 for r in admitted if r.get("maf") and max(r["maf"]) < 0.03),
                }

            t1_ok = lambda r: (
                r["all_sufficient"]
                and r["pooled_over_single"] > 0.0
                and (r["pooled_ci_lo"] is not None and r["pooled_ci_lo"] > 0.0)
            )
            t2a_ok = lambda r: r["sufficient"]
            t2b_ok = lambda r: r["sufficient"]

            def _merge_ivs(admitted_rows: list[dict[str, Any]]) -> int:
                if not admitted_rows:
                    return 0
                by_c: dict[int, list[tuple[int, int]]] = defaultdict(list)
                for r in admitted_rows:
                    if "bp" in r:
                        by_c[int(r["chrom"])].append((int(r["bp"][0]), int(r["bp"][-1])))
                    elif "ext_bp" in r:
                        by_c[int(r["chrom"])].append((int(r["ext_bp"]), int(r["ext_bp"])))
                    elif "core_bp" in r:
                        by_c[int(r["chrom"])].append((int(r["core_bp"][0]), int(r["core_bp"][-1])))
                tot = 0
                for spans in by_c.values():
                    spans.sort()
                    lo, hi = spans[0]
                    for a, b in spans[1:]:
                        if a <= hi:
                            hi = max(hi, b)
                        else:
                            tot += 1
                            lo, hi = a, b
                    tot += 1
                return tot

            # Re-wrap _score_family to include merged interval counts cleanly
            def _score_family_with_ivs(rows: list[dict[str, Any]], floor_k: str, p_k: str, extra_ok, alpha: float):
                res_d = _score_family(rows, floor_k, p_k, extra_ok, alpha)
                adm = [r for r in rows if r.get("admitted")]
                res_d["merged_intervals"] = _merge_ivs(adm)
                if adm and "maf" in adm[0]:
                    res_d["by_maf_band"] = {
                        "all_lt03": sum(1 for r in adm if max(r["maf"]) < 0.03),
                        "max_03_05": sum(1 for r in adm if 0.03 <= max(r["maf"]) < 0.05),
                        "max_05_10": sum(1 for r in adm if 0.05 <= max(r["maf"]) < 0.10),
                        "max_10_25": sum(1 for r in adm if max(r["maf"]) >= 0.10),
                    }
                return res_d

            a_cold = ALPHA_BUDGET["coldspot"] * dir_scale
            summary[key] = {
                "tier1_clear": _score_family_with_ivs(t1_clear, "max_floor", "max_p", t1_ok, ALPHA_BUDGET["tier1_core"] * dir_scale),
                "tier2a_clear": _score_family_with_ivs(t2a_clear, "floor_rev", "p_rev", t2a_ok, ALPHA_BUDGET["tier2a_nested"] * dir_scale),
                "tier2b_clear": _score_family_with_ivs(t2b_clear, "max_floor", "max_p", t2b_ok, ALPHA_BUDGET["tier2b_branched"] * dir_scale),
                "coldspot_t1": _score_family_with_ivs(t1_cold, "max_floor", "max_p", t1_ok, a_cold * 0.6),
                "coldspot_t2a": _score_family_with_ivs(t2a_cold, "floor_rev", "p_rev", t2a_ok, a_cold * 0.2),
                "coldspot_t2b": _score_family_with_ivs(t2b_cold, "max_floor", "max_p", t2b_ok, a_cold * 0.2),
            }
    return summary


def canonical_digest(obj: Any) -> str:
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return sha256(payload).hexdigest()


def run(args: argparse.Namespace) -> None:
    design_actual = sha256(DESIGN_PATH.read_bytes()).hexdigest()
    if design_actual != DESIGN_SHA256:
        raise ValueError(f"Design digest mismatch: {design_actual} != {DESIGN_SHA256}")
    chroms = parse_chroms(args.chroms)
    serial_chroms = parse_chroms(args.verify_serial_chroms) if args.verify_serial_chroms else []
    directions = [d.strip() for d in args.directions.split(",") if d.strip()]
    if any(d not in ("AB", "BA") for d in directions):
        raise ValueError(f"Invalid directions: {directions}")

    t_start = time.monotonic()
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    cat_idx, fit_idx = representatives(data.cohort, args.release_dir)
    ordered = np.r_[cat_idx, fit_idx]
    members = [data.cohort.members[int(i)] for i in ordered]
    panel_rows = data.cohort.panel_rows[ordered]

    sites = np.array([m.site_id for m in members], dtype=object)
    assays = np.array([m.assay for m in members], dtype=object)
    date_bins = [horizon_index(m.mean_ce) for m in members]
    half_a = balanced_site_split(sites, assays, date_bins, seed_key="mini-y-families-split")
    if set(sites[half_a]) & set(sites[~half_a]):
        raise ValueError("Site leakage across balanced split")

    t_pca_fit0 = time.monotonic()
    axes = fit_loco_pca_suite(
        data.packed, data.tv, data.cohort.panel_rows[data.cohort.reference], chroms, n_components=10,
    )
    t_pca_fit = time.monotonic() - t_pca_fit0

    STATE.clear()
    STATE.update(
        data=data, panel_rows=panel_rows, half_a=half_a, assays=assays, sites=sites,
        axes=axes, directions=directions, n_boot=args.n_boot, max_maf=args.max_maf,
    )

    print(f"Prepared {len(ordered)} components (half_A={int(half_a.sum())}, half_B={int((~half_a).sum())}, "
          f"PCA fit {t_pca_fit:.2f}s for {len(chroms)} chroms)", flush=True)

    if args.workers > 1 and len(chroms) > 1:
        with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
            chrom_docs = list(pool.map(process_chromosome, chroms))
    else:
        chrom_docs = [process_chromosome(c) for c in chroms]

    # Strip per-run wall-clock timing when comparing serial determinism digests
    def _strip_timing(doc: dict[str, Any]) -> dict[str, Any]:
        return {
            "chrom": doc["chrom"],
            "n_markers": doc["n_markers"],
            "runs": {k: {rk: rv for rk, rv in v.items() if rk != "timing"} for k, v in doc["runs"].items()},
        }

    serial_check: dict[str, Any] = {"checked_chroms": serial_chroms, "all_byte_identical": True, "per_chrom": {}}
    by_chr = {d["chrom"]: d for d in chrom_docs}
    for sc in serial_chroms:
        if sc not in by_chr:
            continue
        ser_doc = process_chromosome(sc)
        d_pool = canonical_digest(_strip_timing(by_chr[sc]))
        d_ser = canonical_digest(_strip_timing(ser_doc))
        same = d_pool == d_ser
        serial_check["per_chrom"][str(sc)] = {"pool_sha256": d_pool, "serial_sha256": d_ser, "identical": same}
        if not same:
            serial_check["all_byte_identical"] = False

    decisions = apply_tarone_decisions(chrom_docs, directions)
    peak_rss_gib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    total_s = time.monotonic() - t_start

    admitted_full = {
        key: {
            "tier1_clear": [r for d in chrom_docs for r in d["runs"][key]["tier1"] if r.get("admitted") and r["flag"] == ""],
            "tier2a_clear": [r for d in chrom_docs for r in d["runs"][key]["tier2a"] if r.get("admitted") and r["flag"] == ""],
            "tier2b_clear": [r for d in chrom_docs for r in d["runs"][key]["tier2b"] if r.get("admitted") and r["flag"] == ""],
            "coldspot_t1": [r for d in chrom_docs for r in d["runs"][key]["tier1"] if r.get("admitted") and r["flag"] == "low_recombination"],
            "coldspot_t2a": [r for d in chrom_docs for r in d["runs"][key]["tier2a"] if r.get("admitted") and r["flag"] == "low_recombination"],
            "coldspot_t2b": [r for d in chrom_docs for r in d["runs"][key]["tier2b"] if r.get("admitted") and r["flag"] == "low_recombination"],
        }
        for direction in directions
        for arm in ("real", "shuffle")
        for key in (f"{direction}|{arm}",)
    }

    two_way: dict[str, Any] = {}
    if "AB" in directions and "BA" in directions:
        for arm in ("real", "shuffle"):
            tw_arm: dict[str, Any] = {}
            for fam in ("tier1_clear", "tier2a_clear", "tier2b_clear", "coldspot_t1", "coldspot_t2a", "coldspot_t2b"):
                ids_ab = {r["id"] for r in admitted_full[f"AB|{arm}"][fam]}
                ids_ba = {r["id"] for r in admitted_full[f"BA|{arm}"][fam]}
                tw_arm[fam] = {
                    "ab": len(ids_ab),
                    "ba": len(ids_ba),
                    "both": len(ids_ab & ids_ba),
                    "union": len(ids_ab | ids_ba),
                }
            two_way[arm] = tw_arm

    ledger_meta: dict[str, Any] | None = None
    if args.ledger_out is not None:
        args.ledger_out.parent.mkdir(parents=True, exist_ok=True)
        raw_bytes = (json.dumps(admitted_full, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()
        with args.ledger_out.open("wb") as fh:
            with gzip.GzipFile(filename="", mode="wb", fileobj=fh, compresslevel=5, mtime=0) as gz:
                gz.write(raw_bytes)
        ledger_meta = {
            "path": args.ledger_out.name,
            "sha256_gz": sha256(args.ledger_out.read_bytes()).hexdigest(),
            "sha256_raw": sha256(raw_bytes).hexdigest(),
            "bytes_gz": args.ledger_out.stat().st_size,
        }

    # Compact summary keeps all Tier 2B branched families + top Tier 1/2A leaders cleanly
    compact_admitted = {
        key: {
            "tier2b_clear": admitted_full[key]["tier2b_clear"],
            "coldspot_t2b": admitted_full[key]["coldspot_t2b"],
            "top_tier1_clear": sorted(admitted_full[key]["tier1_clear"], key=lambda r: -r["pooled_gain_m0"])[:50],
            "top_tier1_mixed": sorted([r for r in admitted_full[key]["tier1_clear"] if r["mixed_polarity"]], key=lambda r: -r["pooled_gain_m0"])[:25],
            "top_tier1_all_lt03": sorted([r for r in admitted_full[key]["tier1_clear"] if max(r["maf"]) < 0.03], key=lambda r: -r["pooled_gain_m0"])[:25],
            "top_tier2a_clear": sorted(admitted_full[key]["tier2a_clear"], key=lambda r: -r["gain_rev_m0"])[:30],
        }
        for key in admitted_full
    }

    out_payload = {
        "design_sha256": DESIGN_SHA256,
        "inputs": catalog_pins(),
        "chroms": chroms,
        "directions": directions,
        "max_maf": args.max_maf,
        "n_boot": args.n_boot,
        "split": {
            "n_total": len(ordered),
            "n_half_a": int(half_a.sum()),
            "n_half_b": int((~half_a).sum()),
            "sites_a": len(set(sites[half_a])),
            "sites_b": len(set(sites[~half_a])),
            "site_overlap": 0,
        },
        "runtime": {
            "pca_fit_s": round(t_pca_fit, 3),
            "total_wall_s": round(total_s, 3),
            "peak_rss_gib": round(peak_rss_gib, 3),
            "workers": args.workers,
            "per_chrom": {str(d["chrom"]): d["timing"] for d in chrom_docs},
        },
        "serial_determinism": serial_check,
        "decisions": decisions,
        "two_way": two_way,
        "ledger": ledger_meta,
        "highlights": compact_admitted,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out_payload, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(f"Finished in {total_s:.2f}s (peak RSS {peak_rss_gib:.2f} GiB) -> {args.out}", flush=True)
    print(json.dumps(decisions, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--store", type=Path, required=True)
    p.add_argument("--panel-dir", type=Path, required=True)
    p.add_argument("--release-dir", type=Path, required=True)
    p.add_argument("--chroms", type=str, default="21,22")
    p.add_argument("--verify-serial-chroms", type=str, default="")
    p.add_argument("--directions", type=str, default="AB")
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--n-boot", type=int, default=500)
    p.add_argument("--max-maf", type=float, default=0.25)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--ledger-out", type=Path, default=None)
    run(p.parse_args())
