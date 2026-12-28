"""Pre-registered audit of probabilistic pattern recognition and matched rare-marker controls.

Evaluates the frozen working catalog (`atlas-catalog`) strictly out-of-fit on held-out
`fit` nuclear-family representatives across four pre-registered modules:
1. Matched rare-marker selection control (`8,425` AtlasRare vs. 5x matched random vs. `65,451` AllRare)
2. Unsupervised leave-one-marker-out masked allele prediction (`rare_pair` clusters & `short_ld`)
3. Pure ancient regional separation (`12` held-out contrasts, raw and LOCO-PCA residualized)
4. Cold genome-wide heterozygous 1-copy tract rediscovery (`1,200` pseudohaploid + `200` diploid trials)
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
import json
import math
import multiprocessing
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
from scipy.stats import ks_2samp, wilcoxon

from pattern_atlas import AtlasStore, __version__, canonical_json
from pattern_atlas.adapters.discovery import (
    estimate_reference_frequencies,
    file_sha256,
    load_packed_panel,
    physical_regions,
    reference_counts,
    toolkit_versions,
    unpack_dosage,
)
from pattern_atlas.builders.partition import build_catalog_partition
from pattern_atlas.builders.populate import CHROMS, COLLECTION, GRID, PINS, check_partition, representative_rows
from pattern_atlas.models.baselines import auc_score, fit_loco_pca_suite, project_pca_ridge
from pattern_atlas.models.recognition import (
    ChainModel,
    RareCluster,
    TwoCopyModel,
    chain_log_marginal,
    error_adjusted,
    estimate_contrast_frequencies,
    extract_rare_clusters,
    fit_chain_model,
    fit_contrast_two_copy,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    leave_one_marker_out_predictions,
    polarize_minor_draws,
    single_snp_llr_matrix,
    two_copy_log_marginal,
)
from pattern_atlas.models.short_ld import ERROR_RATE, MIN_OBS_WINDOW, evidence_probs, single_draws

STORE_MANIFEST_PIN = "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41"
TOOLKIT_PIN = {"adaptive_kinship": "0.4.1", "genetic_network": "0.8.5", "genetic_kinship": "0.2.5"}

REGIONAL_PAIRS: tuple[tuple[str, str], ...] = (
    ("east_asia_plains_ne_jp_kr", "east_asia_tibet_sw"),
    ("east_asia_plains_ne_jp_kr", "siberia_far_east"),
    ("east_asia_tibet_sw", "siberia_far_east"),
    ("siberia_far_east", "steppe_altai"),
    ("americas", "siberia_far_east"),
    ("oceania_isea", "pacific"),
    ("south_caucasus", "aegean_anatolia_ba"),
    ("central_europe_neolithic_ca", "central_europe_steppe_ba"),
    ("pontic_volga_steppe_ba", "central_europe_steppe_ba"),
    ("iron_age_nw_europe", "medieval_nw_europe"),
    ("roman_iberia", "punic_greek_med"),
    ("south_asia_himalayas", "central_asia_bmac_steppe"),
)

HET_CONTRASTS: tuple[tuple[str, tuple[str, ...], tuple[str, ...]], ...] = (
    ("EastAsia_in_NWEurope", ("east_asia_plains_ne_jp_kr", "east_asia_tibet_sw"), ("iron_age_nw_europe", "medieval_nw_europe")),
    ("SiberiaFarEast_in_NWEurope", ("siberia_far_east",), ("iron_age_nw_europe", "medieval_nw_europe")),
    ("Americas_in_NWEurope", ("americas",), ("iron_age_nw_europe", "medieval_nw_europe")),
    ("OceaniaPacific_in_NWEurope", ("oceania_isea", "pacific"), ("iron_age_nw_europe", "medieval_nw_europe")),
    ("PonticVolgaSteppe_in_CENeolithic", ("pontic_volga_steppe_ba",), ("central_europe_neolithic_ca",)),
    ("EastAsiaPlains_in_EastAsiaTibetSW", ("east_asia_plains_ne_jp_kr",), ("east_asia_tibet_sw",)),
)

N_MATCHED_DRAWS = 5
N_SHUFFLES = 5
N_HET_TRIALS = 200


def _seed(token: str) -> int:
    return int.from_bytes(sha256(token.encode("utf-8")).digest()[:8], "little")


def _bin_stats(y: np.ndarray, p: np.ndarray) -> dict[str, float | int]:
    n = int(len(y))
    if n == 0:
        return {"n": 0, "brier_sum": 0.0, "logloss_sum": 0.0, "y_sum": 0.0}
    p_c = np.clip(p, 1e-6, 1.0 - 1e-6)
    brier_sum = float(((p_c - y) ** 2).sum())
    ll_sum = float(-(y * np.log(p_c) + (1.0 - y) * np.log(1.0 - p_c)).sum())
    return {"n": n, "brier_sum": brier_sum, "logloss_sum": ll_sum, "y_sum": float(y.sum())}


def _merge_bin_stats(acc: dict[str, dict[str, float | int]], key: str, st: dict[str, float | int]) -> None:
    cur = acc.setdefault(key, {"n": 0, "brier_sum": 0.0, "logloss_sum": 0.0, "y_sum": 0.0})
    cur["n"] = int(cur["n"]) + int(st["n"])
    cur["brier_sum"] = float(cur["brier_sum"]) + float(st["brier_sum"])
    cur["logloss_sum"] = float(cur["logloss_sum"]) + float(st["logloss_sum"])
    cur["y_sum"] = float(cur["y_sum"]) + float(st["y_sum"])


def _finalize_brier(st: dict[str, float | int]) -> dict[str, float | int | None]:
    n = int(st["n"])
    if n == 0:
        return {"n": 0, "brier": None, "logloss": None, "mean_y": None}
    return {
        "n": n,
        "brier": round(float(st["brier_sum"]) / n, 8),
        "logloss": round(float(st["logloss_sum"]) / n, 8),
        "mean_y": round(float(st["y_sum"]) / n, 6),
    }


def _roc_hist(y: np.ndarray, p: np.ndarray, n_bins: int = 4000) -> tuple[np.ndarray, np.ndarray]:
    idx = np.clip(np.rint(p * (n_bins - 1)).astype(np.int64), 0, n_bins - 1)
    pos = np.bincount(idx[y == 1], minlength=n_bins).astype(np.int64)
    neg = np.bincount(idx[y == 0], minlength=n_bins).astype(np.int64)
    return pos, neg


def _auc_from_hist(pos: np.ndarray, neg: np.ndarray) -> float | None:
    tp = int(pos.sum())
    tn = int(neg.sum())
    if tp == 0 or tn == 0:
        return None
    cum_neg_below = np.cumsum(neg) - neg
    concordant = float((pos * (cum_neg_below + 0.5 * neg)).sum())
    return concordant / (float(tp) * float(tn))


def _residualize_scores(scores: np.ndarray, pcs: np.ndarray) -> np.ndarray:
    x = np.column_stack([np.ones(len(scores), dtype=np.float64), pcs])
    beta, *_ = np.linalg.lstsq(x, scores, rcond=None)
    return scores - x @ beta


def _one_copy_loo_short_ld(
    draws: np.ndarray,
    p_ref: np.ndarray,
    seq: np.ndarray,
    prior: np.ndarray,
    min_obs: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Leave-one-marker-out prediction under the existing 1-copy short_ld mixture model."""
    n, m = draws.shape
    bg, lo, hi = evidence_probs(p_ref, ERROR_RATE)
    q = np.clip(lo[None, :] + (hi - lo)[None, :] * seq, 1e-6, 1.0 - 1e-6)
    all_q = np.vstack([bg[None, :], q])  # (K+1, M)
    log_q = np.log(all_q)
    log_1mq = np.log(1.0 - all_q)
    log_pr = np.log(np.clip(prior, 1e-12, 1.0))[None, :]

    zeros = (draws == 0).astype(np.float64)
    ones = (draws == 1).astype(np.float64)
    valid = draws >= 0
    n_obs = valid.sum(axis=1)
    full_ll = zeros @ log_1mq.T + ones @ log_q.T + log_pr  # (N, K+1)

    pred = np.full((n, m), np.nan, dtype=np.float64)
    for j in range(m):
        vj = valid[:, j]
        if not vj.any():
            continue
        rem = n_obs[vj] - 1
        ll_m = full_ll[vj].copy()
        is1 = draws[vj, j] == 1
        ll_m[is1] -= log_q[:, j][None, :]
        ll_m[~is1] -= log_1mq[:, j][None, :]
        ll_m -= ll_m.max(axis=1, keepdims=True)
        w = np.exp(ll_m)
        w /= w.sum(axis=1, keepdims=True)
        pj = w @ all_q[:, j]
        if min_obs > 1:
            pj = np.where(rem >= min_obs, pj, bg[j])
        pred[vj, j] = pj
    return pred, valid


def _one_copy_short_ld_log_marginal(
    obs: np.ndarray,
    p_ref: np.ndarray,
    seq: np.ndarray,
    prior: np.ndarray,
    min_obs: int,
    *,
    mode: str = "pseudohaploid",
) -> np.ndarray:
    """Exact 1-copy (template + bg) marginal log-likelihood matching short_ld.project_templates."""
    n, m = obs.shape
    if mode == "pseudohaploid":
        bg, lo, hi = evidence_probs(p_ref, ERROR_RATE)
        q = np.clip(lo[None, :] + (hi - lo)[None, :] * seq, 1e-6, 1.0 - 1e-6)
        all_q = np.vstack([bg[None, :], q])  # (K+1, M)
        zeros = (obs == 0).astype(np.float64)
        ones = (obs == 1).astype(np.float64)
        n_obs = (obs >= 0).sum(axis=1)
        ll = zeros @ np.log(1.0 - all_q).T + ones @ np.log(all_q).T
    elif mode == "diploid":
        mu_bg = error_adjusted(p_ref, ERROR_RATE)[None, :]
        mu_h = error_adjusted(seq, ERROR_RATE)
        u = np.vstack([mu_bg, mu_h])
        v = np.broadcast_to(mu_bg, u.shape)
        p0 = np.clip((1.0 - u) * (1.0 - v), 1e-6, 1.0 - 1e-6)
        p1 = np.clip(u * (1.0 - v) + (1.0 - u) * v, 1e-6, 1.0 - 1e-6)
        p2 = np.clip(u * v, 1e-6, 1.0 - 1e-6)
        g0 = (obs == 0).astype(np.float64)
        g1 = (obs == 1).astype(np.float64)
        g2 = (obs == 2).astype(np.float64)
        n_obs = ((obs >= 0) & (obs <= 2)).sum(axis=1)
        ll = g0 @ np.log(p0).T + g1 @ np.log(p1).T + g2 @ np.log(p2).T
    else:
        raise ValueError(mode)
    joint = ll + np.log(np.clip(prior, 1e-12, 1.0))[None, :]
    mx = joint.max(axis=1)
    lm = mx + np.log(np.exp(joint - mx[:, None]).sum(axis=1))
    if min_obs > 0:
        lm = np.where(n_obs >= min_obs, lm, 0.0)
    return lm


def _one_copy_short_ld_posterior(
    obs: np.ndarray,
    p_ref: np.ndarray,
    seq: np.ndarray,
    prior: np.ndarray,
    min_obs: int,
    *,
    mode: str = "pseudohaploid",
) -> tuple[np.ndarray, np.ndarray]:
    """Return (resp (N, K), valid (N,)) under the 1-copy short_ld model."""
    if mode == "pseudohaploid":
        bg, lo, hi = evidence_probs(p_ref, ERROR_RATE)
        q = np.clip(lo[None, :] + (hi - lo)[None, :] * seq, 1e-6, 1.0 - 1e-6)
        all_q = np.vstack([bg[None, :], q])
        zeros = (obs == 0).astype(np.float64)
        ones = (obs == 1).astype(np.float64)
        n_obs = (obs >= 0).sum(axis=1)
        ll = zeros @ np.log(1.0 - all_q).T + ones @ np.log(all_q).T
    elif mode == "diploid":
        mu_bg = error_adjusted(p_ref, ERROR_RATE)[None, :]
        mu_h = error_adjusted(seq, ERROR_RATE)
        u = np.vstack([mu_bg, mu_h])
        v = np.broadcast_to(mu_bg, u.shape)
        p0 = np.clip((1.0 - u) * (1.0 - v), 1e-6, 1.0 - 1e-6)
        p1 = np.clip(u * (1.0 - v) + (1.0 - u) * v, 1e-6, 1.0 - 1e-6)
        p2 = np.clip(u * v, 1e-6, 1.0 - 1e-6)
        g0 = (obs == 0).astype(np.float64)
        g1 = (obs == 1).astype(np.float64)
        g2 = (obs == 2).astype(np.float64)
        n_obs = ((obs >= 0) & (obs <= 2)).sum(axis=1)
        ll = g0 @ np.log(p0).T + g1 @ np.log(p1).T + g2 @ np.log(p2).T
    else:
        raise ValueError(mode)
    joint = ll + np.log(np.clip(prior, 1e-12, 1.0))[None, :]
    joint -= joint.max(axis=1, keepdims=True)
    w = np.exp(joint)
    w /= w.sum(axis=1, keepdims=True)
    valid = n_obs >= min_obs
    resp = w[:, 1:]
    resp[~valid] = np.nan
    return resp, valid


def _fit_one_copy_cohort_priors(
    draws_a: np.ndarray,
    draws_b: np.ndarray,
    p_ref: np.ndarray,
    seq: np.ndarray,
    base_prior: np.ndarray,
    min_obs: int,
    alpha: float = 2.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit contrast-pooled 1-copy mixture weights for A vs. B on catalog training draws."""
    def _em_1copy(d: np.ndarray, pr_init: np.ndarray, pr_prior: np.ndarray, a_wt: float) -> np.ndarray:
        bg, lo, hi = evidence_probs(p_ref, ERROR_RATE)
        q = np.clip(lo[None, :] + (hi - lo)[None, :] * seq, 1e-6, 1.0 - 1e-6)
        all_q = np.vstack([bg[None, :], q])
        valid = (d >= 0).sum(axis=1) >= min_obs
        if not valid.any():
            return pr_prior.copy()
        sub = d[valid]
        zeros = (sub == 0).astype(np.float64)
        ones = (sub == 1).astype(np.float64)
        ll = zeros @ np.log(1.0 - all_q).T + ones @ np.log(all_q).T
        pr = pr_init.copy()
        for _ in range(12):
            j = ll + np.log(np.clip(pr, 1e-12, 1.0))[None, :]
            j -= j.max(axis=1, keepdims=True)
            w = np.exp(j)
            w /= w.sum(axis=1, keepdims=True)
            pr = (w.sum(axis=0) + a_wt * pr_prior) / (len(sub) + a_wt)
        return pr

    ra = _em_1copy(draws_a, base_prior, base_prior, 0.05)
    rb = _em_1copy(draws_b, base_prior, base_prior, 0.05)
    pool = np.clip(0.5 * (ra + rb), 1e-4, 1.0)
    pool /= pool.sum()
    return _em_1copy(draws_a, pool, pool, alpha), _em_1copy(draws_b, pool, pool, alpha)


@dataclass
class SharedState:
    packed: np.ndarray
    tv: dict[int, tuple[np.ndarray, np.ndarray]]
    positions: dict[int, int]
    ref_rows: np.ndarray
    cat_rows: np.ndarray
    fit_rows: np.ndarray
    cat_panels: dict[str, np.ndarray]
    fit_panels: dict[str, np.ndarray]
    clusters_by_chrom: dict[int, list[RareCluster]]
    sld_by_chrom: dict[int, list[dict[str, Any]]]
    lc_by_chrom: dict[int, list[dict[str, Any]]]
    all_bins: list[tuple[int, int]]
    bin_to_idx: dict[tuple[int, int], int]
    rare_meta: dict[int, dict[str, Any]]
    het_schedule: dict[str, list[tuple[int, int, int]]]
    diploid_schedule: list[tuple[int, int, int]]


_STATE: SharedState | None = None


def _scan_rare_chrom(chrom: int) -> dict[str, Any]:
    """Identify all reference-eligible < 3% MAF transversions on one chromosome."""
    st = _STATE
    assert st is not None
    cm, cols = st.tv[chrom]
    out_cols, out_maf, out_cov, out_draw, out_bp = [], [], [], [], []
    for begin in range(0, len(cols), 512):
        batch = cols[begin:begin + 512]
        raw = unpack_dosage(st.packed, st.ref_rows, batch)
        eligible, _, _, _ = estimate_reference_frequencies(raw)
        freq = reference_counts(raw).smoothed
        picked = np.flatnonzero(eligible & (np.minimum(freq, 1.0 - freq) < 0.03))
        if not len(picked):
            continue
        sub_draws = single_draws(raw[:, picked])
        cov = (sub_draws >= 0).mean(axis=0)
        f_p = freq[picked]
        maf = np.minimum(f_p, 1.0 - f_p)
        minor = (f_p < 0.5).astype(np.int8)
        for j, idx in enumerate(picked.tolist()):
            col = int(batch[idx])
            out_cols.append(col)
            out_maf.append(float(maf[j]))
            out_cov.append(float(cov[j]))
            out_draw.append(int(minor[j]))
            out_bp.append(int(st.positions[col]))
    return {
        "chrom": chrom,
        "cols": np.array(out_cols, dtype=np.int64),
        "maf": np.array(out_maf, dtype=np.float64),
        "cov": np.array(out_cov, dtype=np.float64),
        "draw": np.array(out_draw, dtype=np.int8),
        "bp": np.array(out_bp, dtype=np.int64),
    }


def _match_random_rare_chrom(
    atlas_idx: np.ndarray,
    non_atlas_idx: np.ndarray,
    maf_bin: np.ndarray,
    cov_bin: np.ndarray,
    chrom: int,
    n_draws: int,
) -> list[np.ndarray]:
    """1-to-1 stratified matching of non-atlas rare SNPs to atlas rare SNPs on one chromosome."""
    draws_out: list[np.ndarray] = []
    # Pre-group non_atlas indices by (maf_bin, cov_bin)
    cell_members: dict[tuple[int, int], list[int]] = defaultdict(list)
    for idx in non_atlas_idx.tolist():
        cell_members[(int(maf_bin[idx]), int(cov_bin[idx]))].append(idx)
    available_cells = sorted(cell_members.keys())

    for r in range(n_draws):
        rng = np.random.default_rng(_seed(f"matched-rare-v1|{chrom}|{r}"))
        pools = {k: list(v) for k, v in cell_members.items()}
        for k in pools:
            rng.shuffle(pools[k])
        chosen = np.empty(len(atlas_idx), dtype=np.int64)
        # Shuffle order of atlas markers deterministically so rare fallback cells are unbiased
        order = rng.permutation(len(atlas_idx))
        for pos in order.tolist():
            a_i = int(atlas_idx[pos])
            mb, cb = int(maf_bin[a_i]), int(cov_bin[a_i])
            if pools.get((mb, cb)):
                chosen[pos] = pools[(mb, cb)].pop()
                continue
            # Nearest non-empty cell by Manhattan distance on (maf_bin, cov_bin)
            best_cell = None
            best_dist = 10**9
            for k in available_cells:
                if not pools[k]:
                    continue
                d = abs(k[0] - mb) + abs(k[1] - cb)
                if d < best_dist:
                    best_dist = d
                    best_cell = k
            if best_cell is None:
                raise RuntimeError(f"Insufficient non-atlas rare SNPs on chr{chrom}")
            chosen[pos] = pools[best_cell].pop()
        draws_out.append(chosen)
    return draws_out


def _binary_rare_pair_scores(
    minor_obs: np.ndarray,
    pairs: tuple[tuple[int, int], ...],
    mode: str = "pseudohaploid",
) -> np.ndarray:
    """Native binary pair indicators: 1 if both minor observed, 0 if both observed & not both minor, -1 else."""
    n = minor_obs.shape[0]
    out = np.full((n, len(pairs)), -1, dtype=np.int8)
    for p_i, (a, b) in enumerate(pairs):
        xa, xb = minor_obs[:, a], minor_obs[:, b]
        if mode == "pseudohaploid":
            valid = (xa >= 0) & (xb >= 0)
            hit = (xa == 1) & (xb == 1)
        else:
            valid = (xa >= 0) & (xa <= 2) & (xb >= 0) & (xb <= 2)
            hit = (xa >= 1) & (xb >= 1)
        out[valid, p_i] = hit[valid].astype(np.int8)
    return out


def _eval_chromosome(chrom: int) -> dict[str, Any]:
    """Run Modules 1, 2, 3, and 4 on one chromosome."""
    st = _STATE
    assert st is not None
    rm = st.rare_meta[chrom]
    all_rare_cols = rm["cols"]
    all_rare_draw = rm["draw"]
    all_rare_bp = rm["bp"]
    atlas_local = rm["atlas_local"]          # indices into all_rare_cols
    matched_locals = rm["matched_locals"]    # list of R arrays of indices into all_rare_cols
    col_to_rare_idx = {int(c): i for i, c in enumerate(all_rare_cols.tolist())}

    clusters = st.clusters_by_chrom[chrom]
    sld_windows = st.sld_by_chrom[chrom]
    lc_list = st.lc_by_chrom[chrom]

    # Unpack all eligible rare markers on this chromosome for catalog and fit_reps (polarized to minor)
    cat_rare = polarize_minor_draws(
        single_draws(unpack_dosage(st.packed, st.cat_rows, all_rare_cols)), all_rare_draw
    )
    fit_rare = polarize_minor_draws(
        single_draws(unpack_dosage(st.packed, st.fit_rows, all_rare_cols)), all_rare_draw
    )

    # Achieved held-out fit coverage check for Module 1 matching audit
    fit_cov_all = (fit_rare >= 0).mean(axis=0)
    m1_diag = {
        "n_all_rare": int(len(all_rare_cols)),
        "n_atlas_rare": int(len(atlas_local)),
        "atlas_fit_cov_sum": float(fit_cov_all[atlas_local].sum()),
        "matched_fit_cov_sums": [float(fit_cov_all[m_idx].sum()) for m_idx in matched_locals],
    }

    # --- Unsupervised rare-cluster fits on catalog + Module 2 LOO on fit_reps ---
    cluster_models: list[TwoCopyModel] = []
    cluster_local_cols: list[np.ndarray] = []
    cluster_vid_map: dict[str, tuple[int, TwoCopyModel, np.ndarray]] = {}
    m2_rare_stats: dict[str, dict[str, float | int]] = {}
    m2_rare_hists: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    k_counts = Counter()

    for ci, cl in enumerate(clusters):
        lidx = np.array([col_to_rare_idx[int(c)] for c in cl.cols.tolist()], dtype=np.int64)
        cluster_local_cols.append(lidx)
        c_cat = cat_rare[:, lidx]
        c_fit = fit_rare[:, lidx]
        mod = fit_rare_cluster(c_cat, cl.p_ref_minor, max_k=2)
        cluster_models.append(mod)
        k_counts[mod.n_states - 1] += 1
        for vid in cl.vertex_ids:
            cluster_vid_map[vid] = (ci, mod, lidx)

        # Module 2: Leave-one-marker-out on held-out fit families
        pred_cl, valid_cl = leave_one_marker_out_predictions(c_fit, mod)
        sz_tag = "m2" if cl.n_markers == 2 else "m_ge3"
        # Precompute total minor count per fit person in cluster to know other_minor count quickly
        tot_minor_fit = (c_fit == 1).sum(axis=1)
        # BinaryPair baseline: any remaining rare_pair in this cluster (not touching marker j) fired
        pair_cat = _binary_rare_pair_scores(c_cat, cl.pair_local_indices)
        pair_fit = _binary_rare_pair_scores(c_fit, cl.pair_local_indices)

        for j in range(cl.n_markers):
            vj = valid_cl[:, j]
            if not vj.any():
                continue
            yj = c_fit[vj, j].astype(np.float64)
            pj_cl = pred_cl[vj, j]
            pj_ref = np.full(len(yj), float(cl.p_ref_minor[j]), dtype=np.float64)

            # BinaryPair prediction for marker j from remaining intact pairs not touching j
            other_pairs = [pi for pi, (a, b) in enumerate(cl.pair_local_indices) if a != j and b != j]
            if other_pairs:
                hit_cat = (pair_cat[:, other_pairs] == 1).any(axis=1)
                obs_j_cat = c_cat[:, j] >= 0
                c_h = obs_j_cat & hit_cat
                c_n = obs_j_cat & (~hit_cat)
                p_hit = float(((c_cat[c_h, j] == 1).sum() + 0.5 * cl.p_ref_minor[j]) / (c_h.sum() + 0.5))
                p_noh = float(((c_cat[c_n, j] == 1).sum() + 0.5 * cl.p_ref_minor[j]) / (c_n.sum() + 0.5))
                hit_fit = (pair_fit[vj][:, other_pairs] == 1).any(axis=1)
                pj_bin = np.where(hit_fit, p_hit, p_noh)
            else:
                pj_bin = pj_ref

            other_min = tot_minor_fit[vj] - c_fit[vj, j]
            strata_masks = {
                "all": np.ones(len(yj), dtype=bool),
                sz_tag: np.ones(len(yj), dtype=bool),
                "other0": other_min == 0,
                "other1": other_min == 1,
                "other_ge2": other_min >= 2,
            }
            for sname, smask in strata_masks.items():
                if not smask.any():
                    continue
                ys = yj[smask]
                for mtag, pv in (("RefFreq", pj_ref), ("BinaryPair", pj_bin), ("RareCluster_CopyAware", pj_cl)):
                    _merge_bin_stats(m2_rare_stats, f"{mtag}|{sname}", _bin_stats(ys, pv[smask]))
                    if sname in ("all", "m2", "m_ge3"):
                        hk = f"{mtag}|{sname}"
                        ph, nh = _roc_hist(ys, pv[smask])
                        if hk not in m2_rare_hists:
                            m2_rare_hists[hk] = (ph, nh)
                        else:
                            m2_rare_hists[hk] = (m2_rare_hists[hk][0] + ph, m2_rare_hists[hk][1] + nh)

    # --- Unpack short_ld windows, fit unsupervised 2-copy weights + Module 2 LOO ---
    sld_cat_draws: list[np.ndarray] = []
    sld_fit_draws: list[np.ndarray] = []
    sld_base_2copy: list[TwoCopyModel] = []
    sld_vid_to_wi: dict[str, tuple[int, int]] = {}
    m2_sld_stats: dict[str, dict[str, float | int]] = {}
    common_cols_list: list[np.ndarray] = []

    for wi, w in enumerate(sld_windows):
        cols = w["cols"]
        common_cols_list.append(cols)
        d_cat = single_draws(unpack_dosage(st.packed, st.cat_rows, cols))
        d_fit = single_draws(unpack_dosage(st.packed, st.fit_rows, cols))
        sld_cat_draws.append(d_cat)
        sld_fit_draws.append(d_fit)
        for rnk, vid in enumerate(w["vids"]):
            sld_vid_to_wi[vid] = (wi, rnk)

        mod2 = fit_short_ld_two_copy(d_cat, w["seq"], w["p_ref"])
        sld_base_2copy.append(mod2)

        # Module 2: LOO on held-out fit families
        p_1c_floor, valid_w = _one_copy_loo_short_ld(d_fit, w["p_ref"], w["seq"], w["prior"], MIN_OBS_WINDOW)
        p_1c_free, _ = _one_copy_loo_short_ld(d_fit, w["p_ref"], w["seq"], w["prior"], 1)
        p_2c_free, _ = leave_one_marker_out_predictions(d_fit, mod2)
        bg_w, _, _ = evidence_probs(w["p_ref"], ERROR_RATE)
        n_obs_w = valid_w.sum(axis=1)

        for j in range(len(cols)):
            vj = valid_w[:, j]
            if not vj.any():
                continue
            yj = d_fit[vj, j].astype(np.float64)
            rem = n_obs_w[vj] - 1
            p_ref_j = np.full(len(yj), float(bg_w[j]), dtype=np.float64)
            for sname, smask in (
                ("all", np.ones(len(yj), dtype=bool)),
                ("rem_1_5", (rem >= 1) & (rem < MIN_OBS_WINDOW)),
                ("rem_ge6", rem >= MIN_OBS_WINDOW),
            ):
                if not smask.any():
                    continue
                ys = yj[smask]
                for mtag, pv in (
                    ("RefFreq", p_ref_j),
                    ("ShortLD_1Copy", p_1c_floor[vj, j]),
                    ("ShortLD_1Copy_NoFloor", p_1c_free[vj, j]),
                    ("ShortLD_2Copy", p_2c_free[vj, j]),
                ):
                    _merge_bin_stats(m2_sld_stats, f"{mtag}|{sname}", _bin_stats(ys, pv[smask]))

    # Deduplicated common TV columns on this chromosome (from short_ld windows)
    if common_cols_list:
        comm_cols = np.unique(np.concatenate(common_cols_list))
        comm_cat = single_draws(unpack_dosage(st.packed, st.cat_rows, comm_cols))
        comm_fit = single_draws(unpack_dosage(st.packed, st.fit_rows, comm_cols))
        comm_bp = np.array([st.positions[int(c)] for c in comm_cols.tolist()], dtype=np.int64)
    else:
        comm_cols = np.array([], dtype=np.int64)
        comm_cat = np.empty((len(st.cat_rows), 0), dtype=np.int8)
        comm_fit = np.empty((len(st.fit_rows), 0), dtype=np.int8)
        comm_bp = np.array([], dtype=np.int64)

    # Pre-fit global catalog ChainModels for local_combinations on this chromosome
    lc_meta: list[dict[str, Any]] = []
    lc_unique_comm_cols: set[int] = set()
    lc_unique_rare_locals: set[int] = set()
    for lc in lc_list:
        parts_info = []
        cat_parts = []
        base_part_models = []
        gaps = []
        for p_vid in lc["parts"]:
            if p_vid in sld_vid_to_wi:
                wi, rnk = sld_vid_to_wi[p_vid]
                w = sld_windows[wi]
                parts_info.append(("sld", wi, rnk, w["start_cm"], w["end_cm"]))
                cat_parts.append(sld_cat_draws[wi])
                base_part_models.append(sld_base_2copy[wi])
                lc_unique_comm_cols.update(w["cols"].tolist())
            else:
                ci, cmod, lidx = cluster_vid_map[p_vid]
                cl = clusters[ci]
                parts_info.append(("rare", ci, p_vid, cl.start_cm, cl.end_cm))
                cat_parts.append(cat_rare[:, lidx])
                base_part_models.append(cmod)
                lc_unique_rare_locals.update(lidx.tolist())
        for t in range(len(parts_info) - 1):
            gaps.append(max(0.0, float(parts_info[t + 1][3]) - float(parts_info[t][4])))
        g_chain = fit_chain_model(cat_parts, base_part_models, gaps, n_iter=8)
        lc_meta.append({
            "vid": lc["vid"],
            "mid_bp": lc["mid_bp"],
            "parts_info": parts_info,
            "gaps": gaps,
            "global_chain": g_chain,
        })

    # Precompute 1-copy posteriors on catalog and fit for short_ld windows (used by LC_Binary / LC_Product)
    sld_cat_post1 = []
    sld_fit_post1 = []
    for wi, w in enumerate(sld_windows):
        rc, _ = _one_copy_short_ld_posterior(sld_cat_draws[wi], w["p_ref"], w["seq"], w["prior"], MIN_OBS_WINDOW)
        rf, _ = _one_copy_short_ld_posterior(sld_fit_draws[wi], w["p_ref"], w["seq"], w["prior"], MIN_OBS_WINDOW)
        sld_cat_post1.append(rc)
        sld_fit_post1.append(rf)

    # Helper: score a pure (AA vs BB) regional contrast on chrom
    def _score_regional_pair(pair_idx: int, pa_name: str, pb_name: str) -> dict[str, np.ndarray]:
        ca = st.cat_panels[pa_name]
        cb = st.cat_panels[pb_name]
        fa = st.fit_panels[pa_name]
        fb = st.fit_panels[pb_name]
        fab = np.r_[fa, fb]
        n_ab = len(fab)
        scores: dict[str, np.ndarray] = {}

        # 1. Rare single-SNP marker sets (AllRare, AtlasRare, 5x MatchedRandomRare)
        pa_all, pb_all = estimate_contrast_frequencies(cat_rare[ca], cat_rare[cb])
        llr_all_mat = single_snp_llr_matrix(fit_rare[fab], pa_all, pb_all, copy_mode="hom")
        scores["AllRare_SingleSNP"] = llr_all_mat.sum(axis=1)
        scores["AtlasRare_SingleSNP"] = llr_all_mat[:, atlas_local].sum(axis=1)
        for r in range(N_MATCHED_DRAWS):
            scores[f"MatchedRare_{r}_SingleSNP"] = llr_all_mat[:, matched_locals[r]].sum(axis=1)

        # 2. Rare pattern recognition (RP_Binary, RP_Cluster_CopyAware, 5x RP_Cluster_Shuffled)
        rp_bin = np.zeros(n_ab, dtype=np.float64)
        rp_cl = np.zeros(n_ab, dtype=np.float64)
        rp_shuf = np.zeros((N_SHUFFLES, n_ab), dtype=np.float64)
        na_fit = len(fa)
        for ci, cl in enumerate(clusters):
            lidx = cluster_local_cols[ci]
            d_ca, d_cb = cat_rare[ca][:, lidx], cat_rare[cb][:, lidx]
            d_fab = fit_rare[fab][:, lidx]
            # Binary pair LLR
            b_ca = _binary_rare_pair_scores(d_ca, cl.pair_local_indices)
            b_cb = _binary_rare_pair_scores(d_cb, cl.pair_local_indices)
            b_fab = _binary_rare_pair_scores(d_fab, cl.pair_local_indices)
            bpa, bpb = estimate_contrast_frequencies(b_ca, b_cb)
            rp_bin += single_snp_llr_matrix(b_fab, bpa, bpb, copy_mode="hom").sum(axis=1)

            # Copy-aware cluster LLR (A,A vs B,B)
            ma, mb = fit_contrast_two_copy(d_ca, d_cb, cluster_models[ci], update_bg=True)
            rp_cl += two_copy_log_marginal(d_fab, ma, ma) - two_copy_log_marginal(d_fab, mb, mb)

            # Within-class column-shuffled test control (5 seeds)
            for s_i in range(N_SHUFFLES):
                rng_s = np.random.default_rng(_seed(f"m3-rp-shuf|{chrom}|{pair_idx}|{ci}|{s_i}"))
                sh = d_fab.copy()
                for j in range(cl.n_markers):
                    sh[:na_fit, j] = sh[rng_s.permutation(na_fit), j]
                    sh[na_fit:, j] = sh[na_fit + rng_s.permutation(n_ab - na_fit), j]
                rp_shuf[s_i] += two_copy_log_marginal(sh, ma, ma) - two_copy_log_marginal(sh, mb, mb)

        scores["RP_Binary_LLR"] = rp_bin
        scores["RP_Cluster_CopyAware"] = rp_cl
        for s_i in range(N_SHUFFLES):
            scores[f"RP_Cluster_Shuffled_{s_i}"] = rp_shuf[s_i]

        # 3. Common TVs & short_ld windows
        if len(comm_cols):
            cpa, cpb = estimate_contrast_frequencies(comm_cat[ca], comm_cat[cb])
            comm_llr_mat = single_snp_llr_matrix(comm_fit[fab], cpa, cpb, copy_mode="hom")
            scores["CommonTV_SingleSNP"] = comm_llr_mat.sum(axis=1)
        else:
            comm_llr_mat = np.zeros((n_ab, 0), dtype=np.float64)
            scores["CommonTV_SingleSNP"] = np.zeros(n_ab, dtype=np.float64)

        sld_1c_f = np.zeros(n_ab, dtype=np.float64)
        sld_1c_nf = np.zeros(n_ab, dtype=np.float64)
        sld_2c = np.zeros(n_ab, dtype=np.float64)
        sld_pair_2c_models: list[tuple[TwoCopyModel, TwoCopyModel]] = []
        sld_pair_1c_priors: list[tuple[np.ndarray, np.ndarray]] = []
        for wi, w in enumerate(sld_windows):
            d_ca, d_cb = sld_cat_draws[wi][ca], sld_cat_draws[wi][cb]
            d_fab = sld_fit_draws[wi][fab]
            p1a, p1b = _fit_one_copy_cohort_priors(d_ca, d_cb, w["p_ref"], w["seq"], w["prior"], MIN_OBS_WINDOW)
            sld_pair_1c_priors.append((p1a, p1b))
            sld_1c_f += (
                _one_copy_short_ld_log_marginal(d_fab, w["p_ref"], w["seq"], p1a, MIN_OBS_WINDOW)
                - _one_copy_short_ld_log_marginal(d_fab, w["p_ref"], w["seq"], p1b, MIN_OBS_WINDOW)
            )
            p1a_nf, p1b_nf = _fit_one_copy_cohort_priors(d_ca, d_cb, w["p_ref"], w["seq"], w["prior"], 1)
            sld_1c_nf += (
                _one_copy_short_ld_log_marginal(d_fab, w["p_ref"], w["seq"], p1a_nf, 1)
                - _one_copy_short_ld_log_marginal(d_fab, w["p_ref"], w["seq"], p1b_nf, 1)
            )
            m2a, m2b = fit_contrast_two_copy(d_ca, d_cb, sld_base_2copy[wi], update_bg=False)
            sld_pair_2c_models.append((m2a, m2b))
            sld_2c += two_copy_log_marginal(d_fab, m2a, m2a) - two_copy_log_marginal(d_fab, m2b, m2b)

        scores["ShortLD_1Copy"] = sld_1c_f
        scores["ShortLD_1Copy_NoFloor"] = sld_1c_nf
        scores["ShortLD_2Copy"] = sld_2c

        # 4. local_combination models (exact constituent parts & deduplicated constituent SNPs)
        lc_bin = np.zeros(n_ab, dtype=np.float64)
        lc_prod = np.zeros(n_ab, dtype=np.float64)
        lc_add1 = np.zeros(n_ab, dtype=np.float64)
        lc_add2 = np.zeros(n_ab, dtype=np.float64)
        lc_hmm = np.zeros(n_ab, dtype=np.float64)
        lc_hmm_shuf = np.zeros((N_SHUFFLES, n_ab), dtype=np.float64)
        # Cache rare cluster (A, B) models for mixed combos
        rare_pair_models_cache: dict[int, tuple[TwoCopyModel, TwoCopyModel]] = {}

        for li, lcm in enumerate(lc_meta):
            cat_a_parts, cat_b_parts, fit_parts = [], [], []
            mod_a_parts, mod_b_parts = [], []
            cat_a_p1, cat_b_p1, fit_p1 = [], [], []
            cat_a_b1, cat_b_b1, fit_b1 = [], [], []

            for ptype, pidx, extra, _, _ in lcm["parts_info"]:
                if ptype == "sld":
                    wi, rnk = pidx, extra
                    w = sld_windows[wi]
                    cat_a_parts.append(sld_cat_draws[wi][ca])
                    cat_b_parts.append(sld_cat_draws[wi][cb])
                    fit_parts.append(sld_fit_draws[wi][fab])
                    m2a, m2b = sld_pair_2c_models[wi]
                    mod_a_parts.append(m2a)
                    mod_b_parts.append(m2b)
                    p1a, p1b = sld_pair_1c_priors[wi]
                    lc_add1 += (
                        _one_copy_short_ld_log_marginal(sld_fit_draws[wi][fab], w["p_ref"], w["seq"], p1a, MIN_OBS_WINDOW)
                        - _one_copy_short_ld_log_marginal(sld_fit_draws[wi][fab], w["p_ref"], w["seq"], p1b, MIN_OBS_WINDOW)
                    )
                    lc_add2 += two_copy_log_marginal(sld_fit_draws[wi][fab], m2a, m2a) - two_copy_log_marginal(sld_fit_draws[wi][fab], m2b, m2b)
                    pa1 = sld_cat_post1[wi][ca, rnk]
                    pb1 = sld_cat_post1[wi][cb, rnk]
                    pf1 = sld_fit_post1[wi][fab, rnk]
                    cat_a_p1.append(pa1)
                    cat_b_p1.append(pb1)
                    fit_p1.append(pf1)
                    cat_a_b1.append(np.where(np.isfinite(pa1), (pa1 > 0.5).astype(np.int8), -1))
                    cat_b_b1.append(np.where(np.isfinite(pb1), (pb1 > 0.5).astype(np.int8), -1))
                    fit_b1.append(np.where(np.isfinite(pf1), (pf1 > 0.5).astype(np.int8), -1))
                else:
                    ci, p_vid = pidx, extra
                    cl = clusters[ci]
                    lidx = cluster_local_cols[ci]
                    d_ca, d_cb, d_fab = cat_rare[ca][:, lidx], cat_rare[cb][:, lidx], fit_rare[fab][:, lidx]
                    cat_a_parts.append(d_ca)
                    cat_b_parts.append(d_cb)
                    fit_parts.append(d_fab)
                    if ci not in rare_pair_models_cache:
                        rare_pair_models_cache[ci] = fit_contrast_two_copy(d_ca, d_cb, cluster_models[ci], update_bg=True)
                    m2a, m2b = rare_pair_models_cache[ci]
                    mod_a_parts.append(m2a)
                    mod_b_parts.append(m2b)
                    lc_add2 += two_copy_log_marginal(d_fab, m2a, m2a) - two_copy_log_marginal(d_fab, m2b, m2b)
                    # Specific rare_pair vertex binary call
                    vpos = cl.vertex_ids.index(p_vid)
                    p_pair = (cl.pair_local_indices[vpos],)
                    ba = _binary_rare_pair_scores(d_ca, p_pair)[:, 0]
                    bb = _binary_rare_pair_scores(d_cb, p_pair)[:, 0]
                    bf = _binary_rare_pair_scores(d_fab, p_pair)[:, 0]
                    bpa, bpb = estimate_contrast_frequencies(ba[:, None], bb[:, None])
                    lc_add1 += single_snp_llr_matrix(bf[:, None], bpa, bpb, copy_mode="hom")[:, 0]
                    cat_a_b1.append(ba)
                    cat_b_b1.append(bb)
                    fit_b1.append(bf)
                    cat_a_p1.append(np.where(ba >= 0, ba.astype(np.float64), np.nan))
                    cat_b_p1.append(np.where(bb >= 0, bb.astype(np.float64), np.nan))
                    fit_p1.append(np.where(bf >= 0, bf.astype(np.float64), np.nan))

            # LC_Binary: all parts supported & == 1
            def _conj_bin(arrs: list[np.ndarray]) -> np.ndarray:
                sup = np.logical_and.reduce([x >= 0 for x in arrs])
                hit = np.logical_and.reduce([x == 1 for x in arrs])
                return np.where(sup, hit.astype(np.int8), -1)[:, None]

            bpa, bpb = estimate_contrast_frequencies(_conj_bin(cat_a_b1), _conj_bin(cat_b_b1))
            lc_bin += single_snp_llr_matrix(_conj_bin(fit_b1), bpa, bpb, copy_mode="hom")[:, 0]

            # LC_Product: continuous product weighted by catalog mean difference
            prod_ca = np.prod(np.stack(cat_a_p1, axis=1), axis=1)
            prod_cb = np.prod(np.stack(cat_b_p1, axis=1), axis=1)
            prod_f = np.prod(np.stack(fit_p1, axis=1), axis=1)
            if np.isfinite(prod_ca).any() and np.isfinite(prod_cb).any():
                da = float(np.nanmean(prod_ca) - np.nanmean(prod_cb))
                lc_prod += np.nan_to_num(prod_f, nan=0.0) * da

            # LC_HMM_2Copy: exact two-copy chain marginal LLR
            g_trans = list(lcm["global_chain"].transitions)
            ch_a = fit_chain_model(cat_a_parts, mod_a_parts, lcm["gaps"], prior_transitions=g_trans, n_iter=8)
            ch_b = fit_chain_model(cat_b_parts, mod_b_parts, lcm["gaps"], prior_transitions=g_trans, n_iter=8)
            lc_hmm += chain_log_marginal(fit_parts, ch_a, ch_a) - chain_log_marginal(fit_parts, ch_b, ch_b)

            # LC_HMM_Shuffled: permute held-out people independently across parts within class
            for s_i in range(N_SHUFFLES):
                rng_s = np.random.default_rng(_seed(f"m3-lc-shuf|{chrom}|{pair_idx}|{li}|{s_i}"))
                sh_parts = []
                for p_arr in fit_parts:
                    pa_s = p_arr[:na_fit][rng_s.permutation(na_fit)]
                    pb_s = p_arr[na_fit:][rng_s.permutation(n_ab - na_fit)]
                    sh_parts.append(np.vstack([pa_s, pb_s]))
                lc_hmm_shuf[s_i] += chain_log_marginal(sh_parts, ch_a, ch_a) - chain_log_marginal(sh_parts, ch_b, ch_b)

        scores["LC_Binary"] = lc_bin
        scores["LC_Product"] = lc_prod
        scores["LC_Additive_1Copy"] = lc_add1
        scores["LC_Additive_2Copy"] = lc_add2
        scores["LC_HMM_2Copy"] = lc_hmm
        for s_i in range(N_SHUFFLES):
            scores[f"LC_HMM_Shuffled_{s_i}"] = lc_hmm_shuf[s_i]

        # LC_SingleSNP on exact deduplicated constituent markers of local_combinations on this chrom
        lc_snp = np.zeros(n_ab, dtype=np.float64)
        if lc_unique_comm_cols and len(comm_cols):
            mask_c = np.isin(comm_cols, sorted(lc_unique_comm_cols))
            lc_snp += comm_llr_mat[:, mask_c].sum(axis=1)
        if lc_unique_rare_locals:
            r_idx = np.array(sorted(lc_unique_rare_locals), dtype=np.int64)
            lc_snp += llr_all_mat[:, r_idx].sum(axis=1)
        scores["LC_SingleSNP"] = lc_snp
        return scores

    m3_chrom: list[dict[str, np.ndarray]] = []
    for pidx, (pa_name, pb_name) in enumerate(REGIONAL_PAIRS):
        m3_chrom.append(_score_regional_pair(pidx, pa_name, pb_name))

    # --- Module 4: Cold genome-wide 4-Mb heterozygous 1-copy tract rediscovery ---
    chrom_bin_indices = [bi for bi, (c, _) in enumerate(st.all_bins) if c == chrom]
    b_local = {bi: i for i, bi in enumerate(chrom_bin_indices)}
    n_cbins = len(chrom_bin_indices)

    def _bp_to_local_bin(bp: int) -> int:
        bi = st.bin_to_idx.get((chrom, (bp // 1_000_000 // 4) * 4), -1)
        return b_local.get(bi, -1)

    # Map features to local 4-Mb bin index on this chromosome
    all_rare_lbin = np.array([_bp_to_local_bin(int(bp)) for bp in all_rare_bp.tolist()], dtype=np.int64)
    comm_lbin = np.array([_bp_to_local_bin(int(bp)) for bp in comm_bp.tolist()], dtype=np.int64)
    cl_lbin = np.array([_bp_to_local_bin(int((cl.bps[0] + cl.bps[-1]) // 2)) for cl in clusters], dtype=np.int64)
    sld_lbin = np.array([_bp_to_local_bin(int((w["bp_min"] + w["bp_max"]) // 2)) for w in sld_windows], dtype=np.int64)
    lc_lbin = np.array([_bp_to_local_bin(int(lcm["mid_bp"])) for lcm in lc_meta], dtype=np.int64)

    # Pre-group feature indices by local bin for fast target-bin scoring
    rare_by_bin: list[np.ndarray] = [np.flatnonzero(all_rare_lbin == bi) for bi in range(n_cbins)]
    comm_by_bin: list[np.ndarray] = [np.flatnonzero(comm_lbin == bi) for bi in range(n_cbins)]
    cl_by_bin: list[list[int]] = [np.flatnonzero(cl_lbin == bi).tolist() for bi in range(n_cbins)]
    sld_by_bin: list[list[int]] = [np.flatnonzero(sld_lbin == bi).tolist() for bi in range(n_cbins)]
    lc_by_bin: list[list[int]] = [np.flatnonzero(lc_lbin == bi).tolist() for bi in range(n_cbins)]

    atlas_mask = np.zeros(len(all_rare_cols), dtype=bool)
    atlas_mask[atlas_local] = True
    matched_masks = []
    for m_idx in matched_locals:
        mm = np.zeros(len(all_rare_cols), dtype=bool)
        mm[m_idx] = True
        matched_masks.append(mm)

    m4_methods = [
        "CommonTV_Naive", "CommonTV_CopyAware",
        "ShortLD_1Copy", "ShortLD_1Copy_NoFloor", "ShortLD_2Copy",
        "LC_Binary", "LC_Product", "LC_Additive_2Copy", "LC_HMM_2Copy", "LC_SingleSNP_CopyAware",
        "RP_Binary_LLR", "RP_Binary_Hits",
        "RP_SingleSNP_Naive", "RP_SingleSNP_CopyAware",
        "RP_Cluster_CopyAware",
        "AllRare_CopyAware",
    ] + [f"RP_Cluster_Shuffled_{s}" for s in range(N_SHUFFLES)] + [
        f"MatchedRare_{r}_CopyAware" for r in range(N_MATCHED_DRAWS)
    ]

    m4_out: dict[str, dict[str, Any]] = {}
    for cname, d_panels, b_panels in HET_CONTRASTS:
        cat_d = np.concatenate([st.cat_panels[p] for p in d_panels])
        cat_b = np.concatenate([st.cat_panels[p] for p in b_panels])
        fit_d = np.concatenate([st.fit_panels[p] for p in d_panels])
        fit_b = np.concatenate([st.fit_panels[p] for p in b_panels])
        n_fb = len(fit_b)

        # Fit contrast models strictly on catalog (cat_d vs cat_b)
        pa_r, pb_r = estimate_contrast_frequencies(cat_rare[cat_d], cat_rare[cat_b])
        if len(comm_cols):
            pa_c, pb_c = estimate_contrast_frequencies(comm_cat[cat_d], comm_cat[cat_b])
        else:
            pa_c = pb_c = np.array([], dtype=np.float64)

        cl_models_ab: list[tuple[TwoCopyModel, TwoCopyModel, np.ndarray, np.ndarray, np.ndarray]] = []
        for ci, cl in enumerate(clusters):
            lidx = cluster_local_cols[ci]
            d_ca, d_cb = cat_rare[cat_d][:, lidx], cat_rare[cat_b][:, lidx]
            ma, mb = fit_contrast_two_copy(d_ca, d_cb, cluster_models[ci], update_bg=True)
            b_ca = _binary_rare_pair_scores(d_ca, cl.pair_local_indices)
            b_cb = _binary_rare_pair_scores(d_cb, cl.pair_local_indices)
            bpa, bpb = estimate_contrast_frequencies(b_ca, b_cb)
            hit_wt = np.maximum(0.0, bpa - bpb) * ((bpa - bpb) >= 0.02)
            cl_models_ab.append((ma, mb, bpa, bpb, hit_wt))

        sld_models_ab: list[tuple[TwoCopyModel, TwoCopyModel, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
        for wi, w in enumerate(sld_windows):
            d_ca, d_cb = sld_cat_draws[wi][cat_d], sld_cat_draws[wi][cat_b]
            m2a, m2b = fit_contrast_two_copy(d_ca, d_cb, sld_base_2copy[wi], update_bg=False)
            p1a, p1b = _fit_one_copy_cohort_priors(d_ca, d_cb, w["p_ref"], w["seq"], w["prior"], MIN_OBS_WINDOW)
            p1a_nf, p1b_nf = _fit_one_copy_cohort_priors(d_ca, d_cb, w["p_ref"], w["seq"], w["prior"], 1)
            sld_models_ab.append((m2a, m2b, p1a, p1b, p1a_nf, p1b_nf))

        lc_models_ab: list[tuple[ChainModel, ChainModel, np.ndarray, np.ndarray, float]] = []
        for lcm in lc_meta:
            ca_p, cb_p, ma_p, mb_p = [], [], [], []
            ca_b, cb_b, ca_pr, cb_pr = [], [], [], []
            for ptype, pidx, extra, _, _ in lcm["parts_info"]:
                if ptype == "sld":
                    wi, rnk = pidx, extra
                    ca_p.append(sld_cat_draws[wi][cat_d])
                    cb_p.append(sld_cat_draws[wi][cat_b])
                    ma_p.append(sld_models_ab[wi][0])
                    mb_p.append(sld_models_ab[wi][1])
                    p_a1 = sld_cat_post1[wi][cat_d, rnk]
                    p_b1 = sld_cat_post1[wi][cat_b, rnk]
                    ca_pr.append(p_a1)
                    cb_pr.append(p_b1)
                    ca_b.append(np.where(np.isfinite(p_a1), (p_a1 > 0.5).astype(np.int8), -1))
                    cb_b.append(np.where(np.isfinite(p_b1), (p_b1 > 0.5).astype(np.int8), -1))
                else:
                    ci, p_vid = pidx, extra
                    cl = clusters[ci]
                    lidx = cluster_local_cols[ci]
                    ca_p.append(cat_rare[cat_d][:, lidx])
                    cb_p.append(cat_rare[cat_b][:, lidx])
                    ma_p.append(cl_models_ab[ci][0])
                    mb_p.append(cl_models_ab[ci][1])
                    vpos = cl.vertex_ids.index(p_vid)
                    p_pair = (cl.pair_local_indices[vpos],)
                    ba = _binary_rare_pair_scores(cat_rare[cat_d][:, lidx], p_pair)[:, 0]
                    bb = _binary_rare_pair_scores(cat_rare[cat_b][:, lidx], p_pair)[:, 0]
                    ca_b.append(ba)
                    cb_b.append(bb)
                    ca_pr.append(np.where(ba >= 0, ba.astype(np.float64), np.nan))
                    cb_pr.append(np.where(bb >= 0, bb.astype(np.float64), np.nan))
            g_t = list(lcm["global_chain"].transitions)
            ch_a = fit_chain_model(ca_p, ma_p, lcm["gaps"], prior_transitions=g_t, n_iter=8)
            ch_b = fit_chain_model(cb_p, mb_p, lcm["gaps"], prior_transitions=g_t, n_iter=8)

            def _cb(arrs: list[np.ndarray]) -> np.ndarray:
                sup = np.logical_and.reduce([x >= 0 for x in arrs])
                hit = np.logical_and.reduce([x == 1 for x in arrs])
                return np.where(sup, hit.astype(np.int8), -1)[:, None]

            bpa, bpb = estimate_contrast_frequencies(_cb(ca_b), _cb(cb_b))
            pr_a = np.prod(np.stack(ca_pr, axis=1), axis=1)
            pr_b = np.prod(np.stack(cb_pr, axis=1), axis=1)
            da = float(np.nanmean(pr_a) - np.nanmean(pr_b)) if (np.isfinite(pr_a).any() and np.isfinite(pr_b).any()) else 0.0
            lc_models_ab.append((ch_a, ch_b, bpa, bpb, da))

        # Helper to score arbitrary (N, ...) observations for a single local bin `lbi`
        def _score_bin_obs(
            lbi: int,
            rare_obs_sub: np.ndarray,   # (N, len(rare_by_bin[lbi]))
            comm_obs_sub: np.ndarray,   # (N, len(comm_by_bin[lbi]))
            sld_obs_map: dict[int, np.ndarray],
            cl_obs_map: dict[int, np.ndarray],
            cl_shuf_map: dict[int, list[np.ndarray]] | None,
            obs_mode: str,
        ) -> dict[str, np.ndarray]:
            n_loc = rare_obs_sub.shape[0]
            out = {m: np.zeros(n_loc, dtype=np.float64) for m in m4_methods}
            r_cols = rare_by_bin[lbi]
            if len(r_cols):
                m_naive = single_snp_llr_matrix(rare_obs_sub, pa_r[r_cols], pb_r[r_cols], copy_mode="hom", obs_mode=obs_mode)
                m_het = single_snp_llr_matrix(rare_obs_sub, pa_r[r_cols], pb_r[r_cols], copy_mode="het", obs_mode=obs_mode)
                out["AllRare_CopyAware"] = m_het.sum(axis=1)
                am = atlas_mask[r_cols]
                if am.any():
                    out["RP_SingleSNP_Naive"] = m_naive[:, am].sum(axis=1)
                    out["RP_SingleSNP_CopyAware"] = m_het[:, am].sum(axis=1)
                for r in range(N_MATCHED_DRAWS):
                    mm = matched_masks[r][r_cols]
                    if mm.any():
                        out[f"MatchedRare_{r}_CopyAware"] = m_het[:, mm].sum(axis=1)

            c_cols = comm_by_bin[lbi]
            if len(c_cols):
                out["CommonTV_Naive"] = single_snp_llr_matrix(
                    comm_obs_sub, pa_c[c_cols], pb_c[c_cols], copy_mode="hom", obs_mode=obs_mode
                ).sum(axis=1)
                c_het = single_snp_llr_matrix(
                    comm_obs_sub, pa_c[c_cols], pb_c[c_cols], copy_mode="het", obs_mode=obs_mode
                )
                out["CommonTV_CopyAware"] = c_het.sum(axis=1)

            # Rare clusters in this bin
            for ci in cl_by_bin[lbi]:
                cl = clusters[ci]
                obs_cl = cl_obs_map[ci]
                ma, mb, bpa, bpb, hit_wt = cl_models_ab[ci]
                b_obs = _binary_rare_pair_scores(obs_cl, cl.pair_local_indices, mode=obs_mode)
                out["RP_Binary_LLR"] += single_snp_llr_matrix(b_obs, bpa, bpb, copy_mode="hom").sum(axis=1)
                out["RP_Binary_Hits"] += ((b_obs == 1).astype(np.float64) * hit_wt[None, :]).sum(axis=1)
                cl_llr = (
                    two_copy_log_marginal(obs_cl, ma, mb, mode=obs_mode)
                    - two_copy_log_marginal(obs_cl, mb, mb, mode=obs_mode)
                )
                out["RP_Cluster_CopyAware"] += cl_llr
                if cl_shuf_map is not None:
                    for s_i, obs_sh in enumerate(cl_shuf_map[ci]):
                        out[f"RP_Cluster_Shuffled_{s_i}"] += (
                            two_copy_log_marginal(obs_sh, ma, mb, mode=obs_mode)
                            - two_copy_log_marginal(obs_sh, mb, mb, mode=obs_mode)
                        )
                else:
                    for s_i in range(N_SHUFFLES):
                        out[f"RP_Cluster_Shuffled_{s_i}"] += cl_llr

            # short_ld windows in this bin
            for wi in sld_by_bin[lbi]:
                w = sld_windows[wi]
                obs_w = sld_obs_map[wi]
                m2a, m2b, p1a, p1b, p1a_nf, p1b_nf = sld_models_ab[wi]
                # 1-copy heterozygous mix: 0.5 * p1a + 0.5 * p1b vs p1b
                p1_het = 0.5 * (p1a + p1b)
                p1_het_nf = 0.5 * (p1a_nf + p1b_nf)
                out["ShortLD_1Copy"] += (
                    _one_copy_short_ld_log_marginal(obs_w, w["p_ref"], w["seq"], p1_het, MIN_OBS_WINDOW, mode=obs_mode)
                    - _one_copy_short_ld_log_marginal(obs_w, w["p_ref"], w["seq"], p1b, MIN_OBS_WINDOW, mode=obs_mode)
                )
                out["ShortLD_1Copy_NoFloor"] += (
                    _one_copy_short_ld_log_marginal(obs_w, w["p_ref"], w["seq"], p1_het_nf, 1, mode=obs_mode)
                    - _one_copy_short_ld_log_marginal(obs_w, w["p_ref"], w["seq"], p1b_nf, 1, mode=obs_mode)
                )
                out["ShortLD_2Copy"] += (
                    two_copy_log_marginal(obs_w, m2a, m2b, mode=obs_mode)
                    - two_copy_log_marginal(obs_w, m2b, m2b, mode=obs_mode)
                )

            # local_combination vertices in this bin
            lc_seen_comm: set[int] = set()
            lc_seen_rare: set[int] = set()
            for li in lc_by_bin[lbi]:
                lcm = lc_meta[li]
                ch_a, ch_b, bpa, bpb, da = lc_models_ab[li]
                part_obs, part_p1, part_b1 = [], [], []
                for ptype, pidx, extra, _, _ in lcm["parts_info"]:
                    if ptype == "sld":
                        wi, rnk = pidx, extra
                        w = sld_windows[wi]
                        obs_w = sld_obs_map[wi]
                        part_obs.append(obs_w)
                        m2a, m2b = sld_models_ab[wi][0], sld_models_ab[wi][1]
                        out["LC_Additive_2Copy"] += (
                            two_copy_log_marginal(obs_w, m2a, m2b, mode=obs_mode)
                            - two_copy_log_marginal(obs_w, m2b, m2b, mode=obs_mode)
                        )
                        resp, _ = _one_copy_short_ld_posterior(obs_w, w["p_ref"], w["seq"], w["prior"], MIN_OBS_WINDOW, mode=obs_mode)
                        p1v = resp[:, rnk]
                        part_p1.append(p1v)
                        part_b1.append(np.where(np.isfinite(p1v), (p1v > 0.5).astype(np.int8), -1))
                        lc_seen_comm.update(w["cols"].tolist())
                    else:
                        ci, p_vid = pidx, extra
                        cl = clusters[ci]
                        obs_cl = cl_obs_map[ci]
                        part_obs.append(obs_cl)
                        ma, mb = cl_models_ab[ci][0], cl_models_ab[ci][1]
                        out["LC_Additive_2Copy"] += (
                            two_copy_log_marginal(obs_cl, ma, mb, mode=obs_mode)
                            - two_copy_log_marginal(obs_cl, mb, mb, mode=obs_mode)
                        )
                        vpos = cl.vertex_ids.index(p_vid)
                        bo = _binary_rare_pair_scores(obs_cl, (cl.pair_local_indices[vpos],), mode=obs_mode)[:, 0]
                        part_b1.append(bo)
                        part_p1.append(np.where(bo >= 0, bo.astype(np.float64), np.nan))
                        lc_seen_rare.update(cluster_local_cols[ci].tolist())

                sup = np.logical_and.reduce([x >= 0 for x in part_b1])
                hit = np.logical_and.reduce([x == 1 for x in part_b1])
                b_conj = np.where(sup, hit.astype(np.int8), -1)[:, None]
                out["LC_Binary"] += single_snp_llr_matrix(b_conj, bpa, bpb, copy_mode="hom")[:, 0]
                pr_v = np.prod(np.stack(part_p1, axis=1), axis=1)
                out["LC_Product"] += np.nan_to_num(pr_v, nan=0.0) * da
                out["LC_HMM_2Copy"] += (
                    chain_log_marginal(part_obs, ch_a, ch_b, mode=obs_mode)
                    - chain_log_marginal(part_obs, ch_b, ch_b, mode=obs_mode)
                )

            # Deduplicated constituent single-SNP score for local_combinations in this bin
            if lc_seen_comm and len(c_cols):
                m_lc_c = np.isin(comm_cols[c_cols], sorted(lc_seen_comm))
                if m_lc_c.any():
                    out["LC_SingleSNP_CopyAware"] += single_snp_llr_matrix(
                        comm_obs_sub[:, m_lc_c], pa_c[c_cols[m_lc_c]], pb_c[c_cols[m_lc_c]],
                        copy_mode="het", obs_mode=obs_mode,
                    ).sum(axis=1)
            if lc_seen_rare and len(r_cols):
                m_lc_r = np.isin(r_cols, sorted(lc_seen_rare))
                if m_lc_r.any():
                    out["LC_SingleSNP_CopyAware"] += single_snp_llr_matrix(
                        rare_obs_sub[:, m_lc_r], pa_r[r_cols[m_lc_r]], pb_r[r_cols[m_lc_r]],
                        copy_mode="het", obs_mode=obs_mode,
                    ).sum(axis=1)
            return out

        # Precompute background bin scores for all held-out fit_b individuals on this chromosome
        bg_scores = {m: np.zeros((n_fb, n_cbins), dtype=np.float64) for m in m4_methods}
        sld_fit_b = {wi: sld_fit_draws[wi][fit_b] for wi in range(len(sld_windows))}
        cl_fit_b = {ci: fit_rare[fit_b][:, cluster_local_cols[ci]] for ci in range(len(clusters))}
        for lbi in range(n_cbins):
            res = _score_bin_obs(
                lbi,
                fit_rare[fit_b][:, rare_by_bin[lbi]],
                comm_fit[fit_b][:, comm_by_bin[lbi]],
                sld_fit_b,
                cl_fit_b,
                None,
                obs_mode="pseudohaploid",
            )
            for m in m4_methods:
                bg_scores[m][:, lbi] = res[m]

        # Score pseudohaploid heterozygous target bins landing on this chromosome
        trials_on_chrom = [
            (tk, d_i, b_i, b_local[t_bi])
            for tk, (d_i, b_i, t_bi) in enumerate(st.het_schedule[cname])
            if t_bi in b_local
        ]
        # Pre-generate column-shuffled donor pools for RP_Cluster_Shuffled (5 seeds per cluster)
        donor_fit_rare = fit_rare[fit_d]
        n_fd = len(fit_d)
        target_scores: dict[int, dict[str, float]] = {}

        def _mix_pseudohaploid(d_arr: np.ndarray, b_arr: np.ndarray, seed_tok: str) -> np.ndarray:
            rng_m = np.random.default_rng(_seed(seed_tok))
            pick_d = rng_m.random(d_arr.shape) < 0.5
            return np.where(pick_d, d_arr, b_arr).astype(np.int8)

        # Group by target local bin to vectorize cleanly
        by_tbin: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
        for tk, d_i, b_i, lbi in trials_on_chrom:
            by_tbin[lbi].append((tk, d_i, b_i))

        for lbi, items in by_tbin.items():
            d_idxs = np.array([x[1] for x in items], dtype=np.int64)
            b_idxs = np.array([x[2] for x in items], dtype=np.int64)
            d_global = fit_d[d_idxs]
            b_global = fit_b[b_idxs]

            # Consistent per-marker copy choice across overlapping layers using marker global column ID
            r_cols = rare_by_bin[lbi]
            c_cols = comm_by_bin[lbi]
            # Mix each trial cleanly using deterministic per-(trial, global_col) SHA-256 coin flip
            def _mix_cols(col_ids: np.ndarray, d_mat: np.ndarray, b_mat: np.ndarray) -> np.ndarray:
                out_m = np.empty_like(d_mat)
                if not len(col_ids):
                    return out_m
                col_list = col_ids.tolist()
                for ti, (tk, _, _) in enumerate(items):
                    prefix = f"het-coin-v1|{cname}|{tk}|"
                    pick_d = np.array(
                        [(sha256(f"{prefix}{c}".encode("ascii")).digest()[0] & 1) == 1 for c in col_list],
                        dtype=bool,
                    )
                    out_m[ti] = np.where(pick_d, d_mat[ti], b_mat[ti])
                return out_m

            rare_mix = _mix_cols(all_rare_cols[r_cols], fit_rare[d_global][:, r_cols], fit_rare[b_global][:, r_cols])
            comm_mix = _mix_cols(comm_cols[c_cols], comm_fit[d_global][:, c_cols], comm_fit[b_global][:, c_cols])

            # Needed short_ld windows & rare clusters (including any adjacent window touched by a combo in this bin)
            need_sld = set(sld_by_bin[lbi])
            need_cl = set(cl_by_bin[lbi])
            for li in lc_by_bin[lbi]:
                for ptype, pidx, _, _, _ in lc_meta[li]["parts_info"]:
                    if ptype == "sld":
                        need_sld.add(pidx)
                    else:
                        need_cl.add(pidx)

            sld_mix_map = {
                wi: _mix_cols(sld_windows[wi]["cols"], sld_fit_draws[wi][d_global], sld_fit_draws[wi][b_global])
                for wi in need_sld
            }
            cl_mix_map: dict[int, np.ndarray] = {}
            cl_shuf_map: dict[int, list[np.ndarray]] = {}
            for ci in need_cl:
                cl = clusters[ci]
                lidx = cluster_local_cols[ci]
                cl_mix_map[ci] = _mix_cols(cl.cols, fit_rare[d_global][:, lidx], fit_rare[b_global][:, lidx])
                sh_list = []
                for s_i in range(N_SHUFFLES):
                    rng_s = np.random.default_rng(_seed(f"m4-rp-shuf|{cname}|{chrom}|{ci}|{s_i}"))
                    sh_d = np.empty((len(items), cl.n_markers), dtype=np.int8)
                    for j in range(cl.n_markers):
                        perm = rng_s.permutation(n_fd)
                        sh_d[:, j] = donor_fit_rare[perm[d_idxs], lidx[j]]
                    sh_list.append(_mix_cols(cl.cols, sh_d, fit_rare[b_global][:, lidx]))
                cl_shuf_map[ci] = sh_list

            res = _score_bin_obs(lbi, rare_mix, comm_mix, sld_mix_map, cl_mix_map, cl_shuf_map, obs_mode="pseudohaploid")
            for ti, (tk, _, _) in enumerate(items):
                target_scores[tk] = {m: float(res[m][ti]) for m in m4_methods}

        # Companion diploid heterozygous check for EastAsia_in_NWEurope
        dip_bg = None
        dip_target = None
        if cname == "EastAsia_in_NWEurope":
            # Construct diploid background pairs (b1, b2) from distinct fit_b people, and diploid target (d, b1)
            def _to_dip(x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
                valid = (x1 >= 0) & (x2 >= 0)
                return np.where(valid, x1 + x2, -1).astype(np.int8)

            # Background diploid genotypes: pair each b_i with (b_i + 1) % n_fb (all distinct families!)
            b2_order = np.roll(fit_b, -1)
            dip_bg = {m: np.zeros((n_fb, n_cbins), dtype=np.float64) for m in m4_methods}
            sld_dip_b = {wi: _to_dip(sld_fit_draws[wi][fit_b], sld_fit_draws[wi][b2_order]) for wi in range(len(sld_windows))}
            cl_dip_b = {ci: _to_dip(fit_rare[fit_b][:, cluster_local_cols[ci]], fit_rare[b2_order][:, cluster_local_cols[ci]]) for ci in range(len(clusters))}
            for lbi in range(n_cbins):
                r_cols = rare_by_bin[lbi]
                c_cols = comm_by_bin[lbi]
                res_db = _score_bin_obs(
                    lbi,
                    _to_dip(fit_rare[fit_b][:, r_cols], fit_rare[b2_order][:, r_cols]),
                    _to_dip(comm_fit[fit_b][:, c_cols], comm_fit[b2_order][:, c_cols]),
                    sld_dip_b,
                    cl_dip_b,
                    None,
                    obs_mode="diploid",
                )
                for m in m4_methods:
                    dip_bg[m][:, lbi] = res_db[m]

            dip_target = {}
            dip_by_tbin: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
            for tk, (d_i, b_i, t_bi) in enumerate(st.diploid_schedule):
                if t_bi in b_local:
                    dip_by_tbin[b_local[t_bi]].append((tk, d_i, b_i))
            for lbi, items in dip_by_tbin.items():
                d_idxs = np.array([x[1] for x in items], dtype=np.int64)
                b_idxs = np.array([x[2] for x in items], dtype=np.int64)
                d_g, b_g = fit_d[d_idxs], fit_b[b_idxs]
                r_cols, c_cols = rare_by_bin[lbi], comm_by_bin[lbi]
                need_sld = set(sld_by_bin[lbi])
                need_cl = set(cl_by_bin[lbi])
                for li in lc_by_bin[lbi]:
                    for ptype, pidx, _, _, _ in lc_meta[li]["parts_info"]:
                        (need_sld if ptype == "sld" else need_cl).add(pidx)
                sld_dm = {wi: _to_dip(sld_fit_draws[wi][d_g], sld_fit_draws[wi][b_g]) for wi in need_sld}
                cl_dm = {}
                cl_dsh = {}
                for ci in need_cl:
                    cl = clusters[ci]
                    lidx = cluster_local_cols[ci]
                    cl_dm[ci] = _to_dip(fit_rare[d_g][:, lidx], fit_rare[b_g][:, lidx])
                    sh_l = []
                    for s_i in range(N_SHUFFLES):
                        rng_s = np.random.default_rng(_seed(f"m4-dip-shuf|{chrom}|{ci}|{s_i}"))
                        sh_d = np.empty((len(items), cl.n_markers), dtype=np.int8)
                        for j in range(cl.n_markers):
                            sh_d[:, j] = donor_fit_rare[rng_s.permutation(n_fd)[d_idxs], lidx[j]]
                        sh_l.append(_to_dip(sh_d, fit_rare[b_g][:, lidx]))
                    cl_dsh[ci] = sh_l
                res_dt = _score_bin_obs(
                    lbi,
                    _to_dip(fit_rare[d_g][:, r_cols], fit_rare[b_g][:, r_cols]),
                    _to_dip(comm_fit[d_g][:, c_cols], comm_fit[b_g][:, c_cols]),
                    sld_dm, cl_dm, cl_dsh, obs_mode="diploid",
                )
                for ti, (tk, _, _) in enumerate(items):
                    dip_target[tk] = {m: float(res_dt[m][ti]) for m in m4_methods}

        m4_out[cname] = {
            "bg_scores": bg_scores,
            "target_scores": target_scores,
            "dip_bg": dip_bg,
            "dip_target": dip_target,
        }

    return {
        "chrom": chrom,
        "m1_diag": m1_diag,
        "k_counts": dict(k_counts),
        "m2_rare_stats": m2_rare_stats,
        "m2_rare_hists": m2_rare_hists,
        "m2_sld_stats": m2_sld_stats,
        "m3_chrom": m3_chrom,
        "m4_out": m4_out,
        "chrom_bin_indices": chrom_bin_indices,
        "bin_has_rare": [len(cl_by_bin[i]) > 0 for i in range(n_cbins)],
        "bin_has_lc": [len(lc_by_bin[i]) > 0 for i in range(n_cbins)],
    }


def _parallel(fn, items, workers: int):
    if workers == 1:
        return [fn(x) for x in items]
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
        return list(pool.map(fn, items))


def _paired_rank_test(ranks_new: np.ndarray, ranks_ref: np.ndarray) -> dict[str, Any]:
    diff = ranks_ref - ranks_new  # positive = new is better (lower rank)
    wins = int((diff > 0).sum())
    ties = int((diff == 0).sum())
    losses = int((diff < 0).sum())
    nz = diff[diff != 0]
    p_val = float(wilcoxon(nz).pvalue) if len(nz) >= 6 else None
    return {
        "wins": wins,
        "ties": ties,
        "losses": losses,
        "median_rank_gain": round(float(np.median(diff)), 2),
        "mean_rank_gain": round(float(np.mean(diff)), 2),
        "wilcoxon_p": round(p_val, 8) if p_val is not None else None,
    }


def _summarize_cold_ranks(
    method_bg: dict[str, np.ndarray],
    method_target: dict[str, np.ndarray],
    schedule: list[tuple[int, int, int]],
    mask: np.ndarray | None = None,
) -> tuple[dict[str, dict[str, Any]], dict[str, np.ndarray]]:
    n_trials = len(schedule)
    n_bins = next(iter(method_bg.values())).shape[1]
    keep = np.ones(n_trials, dtype=bool) if mask is None else mask
    ranks_by_method: dict[str, np.ndarray] = {}
    summary: dict[str, dict[str, Any]] = {}

    for mname, bg_mat in method_bg.items():
        t_vec = method_target[mname]
        ranks = []
        aucs = []
        for tk in np.flatnonzero(keep).tolist():
            _, b_i, t_bi = schedule[tk]
            row = bg_mat[b_i].copy()
            val = float(t_vec[tk])
            row[t_bi] = val
            n_gt = int((row > val).sum())
            n_eq = int((row == val).sum())
            rank = n_gt + 0.5 * (n_eq + 1)
            ranks.append(rank)
            aucs.append(1.0 - (rank - 1.0) / max(n_bins - 1, 1))
        arr = np.array(ranks, dtype=np.float64)
        ranks_by_method[mname] = arr
        n_k = len(arr)
        summary[mname] = {
            "n_trials": n_k,
            "n_bins": n_bins,
            "median_rank": round(float(np.median(arr)), 2) if n_k else None,
            "mean_rank": round(float(np.mean(arr)), 2) if n_k else None,
            "mean_auc": round(float(np.mean(aucs)), 5) if n_k else None,
            "top1": int((arr <= 1.0).sum()),
            "top10": int((arr <= 10.0).sum()),
            "top25": int((arr <= 25.0).sum()),
        }
    return summary, ranks_by_method


def run_audit(args: argparse.Namespace) -> dict[str, Any]:
    global _STATE
    t0 = time.time()
    versions = toolkit_versions()
    if versions != TOOLKIT_PIN:
        raise ValueError(f"Expected pinned Discovery toolkit {TOOLKIT_PIN}, got {versions}")
    if not 1 <= args.workers <= 8:
        raise ValueError("Expected 1..8 workers")

    # Verify all pinned inputs
    if file_sha256(args.store / "manifest.json") != STORE_MANIFEST_PIN:
        raise ValueError("Store manifest digest does not match pinned atlas-catalog")
    for fname in ("merge_manifest.tsv", "panel.tsv", "panel.npz"):
        if file_sha256(args.panel_dir / fname) != PINS["catalog"][fname]:
            raise ValueError(f"Panel input mismatch: {fname}")
    if file_sha256(args.panel_dir / "markers.snp") != GRID:
        raise ValueError("markers.snp digest mismatch")

    print(f"[0.0s] Loading atlas-catalog and reconstructing pinned partition...", flush=True)
    store = AtlasStore.load(args.store, load_profiles=True)
    plan, census = build_catalog_partition(
        release_dir=args.release_dir,
        roster_path=args.panel_dir / "panel.tsv",
        markers_path=args.panel_dir / "markers.snp",
        chroms=CHROMS,
        expected_collection=COLLECTION,
        review_policy="catalog_with_udg_damage",
    )
    check_partition(store, plan)
    roles = plan["roles"]
    ref_entries = roles["reference"]
    cat_entries = roles["catalog"]
    fit_reps = representative_rows(roles["fit"])

    ref_rows = np.array([r[0] for r in ref_entries], dtype=np.int64)
    cat_rows = np.array([r[0] for r in cat_entries], dtype=np.int64)
    fit_rows = np.array([r[0] for r in fit_reps], dtype=np.int64)

    packed, roster, tv = load_packed_panel(args.panel_dir)
    positions, _ = physical_regions(args.panel_dir / "markers.snp")

    # Panel lookup indices inside cat_rows and fit_rows
    cat_panels_l: dict[str, list[int]] = defaultdict(list)
    for i, r in enumerate(cat_entries):
        cat_panels_l[roster[r[0]]["owning_panel"]].append(i)
    fit_panels_l: dict[str, list[int]] = defaultdict(list)
    for i, r in enumerate(fit_reps):
        fit_panels_l[roster[r[0]]["owning_panel"]].append(i)
    cat_panels = {k: np.array(v, dtype=np.int64) for k, v in cat_panels_l.items()}
    fit_panels = {k: np.array(v, dtype=np.int64) for k, v in fit_panels_l.items()}

    # Extract connected rare clusters, short_ld windows, and local_combinations from store
    clusters = extract_rare_clusters(store)
    clusters_by_chrom: dict[int, list[RareCluster]] = {c: [] for c in CHROMS}
    for cl in clusters:
        clusters_by_chrom[cl.chrom].append(cl)

    sld_groups = defaultdict(lambda: defaultdict(list))
    for v in store.vertices.values():
        if v.builder == "short_ld":
            sld_groups[v.chrom][(v.start_cm, v.end_cm)].append(v)

    sld_by_chrom: dict[int, list[dict[str, Any]]] = {c: [] for c in CHROMS}
    for c in CHROMS:
        for (s_cm, e_cm), grp in sorted(sld_groups[c].items()):
            ordered = sorted(grp, key=lambda v: v.metadata["template_rank"])
            payloads = [store.profiles[v.profile_digest] for v in ordered]
            cols = payloads[0]["cols"]
            p_ref = payloads[0]["p_ref"]
            seq = np.stack([p["seq"] for p in payloads])
            bps = [positions[int(col)] for col in cols.tolist()]
            mass = [v.eff_mass_fit for v in ordered]
            # Exact stored prior reconstruction (matching builders/populate.py)
            draws_cat_w = single_draws(unpack_dosage(packed, cat_rows, cols))
            n_sup = int(((draws_cat_w >= 0).sum(axis=1) >= MIN_OBS_WINDOW).sum())
            prior = np.r_[max(0.0, n_sup - sum(mass)), mass] + 1.0
            prior /= prior.sum()
            sld_by_chrom[c].append({
                "vids": [v.vertex_id for v in ordered],
                "start_cm": float(s_cm),
                "end_cm": float(e_cm),
                "cols": cols,
                "p_ref": p_ref,
                "seq": seq,
                "prior": prior,
                "bp_min": min(bps),
                "bp_max": max(bps),
            })

    lc_by_chrom: dict[int, list[dict[str, Any]]] = {c: [] for c in CHROMS}
    for vid, v in sorted(store.vertices.items()):
        if v.builder == "local_combination":
            parts = list(v.metadata["parts"])
            bps = []
            for p_vid in parts:
                pv = store.vertices[p_vid]
                if pv.builder == "short_ld":
                    cols = store.profiles[pv.profile_digest]["cols"]
                    bps.extend(positions[int(col)] for col in cols.tolist())
                else:
                    bps.extend(int(m["bp"]) for m in pv.metadata["markers"])
            lc_by_chrom[v.chrom].append({
                "vid": vid,
                "parts": parts,
                "search": v.metadata["support"]["search"],
                "mid_bp": int((min(bps) + max(bps)) // 2),
            })

    # Universal 4-Mb bin grid covering bins with >= 1 short_ld window
    bin_set: set[tuple[int, int]] = set()
    for c in CHROMS:
        for w in sld_by_chrom[c]:
            mid = (w["bp_min"] + w["bp_max"]) // 2
            bin_set.add((c, (mid // 1_000_000 // 4) * 4))
    all_bins = sorted(bin_set)
    bin_to_idx = {b: i for i, b in enumerate(all_bins)}
    print(f"[{time.time()-t0:.1f}s] Store loaded: {len(clusters)} rare clusters, {sum(len(v) for v in sld_by_chrom.values())} short_ld windows, {sum(len(v) for v in lc_by_chrom.values())} combos, {len(all_bins)} 4-Mb bins.", flush=True)

    # Pre-scan all eligible < 3% MAF transversions across 22 chromosomes for global MAF/cov matching
    _STATE = SharedState(
        packed, tv, positions, ref_rows, cat_rows, fit_rows, cat_panels, fit_panels,
        clusters_by_chrom, sld_by_chrom, lc_by_chrom, all_bins, bin_to_idx, {}, {}, [],
    )
    rare_scans = _parallel(_scan_rare_chrom, list(CHROMS), args.workers)
    total_rare = sum(len(r["cols"]) for r in rare_scans)
    if total_rare != 65451:
        raise ValueError(f"Expected 65,451 reference-eligible <3% rare TVs, got {total_rare}")

    # Compute global 20-quantile MAF and 10-quantile coverage edges strictly on reference
    all_maf_g = np.concatenate([r["maf"] for r in rare_scans])
    all_cov_g = np.concatenate([r["cov"] for r in rare_scans])
    maf_edges = np.quantile(all_maf_g, np.linspace(0.0, 1.0, 21)[1:-1])
    cov_edges = np.quantile(all_cov_g, np.linspace(0.0, 1.0, 11)[1:-1])

    rare_meta: dict[int, dict[str, Any]] = {}
    atlas_maf_all, atlas_cov_all = [], []
    matched_maf_all = [[] for _ in range(N_MATCHED_DRAWS)]
    matched_cov_all = [[] for _ in range(N_MATCHED_DRAWS)]

    for r in rare_scans:
        c = r["chrom"]
        col_map = {int(col): i for i, col in enumerate(r["cols"].tolist())}
        a_cols = sorted({int(col) for cl in clusters_by_chrom[c] for col in cl.cols.tolist()})
        atlas_local = np.array([col_map[col] for col in a_cols], dtype=np.int64)
        is_a = np.zeros(len(r["cols"]), dtype=bool)
        is_a[atlas_local] = True
        non_atlas_local = np.flatnonzero(~is_a)
        m_bin = np.searchsorted(maf_edges, r["maf"])
        c_bin = np.searchsorted(cov_edges, r["cov"])
        matched_locals = _match_random_rare_chrom(atlas_local, non_atlas_local, m_bin, c_bin, c, N_MATCHED_DRAWS)
        rare_meta[c] = {
            **r,
            "atlas_local": atlas_local,
            "matched_locals": matched_locals,
        }
        atlas_maf_all.append(r["maf"][atlas_local])
        atlas_cov_all.append(r["cov"][atlas_local])
        for k in range(N_MATCHED_DRAWS):
            matched_maf_all[k].append(r["maf"][matched_locals[k]])
            matched_cov_all[k].append(r["cov"][matched_locals[k]])

    a_maf = np.concatenate(atlas_maf_all)
    a_cov = np.concatenate(atlas_cov_all)
    match_quality = {
        "n_all_rare": int(total_rare),
        "n_atlas_rare": int(len(a_maf)),
        "atlas_ref_maf_mean": round(float(a_maf.mean()), 6),
        "atlas_ref_maf_median": round(float(np.median(a_maf)), 6),
        "atlas_ref_cov_mean": round(float(a_cov.mean()), 6),
        "all_rare_ref_maf_mean": round(float(all_maf_g.mean()), 6),
        "all_rare_ref_cov_mean": round(float(all_cov_g.mean()), 6),
        "draws": [],
    }
    for k in range(N_MATCHED_DRAWS):
        mm = np.concatenate(matched_maf_all[k])
        mc = np.concatenate(matched_cov_all[k])
        match_quality["draws"].append({
            "draw": k,
            "ref_maf_mean": round(float(mm.mean()), 6),
            "ref_maf_median": round(float(np.median(mm)), 6),
            "ref_cov_mean": round(float(mc.mean()), 6),
            "ks_maf": round(float(ks_2samp(a_maf, mm).statistic), 6),
            "ks_cov": round(float(ks_2samp(a_cov, mc).statistic), 6),
        })
    print(f"[{time.time()-t0:.1f}s] Module 1 matched controls verified: max KS_maf={max(d['ks_maf'] for d in match_quality['draws']):.4f}, max KS_cov={max(d['ks_cov'] for d in match_quality['draws']):.4f}", flush=True)

    # Deterministic trial schedules for Module 4
    het_schedule: dict[str, list[tuple[int, int, int]]] = {}
    for cname, d_panels, b_panels in HET_CONTRASTS:
        n_d = sum(len(fit_panels[p]) for p in d_panels)
        n_b = sum(len(fit_panels[p]) for p in b_panels)
        rng_t = np.random.default_rng(_seed(f"het-schedule-v1|{cname}"))
        bins_perm = rng_t.permutation(len(all_bins))
        sched = []
        for tk in range(N_HET_TRIALS):
            d_i = int(rng_t.integers(0, n_d))
            b_i = int(rng_t.integers(0, n_b))
            t_bi = int(bins_perm[tk % len(all_bins)])
            sched.append((d_i, b_i, t_bi))
        het_schedule[cname] = sched
    diploid_schedule = list(het_schedule["EastAsia_in_NWEurope"])

    # Fit LOCO PCA on reference and project held-out fit_reps (for Module 3 residualized AUC)
    print(f"[{time.time()-t0:.1f}s] Fitting LOCO PC1..PC10 on reference ({len(ref_rows)} people)...", flush=True)
    loco_suite = fit_loco_pca_suite(packed, tv, ref_rows, CHROMS)
    fit_loco_pcs = {}
    for c in CHROMS:
        pcs_c, _ = project_pca_ridge(packed, fit_rows, loco_suite[c])
        fit_loco_pcs[c] = pcs_c
    # Genome-wide mean PCs across LOCO models for genome-wide residualized AUC
    fit_mean_pcs = np.mean(np.stack([fit_loco_pcs[c] for c in CHROMS], axis=0), axis=0)

    _STATE.rare_meta = rare_meta
    _STATE.het_schedule = het_schedule
    _STATE.diploid_schedule = diploid_schedule

    print(f"[{time.time()-t0:.1f}s] Evaluating Modules 1-4 across 22 autosomes ({args.workers} workers)...", flush=True)
    chrom_results = _parallel(_eval_chromosome, list(CHROMS), args.workers)
    _STATE = None
    print(f"[{time.time()-t0:.1f}s] Chromosome evaluation complete; aggregating results...", flush=True)

    # --- Aggregate Module 1 held-out coverage check ---
    a_fcov = sum(r["m1_diag"]["atlas_fit_cov_sum"] for r in chrom_results) / match_quality["n_atlas_rare"]
    match_quality["atlas_fit_cov_mean"] = round(a_fcov, 6)
    for k in range(N_MATCHED_DRAWS):
        m_fcov = sum(r["m1_diag"]["matched_fit_cov_sums"][k] for r in chrom_results) / match_quality["n_atlas_rare"]
        match_quality["draws"][k]["fit_cov_mean"] = round(m_fcov, 6)

    # --- Aggregate Module 2: Unsupervised LOO Masked Allele Prediction ---
    k_total = Counter()
    m2_rare_acc: dict[str, dict[str, float | int]] = {}
    m2_rare_hist_acc: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    m2_sld_acc: dict[str, dict[str, float | int]] = {}
    for r in chrom_results:
        k_total.update(r["k_counts"])
        for k, st_d in r["m2_rare_stats"].items():
            _merge_bin_stats(m2_rare_acc, k, st_d)
        for k, (ph, nh) in r["m2_rare_hists"].items():
            if k not in m2_rare_hist_acc:
                m2_rare_hist_acc[k] = (ph.copy(), nh.copy())
            else:
                m2_rare_hist_acc[k] = (m2_rare_hist_acc[k][0] + ph, m2_rare_hist_acc[k][1] + nh)
        for k, st_d in r["m2_sld_stats"].items():
            _merge_bin_stats(m2_sld_acc, k, st_d)

    m2_rare_summary = {}
    for k, st_d in sorted(m2_rare_acc.items()):
        row = _finalize_brier(st_d)
        if k in m2_rare_hist_acc:
            auc_v = _auc_from_hist(*m2_rare_hist_acc[k])
            row["auc"] = round(auc_v, 6) if auc_v is not None else None
        m2_rare_summary[k] = row
    m2_sld_summary = {k: _finalize_brier(st_d) for k, st_d in sorted(m2_sld_acc.items())}

    # --- Aggregate Module 3: Pure Ancient Regional Separation (12 held-out pairs) ---
    m3_summary: list[dict[str, Any]] = []
    for pidx, (pa_name, pb_name) in enumerate(REGIONAL_PAIRS):
        fa = fit_panels[pa_name]
        fb = fit_panels[pb_name]
        fab = np.r_[fa, fb]
        y = np.r_[np.ones(len(fa), dtype=np.float64), np.zeros(len(fb), dtype=np.float64)]
        pcs_gw = fit_mean_pcs[fab]

        # Sum genome-wide LLRs & also record mean per-chromosome AUC (avoids genome-wide saturation)
        gw_scores: dict[str, np.ndarray] = {}
        per_chr_aucs: dict[str, list[float]] = defaultdict(list)
        for r in chrom_results:
            c_dict = r["m3_chrom"][pidx]
            for mname, vec in c_dict.items():
                gw_scores[mname] = vec.copy() if mname not in gw_scores else (gw_scores[mname] + vec)
                if np.any(vec != 0.0):
                    per_chr_aucs[mname].append(float(auc_score(y, vec)))

        pair_metrics: dict[str, dict[str, float | None]] = {}
        # LOCO PCA M0 baseline (simple ridge via lstsq on catalog mean PCs -> fit)
        # Compute directly from fit_mean_pcs via 1-step linear discriminant trained on catalog?
        # Even cleaner: score each model's raw genome-wide AUC, LOCO-residualized AUC, and mean per-chrom AUC!
        for mname, vec in sorted(gw_scores.items()):
            res_vec = _residualize_scores(vec, pcs_gw)
            pair_metrics[mname] = {
                "gw_auc": round(float(auc_score(y, vec)), 5),
                "gw_res_auc": round(float(auc_score(y, res_vec)), 5),
                "mean_chr_auc": round(float(np.mean(per_chr_aucs[mname])), 5) if per_chr_aucs[mname] else None,
            }

        # Collapse 5-draw matched rare and 5-seed shuffles into mean/sd summaries
        def _collapse(prefix: str, suffix: str, count: int) -> dict[str, float]:
            keys = [f"{prefix}_{i}{suffix}" for i in range(count)]
            gws = [pair_metrics[k]["gw_auc"] for k in keys]
            ress = [pair_metrics[k]["gw_res_auc"] for k in keys]
            chrs = [pair_metrics[k]["mean_chr_auc"] for k in keys]
            return {
                "gw_auc_mean": round(float(np.mean(gws)), 5),
                "gw_auc_sd": round(float(np.std(gws, ddof=1)), 5),
                "gw_res_auc_mean": round(float(np.mean(ress)), 5),
                "mean_chr_auc_mean": round(float(np.mean(chrs)), 5),
                "mean_chr_auc_sd": round(float(np.std(chrs, ddof=1)), 5),
            }

        pair_metrics["MatchedRare_Mean"] = _collapse("MatchedRare", "_SingleSNP", N_MATCHED_DRAWS)
        pair_metrics["RP_Cluster_Shuffled_Mean"] = _collapse("RP_Cluster_Shuffled", "", N_SHUFFLES)
        pair_metrics["LC_HMM_Shuffled_Mean"] = _collapse("LC_HMM_Shuffled", "", N_SHUFFLES)

        m3_summary.append({
            "pair": f"{pa_name}__vs__{pb_name}",
            "n_cat_a": int(len(cat_panels[pa_name])),
            "n_cat_b": int(len(cat_panels[pb_name])),
            "n_fit_a": int(len(fa)),
            "n_fit_b": int(len(fb)),
            "metrics": pair_metrics,
        })

    # --- Aggregate Module 4: Cold Genome-Wide 4-Mb Heterozygous Rediscovery ---
    n_bins = len(all_bins)
    bin_has_rare = np.zeros(n_bins, dtype=bool)
    bin_has_lc = np.zeros(n_bins, dtype=bool)
    for r in chrom_results:
        for bi, hr, hl in zip(r["chrom_bin_indices"], r["bin_has_rare"], r["bin_has_lc"]):
            bin_has_rare[bi] = hr
            bin_has_lc[bi] = hl

    m4_summary: dict[str, Any] = {
        "n_bins": n_bins,
        "bins_with_rare_cluster": int(bin_has_rare.sum()),
        "bins_with_local_combo": int(bin_has_lc.sum()),
        "contrasts": {},
    }

    def _assemble_m4(cname: str, sched: list[tuple[int, int, int]], diploid: bool = False) -> dict[str, Any]:
        bg_key = "dip_bg" if diploid else "bg_scores"
        tg_key = "dip_target" if diploid else "target_scores"
        first_bg = chrom_results[0]["m4_out"][cname][bg_key]
        mnames = sorted(first_bg.keys())
        n_fb = first_bg[mnames[0]].shape[0]
        full_bg = {m: np.zeros((n_fb, n_bins), dtype=np.float64) for m in mnames}
        full_tg = {m: np.zeros(len(sched), dtype=np.float64) for m in mnames}

        for r in chrom_results:
            c_bins = r["chrom_bin_indices"]
            c_bg = r["m4_out"][cname][bg_key]
            c_tg = r["m4_out"][cname][tg_key]
            for m in mnames:
                full_bg[m][:, c_bins] = c_bg[m]
            for tk, md in c_tg.items():
                for m in mnames:
                    full_tg[m][tk] = md[m]

        # Add multi-scale combined methods cleanly on the exact same bins
        combos = {
            "CommonTV_Plus_RPSingle": ("CommonTV_CopyAware", "RP_SingleSNP_CopyAware"),
            "CommonTV_Plus_RPCluster": ("CommonTV_CopyAware", "RP_Cluster_CopyAware"),
            "CommonTV_Plus_AllRare": ("CommonTV_CopyAware", "AllRare_CopyAware"),
            "ShortLD2_Plus_RPCluster": ("ShortLD_2Copy", "RP_Cluster_CopyAware"),
        }
        for k in range(N_MATCHED_DRAWS):
            combos[f"CommonTV_Plus_MatchedRare_{k}"] = ("CommonTV_CopyAware", f"MatchedRare_{k}_CopyAware")
        for new_m, (m_a, m_b) in combos.items():
            full_bg[new_m] = full_bg[m_a] + full_bg[m_b]
            full_tg[new_m] = full_tg[m_a] + full_tg[m_b]

        rare_mask = np.array([bin_has_rare[t_bi] for _, _, t_bi in sched], dtype=bool)
        lc_mask = np.array([bin_has_lc[t_bi] for _, _, t_bi in sched], dtype=bool)

        all_sum, all_ranks = _summarize_cold_ranks(full_bg, full_tg, sched, None)
        rare_sum, rare_ranks = _summarize_cold_ranks(full_bg, full_tg, sched, rare_mask)
        lc_sum, lc_ranks = _summarize_cold_ranks(full_bg, full_tg, sched, lc_mask)

        # Average rank vectors across 5 matched rare draws & 5 shuffles for paired comparisons
        mr_mean_ranks = np.mean(
            np.stack([all_ranks[f"MatchedRare_{k}_CopyAware"] for k in range(N_MATCHED_DRAWS)], axis=0), axis=0
        )
        cmr_mean_ranks = np.mean(
            np.stack([all_ranks[f"CommonTV_Plus_MatchedRare_{k}"] for k in range(N_MATCHED_DRAWS)], axis=0), axis=0
        )
        mr_rare_ranks = np.mean(
            np.stack([rare_ranks[f"MatchedRare_{k}_CopyAware"] for k in range(N_MATCHED_DRAWS)], axis=0), axis=0
        )
        shuf_all_ranks = np.mean(
            np.stack([all_ranks[f"RP_Cluster_Shuffled_{s}"] for s in range(N_SHUFFLES)], axis=0), axis=0
        )
        shuf_rare_ranks = np.mean(
            np.stack([rare_ranks[f"RP_Cluster_Shuffled_{s}"] for s in range(N_SHUFFLES)], axis=0), axis=0
        )

        # Key pre-registered paired rank comparisons
        paired = {
            "all_AtlasRare_vs_MatchedRare": _paired_rank_test(all_ranks["RP_SingleSNP_CopyAware"], mr_mean_ranks),
            "all_AllRare_vs_AtlasRare": _paired_rank_test(all_ranks["AllRare_CopyAware"], all_ranks["RP_SingleSNP_CopyAware"]),
            "all_RPCluster_vs_RPBinary": _paired_rank_test(all_ranks["RP_Cluster_CopyAware"], all_ranks["RP_Binary_LLR"]),
            "all_RPCluster_vs_RPSingle": _paired_rank_test(all_ranks["RP_Cluster_CopyAware"], all_ranks["RP_SingleSNP_CopyAware"]),
            "all_RPCluster_vs_RPShuffled": _paired_rank_test(all_ranks["RP_Cluster_CopyAware"], shuf_all_ranks),
            "rarebin_RPCluster_vs_RPSingle": _paired_rank_test(rare_ranks["RP_Cluster_CopyAware"], rare_ranks["RP_SingleSNP_CopyAware"]),
            "rarebin_RPCluster_vs_RPShuffled": _paired_rank_test(rare_ranks["RP_Cluster_CopyAware"], shuf_rare_ranks),
            "rarebin_AtlasRare_vs_MatchedRare": _paired_rank_test(rare_ranks["RP_SingleSNP_CopyAware"], mr_rare_ranks),
            "all_CommonPlusRPCluster_vs_CommonOnly": _paired_rank_test(all_ranks["CommonTV_Plus_RPCluster"], all_ranks["CommonTV_CopyAware"]),
            "all_CommonPlusRPCluster_vs_CommonPlusRPSingle": _paired_rank_test(all_ranks["CommonTV_Plus_RPCluster"], all_ranks["CommonTV_Plus_RPSingle"]),
            "all_CommonPlusRPSingle_vs_CommonPlusMatched": _paired_rank_test(all_ranks["CommonTV_Plus_RPSingle"], cmr_mean_ranks),
            "all_CommonPlusAllRare_vs_CommonPlusRPCluster": _paired_rank_test(all_ranks["CommonTV_Plus_AllRare"], all_ranks["CommonTV_Plus_RPCluster"]),
            "all_ShortLD2_vs_ShortLD1": _paired_rank_test(all_ranks["ShortLD_2Copy"], all_ranks["ShortLD_1Copy"]),
            "all_ShortLD2_vs_CommonTV": _paired_rank_test(all_ranks["ShortLD_2Copy"], all_ranks["CommonTV_CopyAware"]),
            "lcbin_LCHMM_vs_LCBinary": _paired_rank_test(lc_ranks["LC_HMM_2Copy"], lc_ranks["LC_Binary"]),
            "lcbin_LCHMM_vs_LCProduct": _paired_rank_test(lc_ranks["LC_HMM_2Copy"], lc_ranks["LC_Product"]),
            "lcbin_LCHMM_vs_LCAdditive2": _paired_rank_test(lc_ranks["LC_HMM_2Copy"], lc_ranks["LC_Additive_2Copy"]),
            "lcbin_LCHMM_vs_LCSingleSNP": _paired_rank_test(lc_ranks["LC_HMM_2Copy"], lc_ranks["LC_SingleSNP_CopyAware"]),
        }

        # Add MatchedRare & Shuffled mean summaries
        for target_dict in (all_sum, rare_sum):
            for keys, out_name in (
                ([f"MatchedRare_{k}_CopyAware" for k in range(N_MATCHED_DRAWS)], "MatchedRare_Mean_CopyAware"),
                ([f"CommonTV_Plus_MatchedRare_{k}" for k in range(N_MATCHED_DRAWS)], "CommonTV_Plus_MatchedRare_Mean"),
                ([f"RP_Cluster_Shuffled_{s}" for s in range(N_SHUFFLES)], "RP_Cluster_Shuffled_Mean"),
            ):
                target_dict[out_name] = {
                    "n_trials": target_dict[keys[0]]["n_trials"],
                    "n_bins": n_bins,
                    "median_rank_mean": round(float(np.mean([target_dict[k]["median_rank"] for k in keys])), 2),
                    "mean_rank_mean": round(float(np.mean([target_dict[k]["mean_rank"] for k in keys])), 2),
                    "mean_auc_mean": round(float(np.mean([target_dict[k]["mean_auc"] for k in keys])), 5),
                    "top10_mean": round(float(np.mean([target_dict[k]["top10"] for k in keys])), 2),
                    "top25_mean": round(float(np.mean([target_dict[k]["top25"] for k in keys])), 2),
                }

        return {
            "all_trials": all_sum,
            "rare_covered_trials": rare_sum,
            "lc_covered_trials": lc_sum,
            "paired_tests": paired,
        }

    for cname, _, _ in HET_CONTRASTS:
        m4_summary["contrasts"][cname] = _assemble_m4(cname, het_schedule[cname], diploid=False)
    m4_summary["diploid_EastAsia_in_NWEurope"] = _assemble_m4("EastAsia_in_NWEurope", diploid_schedule, diploid=True)

    report = {
        "pins": {
            "store_manifest": STORE_MANIFEST_PIN,
            "collection": COLLECTION,
            "merge_manifest": PINS["catalog"]["merge_manifest.tsv"],
            "panel_tsv": PINS["catalog"]["panel.tsv"],
            "panel_npz": PINS["catalog"]["panel.npz"],
            "markers_snp": GRID,
        },
        "environment": {
            "pattern_atlas": __version__,
            "toolkit": versions,
            "numpy": np.__version__,
            "python": sys.version.split()[0],
        },
        "roster": {
            "reference": int(len(ref_rows)),
            "catalog": int(len(cat_rows)),
            "fit_total": int(len(roles["fit"])),
            "fit_family_reps": int(len(fit_rows)),
            "rare_clusters": int(len(clusters)),
            "rare_clusters_by_k": {str(k): int(v) for k, v in sorted(k_total.items())},
        },
        "module1_matched_control": match_quality,
        "module2_unsupervised_loo": {
            "rare_clusters": m2_rare_summary,
            "short_ld": m2_sld_summary,
        },
        "module3_regional_separation": m3_summary,
        "module4_cold_heterozygous": m4_summary,
    }
    print(f"[{time.time()-t0:.1f}s] Audit complete.", flush=True)
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args(argv)
    report = run_audit(args)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(report) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
