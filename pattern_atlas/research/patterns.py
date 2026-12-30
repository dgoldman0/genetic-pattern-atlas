"""Chromosome indexes and reusable catalog pattern scoring for short templates, rare clusters and local combinations."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import multiprocessing
from typing import Any, Iterable

import numpy as np

from .. import AtlasStore
from ..adapters.discovery import in_masked_region, unpack_dosage
from ..builders.inputs import CHROMS, grouped_templates
from ..models.recognition import (
    RareCluster,
    chain_target_posterior,
    extract_rare_clusters,
    fit_chain_model,
    fit_rare_cluster,
    fit_short_ld_two_copy,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from ..models.short_ld import MIN_OBS_WINDOW, single_draws


@dataclass(frozen=True)
class PatternIndex:
    clusters: dict[int, list[RareCluster]]
    windows: dict[int, list[dict[str, Any]]]
    combinations: dict[int, list[dict[str, Any]]]


def index_patterns(store: AtlasStore) -> PatternIndex:
    """Preserve template ranks, map order and the constituent order of each combination."""
    clusters = {c: [] for c in CHROMS}
    for cluster in extract_rare_clusters(store):
        clusters[cluster.chrom].append(cluster)

    groups = grouped_templates(store)
    windows = {c: [] for c in CHROMS}
    for chrom in CHROMS:
        for (start, end), group in sorted(groups[chrom].items()):
            ordered = sorted(group, key=lambda v: v.metadata["template_rank"])
            payloads = [store.profiles[v.profile_digest] for v in ordered]
            first = payloads[0]
            for data in payloads[1:]:
                if not all(np.array_equal(first[k], data[k]) for k in ("cols", "p_ref")):
                    raise ValueError(f"Template grid mismatch at chromosome {chrom}, {start}-{end} cM")
            windows[chrom].append({
                "vids": [v.vertex_id for v in ordered],
                "start_cm": float(start),
                "end_cm": float(end),
                "cols": first["cols"],
                "p_ref": first["p_ref"],
                "seq": np.stack([p["seq"] for p in payloads]),
            })

    combinations = {c: [] for c in CHROMS}
    for vid, v in sorted(store.vertices.items()):
        if v.builder == "local_combination":
            combinations[v.chrom].append({
                "vid": vid,
                "parts": list(v.metadata["parts"]),
                "search": v.metadata["support"]["search"],
            })
    return PatternIndex(clusters, windows, combinations)


def mapped_windows(
    patterns: PatternIndex, positions: dict[int, int], regions: dict[int, int],
) -> dict[int, list[dict[str, Any]]]:
    """Attach coordinates to ranked windows whose mapped markers share one region."""
    result: dict[int, list[dict[str, Any]]] = {chrom: [] for chrom in patterns.windows}
    for chrom, windows in patterns.windows.items():
        for window in windows:
            cols = [int(c) for c in window["cols"]]
            mapped = [c for c in cols if c in positions]
            sides = {regions.get(c, 0) for c in mapped}
            if len(sides) != 1 or min(sides) < 0:
                continue
            bps = [positions[c] for c in mapped]
            result[chrom].append({
                **window, "cols": cols, "start_bp": min(bps), "end_bp": max(bps),
                "side": next(iter(sides)), "n_templates": len(window["vids"]),
                "p_ref": np.asarray(window["p_ref"], dtype=np.float64),
            })
    return result


@dataclass(frozen=True)
class PatternScoreBlock:
    """Aligned carrier posteriors, observability masks, and call fractions for scored catalog patterns."""

    pattern_ids: tuple[str, ...]
    chroms: np.ndarray
    tiers: tuple[str, ...]
    start_bp: np.ndarray
    end_bp: np.ndarray
    n_markers: np.ndarray
    posterior: np.ndarray       # (N, P) float32 P(Z >= 1 | x), NaN when unobserved
    observed: np.ndarray        # (N, P) bool pattern-specific observability gate
    call_fraction: np.ndarray   # (N, P) float32 fraction of markers called
    minor_count: np.ndarray     # (N, P) int16 observed minor calls (-1 for local_combination)
    specs: tuple[dict[str, Any], ...] = ()


def fit_and_score_chrom(
    packed: np.ndarray,
    panel_rows: np.ndarray,
    train_idx: np.ndarray,
    chrom: int,
    windows: list[dict[str, Any]],
    clusters: list[RareCluster],
    combinations: list[dict[str, Any]],
    positions: dict[int, int],
    *,
    include_rare_clusters: bool = True,
    include_local_combinations: bool = True,
    min_cluster_markers: int = 2,
    min_cluster_called: int = 1,
    min_window_obs: int = MIN_OBS_WINDOW,
    max_cluster_k: int = 2,
    return_specs: bool = False,
) -> PatternScoreBlock:
    """Fit catalog-only two-copy & chain models on one chromosome and score `panel_rows`."""
    n = len(panel_rows)
    pat_ids: list[str] = []
    tiers: list[str] = []
    s_bps: list[int] = []
    e_bps: list[int] = []
    n_mks: list[int] = []
    p_cols: list[np.ndarray] = []
    o_cols: list[np.ndarray] = []
    cf_cols: list[np.ndarray] = []
    mc_cols: list[np.ndarray] = []
    specs: list[dict[str, Any]] = []

    sld_vid: dict[str, tuple[dict[str, Any], int]] = {}
    if include_local_combinations:
        for w in windows:
            cols = np.asarray(w["cols"], dtype=np.int64)
            sb, eb = int(positions[int(cols[0])]), int(positions[int(cols[-1])])
            if in_masked_region(chrom, sb, eb):
                continue
            dr = single_draws(unpack_dosage(packed, panel_rows, cols))
            mod = fit_short_ld_two_copy(dr[train_idx], w["seq"], w["p_ref"])
            w_rec = {
                "model": mod,
                "draws": dr,
                "start_cm": float(w["start_cm"]),
                "end_cm": float(w["end_cm"]),
                "start_bp": sb,
                "end_bp": eb,
                "n_markers": int(len(cols)),
            }
            for rnk, vid in enumerate(w["vids"]):
                sld_vid[vid] = (w_rec, rnk)

    if include_rare_clusters:
        for cl in clusters:
            if len(cl.cols) < min_cluster_markers:
                continue
            sb, eb = int(cl.bps[0]), int(cl.bps[-1])
            if in_masked_region(chrom, sb, eb):
                continue
            dr = polarize_minor_draws(single_draws(unpack_dosage(packed, panel_rows, cl.cols)), cl.minor_draws)
            mod = fit_rare_cluster(dr[train_idx], cl.p_ref_minor, max_k=max_cluster_k)
            post = two_copy_carrier_posterior(dr, mod, mode="pseudohaploid")
            n_called = (dr >= 0).sum(axis=1)
            obs = n_called >= min_cluster_called
            cf = (n_called / float(len(cl.cols))).astype(np.float32)
            n_minor = (dr == 1).sum(axis=1).astype(np.int16)
            for k_i in range(mod.n_states - 1):
                pat_ids.append(f"{cl.cluster_id}:h{k_i + 1}")
                tiers.append("rare_pair")
                s_bps.append(sb)
                e_bps.append(eb)
                n_mks.append(int(len(cl.cols)))
                p_cols.append(post[:, k_i].astype(np.float32))
                o_cols.append(obs)
                cf_cols.append(cf)
                mc_cols.append(n_minor)
                if return_specs:
                    specs.append({
                        "kind": "rare_pair",
                        "model": mod,
                        "state_idx": k_i + 1,
                        "draws": dr,
                    })

    if include_local_combinations:
        for lc in combinations:
            pvs = lc["parts"]
            if len(pvs) < 2 or not all(pv in sld_vid for pv in pvs):
                continue
            pms, pds, tss, scs, ecs, bps, part_obs = [], [], [], [], [], [], []
            n_mk = 0
            for pv in pvs:
                w_rec, rnk = sld_vid[pv]
                pms.append(w_rec["model"])
                pds.append(w_rec["draws"])
                tss.append(rnk + 1)
                scs.append(w_rec["start_cm"])
                ecs.append(w_rec["end_cm"])
                bps.extend([w_rec["start_bp"], w_rec["end_bp"]])
                part_obs.append((w_rec["draws"] >= 0).sum(axis=1) >= min_window_obs)
                n_mk += w_rec["n_markers"]
            sb, eb = min(bps), max(bps)
            if in_masked_region(chrom, sb, eb):
                continue
            gaps = [max(0.05, scs[i + 1] - ecs[i]) for i in range(len(pms) - 1)]
            ch_mod = fit_chain_model([d[train_idx] for d in pds], pms, gaps)
            pv_post = chain_target_posterior(pds, ch_mod, tss, mode="pseudohaploid").astype(np.float32)
            obs = (np.sum(part_obs, axis=0) >= 2) & np.isfinite(pv_post)
            cf = np.mean([(d >= 0).mean(axis=1) for d in pds], axis=0).astype(np.float32)
            pat_ids.append(f"lc:{lc['vid']}")
            tiers.append("local_combination")
            s_bps.append(sb)
            e_bps.append(eb)
            n_mks.append(n_mk)
            p_cols.append(pv_post)
            o_cols.append(obs)
            cf_cols.append(cf)
            mc_cols.append(np.full(n, -1, dtype=np.int16))
            if return_specs:
                specs.append({
                    "kind": "local_combination",
                    "model": ch_mod,
                    "target_states": tuple(tss),
                    "part_draws": pds,
                })

    if p_cols:
        post_mat = np.column_stack(p_cols)
        obs_mat = np.column_stack(o_cols)
        cf_mat = np.column_stack(cf_cols)
        mc_mat = np.column_stack(mc_cols)
    else:
        post_mat = np.empty((n, 0), dtype=np.float32)
        obs_mat = np.empty((n, 0), dtype=bool)
        cf_mat = np.empty((n, 0), dtype=np.float32)
        mc_mat = np.empty((n, 0), dtype=np.int16)

    return PatternScoreBlock(
        pattern_ids=tuple(pat_ids),
        chroms=np.full(len(pat_ids), chrom, dtype=np.int32),
        tiers=tuple(tiers),
        start_bp=np.asarray(s_bps, dtype=np.int64),
        end_bp=np.asarray(e_bps, dtype=np.int64),
        n_markers=np.asarray(n_mks, dtype=np.int32),
        posterior=post_mat,
        observed=obs_mat,
        call_fraction=cf_mat,
        minor_count=mc_mat,
        specs=tuple(specs),
    )


_SCORE_CTX: dict[str, Any] = {}


def _score_chrom_worker(chrom: int) -> PatternScoreBlock:
    ctx = _SCORE_CTX
    return fit_and_score_chrom(
        ctx["packed"],
        ctx["panel_rows"],
        ctx["train_idx"],
        chrom,
        ctx["patterns"].windows[chrom],
        ctx["patterns"].clusters[chrom],
        ctx["patterns"].combinations[chrom],
        ctx["positions"],
        include_rare_clusters=ctx["include_rare_clusters"],
        include_local_combinations=ctx["include_local_combinations"],
        min_cluster_markers=ctx["min_cluster_markers"],
        min_cluster_called=ctx["min_cluster_called"],
        min_window_obs=ctx["min_window_obs"],
        max_cluster_k=ctx["max_cluster_k"],
        return_specs=ctx["return_specs"],
    )


def score_catalog_patterns(
    data: Any,
    *,
    chroms: Iterable[int] = CHROMS,
    workers: int = 1,
    include_rare_clusters: bool = True,
    include_local_combinations: bool = True,
    min_cluster_markers: int = 2,
    min_cluster_called: int = 1,
    min_window_obs: int = MIN_OBS_WINDOW,
    max_cluster_k: int = 2,
    return_specs: bool = False,
) -> PatternScoreBlock:
    """Fit catalog-only pattern models across `chroms` and return aligned cohort matrices."""
    target = tuple(int(c) for c in chroms)
    patterns = index_patterns(data.store)
    _SCORE_CTX.clear()
    _SCORE_CTX.update({
        "packed": data.packed,
        "panel_rows": data.cohort.panel_rows,
        "train_idx": data.cohort.catalog,
        "patterns": patterns,
        "positions": data.positions,
        "include_rare_clusters": include_rare_clusters,
        "include_local_combinations": include_local_combinations,
        "min_cluster_markers": min_cluster_markers,
        "min_cluster_called": min_cluster_called,
        "min_window_obs": min_window_obs,
        "max_cluster_k": max_cluster_k,
        "return_specs": return_specs,
    })
    try:
        if workers > 1 and len(target) > 1:
            mp_ctx = multiprocessing.get_context("fork")
            with ProcessPoolExecutor(max_workers=workers, mp_context=mp_ctx) as ex:
                blocks = list(ex.map(_score_chrom_worker, target))
        else:
            blocks = [_score_chrom_worker(c) for c in target]
    finally:
        _SCORE_CTX.clear()

    n = len(data.cohort.panel_rows)
    nonempty = [b for b in blocks if b.posterior.shape[1] > 0]
    if not nonempty:
        return PatternScoreBlock(
            pattern_ids=(),
            chroms=np.empty(0, dtype=np.int32),
            tiers=(),
            start_bp=np.empty(0, dtype=np.int64),
            end_bp=np.empty(0, dtype=np.int64),
            n_markers=np.empty(0, dtype=np.int32),
            posterior=np.empty((n, 0), dtype=np.float32),
            observed=np.empty((n, 0), dtype=bool),
            call_fraction=np.empty((n, 0), dtype=np.float32),
            minor_count=np.empty((n, 0), dtype=np.int16),
            specs=(),
        )
    return PatternScoreBlock(
        pattern_ids=tuple(pid for b in nonempty for pid in b.pattern_ids),
        chroms=np.concatenate([b.chroms for b in nonempty]),
        tiers=tuple(t for b in nonempty for t in b.tiers),
        start_bp=np.concatenate([b.start_bp for b in nonempty]),
        end_bp=np.concatenate([b.end_bp for b in nonempty]),
        n_markers=np.concatenate([b.n_markers for b in nonempty]),
        posterior=np.hstack([b.posterior for b in nonempty]),
        observed=np.hstack([b.observed for b in nonempty]),
        call_fraction=np.hstack([b.call_fraction for b in nonempty]),
        minor_count=np.hstack([b.minor_count for b in nonempty]),
        specs=tuple(sp for b in nonempty for sp in b.specs),
    )
