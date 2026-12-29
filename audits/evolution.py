"""Pre-registered Phase 2 empirical multi-chromosome pattern evolution scan on atlas-catalog.

Implements the four modules specified in `audits/EVOLUTION_DESIGN.md` using the frozen
patched `EvolutionTracker` (`pattern_atlas.models.evolution`, commit `d54ee53`):
- E1: Genome-wide cross-chromosome excess coupling census (`LOCO PC1..PC10` + assay/call_frac)
      vs. `19`-permutation real-genome null (`N1b`), plus `LOCO PC1..PC20 + owning_panel` audit.
- E2: Track A — Beyond-`LOCO PC1..PC10` multi-chromosome pattern evolution across `H0..H4`
      (`Global` and `WestEurasia`, Pool R `C=12` rare-anchored and Pool M `C=16` mixed),
      calibrated against `5` end-to-end genome-wide `N1b` permutations and audited under
      `LOCO PC1..PC20 + owning_panel` and `fit_only` families.
- E3: Track B — Ancestry-inclusive (`use_covariates=False`) composite pattern biographies
      across `H0..H4` with nested cohesion decomposition (`raw` / `PC10` / `PC20+panel`).
- E4: Worked real-data multi-chromosome pattern dossiers with direct multi-marker vs.
      probabilistic partial-observation carrier audits.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import json
import math
import multiprocessing
from pathlib import Path
import resource
import sys
import time
from typing import Any

import numpy as np

from pattern_atlas import __version__, canonical_json
from pattern_atlas.adapters.discovery import file_sha256, toolkit_versions
from pattern_atlas.models.correlations import epoch_pair_correlations
from pattern_atlas.models.evolution import (
    DEFAULT_EVIDENCE_CALIBRATOR, apply_phase1_empirical_gate, classify_evolution,
    prepare_cross_epoch_cache, summarize_epoch,
)
from pattern_atlas.research.chronology import HORIZONS, N_HORIZONS
from pattern_atlas.research.controls import compute_horizon_residuals
from pattern_atlas.research.evolution import (
    FROZEN_THRESHOLDS, EvolutionState, build_epochs_for_constellation, build_evolution_state,
    direct_carrier_audit, eligible_pattern_cols, make_chrom_permutations, scope_horizon_rows,
)
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns


_STATE: EvolutionState | None = None


# Module E1. Genome-wide cross-chromosome excess coupling census vs N1b
def _pair_corr_for_indices(
    std_r: np.ndarray,
    obs: np.ndarray,
    i_arr: np.ndarray,
    j_arr: np.ndarray,
    min_n: int = 25,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact-mask `(zeta, w, z)` for a selected list of `(i, j)` column pairs."""
    k = len(i_arr)
    zeta_o = np.zeros(k, dtype=np.float64)
    w_o = np.zeros(k, dtype=np.float64)
    z_o = np.zeros(k, dtype=np.float64)
    for idx in range(k):
        ii = int(i_arr[idx])
        jj = int(j_arr[idx])
        valid = obs[:, ii] & obs[:, jj]
        nv = int(valid.sum())
        if nv < min_n:
            continue
        xv = std_r[valid, ii]
        yv = std_r[valid, jj]
        dx = xv - xv.mean()
        dy = yv - yv.mean()
        vx = float(dx @ dx)
        vy = float(dy @ dy)
        if vx < 1e-12 or vy < 1e-12:
            continue
        r = float(np.clip((dx @ dy) / math.sqrt(vx * vy), -0.995, 0.995))
        zt = math.atanh(r)
        ww = float(max(nv - 3, 1))
        zeta_o[idx] = zt
        w_o[idx] = ww
        z_o[idx] = zt * math.sqrt(ww)
    return zeta_o, w_o, z_o


def _e1_horizon_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Evaluate one `(scope, horizon, perm_idx)` slice for Module E1."""
    st = _STATE
    assert st is not None
    scope = task["scope"]
    h = int(task["horizon"])
    perm_idx = int(task["perm_idx"])
    pat_cols = np.asarray(task["pat_cols"], dtype=np.int64)
    chroms = st.pat_chroms[pat_cols]

    d_rows = scope_horizon_rows(st, scope, "cat")[h]
    r_rows = scope_horizon_rows(st, scope, "held_all")[h]
    if perm_idx >= 0:
        pd = make_chrom_permutations(st, d_rows, f"e1|{scope}|h{h}|p{perm_idx}|disc")
        pr = make_chrom_permutations(st, r_rows, f"e1|{scope}|h{h}|p{perm_idx}|rep")
    else:
        pd, pr = None, None

    std_d, obs_d, std_r, obs_r = compute_horizon_residuals(
        st, d_rows, r_rows, pat_cols, mode="pc10", perm_orders_disc=pd, perm_orders_rep=pr
    )
    _, _, z_d = epoch_pair_correlations(std_d, obs_d, chroms, min_n=25)
    # Inspect upper triangle only (strictly distinct chromosomes)
    m = len(pat_cols)
    tri_i, tri_j = np.triu_indices(m, k=1)
    z_vals = z_d[tri_i, tri_j]
    abs_z = np.abs(z_vals)
    # Count tail thresholds on discovery
    tail_counts = {
        "disc_ge_40": int((abs_z >= 4.0).sum()),
        "disc_ge_45": int((abs_z >= 4.5).sum()),
        "disc_ge_50": int((abs_z >= 5.0).sum()),
    }
    # Top K=500 discovery pairs (deterministic tie-break by (i, j))
    k_top = min(500, len(abs_z))
    if k_top > 0:
        part_idx = np.argpartition(-abs_z, k_top - 1)[:k_top]
        # Deterministic sort descending by rounded |z| then (i, j)
        order = sorted(
            part_idx.tolist(),
            key=lambda p: (-round(float(abs_z[p]), 6), int(tri_i[p]), int(tri_j[p])),
        )
        sel_i = tri_i[order]
        sel_j = tri_j[order]
        sel_zd = z_vals[order]
        sgn_d = np.sign(sel_zd)
        zt_r, w_r, z_r = _pair_corr_for_indices(std_r, obs_r, sel_i, sel_j, min_n=25)
        powered = w_r > 0.0
        signed_zr = z_r * sgn_d
        signed_ztr = zt_r * sgn_d
        n_pow = int(powered.sum())
        n_same_sign = int((powered & (signed_zr > 0.0)).sum())
        n_rep_ge20 = int((powered & (signed_zr >= 2.0)).sum())
        n_rep_ge25 = int((powered & (signed_zr >= 2.5)).sum())
        n_rep_ge30 = int((powered & (signed_zr >= 3.0)).sum())
        mean_signed_zeta = float(signed_ztr[powered].mean()) if n_pow > 0 else 0.0
    else:
        sel_i = np.empty(0, dtype=np.int64)
        sel_j = np.empty(0, dtype=np.int64)
        sel_zd = np.empty(0, dtype=np.float64)
        sgn_d = np.empty(0, dtype=np.float64)
        signed_zr = np.empty(0, dtype=np.float64)
        n_pow = n_same_sign = n_rep_ge20 = n_rep_ge25 = n_rep_ge30 = 0
        mean_signed_zeta = 0.0

    out: dict[str, Any] = {
        "scope": scope,
        "horizon": h,
        "perm_idx": perm_idx,
        "n_patterns": m,
        "n_disc": len(d_rows),
        "n_rep": len(r_rows),
        "tail_counts": tail_counts,
        "top500_powered": n_pow,
        "top500_same_sign": n_same_sign,
        "top500_rep_ge_20": n_rep_ge20,
        "top500_rep_ge_25": n_rep_ge25,
        "top500_rep_ge_30": n_rep_ge30,
        "top500_mean_signed_zeta_rep": round(mean_signed_zeta, 5),
    }

    # For real data (perm_idx == -1), run PC1..PC20 + owning_panel sensitivity audit on replicated pairs (z_rep >= 2.5)
    if perm_idx == -1 and n_rep_ge25 > 0:
        rep_mask = (w_r > 0.0) & (signed_zr >= 2.5)
        rep_i = sel_i[rep_mask]
        rep_j = sel_j[rep_mask]
        rep_sgn = sgn_d[rep_mask]
        # Only residualize the unique columns involved in replicated pairs under pc20p (fast!)
        uniq_loc = np.unique(np.concatenate([rep_i, rep_j]))
        remap = {int(u): k for k, u in enumerate(uniq_loc.tolist())}
        sub_pat_cols = pat_cols[uniq_loc]
        _, _, std_r20, obs_r20 = compute_horizon_residuals(
            st, d_rows, r_rows, sub_pat_cols, mode="pc20p"
        )
        ri_sub = np.array([remap[int(x)] for x in rep_i.tolist()], dtype=np.int64)
        rj_sub = np.array([remap[int(x)] for x in rep_j.tolist()], dtype=np.int64)
        zt_20, w_20, z_20 = _pair_corr_for_indices(std_r20, obs_r20, ri_sub, rj_sub, min_n=25)
        sz_20 = z_20 * rep_sgn
        out["pc20_panel_audit"] = {
            "n_tested_pc10_ge25": int(len(rep_i)),
            "n_survive_pc20p_ge20": int(((w_20 > 0) & (sz_20 >= 2.0)).sum()),
            "n_survive_pc20p_ge25": int(((w_20 > 0) & (sz_20 >= 2.5)).sum()),
            "n_survive_pc20p_ge30": int(((w_20 > 0) & (sz_20 >= 3.0)).sum()),
            "mean_signed_zeta_pc10": round(float((zt_r[rep_mask] * rep_sgn).mean()), 5),
            "mean_signed_zeta_pc20p": round(float((zt_20 * rep_sgn)[w_20 > 0].mean()), 5) if (w_20 > 0).any() else 0.0,
        }
    elif perm_idx == -1:
        out["pc20_panel_audit"] = {
            "n_tested_pc10_ge25": 0,
            "n_survive_pc20p_ge20": 0,
            "n_survive_pc20p_ge25": 0,
            "n_survive_pc20p_ge30": 0,
            "mean_signed_zeta_pc10": 0.0,
            "mean_signed_zeta_pc20p": 0.0,
        }
    return out


# ---------------------------------------------------------------------------
# Candidate constellation nomination strictly on `catalog` (Modules E2 & E3)
# ---------------------------------------------------------------------------

def _nominate_constellations_from_catalog(
    pat_cols: np.ndarray,
    pat_chroms: np.ndarray,
    zeta_mats: list[np.ndarray],
    w_mats: list[np.ndarray],
    z_mats: list[np.ndarray],
    *,
    c_target: int,      # 12 for Pool R, 16 for Pool M
    l_seed: int,        # 4 for Pool R, 6 for Pool M
    max_keep: int,      # 48 for Track A, 32 for Track B
) -> list[dict[str, Any]]:
    """Nominate distinct-chromosome candidate constellations strictly from `catalog` matrices."""
    m = len(pat_cols)
    if m < c_target:
        return []

    # Precompute IVW pooled early (0,1), late (2,3,4), and jump z-matrices strictly on catalog
    w_e = w_mats[0] + w_mats[1]
    w_l = w_mats[2] + w_mats[3] + w_mats[4]
    ok_e = w_e > 0.0
    ok_l = w_l > 0.0
    zeta_e = np.where(ok_e, (w_mats[0] * zeta_mats[0] + w_mats[1] * zeta_mats[1]) / np.where(ok_e, w_e, 1.0), 0.0)
    zeta_l = np.where(ok_l, (w_mats[2] * zeta_mats[2] + w_mats[3] * zeta_mats[3] + w_mats[4] * zeta_mats[4]) / np.where(ok_l, w_l, 1.0), 0.0)
    z_e = np.where(ok_e, zeta_e * np.sqrt(np.where(ok_e, w_e, 0.0)), 0.0)
    z_l = np.where(ok_l, zeta_l * np.sqrt(np.where(ok_l, w_l, 0.0)), 0.0)
    ok_both = (w_e >= 60.0) & (w_l >= 60.0)
    se_jmp = np.sqrt(np.where(ok_both, (1.0 / np.where(ok_both, w_e, 1.0)) + (1.0 / np.where(ok_both, w_l, 1.0)), 1.0))
    z_jmp = np.where(ok_both, (zeta_l - zeta_e) / se_jmp, 0.0)
    z_max_all = np.maximum.reduce(z_mats)

    def _expand_to_c(seed_nodes: list[int], pref_mat: np.ndarray) -> list[int]:
        chosen = list(seed_nodes)
        used_c = {int(pat_chroms[i]) for i in chosen}
        while len(chosen) < c_target:
            # Rank unused-chrom nodes by mean coupling to current set across all horizons
            sc = np.maximum(0.0, pref_mat[chosen].mean(axis=0))
            best_j = -1
            for j in np.argsort(-sc, kind="stable").tolist():
                c_j = int(pat_chroms[j])
                if c_j in used_c:
                    continue
                best_j = j
                break
            if best_j < 0:
                break
            chosen.append(best_j)
            used_c.add(int(pat_chroms[best_j]))
        return chosen

    def _greedy_clique(z_mat: np.ndarray, start_node: int, size_l: int) -> tuple[list[int], float]:
        clq = [start_node]
        used_c = {int(pat_chroms[start_node])}
        while len(clq) < size_l:
            mean_z = z_mat[clq].mean(axis=0)
            best_j = -1
            for j in np.argsort(-mean_z, kind="stable").tolist():
                if int(pat_chroms[j]) in used_c:
                    continue
                best_j = j
                break
            if best_j < 0:
                break
            clq.append(best_j)
            used_c.add(int(pat_chroms[best_j]))
        # Mean pairwise z inside clique
        if len(clq) < 2:
            return clq, 0.0
        sub = z_mat[np.ix_(clq, clq)]
        iu = np.triu_indices(len(clq), k=1)
        return clq, float(sub[iu].mean())

    raw_noms: list[tuple[float, str, list[int]]] = []
    per_h_cliques: list[list[tuple[float, list[int]]]] = [[] for _ in range(N_HORIZONS)]

    # Path 1: Per-horizon hubs (H0..H4)
    for t in range(N_HORIZONS):
        deg = np.maximum(0.0, z_mats[t] - 2.2).sum(axis=1)
        order = np.argsort(-deg, kind="stable").tolist()
        used_seeds: set[int] = set()
        found_t = 0
        for u in order[:120]:
            if u in used_seeds or float(deg[u]) < 2.0:
                continue
            clq, sc = _greedy_clique(z_mats[t], u, l_seed)
            if len(clq) < l_seed:
                continue
            used_seeds.update(clq)
            per_h_cliques[t].append((sc, clq))
            expanded = _expand_to_c(clq, z_max_all)
            if len(expanded) == c_target:
                raw_noms.append((sc, f"hub_H{t}", expanded))
                found_t += 1
            if found_t >= 6:
                break

    # Path 2: Cross-epoch Fusion nominations (early disjoint pairs -> strong late jump)
    # Find top early-coupled pairs (a, b) with z_e >= 2.2
    tri_i, tri_j = np.triu_indices(m, k=1)
    ze_tri = z_e[tri_i, tri_j]
    cand_ep = np.where(ze_tri >= 2.2)[0]
    if len(cand_ep) > 0:
        ord_ep = cand_ep[np.argsort(-ze_tri[cand_ep], kind="stable")[:40]]
        early_pairs = [(int(tri_i[k]), int(tri_j[k]), float(ze_tri[k])) for k in ord_ep.tolist()]
        fuse_hits: list[tuple[float, list[int]]] = []
        for idx_a in range(len(early_pairs)):
            a1, a2, za = early_pairs[idx_a]
            ca = {int(pat_chroms[a1]), int(pat_chroms[a2])}
            for idx_b in range(idx_a + 1, len(early_pairs)):
                b1, b2, zb = early_pairs[idx_b]
                if int(pat_chroms[b1]) in ca or int(pat_chroms[b2]) in ca:
                    continue
                cross_e = [float(z_e[x, y]) for x in (a1, a2) for y in (b1, b2)]
                if max(cross_e) > 1.2:
                    continue
                cross_j = [float(z_jmp[x, y]) for x in (a1, a2) for y in (b1, b2)]
                cross_l = [float(z_l[x, y]) for x in (a1, a2) for y in (b1, b2)]
                mean_j = float(np.mean(cross_j))
                mean_l = float(np.mean(cross_l))
                if mean_j >= 1.8 and mean_l >= 2.2:
                    fuse_hits.append((min(za, zb, mean_j), [a1, a2, b1, b2]))
        fuse_hits.sort(key=lambda x: (-round(x[0], 6), tuple(sorted(x[1]))))
        for sc, quad in fuse_hits[:8]:
            expanded = _expand_to_c(quad, np.maximum(z_l, z_e))
            if len(expanded) == c_target:
                raw_noms.append((sc + 0.5, "fusion_cand", expanded))

    # Path 3: Cross-epoch Branching nominations (early core + two late-gaining low-coupled branches)
    deg_e = np.maximum(0.0, z_e - 1.8).sum(axis=1)
    deg_l = np.maximum(0.0, z_l - 1.8).sum(axis=1)
    anc_cands = [i for i in np.argsort(-(deg_e + deg_l), kind="stable").tolist()[:40] if deg_e[i] >= 2.0 and deg_l[i] >= 2.0]
    br_hits: list[tuple[float, list[int]]] = []
    for a in anc_cands[:20]:
        ca = int(pat_chroms[a])
        # Late-gaining partners of `a`
        gain_mask = (pat_chroms != ca) & (z_l[a] >= 2.2) & (z_jmp[a] >= 1.5) & (z_e[a] <= 1.5)
        g_nodes = np.where(gain_mask)[0]
        if len(g_nodes) < 2:
            continue
        g_ord = g_nodes[np.argsort(-z_jmp[a, g_nodes], kind="stable")[:12]].tolist()
        best_pair: tuple[float, int, int] | None = None
        for i1 in range(len(g_ord)):
            p1 = g_ord[i1]
            for i2 in range(i1 + 1, len(g_ord)):
                p2 = g_ord[i2]
                if pat_chroms[p1] == pat_chroms[p2]:
                    continue
                if z_l[p1, p2] <= 0.5:
                    sc = min(float(z_jmp[a, p1]), float(z_jmp[a, p2]), float(z_l[a, p1]), float(z_l[a, p2])) - max(0.0, float(z_l[p1, p2]))
                    if best_pair is None or sc > best_pair[0]:
                        best_pair = (sc, p1, p2)
        if best_pair is not None:
            sc, p1, p2 = best_pair
            # Also include strongest early partner of `a` on unused chrom
            used_c = {ca, int(pat_chroms[p1]), int(pat_chroms[p2])}
            early_p = [j for j in np.argsort(-z_e[a], kind="stable").tolist() if int(pat_chroms[j]) not in used_c]
            base = [a, p1, p2] + (early_p[:1] if early_p else [])
            br_hits.append((sc, base))
    br_hits.sort(key=lambda x: (-round(x[0], 6), tuple(sorted(x[1]))))
    for sc, base in br_hits[:8]:
        expanded = _expand_to_c(base, np.maximum(z_l, z_e))
        if len(expanded) == c_target:
            raw_noms.append((sc + 0.5, "branch_cand", expanded))

    # Path 4: Unanchored turnover chains (H0 -> H1 -> H2 -> H3 -> H4) + disjoint convergence pairs (H0-1 vs H3-4)
    for sc0, clq0 in per_h_cliques[0][:4]:
        chain_nodes = list(clq0)
        used_c = {int(pat_chroms[i]) for i in chain_nodes}
        cur_win = list(clq0)
        for t in range(1, N_HORIZONS):
            # Pull 1-2 highest-coupled unused-chrom nodes in horizon t relative to cur_win
            mz = z_mats[t][cur_win].mean(axis=0)
            added = 0
            for j in np.argsort(-mz, kind="stable").tolist():
                if int(pat_chroms[j]) in used_c:
                    continue
                if len(chain_nodes) < c_target:
                    chain_nodes.append(j)
                    used_c.add(int(pat_chroms[j]))
                    cur_win = cur_win[1:] + [j]
                    added += 1
                if added >= 2 or len(chain_nodes) >= c_target:
                    break
        expanded = _expand_to_c(chain_nodes, z_max_all)
        if len(expanded) == c_target:
            raw_noms.append((sc0, "turnover_chain", expanded))

    # Disjoint early (H0) + late (H3/H4) convergence pairs
    late_clqs = sorted(per_h_cliques[3] + per_h_cliques[4], key=lambda x: -x[0])
    conv_added = 0
    for sc_e, ce in per_h_cliques[0][:4]:
        ch_e = {int(pat_chroms[i]) for i in ce}
        for sc_l, cl in late_clqs[:8]:
            if any(int(pat_chroms[i]) in ch_e for i in cl):
                continue
            combo = list(ce) + list(cl)
            if len(combo) <= c_target:
                expanded = _expand_to_c(combo, z_max_all)
                if len(expanded) == c_target:
                    raw_noms.append((0.5 * (sc_e + sc_l), "disjoint_conv", expanded))
                    conv_added += 1
                    break
        if conv_added >= 4:
            break

    # Deterministic deduplication (locus Jaccard < 0.50) keeping highest catalog score first
    raw_noms.sort(key=lambda x: (-round(x[0], 6), x[1], tuple(sorted(int(pat_cols[i]) for i in x[2]))))
    kept: list[dict[str, Any]] = []
    kept_sets: list[set[int]] = []
    for sc, source_tag, local_nodes in raw_noms:
        glob_cols = sorted(int(pat_cols[i]) for i in local_nodes)
        g_set = set(glob_cols)
        if any((len(g_set & prev) / max(len(g_set | prev), 1)) >= 0.50 for prev in kept_sets):
            continue
        kept_sets.append(g_set)
        kept.append({
            "source": source_tag,
            "catalog_score": round(float(sc), 4),
            "pat_cols": glob_cols,
        })
        if len(kept) >= max_keep:
            break
    return kept


# ---------------------------------------------------------------------------
# Constellation evaluation via exact frozen EvolutionTracker (Modules E2, E3, E4)
# ---------------------------------------------------------------------------

def _eval_constellation_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Evaluate one nominated real (or permuted) constellation via frozen EvolutionTracker."""
    st = _STATE
    assert st is not None
    track = task["track"]           # "A" | "B" | "N1b"
    scope = task["scope"]
    pool = task["pool"]
    pat_cols: list[int] = task["pat_cols"]
    seed_token: str = task["seed_token"]
    perm_token: str | None = task.get("perm_token")
    use_cov = (track != "B")

    eps_pc10 = build_epochs_for_constellation(
        st, pat_cols, scope, rep_split="held_all", cov_kind="pc10", perm_token=perm_token
    )
    sums = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=use_cov, hard_binary=False) for ep in eps_pc10]
    ce_cache = prepare_cross_epoch_cache(sums)
    call = classify_evolution(
        eps_pc10,
        FROZEN_THRESHOLDS,
        use_covariates=use_cov,
        seed_token=seed_token,
        precomputed_summaries=sums,
        cross_epoch_cache=ce_cache,
    )
    active_by_epoch = [list(s.modules[0].active_loci) if s.modules else [] for s in sums]
    max_act = max((len(a) for a in active_by_epoch), default=0)
    min_breadth = 4 if pool == "R" else 6
    gated_label, gated_subtype, gated_ev = apply_phase1_empirical_gate(call, min_breadth=min_breadth)

    rec: dict[str, Any] = {
        "track": track,
        "scope": scope,
        "pool": pool,
        "cand_idx": task["cand_idx"],
        "source": task["source"],
        "catalog_score": task["catalog_score"],
        "perm_idx": task.get("perm_idx", -1),
        "pat_cols": pat_cols,
        "pattern_ids": [st.patterns[c].pattern_id for c in pat_cols],
        "chroms": [st.patterns[c].chrom for c in pat_cols],
        "tiers": [st.patterns[c].tier for c in pat_cols],
        "label": gated_label,
        "subtype": gated_subtype,
        "raw_label": call.label,
        "raw_subtype": call.subtype,
        "epoch_k": list(call.epoch_k),
        "epoch_dll_raw": list(call.epoch_dll_raw),
        "epoch_dll_adj": list(call.epoch_dll_adj),
        "sum_dll_adj": round(float(sum(call.epoch_dll_adj)), 3),
        "max_dll_adj": round(float(max(call.epoch_dll_adj)), 3),
        "step_j_state": list(call.step_j_state),
        "step_j_locus": list(call.step_j_locus),
        "endpoint_j_state": call.endpoint_j_state,
        "endpoint_j_locus": call.endpoint_j_locus,
        "endpoint_iso": call.endpoint_iso,
        "perm_p_chain": call.perm_p_chain,
        "flank_llr": call.flank_llr,
        "max_active_loci": max_act,
        "active_by_epoch": active_by_epoch,
        "diagnostics": call.diagnostics,
    }
    if gated_ev is not None:
        ex = gated_ev.existence
        hist = gated_ev.history
        rec["evidence"] = {
            "existence": {
                "baseline_mode": ex.baseline_mode,
                "call": ex.call,
                "epistemic_state": ex.epistemic_state,
                "confidence": ex.confidence,
                "p_present": ex.p_present,
                "temporal_span": ex.temporal_span,
                "active_epochs": list(ex.active_epochs),
                "strong_epochs": list(ex.strong_epochs),
                "max_dll_active": ex.max_dll_active,
                "min_active_dll": ex.min_active_dll,
                "sum_pos_dll_active": ex.sum_pos_dll_active,
                "max_dll_raw": ex.max_dll_raw,
                "max_active_breadth": ex.max_active_breadth,
                "out_of_envelope_high_snr": ex.out_of_envelope_high_snr,
                "per_epoch": [asdict(ep_r) for ep_r in ex.per_epoch],
                "reasons": list(ex.reasons),
                "narrative": ex.narrative,
            },
            "history": {
                "call": hist.call,
                "subtype": hist.subtype,
                "epistemic_state": hist.epistemic_state,
                "evaluable": hist.evaluable,
                "unresolved_reason": hist.unresolved_reason,
                "confidence": hist.confidence,
                "calibrated_posteriors": hist.calibrated_posteriors,
                "plausible_histories": list(hist.plausible_histories),
                "principal_competitor": hist.principal_competitor,
                "competitor_refutation": hist.competitor_refutation,
                "missing_discriminators": list(hist.missing_discriminators),
                "calibration_source": hist.calibration_source,
                "out_of_envelope_high_snr": hist.out_of_envelope_high_snr,
                "narrative": hist.narrative,
                "histories": {
                    hk: {
                        "support": hv.support,
                        "contradiction": hv.contradiction,
                        "observability": hv.observability,
                        "reasons": list(hv.reasons),
                    }
                    for hk, hv in hist.histories.items()
                },
            },
            "observation_envelope": gated_ev.observation_envelope,
            "narrative": gated_ev.narrative,
        }

    # For real Track A/B calls (H1..H5) AND active unresolved trajectories (max_dll >= 10), run:
    # (1) PC1..PC10 vs PC1..PC20 + owning_panel sensitivity decomposition,
    # (2) fit_only strict secondary replication,
    # (3) direct vs partial multi-chromosome carrier dossier (Module E4)
    strong_unresolved = (
        track in ("A", "B")
        and gated_label == "ABSTAIN"
        and max(max(call.epoch_dll_adj), max(call.epoch_dll_raw)) >= 10.0
    )
    if (track in ("A", "B") and gated_label in ("H1", "H2", "H3", "H4", "H5")) or strong_unresolved:
        # Nested PC10 & PC20+panel decomposition on exact same heldout_all families
        if track == "B":
            sums_pc10 = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=True, hard_binary=False) for ep in eps_pc10]
            call_pc10 = classify_evolution(eps_pc10, FROZEN_THRESHOLDS, use_covariates=True, seed_token=f"{seed_token}|pc10", precomputed_summaries=sums_pc10)
            dll_raw_vec = [round(s.total_dll_raw_k1, 4) for s in sums]
            dll_pc10_vec = [round(s.total_dll_adj_k1, 4) for s in sums_pc10]
            pc10_label = call_pc10.label
            pc10_subtype = call_pc10.subtype
        else:
            # Also get raw K=1 gain across all 5 epochs for clean decomposition
            sums_raw = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=False, hard_binary=False) for ep in eps_pc10]
            dll_raw_vec = [round(s.total_dll_raw_k1, 4) for s in sums_raw]
            dll_pc10_vec = list(call.epoch_dll_adj)
            pc10_label = gated_label
            pc10_subtype = gated_subtype

        eps_pc20p = build_epochs_for_constellation(st, pat_cols, scope, rep_split="held_all", cov_kind="pc20p")
        sums_pc20p = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=True, hard_binary=False) for ep in eps_pc20p]
        call_pc20p = classify_evolution(
            eps_pc20p, FROZEN_THRESHOLDS, use_covariates=True, seed_token=f"{seed_token}|pc20p", precomputed_summaries=sums_pc20p
        )
        dll_pc20p_vec = [round(s.total_dll_adj_k1, 4) for s in sums_pc20p]
        raw_tot = sum(max(0.0, x) for x in dll_raw_vec)
        pc10_tot = sum(max(0.0, x) for x in dll_pc10_vec)
        pc20p_tot = sum(max(0.0, x) for x in dll_pc20p_vec)

        # Strict fit_only replication (never entered reference PCA or MAF)
        eps_fit = build_epochs_for_constellation(st, pat_cols, scope, rep_split="fit_only", cov_kind="pc10")
        sums_fit = [summarize_epoch(ep, FROZEN_THRESHOLDS, use_covariates=use_cov, hard_binary=False) for ep in eps_fit]
        call_fit = classify_evolution(
            eps_fit, FROZEN_THRESHOLDS, use_covariates=use_cov, seed_token=f"{seed_token}|fit", precomputed_summaries=sums_fit
        )

        # Direct carrier & geographic dossier
        post_by_ep = [s.modules[0].post_rep if s.modules else None for s in sums]
        dossier = direct_carrier_audit(st, pat_cols, scope, active_by_epoch, post_by_ep)
        dossier["constituents"] = [
            {
                "slot": i,
                "pattern_id": st.patterns[c].pattern_id,
                "chrom": st.patterns[c].chrom,
                "tier": st.patterns[c].tier,
                "start_mb": round(st.patterns[c].start_bp / 1e6, 3),
                "end_mb": round(st.patterns[c].end_bp / 1e6, 3),
                "n_markers": st.patterns[c].n_markers,
            }
            for i, c in enumerate(pat_cols)
        ]

        rec["sensitivity_and_decomposition"] = {
            "dll_raw_by_epoch": dll_raw_vec,
            "dll_pc10_by_epoch": dll_pc10_vec,
            "dll_pc20p_by_epoch": dll_pc20p_vec,
            "sum_dll_raw": round(raw_tot, 3),
            "sum_dll_pc10": round(pc10_tot, 3),
            "sum_dll_pc20p": round(pc20p_tot, 3),
            "frac_explained_by_pc10": round(max(0.0, 1.0 - pc10_tot / raw_tot), 4) if raw_tot > 1e-6 else None,
            "frac_explained_by_pc20p": round(max(0.0, 1.0 - pc20p_tot / raw_tot), 4) if raw_tot > 1e-6 else None,
            "pc10_label": pc10_label,
            "pc10_subtype": pc10_subtype,
            "pc20p_label": call_pc20p.label,
            "pc20p_subtype": call_pc20p.subtype,
            "fit_only_label": call_fit.label,
            "fit_only_subtype": call_fit.subtype,
            "fit_only_dll_by_epoch": list(call_fit.epoch_dll_adj),
            "fit_only_sum_dll": round(float(sum(call_fit.epoch_dll_adj)), 3),
        }
        rec["dossier"] = dossier

    return rec


def _nominate_one_cell_worker(task: dict[str, Any]) -> dict[str, Any]:
    """Compute catalog-only within-horizon matrices and nominate candidate constellations for one cell."""
    st = _STATE
    assert st is not None
    scope = task["scope"]
    pool = task["pool"]
    mode = task["mode"]          # "pc10" | "raw"
    perm_idx = int(task["perm_idx"])
    pat_cols = np.asarray(task["pat_cols"], dtype=np.int64)
    chroms = st.pat_chroms[pat_cols]

    d_rows_h = scope_horizon_rows(st, scope, "cat")
    r_rows_h = scope_horizon_rows(st, scope, "held_all")
    zeta_mats: list[np.ndarray] = []
    w_mats: list[np.ndarray] = []
    z_mats: list[np.ndarray] = []
    perm_token = f"n1b_e2|{scope}|{pool}|p{perm_idx}" if perm_idx >= 0 else None

    for h in range(N_HORIZONS):
        dr = d_rows_h[h]
        rr = r_rows_h[h]
        pd = make_chrom_permutations(st, dr, f"{perm_token}|h{h}|disc") if perm_token is not None else None
        # Note: compute discovery residuals ONLY using a tiny 1-row placeholder for rep (zero rep leakage!)
        std_d, obs_d, _, _ = compute_horizon_residuals(
            st, dr, rr[:1], pat_cols, mode=mode, perm_orders_disc=pd
        )
        zt, ww, zz = epoch_pair_correlations(std_d, obs_d, chroms, min_n=25)
        zeta_mats.append(zt)
        w_mats.append(ww)
        z_mats.append(zz)

    noms = _nominate_constellations_from_catalog(
        pat_cols,
        chroms,
        zeta_mats,
        w_mats,
        z_mats,
        c_target=task["c_target"],
        l_seed=task["l_seed"],
        max_keep=task["max_keep"],
    )
    return {
        "track": task["track"],
        "scope": scope,
        "pool": pool,
        "perm_idx": perm_idx,
        "perm_token": perm_token,
        "n_eligible": len(pat_cols),
        "nominations": noms,
    }


def _parallel(fn, items: list[dict[str, Any]], workers: int) -> list[dict[str, Any]]:
    if workers == 1 or len(items) <= 1:
        return [fn(x) for x in items]
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
        return list(pool.map(fn, items))


def _summarize_track_records(rows: list[dict[str, Any]]) -> dict[str, Any]:
    lab_counts = dict(sorted(Counter(r["label"] for r in rows).items()))
    sub_counts = dict(sorted(Counter(r["subtype"] for r in rows).items()))
    h_rows = [r for r in rows if r["label"] in ("H1", "H2", "H3", "H4", "H5")]
    pc20_surv = [
        r for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("pc20p_label") in ("H1", "H2", "H3", "H4", "H5")
    ]
    pc20_same = [
        r for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("pc20p_label") == r["label"]
    ]
    fit_pos = [
        r for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("fit_only_label") in ("H1", "H2", "H3", "H4", "H5")
    ]
    fit_same = [
        r for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("fit_only_label") == r["label"]
    ]
    frac_pc10 = [
        r["sensitivity_and_decomposition"]["frac_explained_by_pc10"]
        for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("frac_explained_by_pc10") is not None
    ]
    frac_pc20 = [
        r["sensitivity_and_decomposition"]["frac_explained_by_pc20p"]
        for r in h_rows
        if r.get("sensitivity_and_decomposition", {}).get("frac_explained_by_pc20p") is not None
    ]
    ex_call_counts = dict(sorted(Counter(
        r.get("evidence", {}).get("existence", {}).get("call", "UNRESOLVED") for r in rows
    ).items()))
    ex_state_counts = dict(sorted(Counter(
        r.get("evidence", {}).get("existence", {}).get("epistemic_state", "INSUFFICIENT_EVIDENCE") for r in rows
    ).items()))
    ex_present_strong = sum(
        1 for r in rows
        if r.get("evidence", {}).get("existence", {}).get("call") == "PRESENT"
        and r.get("evidence", {}).get("existence", {}).get("epistemic_state") == "STRONG_EVIDENCE"
    )
    ex_single_epoch_strong = sum(
        1 for r in rows
        if r.get("evidence", {}).get("existence", {}).get("call") == "PRESENT"
        and r.get("evidence", {}).get("existence", {}).get("epistemic_state") == "STRONG_EVIDENCE"
        and r.get("evidence", {}).get("existence", {}).get("temporal_span") == "single_epoch"
    )
    ex_null_strong = sum(
        1 for r in rows
        if r.get("evidence", {}).get("existence", {}).get("call") == "NULL_ANCESTRY"
        and r.get("evidence", {}).get("existence", {}).get("epistemic_state") == "STRONG_EVIDENCE"
    )
    hist_state_counts = dict(sorted(Counter(
        r.get("evidence", {}).get("history", {}).get("epistemic_state", "INSUFFICIENT_EVIDENCE") for r in rows
    ).items()))
    hist_unres_counts = dict(sorted(Counter(
        r.get("evidence", {}).get("history", {}).get("unresolved_reason")
        for r in rows
        if r.get("evidence", {}).get("history", {}).get("unresolved_reason") is not None
    ).items()))
    return {
        "n_nominated": len(rows),
        "n_called_h1_h5": len(h_rows),
        "label_counts": lab_counts,
        "subtype_counts": sub_counts,
        "existence_call_counts": ex_call_counts,
        "existence_state_counts": ex_state_counts,
        "existence_present_strong": ex_present_strong,
        "existence_single_epoch_strong": ex_single_epoch_strong,
        "existence_null_strong": ex_null_strong,
        "history_state_counts": hist_state_counts,
        "history_unresolved_reason_counts": hist_unres_counts,
        "pc20p_surviving_h1_h5": len(pc20_surv),
        "pc20p_same_label": len(pc20_same),
        "fit_only_surviving_h1_h5": len(fit_pos),
        "fit_only_same_label": len(fit_same),
        "median_frac_explained_by_pc10": round(float(np.median(frac_pc10)), 4) if frac_pc10 else None,
        "median_frac_explained_by_pc20p": round(float(np.median(frac_pc20)), 4) if frac_pc20 else None,
    }


def _select_worked_dossiers(rows: list[dict[str, Any]], max_per_label: int = 3, *, track: str = "A") -> list[dict[str, Any]]:
    """Select representative top dossiers per called regime plus top unresolved active biographies."""
    h_rows = [r for r in rows if r["label"] in ("H1", "H2", "H3", "H4", "H5") and "dossier" in r]
    by_lab: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in h_rows:
        by_lab[r["label"]].append(r)
    chosen: list[dict[str, Any]] = []
    for lab in ("H1", "H2", "H3", "H4", "H5"):
        grp = by_lab.get(lab, [])
        if track == "B":
            grp.sort(key=lambda r: (
                -round(float(r["sum_dll_adj"]), 4),
                -round(float(r["sensitivity_and_decomposition"]["sum_dll_pc20p"]), 4),
                tuple(r["pattern_ids"]),
            ))
        else:
            grp.sort(key=lambda r: (
                -round(float(r["sensitivity_and_decomposition"]["sum_dll_pc20p"]), 4),
                -round(float(r["sum_dll_adj"]), 4),
                tuple(r["pattern_ids"]),
            ))
        chosen.extend(grp[:max_per_label])
    # Also include up to 2 top active unresolved (ABSTAIN) biographies showing where discrimination stalls
    unres = [r for r in rows if r["label"] == "ABSTAIN" and "dossier" in r]
    unres.sort(key=lambda r: (
        -round(float(r["sensitivity_and_decomposition"]["sum_dll_raw"]), 4),
        -round(float(r["max_dll_adj"]), 4),
        tuple(r["pattern_ids"]),
    ))
    chosen.extend(unres[:2])
    return chosen


def run_empirical_evolution(args: argparse.Namespace) -> dict[str, Any]:
    global _STATE
    t_start = time.time()
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    _STATE = build_evolution_state(data, index_patterns(data.store), workers=args.workers)
    del data
    st = _STATE
    t_loaded = time.time()

    scopes = ("Global", "WestEurasia")
    elig_cols: dict[tuple[str, str], np.ndarray] = {}
    for sc in scopes:
        for pl in ("R", "M"):
            elig_cols[(sc, pl)] = eligible_pattern_cols(st, sc, pl)

    if args.pilot:
        # < 30s timing & RAM pilot: 1 horizon E1 BLAS + 1 Track A cell nomination + 8 EvolutionTracker evals
        t_e1 = time.time()
        e1_sample = _e1_horizon_worker({
            "scope": "Global", "horizon": 3, "perm_idx": -1,
            "pat_cols": elig_cols[("Global", "R")].tolist(),
        })
        dt_e1 = time.time() - t_e1

        t_nom = time.time()
        nom_sample = _nominate_one_cell_worker({
            "track": "A", "scope": "WestEurasia", "pool": "R", "mode": "pc10",
            "perm_idx": -1, "pat_cols": elig_cols[("WestEurasia", "R")].tolist(),
            "c_target": 12, "l_seed": 4, "max_keep": 16,
        })
        dt_nom = time.time() - t_nom

        t_ev = time.time()
        ev_tasks = [
            {
                "track": "A", "scope": "WestEurasia", "pool": "R", "cand_idx": i,
                "source": nom["source"], "catalog_score": nom["catalog_score"],
                "pat_cols": nom["pat_cols"], "seed_token": f"pilot|A|WE|R|{i}",
            }
            for i, nom in enumerate(nom_sample["nominations"][:8])
        ]
        ev_res = _parallel(_eval_constellation_worker, ev_tasks, min(args.workers, 8))
        dt_ev = time.time() - t_ev
        rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        out = {
            "mode": "pilot",
            "workers": args.workers,
            "load_sec": round(t_loaded - t_start, 2),
            "eligible_counts": {f"{s}_{p}": int(len(v)) for (s, p), v in elig_cols.items()},
            "e1_h3_global_sec": round(dt_e1, 2),
            "e1_h3_global_sample": e1_sample,
            "nom_we_r_5horizons_sec": round(dt_nom, 2),
            "nom_we_r_count": len(nom_sample["nominations"]),
            "eval_8_constellations_sec": round(dt_ev, 2),
            "eval_labels": dict(sorted(Counter(r["label"] for r in ev_res).items())),
            "peak_rss_mib": round(rss_mb, 1),
        }
        print(json.dumps(out, indent=2), flush=True)
        _STATE = None
        return out

    # --- Full Pre-Registered Phase 2 Run (Modules E1 - E4) ---
    n_e1_perms = args.n_e1_perms
    n_e2_perms = args.n_e2_perms

    # 1. Module E1: Genome-wide cross-chromosome excess coupling census (Pool R, 19 N1b permutations)
    print(f"[{time.time()-t_start:.1f}s] Module E1: Genome-wide Pool-R cross-chrom census + {n_e1_perms} N1b permutations...", flush=True)
    e1_tasks: list[dict[str, Any]] = []
    for sc in scopes:
        p_list = elig_cols[(sc, "R")].tolist()
        for h in range(N_HORIZONS):
            e1_tasks.append({"scope": sc, "horizon": h, "perm_idx": -1, "pat_cols": p_list})
            for p_i in range(n_e1_perms):
                e1_tasks.append({"scope": sc, "horizon": h, "perm_idx": p_i, "pat_cols": p_list})
    e1_raw = _parallel(_e1_horizon_worker, e1_tasks, args.workers)

    module_e1: dict[str, Any] = {}
    for sc in scopes:
        sc_by_h: list[dict[str, Any]] = []
        for h in range(N_HORIZONS):
            obs_r = next(x for x in e1_raw if x["scope"] == sc and x["horizon"] == h and x["perm_idx"] == -1)
            perm_rs = [x for x in e1_raw if x["scope"] == sc and x["horizon"] == h and x["perm_idx"] >= 0]
            p_ge20 = [x["top500_rep_ge_20"] for x in perm_rs]
            p_ge25 = [x["top500_rep_ge_25"] for x in perm_rs]
            p_ge30 = [x["top500_rep_ge_30"] for x in perm_rs]
            p_same = [x["top500_same_sign"] for x in perm_rs]
            p_zeta = [x["top500_mean_signed_zeta_rep"] for x in perm_rs]
            sc_by_h.append({
                "horizon": HORIZONS[h][0],
                "n_patterns": obs_r["n_patterns"],
                "n_disc": obs_r["n_disc"],
                "n_rep": obs_r["n_rep"],
                "observed": {
                    "tail_counts_disc": obs_r["tail_counts"],
                    "top500_powered": obs_r["top500_powered"],
                    "top500_same_sign": obs_r["top500_same_sign"],
                    "top500_rep_ge_20": obs_r["top500_rep_ge_20"],
                    "top500_rep_ge_25": obs_r["top500_rep_ge_25"],
                    "top500_rep_ge_30": obs_r["top500_rep_ge_30"],
                    "top500_mean_signed_zeta_rep": obs_r["top500_mean_signed_zeta_rep"],
                },
                "perm_null_n1b": {
                    "n_perms": len(perm_rs),
                    "same_sign_med_max": [round(float(np.median(p_same)), 1), int(max(p_same))] if p_same else [0, 0],
                    "rep_ge_20_med_max": [round(float(np.median(p_ge20)), 1), int(max(p_ge20))] if p_ge20 else [0, 0],
                    "rep_ge_25_med_max": [round(float(np.median(p_ge25)), 1), int(max(p_ge25))] if p_ge25 else [0, 0],
                    "rep_ge_30_med_max": [round(float(np.median(p_ge30)), 1), int(max(p_ge30))] if p_ge30 else [0, 0],
                    "mean_zeta_med_max": [round(float(np.median(p_zeta)), 5), round(float(max(p_zeta)), 5)] if p_zeta else [0.0, 0.0],
                    "emp_p_rep_ge_20": round((1 + sum(v >= obs_r["top500_rep_ge_20"] for v in p_ge20)) / (len(p_ge20) + 1), 4),
                    "emp_p_rep_ge_25": round((1 + sum(v >= obs_r["top500_rep_ge_25"] for v in p_ge25)) / (len(p_ge25) + 1), 4),
                    "emp_p_rep_ge_30": round((1 + sum(v >= obs_r["top500_rep_ge_30"] for v in p_ge30)) / (len(p_ge30) + 1), 4),
                },
                "pc20_panel_audit": obs_r["pc20_panel_audit"],
            })
        module_e1[sc] = sc_by_h

    # 2. Candidate nomination strictly on `catalog` for Track A (real + N1b perms) and Track B (real)
    print(f"[{time.time()-t_start:.1f}s] Nominating candidate constellations strictly on catalog (Track A, {n_e2_perms} N1b perms, Track B)...", flush=True)
    nom_tasks: list[dict[str, Any]] = []
    for sc in scopes:
        for pl, c_tgt, l_sd in (("R", 12, 4), ("M", 16, 6)):
            p_list = elig_cols[(sc, pl)].tolist()
            # Track A real
            nom_tasks.append({
                "track": "A", "scope": sc, "pool": pl, "mode": "pc10", "perm_idx": -1,
                "pat_cols": p_list, "c_target": c_tgt, "l_seed": l_sd, "max_keep": 48,
            })
            # Track A end-to-end N1b permutations
            for p_i in range(n_e2_perms):
                nom_tasks.append({
                    "track": "N1b", "scope": sc, "pool": pl, "mode": "pc10", "perm_idx": p_i,
                    "pat_cols": p_list, "c_target": c_tgt, "l_seed": l_sd, "max_keep": 48,
                })
            # Track B real (ancestry-inclusive)
            nom_tasks.append({
                "track": "B", "scope": sc, "pool": pl, "mode": "raw", "perm_idx": -1,
                "pat_cols": p_list, "c_target": c_tgt, "l_seed": l_sd, "max_keep": 32,
            })
    nom_results = _parallel(_nominate_one_cell_worker, nom_tasks, args.workers)

    # 3. Evaluate all nominated constellations strictly on heldout_all (+ fit_only & PC20+panel sensitivity)
    eval_tasks: list[dict[str, Any]] = []
    for nr in nom_results:
        for ci, nom in enumerate(nr["nominations"]):
            eval_tasks.append({
                "track": nr["track"],
                "scope": nr["scope"],
                "pool": nr["pool"],
                "perm_idx": nr["perm_idx"],
                "perm_token": nr["perm_token"],
                "cand_idx": ci,
                "source": nom["source"],
                "catalog_score": nom["catalog_score"],
                "pat_cols": nom["pat_cols"],
                "seed_token": f"evo-real-v1|{nr['track']}|{nr['scope']}|{nr['pool']}|p{nr['perm_idx']}|c{ci}",
            })
    print(f"[{time.time()-t_start:.1f}s] Scoring {len(eval_tasks)} nominated constellations via frozen EvolutionTracker ({args.workers}w)...", flush=True)
    eval_rows = _parallel(_eval_constellation_worker, eval_tasks, args.workers)

    # Assemble structured summaries for Modules E2, E3, E4
    module_e2_track_a: dict[str, Any] = {}
    module_e3_track_b: dict[str, Any] = {}
    module_e4_dossiers: dict[str, Any] = {"track_a": {}, "track_b": {}}

    for sc in scopes:
        for pl in ("R", "M"):
            cell = f"{sc}_Pool{pl}"
            rows_a = [r for r in eval_rows if r["track"] == "A" and r["scope"] == sc and r["pool"] == pl]
            rows_n1b = [r for r in eval_rows if r["track"] == "N1b" and r["scope"] == sc and r["pool"] == pl]
            rows_b = [r for r in eval_rows if r["track"] == "B" and r["scope"] == sc and r["pool"] == pl]

            n1b_by_p: list[dict[str, Any]] = []
            for p_i in range(n_e2_perms):
                sub_p = [r for r in rows_n1b if r["perm_idx"] == p_i]
                n1b_by_p.append({
                    "perm_idx": p_i,
                    "n_nominated": len(sub_p),
                    "n_called_h1_h5": sum(r["label"] in ("H1", "H2", "H3", "H4", "H5") for r in sub_p),
                    "label_counts": dict(sorted(Counter(r["label"] for r in sub_p).items())),
                })
            n1b_h_counts = [x["n_called_h1_h5"] for x in n1b_by_p]
            obs_a_h = sum(r["label"] in ("H1", "H2", "H3", "H4", "H5") for r in rows_a)

            # Compact per-constellation ledger preserving full plausible-history evidence across all nominations
            def _compact_row(r: dict[str, Any]) -> dict[str, Any]:
                out_r = {k: v for k, v in r.items() if k != "dossier"}
                return out_r

            def _ledger_entry(r: dict[str, Any]) -> dict[str, Any]:
                ev = r.get("evidence", {})
                ex = ev.get("existence", {})
                hist = ev.get("history", {})
                cr = hist.get("competitor_refutation", {})
                sd = r.get("sensitivity_and_decomposition")
                return {
                    "cand_idx": r["cand_idx"],
                    "source": r["source"],
                    "label": r["label"],
                    "subtype": r["subtype"],
                    "existence_call": ex.get("call"),
                    "existence_state": ex.get("epistemic_state"),
                    "existence_confidence": ex.get("confidence"),
                    "p_present": ex.get("p_present"),
                    "temporal_span": ex.get("temporal_span"),
                    "strong_epochs": ex.get("strong_epochs"),
                    "history_call": hist.get("call"),
                    "history_state": hist.get("epistemic_state"),
                    "history_confidence": hist.get("confidence"),
                    "history_evaluable": hist.get("evaluable"),
                    "unresolved_reason": hist.get("unresolved_reason"),
                    "principal_competitor": hist.get("principal_competitor"),
                    "plausible_histories": hist.get("plausible_histories"),
                    "calibrated_posteriors": hist.get("calibrated_posteriors"),
                    "h3_actively_refuted": cr.get("h3_actively_refuted"),
                    "h2_actively_refuted": cr.get("h2_actively_refuted"),
                    "early_cut_powered": cr.get("early_cut_powered"),
                    "early_cut_carriers": cr.get("early_cut_carriers"),
                    "early_cut_s1_chroms": cr.get("early_cut_s1_chroms"),
                    "early_cut_s2_chroms": cr.get("early_cut_s2_chroms"),
                    "out_of_envelope_high_snr": hist.get("out_of_envelope_high_snr"),
                    "missing_discriminators": hist.get("missing_discriminators"),
                    "epoch_k": r["epoch_k"],
                    "epoch_dll_raw": r["epoch_dll_raw"],
                    "epoch_dll_adj": r["epoch_dll_adj"],
                    "pc20p_label": sd["pc20p_label"] if sd else None,
                    "fit_only_label": sd["fit_only_label"] if sd else None,
                    "narrative": ev.get("narrative"),
                }

            module_e2_track_a[cell] = {
                "summary": _summarize_track_records(rows_a),
                "n1b_end_to_end_null": {
                    "n_perms": n_e2_perms,
                    "called_h1_h5_per_perm": n1b_h_counts,
                    "called_h1_h5_med_max": [round(float(np.median(n1b_h_counts)), 1), int(max(n1b_h_counts))] if n1b_h_counts else [0, 0],
                    "emp_p_called_h1_h5": round((1 + sum(v >= obs_a_h for v in n1b_h_counts)) / (len(n1b_h_counts) + 1), 4),
                    "by_perm": n1b_by_p,
                },
                "called_constellations": [
                    _compact_row(r) for r in rows_a if r["label"] in ("H1", "H2", "H3", "H4", "H5")
                ],
                "plausible_history_ledger": [_ledger_entry(r) for r in rows_a],
            }
            module_e3_track_b[cell] = {
                "summary": _summarize_track_records(rows_b),
                "called_constellations": [
                    _compact_row(r) for r in rows_b if r["label"] in ("H1", "H2", "H3", "H4", "H5")
                ],
                "plausible_history_ledger": [_ledger_entry(r) for r in rows_b],
            }
            module_e4_dossiers["track_a"][cell] = _select_worked_dossiers(rows_a, max_per_label=3, track="A")
            module_e4_dossiers["track_b"][cell] = _select_worked_dossiers(rows_b, max_per_label=3, track="B")

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    payload = {
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pattern_atlas": __version__,
            "toolkit": toolkit_versions(),
        },
        "pins": catalog_pins(),
        "frozen_thresholds": asdict(FROZEN_THRESHOLDS),
        "evidence_calibrator_provenance": (
            DEFAULT_EVIDENCE_CALIBRATOR.provenance if DEFAULT_EVIDENCE_CALIBRATOR is not None else None
        ),
        "roster_horizons": {
            sc: {
                "horizons": [h[0] for h in HORIZONS],
                "n_cat": [len(x) for x in scope_horizon_rows(st, sc, "cat")],
                "n_held_all": [len(x) for x in scope_horizon_rows(st, sc, "held_all")],
                "n_fit_only": [len(x) for x in scope_horizon_rows(st, sc, "fit_only")],
            }
            for sc in scopes
        },
        "eligible_pattern_counts": {f"{s}_Pool{p}": int(len(v)) for (s, p), v in elig_cols.items()},
        "n_panel_dummies_pc20p": len(st.panel_dummy_names),
        "module_e1_cross_chrom_census": module_e1,
        "module_e2_track_a_pc10": module_e2_track_a,
        "module_e3_track_b_ancestry_inclusive": module_e3_track_b,
        "module_e4_worked_dossiers": module_e4_dossiers,
    }
    _STATE = None
    print(f"[{time.time()-t_start:.1f}s] Phase 2 empirical evolution scan complete (peak RSS {rss_mb:.1f} MiB).", flush=True)
    return payload


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Phase 2 real-data multi-chromosome pattern evolution scan on atlas-catalog.")
    ap.add_argument("--store", type=Path, required=True, help="Frozen atlas-catalog store directory")
    ap.add_argument("--panel-dir", type=Path, required=True, help="Verified 45-panel genotype bundle directory")
    ap.add_argument("--release-dir", type=Path, required=True, help="Pinned genetic-networks release directory")
    ap.add_argument("--out", type=Path, default=None, help="Output canonical JSON path")
    ap.add_argument("--workers", type=int, default=8, help="Worker processes (1..16)")
    ap.add_argument("--pilot", action="store_true", help="Run <30s timing/RAM pilot before full execution")
    ap.add_argument("--n-e1-perms", type=int, default=19, help="Permutation replicates for Module E1 N1b null")
    ap.add_argument("--n-e2-perms", type=int, default=5, help="End-to-end genome-wide N1b permutations for Module E2")
    args = ap.parse_args(argv)

    payload = run_empirical_evolution(args)
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(canonical_json(payload) + "\n", encoding="utf-8")
        print(f"Wrote {args.out} ({args.out.stat().st_size} bytes, sha256={file_sha256(args.out)})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
