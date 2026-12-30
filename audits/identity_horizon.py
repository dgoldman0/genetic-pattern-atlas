"""Study 3: Empirical predictive-identity degradation curves and simulated turnover phase boundaries."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import math
import multiprocessing
from pathlib import Path
import time
from typing import Any

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.components import pattern_node_id
from pattern_atlas.models.association_graph import maximal_groups, replicated_edges
from pattern_atlas.models.correlations import correlation_stats
from pattern_atlas.models.modularity import (
    bridge_control_groups,
    bridge_linked,
    chain_spans_horizon,
    evaluate_degradation_curve,
    paired_bootstrap_asymmetry,
    parameterized_transitions,
    partial_prediction_summary,
    spearman_corr,
    turnover_groups,
)
from pattern_atlas.models.quartets import normalize as quartet_normalize
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.research.chronology import N_HORIZONS
from pattern_atlas.research.dynamics import (
    HIERARCHICAL_JSON_SHA256,
    build_cis_workspace,
    contiguous_cis_blocks,
)
from pattern_atlas.research.evolution import EvolutionState, build_evolution_state
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.measurements import discovery_and_replication, measure_members
from pattern_atlas.research.patterns import index_patterns, mapped_windows
from pattern_atlas.research.simulation import (
    CHROMS as SIM_CHROMS,
    observe as sim_observe,
    paired_draws as sim_paired_draws,
    prepare as sim_prepare,
    scaled as sim_scaled,
)

DESIGN_FILE = Path(__file__).with_name("IDENTITY_HORIZON_DESIGN.md")
FRACTIONS_TRANS = (0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875)
TAUS = (0.20, 0.33, 0.50, 0.67)
SIM_CASES = (
    ("turn_k0", "turnover", 0, 0.48, 0.36),
    ("turn_k1", "turnover", 1, 0.48, 0.36),
    ("turn_k2", "turnover", 2, 0.48, 0.36),
    ("turn_k3", "turnover", 3, 0.48, 0.36),
    ("turn_k4", "turnover", 4, 0.48, 0.36),
    ("mod_k1", "turnover", 1, 0.22, 0.12),
    ("mod_k2", "turnover", 2, 0.22, 0.12),
    ("bridge_2", "bridge", 2, 0.48, 0.36),
    ("bridge_3", "bridge", 3, 0.48, 0.36),
    ("population_null", "null", 0, 0.0, 0.0),
)


def _load_target_patterns(
    evolution_json: Path,
    hierarchical_json: Path,
    st: EvolutionState,
) -> tuple[list[dict[str, Any]], dict[str, str]]:
    """Collect the 27 Track B named biographies plus the 4 structural benchmark dossiers."""
    evo_bytes = evolution_json.read_bytes()
    hier_bytes = hierarchical_json.read_bytes()
    hier_sha = sha256(hier_bytes).hexdigest()
    if hier_sha != HIERARCHICAL_JSON_SHA256:
        raise ValueError(f"hierarchical.json SHA-256 mismatch: {hier_sha}")
    evo = json.loads(evo_bytes.decode("utf-8"))
    hier = json.loads(hier_bytes.decode("utf-8"))
    valid_pids = {p.pattern_id for p in st.patterns}

    targets: list[dict[str, Any]] = []
    seen: set[tuple[str, str]] = set()
    for cell, blk in evo["module_e3_track_b_ancestry_inclusive"].items():
        scope = "Global" if cell.startswith("Global") else "WestEurasia"
        for idx, c in enumerate(blk["called_constellations"]):
            pids = list(c["pattern_ids"])
            chs = [int(x) for x in c["chroms"]]
            if not all(p in valid_pids for p in pids):
                continue
            nid = pattern_node_id(chs, pids)
            if (scope, nid) in seen:
                continue
            seen.add((scope, nid))
            targets.append({
                "node_id": nid,
                "label": f"{cell}[{idx}]",
                "scope": scope,
                "source": "evolution_biography",
                "pattern_ids": pids,
                "chroms": chs,
                "active_by_epoch": c.get("active_by_epoch"),
            })

    # Add the 4 landmark structural benchmark dossiers
    landmarks = (
        ("Global", "Global_PoolM_TrackB", "hpat_e7a7b55f1bc9"),
        ("Global", "Global_PoolM_TrackB", "hpat_a23560e85d63"),
        ("WestEurasia", "WestEurasia_PoolM_TrackB", "hpat_45081b20fea5"),
        ("WestEurasia", "WestEurasia_PoolR_TrackB", "hpat_47457fdc7b69"),
    )
    for scope, cell, want_id in landmarks:
        for nd in hier["module_h1_self_nesting_dags"][cell]["nodes"]:
            if nd["node_id"] == want_id:
                pids = list(nd["pattern_ids"])
                chs = [int(x) for x in nd["chroms"]]
                if (scope, want_id) in seen:
                    # Mark existing biography entry as also a landmark
                    for t in targets:
                        if t["scope"] == scope and t["node_id"] == want_id:
                            t["is_landmark"] = True
                elif all(p in valid_pids for p in pids):
                    seen.add((scope, want_id))
                    targets.append({
                        "node_id": want_id,
                        "label": f"landmark:{want_id}",
                        "scope": scope,
                        "source": "hierarchical_landmark",
                        "is_landmark": True,
                        "pattern_ids": pids,
                        "chroms": chs,
                        "active_by_epoch": None,
                    })
                break

    return targets, {
        "evolution_json_sha256": sha256(evo_bytes).hexdigest(),
        "hierarchical_json_sha256": hier_sha,
    }


def _select_substitutes(
    st: EvolutionState,
    targets: list[dict[str, Any]],
    rows: np.ndarray,
) -> dict[tuple[str, str], dict[str, str]]:
    """Pre-select frequency-matched random and ancestry-matched same-chromosome substitutes on catalog."""
    cat_mask = st.is_cat[rows]
    cat_rows = rows[cat_mask]

    # Compute catalog carrier frequency & 10-PC profile vector for every candidate pattern in st.patterns
    by_chrom: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for p in st.patterns:
        c = int(p.chrom)
        obs = st.o_mat[cat_rows, p.idx]
        if int(obs.sum()) < 200:
            continue
        vals = st.p_mat[cat_rows[obs], p.idx].astype(np.float64)
        freq = float(vals.mean())
        if freq < 0.005 or freq > 0.99:
            continue
        # 10-PC profile direction (normalized correlation vector with LOCO PC1..PC10)
        pcs = st.cov10_by_chrom[c][cat_rows[obs], :10]
        v_c = vals - freq
        vn = float(np.linalg.norm(v_c))
        if vn < 1e-8:
            continue
        pc_c = pcs - pcs.mean(axis=0)
        pc_n = np.maximum(np.linalg.norm(pc_c, axis=0), 1e-8)
        prof = (v_c @ pc_c) / (vn * pc_n)
        pnorm = float(np.linalg.norm(prof))
        prof_u = prof / max(pnorm, 1e-8)
        by_chrom[c].append({
            "pid": p.pattern_id,
            "tier": p.tier,
            "freq": freq,
            "prof_u": prof_u,
        })

    meta_by_pid = {p.pattern_id: p for p in st.patterns}
    pid_info = {item["pid"]: item for items in by_chrom.values() for item in items}
    sub_map: dict[tuple[str, str], dict[str, str]] = {}

    for tgt in targets:
        excl = set(tgt["pattern_ids"])
        for pid in tgt["pattern_ids"]:
            p = meta_by_pid[pid]
            c = int(p.chrom)
            info = pid_info.get(pid)
            target_freq = info["freq"] if info is not None else float(p.pi_global)
            target_prof = info["prof_u"] if info is not None else None
            cands = [item for item in by_chrom[c] if item["pid"] not in excl]
            if not cands:
                continue
            # Frequency-matched pool: closest 25 candidates in |freq - target_freq|
            cands_sorted = sorted(cands, key=lambda x: (abs(x["freq"] - target_freq), x["pid"]))
            freq_pool = cands_sorted[:max(15, min(35, len(cands_sorted)))]
            # Random-ancestry substitute: deterministic hash pick from frequency-matched pool (preferring low PC cosine)
            rng = np.random.default_rng(deterministic_seed(f"sub-rand|{tgt['node_id']}|{pid}"))
            rand_pick = freq_pool[int(rng.integers(0, len(freq_pool)))]
            # Ancestry-matched substitute: highest PC10 profile cosine inside frequency-matched pool (falling back to all cands)
            if target_prof is not None:
                anc_pool = sorted(
                    cands_sorted[:max(40, min(100, len(cands_sorted)))],
                    key=lambda x: (-float(np.dot(x["prof_u"], target_prof)), abs(x["freq"] - target_freq), x["pid"]),
                )
                anc_pick = anc_pool[0]
                anc_cos = float(np.dot(anc_pick["prof_u"], target_prof))
            else:
                anc_pick = freq_pool[0]
                anc_cos = 0.0
            sub_map[(tgt["node_id"], pid)] = {
                "random": rand_pick["pid"],
                "ancestry": anc_pick["pid"],
                "ancestry_cos": round(anc_cos, 4),
            }
    return sub_map


_I1A_CTX: dict[str, Any] | None = None


def _init_i1a_worker(ctx: dict[str, Any]) -> None:
    global _I1A_CTX
    _I1A_CTX = ctx


def _safe_row_mean(mat: np.ndarray) -> np.ndarray:
    """Row mean over finite entries without RuntimeWarning on all-NaN rows."""
    ok = np.isfinite(mat)
    cnt = ok.sum(axis=1)
    tot = np.where(ok, mat, 0.0).sum(axis=1)
    return np.where(cnt > 0, tot / np.maximum(cnt, 1), np.nan)


def _eval_one_trans_target(tgt: dict[str, Any], ctx: dict[str, Any] | None = None) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    if ctx is None:
        ctx = _I1A_CTX
    assert ctx is not None
    name_to_idx = ctx["name_to_idx"]
    sub_map = ctx["sub_map"]
    norm_cache = ctx["norm_cache"]
    n_controls = int(ctx["n_controls"])

    scope = tgt["scope"]
    pids = tgt["pattern_ids"]
    m_len = len(pids)
    idxs = [name_to_idx[p] for p in pids]
    rand_idxs = [name_to_idx[sub_map[(tgt["node_id"], p)]["random"]] for p in pids if (tgt["node_id"], p) in sub_map]
    anc_idxs = [name_to_idx[sub_map[(tgt["node_id"], p)]["ancestry"]] for p in pids if (tgt["node_id"], p) in sub_map]
    has_subs = len(rand_idxs) == m_len and len(anc_idxs) == m_len

    pat_entry: dict[str, Any] = {
        "node_id": tgt["node_id"],
        "label": tgt["label"],
        "scope": scope,
        "source": tgt["source"],
        "is_landmark": bool(tgt.get("is_landmark", False)),
        "breadth_l": m_len,
        "chroms": tgt["chroms"],
        "mean_ancestry_sub_cos": round(float(np.mean([sub_map[(tgt["node_id"], p)]["ancestry_cos"] for p in pids if (tgt["node_id"], p) in sub_map])), 4) if has_subs else None,
        "regimes": {},
    }
    hist_pts: list[dict[str, Any]] = []

    for mode_label, adjusted in (("adjusted", True), ("raw", False)):
        val_s, train_s, strata_s, h_s = norm_cache[(scope, adjusted)]
        early_cat = train_s & np.isin(h_s, (0, 1))
        coh = np.zeros(m_len, dtype=np.float64)
        for i in range(m_len):
            zs = []
            for j in range(m_len):
                if i == j:
                    continue
                v = early_cat & np.isfinite(val_s[:, idxs[i]]) & np.isfinite(val_s[:, idxs[j]])
                cs = correlation_stats(val_s[:, idxs[i]], val_s[:, idxs[j]], v, min_n=12)
                if cs is not None:
                    zs.append(cs.zeta)
            coh[i] = float(np.mean(zs)) if zs else 0.0

        n_folds = 4 if m_len >= 8 else m_len
        fold_curves_drop: list[dict[str, Any]] = []
        fold_curves_rand: list[dict[str, Any]] = []
        fold_curves_anc: list[dict[str, Any]] = []

        for f_i in range(n_folds):
            tgt_pos = [j for j in range(m_len) if j % n_folds == f_i]
            pred_pos = [j for j in range(m_len) if j % n_folds != f_i]
            if not tgt_pos or len(pred_pos) < 2:
                continue
            x_p = val_s[:, [idxs[j] for j in pred_pos]].astype(np.float64)
            y_t = val_s[:, [idxs[j] for j in tgt_pos]].astype(np.float64)
            pred_coh = [coh[j] for j in pred_pos]
            core_order = sorted(range(len(pred_pos)), key=lambda k: (-pred_coh[k], k))

            fracs = (0.0, 0.25, 0.5, 0.75) if len(pred_pos) <= 6 else FRACTIONS_TRANS
            sub_rand = val_s[:, [rand_idxs[j] for j in pred_pos]].astype(np.float64) if has_subs else None
            sub_anc = val_s[:, [anc_idxs[j] for j in pred_pos]].astype(np.float64) if has_subs else None

            res_r = evaluate_degradation_curve(
                x_p, y_t, train_s, strata_s,
                core_order=core_order, fractions=fracs, substitute_pool=sub_rand,
                n_random=16, n_controls=n_controls, min_n=80,
                seed=deterministic_seed(f"i1a|{tgt['node_id']}|{mode_label}|r|{f_i}"),
            )
            fold_curves_drop.append(res_r["dropout"])
            if "replacement" in res_r:
                fold_curves_rand.append(res_r["replacement"])
            if sub_anc is not None:
                res_a = evaluate_degradation_curve(
                    x_p, y_t, train_s, strata_s,
                    core_order=core_order, fractions=fracs, substitute_pool=sub_anc,
                    include_dropout=False, n_random=16, n_controls=n_controls, min_n=80,
                    seed=deterministic_seed(f"i1a|{tgt['node_id']}|{mode_label}|a|{f_i}"),
                )
                if "replacement" in res_a:
                    fold_curves_anc.append(res_a["replacement"])

        def _agg_folds(fold_list: list[dict[str, Any]]) -> dict[str, Any] | None:
            if not fold_list:
                return None
            agg: dict[str, Any] = {}
            for track in ("core_first", "periphery_first", "random"):
                by_f: dict[float, list[dict[str, Any]]] = defaultdict(list)
                for fc in fold_list:
                    for pt in fc[track]:
                        by_f[round(pt["fraction"], 2)].append(pt)
                pts = []
                for fk in sorted(by_f):
                    gs = [p["gain"] for p in by_f[fk] if p["gain"] is not None]
                    ex = [bool(p["exceeds_null"]) for p in by_f[fk]]
                    nm = [p["null_max"] for p in by_f[fk] if p["null_max"] is not None]
                    pts.append({
                        "fraction": fk,
                        "mean_gain": round(float(np.mean(gs)), 4) if gs else None,
                        "null_max_mean": round(float(np.mean(nm)), 4) if nm else None,
                        "folds_exceeding_null": f"{sum(ex)}/{len(ex)}",
                        "exceeds_majority": bool(ex and sum(ex) > 0.5 * len(ex)),
                    })
                base_g = pts[0]["mean_gain"] if pts else None
                f50 = None
                fnull = None
                if base_g is not None and base_g > 0.0:
                    for pt in pts:
                        if f50 is None and (pt["mean_gain"] is None or pt["mean_gain"] <= 0.5 * base_g):
                            f50 = pt["fraction"]
                        if fnull is None and not pt["exceeds_majority"]:
                            fnull = pt["fraction"]
                agg[track] = {"curve": pts, "f_50": f50, "f_null": fnull}
            return agg

        pat_entry["regimes"][mode_label] = {
            "dropout": _agg_folds(fold_curves_drop),
            "replace_random": _agg_folds(fold_curves_rand),
            "replace_ancestry_matched": _agg_folds(fold_curves_anc),
        }

        if tgt["active_by_epoch"] is not None and scope == "Global":
            act = tgt["active_by_epoch"]
            for t in range(len(act) - 1):
                a0 = set(act[t])
                a1 = set(act[t + 1])
                if len(a0) < 2 or len(a1) < 2:
                    continue
                jacc = len(a0 & a1) / max(len(a0 | a1), 1)
                mt_tr = train_s & (h_s == t + 1)
                mt_te = (~train_s) & (h_s == t + 1)
                if int(mt_tr.sum()) < 80 or int(mt_te.sum()) < 80:
                    continue
                x0_all = _safe_row_mean(val_s[:, [idxs[i] for i in sorted(a0)]])
                y1_all = val_s[:, [idxs[i] for i in sorted(a1)]].astype(np.float64)
                base_sse = 0.0
                mod_sse = 0.0
                for col_j in range(y1_all.shape[1]):
                    m_tr = mt_tr & np.isfinite(x0_all) & np.isfinite(y1_all[:, col_j])
                    m_te = mt_te & np.isfinite(x0_all) & np.isfinite(y1_all[:, col_j])
                    if int(m_tr.sum()) < 80 or int(m_te.sum()) < 80:
                        continue
                    xt, yt = x0_all[m_tr], y1_all[m_tr, col_j]
                    xm, ym = float(xt.mean()), float(yt.mean())
                    vx = float(((xt - xm) ** 2).sum())
                    if vx <= 1e-10:
                        continue
                    sl = float(((xt - xm) @ (yt - ym)) / vx)
                    xe, ye = x0_all[m_te], y1_all[m_te, col_j]
                    base_sse += float(((ye - ym) ** 2).sum())
                    mod_sse += float(((ye - (ym + sl * (xe - xm))) ** 2).sum())
                if base_sse > 1e-10:
                    hist_pts.append({
                        "node_id": tgt["node_id"],
                        "mode": mode_label,
                        "transition": f"H{t}->H{t+1}",
                        "turnover_1_minus_j": round(1.0 - jacc, 4),
                        "gain": round(100.0 * (1.0 - mod_sse / base_sse), 4),
                    })
    return pat_entry, hist_pts


def _run_module_i1a_trans(
    st: EvolutionState,
    rows: np.ndarray,
    targets: list[dict[str, Any]],
    sub_map: dict[tuple[str, str], dict[str, str]],
    n_controls: int,
    workers: int,
) -> dict[str, Any]:
    """Module I1a: Empirical trans dropout/replacement curves and historical active-set turnover."""
    all_names = sorted(
        {pid for t in targets for pid in t["pattern_ids"]}
        | {v["random"] for v in sub_map.values()}
        | {v["ancestry"] for v in sub_map.values()}
    )
    meta, split, _, _, _ = measure_members(st, all_names, rows)
    name_to_idx = {name: j for j, name in enumerate(all_names)}
    all_chroms = [meta[n]["chrom"] for n in all_names]

    train_all = st.is_cat[rows]
    countries_all = np.array(st.countries)[rows]
    horizons_all = st.horizon_id[rows]
    assays_all = st.assay_cat[rows]
    regions_all = st.region_id[rows]

    norm_cache: dict[tuple[str, bool], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    for scope in ("Global", "WestEurasia"):
        keep = np.ones(len(rows), dtype=bool) if scope == "Global" else (regions_all == 0)
        ids = rows[keep]
        train_s = train_all[keep]
        lbls = [(a, int(h), int(b), bool(tr)) for a, h, b, tr in zip(
            countries_all[keep], horizons_all[keep], assays_all[keep], train_s, strict=True,
        )]
        grp_map = {lbl: j for j, lbl in enumerate(sorted(set(lbls)))}
        strata_s = np.array([grp_map[lbl] for lbl in lbls], dtype=np.int64)
        for adjusted in (True, False):
            val_s = np.full((len(ids), len(all_names)), np.nan, dtype=np.float32)
            for h in range(N_HORIZONS):
                hm = horizons_all[keep] == h
                if int((hm & train_s).sum()) < 80:
                    continue
                sub_ids = ids[hm]
                cov_h = {c: st.cov10_by_chrom[c][sub_ids] for c in CHROMS}
                vh = quartet_normalize(
                    split[0][keep][hm].T, split[1][keep][hm].T, all_chroms, cov_h, train_s[hm], adjusted, min_rows=80,
                ).T
                val_s[hm] = vh
            norm_cache[(scope, adjusted)] = (val_s, train_s, strata_s, horizons_all[keep])

    ctx = {
        "name_to_idx": name_to_idx,
        "sub_map": sub_map,
        "norm_cache": norm_cache,
        "n_controls": n_controls,
    }
    if workers <= 1:
        pairs = [_eval_one_trans_target(t, ctx) for t in targets]
    else:
        mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(
            max_workers=min(workers, len(targets)),
            mp_context=mp,
            initializer=_init_i1a_worker,
            initargs=(ctx,),
        ) as pool:
            pairs = list(pool.map(_eval_one_trans_target, targets))
    pattern_reports = [p for p, _ in pairs]
    hist_turnover_points = [pt for _, pts in pairs for pt in pts]

    # Aggregate core-vs-periphery asymmetry and horizon distributions across patterns
    agg_summary: dict[str, Any] = {}
    for scope in ("Global", "WestEurasia"):
        sub_pats = [p for p in pattern_reports if p["scope"] == scope]
        sc_out: dict[str, Any] = {"n_patterns": len(sub_pats)}
        for mode_label in ("adjusted", "raw"):
            base_gains, base_exceeds = [], 0
            p25_vals, c25_vals, p50_vals, c50_vals = [], [], [], []
            f50_drop, fnull_drop, f50_rand, fnull_rand, f50_anc, fnull_anc = [], [], [], [], [], []
            for p in sub_pats:
                reg = p["regimes"][mode_label]
                dr = reg["dropout"]
                if dr is None:
                    continue
                g0 = dr["random"]["curve"][0]["mean_gain"]
                if g0 is not None:
                    base_gains.append(g0)
                if dr["random"]["curve"][0]["exceeds_majority"]:
                    base_exceeds += 1
                    if dr["random"]["f_50"] is not None:
                        f50_drop.append(dr["random"]["f_50"])
                    if dr["random"]["f_null"] is not None:
                        fnull_drop.append(dr["random"]["f_null"])
                    if reg["replace_random"] is not None:
                        if reg["replace_random"]["random"]["f_50"] is not None:
                            f50_rand.append(reg["replace_random"]["random"]["f_50"])
                        if reg["replace_random"]["random"]["f_null"] is not None:
                            fnull_rand.append(reg["replace_random"]["random"]["f_null"])
                    if reg["replace_ancestry_matched"] is not None:
                        if reg["replace_ancestry_matched"]["random"]["f_50"] is not None:
                            f50_anc.append(reg["replace_ancestry_matched"]["random"]["f_50"])
                        if reg["replace_ancestry_matched"]["random"]["f_null"] is not None:
                            fnull_anc.append(reg["replace_ancestry_matched"]["random"]["f_null"])
                # Core vs periphery at closest fraction to 0.25 and 0.50
                for target_f, pv, cv in ((0.25, p25_vals, c25_vals), (0.50, p50_vals, c50_vals)):
                    p_pt = min(dr["periphery_first"]["curve"], key=lambda x: abs(x["fraction"] - target_f))
                    c_pt = min(dr["core_first"]["curve"], key=lambda x: abs(x["fraction"] - target_f))
                    if abs(p_pt["fraction"] - target_f) <= 0.13 and p_pt["mean_gain"] is not None and c_pt["mean_gain"] is not None:
                        pv.append(p_pt["mean_gain"])
                        cv.append(c_pt["mean_gain"])
            sc_out[mode_label] = {
                "n_baseline_exceeds_null": f"{base_exceeds}/{len(sub_pats)}",
                "baseline_gain_median": round(float(np.median(base_gains)), 4) if base_gains else None,
                "dropout_f50_median": round(float(np.median(f50_drop)), 3) if f50_drop else None,
                "dropout_fnull_median": round(float(np.median(fnull_drop)), 3) if fnull_drop else None,
                "replace_random_f50_median": round(float(np.median(f50_rand)), 3) if f50_rand else None,
                "replace_random_fnull_median": round(float(np.median(fnull_rand)), 3) if fnull_rand else None,
                "replace_ancestry_f50_median": round(float(np.median(f50_anc)), 3) if f50_anc else None,
                "replace_ancestry_fnull_median": round(float(np.median(fnull_anc)), 3) if fnull_anc else None,
                "periph_minus_core_at_25pct": paired_bootstrap_asymmetry(
                    np.array(p25_vals), np.array(c25_vals),
                    n_boot=1000, n_perm=999, seed=deterministic_seed(f"i1a_cp|{scope}|{mode_label}|25"),
                ),
                "periph_minus_core_at_50pct": paired_bootstrap_asymmetry(
                    np.array(p50_vals), np.array(c50_vals),
                    n_boot=1000, n_perm=999, seed=deterministic_seed(f"i1a_cp|{scope}|{mode_label}|50"),
                ),
            }
        agg_summary[scope] = sc_out

    # Historical turnover regression summary
    hist_summary: dict[str, Any] = {}
    for mode_label in ("adjusted", "raw"):
        pts = [pt for pt in hist_turnover_points if pt["mode"] == mode_label]
        if pts:
            xs = np.array([pt["turnover_1_minus_j"] for pt in pts])
            ys = np.array([pt["gain"] for pt in pts])
            hist_summary[mode_label] = {
                "n_transitions": len(pts),
                "n_nonzero_turnover": int(np.sum(xs > 0.0)),
                "turnover_vs_gain": partial_prediction_summary(
                    xs, ys, None, n_perm=999, seed=deterministic_seed(f"i1a_hist|{mode_label}"),
                ),
            }

    return {
        "aggregate": agg_summary,
        "historical_active_turnover": hist_summary,
        "landmarks": [p for p in pattern_reports if p["is_landmark"]],
        "all_patterns": [
            {
                "node_id": p["node_id"],
                "label": p["label"],
                "scope": p["scope"],
                "breadth_l": p["breadth_l"],
                "adjusted_base_gain": p["regimes"]["adjusted"]["dropout"]["random"]["curve"][0]["mean_gain"] if p["regimes"]["adjusted"]["dropout"] else None,
                "adjusted_base_exceeds": p["regimes"]["adjusted"]["dropout"]["random"]["curve"][0]["exceeds_majority"] if p["regimes"]["adjusted"]["dropout"] else False,
                "adjusted_drop_f50": p["regimes"]["adjusted"]["dropout"]["random"]["f_50"] if p["regimes"]["adjusted"]["dropout"] else None,
                "adjusted_drop_fnull": p["regimes"]["adjusted"]["dropout"]["random"]["f_null"] if p["regimes"]["adjusted"]["dropout"] else None,
                "adjusted_rand_fnull": p["regimes"]["adjusted"]["replace_random"]["random"]["f_null"] if p["regimes"]["adjusted"]["replace_random"] else None,
                "adjusted_anc_fnull": p["regimes"]["adjusted"]["replace_ancestry_matched"]["random"]["f_null"] if p["regimes"]["adjusted"]["replace_ancestry_matched"] else None,
                "raw_base_gain": p["regimes"]["raw"]["dropout"]["random"]["curve"][0]["mean_gain"] if p["regimes"]["raw"]["dropout"] else None,
                "raw_rand_f50": p["regimes"]["raw"]["replace_random"]["random"]["f_50"] if p["regimes"]["raw"]["replace_random"] else None,
                "raw_anc_f50": p["regimes"]["raw"]["replace_ancestry_matched"]["random"]["f_50"] if p["regimes"]["raw"]["replace_ancestry_matched"] else None,
            }
            for p in pattern_reports
        ],
    }


_I1B_CTX: dict[str, Any] | None = None


def _init_i1b_worker(ctx: dict[str, Any]) -> None:
    global _I1B_CTX
    _I1B_CTX = ctx


def _eval_one_cis_chrom_i1b(chrom: int, ctx: dict[str, Any] | None = None) -> dict[str, Any]:
    if ctx is None:
        ctx = _I1B_CTX
    assert ctx is not None
    cis_c = ctx["cis_ws"][chrom]
    blocks_c = ctx["cis_blocks"][chrom]
    cov10_c = ctx["cov10_by_chrom"][chrom]
    scope_data = ctx["scope_data"]
    n_controls = int(ctx["n_controls"])

    leads = [lw for lw in cis_c["lead_windows"] if "half_a_p" in lw]
    res_by_scope: dict[str, Any] = {}
    for scope in ("WestEurasia", "Global"):
        ids, train_s, strata_s = scope_data[scope]
        drop_c = {k: [] for k in (0, 1, 2)}
        core_c = {k: [] for k in (0, 1, 2)}
        periph_c = {k: [] for k in (0, 1, 2)}
        rep_c = {k: [] for k in (0, 1, 2, 3)}
        f50_d, fnull_d, f50_r, fnull_r = [], [], [], []
        n_tested = 0
        n_base_sig = 0

        if len(leads) >= 8:
            cov_c = {chrom: cov10_c[ids]}
            vals = np.vstack([np.where(train_s, lw["half_a_p"][ids], lw["half_b_p"][ids]) for lw in leads])
            cfs = np.vstack([np.where(train_s, lw["half_a_cf"][ids], lw["half_b_cf"][ids]) for lw in leads])
            chs = np.full(len(leads), chrom, dtype=np.int64)
            norm_mat = quartet_normalize(vals, cfs, chs, cov_c, train_s, True, min_rows=80)
            norm_by_vid = {lw["vid"]: norm_mat[i] for i, lw in enumerate(leads)}

            for blk in blocks_c:
                vids = [w["vids"][0] for w in blk["windows"]]
                if not all(v in norm_by_vid for v in vids):
                    continue
                x_p = np.column_stack([norm_by_vid[v] for v in vids[:3]]).astype(np.float64)
                y_t = norm_by_vid[vids[3]][:, None].astype(np.float64)
                far = [lw["vid"] for lw in leads if lw["vid"] not in set(vids) and abs(lw["mid_cm"] - blk["end_cm"]) >= 15.0]
                if len(far) < 3:
                    continue
                rng = np.random.default_rng(deterministic_seed(f"i1b|{scope}|{blk['block_id']}"))
                sub_vids = [far[i] for i in rng.choice(len(far), size=3, replace=False).tolist()]
                sub_p = np.column_stack([norm_by_vid[v] for v in sub_vids]).astype(np.float64)
                res = evaluate_degradation_curve(
                    x_p, y_t, train_s, strata_s,
                    core_order=[2, 1, 0],
                    fractions=(0.0, 1.0 / 3.0, 2.0 / 3.0),
                    substitute_pool=sub_p,
                    n_random=6,
                    n_controls=n_controls,
                    min_n=80,
                    seed=deterministic_seed(f"i1b-deg|{scope}|{blk['block_id']}"),
                )
                g0 = res["dropout"]["random"][0]["gain"]
                if g0 is None:
                    continue
                n_tested += 1
                for pt in res["dropout"]["random"]:
                    if pt["gain"] is not None:
                        drop_c[pt["k_removed"]].append(pt["gain"])
                for pt in res["dropout"]["core_first"]:
                    if pt["gain"] is not None:
                        core_c[pt["k_removed"]].append(pt["gain"])
                for pt in res["dropout"]["periphery_first"]:
                    if pt["gain"] is not None:
                        periph_c[pt["k_removed"]].append(pt["gain"])
                for pt in res["replacement"]["random"]:
                    if pt["gain"] is not None:
                        rep_c[pt["k_removed"]].append(pt["gain"])
                if res["dropout"]["random"][0]["exceeds_null"]:
                    n_base_sig += 1
                    if res["dropout"]["horizons"]["random"]["f_50"] is not None:
                        f50_d.append(res["dropout"]["horizons"]["random"]["f_50"])
                    if res["dropout"]["horizons"]["random"]["f_null"] is not None:
                        fnull_d.append(res["dropout"]["horizons"]["random"]["f_null"])
                    if res["replacement"]["horizons"]["random"]["f_50"] is not None:
                        f50_r.append(res["replacement"]["horizons"]["random"]["f_50"])
                    if res["replacement"]["horizons"]["random"]["f_null"] is not None:
                        fnull_r.append(res["replacement"]["horizons"]["random"]["f_null"])
        res_by_scope[scope] = {
            "drop": drop_c, "core": core_c, "periph": periph_c, "rep": rep_c,
            "f50_d": f50_d, "fnull_d": fnull_d, "f50_r": f50_r, "fnull_r": fnull_r,
            "n_tested": n_tested, "n_base_sig": n_base_sig,
        }
    return {"chrom": chrom, "scopes": res_by_scope}


def _run_module_i1b_cis(
    st: EvolutionState,
    cis_ws: dict[int, dict[str, Any]],
    cis_blocks: dict[int, list[dict[str, Any]]],
    rows: np.ndarray,
    n_controls: int,
    chrom_list: tuple[int, ...],
    workers: int,
) -> dict[str, Any]:
    """Module I1b: Cis 4-window block dropout/replacement curves on split marker halves."""
    train_all = st.is_cat[rows]
    countries_all = np.array(st.countries)[rows]
    horizons_all = st.horizon_id[rows]
    assays_all = st.assay_cat[rows]
    regions_all = st.region_id[rows]

    scope_data = {}
    for scope in ("WestEurasia", "Global"):
        keep = np.ones(len(rows), dtype=bool) if scope == "Global" else (regions_all == 0)
        ids = rows[keep]
        train_s = train_all[keep]
        lbls = [(a, int(h), int(b), bool(tr)) for a, h, b, tr in zip(
            countries_all[keep], horizons_all[keep], assays_all[keep], train_s, strict=True,
        )]
        grp_map = {lbl: j for j, lbl in enumerate(sorted(set(lbls)))}
        strata_s = np.array([grp_map[lbl] for lbl in lbls], dtype=np.int64)
        scope_data[scope] = (ids, train_s, strata_s)

    ctx = {
        "cis_ws": cis_ws,
        "cis_blocks": cis_blocks,
        "cov10_by_chrom": st.cov10_by_chrom,
        "scope_data": scope_data,
        "n_controls": n_controls,
    }
    if workers <= 1:
        chrom_res = [_eval_one_cis_chrom_i1b(c, ctx) for c in chrom_list]
    else:
        mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(
            max_workers=min(workers, len(chrom_list)),
            mp_context=mp,
            initializer=_init_i1b_worker,
            initargs=(ctx,),
        ) as pool:
            chrom_res = list(pool.map(_eval_one_cis_chrom_i1b, chrom_list))
    chrom_res.sort(key=lambda x: x["chrom"])

    out: dict[str, Any] = {}
    for scope in ("WestEurasia", "Global"):
        drop_curves = {k: [v for cr in chrom_res for v in cr["scopes"][scope]["drop"][k]] for k in (0, 1, 2)}
        core_curves = {k: [v for cr in chrom_res for v in cr["scopes"][scope]["core"][k]] for k in (0, 1, 2)}
        periph_curves = {k: [v for cr in chrom_res for v in cr["scopes"][scope]["periph"][k]] for k in (0, 1, 2)}
        rep_curves = {k: [v for cr in chrom_res for v in cr["scopes"][scope]["rep"][k]] for k in (0, 1, 2, 3)}
        f50_drop_list = [v for cr in chrom_res for v in cr["scopes"][scope]["f50_d"]]
        fnull_drop_list = [v for cr in chrom_res for v in cr["scopes"][scope]["fnull_d"]]
        f50_rep_list = [v for cr in chrom_res for v in cr["scopes"][scope]["f50_r"]]
        fnull_rep_list = [v for cr in chrom_res for v in cr["scopes"][scope]["fnull_r"]]
        n_tested = sum(cr["scopes"][scope]["n_tested"] for cr in chrom_res)
        n_base_sig = sum(cr["scopes"][scope]["n_base_sig"] for cr in chrom_res)

        out[scope] = {
            "n_blocks_tested": n_tested,
            "n_baseline_exceeds_null": f"{n_base_sig}/{n_tested}",
            "dropout_random_mean_gain_by_k": {str(k): round(float(np.mean(v)), 4) if v else None for k, v in drop_curves.items()},
            "dropout_core_first_mean_gain_by_k": {str(k): round(float(np.mean(v)), 4) if v else None for k, v in core_curves.items()},
            "dropout_periph_first_mean_gain_by_k": {str(k): round(float(np.mean(v)), 4) if v else None for k, v in periph_curves.items()},
            "replace_random_mean_gain_by_k": {str(k): round(float(np.mean(v)), 4) if v else None for k, v in rep_curves.items()},
            "core_vs_periph_k1_asymmetry": paired_bootstrap_asymmetry(
                np.array(periph_curves[1]), np.array(core_curves[1]),
                n_boot=1000, n_perm=999, seed=deterministic_seed(f"i1b_cp|{scope}|k1"),
            ),
            "dropout_f50_median": round(float(np.median(f50_drop_list)), 3) if f50_drop_list else None,
            "dropout_fnull_median": round(float(np.median(fnull_drop_list)), 3) if fnull_drop_list else None,
            "replace_f50_median": round(float(np.median(f50_rep_list)), 3) if f50_rep_list else None,
            "replace_fnull_median": round(float(np.median(fnull_rep_list)), 3) if fnull_rep_list else None,
        }
    return out


_SIM_CTX: dict[str, Any] | None = None


def _init_sim_worker(ctx: dict[str, Any]) -> None:
    global _SIM_CTX
    _SIM_CTX = ctx


def _latent_custom(
    kind: str,
    param: int,
    shared: float,
    paired: float,
    h: np.ndarray,
    classes: np.ndarray,
    u: np.ndarray,
) -> tuple[np.ndarray, list[tuple[tuple[int, ...], ...]]]:
    """Generate latent 12-locus carrier indicators for turnover_k, bridge_k, or population_null."""
    z = classes[:, None] * 0.5
    prob = np.where((np.arange(12) // 2) % 2 == 0, 0.04 + 0.48 * z, 0.10 + 0.08 * z)
    if kind == "null":
        groups: list[tuple[tuple[int, ...], ...]] = [() for _ in range(5)]
        return u[:, :12] < prob, groups
    if kind == "turnover":
        groups = turnover_groups(12, 6, param, n_periods=5)
    elif kind == "bridge":
        groups = bridge_control_groups(12, 6, overlap=param, n_periods=5, split_t=2)
    else:
        raise ValueError(kind)

    draws = u[:, :12].copy()
    for t, gs in enumerate(groups):
        active = h == t
        for g in gs:
            if kind == "bridge" and t >= 2:
                # Independent latent channel for the second unrelated group H!
                common = active & (u[:, 14] < shared)
                partners = active & ~common & (u[:, 14] < shared + paired)
                base_col = 15
            else:
                common = active & (u[:, 12] < shared)
                partners = active & ~common & (u[:, 12] < shared + paired)
                base_col = 13
            for k_idx, col in enumerate(g):
                draws[common, col] = u[common, base_col]
                draws[partners, col] = u[partners, 17 + (k_idx // 2) % 3]
    return draws < prob, groups


def _sim_one_seed(seed_idx: int, ctx: dict[str, Any] | None = None) -> dict[str, Any]:
    """Evaluate all turnover and false-bridge scenarios on one paired ancient-DNA simulation seed."""
    if ctx is None:
        ctx = _SIM_CTX
    assert ctx is not None
    cohort = ctx["cohort"]
    inputs = ctx["inputs"]
    bank_idx = 1 + (seed_idx % 4)  # Use the 4 evaluation banks (1..4), preserving bank 0 for calibration
    bank, mask, proj = inputs[bank_idx]
    chroms = np.array([w["chrom"] for w in bank], dtype=np.int64)
    perm, h_true, _, replacement, biased, u, calls, panels = sim_paired_draws(
        cohort, bank, mask, f"identity-horizon|eval|{seed_idx}",
    )
    inv_perm = np.argsort(perm)
    train = cohort.train
    features = np.arange(12, dtype=np.int64)

    seed_out: dict[str, Any] = {}
    for case_name, kind, param, shared, paired in SIM_CASES:
        status_raw, true_groups = _latent_custom(kind, param, shared, paired, h_true, replacement, u)
        status = status_raw[:, inv_perm].astype(np.int8)
        cov, obs = sim_observe(cohort, replacement, proj, status, calls, panels)

        case_res: dict[str, Any] = {}
        for regime, obs_key, h_use, use_mask in (
            ("sparse", "sparse", cohort.horizon, np.ones(len(train), dtype=bool)),
            ("carriers", "carriers", h_true, np.ones(len(train), dtype=bool)),
            ("biased", "sparse", cohort.horizon, biased),
        ):
            blocks = []
            held_blocks = []
            for t in range(5):
                m_t = use_mask & (h_use == t)
                norm = sim_scaled(obs[obs_key], train, chroms, cov["current"], "current", m_t, features).T
                tr_t = train[m_t]
                blocks.append((norm[tr_t], norm[~tr_t]))
                held_blocks.append(norm[~tr_t])
            found_groups = [maximal_groups(replicated_edges(*pair), minimum=4) for pair in blocks]

            # Evaluate each overlap threshold tau
            tau_res = {}
            for tau in TAUS:
                evs = parameterized_transitions(found_groups, min_shared_frac=tau, min_shared=2)
                tau_res[f"{tau:.2f}"] = {
                    "full_chain": int(chain_spans_horizon(found_groups, evs, start_t=0, end_t=4)),
                    "bridged_1_to_2": int(bridge_linked(evs, from_t=1, to_t=2)),
                    "n_cont_links": len(evs),
                }

            # Held-out carrier-score correlation between period t's true group G_t and original G_0 on period-t held-out rows
            corrs_t: list[float | None] = []
            if true_groups[0]:
                g0_mapped = [int(perm[i]) for i in true_groups[0][0]]
                for t in range(5):
                    if not true_groups[t]:
                        corrs_t.append(None)
                        continue
                    gt_mapped = [int(perm[i]) for i in true_groups[t][0]]
                    hb = held_blocks[t]
                    # Mean standardized score across G_0 vs G_t on the same held-out individuals in period t
                    s0 = _safe_row_mean(hb[:, g0_mapped])
                    st_v = _safe_row_mean(hb[:, gt_mapped])
                    valid = np.isfinite(s0) & np.isfinite(st_v)
                    cs = correlation_stats(s0, st_v, valid, min_n=20)
                    corrs_t.append(None if cs is None else round(math.tanh(cs.zeta), 4))
            case_res[regime] = {
                "taus": tau_res,
                "carrier_score_corr_vs_t0": corrs_t,
            }
        seed_out[case_name] = case_res
    return seed_out


def _summarize_module_i2_sim(seed_results: list[dict[str, Any]]) -> dict[str, Any]:
    n_seeds = len(seed_results)
    out: dict[str, Any] = {"n_seeds": n_seeds, "cases": {}}
    for case_name, kind, param, shared, paired in SIM_CASES:
        c_out: dict[str, Any] = {"kind": kind, "param": param, "shared": shared, "paired": paired, "regimes": {}}
        for regime in ("sparse", "carriers", "biased"):
            tau_agg = {}
            for tau in TAUS:
                tk = f"{tau:.2f}"
                chains = sum(r[case_name][regime]["taus"][tk]["full_chain"] for r in seed_results)
                bridges = sum(r[case_name][regime]["taus"][tk]["bridged_1_to_2"] for r in seed_results)
                links = [r[case_name][regime]["taus"][tk]["n_cont_links"] for r in seed_results]
                tau_agg[tk] = {
                    "full_chain": f"{chains}/{n_seeds}",
                    "full_chain_rate": round(chains / n_seeds, 4),
                    "bridged_1_to_2": f"{bridges}/{n_seeds}",
                    "bridged_1_to_2_rate": round(bridges / n_seeds, 4),
                    "mean_cont_links": round(float(np.mean(links)), 3),
                }
            # Mean carrier score correlation vs t=0 per period
            corr_by_t = []
            for t in range(5):
                vals = [
                    r[case_name][regime]["carrier_score_corr_vs_t0"][t]
                    for r in seed_results
                    if len(r[case_name][regime]["carrier_score_corr_vs_t0"]) == 5
                    and r[case_name][regime]["carrier_score_corr_vs_t0"][t] is not None
                ]
                corr_by_t.append(round(float(np.mean(vals)), 4) if vals else None)
            c_out["regimes"][regime] = {
                "by_tau": tau_agg,
                "mean_carrier_score_corr_vs_t0": corr_by_t,
            }
        out["cases"][case_name] = c_out
    return out


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    design_sha = sha256(DESIGN_FILE.read_bytes()).hexdigest()
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    patterns = index_patterns(data.store)
    rows = discovery_and_replication(data)

    # First build baseline evolution state to load targets & select frequency/ancestry substitutes,
    # then ensure all needed local_combination chains are retained for split-half measure_members.
    evo_bytes = args.evolution_json.read_bytes()
    hier_bytes = args.hierarchical_json.read_bytes()
    all_lc_vids = frozenset(f"lc:{lc['vid']}" for c in CHROMS for lc in patterns.combinations[c])
    st = build_evolution_state(data, patterns, workers=args.workers, retain_chains=all_lc_vids)
    targets, report_pins = _load_target_patterns(args.evolution_json, args.hierarchical_json, st)
    sub_map = _select_substitutes(st, targets, rows)
    print(
        f"Loaded catalog & selected substitutes for {len(targets)} trans targets in {time.monotonic() - started:.1f}s",
        flush=True,
    )

    i1a = _run_module_i1a_trans(st, rows, targets, sub_map, args.controls, args.workers) if not args.sim_only else {}
    print(f"Completed Module I1a (trans degradation) after {time.monotonic() - started:.1f}s", flush=True)

    chrom_list = CHROMS if not args.chroms else tuple(int(x) for x in args.chroms.split(","))
    if not args.sim_only:
        cis_ws = build_cis_workspace(data, patterns, workers=args.workers, compute_halves=True)
        m_wins = mapped_windows(patterns, data.positions, data.regions)
        cis_blocks = contiguous_cis_blocks(m_wins, block_size=4, max_gap_cm=2.5, max_span_cm=6.0)
        i1b = _run_module_i1b_cis(st, cis_ws, cis_blocks, rows, args.controls, chrom_list, args.workers)
        print(f"Completed Module I1b (cis degradation) after {time.monotonic() - started:.1f}s", flush=True)
    else:
        i1b = {}

    # Module I2: Simulated turnover vs false-bridge sweep on verified ancient sampling frame
    (sim_cohort, sim_inputs, _), sim_info = sim_prepare(args, design_sha)
    sim_ctx = {"cohort": sim_cohort, "inputs": sim_inputs}
    if args.workers <= 1:
        seed_results = [_sim_one_seed(r, sim_ctx) for r in range(args.seeds)]
    else:
        mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(
            max_workers=min(args.workers, args.seeds),
            mp_context=mp,
            initializer=_init_sim_worker,
            initargs=(sim_ctx,),
        ) as pool:
            seed_results = list(pool.map(_sim_one_seed, range(args.seeds)))
    i2 = _summarize_module_i2_sim(seed_results)
    print(f"Completed Module I2 ({args.seeds} paired seeds) after {time.monotonic() - started:.1f}s", flush=True)

    output = {
        "pins": {
            **catalog_pins(),
            "design_sha256": design_sha,
            **report_pins,
        },
        "versions": data.versions,
        "config": {
            "controls": args.controls,
            "seeds": args.seeds,
            "taus": list(TAUS),
            "chroms": list(chrom_list),
        },
        "module_i1a_trans": i1a,
        "module_i1b_cis": i1b,
        "module_i2_simulation": i2,
        "simulation_frame_info": {
            "ancestry_markers": sim_info["ancestry_markers"],
            "projection_max_error": sim_info["projection_max_error"],
            "horizon_counts": sim_info["horizon_counts"],
        },
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8") as fh:
        fh.write(canonical_json(output) + "\n")
    print(f"Wrote {args.out} in {time.monotonic() - started:.1f}s", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--store", type=Path, required=True)
    ap.add_argument("--release-dir", type=Path, required=True)
    ap.add_argument("--panel-dir", type=Path, required=True)
    ap.add_argument("--evolution-json", type=Path, required=True)
    ap.add_argument("--hierarchical-json", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--controls", type=int, default=99)
    ap.add_argument("--seeds", type=int, default=128)
    ap.add_argument("--chroms", type=str, default="")
    ap.add_argument("--sim-only", action="store_true")
    run(ap.parse_args())


if __name__ == "__main__":
    main()
