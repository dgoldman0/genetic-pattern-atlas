"""Study 2: Symmetric forward-versus-backward internal structure retrodiction (cis and trans)."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import math
import multiprocessing
from pathlib import Path
import time
from typing import Any

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.builders.inputs import CHROMS
from pattern_atlas.models.correlations import CorrStats, correlation_stats, pool_correlations
from pattern_atlas.models.modularity import (
    adjusted_rand_index,
    auroc_score,
    ols_residualize,
    paired_bootstrap_asymmetry,
    partial_prediction_summary,
    random_partition_contrast_test,
    spearman_corr,
    spectral_bipartition,
    vectorized_pair_matrices,
)
from pattern_atlas.models.quartets import measure as quartet_measure
from pattern_atlas.models.quartets import normalize as quartet_normalize
from pattern_atlas.models.quartets import permute_features
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.research.chronology import N_HORIZONS
from pattern_atlas.research.controls import compute_horizon_residuals
from pattern_atlas.research.dynamics import (
    build_cis_workspace,
    contiguous_cis_blocks,
    continuous_geo_weights,
    load_persistent_trans_patterns,
    pool_window_pair_matrix,
    residualize_series_by_horizon,
    sample_size_matched_draws,
)
from pattern_atlas.research.evolution import EvolutionState, build_evolution_state
from pattern_atlas.research.inputs import catalog_pins, load_catalog
from pattern_atlas.research.patterns import index_patterns, mapped_windows

DESIGN_FILE = Path(__file__).with_name("RETRODICTION_DESIGN.md")
EARLY_H = (0, 1)
LATE_H = (3, 4)
PAIR_IDX_4 = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
ADJ_PAIR_POS = (0, 3, 5)  # indices in PAIR_IDX_4 for (0,1), (1,2), (2,3)
LANDMARK_NODES = {
    "Global": ("hpat_e7a7b55f1bc9",),
    "WestEurasia": ("hpat_47457fdc7b69", "hpat_685c92bd9ef3"),
}


def _pool_rows_pair(
    xa: np.ndarray,
    oa: np.ndarray,
    xb: np.ndarray,
    ob: np.ndarray,
    horizon_id: np.ndarray,
    rows: np.ndarray,
    horizons: tuple[int, ...],
) -> CorrStats | None:
    per_t: list[CorrStats | None] = []
    for h in horizons:
        rh = rows[horizon_id[rows] == h]
        if len(rh) < 12:
            per_t.append(None)
            continue
        m = oa[rh] & ob[rh]
        per_t.append(correlation_stats(xa[rh], xb[rh], m, min_n=12))
    return pool_correlations(per_t)


_R1_CTX: dict[str, Any] | None = None


def _init_r1_worker(ctx: dict[str, Any]) -> None:
    global _R1_CTX
    _R1_CTX = ctx


def _run_r1_chrom(chrom: int, ctx: dict[str, Any] | None = None) -> dict[str, Any]:
    """Module R1 cis symmetric retrodiction (natural, sample-size-matched, core-age, and split-half quartets)."""
    if ctx is None:
        ctx = _R1_CTX
    assert ctx is not None
    cis_c = ctx["cis_ws"][chrom]
    blocks_c = ctx["cis_blocks"][chrom]
    cov10_c = ctx["cov10_by_chrom"][chrom]
    horizon_id = ctx["horizon_id"]
    region_id = ctx["region_id"]
    assay_cat = ctx["assay_cat"]
    is_cat = ctx["is_cat"]
    is_held_all = ctx["is_held_all"]
    is_fit_only = ctx["is_fit_only"]
    parity_cat = ctx["parity_cat"]
    parity_held = ctx["parity_held"]
    parity_fit = ctx["parity_fit"]
    n_draws = int(ctx["n_parity_draws"])

    fitted = cis_c["fitted_by_vid"]
    lc_edges = cis_c["lc_edges"]

    # Collect unique 3-part local_combination chains for R1b supplement
    lc_chains: dict[str, list[str]] = {}
    for e in lc_edges:
        if e["n_parts"] >= 3 and e["lc_vid"] not in lc_chains:
            lc_chains[e["lc_vid"]] = e["all_parts"]

    out_scopes: dict[str, dict[str, Any]] = {}
    for scope in ("WestEurasia", "Global"):
        scope_mask = np.ones(len(horizon_id), dtype=bool) if scope == "Global" else (region_id == 0)
        cat_m = scope_mask & is_cat
        held_m = scope_mask & is_held_all
        fit_m = scope_mask & is_fit_only
        cat_e_nat = np.where(cat_m & np.isin(horizon_id, EARLY_H))[0]
        cat_l_nat = np.where(cat_m & np.isin(horizon_id, LATE_H))[0]
        held_e_nat = np.where(held_m & np.isin(horizon_id, EARLY_H))[0]
        held_l_nat = np.where(held_m & np.isin(horizon_id, LATE_H))[0]
        fit_e_nat = np.where(fit_m & np.isin(horizon_id, EARLY_H))[0]
        fit_l_nat = np.where(fit_m & np.isin(horizon_id, LATE_H))[0]

        p_cat_draws = parity_cat[scope]
        p_held_draws = parity_held[scope]
        p_fit_draws = parity_fit[scope]

        # Precompute PC10 and raw residuals for all needed windows on this chromosome
        needed_vids: set[str] = set()
        for blk in blocks_c:
            for w in blk["windows"]:
                if w["vids"][0] in fitted:
                    needed_vids.add(w["vids"][0])
        for parts in lc_chains.values():
            needed_vids.update(p for p in parts if p in fitted)

        res_cat: dict[str, dict[str, np.ndarray]] = {"pc10": {}, "raw": {}}
        res_held: dict[str, dict[str, np.ndarray]] = {"pc10": {}, "raw": {}}
        res_fit: dict[str, dict[str, np.ndarray]] = {"pc10": {}, "raw": {}}
        for vid in sorted(needed_vids):
            rec = fitted[vid]
            for mode, adj in (("pc10", True), ("raw", False)):
                rd, rh = residualize_series_by_horizon(
                    rec["p"], rec["obs"], rec["cf"], cov10_c, horizon_id, cat_m, held_m, adjust_pc10=adj,
                )
                _, rf = residualize_series_by_horizon(
                    rec["p"], rec["obs"], rec["cf"], cov10_c, horizon_id, cat_m, fit_m, adjust_pc10=adj,
                )
                res_cat[mode][vid] = rd
                res_held[mode][vid] = rh
                res_fit[mode][vid] = rf

        scope_res: dict[str, Any] = {}
        for mode in ("pc10", "raw"):
            pair_nat_rows: list[dict[str, Any]] = []
            block_nat_rows: list[dict[str, Any]] = []
            core_age_rows: list[dict[str, Any]] = []
            # Matched sample-size parity draw pair arrays (per draw: list of (cat_e, cat_l, held_e, held_l, z_held_e, z_held_l, gap_cm, blk_id))
            parity_pairs: list[list[tuple[float, float, float, float, float, float, float, str]]] = [[] for _ in range(n_draws)]
            parity_pairs_fit: list[list[tuple[float, float, float, float, float, float, float, str]]] = [[] for _ in range(n_draws)]

            for blk in blocks_c:
                vids = [w["vids"][0] for w in blk["windows"]]
                if not all(v in res_cat[mode] for v in vids):
                    continue
                ce_vec = np.full(6, np.nan)
                cl_vec = np.full(6, np.nan)
                he_vec = np.full(6, np.nan)
                hl_vec = np.full(6, np.nan)
                zhe_vec = np.full(6, np.nan)
                zhl_vec = np.full(6, np.nan)
                fe_vec = np.full(6, np.nan)
                fl_vec = np.full(6, np.nan)
                zfe_vec = np.full(6, np.nan)
                zfl_vec = np.full(6, np.nan)
                gaps = np.zeros(6, dtype=np.float64)

                for pi, (ia, ib) in enumerate(PAIR_IDX_4):
                    va, vb = vids[ia], vids[ib]
                    ra, rb = fitted[va], fitted[vb]
                    gaps[pi] = max(0.0, rb["start_cm"] - ra["end_cm"])
                    st_ce = _pool_rows_pair(res_cat[mode][va], ra["obs"], res_cat[mode][vb], rb["obs"], horizon_id, cat_e_nat, EARLY_H)
                    st_cl = _pool_rows_pair(res_cat[mode][va], ra["obs"], res_cat[mode][vb], rb["obs"], horizon_id, cat_l_nat, LATE_H)
                    st_he = _pool_rows_pair(res_held[mode][va], ra["obs"], res_held[mode][vb], rb["obs"], horizon_id, held_e_nat, EARLY_H)
                    st_hl = _pool_rows_pair(res_held[mode][va], ra["obs"], res_held[mode][vb], rb["obs"], horizon_id, held_l_nat, LATE_H)
                    st_fe = _pool_rows_pair(res_fit[mode][va], ra["obs"], res_fit[mode][vb], rb["obs"], horizon_id, fit_e_nat, EARLY_H)
                    st_fl = _pool_rows_pair(res_fit[mode][va], ra["obs"], res_fit[mode][vb], rb["obs"], horizon_id, fit_l_nat, LATE_H)

                    if st_ce and st_ce.w >= 40.0 and st_ce.min_block_carriers >= 6.0:
                        ce_vec[pi] = st_ce.zeta
                    if st_cl and st_cl.w >= 40.0 and st_cl.min_block_carriers >= 6.0:
                        cl_vec[pi] = st_cl.zeta
                    if st_he and st_he.w >= 40.0 and st_he.min_block_carriers >= 6.0:
                        he_vec[pi] = st_he.zeta
                        zhe_vec[pi] = st_he.z
                    if st_hl and st_hl.w >= 40.0 and st_hl.min_block_carriers >= 6.0:
                        hl_vec[pi] = st_hl.zeta
                        zhl_vec[pi] = st_hl.z
                    if st_fe and st_fe.w >= 40.0 and st_fe.min_block_carriers >= 6.0:
                        fe_vec[pi] = st_fe.zeta
                        zfe_vec[pi] = st_fe.z
                    if st_fl and st_fl.w >= 40.0 and st_fl.min_block_carriers >= 6.0:
                        fl_vec[pi] = st_fl.zeta
                        zfl_vec[pi] = st_fl.z

                    pair_nat_rows.append({
                        "block_id": blk["block_id"],
                        "chrom": chrom,
                        "gap_cm": round(float(gaps[pi]), 4),
                        "cat_e": None if not math.isfinite(ce_vec[pi]) else round(float(ce_vec[pi]), 4),
                        "cat_l": None if not math.isfinite(cl_vec[pi]) else round(float(cl_vec[pi]), 4),
                        "held_e": None if not math.isfinite(he_vec[pi]) else round(float(he_vec[pi]), 4),
                        "held_l": None if not math.isfinite(hl_vec[pi]) else round(float(hl_vec[pi]), 4),
                        "z_held_e": None if not math.isfinite(zhe_vec[pi]) else round(float(zhe_vec[pi]), 3),
                        "z_held_l": None if not math.isfinite(zhl_vec[pi]) else round(float(zhl_vec[pi]), 3),
                        "fit_e": None if not math.isfinite(fe_vec[pi]) else round(float(fe_vec[pi]), 4),
                        "fit_l": None if not math.isfinite(fl_vec[pi]) else round(float(fl_vec[pi]), 4),
                        "z_fit_e": None if not math.isfinite(zfe_vec[pi]) else round(float(zfe_vec[pi]), 3),
                        "z_fit_l": None if not math.isfinite(zfl_vec[pi]) else round(float(zfl_vec[pi]), 3),
                    })

                    # Sample-size-matched draws for PC10 mode only (keeps runtime tight & focused on primary mode)
                    if mode == "pc10" and math.isfinite(ce_vec[pi]) and math.isfinite(cl_vec[pi]):
                        for d in range(n_draws):
                            cer, clr = p_cat_draws[d]
                            her, hlr = p_held_draws[d]
                            fer, flr = p_fit_draws[d]
                            dce = _pool_rows_pair(res_cat[mode][va], ra["obs"], res_cat[mode][vb], rb["obs"], horizon_id, cer, EARLY_H)
                            dcl = _pool_rows_pair(res_cat[mode][va], ra["obs"], res_cat[mode][vb], rb["obs"], horizon_id, clr, LATE_H)
                            dhe = _pool_rows_pair(res_held[mode][va], ra["obs"], res_held[mode][vb], rb["obs"], horizon_id, her, EARLY_H)
                            dhl = _pool_rows_pair(res_held[mode][va], ra["obs"], res_held[mode][vb], rb["obs"], horizon_id, hlr, LATE_H)
                            if dce and dcl and dhe and dhl and min(dce.w, dcl.w, dhe.w, dhl.w) >= 40.0 and min(dce.min_block_carriers, dcl.min_block_carriers, dhe.min_block_carriers, dhl.min_block_carriers) >= 6.0:
                                parity_pairs[d].append((dce.zeta, dcl.zeta, dhe.zeta, dhl.zeta, dhe.z, dhl.z, float(gaps[pi]), blk["block_id"]))
                            dfe = _pool_rows_pair(res_fit[mode][va], ra["obs"], res_fit[mode][vb], rb["obs"], horizon_id, fer, EARLY_H)
                            dfl = _pool_rows_pair(res_fit[mode][va], ra["obs"], res_fit[mode][vb], rb["obs"], horizon_id, flr, LATE_H)
                            if dce and dcl and dfe and dfl and min(dce.w, dcl.w, dfe.w, dfl.w) >= 40.0 and min(dce.min_block_carriers, dcl.min_block_carriers, dfe.min_block_carriers, dfl.min_block_carriers) >= 6.0:
                                parity_pairs_fit[d].append((dce.zeta, dcl.zeta, dfe.zeta, dfl.zeta, dfe.z, dfl.z, float(gaps[pi]), blk["block_id"]))

                # Within-block forward vs backward Spearman & top-1 recovery
                if np.all(np.isfinite(ce_vec)) and np.all(np.isfinite(cl_vec)) and np.all(np.isfinite(he_vec)) and np.all(np.isfinite(hl_vec)):
                    fwd_r = spearman_corr(ce_vec, hl_vec)
                    bwd_r = spearman_corr(cl_vec, he_vec)
                    fwd_top1 = int(int(np.argmax(ce_vec)) == int(np.argmax(hl_vec)))
                    bwd_top1 = int(int(np.argmax(cl_vec)) == int(np.argmax(he_vec)))
                    fwd_rf = spearman_corr(ce_vec, fl_vec) if np.all(np.isfinite(fl_vec)) else None
                    bwd_rf = spearman_corr(cl_vec, fe_vec) if np.all(np.isfinite(fe_vec)) else None
                    block_nat_rows.append({
                        "block_id": blk["block_id"],
                        "fwd_rho_held": None if fwd_r is None else round(fwd_r, 4),
                        "bwd_rho_held": None if bwd_r is None else round(bwd_r, 4),
                        "fwd_top1_held": fwd_top1,
                        "bwd_top1_held": bwd_top1,
                        "fwd_rho_fit": None if fwd_rf is None else round(fwd_rf, 4),
                        "bwd_rho_fit": None if bwd_rf is None else round(bwd_rf, 4),
                    })

                # R1b: Core-age retrodiction among the 3 adjacent edges (0,1), (1,2), (2,3)
                adj_zhe = zhe_vec[list(ADJ_PAIR_POS)]
                adj_he = he_vec[list(ADJ_PAIR_POS)]
                adj_cl = cl_vec[list(ADJ_PAIR_POS)]
                adj_gaps = gaps[list(ADJ_PAIR_POS)]
                if np.all(np.isfinite(adj_zhe)) and np.all(np.isfinite(adj_cl)):
                    if float(np.max(adj_zhe) - np.min(adj_zhe)) >= 1.0:
                        true_idx = int(np.argmax(adj_he))
                        late_idx = int(np.argmax(adj_cl))
                        gap_idx = int(np.argmin(adj_gaps))
                        core_age_rows.append({
                            "block_id": blk["block_id"],
                            "true_early_idx": true_idx,
                            "late_ld_correct": int(late_idx == true_idx),
                            "short_gap_correct": int(gap_idx == true_idx),
                            "adj_cl": [round(float(v), 4) for v in adj_cl],
                            "adj_gaps": [round(float(v), 4) for v in adj_gaps],
                            "adj_he": [round(float(v), 4) for v in adj_he],
                        })

            scope_res[mode] = {
                "pair_nat_rows": pair_nat_rows,
                "block_nat_rows": block_nat_rows,
                "core_age_rows": core_age_rows,
                "parity_pairs": parity_pairs if mode == "pc10" else [],
                "parity_pairs_fit": parity_pairs_fit if mode == "pc10" else [],
            }

        # R1c: Split-half 4-window quartet transfer (Forward E->L vs Backward L->E) on PC10-adjusted catalog half_a vs fit half_b
        # Collect eligible 4-window blocks where all 4 windows have half_a_p and half_b_p
        q_blocks = [
            blk for blk in blocks_c
            if all(w["vids"][0] in fitted and "half_a_p" in fitted[w["vids"][0]] for w in blk["windows"])
        ]
        q_res: dict[str, Any] = {"n_blocks": len(q_blocks)}
        if q_blocks:
            e_rows_all = np.where(scope_mask & (is_cat | is_fit_only) & np.isin(horizon_id, EARLY_H))[0]
            l_rows_all = np.where(scope_mask & (is_cat | is_fit_only) & np.isin(horizon_id, LATE_H))[0]

            def _build_norm_q(rows_era: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
                train_era = is_cat[rows_era]
                # Catalog uses half_a; fit_only uses half_b
                vals_list = []
                cf_list = []
                for blk in q_blocks:
                    for w in blk["windows"]:
                        rec = fitted[w["vids"][0]]
                        vp = np.where(train_era, rec["half_a_p"][rows_era], rec["half_b_p"][rows_era])
                        vcf = np.where(train_era, rec["half_a_cf"][rows_era], rec["half_b_cf"][rows_era])
                        vals_list.append(vp)
                        cf_list.append(vcf)
                vals = np.vstack(vals_list)
                cfs = np.vstack(cf_list)
                chs = np.full(len(vals_list), chrom, dtype=np.int64)
                norm = quartet_normalize(vals, cfs, chs, {chrom: cov10_c[rows_era]}, train_era, True, min_rows=80)
                # Strata for shuffled searches: region * 100 + assay * 10 + train
                strata = region_id[rows_era].astype(np.int64) * 100 + assay_cat[rows_era].astype(np.int64) * 10 + train_era.astype(np.int64)
                return norm.reshape(len(q_blocks), 4, len(rows_era)), train_era, strata, rows_era

            q_e, tr_e, st_e, _ = _build_norm_q(e_rows_all)
            q_l, tr_l, st_l, _ = _build_norm_q(l_rows_all)

            def _eval_dir(src_q: np.ndarray, src_tr: np.ndarray, dst_q: np.ndarray, dst_tr: np.ndarray) -> dict[str, int]:
                d_res = quartet_measure(src_q[:, :, src_tr], min_rows=80, min_effective=8, gap=0.02)
                t_res = quartet_measure(dst_q[:, :, ~dst_tr], min_rows=80, min_effective=8, gap=0.0)
                nom = d_res.winner >= 0
                dec = nom & (t_res.winner >= 0)
                same = dec & (d_res.winner == t_res.winner)
                phys = dec & (t_res.winner == 0)
                non_phys = dec & (d_res.winner != 0)
                non_phys_same = non_phys & (d_res.winner == t_res.winner)
                return {
                    "nominated": int(nom.sum()),
                    "decisive": int(dec.sum()),
                    "same": int(same.sum()),
                    "phys": int(phys.sum()),
                    "non_phys_decisive": int(non_phys.sum()),
                    "non_phys_same": int(non_phys_same.sum()),
                }

            fwd_q = _eval_dir(q_e, tr_e, q_l, tr_l)
            bwd_q = _eval_dir(q_l, tr_l, q_e, tr_e)
            shuf_fwd_same, shuf_fwd_dec, shuf_bwd_same, shuf_bwd_dec = [], [], [], []
            for s_i in range(16):
                qe_s = np.stack([
                    permute_features(q_e[bi], st_e, seed=deterministic_seed(f"r1c|{scope}|chr{chrom}|e|{s_i}|{bi}"))
                    for bi in range(len(q_blocks))
                ])
                ql_s = np.stack([
                    permute_features(q_l[bi], st_l, seed=deterministic_seed(f"r1c|{scope}|chr{chrom}|l|{s_i}|{bi}"))
                    for bi in range(len(q_blocks))
                ])
                sf = _eval_dir(qe_s, tr_e, ql_s, tr_l)
                sb = _eval_dir(ql_s, tr_l, qe_s, tr_e)
                shuf_fwd_same.append(sf["same"])
                shuf_fwd_dec.append(sf["decisive"])
                shuf_bwd_same.append(sb["same"])
                shuf_bwd_dec.append(sb["decisive"])
            q_res.update({
                "forward": fwd_q,
                "backward": bwd_q,
                "shuf_fwd_same": shuf_fwd_same,
                "shuf_fwd_dec": shuf_fwd_dec,
                "shuf_bwd_same": shuf_bwd_same,
                "shuf_bwd_dec": shuf_bwd_dec,
            })

        scope_res["r1c_quartets"] = q_res
        out_scopes[scope] = scope_res

    return {"chrom": chrom, "scopes": out_scopes}


def _summarize_r1_cis(chrom_results: list[dict[str, Any]], n_draws: int) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for scope in ("WestEurasia", "Global"):
        scope_out: dict[str, Any] = {}
        for mode in ("pc10", "raw"):
            p_rows = [r for cr in chrom_results for r in cr["scopes"][scope][mode]["pair_nat_rows"]]
            b_rows = [r for cr in chrom_results for r in cr["scopes"][scope][mode]["block_nat_rows"]]
            ca_rows = [r for cr in chrom_results for r in cr["scopes"][scope][mode]["core_age_rows"]]

            def _pair_metrics(src_k: str, dst_k: str, z_k: str, tag: str) -> dict[str, Any]:
                xs, ys, zs, covs, cl = [], [], [], [], []
                for r in p_rows:
                    if r[src_k] is None or r[dst_k] is None or r[z_k] is None:
                        continue
                    xs.append(r[src_k])
                    ys.append(r[dst_k])
                    zs.append(r[z_k])
                    covs.append([r["gap_cm"], math.log1p(r["gap_cm"])])
                    cl.append(r["block_id"])
                xa, ya, za = np.array(xs), np.array(ys), np.array(zs)
                ca = np.array(covs) if covs else None
                ps = partial_prediction_summary(
                    xa, ya, ca, cluster_ids=np.array(cl) if cl else None,
                    n_perm=999, seed=deterministic_seed(f"r1a|{scope}|{mode}|{tag}"),
                )
                auc = auroc_score(za >= 2.0, xa) if len(xa) else None
                # Residualized predictor AUROC (structure beyond genetic distance)
                x_res = ols_residualize(xa, ca) if len(xa) >= 10 else np.empty(0)
                auc_res = auroc_score(za >= 2.0, x_res) if len(x_res) else None
                return {
                    **ps,
                    "n_pos_z2": int(np.sum(za >= 2.0)) if len(za) else 0,
                    "auroc_raw": None if auc is None else round(auc, 4),
                    "auroc_dist_resid": None if auc_res is None else round(auc_res, 4),
                }

            blk_asym_h = paired_bootstrap_asymmetry(
                np.array([r["fwd_rho_held"] for r in b_rows if r["fwd_rho_held"] is not None and r["bwd_rho_held"] is not None]),
                np.array([r["bwd_rho_held"] for r in b_rows if r["fwd_rho_held"] is not None and r["bwd_rho_held"] is not None]),
                n_boot=1000, n_perm=999, seed=deterministic_seed(f"r1a_blk|{scope}|{mode}|h"),
            )
            blk_asym_f = paired_bootstrap_asymmetry(
                np.array([r["fwd_rho_fit"] for r in b_rows if r["fwd_rho_fit"] is not None and r["bwd_rho_fit"] is not None]),
                np.array([r["bwd_rho_fit"] for r in b_rows if r["fwd_rho_fit"] is not None and r["bwd_rho_fit"] is not None]),
                n_boot=1000, n_perm=999, seed=deterministic_seed(f"r1a_blk|{scope}|{mode}|f"),
            )
            fwd_top1 = sum(r["fwd_top1_held"] for r in b_rows)
            bwd_top1 = sum(r["bwd_top1_held"] for r in b_rows)

            # R1b core-age retrodiction (including residualized late LD | gap_cm)
            r1b_summary: dict[str, Any] = {"n_decisive_blocks": len(ca_rows)}
            if ca_rows:
                # Fit pooled OLS of adj_cl on [gap, log1p(gap)] across all decisive adjacent edges
                all_cl = np.array([v for r in ca_rows for v in r["adj_cl"]])
                all_gap = np.array([v for r in ca_rows for v in r["adj_gaps"]])
                all_cl_res = ols_residualize(all_cl, np.column_stack([all_gap, np.log1p(all_gap)])).reshape(len(ca_rows), 3)
                res_hits = [int(int(np.argmax(all_cl_res[i])) == ca_rows[i]["true_early_idx"]) for i in range(len(ca_rows))]
                ld_hits = [r["late_ld_correct"] for r in ca_rows]
                gap_hits = [r["short_gap_correct"] for r in ca_rows]
                n_ca = len(ca_rows)
                r1b_summary.update({
                    "late_ld_correct": f"{sum(ld_hits)}/{n_ca}",
                    "late_ld_rate": round(sum(ld_hits) / n_ca, 4),
                    "short_gap_correct": f"{sum(gap_hits)}/{n_ca}",
                    "short_gap_rate": round(sum(gap_hits) / n_ca, 4),
                    "dist_resid_late_ld_correct": f"{sum(res_hits)}/{n_ca}",
                    "dist_resid_late_ld_rate": round(sum(res_hits) / n_ca, 4),
                    "late_ld_vs_short_gap": paired_bootstrap_asymmetry(
                        np.array(ld_hits, dtype=float), np.array(gap_hits, dtype=float),
                        n_boot=1000, n_perm=999, seed=deterministic_seed(f"r1b|{scope}|{mode}"),
                    ),
                })

            # Sample-size-matched parity draws (for PC10)
            parity_summary: dict[str, Any] = {}
            if mode == "pc10":
                for role_tag, key_name in (("heldout_all", "parity_pairs"), ("fit_only", "parity_pairs_fit")):
                    fwd_rhos, bwd_rhos, fwd_prhos, bwd_prhos, fwd_aucs, bwd_aucs, diffs_rho, diffs_prho = [], [], [], [], [], [], [], []
                    for d in range(n_draws):
                        rows_d = [row for cr in chrom_results for row in cr["scopes"][scope][mode][key_name][d]]
                        if len(rows_d) < 30:
                            continue
                        ce = np.array([r[0] for r in rows_d])
                        cl = np.array([r[1] for r in rows_d])
                        he = np.array([r[2] for r in rows_d])
                        hl = np.array([r[3] for r in rows_d])
                        zhe = np.array([r[4] for r in rows_d])
                        zhl = np.array([r[5] for r in rows_d])
                        gp = np.array([r[6] for r in rows_d])
                        cov = np.column_stack([gp, np.log1p(gp)])
                        fr = spearman_corr(ce, hl)
                        br = spearman_corr(cl, he)
                        fpr = spearman_corr(ols_residualize(ce, cov), ols_residualize(hl, cov))
                        bpr = spearman_corr(ols_residualize(cl, cov), ols_residualize(he, cov))
                        fa = auroc_score(zhl >= 2.0, ce)
                        ba = auroc_score(zhe >= 2.0, cl)
                        if fr is not None and br is not None:
                            fwd_rhos.append(fr)
                            bwd_rhos.append(br)
                            diffs_rho.append(fr - br)
                        if fpr is not None and bpr is not None:
                            fwd_prhos.append(fpr)
                            bwd_prhos.append(bpr)
                            diffs_prho.append(fpr - bpr)
                        if fa is not None and ba is not None:
                            fwd_aucs.append(fa)
                            bwd_aucs.append(ba)
                    if fwd_rhos:
                        parity_summary[role_tag] = {
                            "n_draws": len(fwd_rhos),
                            "fwd_rho_med_iqr": [round(float(np.median(fwd_rhos)), 4), round(float(np.percentile(fwd_rhos, 25)), 4), round(float(np.percentile(fwd_rhos, 75)), 4)],
                            "bwd_rho_med_iqr": [round(float(np.median(bwd_rhos)), 4), round(float(np.percentile(bwd_rhos, 25)), 4), round(float(np.percentile(bwd_rhos, 75)), 4)],
                            "diff_rho_med_iqr": [round(float(np.median(diffs_rho)), 4), round(float(np.percentile(diffs_rho, 25)), 4), round(float(np.percentile(diffs_rho, 75)), 4)],
                            "fwd_partial_rho_med_iqr": [round(float(np.median(fwd_prhos)), 4), round(float(np.percentile(fwd_prhos, 25)), 4), round(float(np.percentile(fwd_prhos, 75)), 4)] if fwd_prhos else None,
                            "bwd_partial_rho_med_iqr": [round(float(np.median(bwd_prhos)), 4), round(float(np.percentile(bwd_prhos, 25)), 4), round(float(np.percentile(bwd_prhos, 75)), 4)] if bwd_prhos else None,
                            "diff_partial_rho_med_iqr": [round(float(np.median(diffs_prho)), 4), round(float(np.percentile(diffs_prho, 25)), 4), round(float(np.percentile(diffs_prho, 75)), 4)] if diffs_prho else None,
                            "fwd_auroc_med": round(float(np.median(fwd_aucs)), 4) if fwd_aucs else None,
                            "bwd_auroc_med": round(float(np.median(bwd_aucs)), 4) if bwd_aucs else None,
                        }

            scope_out[mode] = {
                "natural_pairs_heldout": {
                    "forward_E_to_L": _pair_metrics("cat_e", "held_l", "z_held_l", "fwd_h"),
                    "backward_L_to_E": _pair_metrics("cat_l", "held_e", "z_held_e", "bwd_h"),
                },
                "natural_pairs_fit_only": {
                    "forward_E_to_L": _pair_metrics("cat_e", "fit_l", "z_fit_l", "fwd_f"),
                    "backward_L_to_E": _pair_metrics("cat_l", "fit_e", "z_fit_e", "bwd_f"),
                },
                "within_block_asymmetry_held": blk_asym_h,
                "within_block_asymmetry_fit": blk_asym_f,
                "within_block_top1_held": {
                    "n_blocks": len(b_rows),
                    "forward": f"{fwd_top1}/{len(b_rows)}",
                    "backward": f"{bwd_top1}/{len(b_rows)}",
                },
                "parity_matched": parity_summary,
                "r1b_core_age_retrodiction": r1b_summary,
            }

        # Aggregate R1c split-half quartets across chromosomes
        q_tot_blocks = sum(cr["scopes"][scope]["r1c_quartets"]["n_blocks"] for cr in chrom_results)
        q_fwd = {k: sum(cr["scopes"][scope]["r1c_quartets"].get("forward", {}).get(k, 0) for cr in chrom_results) for k in ("nominated", "decisive", "same", "phys", "non_phys_decisive", "non_phys_same")}
        q_bwd = {k: sum(cr["scopes"][scope]["r1c_quartets"].get("backward", {}).get(k, 0) for cr in chrom_results) for k in ("nominated", "decisive", "same", "phys", "non_phys_decisive", "non_phys_same")}
        sf_rates = []
        sb_rates = []
        for s_i in range(16):
            sfs = sum(cr["scopes"][scope]["r1c_quartets"].get("shuf_fwd_same", [0]*16)[s_i] for cr in chrom_results if cr["scopes"][scope]["r1c_quartets"]["n_blocks"] > 0)
            sfd = sum(cr["scopes"][scope]["r1c_quartets"].get("shuf_fwd_dec", [0]*16)[s_i] for cr in chrom_results if cr["scopes"][scope]["r1c_quartets"]["n_blocks"] > 0)
            sbs = sum(cr["scopes"][scope]["r1c_quartets"].get("shuf_bwd_same", [0]*16)[s_i] for cr in chrom_results if cr["scopes"][scope]["r1c_quartets"]["n_blocks"] > 0)
            sbd = sum(cr["scopes"][scope]["r1c_quartets"].get("shuf_bwd_dec", [0]*16)[s_i] for cr in chrom_results if cr["scopes"][scope]["r1c_quartets"]["n_blocks"] > 0)
            if sfd > 0:
                sf_rates.append(sfs / sfd)
            if sbd > 0:
                sb_rates.append(sbs / sbd)
        scope_out["r1c_split_half_quartets"] = {
            "n_eligible_blocks": q_tot_blocks,
            "forward": {
                **q_fwd,
                "same_rate": round(q_fwd["same"] / q_fwd["decisive"], 4) if q_fwd["decisive"] else None,
                "phys_rate": round(q_fwd["phys"] / q_fwd["decisive"], 4) if q_fwd["decisive"] else None,
                "shuf_rate_range": [round(min(sf_rates), 4), round(max(sf_rates), 4)] if sf_rates else None,
            },
            "backward": {
                **q_bwd,
                "same_rate": round(q_bwd["same"] / q_bwd["decisive"], 4) if q_bwd["decisive"] else None,
                "phys_rate": round(q_bwd["phys"] / q_bwd["decisive"], 4) if q_bwd["decisive"] else None,
                "shuf_rate_range": [round(min(sb_rates), 4), round(max(sb_rates), 4)] if sb_rates else None,
            },
        }
        out[scope] = scope_out
    return out


def _run_r2_trans(
    st: EvolutionState,
    trans_info: dict[str, Any],
    n_draws: int,
) -> dict[str, Any]:
    """Module R2 trans symmetric forward-vs-backward retrodiction across Tier 1, Tier 2, Tier 3."""
    out: dict[str, Any] = {}
    for scope in ("Global", "WestEurasia"):
        nodes = [nd for nd in trans_info["by_scope"][scope] if nd["breadth_l"] >= 8]
        scope_mask = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
        geo = continuous_geo_weights(st, scope, early_h=EARLY_H, late_h=LATE_H)

        used_cols = np.array(sorted({c for nd in nodes for c in nd["pat_cols"]}), dtype=np.int64)
        col_to_local = {int(c): j for j, c in enumerate(used_cols.tolist())}
        if len(used_cols) == 0:
            out[scope] = {"n_parents_l8": 0}
            continue

        # Compute per-horizon standardized residuals for catalog, heldout_all, fit_only
        std_cat: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        obs_cat: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        std_held: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        obs_held: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        std_fit: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        obs_fit: dict[str, list[np.ndarray]] = {"raw": [], "pc10": []}
        for mode in ("raw", "pc10"):
            for h in range(N_HORIZONS):
                d_rows = np.where(scope_mask & st.is_cat & (st.horizon_id == h))[0]
                h_rows = np.where(scope_mask & st.is_held_all & (st.horizon_id == h))[0]
                f_rows = np.where(scope_mask & st.is_fit_only & (st.horizon_id == h))[0]
                sd, od, sh, oh = compute_horizon_residuals(st, d_rows, h_rows, used_cols, mode=mode)
                _, _, sf, of = compute_horizon_residuals(st, d_rows, f_rows, used_cols, mode=mode)
                std_cat[mode].append(sd)
                obs_cat[mode].append(od)
                std_held[mode].append(sh)
                obs_held[mode].append(oh)
                std_fit[mode].append(sf)
                obs_fit[mode].append(of)

        # Deduplicated cross-chromosome pairs
        unique_pairs_set: set[tuple[int, int]] = set()
        for nd in nodes:
            lcols = sorted(col_to_local[c] for c in nd["pat_cols"])
            for ia in range(len(lcols)):
                for ib in range(ia + 1, len(lcols)):
                    a, b = lcols[ia], lcols[ib]
                    if st.pat_chroms[used_cols[a]] != st.pat_chroms[used_cols[b]]:
                        unique_pairs_set.add((a, b))
        unique_pairs = sorted(unique_pairs_set)

        # Sample-size-matched parity draws on stacked per-horizon matrices (Tier 1 & Tier 3)
        p_cat_draws = sample_size_matched_draws(st.horizon_id, st.region_id, scope_mask & st.is_cat, early_h=EARLY_H, late_h=LATE_H, n_draws=n_draws, seed_token=f"r2-cat|{scope}")
        p_held_draws = sample_size_matched_draws(st.horizon_id, st.region_id, scope_mask & st.is_held_all, early_h=EARLY_H, late_h=LATE_H, n_draws=n_draws, seed_token=f"r2-held|{scope}")

        # Build full-length aligned arrays per mode for clean parity-row slicing
        full_cat: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        full_held: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for mode in ("raw", "pc10"):
            fc_s = np.zeros((st.n_all, len(used_cols)), dtype=np.float64)
            fc_o = np.zeros((st.n_all, len(used_cols)), dtype=bool)
            fh_s = np.zeros((st.n_all, len(used_cols)), dtype=np.float64)
            fh_o = np.zeros((st.n_all, len(used_cols)), dtype=bool)
            for h in range(N_HORIZONS):
                d_rows = np.where(scope_mask & st.is_cat & (st.horizon_id == h))[0]
                h_rows = np.where(scope_mask & st.is_held_all & (st.horizon_id == h))[0]
                fc_s[d_rows] = std_cat[mode][h]
                fc_o[d_rows] = obs_cat[mode][h]
                fh_s[h_rows] = std_held[mode][h]
                fh_o[h_rows] = obs_held[mode][h]
            full_cat[mode] = (fc_s, fc_o)
            full_held[mode] = (fh_s, fh_o)

        tier_specs = [
            ("tier1_raw", "raw", None, None, None),
            ("tier2_fixed_geo", "raw", geo["weights_cat"], geo["weights_held_all"], geo["weights_fit_only"]),
            ("tier3_pc10", "pc10", None, None, None),
        ]
        tiers_out: dict[str, Any] = {}
        dossiers: dict[str, Any] = {}

        for tname, mode, w_cat, w_held, w_fit in tier_specs:
            # Precompute full-matrix pooled zeta/w/carriers for E=(0,1) and L=(3,4) via BLAS
            ze_cat, we_cat, care_cat = vectorized_pair_matrices(std_cat[mode], obs_cat[mode], EARLY_H, weights_by_h=w_cat)
            zl_cat, wl_cat, carl_cat = vectorized_pair_matrices(std_cat[mode], obs_cat[mode], LATE_H, weights_by_h=w_cat)
            ze_held, we_held, care_held = vectorized_pair_matrices(std_held[mode], obs_held[mode], EARLY_H, weights_by_h=w_held)
            zl_held, wl_held, carl_held = vectorized_pair_matrices(std_held[mode], obs_held[mode], LATE_H, weights_by_h=w_held)
            ze_fit, we_fit, care_fit = vectorized_pair_matrices(std_fit[mode], obs_fit[mode], EARLY_H, weights_by_h=w_fit)
            zl_fit, wl_fit, carl_fit = vectorized_pair_matrices(std_fit[mode], obs_fit[mode], LATE_H, weights_by_h=w_fit)

            # Deduplicated pair-level Forward vs Backward
            def _pair_dir(src_z, src_w, src_c, dst_z, dst_w, dst_c) -> dict[str, Any]:
                xs, ys, d_zs = [], [], []
                for a, b in unique_pairs:
                    if src_w[a, b] < 80.0 or src_c[a, b] < 8.0 or dst_w[a, b] < 80.0 or dst_c[a, b] < 8.0:
                        continue
                    if not (math.isfinite(src_z[a, b]) and math.isfinite(dst_z[a, b])):
                        continue
                    xs.append(float(src_z[a, b]))
                    ys.append(float(dst_z[a, b]))
                    d_zs.append(float(dst_z[a, b] * math.sqrt(dst_w[a, b])))
                if len(xs) < 10:
                    return {"n_pairs": len(xs), "spearman": None, "auroc_z2": None}
                xa, ya, za = np.array(xs), np.array(ys), np.array(d_zs)
                r = spearman_corr(xa, ya)
                auc = auroc_score(za >= 2.0, xa)
                return {
                    "n_pairs": len(xs),
                    "n_pos_z2": int(np.sum(za >= 2.0)),
                    "spearman": None if r is None else round(r, 4),
                    "auroc_z2": None if auc is None else round(auc, 4),
                }

            # Per-parent Forward vs Backward edge Spearman, ARI, and within-minus-cross contrast
            p_fwd_rho_h, p_bwd_rho_h = [], []
            p_fwd_rho_f, p_bwd_rho_f = [], []
            p_fwd_ari_h, p_bwd_ari_h = [], []
            p_fwd_con_h, p_bwd_con_h = [], []
            for nd in nodes:
                idx = np.array([col_to_local[c] for c in nd["pat_cols"]], dtype=np.int64)
                ix = np.ix_(idx, idx)
                m = len(idx)
                tri_i, tri_j = np.triu_indices(m, 1)
                ce_p = ze_cat[ix][tri_i, tri_j]
                cl_p = zl_cat[ix][tri_i, tri_j]
                he_p = ze_held[ix][tri_i, tri_j]
                hl_p = zl_held[ix][tri_i, tri_j]
                fe_p = ze_fit[ix][tri_i, tri_j]
                fl_p = zl_fit[ix][tri_i, tri_j]

                fr_h = spearman_corr(ce_p, hl_p)
                br_h = spearman_corr(cl_p, he_p)
                if fr_h is not None and br_h is not None:
                    p_fwd_rho_h.append(fr_h)
                    p_bwd_rho_h.append(br_h)
                fr_f = spearman_corr(ce_p, fl_p)
                br_f = spearman_corr(cl_p, fe_p)
                if fr_f is not None and br_f is not None:
                    p_fwd_rho_f.append(fr_f)
                    p_bwd_rho_f.append(br_f)

                e_cat_lbl = spectral_bipartition(ze_cat[ix], we_cat[ix], min_side=2)
                l_cat_lbl = spectral_bipartition(zl_cat[ix], wl_cat[ix], min_side=2)
                e_held_lbl = spectral_bipartition(ze_held[ix], we_held[ix], min_side=2)
                l_held_lbl = spectral_bipartition(zl_held[ix], wl_held[ix], min_side=2)
                fwd_ari = adjusted_rand_index(e_cat_lbl, l_held_lbl) if (e_cat_lbl is not None and l_held_lbl is not None) else None
                bwd_ari = adjusted_rand_index(l_cat_lbl, e_held_lbl) if (l_cat_lbl is not None and e_held_lbl is not None) else None
                if fwd_ari is not None and bwd_ari is not None:
                    p_fwd_ari_h.append(fwd_ari)
                    p_bwd_ari_h.append(bwd_ari)

                fwd_ct = random_partition_contrast_test(zl_held[ix], e_cat_lbl, w_mat=wl_held[ix], n_perm=499, seed=deterministic_seed(f"r2ct_f|{scope}|{tname}|{nd['node_id']}")) if e_cat_lbl is not None else {"contrast": None, "perm_p_one_sided": None}
                bwd_ct = random_partition_contrast_test(ze_held[ix], l_cat_lbl, w_mat=we_held[ix], n_perm=499, seed=deterministic_seed(f"r2ct_b|{scope}|{tname}|{nd['node_id']}")) if l_cat_lbl is not None else {"contrast": None, "perm_p_one_sided": None}
                if fwd_ct["contrast"] is not None and bwd_ct["contrast"] is not None:
                    p_fwd_con_h.append(fwd_ct["contrast"])
                    p_bwd_con_h.append(bwd_ct["contrast"])

                if nd["node_id"] in LANDMARK_NODES[scope]:
                    dossiers.setdefault(nd["node_id"], {})[tname] = {
                        "breadth_l": m,
                        "forward_edge_rho_held": None if fr_h is None else round(fr_h, 4),
                        "backward_edge_rho_held": None if br_h is None else round(br_h, 4),
                        "forward_edge_rho_fit": None if fr_f is None else round(fr_f, 4),
                        "backward_edge_rho_fit": None if br_f is None else round(br_f, 4),
                        "forward_ari_held": None if fwd_ari is None else round(fwd_ari, 4),
                        "backward_ari_held": None if bwd_ari is None else round(bwd_ari, 4),
                        "forward_contrast_held": fwd_ct,
                        "backward_contrast_held": bwd_ct,
                    }

            # Sample-size-matched parity draws for Tier 1 and Tier 3 (vectorized BLAS across unique pairs)
            parity_out = None
            if tname in ("tier1_raw", "tier3_pc10"):
                fc_s, fc_o = full_cat[mode]
                fh_s, fh_o = full_held[mode]
                up_a = np.array([a for a, _ in unique_pairs], dtype=np.int64)
                up_b = np.array([b for _, b in unique_pairs], dtype=np.int64)
                f_rs, b_rs, d_rs = [], [], []
                for d in range(n_draws):
                    cer, clr = p_cat_draws[d]
                    her, hlr = p_held_draws[d]
                    dce_s = [fc_s[cer[st.horizon_id[cer] == h]] for h in EARLY_H]
                    dce_o = [fc_o[cer[st.horizon_id[cer] == h]] for h in EARLY_H]
                    dcl_s = [fc_s[clr[st.horizon_id[clr] == h]] for h in LATE_H]
                    dcl_o = [fc_o[clr[st.horizon_id[clr] == h]] for h in LATE_H]
                    dhe_s = [fh_s[her[st.horizon_id[her] == h]] for h in EARLY_H]
                    dhe_o = [fh_o[her[st.horizon_id[her] == h]] for h in EARLY_H]
                    dhl_s = [fh_s[hlr[st.horizon_id[hlr] == h]] for h in LATE_H]
                    dhl_o = [fh_o[hlr[st.horizon_id[hlr] == h]] for h in LATE_H]
                    z_ce, w_ce, c_ce = vectorized_pair_matrices(dce_s, dce_o, (0, 1))
                    z_cl, w_cl, c_cl = vectorized_pair_matrices(dcl_s, dcl_o, (0, 1))
                    z_he, w_he, c_he = vectorized_pair_matrices(dhe_s, dhe_o, (0, 1))
                    z_hl, w_hl, c_hl = vectorized_pair_matrices(dhl_s, dhl_o, (0, 1))
                    f_ok = (w_ce[up_a, up_b] >= 60.0) & (w_hl[up_a, up_b] >= 60.0) & (c_ce[up_a, up_b] >= 6.0) & (c_hl[up_a, up_b] >= 6.0) & np.isfinite(z_ce[up_a, up_b]) & np.isfinite(z_hl[up_a, up_b])
                    b_ok = (w_cl[up_a, up_b] >= 60.0) & (w_he[up_a, up_b] >= 60.0) & (c_cl[up_a, up_b] >= 6.0) & (c_he[up_a, up_b] >= 6.0) & np.isfinite(z_cl[up_a, up_b]) & np.isfinite(z_he[up_a, up_b])
                    fr = spearman_corr(z_ce[up_a, up_b][f_ok], z_hl[up_a, up_b][f_ok]) if int(f_ok.sum()) >= 10 else None
                    br = spearman_corr(z_cl[up_a, up_b][b_ok], z_he[up_a, up_b][b_ok]) if int(b_ok.sum()) >= 10 else None
                    if fr is not None and br is not None:
                        f_rs.append(fr)
                        b_rs.append(br)
                        d_rs.append(fr - br)
                if f_rs:
                    parity_out = {
                        "n_draws": len(f_rs),
                        "fwd_rho_med_iqr": [round(float(np.median(f_rs)), 4), round(float(np.percentile(f_rs, 25)), 4), round(float(np.percentile(f_rs, 75)), 4)],
                        "bwd_rho_med_iqr": [round(float(np.median(b_rs)), 4), round(float(np.percentile(b_rs, 25)), 4), round(float(np.percentile(b_rs, 75)), 4)],
                        "diff_rho_med_iqr": [round(float(np.median(d_rs)), 4), round(float(np.percentile(d_rs, 25)), 4), round(float(np.percentile(d_rs, 75)), 4)],
                    }

            tiers_out[tname] = {
                "unique_pairs_heldout": {
                    "forward_E_to_L": _pair_dir(ze_cat, we_cat, care_cat, zl_held, wl_held, carl_held),
                    "backward_L_to_E": _pair_dir(zl_cat, wl_cat, carl_cat, ze_held, we_held, care_held),
                },
                "unique_pairs_fit_only": {
                    "forward_E_to_L": _pair_dir(ze_cat, we_cat, care_cat, zl_fit, wl_fit, carl_fit),
                    "backward_L_to_E": _pair_dir(zl_cat, wl_cat, carl_cat, ze_fit, we_fit, care_fit),
                },
                "per_parent_edge_rho_held": paired_bootstrap_asymmetry(
                    np.array(p_fwd_rho_h), np.array(p_bwd_rho_h),
                    n_boot=1000, n_perm=999, seed=deterministic_seed(f"r2p_r|{scope}|{tname}|h"),
                ),
                "per_parent_edge_rho_fit": paired_bootstrap_asymmetry(
                    np.array(p_fwd_rho_f), np.array(p_bwd_rho_f),
                    n_boot=1000, n_perm=999, seed=deterministic_seed(f"r2p_r|{scope}|{tname}|f"),
                ),
                "per_parent_ari_held": paired_bootstrap_asymmetry(
                    np.array(p_fwd_ari_h), np.array(p_bwd_ari_h),
                    n_boot=1000, n_perm=999, seed=deterministic_seed(f"r2p_a|{scope}|{tname}|h"),
                ),
                "per_parent_contrast_held": paired_bootstrap_asymmetry(
                    np.array(p_fwd_con_h), np.array(p_bwd_con_h),
                    n_boot=1000, n_perm=999, seed=deterministic_seed(f"r2p_c|{scope}|{tname}|h"),
                ),
                "parity_matched_pairs": parity_out,
            }

        out[scope] = {
            "n_parents_l8": len(nodes),
            "n_unique_pairs": len(unique_pairs),
            "tier2_continuous_units": geo["continuous_units"],
            "tiers": tiers_out,
            "landmark_dossiers": dossiers,
        }
    return out


def run(args: argparse.Namespace) -> None:
    started = time.monotonic()
    data = load_catalog(args.store, args.panel_dir, args.release_dir)
    patterns = index_patterns(data.store)
    st = build_evolution_state(data, patterns, workers=args.workers)
    cis_ws = build_cis_workspace(data, patterns, workers=args.workers, compute_halves=True)
    m_wins = mapped_windows(patterns, data.positions, data.regions)
    cis_blocks = contiguous_cis_blocks(m_wins, block_size=4, max_gap_cm=2.5, max_span_cm=6.0)
    trans_info = load_persistent_trans_patterns(args.hierarchical_json, st, min_breadth=6)
    chrom_list = CHROMS if not args.chroms else tuple(int(x) for x in args.chroms.split(","))
    print(f"Loaded catalog & split-half cis models in {time.monotonic() - started:.1f}s", flush=True)

    # Precompute deterministic parity draws per scope so all chromosomes share exact matched cohorts
    parity_cat, parity_held, parity_fit = {}, {}, {}
    for scope in ("WestEurasia", "Global"):
        sm = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
        parity_cat[scope] = sample_size_matched_draws(st.horizon_id, st.region_id, sm & st.is_cat, early_h=EARLY_H, late_h=LATE_H, n_draws=args.parity_draws, seed_token=f"r1-cat|{scope}")
        parity_held[scope] = sample_size_matched_draws(st.horizon_id, st.region_id, sm & st.is_held_all, early_h=EARLY_H, late_h=LATE_H, n_draws=args.parity_draws, seed_token=f"r1-held|{scope}")
        parity_fit[scope] = sample_size_matched_draws(st.horizon_id, st.region_id, sm & st.is_fit_only, early_h=EARLY_H, late_h=LATE_H, n_draws=args.parity_draws, seed_token=f"r1-fit|{scope}")

    r1_ctx = {
        "cis_ws": cis_ws,
        "cis_blocks": cis_blocks,
        "cov10_by_chrom": st.cov10_by_chrom,
        "horizon_id": st.horizon_id,
        "region_id": st.region_id,
        "assay_cat": st.assay_cat,
        "is_cat": st.is_cat,
        "is_held_all": st.is_held_all,
        "is_fit_only": st.is_fit_only,
        "parity_cat": parity_cat,
        "parity_held": parity_held,
        "parity_fit": parity_fit,
        "n_parity_draws": args.parity_draws,
    }
    if args.workers <= 1:
        chrom_results = [_run_r1_chrom(c, r1_ctx) for c in chrom_list]
    else:
        mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(
            max_workers=min(args.workers, len(chrom_list)),
            mp_context=mp,
            initializer=_init_r1_worker,
            initargs=(r1_ctx,),
        ) as pool:
            chrom_results = list(pool.map(_run_r1_chrom, chrom_list))
    chrom_results.sort(key=lambda x: x["chrom"])
    r1_summary = _summarize_r1_cis(chrom_results, args.parity_draws)
    print(f"Completed Module R1 (cis) after {time.monotonic() - started:.1f}s", flush=True)

    r2_summary = _run_r2_trans(st, trans_info, args.parity_draws) if not args.cis_only else {}
    print(f"Completed Module R2 (trans) after {time.monotonic() - started:.1f}s", flush=True)

    output = {
        "pins": {
            **catalog_pins(),
            "design_sha256": sha256(DESIGN_FILE.read_bytes()).hexdigest(),
            "hierarchical_json_sha256": trans_info["hierarchical_sha256"],
        },
        "versions": data.versions,
        "config": {
            "chroms": list(chrom_list),
            "early_horizons": list(EARLY_H),
            "late_horizons": list(LATE_H),
            "parity_draws": args.parity_draws,
        },
        "module_r1_cis": r1_summary,
        "module_r2_trans": r2_summary,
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
    ap.add_argument("--hierarchical-json", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--parity-draws", type=int, default=20)
    ap.add_argument("--chroms", type=str, default="")
    ap.add_argument("--cis-only", action="store_true")
    run(ap.parse_args())


if __name__ == "__main__":
    main()
