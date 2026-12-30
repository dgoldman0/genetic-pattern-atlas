"""Shared read-only catalog builders for modularity, retrodiction, and identity-horizon audits."""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import multiprocessing
from pathlib import Path
from typing import Any

import numpy as np

from ..adapters.discovery import in_masked_region, unpack_dosage
from ..builders.inputs import CHROMS
from ..models.correlations import CorrStats, correlation_stats, pool_correlations
from ..models.hierarchy import compute_region_matched_weights
from ..models.logistic import fit_ridge_logistic_irls
from ..models.recognition import fit_short_ld_two_copy, two_copy_carrier_posterior
from ..models.sampling import deterministic_seed
from ..models.short_ld import MIN_OBS_WINDOW, single_draws
from .chronology import N_HORIZONS
from .evolution import EvolutionState
from .inputs import CatalogInputs
from .patterns import PatternIndex, mapped_windows


HIERARCHICAL_JSON_SHA256 = "c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168"


def contiguous_cis_blocks(
    windows_by_chrom: dict[int, list[dict[str, Any]]],
    *,
    block_size: int = 4,
    max_gap_cm: float = 2.5,
    max_span_cm: float = 6.0,
) -> dict[int, list[dict[str, Any]]]:
    """Build non-overlapping unmasked contiguous `block_size`-window blocks on the same chromosome arm."""
    out: dict[int, list[dict[str, Any]]] = {c: [] for c in CHROMS}
    for chrom in CHROMS:
        ordered = [
            w for w in sorted(windows_by_chrom.get(chrom, ()), key=lambda x: (x["start_cm"], x["end_cm"]))
            if not in_masked_region(chrom, int(w["start_bp"]), int(w["end_bp"]))
        ]
        i = 0
        while i + block_size <= len(ordered):
            chunk = ordered[i:i + block_size]
            sides = {int(w["side"]) for w in chunk}
            gaps = [float(chunk[k + 1]["start_cm"] - chunk[k]["end_cm"]) for k in range(block_size - 1)]
            span = float(chunk[-1]["end_cm"] - chunk[0]["start_cm"])
            if len(sides) == 1 and min(gaps) >= -1e-6 and max(gaps) <= max_gap_cm and span <= max_span_cm:
                out[chrom].append({
                    "block_id": f"cis4_chr{chrom}_{chunk[0]['vids'][0]}",
                    "chrom": chrom,
                    "side": next(iter(sides)),
                    "start_cm": float(chunk[0]["start_cm"]),
                    "end_cm": float(chunk[-1]["end_cm"]),
                    "start_bp": int(chunk[0]["start_bp"]),
                    "end_bp": int(chunk[-1]["end_bp"]),
                    "span_cm": round(span, 4),
                    "adj_gaps_cm": [round(max(0.0, g), 4) for g in gaps],
                    "windows": chunk,
                })
                i += block_size
            else:
                i += 1
    return out


def residualize_series_by_horizon(
    p_vec: np.ndarray,
    o_vec: np.ndarray,
    cf_vec: np.ndarray,
    cov10_c: np.ndarray,
    horizon_id: np.ndarray,
    disc_mask: np.ndarray,
    eval_mask: np.ndarray,
    *,
    adjust_pc10: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit per-horizon baseline strictly on `disc_mask` and return standardized residuals for `(disc, eval)`.

    Returns two arrays of length `len(p_vec)` where `res_disc` is populated on `disc_mask`
    and `res_eval` is populated on `eval_mask`, with `0.0` where carrier support fails.
    """
    n = len(p_vec)
    res_d = np.zeros(n, dtype=np.float64)
    res_e = np.zeros(n, dtype=np.float64)
    for h in range(N_HORIZONS):
        dm = disc_mask & (horizon_id == h)
        em = eval_mask & (horizon_id == h)
        dm_obs = dm & o_vec
        em_obs = em & o_vec
        if int(dm_obs.sum()) < 25:
            continue
        yd = p_vec[dm_obs].astype(np.float64)
        if int((yd >= 0.25).sum()) < 5 or int((yd >= 0.50).sum()) < 3:
            continue
        if not adjust_pc10:
            mu = float(yd.mean())
            rd = yd - mu
            re = p_vec[em_obs].astype(np.float64) - mu if int(em_obs.sum()) > 0 else np.empty(0)
        else:
            xd = np.column_stack([np.ones(len(yd)), cov10_c[dm_obs], cf_vec[dm_obs]])
            ridge = np.ones(xd.shape[1], dtype=np.float64)
            ridge[0] = 0.0
            beta = fit_ridge_logistic_irls(xd, yd, ridge)
            mu_d = 1.0 / (1.0 + np.exp(-np.clip(xd @ beta, -14.0, 14.0)))
            rd = yd - mu_d
            if int(em_obs.sum()) > 0:
                xe = np.column_stack([np.ones(int(em_obs.sum())), cov10_c[em_obs], cf_vec[em_obs]])
                mu_e = 1.0 / (1.0 + np.exp(-np.clip(xe @ beta, -14.0, 14.0)))
                re = p_vec[em_obs].astype(np.float64) - mu_e
            else:
                re = np.empty(0)
        rd_c = rd - float(rd.mean())
        sd_d = float(rd_c.std())
        if sd_d >= 0.02 and float(np.abs(rd_c).max()) >= 0.15 and int((rd_c >= 0.10).sum()) >= 3:
            res_d[dm_obs] = rd_c / sd_d
        if len(re) >= 10:
            re_c = re - float(re.mean())
            sd_e = float(re_c.std())
            if sd_e >= 0.02 and float(np.abs(re_c).max()) >= 0.15 and int((re_c >= 0.10).sum()) >= 3:
                res_e[em_obs] = re_c / sd_e
    return res_d, res_e


_CIS_CTX: dict[str, Any] | None = None


def _init_cis_worker(ctx: dict[str, Any]) -> None:
    global _CIS_CTX
    _CIS_CTX = ctx


def _fit_one_chrom_cis(chrom: int, ctx: dict[str, Any] | None = None) -> dict[str, Any]:
    """Fit all unmasked `short_ld` windows on one chromosome strictly on `catalog`."""
    if ctx is None:
        ctx = _CIS_CTX
    assert ctx is not None
    packed = ctx["packed"]
    all_rows = ctx["all_rows"]
    cat_idx = ctx["cat_idx"]
    windows = ctx["mapped_wins"][chrom]
    lcs = ctx["lc_by_chrom"][chrom]
    compute_halves = bool(ctx["compute_halves"])

    # Determine which template ranks are needed per window (rank 0 always + any local_combination parts)
    needed_vids: set[str] = set()
    for lc in lcs:
        needed_vids.update(lc["parts"])

    n_all = len(all_rows)
    fitted_by_vid: dict[str, dict[str, Any]] = {}
    lead_windows: list[dict[str, Any]] = []

    for w in windows:
        if in_masked_region(chrom, int(w["start_bp"]), int(w["end_bp"])):
            continue
        cols = np.asarray(w["cols"], dtype=np.int64)
        draws = single_draws(unpack_dosage(packed, all_rows, cols))
        obs = (draws >= 0).sum(axis=1) >= MIN_OBS_WINDOW
        cf = (draws >= 0).mean(axis=1).astype(np.float32)
        mod = fit_short_ld_two_copy(draws[cat_idx], w["seq"], w["p_ref"])
        posts = two_copy_carrier_posterior(draws, mod)  # (N_all, K) for templates 1..K

        # Optional disjoint marker halves for quartet transfer & ablation tests
        half_posts_a = None
        half_posts_b = None
        half_cf_a = None
        half_cf_b = None
        if compute_halves and len(cols) >= 16:
            mid = len(cols) // 2
            d_a = draws[:, :mid]
            d_b = draws[:, mid:2 * mid]
            ma = fit_short_ld_two_copy(d_a[cat_idx], w["seq"][:, :mid], w["p_ref"][:mid])
            mb = fit_short_ld_two_copy(d_b[cat_idx], w["seq"][:, mid:2 * mid], w["p_ref"][mid:2 * mid])
            half_posts_a = two_copy_carrier_posterior(d_a, ma)
            half_posts_b = two_copy_carrier_posterior(d_b, mb)
            half_cf_a = (d_a >= 0).mean(axis=1).astype(np.float32)
            half_cf_b = (d_b >= 0).mean(axis=1).astype(np.float32)

        for r_idx, vid in enumerate(w["vids"]):
            if r_idx != 0 and vid not in needed_vids:
                continue
            p_col = np.where(obs, posts[:, r_idx].astype(np.float32), np.nan)
            rec = {
                "vid": vid,
                "chrom": chrom,
                "rank": r_idx,
                "side": int(w["side"]),
                "start_cm": float(w["start_cm"]),
                "end_cm": float(w["end_cm"]),
                "mid_cm": 0.5 * (float(w["start_cm"]) + float(w["end_cm"])),
                "start_bp": int(w["start_bp"]),
                "end_bp": int(w["end_bp"]),
                "n_markers": int(len(cols)),
                "pi_prior": float(np.clip(1.0 - (1.0 - mod.pi[r_idx + 1]) ** 2, 1e-4, 1.0 - 1e-4)),
                "p": p_col,
                "obs": obs,
                "cf": cf,
            }
            if r_idx == 0 and half_posts_a is not None and half_posts_b is not None:
                oa = (draws[:, :len(cols) // 2] >= 0).sum(axis=1) >= max(4, MIN_OBS_WINDOW // 2)
                ob = (draws[:, len(cols) // 2:2 * (len(cols) // 2)] >= 0).sum(axis=1) >= max(4, MIN_OBS_WINDOW // 2)
                rec["half_a_p"] = np.where(oa, half_posts_a[:, 0].astype(np.float32), np.nan)
                rec["half_b_p"] = np.where(ob, half_posts_b[:, 0].astype(np.float32), np.nan)
                rec["half_a_cf"] = half_cf_a
                rec["half_b_cf"] = half_cf_b
            fitted_by_vid[vid] = rec
            if r_idx == 0:
                lead_windows.append(rec)

    lc_edges: list[dict[str, Any]] = []
    for lc in lcs:
        parts = lc["parts"]
        if len(parts) < 2 or not all(v in fitted_by_vid for v in parts):
            continue
        p_recs = [fitted_by_vid[v] for v in parts]
        for ei in range(len(p_recs) - 1):
            pa, pb = p_recs[ei], p_recs[ei + 1]
            lc_edges.append({
                "chrom": chrom,
                "lc_vid": lc["vid"],
                "n_parts": len(p_recs),
                "edge_idx": ei,
                "part_a": pa["vid"],
                "part_b": pb["vid"],
                "all_parts": list(parts),
                "gap_cm": round(max(0.0, pb["start_cm"] - pa["end_cm"]), 4),
            })

    return {
        "chrom": chrom,
        "fitted_by_vid": fitted_by_vid,
        "lead_windows": lead_windows,
        "lc_edges": lc_edges,
    }


def build_cis_workspace(
    data: CatalogInputs,
    patterns: PatternIndex,
    *,
    workers: int = 1,
    compute_halves: bool = False,
) -> dict[int, dict[str, Any]]:
    """Fit all unmasked `short_ld` templates (leading + `local_combination` parts) across 22 autosomes."""
    cohort = data.cohort
    all_rows = cohort.panel_rows
    cat_idx = cohort.catalog
    m_wins = mapped_windows(patterns, data.positions, data.regions)
    ctx = {
        "packed": data.packed,
        "all_rows": all_rows,
        "cat_idx": cat_idx,
        "mapped_wins": m_wins,
        "lc_by_chrom": patterns.combinations,
        "compute_halves": compute_halves,
    }
    results: dict[int, dict[str, Any]] = {}
    if workers <= 1:
        for c in CHROMS:
            results[c] = _fit_one_chrom_cis(c, ctx)
    else:
        mp = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(
            max_workers=min(workers, len(CHROMS)),
            mp_context=mp,
            initializer=_init_cis_worker,
            initargs=(ctx,),
        ) as pool:
            for res in pool.map(_fit_one_chrom_cis, CHROMS):
                results[int(res["chrom"])] = res
    return results


def continuous_geo_weights(
    st: EvolutionState,
    scope: str,
    *,
    early_h: tuple[int, ...] = (0, 1),
    late_h: tuple[int, ...] = (2, 3, 4),
    min_cat: int = 10,
    min_rep: int = 5,
) -> dict[str, Any]:
    """Identify continuous geographic strata and region-matched Tier-2 weights per horizon.

    Uses `owning_panel` in `Global` and `country` in `WestEurasia`, mirroring `HIERARCHICAL_DESIGN.md`.
    """
    scope_mask = np.ones(st.n_all, dtype=bool) if scope == "Global" else (st.region_id == 0)
    labels = st.panel_names if scope == "Global" else st.countries
    e_cat: Counter[str] = Counter()
    l_cat: Counter[str] = Counter()
    e_rep: Counter[str] = Counter()
    l_rep: Counter[str] = Counter()
    for i in np.where(scope_mask)[0].tolist():
        h = int(st.horizon_id[i])
        lbl = labels[i]
        if not lbl or lbl in ("Unknown", "unknown", "NA"):
            continue
        if h in early_h:
            if st.is_cat[i]:
                e_cat[lbl] += 1
            if st.is_held_all[i]:
                e_rep[lbl] += 1
        elif h in late_h:
            if st.is_cat[i]:
                l_cat[lbl] += 1
            if st.is_held_all[i]:
                l_rep[lbl] += 1

    continuous = sorted(
        lbl for lbl in set(e_cat) & set(l_cat) & set(e_rep) & set(l_rep)
        if e_cat[lbl] >= min_cat and l_cat[lbl] >= min_cat
        and e_rep[lbl] >= min_rep and l_rep[lbl] >= min_rep
    )
    cont_set = set(continuous)
    in_cont = np.array([lbl in cont_set for lbl in labels], dtype=bool) & scope_mask

    # Build per-horizon weights separately for catalog, heldout_all, and fit_only
    lbl_to_id = {lbl: idx for idx, lbl in enumerate(continuous)}
    reg_vec = st.region_id if scope == "Global" else np.array(
        [lbl_to_id.get(lbl, -1) for lbl in labels], dtype=np.int64,
    )

    def _weights_for_role(role_mask: np.ndarray) -> list[np.ndarray]:
        pmasks: list[np.ndarray] = []
        regs: list[np.ndarray] = []
        for h in range(N_HORIZONS):
            rows = np.where(scope_mask & role_mask & (st.horizon_id == h))[0]
            pmasks.append(in_cont[rows])
            regs.append(reg_vec[rows])
        return compute_region_matched_weights(pmasks, regs, early_epochs=early_h, late_epochs=late_h)

    return {
        "continuous_units": continuous,
        "in_continuous_mask": in_cont,
        "weights_cat": _weights_for_role(st.is_cat),
        "weights_held_all": _weights_for_role(st.is_held_all),
        "weights_fit_only": _weights_for_role(st.is_fit_only),
    }


def permute_horizons_stratified(
    horizon_id: np.ndarray,
    strata: np.ndarray,
    mask: np.ndarray,
    seed_token: str,
) -> np.ndarray:
    """Permute horizon assignments strictly within `strata` on rows where `mask` is True."""
    rng = np.random.default_rng(deterministic_seed(seed_token))
    out = horizon_id.copy()
    idxs = np.where(mask)[0]
    groups: dict[int, list[int]] = defaultdict(list)
    for idx in idxs.tolist():
        groups[int(strata[idx])].append(idx)
    for s in sorted(groups):
        arr = np.array(groups[s], dtype=np.int64)
        if len(arr) >= 2:
            out[arr] = horizon_id[rng.permutation(arr)]
    return out


def sample_size_matched_draws(
    horizon_id: np.ndarray,
    region_id: np.ndarray,
    scope_role_mask: np.ndarray,
    *,
    early_h: tuple[int, ...] = (0, 1),
    late_h: tuple[int, ...] = (3, 4),
    n_draws: int = 20,
    seed_token: str = "retro-parity",
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Generate `n_draws` pairs of `(early_rows, late_rows)` downsampled to exact regional parity."""
    e_mask = scope_role_mask & np.isin(horizon_id, early_h)
    l_mask = scope_role_mask & np.isin(horizon_id, late_h)
    regs = sorted(set(region_id[e_mask].tolist()) & set(region_id[l_mask].tolist()))
    by_reg = []
    for r in regs:
        er = np.where(e_mask & (region_id == r))[0]
        lr = np.where(l_mask & (region_id == r))[0]
        k = min(len(er), len(lr))
        if k > 0:
            by_reg.append((er, lr, k))

    draws: list[tuple[np.ndarray, np.ndarray]] = []
    for d in range(n_draws):
        rng = np.random.default_rng(deterministic_seed(f"{seed_token}|d{d}"))
        e_sel: list[np.ndarray] = []
        l_sel: list[np.ndarray] = []
        for er, lr, k in by_reg:
            e_sel.append(np.sort(rng.choice(er, size=k, replace=False)) if len(er) > k else er)
            l_sel.append(np.sort(rng.choice(lr, size=k, replace=False)) if len(lr) > k else lr)
        e_rows = np.concatenate(e_sel) if e_sel else np.empty(0, dtype=np.int64)
        l_rows = np.concatenate(l_sel) if l_sel else np.empty(0, dtype=np.int64)
        draws.append((e_rows, l_rows))
    return draws


def load_persistent_trans_patterns(
    hierarchical_json: Path,
    st: EvolutionState,
    *,
    min_breadth: int = 6,
) -> dict[str, Any]:
    """Load and verify pinned `hierarchical.json` and index persistent multi-chromosome nodes."""
    raw_bytes = hierarchical_json.read_bytes()
    digest = sha256(raw_bytes).hexdigest()
    if digest != HIERARCHICAL_JSON_SHA256:
        raise ValueError(f"hierarchical.json SHA-256 mismatch: {digest}")
    payload = json.loads(raw_bytes.decode("utf-8"))
    pid_to_col = {p.pattern_id: p.idx for p in st.patterns}

    by_scope: dict[str, list[dict[str, Any]]] = {"Global": [], "WestEurasia": []}
    seen_nodes: dict[str, set[str]] = {"Global": set(), "WestEurasia": set()}
    for cell in ("Global_PoolM_TrackB", "Global_PoolR_TrackB", "WestEurasia_PoolM_TrackB", "WestEurasia_PoolR_TrackB"):
        scope = "Global" if cell.startswith("Global") else "WestEurasia"
        for node in payload["module_h1_self_nesting_dags"][cell]["nodes"]:
            nid = node["node_id"]
            if nid in seen_nodes[scope]:
                continue
            if node.get("existence_state") != "STRONG_EVIDENCE":
                continue
            if node.get("temporal_span") not in ("all_epochs", "multi_epoch"):
                continue
            if int(node.get("breadth_l", 0)) < min_breadth:
                continue
            pids = list(node["pattern_ids"])
            if not all(pid in pid_to_col for pid in pids):
                continue
            seen_nodes[scope].add(nid)
            by_scope[scope].append({
                "node_id": nid,
                "cell": cell,
                "scope": scope,
                "kind": node["kind"],
                "breadth_l": int(node["breadth_l"]),
                "pattern_ids": pids,
                "pat_cols": [pid_to_col[pid] for pid in pids],
                "chroms": [int(c) for c in node["chroms"]],
                "temporal_span": node["temporal_span"],
                "history_call": node.get("history_call"),
            })
    return {
        "hierarchical_sha256": digest,
        "by_scope": by_scope,
    }


def pool_window_pair_matrix(
    std_by_h: list[np.ndarray],
    obs_by_h: list[np.ndarray],
    col_idxs: list[int],
    epochs_idx: tuple[int, ...],
    *,
    weights_by_h: list[np.ndarray] | None = None,
    min_n: int = 12,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute `(zeta_mat, w_mat, carrier_mat)` across `col_idxs` pooled over `epochs_idx`."""
    from ..models.modularity import weighted_pair_stats

    m = len(col_idxs)
    zeta = np.full((m, m), np.nan, dtype=np.float64)
    w_mat = np.zeros((m, m), dtype=np.float64)
    car_mat = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        ci = col_idxs[i]
        for j in range(i + 1, m):
            cj = col_idxs[j]
            per_t: list[CorrStats | None] = []
            for t in epochs_idx:
                valid = obs_by_h[t][:, ci] & obs_by_h[t][:, cj]
                wt = None if weights_by_h is None else weights_by_h[t]
                per_t.append(weighted_pair_stats(std_by_h[t][:, ci], std_by_h[t][:, cj], valid, wt, min_n=min_n))
            pooled = pool_correlations(per_t)
            if pooled is not None:
                zeta[i, j] = zeta[j, i] = pooled.zeta
                w_mat[i, j] = w_mat[j, i] = pooled.w
                car_mat[i, j] = car_mat[j, i] = pooled.min_block_carriers
    return zeta, w_mat, car_mat
