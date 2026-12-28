"""Builder 1 (ibd_clade_v1): IBD-seeded multi-cM haplotype cores, competing 2-copy splits,
variable-length flanking branches, and cross-chromosome clade co-occurrence.
"""
from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
import math
import multiprocessing as mp
from typing import Any

import numpy as np

from baselines import (
    auc_score,
    build_pc_strata,
    clustered_bootstrap_gain_ci,
    expected_binary_brier,
    fit_logistic_ridge,
    permute_within_strata,
    tech_design_matrix,
)
from model import (
    BLOCK_CLIP,
    DRIFT,
    EM_PRIOR,
    ERROR,
    HMM_CAND_PRIOR,
    HMM_STAY,
    MARKER_CAP,
    N_EM,
    TEMPER,
    beta_quadrature,
    block_reduce,
    hmm_smooth_2state,
    pair_llr_matrix,
)
from partition import integrate as partition_integrate, splits as copy_splits
from records_io import N_PERMUTATIONS, PILOT_CHROMS, SEED_PERM, unpack_dosage
from schema import EvidenceBlock, PatternEdge, PatternVertex, PersonPatternIncidence, content_id

MIN_CORE_CM = 6.0
TARGET_CORE_CM = 10.0
MAX_CORE_CM = 12.0
MIN_CORE_FIT = 3
MAX_FIT_CONTRIB = 12
MIN_CORE_MARKERS = 25
MIN_OBS_CORE = 20
TWO_COPY_DELTA_LL = 3.0
FLANK_MAX_CM = 16.0
FLANK_MIN_CM = 4.0
FLANK_SPLIT_DELTA_LL = 2.0
CARRIER_HMM_CUTOFF = 2.0
MIN_CROSS_CARRIERS = 8
MAX_CROSS_PER_PAIR = 15

_IBD_PERM_FN = None


def _ibd_perm_worker(rep: int) -> float:
    return _IBD_PERM_FN(rep)


def _sigmoid_scalar(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-max(-35.0, min(35.0, x))))


def _fit_haplotype_em(
    c_dos: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    mu: np.ndarray,
    var: np.ndarray,
    is_rare: np.ndarray,
    e: float = ERROR,
) -> dict[str, Any]:
    """Fit calibrated 1-copy quadrature EM model (identical equations to carriers/model.py)."""
    k, _ = c_dos.shape
    p_grid, pi = beta_quadrature(mu, var)
    r_dim = len(p_grid)
    s1 = 1.0 - 2.0 * e

    cc_m = pair_llr_matrix(c_dos, c_dos, mu, var, e)
    cc_b = block_reduce(cc_m, block, n_blocks, is_rare=is_rare)

    q1_r = np.clip(e + s1 * 0.5 * (1.0 + p_grid), 1e-12, 1.0 - 1e-12)
    q0_r = np.clip(e + s1 * 0.5 * p_grid, 1e-12, 1.0 - 1e-12)
    qu_r = np.clip(e + s1 * p_grid, 1e-12, 1.0 - 1e-12)
    L1 = np.array([1.0 - q1_r, np.ones(r_dim), q1_r, np.ones(r_dim)])
    L0 = np.array([1.0 - q0_r, np.ones(r_dim), q0_r, np.ones(r_dim)])
    Lu = np.array([1.0 - qu_r, np.ones(r_dim), qu_r, np.ones(r_dim)])
    c_L1, c_L0, c_Lu = L1[c_dos], L0[c_dos], Lu[c_dos]

    log_pi1 = np.log(np.clip(pi * p_grid[None, :], 1e-300, 1.0))
    log_pi0 = np.log(np.clip(pi * (1.0 - p_grid[None, :]), 1e-300, 1.0))

    pair_cc_tot = cc_b.sum(axis=-1)
    np.fill_diagonal(pair_cc_tot, 0.0)
    mean_cc = pair_cc_tot.sum(axis=1) / max(1, k - 1)
    w_init = np.clip(0.88 + 0.10 * np.tanh(mean_cc / 2.0), 0.78, 0.98)
    w = np.repeat(w_init[:, None], n_blocks, axis=1)

    for _ in range(N_EM):
        wm = w[:, block, None]
        log_p1 = np.log(np.clip(wm * c_L1 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
        log_p0 = np.log(np.clip(wm * c_L0 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
        sum1 = log_pi1 + log_p1.sum(axis=0)
        sum0 = log_pi0 + log_p0.sum(axis=0)
        loo1 = sum1[None, :, :] - log_p1
        loo0 = sum0[None, :, :] - log_p0
        mmax = np.maximum(loo1.max(axis=-1, keepdims=True), loo0.max(axis=-1, keepdims=True))
        w1 = np.exp(loo1 - mmax)
        w0 = np.exp(loo0 - mmax)
        lik_h1 = (w1 * c_L1 + w0 * c_L0).sum(axis=-1)
        lik_h0 = ((w1 + w0) * c_Lu).sum(axis=-1)
        llr_k = np.log(np.clip(lik_h1, 1e-300, None) / np.clip(lik_h0, 1e-300, None))
        blk_k = block_reduce(llr_k, block, n_blocks, is_rare=is_rare)
        w, _ = hmm_smooth_2state(blk_k, stay=HMM_STAY, prior=EM_PRIOR)

    wm = w[:, block, None]
    log_p1 = np.log(np.clip(wm * c_L1 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
    log_p0 = np.log(np.clip(wm * c_L0 + (1.0 - wm) * c_Lu, 1e-300, 1.0))
    fin1 = log_pi1 + log_p1.sum(axis=0)
    fin0 = log_pi0 + log_p0.sum(axis=0)
    fmax = np.maximum(fin1.max(axis=-1, keepdims=True), fin0.max(axis=-1, keepdims=True))
    W1 = np.exp(fin1 - fmax)
    W0 = np.exp(fin0 - fmax)
    Z = (W1 + W0).sum(axis=-1, keepdims=True)
    W1 /= Z
    W0 /= Z

    p2_h1 = np.clip(W1 @ q1_r + W0 @ q0_r, 1e-12, 1.0 - 1e-12)
    p2_h0 = np.clip((W1 + W0) @ qu_r, 1e-12, 1.0 - 1e-12)
    ll2 = np.log(p2_h1 / p2_h0)
    ll0 = np.log((1.0 - p2_h1) / (1.0 - p2_h0))
    # Integrated log-evidence of contributors relative to background
    ll_gain = float(pair_cc_tot[np.triu_indices(k, 1)].mean()) if k >= 2 else 0.0
    return {
        "p2_h1": p2_h1,
        "p2_h0": p2_h0,
        "ll2": ll2,
        "ll0": ll0,
        "contrib_w": w,
        "eff_mass": float(w.mean(axis=1).sum()),
        "ll_gain": ll_gain,
    }


def _score_against_fit(
    fitted: dict[str, Any],
    c_dos: np.ndarray,
    t_dos: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    mu: np.ndarray,
    var: np.ndarray,
    is_rare: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Score target rows against a fitted core haplotype plus max_pair single-contributor baseline."""
    ll2, ll0 = fitted["ll2"], fitted["ll0"]
    m_llr = np.where(t_dos == 2, ll2[None, :], np.where(t_dos == 0, ll0[None, :], 0.0))
    b_llr = block_reduce(m_llr, block, n_blocks, is_rare=is_rare)
    _, full_lo = hmm_smooth_2state(b_llr, stay=HMM_STAY, prior=HMM_CAND_PRIOR)
    pat_sum = b_llr.sum(axis=-1)

    ct_m = pair_llr_matrix(c_dos, t_dos, mu, var, ERROR)
    ct_b = block_reduce(ct_m, block, n_blocks, is_rare=is_rare)
    max_pair = ct_b.sum(axis=-1).max(axis=0)
    n_obs = ((t_dos == 0) | (t_dos == 2)).sum(axis=1)
    return pat_sum, full_lo, max_pair, n_obs


def _check_two_copy_split(
    c_dos: np.ndarray,
    block: np.ndarray,
    n_blocks: int,
    mu: np.ndarray,
    var: np.ndarray,
    is_rare: np.ndarray,
) -> tuple[float, np.ndarray | None]:
    """Check whether contributors separate into two copies (>=2 each) using copies/partition.py."""
    k = len(c_dos)
    if k < 4:
        return 0.0, None
    # Cap exact 2-copy enumeration at 8 highest-coverage contributors (128 splits)
    if k > 8:
        cov = ((c_dos == 0) | (c_dos == 2)).sum(axis=1)
        idx = np.argsort(-cov, kind="mergesort")[:8]
        sub = c_dos[idx]
    else:
        idx = np.arange(k)
        sub = c_dos
    ev, _, _ = partition_integrate(sub, mu, var)
    ll = block_reduce(ev, block, n_blocks, is_rare=is_rare).sum(axis=-1)
    sp = copy_splits(len(sub))
    counts_b = sp.sum(axis=1)
    counts_a = len(sub) - counts_b
    valid = (counts_a >= 2) & (counts_b >= 2)
    if not np.any(valid):
        return 0.0, None
    best_i = int(np.flatnonzero(valid)[np.argmax(ll[valid])])
    delta = float(ll[best_i] - ll[0])
    if delta < TWO_COPY_DELTA_LL:
        return delta, None
    return delta, (idx, sp[best_i])


def _discover_fit_cores(
    pilot_intervals: list[list],
    fit_row_set: set[int],
) -> list[dict[str, Any]]:
    """Discover deduplicated multi-cM (>=6 cM) IBD core peaks strictly among fit individuals."""
    by_bin: dict[tuple[int, int], dict[int, set[int]]] = defaultdict(lambda: defaultdict(set))
    fit_iv_by_chrom: dict[int, list[tuple[int, int, float, float]]] = defaultdict(list)

    for ra, rb, c, s, e in pilot_intervals:
        if ra in fit_row_set and rb in fit_row_set:
            fit_iv_by_chrom[c].append((ra, rb, s, e))
            b0 = int(math.floor(s / 2.0)) * 2
            b1 = int(math.floor(e / 2.0)) * 2
            for b in range(b0, b1, 2):
                by_bin[(c, b)][ra].add(rb)
                by_bin[(c, b)][rb].add(ra)

    # Extract connected components of size >= MIN_CORE_FIT per 2 cM bin
    bin_comps: dict[tuple[int, int], list[frozenset[int]]] = defaultdict(list)
    for (c, b), adj in sorted(by_bin.items()):
        seen: set[int] = set()
        for u in sorted(adj):
            if u in seen:
                continue
            comp = []
            stack = [u]
            seen.add(u)
            while stack:
                x = stack.pop()
                comp.append(x)
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y)
                        stack.append(y)
            if len(comp) >= MIN_CORE_FIT:
                bin_comps[(c, b)].append(frozenset(comp))

    # Chain adjacent 2 cM bin components with Jaccard >= 0.50
    candidates: list[dict[str, Any]] = []
    for c in PILOT_CHROMS:
        bins = sorted(b for (ch, b) in bin_comps if ch == c)
        active: list[dict[str, Any]] = []
        finished: list[dict[str, Any]] = []
        for b in bins:
            comps = bin_comps[(c, b)]
            used_comp = set()
            next_active: list[dict[str, Any]] = []
            for chain in active:
                if chain["last_bin"] != b - 2:
                    finished.append(chain)
                    continue
                prev_set = chain["bin_sets"][-1]
                best_j, best_idx = 0.0, -1
                for i, cs in enumerate(comps):
                    if i in used_comp:
                        continue
                    jac = len(prev_set & cs) / len(prev_set | cs)
                    if jac >= 0.50 and jac > best_j:
                        best_j, best_idx = jac, i
                if best_idx >= 0:
                    used_comp.add(best_idx)
                    chain["last_bin"] = b
                    chain["bins"].append(b)
                    chain["bin_sets"].append(comps[best_idx])
                    next_active.append(chain)
                else:
                    finished.append(chain)
            for i, cs in enumerate(comps):
                if i not in used_comp:
                    next_active.append({
                        "chrom": c,
                        "last_bin": b,
                        "bins": [b],
                        "bin_sets": [cs],
                    })
            active = next_active
        finished.extend(active)

        for chain in finished:
            span = 2.0 * len(chain["bins"])
            if span < MIN_CORE_CM:
                continue
            # Choose maximal core subwindow (6..12 cM, targeting 10 cM if longer)
            if span <= MAX_CORE_CM:
                sub_bins = chain["bins"]
                sub_sets = chain["bin_sets"]
            else:
                k_bins = int(TARGET_CORE_CM // 2)
                best_score = -1
                best_lo = 0
                for lo in range(0, len(chain["bins"]) - k_bins + 1):
                    # Count members present in >= 60% of bins in this peak
                    counts = defaultdict(int)
                    for s_set in chain["bin_sets"][lo : lo + k_bins]:
                        for m in s_set:
                            counts[m] += 1
                    core_members = [m for m, cnt in counts.items() if cnt >= math.ceil(0.6 * k_bins)]
                    score = len(core_members) * 1000 + sum(counts[m] for m in core_members)
                    if score > best_score:
                        best_score = score
                        best_lo = lo
                sub_bins = chain["bins"][best_lo : best_lo + k_bins]
                sub_sets = chain["bin_sets"][best_lo : best_lo + k_bins]
            counts = defaultdict(int)
            for s_set in sub_sets:
                for m in s_set:
                    counts[m] += 1
            thresh = max(2, math.ceil(0.6 * len(sub_bins)))
            members = sorted(m for m, cnt in counts.items() if cnt >= thresh)
            if len(members) < MIN_CORE_FIT:
                continue
            candidates.append({
                "chrom": c,
                "start_cm": float(sub_bins[0]),
                "end_cm": float(sub_bins[-1] + 2),
                "fit_rows": members,
            })

    # Deduplicate overlapping cores on the same chromosome
    candidates.sort(key=lambda x: (-len(x["fit_rows"]), -(x["end_cm"] - x["start_cm"]), x["chrom"], x["start_cm"]))
    kept: list[dict[str, Any]] = []
    for cand in candidates:
        cset = set(cand["fit_rows"])
        dup = False
        for prev in kept:
            if prev["chrom"] != cand["chrom"]:
                continue
            pset = set(prev["fit_rows"])
            ov_mem = len(cset & pset) / min(len(cset), len(pset))
            ov_cm = max(0.0, min(cand["end_cm"], prev["end_cm"]) - max(cand["start_cm"], prev["start_cm"]))
            min_len = min(cand["end_cm"] - cand["start_cm"], prev["end_cm"] - prev["start_cm"])
            if ov_mem >= 0.70 and (ov_cm / max(min_len, 1e-6)) >= 0.50:
                dup = True
                break
        if not dup:
            kept.append(cand)
    kept.sort(key=lambda x: (x["chrom"], x["start_cm"], x["end_cm"]))
    return kept


def _extract_window_markers(
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    ref_rows: np.ndarray,
    chrom: int,
    start_cm: float,
    end_cm: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, int]:
    cm_arr, col_arr = tv_map[chrom]
    lo = int(np.searchsorted(cm_arr, start_cm, side="left"))
    hi = int(np.searchsorted(cm_arr, end_cm, side="left"))
    w_cm = cm_arr[lo:hi]
    w_cols = col_arr[lo:hi]
    n_blocks = max(1, int(round(end_cm - start_cm)))
    if len(w_cols) == 0:
        empty_i = np.zeros(0, dtype=np.int64)
        empty_f = np.zeros(0, dtype=np.float64)
        return empty_i, empty_i, empty_f, empty_f, np.zeros(0, dtype=bool), n_blocks
    from genetic_kinship.reconstruction import FrequencyModel, prepare
    from genetic_kinship.reference import reference_counts

    freq_model = FrequencyModel(error=ERROR, reference_error=ERROR, drift=DRIFT)
    ref_dos = unpack_dosage(packed, ref_rows, w_cols)
    counts = reference_counts(ref_dos)
    ref = prepare(counts, mode="integrated", model=freq_model)
    elig = ref.eligible & (ref.common | (counts.minor_profiles >= 2))
    e_cols = w_cols[elig]
    e_cm = w_cm[elig]
    e_block = np.clip(np.floor(e_cm - start_cm).astype(np.int64), 0, n_blocks - 1)
    return e_cols, e_block, ref.mean[elig], ref.variance[elig], ~ref.common[elig], n_blocks


def _trace_flank(
    side: str,
    core_start: float,
    core_end: float,
    chrom: int,
    chrom_max_cm: float,
    fit_rows: list[int],
    fit_intervals_chrom: list[tuple[int, int, float, float]],
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    ref_rows: np.ndarray,
) -> dict[str, Any]:
    """Walk outward in 2 cM steps to estimate boundary CI and discover variable-length branches."""
    fit_set = set(fit_rows)
    # For each fit row, find furthest regional-interval reach into this flank among fit cluster peers
    reach: dict[int, float] = {r: 0.0 for r in fit_rows}
    flank_adj_by_step: dict[int, dict[int, set[int]]] = defaultdict(lambda: defaultdict(set))
    for ra, rb, s, e in fit_intervals_chrom:
        if ra not in fit_set or rb not in fit_set:
            continue
        if side == "left":
            if e >= core_start + 2.0 and s < core_start:
                ext = min(FLANK_MAX_CM, core_start - s)
                reach[ra] = max(reach[ra], ext)
                reach[rb] = max(reach[rb], ext)
                for step in range(2, int(ext // 2) * 2 + 1, 2):
                    flank_adj_by_step[step][ra].add(rb)
                    flank_adj_by_step[step][rb].add(ra)
        else:
            if s <= core_end - 2.0 and e > core_end:
                ext = min(FLANK_MAX_CM, e - core_end)
                reach[ra] = max(reach[ra], ext)
                reach[rb] = max(reach[rb], ext)
                for step in range(2, int(ext // 2) * 2 + 1, 2):
                    flank_adj_by_step[step][ra].add(rb)
                    flank_adj_by_step[step][rb].add(ra)

    # Boundary uncertainty: last 2 cM step with >= 2 continuing fit pairs vs first unsupported step
    last_sup = 0.0
    first_unsup = 2.0
    for step in range(2, int(FLANK_MAX_CM) + 1, 2):
        boundary = core_start - step if side == "left" else core_end + step
        if boundary < 0.0 or boundary > chrom_max_cm:
            first_unsup = float(step)
            break
        continuing = [r for r in fit_rows if reach[r] >= step]
        if len(continuing) >= 2:
            last_sup = float(step)
            first_unsup = float(min(FLANK_MAX_CM, step + 2))
        else:
            first_unsup = float(step)
            break

    if side == "left":
        bci = (max(0.0, core_start - first_unsup), max(0.0, core_start - last_sup))
    else:
        bci = (min(chrom_max_cm, core_end + last_sup), min(chrom_max_cm, core_end + first_unsup))

    # Branch discovery: require >= 4 fit contributors continuing >= 4 cM
    cont4 = sorted(r for r in fit_rows if reach[r] >= FLANK_MIN_CM)
    branches: list[dict[str, Any]] = []
    if len(cont4) >= 4:
        span_ext = min(10.0, max(FLANK_MIN_CM, math.floor(np.median([reach[r] for r in cont4]) / 2.0) * 2.0))
        f_start = max(0.0, core_start - span_ext) if side == "left" else core_end
        f_end = core_start if side == "left" else min(chrom_max_cm, core_end + span_ext)
        if f_end - f_start >= FLANK_MIN_CM:
            e_cols, e_block, mu, var, is_rare, n_blocks = _extract_window_markers(
                packed, tv_map, ref_rows, chrom, f_start, f_end
            )
            if len(e_cols) >= 15:
                c_dos = unpack_dosage(packed, np.array(cont4, dtype=np.int64), e_cols)
                # Check for genotype split OR regional-interval reach divergence (>=4 cM difference)
                delta_ll, split_info = _check_two_copy_split(c_dos, e_block, n_blocks, mu, var, is_rare)
                if split_info is not None and delta_ll >= FLANK_SPLIT_DELTA_LL:
                    idx, sp_vec = split_info
                    grp_a = [cont4[int(idx[i])] for i in range(len(idx)) if sp_vec[i] == 0]
                    grp_b = [cont4[int(idx[i])] for i in range(len(idx)) if sp_vec[i] == 1]
                    for tag, grp in (("a", grp_a), ("b", grp_b)):
                        branches.append({
                            "side": side,
                            "tag": tag,
                            "start_cm": f_start,
                            "end_cm": f_end,
                            "fit_rows": grp,
                            "split_delta_ll": delta_ll,
                            "reason": "genotype_branch_split",
                        })
                else:
                    # Single consensus variable-length extension if >= 3 contributors extend
                    branches.append({
                        "side": side,
                        "tag": "main",
                        "start_cm": f_start,
                        "end_cm": f_end,
                        "fit_rows": cont4[:MAX_FIT_CONTRIB],
                        "split_delta_ll": float(delta_ll),
                        "reason": "consensus_extension",
                    })
    return {"boundary_ci": bci, "branches": branches}


def run_ibd_clade_builder(
    store,
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    plan: dict[str, Any],
    pca_bundle: dict[str, Any],
    include_evaluation: bool = False,
    frozen_cross: list[dict[str, Any]] | None = None,
    n_permutations: int = N_PERMUTATIONS,
    workers: int = 1,
) -> dict[str, Any]:
    """Populate ibd_clade_v1 vertices/edges into AtlasStore and run Endpoints 1A, 1B, 1C."""
    view_name = "ibd_clusters"
    builder_name = "ibd_clade_v1"
    v2 = plan["view2_ibd_clusters"]
    source_release = plan["release"]
    source_panel = "merged_45panel"

    # Build lookup arrays by split role
    role_data: dict[str, dict[str, Any]] = {}
    row_to_meta: dict[int, dict[str, Any]] = {}
    for role in ("reference", "fit", "discovery", "evaluation"):
        entries = v2[role]
        rows_arr = np.array([e[0] for e in entries], dtype=np.int64)
        site_arr = np.array([e[1] for e in entries], dtype=np.int64)
        net_arr = np.array([e[2] for e in entries], dtype=np.int64)
        assay_arr = np.array([e[3] for e in entries], dtype=np.int64)
        in_ibd = np.array([e[7] for e in entries], dtype=np.int64)
        masters = [str(e[5]) for e in entries]
        gids = [str(e[6]) for e in entries]
        units = [str(e[8]) for e in entries]
        role_data[role] = {
            "rows": rows_arr,
            "site": site_arr,
            "net": net_arr,
            "assay": assay_arr,
            "in_ibd": in_ibd,
            "masters": masters,
            "gids": gids,
            "units": units,
        }
        for idx_i, e in enumerate(entries):
            row_to_meta[int(e[0])] = {
                "role": role,
                "pos": idx_i,
                "site": int(e[1]),
                "net": int(e[2]),
                "master_id": str(e[5]),
                "genetic_id": str(e[6]),
                "unit": str(e[8]),
            }

    ref_rows = role_data["reference"]["rows"]
    fit_row_set = set(role_data["fit"]["rows"].tolist())
    disc_rows = role_data["discovery"]["rows"]
    eval_rows = role_data["evaluation"]["rows"]

    pilot_intervals = plan["pilot_intervals"]
    fit_iv_by_chrom: dict[int, list[tuple[int, int, float, float]]] = defaultdict(list)
    all_iv_by_chrom: dict[int, list[tuple[int, int, float, float]]] = defaultdict(list)
    for ra, rb, c, s, e in pilot_intervals:
        all_iv_by_chrom[c].append((ra, rb, s, e))
        if ra in fit_row_set and rb in fit_row_set:
            fit_iv_by_chrom[c].append((ra, rb, s, e))

    raw_cores = _discover_fit_cores(pilot_intervals, fit_row_set)
    chrom_max = {c: float(tv_map[c][0].max()) for c in PILOT_CHROMS}

    # Build cores, competing 2-copy vertices, and variable-length flanking branches
    cores: list[dict[str, Any]] = []
    branches_info: list[dict[str, Any]] = []
    two_copy_splits_count = 0

    for core_idx, cand in enumerate(raw_cores):
        c = int(cand["chrom"])
        s_cm, e_cm = float(cand["start_cm"]), float(cand["end_cm"])
        e_cols, e_block, mu, var, is_rare, n_blocks = _extract_window_markers(
            packed, tv_map, ref_rows, c, s_cm, e_cm
        )
        if len(e_cols) < MIN_CORE_MARKERS:
            continue

        # Select up to MAX_FIT_CONTRIB highest-coverage fit contributors
        all_fit_rows = np.array(cand["fit_rows"], dtype=np.int64)
        raw_fit = unpack_dosage(packed, all_fit_rows, e_cols)
        cov_fit = ((raw_fit == 0) | (raw_fit == 2)).sum(axis=1)
        order = np.argsort(-cov_fit, kind="mergesort")
        use_idx = order[:MAX_FIT_CONTRIB]
        use_fit_rows = all_fit_rows[use_idx]
        c_dos = raw_fit[use_idx]
        # Require at least 3 contributors with >= MIN_OBS_CORE calls
        if int((cov_fit[use_idx] >= MIN_OBS_CORE).sum()) < MIN_CORE_FIT:
            continue

        fitted = _fit_haplotype_em(c_dos, e_block, n_blocks, mu, var, is_rare)
        delta_2copy, split_2copy = _check_two_copy_split(c_dos, e_block, n_blocks, mu, var, is_rare)
        left_info = _trace_flank("left", s_cm, e_cm, c, chrom_max[c], cand["fit_rows"], fit_iv_by_chrom[c], packed, tv_map, ref_rows)
        right_info = _trace_flank("right", s_cm, e_cm, c, chrom_max[c], cand["fit_rows"], fit_iv_by_chrom[c], packed, tv_map, ref_rows)

        marker_digest = sha256(e_cols.astype("<i8").tobytes()).hexdigest()
        fit_block_id = content_id("blk", [view_name, builder_name, "fit", c, s_cm, e_cm, marker_digest])
        store.add_block(EvidenceBlock(
            block_id=fit_block_id,
            build="GRCh37",
            map_id="grch37_1240k_std",
            chrom=c,
            start_cm=s_cm,
            end_cm=e_cm,
            n_markers=int(len(e_cols)),
            marker_digest=marker_digest,
            source_release=source_release,
            source_panel=source_panel,
            view_name=view_name,
            split_role="fit",
            provenance={"core_index": core_idx, "n_fit_contributors": int(len(use_fit_rows))},
        ))

        prof_bytes = np.round(fitted["p2_h1"], 10).astype("<f8").tobytes()
        prof_digest = sha256(prof_bytes).hexdigest()
        store.set_profile(prof_digest, {"cols": e_cols, "p2_h1": fitted["p2_h1"], "p2_h0": fitted["p2_h0"], "mu": mu})

        comp_set_id = content_id("cset", [view_name, builder_name, c, s_cm, e_cm, core_idx])
        core_vid = content_id("vtx", [view_name, builder_name, "core", c, s_cm, e_cm, prof_digest])
        copy_res = "two_copy_mixture" if split_2copy is not None else "unresolved_pseudohaploid"
        fit_sites = sorted({row_to_meta[int(r)]["site"] for r in cand["fit_rows"]})
        fit_nets = sorted({row_to_meta[int(r)]["net"] for r in cand["fit_rows"]})
        store.add_vertex(PatternVertex(
            vertex_id=core_vid,
            version=1,
            builder=builder_name,
            kind="core_segment",
            view_name=view_name,
            chrom=c,
            chroms=(c,),
            start_cm=s_cm,
            end_cm=e_cm,
            left_boundary_ci=left_info["boundary_ci"],
            right_boundary_ci=right_info["boundary_ci"],
            evidence_block_ids=(fit_block_id,),
            competing_set_id=comp_set_id,
            copy_resolution=copy_res,
            profile_digest=prof_digest,
            n_fit_carriers=int(len(use_fit_rows)),
            eff_mass_fit=round(fitted["eff_mass"], 6),
            ll_gain=round(fitted["ll_gain"], 6),
            metadata={
                "core_index": core_idx,
                "two_copy_delta_ll": round(delta_2copy, 6),
                "has_two_copy_split": split_2copy is not None,
                "fit_cluster_size": len(cand["fit_rows"]),
                "fit_nets": fit_nets,
            },
        ))

        # Record fit contributor incidences
        for fi, r_idx in enumerate(use_fit_rows.tolist()):
            meta = row_to_meta[r_idx]
            n_obs = int(((c_dos[fi] == 0) | (c_dos[fi] == 2)).sum())
            sup = n_obs >= MIN_OBS_CORE
            w_mean = float(fitted["contrib_w"][fi].mean())
            store.add_incidence(PersonPatternIncidence(
                person_id=meta["master_id"],
                genetic_id=meta["genetic_id"],
                vertex_id=core_vid,
                block_id=fit_block_id,
                view_name=view_name,
                split_role="fit",
                posterior_any=round(w_mean, 6) if sup else None,
                posterior_copy0=None,
                posterior_copy1=None,
                posterior_both=None,
                posterior_neither=None,
                llr=round(float(fitted["ll_gain"]), 6) if sup else 0.0,
                n_obs_markers=n_obs,
                supported=sup,
                competing_set_id=comp_set_id,
                relation_class="fit_contributor",
            ))

        # If 2-copy split exceeded threshold, add both competing copy vertices & edge
        if split_2copy is not None:
            two_copy_splits_count += 1
            s_idx, s_vec = split_2copy
            copy_vids = []
            for copy_label in (0, 1):
                sub_rows = use_fit_rows[s_idx[s_vec == copy_label]]
                sub_dos = c_dos[s_idx[s_vec == copy_label]]
                sub_fit = _fit_haplotype_em(sub_dos, e_block, n_blocks, mu, var, is_rare)
                sub_pd = sha256(np.round(sub_fit["p2_h1"], 10).astype("<f8").tobytes()).hexdigest()
                store.set_profile(sub_pd, {"cols": e_cols, "p2_h1": sub_fit["p2_h1"], "p2_h0": sub_fit["p2_h0"]})
                cvid = content_id("vtx", [view_name, builder_name, "copy", copy_label, core_vid, sub_pd])
                store.add_vertex(PatternVertex(
                    vertex_id=cvid,
                    version=1,
                    builder=builder_name,
                    kind="core_segment",
                    view_name=view_name,
                    chrom=c,
                    chroms=(c,),
                    start_cm=s_cm,
                    end_cm=e_cm,
                    left_boundary_ci=left_info["boundary_ci"],
                    right_boundary_ci=right_info["boundary_ci"],
                    evidence_block_ids=(fit_block_id,),
                    competing_set_id=comp_set_id,
                    copy_resolution="two_copy_mixture",
                    profile_digest=sub_pd,
                    n_fit_carriers=int(len(sub_rows)),
                    eff_mass_fit=round(sub_fit["eff_mass"], 6),
                    ll_gain=round(sub_fit["ll_gain"], 6),
                    parent_versions=(core_vid,),
                    metadata={"copy_slot": copy_label, "parent_core": core_vid, "two_copy_delta_ll": round(delta_2copy, 6)},
                ))
                copy_vids.append(cvid)
            eid = content_id("edg", [core_vid, copy_vids[0], copy_vids[1], "competing_copy"])
            store.add_edge(PatternEdge(
                edge_id=eid,
                src_vertex_id=copy_vids[0],
                dst_vertex_id=copy_vids[1],
                relation="competing_copy",
                builder=builder_name,
                view_name=view_name,
                split_role="fit",
                evidence_block_ids=(fit_block_id,),
                n_shared=int(len(use_fit_rows)),
                eff_mass_joint=round(fitted["eff_mass"], 6),
                effect_size=round(delta_2copy, 6),
                competing_alternatives=({"alt_id": core_vid, "relation": "single_copy_consensus"}, {"alt_id": "no_connection", "weight": 0.0}),
            ))

        # Fit and register variable-length flanking branches
        core_branches = []
        for side_name, s_info in (("left", left_info), ("right", right_info)):
            for bspec in s_info["branches"]:
                bs, be = float(bspec["start_cm"]), float(bspec["end_cm"])
                b_cols, b_blk, b_mu, b_var, b_rare, b_nb = _extract_window_markers(packed, tv_map, ref_rows, c, bs, be)
                if len(b_cols) < 15:
                    continue
                b_rows = np.array(bspec["fit_rows"][:MAX_FIT_CONTRIB], dtype=np.int64)
                b_dos = unpack_dosage(packed, b_rows, b_cols)
                b_fit = _fit_haplotype_em(b_dos, b_blk, b_nb, b_mu, b_var, b_rare)
                b_md = sha256(b_cols.astype("<i8").tobytes()).hexdigest()
                b_bid = content_id("blk", [view_name, builder_name, "fit_flank", side_name, bspec["tag"], c, bs, be, b_md])
                store.add_block(EvidenceBlock(
                    block_id=b_bid,
                    build="GRCh37",
                    map_id="grch37_1240k_std",
                    chrom=c,
                    start_cm=bs,
                    end_cm=be,
                    n_markers=int(len(b_cols)),
                    marker_digest=b_md,
                    source_release=source_release,
                    source_panel=source_panel,
                    view_name=view_name,
                    split_role="fit",
                    provenance={"parent_core": core_vid, "side": side_name, "reason": bspec["reason"]},
                ))
                b_pd = sha256(np.round(b_fit["p2_h1"], 10).astype("<f8").tobytes()).hexdigest()
                b_cset = content_id("cset", [core_vid, side_name, "flank"])
                b_vid = content_id("vtx", [core_vid, side_name, bspec["tag"], bs, be, b_pd])
                store.add_vertex(PatternVertex(
                    vertex_id=b_vid,
                    version=1,
                    builder=builder_name,
                    kind="branch_extension",
                    view_name=view_name,
                    chrom=c,
                    chroms=(c,),
                    start_cm=bs,
                    end_cm=be,
                    left_boundary_ci=None,
                    right_boundary_ci=None,
                    evidence_block_ids=(b_bid,),
                    competing_set_id=b_cset,
                    copy_resolution="unresolved_pseudohaploid",
                    profile_digest=b_pd,
                    n_fit_carriers=int(len(b_rows)),
                    eff_mass_fit=round(b_fit["eff_mass"], 6),
                    ll_gain=round(b_fit["ll_gain"], 6),
                    parent_versions=(core_vid,),
                    metadata={"side": side_name, "tag": bspec["tag"], "reason": bspec["reason"], "split_delta_ll": round(bspec["split_delta_ll"], 6)},
                ))
                rel = "left_branch" if side_name == "left" else "right_branch"
                store.add_edge(PatternEdge(
                    edge_id=content_id("edg", [core_vid, b_vid, rel]),
                    src_vertex_id=core_vid,
                    dst_vertex_id=b_vid,
                    relation=rel,
                    builder=builder_name,
                    view_name=view_name,
                    split_role="fit",
                    evidence_block_ids=(fit_block_id, b_bid),
                    n_shared=int(len(b_rows)),
                    eff_mass_joint=round(b_fit["eff_mass"], 6),
                    effect_size=round(b_fit["ll_gain"], 6),
                    competing_alternatives=({"alt_id": "unextended", "relation": "no_continuation"},),
                ))
                b_rec = {
                    "vertex_id": b_vid,
                    "parent_core": core_vid,
                    "chrom": c,
                    "side": side_name,
                    "tag": bspec["tag"],
                    "start_cm": bs,
                    "end_cm": be,
                    "e_cols": b_cols,
                    "e_block": b_blk,
                    "mu": b_mu,
                    "var": b_var,
                    "is_rare": b_rare,
                    "n_blocks": b_nb,
                    "c_dos": b_dos,
                    "fitted": b_fit,
                }
                core_branches.append(b_rec)
                branches_info.append(b_rec)

        # Identify true held-out IBD cluster members in discovery & evaluation (overlap >= 50% of core with a fit member)
        fit_set_core = set(cand["fit_rows"])
        true_heldout: dict[str, set[int]] = {"discovery": set(), "evaluation": set()}
        for ra, rb, ivs, ive in all_iv_by_chrom[c]:
            ov = max(0.0, min(ive, e_cm) - max(ivs, s_cm))
            if ov < 0.5 * (e_cm - s_cm):
                continue
            if ra in fit_set_core and rb not in fit_set_core:
                role_b = row_to_meta[rb]["role"]
                if role_b in true_heldout:
                    true_heldout[role_b].add(rb)
            elif rb in fit_set_core and ra not in fit_set_core:
                role_a = row_to_meta[ra]["role"]
                if role_a in true_heldout:
                    true_heldout[role_a].add(ra)

        cores.append({
            "core_index": core_idx,
            "vertex_id": core_vid,
            "comp_set_id": comp_set_id,
            "chrom": c,
            "start_cm": s_cm,
            "end_cm": e_cm,
            "e_cols": e_cols,
            "e_block": e_block,
            "mu": mu,
            "var": var,
            "is_rare": is_rare,
            "n_blocks": n_blocks,
            "use_fit_rows": use_fit_rows,
            "fit_sites": set(fit_sites),
            "fit_nets": set(fit_nets),
            "c_dos": c_dos,
            "fitted": fitted,
            "true_heldout": true_heldout,
            "branches": core_branches,
        })

    # Score discovery (and evaluation if include_evaluation=True) against all cores
    n_cores = len(cores)
    roles_to_score = ("discovery", "evaluation") if include_evaluation else ("discovery",)
    score_mats: dict[str, dict[str, np.ndarray]] = {}
    cov_X: dict[str, np.ndarray] = {}
    for role in roles_to_score:
        n_p = len(role_data[role]["rows"])
        score_mats[role] = {
            "pat_sum": np.zeros((n_p, n_cores), dtype=np.float64),
            "pat_hmm": np.zeros((n_p, n_cores), dtype=np.float64),
            "max_pair": np.zeros((n_p, n_cores), dtype=np.float64),
            "n_obs": np.zeros((n_p, n_cores), dtype=np.int64),
            "true_ibd": np.zeros((n_p, n_cores), dtype=np.int8),
        }
        cov_X[role] = tech_design_matrix(pca_bundle[role]["pcs"], role_data[role]["assay"], pca_bundle[role]["cov"])

    for ci, core in enumerate(cores):
        c = core["chrom"]
        for role in roles_to_score:
            rows_r = role_data[role]["rows"]
            t_dos = unpack_dosage(packed, rows_r, core["e_cols"])
            p_sum, p_hmm, m_pair, n_obs = _score_against_fit(
                core["fitted"], core["c_dos"], t_dos, core["e_block"], core["n_blocks"],
                core["mu"], core["var"], core["is_rare"]
            )
            score_mats[role]["pat_sum"][:, ci] = p_sum
            score_mats[role]["pat_hmm"][:, ci] = p_hmm
            score_mats[role]["max_pair"][:, ci] = m_pair
            score_mats[role]["n_obs"][:, ci] = n_obs
            true_set = core["true_heldout"][role]
            if true_set:
                score_mats[role]["true_ibd"][:, ci] = np.array([1 if int(r) in true_set else 0 for r in rows_r], dtype=np.int8)

            # Register evidence block and incidences in AtlasStore
            md = sha256(core["e_cols"].astype("<i8").tobytes()).hexdigest()
            blk_id = content_id("blk", [view_name, builder_name, role, c, core["start_cm"], core["end_cm"], md])
            store.add_block(EvidenceBlock(
                block_id=blk_id,
                build="GRCh37",
                map_id="grch37_1240k_std",
                chrom=c,
                start_cm=core["start_cm"],
                end_cm=core["end_cm"],
                n_markers=int(len(core["e_cols"])),
                marker_digest=md,
                source_release=source_release,
                source_panel=source_panel,
                view_name=view_name,
                split_role=role,
                provenance={"core_index": core["core_index"]},
            ))
            # Store incidences for true held-out members, high-scoring carriers (pat_hmm >= 0), and explicit unsupported rows for true members
            masters = role_data[role]["masters"]
            gids = role_data[role]["gids"]
            sites = role_data[role]["site"]
            for pi in range(len(rows_r)):
                is_true = int(score_mats[role]["true_ibd"][pi, ci]) == 1
                obs_k = int(n_obs[pi])
                sup = obs_k >= MIN_OBS_CORE
                if not is_true and (not sup or p_hmm[pi] < 0.0):
                    continue
                if is_true:
                    rel_cls = "same_site_non_close" if int(sites[pi]) in core["fit_sites"] else "cross_site_non_close"
                else:
                    rel_cls = "outside_control"
                store.add_incidence(PersonPatternIncidence(
                    person_id=masters[pi],
                    genetic_id=gids[pi],
                    vertex_id=core["vertex_id"],
                    block_id=blk_id,
                    view_name=view_name,
                    split_role=role,
                    posterior_any=round(_sigmoid_scalar(float(p_hmm[pi])), 6) if sup else None,
                    posterior_copy0=None,
                    posterior_copy1=None,
                    posterior_both=None,
                    posterior_neither=None,
                    llr=round(float(p_hmm[pi]), 6) if sup else 0.0,
                    n_obs_markers=obs_k,
                    supported=sup,
                    competing_set_id=core["comp_set_id"],
                    relation_class=rel_cls,
                ))

    # --- Endpoint 1C Discovery: cross-chromosome IBD core co-occurrence ---
    def _screen_cross_ibd(
        disc_hmm: np.ndarray,
        disc_obs: np.ndarray,
        disc_cov: np.ndarray,
        chrom_perms: dict[int, np.ndarray] | None = None,
    ) -> list[dict[str, Any]]:
        n_d = len(disc_cov)
        sup_mat = disc_obs >= MIN_OBS_CORE
        call_mat = (disc_hmm >= CARRIER_HMM_CUTOFF) & sup_mat
        # Optional chromosome-level permutation
        hmm_use = disc_hmm.copy()
        sup_use = sup_mat.copy()
        call_use = call_mat.copy()
        if chrom_perms is not None:
            for ci, core in enumerate(cores):
                perm = chrom_perms[core["chrom"]]
                hmm_use[:, ci] = disc_hmm[perm, ci]
                sup_use[:, ci] = sup_mat[perm, ci]
                call_use[:, ci] = call_mat[perm, ci]

        elig_idx = [ci for ci in range(n_cores) if int(call_use[:, ci].sum()) >= MIN_CROSS_CARRIERS]
        # Pre-fit pc_tech baseline deviance per eligible target core
        base_dev: dict[int, float] = {}
        base_resid: dict[int, np.ndarray] = {}
        for j in elig_idx:
            mask = sup_use[:, j]
            y = call_use[mask, j].astype(np.float64)
            m0 = fit_logistic_ridge(disc_cov[mask], y, lam=1.0)
            base_dev[j] = m0.deviance
            # Residuals for fast initial screening
            p0 = m0.predict(disc_cov[mask])
            r = np.zeros(n_d, dtype=np.float64)
            r[mask] = y - p0
            base_resid[j] = r

        by_pair: dict[tuple[int, int], list[tuple[float, int, int]]] = defaultdict(list)
        for i in elig_idx:
            ci_chr = cores[i]["chrom"]
            x_feat = np.clip(hmm_use[:, i], -10.0, 20.0)
            for j in elig_idx:
                cj_chr = cores[j]["chrom"]
                if ci_chr >= cj_chr:
                    continue
                both = sup_use[:, i] & sup_use[:, j]
                if int(both.sum()) < 40:
                    continue
                joint_c = int((call_use[both, i] & call_use[both, j]).sum())
                if joint_c < 2:
                    continue
                # Quick residual correlation pre-screen
                xr = x_feat[both] - x_feat[both].mean()
                yr = base_resid[j][both]
                denom = math.sqrt(float((xr ** 2).sum()) * float((yr ** 2).sum()))
                if denom <= 1e-12:
                    continue
                z_approx = float((xr * yr).sum() / denom) * math.sqrt(float(both.sum()))
                if z_approx > 1.0:
                    by_pair[(ci_chr, cj_chr)].append((z_approx, i, j))

        proposals: list[dict[str, Any]] = []
        for pair_key in sorted(by_pair):
            ranked = sorted(by_pair[pair_key], key=lambda t: (-t[0], t[1], t[2]))[:40]
            refined: list[dict[str, Any]] = []
            for _, i, j in ranked:
                both = sup_use[:, i] & sup_use[:, j]
                y = call_use[both, j].astype(np.float64)
                if y.sum() < MIN_CROSS_CARRIERS or (len(y) - y.sum()) < MIN_CROSS_CARRIERS:
                    continue
                X_base = disc_cov[both]
                x_u = np.clip(hmm_use[both, i], -10.0, 20.0)[:, None]
                m_base = fit_logistic_ridge(X_base, y, lam=1.0)
                m_full = fit_logistic_ridge(np.hstack([X_base, x_u]), y, lam=1.0)
                dev_gain = float(m_base.deviance - m_full.deviance)
                if dev_gain > 0.0 and float(m_full.beta[-1]) > 0.0:
                    refined.append({
                        "src_idx": i,
                        "dst_idx": j,
                        "src_vid": cores[i]["vertex_id"],
                        "dst_vid": cores[j]["vertex_id"],
                        "src_chrom": cores[i]["chrom"],
                        "dst_chrom": cores[j]["chrom"],
                        "src_start": cores[i]["start_cm"],
                        "dst_start": cores[j]["start_cm"],
                        "disc_n": int(both.sum()),
                        "disc_joint_carriers": int((call_use[both, i] & call_use[both, j]).sum()),
                        "disc_dev_gain": round(dev_gain, 6),
                        "disc_beta": round(float(m_full.beta[-1]), 6),
                    })
            refined.sort(key=lambda r: (-r["disc_dev_gain"], r["src_idx"], r["dst_idx"]))
            proposals.extend(refined[:MAX_CROSS_PER_PAIR])
        return proposals

    disc_proposals = _screen_cross_ibd(score_mats["discovery"]["pat_hmm"], score_mats["discovery"]["n_obs"], cov_X["discovery"])

    # Record discovery cross-chrom edges in store
    for prop in disc_proposals:
        i, j = prop["src_idx"], prop["dst_idx"]
        b_src = content_id("blk", [view_name, builder_name, "discovery", cores[i]["chrom"], cores[i]["start_cm"], cores[i]["end_cm"], sha256(cores[i]["e_cols"].astype("<i8").tobytes()).hexdigest()])
        b_dst = content_id("blk", [view_name, builder_name, "discovery", cores[j]["chrom"], cores[j]["start_cm"], cores[j]["end_cm"], sha256(cores[j]["e_cols"].astype("<i8").tobytes()).hexdigest()])
        store.add_edge(PatternEdge(
            edge_id=content_id("edg", [prop["src_vid"], prop["dst_vid"], "cross_chrom_cooccurrence", "discovery"]),
            src_vertex_id=prop["src_vid"],
            dst_vertex_id=prop["dst_vid"],
            relation="cross_chrom_cooccurrence",
            builder=builder_name,
            view_name=view_name,
            split_role="discovery",
            evidence_block_ids=(b_src, b_dst),
            n_shared=prop["disc_joint_carriers"],
            eff_mass_joint=float(prop["disc_joint_carriers"]),
            effect_size=prop["disc_dev_gain"],
            competing_alternatives=({"alt_id": "no_connection", "baseline": "pc_tech"},),
            metrics={"disc_n": prop["disc_n"], "disc_beta": prop["disc_beta"]},
        ))

    core_inventory = [
        {
            "core_index": c["core_index"],
            "vertex_id": c["vertex_id"],
            "chrom": c["chrom"],
            "start_cm": c["start_cm"],
            "end_cm": c["end_cm"],
            "n_markers": int(len(c["e_cols"])),
            "n_fit": int(len(c["use_fit_rows"])),
            "n_branches": len(c["branches"]),
            "true_disc": len(c["true_heldout"]["discovery"]),
            "true_eval": len(c["true_heldout"]["evaluation"]) if include_evaluation else -1,
        }
        for c in cores
    ]

    result: dict[str, Any] = {
        "core_inventory": core_inventory,
        "two_copy_splits": two_copy_splits_count,
        "n_branches": len(branches_info),
        "cross_proposals": disc_proposals,
    }
    if not include_evaluation:
        return result

    # --- Evaluation Stage (1A, 1B, 1C) ---
    # 1A: Carrier recovery and held-out allele prediction
    eval_carrier_rows: list[dict[str, Any]] = []
    eval_allele_rows: list[dict[str, Any]] = []
    eval_units = np.array(role_data["evaluation"]["units"])
    eval_nets = role_data["evaluation"]["net"]
    eval_sites = role_data["evaluation"]["site"]

    for ci, core in enumerate(cores):
        sup_e = score_mats["evaluation"]["n_obs"][:, ci] >= MIN_OBS_CORE
        y_e = score_mats["evaluation"]["true_ibd"][:, ci].astype(bool)
        pos_e = sup_e & y_e
        if int(pos_e.sum()) == 0:
            continue
        # Score against all supported non-cluster evaluation controls
        neg_all = sup_e & (~y_e)
        net_mask = np.isin(eval_nets, list(core["fit_nets"]))
        neg_net = neg_all & net_mask
        use_e = pos_e | neg_all
        y_sub = y_e[use_e].astype(np.float64)

        # Fit PC+tech classifier on discovery (or if discovery has <2 positives, fit PC projection norm)
        sup_d = score_mats["discovery"]["n_obs"][:, ci] >= MIN_OBS_CORE
        y_d = score_mats["discovery"]["true_ibd"][:, ci].astype(np.float64)
        if int((y_d[sup_d] > 0.5).sum()) >= 2:
            m_pc = fit_logistic_ridge(cov_X["discovery"][sup_d], y_d[sup_d], lam=1.0)
            s_pc = m_pc.predict(cov_X["evaluation"][use_e])
        else:
            # Nearest-centroid ancestry score using fit contributors' chr1-19 PCs
            fit_pos = [row_to_meta[int(r)]["pos"] for r in core["use_fit_rows"]]
            centroid = pca_bundle["fit"]["pcs"][fit_pos].mean(axis=0)
            s_pc = -np.linalg.norm(pca_bundle["evaluation"]["pcs"][use_e] - centroid[None, :], axis=1)

        s_hmm = score_mats["evaluation"]["pat_hmm"][use_e, ci]
        s_sum = score_mats["evaluation"]["pat_sum"][use_e, ci]
        s_mp = score_mats["evaluation"]["max_pair"][use_e, ci]

        auc_pc = auc_score(y_sub > 0.5, s_pc)
        auc_hmm = auc_score(y_sub > 0.5, s_hmm)
        auc_sum = auc_score(y_sub > 0.5, s_sum)
        auc_mp = auc_score(y_sub > 0.5, s_mp)

        # Same-network control AUC if >= 10 same-network controls
        if int(neg_net.sum()) >= 10:
            use_n = pos_e | neg_net
            yn = y_e[use_n].astype(np.float64)
            auc_hmm_net = auc_score(yn > 0.5, score_mats["evaluation"]["pat_hmm"][use_n, ci])
            auc_mp_net = auc_score(yn > 0.5, score_mats["evaluation"]["max_pair"][use_n, ci])
            if int((y_d[sup_d] > 0.5).sum()) >= 2:
                s_pc_n = m_pc.predict(cov_X["evaluation"][use_n])
            else:
                s_pc_n = -np.linalg.norm(pca_bundle["evaluation"]["pcs"][use_n] - centroid[None, :], axis=1)
            auc_pc_net = auc_score(yn > 0.5, s_pc_n)
        else:
            auc_hmm_net = float("nan")
            auc_mp_net = float("nan")
            auc_pc_net = float("nan")

        n_cross_site = int(sum(1 for idx_i in np.flatnonzero(pos_e) if int(eval_sites[idx_i]) not in core["fit_sites"]))
        eval_carrier_rows.append({
            "core_index": core["core_index"],
            "vertex_id": core["vertex_id"],
            "chrom": core["chrom"],
            "start_cm": core["start_cm"],
            "end_cm": core["end_cm"],
            "n_eval_pos": int(pos_e.sum()),
            "n_eval_cross_site": n_cross_site,
            "n_eval_neg": int(neg_all.sum()),
            "auc_pc": round(auc_pc, 6),
            "auc_max_pair": round(auc_mp, 6),
            "auc_pattern_sum": round(auc_sum, 6),
            "auc_pattern_hmm": round(auc_hmm, 6),
            "auc_pc_net": round(auc_pc_net, 6) if math.isfinite(auc_pc_net) else ".",
            "auc_max_pair_net": round(auc_mp_net, 6) if math.isfinite(auc_mp_net) else ".",
            "auc_pattern_hmm_net": round(auc_hmm_net, 6) if math.isfinite(auc_hmm_net) else ".",
        })

        # Held-out observed-allele Brier loss on held-out evaluation cluster members
        pos_rows = eval_rows[pos_e]
        t_pos = unpack_dosage(packed, pos_rows, core["e_cols"])
        p_ref = np.clip(core["mu"], 1e-6, 1.0 - 1e-6)
        p_core = np.clip(core["fitted"]["p2_h1"], 1e-6, 1.0 - 1e-6)

        # Fit PC-adjusted per-marker allele frequency on discovery rows (fast OLS/ridge clipped to [0.01, 0.99])
        disc_dos = unpack_dosage(packed, disc_rows, core["e_cols"])
        Xd = cov_X["discovery"]
        Xe = cov_X["evaluation"][pos_e]
        Xd1 = np.column_stack([np.ones(len(Xd)), Xd])
        Xe1 = np.column_stack([np.ones(len(Xe)), Xe])
        p_pc_mat = np.repeat(p_ref[None, :], len(pos_rows), axis=0)
        obs_d = (disc_dos == 0) | (disc_dos == 2)
        y_d_mat = (disc_dos == 2).astype(np.float64)
        pen = np.diag(np.r_[1e-6, np.full(Xd.shape[1], 10.0)])
        for m in range(len(core["e_cols"])):
            om = obs_d[:, m]
            if int(om.sum()) >= 30:
                Xm = Xd1[om]
                beta = np.linalg.solve(Xm.T @ Xm + pen, Xm.T @ y_d_mat[om, m])
                p_pc_mat[:, m] = np.clip(Xe1 @ beta, 0.01, 0.99)

        # Best single fit contributor predictive probability per held-out individual
        ct_m = pair_llr_matrix(core["c_dos"], t_pos, core["mu"], core["var"], ERROR)
        ct_b = block_reduce(ct_m, core["e_block"], core["n_blocks"], is_rare=core["is_rare"]).sum(axis=-1)
        best_c = np.argmax(ct_b, axis=0)
        e_rate = ERROR
        s1 = 1.0 - 2.0 * e_rate
        p_mp_mat = np.repeat(p_ref[None, :], len(pos_rows), axis=0)
        for pi_i in range(len(pos_rows)):
            cd = core["c_dos"][best_c[pi_i]]
            # Predictive draw prob given 1 shared copy and single contributor draw (0 or 2)
            # P(alt | c=2, IBD=1) = e + s1*(0.25 + 0.75*p); P(alt | c=0, IBD=1) = e + s1*(0.75*p)
            p_c2 = np.clip(e_rate + s1 * (0.25 + 0.75 * p_ref), 1e-6, 1.0 - 1e-6)
            p_c0 = np.clip(e_rate + s1 * (0.75 * p_ref), 1e-6, 1.0 - 1e-6)
            p_mp_mat[pi_i] = np.where(cd == 2, p_c2, np.where(cd == 0, p_c0, p_ref))

        obs_t = (t_pos == 0) | (t_pos == 2)
        yt = (t_pos == 2).astype(np.float64)
        n_calls = int(obs_t.sum())
        if n_calls > 0:
            b_ref = float(((yt - p_ref[None, :]) ** 2)[obs_t].mean())
            b_pc = float(((yt - p_pc_mat) ** 2)[obs_t].mean())
            b_mp = float(((yt - p_mp_mat) ** 2)[obs_t].mean())
            b_core = float(((yt - p_core[None, :]) ** 2)[obs_t].mean())
            eval_allele_rows.append({
                "core_index": core["core_index"],
                "vertex_id": core["vertex_id"],
                "n_eval_pos": int(pos_e.sum()),
                "n_marker_calls": n_calls,
                "brier_ref": round(b_ref, 6),
                "brier_pc": round(b_pc, 6),
                "brier_max_pair": round(b_mp, 6),
                "brier_atlas_core": round(b_core, 6),
                "gain_vs_ref": round(b_ref - b_core, 6),
                "gain_vs_pc": round(b_pc - b_core, 6),
                "gain_vs_max_pair": round(b_mp - b_core, 6),
            })

    # 1B: Flanking branch continuation on evaluation
    eval_flank_rows: list[dict[str, Any]] = []
    core_vid_to_idx = {c["vertex_id"]: idx for idx, c in enumerate(cores)}
    for b_rec in branches_info:
        ci = core_vid_to_idx[b_rec["parent_core"]]
        # Score discovery & evaluation on this branch
        d_dos = unpack_dosage(packed, disc_rows, b_rec["e_cols"])
        e_dos = unpack_dosage(packed, eval_rows, b_rec["e_cols"])
        d_sum, _, _, d_obs = _score_against_fit(
            b_rec["fitted"], b_rec["c_dos"], d_dos, b_rec["e_block"], b_rec["n_blocks"],
            b_rec["mu"], b_rec["var"], b_rec["is_rare"]
        )
        e_sum, _, _, e_obs = _score_against_fit(
            b_rec["fitted"], b_rec["c_dos"], e_dos, b_rec["e_block"], b_rec["n_blocks"],
            b_rec["mu"], b_rec["var"], b_rec["is_rare"]
        )
        sup_d = (score_mats["discovery"]["n_obs"][:, ci] >= MIN_OBS_CORE) & (d_obs >= 10)
        sup_e = (score_mats["evaluation"]["n_obs"][:, ci] >= MIN_OBS_CORE) & (e_obs >= 10)
        yd = (d_sum[sup_d] >= 1.5).astype(np.float64)
        ye = (e_sum[sup_e] >= 1.5).astype(np.float64)
        if yd.sum() < 5 or (len(yd) - yd.sum()) < 5 or ye.sum() < 3 or (len(ye) - ye.sum()) < 3:
            continue
        xd_core = np.clip(score_mats["discovery"]["pat_sum"][sup_d, ci], -10.0, 20.0)[:, None]
        xe_core = np.clip(score_mats["evaluation"]["pat_sum"][sup_e, ci], -10.0, 20.0)[:, None]
        m_pool = fit_logistic_ridge(np.zeros((len(yd), 0)), yd, lam=1.0)
        m_pc = fit_logistic_ridge(cov_X["discovery"][sup_d], yd, lam=1.0)
        m_full = fit_logistic_ridge(np.hstack([cov_X["discovery"][sup_d], xd_core]), yd, lam=1.0)
        b_pool = expected_binary_brier(ye, m_pool.predict(np.zeros((len(ye), 0))))
        b_pc = expected_binary_brier(ye, m_pc.predict(cov_X["evaluation"][sup_e]))
        b_full = expected_binary_brier(ye, m_full.predict(np.hstack([cov_X["evaluation"][sup_e], xe_core])))
        eval_flank_rows.append({
            "branch_vid": b_rec["vertex_id"],
            "parent_core": b_rec["parent_core"],
            "chrom": b_rec["chrom"],
            "side": b_rec["side"],
            "start_cm": b_rec["start_cm"],
            "end_cm": b_rec["end_cm"],
            "n_eval": int(sup_e.sum()),
            "eval_pos": int(ye.sum()),
            "brier_pooled": round(b_pool, 6),
            "brier_pc": round(b_pc, 6),
            "brier_pc_core": round(b_full, 6),
            "gain_vs_pooled": round(b_pool - b_full, 6),
            "gain_vs_pc": round(b_pc - b_full, 6),
        })

    # 1C: Cross-chromosome IBD co-occurrence evaluation + 199 PC-stratified permutations
    use_proposals = frozen_cross if frozen_cross is not None else disc_proposals

    def _eval_cross_proposals(
        props: list[dict[str, Any]],
        disc_hmm: np.ndarray,
        disc_obs: np.ndarray,
        eval_hmm: np.ndarray,
        eval_obs: np.ndarray,
        eval_true: np.ndarray,
        disc_perms: dict[int, np.ndarray] | None = None,
        eval_perms: dict[int, np.ndarray] | None = None,
    ) -> list[dict[str, Any]]:
        out_rows = []
        for prop in props:
            i, j = int(prop["src_idx"]), int(prop["dst_idx"])
            ci_chr, cj_chr = cores[i]["chrom"], cores[j]["chrom"]
            dh_i = disc_hmm[disc_perms[ci_chr], i] if disc_perms else disc_hmm[:, i]
            do_i = disc_obs[disc_perms[ci_chr], i] if disc_perms else disc_obs[:, i]
            dh_j = disc_hmm[disc_perms[cj_chr], j] if disc_perms else disc_hmm[:, j]
            do_j = disc_obs[disc_perms[cj_chr], j] if disc_perms else disc_obs[:, j]

            eh_i = eval_hmm[eval_perms[ci_chr], i] if eval_perms else eval_hmm[:, i]
            eo_i = eval_obs[eval_perms[ci_chr], i] if eval_perms else eval_obs[:, i]
            eh_j = eval_hmm[eval_perms[cj_chr], j] if eval_perms else eval_hmm[:, j]
            eo_j = eval_obs[eval_perms[cj_chr], j] if eval_perms else eval_obs[:, j]
            et_j = eval_true[eval_perms[cj_chr], j] if eval_perms else eval_true[:, j]

            sup_d = (do_i >= MIN_OBS_CORE) & (do_j >= MIN_OBS_CORE)
            sup_e = (eo_i >= MIN_OBS_CORE) & (eo_j >= MIN_OBS_CORE)
            yd = (dh_j[sup_d] >= CARRIER_HMM_CUTOFF).astype(np.float64)
            ye = (eh_j[sup_e] >= CARRIER_HMM_CUTOFF).astype(np.float64)
            if yd.sum() < 4 or (len(yd) - yd.sum()) < 4 or ye.sum() < 2 or (len(ye) - ye.sum()) < 2:
                continue
            xu_d = np.clip(dh_i[sup_d], -10.0, 20.0)[:, None]
            xu_e = np.clip(eh_i[sup_e], -10.0, 20.0)[:, None]
            m_pool = fit_logistic_ridge(np.zeros((len(yd), 0)), yd, lam=1.0)
            m_pc = fit_logistic_ridge(cov_X["discovery"][sup_d], yd, lam=1.0)
            m_pat = fit_logistic_ridge(np.hstack([cov_X["discovery"][sup_d], xu_d]), yd, lam=1.0)
            p_pool = m_pool.predict(np.zeros((len(ye), 0)))
            p_pc = m_pc.predict(cov_X["evaluation"][sup_e])
            p_pat = m_pat.predict(np.hstack([cov_X["evaluation"][sup_e], xu_e]))
            b_pool = expected_binary_brier(ye, p_pool)
            b_pc = expected_binary_brier(ye, p_pc)
            b_pat = expected_binary_brier(ye, p_pat)

            # Pairwise-IBD comparator: whether evaluation person already has a direct regional_intervals link to dst core
            ibd_d = score_mats["discovery"]["true_ibd"][sup_d, j].astype(np.float64)[:, None]
            ibd_e = et_j[sup_e].astype(np.float64)[:, None]
            m_pair = fit_logistic_ridge(np.hstack([cov_X["discovery"][sup_d], ibd_d]), yd, lam=1.0)
            m_pair_pat = fit_logistic_ridge(np.hstack([cov_X["discovery"][sup_d], ibd_d, xu_d]), yd, lam=1.0)
            b_pair = expected_binary_brier(ye, m_pair.predict(np.hstack([cov_X["evaluation"][sup_e], ibd_e])))
            b_pair_pat = expected_binary_brier(ye, m_pair_pat.predict(np.hstack([cov_X["evaluation"][sup_e], ibd_e, xu_e])))

            gain_pc = b_pc - b_pat
            gain_pair = b_pair - b_pair_pat
            # Joint eval statistic: min(disc_dev_gain, eval_gain_z) — using standardized eval Brier gain
            loss_diff = (ye * (1.0 - p_pc) ** 2 + (1.0 - ye) * p_pc ** 2) - (ye * (1.0 - p_pat) ** 2 + (1.0 - ye) * p_pat ** 2)
            se = float(loss_diff.std() / math.sqrt(max(1, len(loss_diff))))
            z_eval = float(loss_diff.mean() / se) if se > 1e-12 else 0.0
            ci_pt, ci_lo, ci_hi = clustered_bootstrap_gain_ci(ye, p_pc, p_pat, eval_units[sup_e], n_boot=300, seed=94006 + i * 31 + j)

            out_rows.append({
                "src_vid": prop["src_vid"],
                "dst_vid": prop["dst_vid"],
                "src_chrom": ci_chr,
                "dst_chrom": cj_chr,
                "src_start": prop["src_start"],
                "dst_start": prop["dst_start"],
                "eval_n": int(sup_e.sum()),
                "eval_joint_carriers": int(((eh_i[sup_e] >= CARRIER_HMM_CUTOFF) & (eh_j[sup_e] >= CARRIER_HMM_CUTOFF)).sum()),
                "disc_dev_gain": prop["disc_dev_gain"],
                "brier_pooled": round(b_pool, 6),
                "brier_pc": round(b_pc, 6),
                "brier_pc_pat": round(b_pat, 6),
                "gain_vs_pooled": round(b_pool - b_pat, 6),
                "gain_vs_pc": round(gain_pc, 6),
                "gain_vs_pc_ci_lo": round(ci_lo, 6),
                "gain_vs_pc_ci_hi": round(ci_hi, 6),
                "gain_vs_pc_ibd": round(gain_pair, 6),
                "eval_z_pc": round(z_eval, 6),
                "stat": round(max(0.0, z_eval) if gain_pc > 0 else 0.0, 6),
            })
        return out_rows

    eval_cross_rows = _eval_cross_proposals(
        use_proposals,
        score_mats["discovery"]["pat_hmm"],
        score_mats["discovery"]["n_obs"],
        score_mats["evaluation"]["pat_hmm"],
        score_mats["evaluation"]["n_obs"],
        score_mats["evaluation"]["true_ibd"],
    )

    # 199 PC-stratified permutations for Endpoint 1C
    disc_strata, disc_exch = build_pc_strata(pca_bundle["discovery"]["pcs"], role_data["discovery"]["assay"], pca_bundle["discovery"]["cov"])
    eval_strata, eval_exch = build_pc_strata(pca_bundle["evaluation"]["pcs"], role_data["evaluation"]["assay"], pca_bundle["evaluation"]["cov"])
    perm_max_stats = np.zeros(n_permutations, dtype=np.float64)
    if len(cores) >= 2 and n_permutations > 0:
        def _run_perm_rep(rep: int) -> float:
            rng = np.random.default_rng([SEED_PERM, 1, rep])
            d_perms = {c: permute_within_strata(rng, disc_strata) for c in PILOT_CHROMS}
            e_perms = {c: permute_within_strata(rng, eval_strata) for c in PILOT_CHROMS}
            p_props = _screen_cross_ibd(score_mats["discovery"]["pat_hmm"], score_mats["discovery"]["n_obs"], cov_X["discovery"], chrom_perms=d_perms)
            if p_props:
                p_eval = _eval_cross_proposals(
                    p_props,
                    score_mats["discovery"]["pat_hmm"],
                    score_mats["discovery"]["n_obs"],
                    score_mats["evaluation"]["pat_hmm"],
                    score_mats["evaluation"]["n_obs"],
                    score_mats["evaluation"]["true_ibd"],
                    disc_perms=d_perms,
                    eval_perms=e_perms,
                )
                if p_eval:
                    return max(float(r["stat"]) for r in p_eval)
            return 0.0

        if workers > 1:
            global _IBD_PERM_FN
            _IBD_PERM_FN = _run_perm_rep
            with mp.get_context("fork").Pool(workers) as pool:
                vals = pool.map(_ibd_perm_worker, range(n_permutations))
            perm_max_stats[:] = vals
        else:
            for rep in range(n_permutations):
                perm_max_stats[rep] = _run_perm_rep(rep)

    for row in eval_cross_rows:
        obs_s = float(row["stat"])
        p_max = float((1 + int((perm_max_stats >= obs_s).sum())) / (1 + n_permutations)) if n_permutations > 0 else 1.0
        row["p_max_pc_perm"] = round(p_max, 6)
        row["pass_1c"] = int(row["gain_vs_pc"] > 0.0 and p_max <= 0.05)

        # Record evaluation cross-chrom edge in AtlasStore
        i = core_vid_to_idx[row["src_vid"]]
        j = core_vid_to_idx[row["dst_vid"]]
        b_src = content_id("blk", [view_name, builder_name, "evaluation", cores[i]["chrom"], cores[i]["start_cm"], cores[i]["end_cm"], sha256(cores[i]["e_cols"].astype("<i8").tobytes()).hexdigest()])
        b_dst = content_id("blk", [view_name, builder_name, "evaluation", cores[j]["chrom"], cores[j]["start_cm"], cores[j]["end_cm"], sha256(cores[j]["e_cols"].astype("<i8").tobytes()).hexdigest()])
        store.add_edge(PatternEdge(
            edge_id=content_id("edg", [row["src_vid"], row["dst_vid"], "cross_chrom_cooccurrence", "evaluation"]),
            src_vertex_id=row["src_vid"],
            dst_vertex_id=row["dst_vid"],
            relation="cross_chrom_cooccurrence",
            builder=builder_name,
            view_name=view_name,
            split_role="evaluation",
            evidence_block_ids=(b_src, b_dst),
            n_shared=row["eval_joint_carriers"],
            eff_mass_joint=float(row["eval_joint_carriers"]),
            effect_size=row["gain_vs_pc"],
            competing_alternatives=({"alt_id": "no_connection", "p_max_pc_perm": row["p_max_pc_perm"]},),
            metrics={
                "gain_vs_pooled": row["gain_vs_pooled"],
                "gain_vs_pc": row["gain_vs_pc"],
                "gain_vs_pc_ibd": row["gain_vs_pc_ibd"],
                "p_max_pc_perm": row["p_max_pc_perm"],
            },
        ))

    result.update({
        "eval_carriers": eval_carrier_rows,
        "eval_alleles": eval_allele_rows,
        "eval_flanks": eval_flank_rows,
        "eval_cross": eval_cross_rows,
        "perm_summary": {
            "builder": builder_name,
            "permutations": n_permutations,
            "disc_n": len(disc_strata),
            "disc_exchangeable": disc_exch,
            "eval_n": len(eval_strata),
            "eval_exchangeable": eval_exch,
            "perm_max_median": round(float(np.median(perm_max_stats)), 6) if len(perm_max_stats) else 0.0,
            "perm_max_p95": round(float(np.quantile(perm_max_stats, 0.95)), 6) if len(perm_max_stats) else 0.0,
        },
    })
    return result
