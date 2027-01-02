"""Geography-free discovery and evaluation of autosomal lineage cores and branched families.

Implements the pre-registered models in `audits/MINI_Y_FAMILIES_DESIGN.md`:
- Exact Tarone (1990) discrete FWER pre-filter with step-down Holm adjustment.
- Deterministic site-and-component-isolated balanced 50/50 splitting.
- Route 1: compact mixed-polarity microhaplotypes and cores (signed 2x2 LD excess,
  top-k non-redundant triples per focal marker, full 3..m sub-core retention).
- Route 2: wider rare/moderate collective cores (MAF < 10%, 1 cM, top-k triples).
- Route 3: direct K=1 vs K=2 two-copy EM branched-family discovery on dual 0.9 cM grids.
- Route 4: asymmetric containment extension search around cores and templates.
- Continuous two-copy out-of-sample log-likelihood evaluation against LOCO-PC/assay/
  coverage baselines (M0) and single-marker predictors (M_single), paired with exact
  stratified conditional tails and site-cluster bootstrap intervals.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
import math
from typing import Any, Sequence

import numpy as np

from .linked_cores import conditional, holm, two_copy
from .markers import marker_pair_counts, prescreen_visible_components, tile_intervals_dual_grid
from .recognition import (
    TwoCopyModel,
    error_adjusted,
    fit_hidden_profiles_two_copy,
    fit_two_copy_em,
    two_copy_hidden_probs,
    two_copy_posterior,
)
from .sampling import deterministic_seed
from .short_ld import ERROR_RATE

_EPS = 1e-6


# ---------------------------------------------------------------------------
# Tarone exact discrete FWER + balanced site-isolated 50/50 split
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class TaroneResult:
    """Exact Tarone (1990) discrete FWER adjustment over attainable hypotheses."""

    k_star: int
    n_testable: int
    floor_cutoff: float
    testable: np.ndarray      # bool mask (N,)
    adjusted: np.ndarray      # float64 Holm-adjusted p-values (N,), 1.0 if untestable
    passed: np.ndarray        # bool mask (N,)


def tarone_holm(
    floors: Sequence[float] | np.ndarray,
    p_values: Sequence[float] | np.ndarray,
    alpha: float,
) -> TaroneResult:
    """Apply Tarone's marginal-only attainability filter followed by step-down Holm.

    `floors[i]` must depend strictly on stratum margins (never on observed hits).
    Under conditional exchangeability, FWER across all N hypotheses is <= alpha.
    """
    fl = np.asarray(floors, dtype=np.float64)
    pv = np.asarray(p_values, dtype=np.float64)
    if fl.shape != pv.shape or fl.ndim != 1:
        raise ValueError("floors and p_values must be 1D arrays of equal length")
    if not (0.0 < alpha <= 1.0):
        raise ValueError("alpha must lie in (0, 1]")
    n = len(fl)
    if n == 0:
        empty_b = np.zeros(0, dtype=bool)
        return TaroneResult(0, 0, alpha, empty_b, np.zeros(0, dtype=np.float64), empty_b)
    if np.any(~np.isfinite(fl)) or np.any((fl < 0.0) | (fl > 1.0)):
        raise ValueError("Invalid attainable floor values")
    if np.any(~np.isfinite(pv)) or np.any((pv < 0.0) | (pv > 1.0)):
        raise ValueError("Invalid p-values")

    sf = np.sort(fl)
    lo, hi = 1, n
    while lo < hi:
        mid = (lo + hi) // 2
        count = int(np.searchsorted(sf, alpha / mid, side="right"))
        if count <= mid:
            hi = mid
        else:
            lo = mid + 1
    k_star = lo
    cutoff = alpha / k_star
    testable = fl <= cutoff
    idx = np.flatnonzero(testable)
    adjusted = np.ones(n, dtype=np.float64)
    if len(idx):
        adj_sub = holm(pv[idx].tolist())
        adjusted[idx] = np.asarray(adj_sub, dtype=np.float64)
    passed = testable & (adjusted <= alpha)
    return TaroneResult(k_star, int(len(idx)), cutoff, testable, adjusted, passed)


def balanced_site_split(
    sites: Sequence[Any],
    assays: Sequence[Any],
    date_bins: Sequence[int],
    *,
    seed_key: str = "mini-y-families-split",
) -> np.ndarray:
    """Partition components into two site-isolated halves A and B balanced on size/assay/era."""
    n = len(sites)
    if len(assays) != n or len(date_bins) != n:
        raise ValueError("sites, assays, and date_bins must share length")
    if n == 0:
        return np.zeros(0, dtype=bool)

    assay_vals = sorted(set(assays))
    assay_ix = {v: i for i, v in enumerate(assay_vals)}
    bin_vals = sorted(set(int(b) for b in date_bins))
    bin_ix = {v: i for i, v in enumerate(bin_vals)}
    dim = 1 + len(assay_vals) + len(bin_vals)

    groups: dict[Any, list[int]] = defaultdict(list)
    for i, s in enumerate(sites):
        groups[s].append(i)

    def _tie_key(site_key: Any) -> tuple[int, str]:
        h = sha256(f"{seed_key}|{site_key}".encode()).hexdigest()
        return (-len(groups[site_key]), h)

    ordered_sites = sorted(groups, key=_tie_key)
    diff = np.zeros(dim, dtype=np.float64)
    weights = np.ones(dim, dtype=np.float64)
    weights[0] = 4.0  # prioritize total component count parity

    half_a = np.zeros(n, dtype=bool)
    for s in ordered_sites:
        members = groups[s]
        vec = np.zeros(dim, dtype=np.float64)
        vec[0] = float(len(members))
        for i in members:
            vec[1 + assay_ix[assays[i]]] += 1.0
            vec[1 + len(assay_vals) + bin_ix[int(date_bins[i])]] += 1.0
        cost_a = float(np.sum(weights * (diff + vec) ** 2))
        cost_b = float(np.sum(weights * (diff - vec) ** 2))
        if cost_a <= cost_b:
            half_a[members] = True
            diff += vec
        else:
            diff -= vec
    return half_a


# ---------------------------------------------------------------------------
# Signed 2x2 pair moments and Routes 1 & 2 (non-evicting collective search)
# ---------------------------------------------------------------------------

def signed_band_moments(
    draws: np.ndarray,
    cm: np.ndarray,
    width: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact 2x2 marginal counts and signed excess within `width` cM.

    `draws`: (M, N) int8 in {-1, 0, 1}. Returns `(n_ab, n1_a, n1_b, x11, stop)`
    where row `i`, offset `j - i` gives pair `(i, j)` with `j > i`.
    For any allele state pair `(s_a, s_b) in {0,1}^2`:
      X(s_a, s_b) = +x11 if s_a == s_b else -x11
      E(s_a, s_b) = (n1_a if s_a else n_ab - n1_a) * (n1_b if s_b else n_ab - n1_b) / max(1, n_ab)
    """
    m = len(cm)
    if m == 0:
        z = np.zeros((0, 0), dtype=np.float64)
        return z, z, z, z, np.zeros(0, dtype=np.int64)
    stop = np.searchsorted(cm, cm + width + 1e-10, side="right")
    band = int(np.max(stop - np.arange(m)))
    n_ab = np.zeros((m, band), dtype=np.float64)
    n1_a = np.zeros((m, band), dtype=np.float64)
    n1_b = np.zeros((m, band), dtype=np.float64)
    x11 = np.zeros((m, band), dtype=np.float64)

    for lo in range(0, m, 64):
        mid = min(m, lo + 64)
        end = int(stop[mid - 1])
        a = draws[lo:mid]
        b = draws[lo:end]
        xa = (a == 1).astype(np.float32)
        yb = (b == 1).astype(np.float32)
        ma = (a >= 0).astype(np.float32)
        mb = (b >= 0).astype(np.float32)
        nab = (ma @ mb.T).astype(np.float64)
        c1a = (xa @ mb.T).astype(np.float64)
        c1b = (ma @ yb.T).astype(np.float64)
        c11 = (xa @ yb.T).astype(np.float64)
        e11 = c1a * c1b / np.maximum(1.0, nab)
        diff11 = c11 - e11

        ii, jj = np.triu_indices(mid - lo, k=1, m=end - lo)
        use = (jj - ii) < band
        ii, jj = ii[use], jj[use]
        row = ii + lo
        off = jj - ii
        n_ab[row, off] = nab[ii, jj]
        n1_a[row, off] = c1a[ii, jj]
        n1_b[row, off] = c1b[ii, jj]
        x11[row, off] = diff11[ii, jj]
    return n_ab, n1_a, n1_b, x11, stop


def _push_top_k(
    store: dict[Any, list[tuple[float, tuple[int, ...], tuple[int, ...]]]],
    tag: Any,
    score: float,
    code: tuple[int, ...],
    states: tuple[int, ...],
    top_k: int,
) -> None:
    """Maintain top-k distinct (code, states) candidates per tag deterministically."""
    bucket = store.setdefault(tag, [])
    for idx, (_, old_c, old_s) in enumerate(bucket):
        if old_c == code and old_s == states:
            if score > bucket[idx][0]:
                bucket[idx] = (score, code, states)
                bucket.sort(key=lambda t: (-t[0], t[1], t[2]))
            return
    if len(bucket) < top_k or score > bucket[-1][0] or (
        score == bucket[-1][0] and (code, states) < (bucket[-1][1], bucket[-1][2])
    ):
        bucket.append((score, code, states))
        bucket.sort(key=lambda t: (-t[0], t[1], t[2]))
        if len(bucket) > top_k:
            bucket.pop()


def _signed_pair_stats(
    n_ab: np.ndarray,
    n1_a: np.ndarray,
    n1_b: np.ndarray,
    x11: np.ndarray,
    i: np.ndarray | int,
    j: np.ndarray | int,
    si: int,
    sj: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Return exact `(Var, X)` for ordered pair `i < j` at binary states `(si, sj)`.

    In a 2x2 contingency table, the exact hypergeometric variance is identical across
    all four cells and approaches `E(1,1)` in the rare-allele limit without inflating
    the denominator when `si == 0` or `sj == 0`.
    """
    off = j - i
    nab = n_ab[i, off]
    c1a = n1_a[i, off]
    c1b = n1_b[i, off]
    c0a = np.maximum(0.0, nab - c1a)
    c0b = np.maximum(0.0, nab - c1b)
    var = (c1a * c0a * c1b * c0b) / (np.maximum(1.0, nab) ** 2 * np.maximum(1.0, nab - 1.0))
    x = x11[i, off] if si == sj else -x11[i, off]
    return var, x


def _group_signed_score(
    n_ab: np.ndarray,
    n1_a: np.ndarray,
    n1_b: np.ndarray,
    x11: np.ndarray,
    indices: Sequence[int],
    states: Sequence[int],
) -> tuple[float, float]:
    """Weakest-member collective score and total pair excess for an arbitrary state tuple."""
    m = len(indices)
    e_sum = np.zeros(m, dtype=np.float64)
    x_sum = np.zeros(m, dtype=np.float64)
    total_x = 0.0
    for u in range(m):
        iu, su = indices[u], states[u]
        for v in range(u + 1, m):
            iv, sv = indices[v], states[v]
            if iu < iv:
                e_uv, x_uv = _signed_pair_stats(n_ab, n1_a, n1_b, x11, iu, iv, su, sv)
            else:
                e_uv, x_uv = _signed_pair_stats(n_ab, n1_a, n1_b, x11, iv, iu, sv, su)
            ev, xv = float(e_uv), float(x_uv)
            e_sum[u] += ev
            e_sum[v] += ev
            x_sum[u] += xv
            x_sum[v] += xv
            total_x += xv
    weakest = float(np.min(x_sum / np.sqrt(1.0 + e_sum)))
    return weakest, total_x


def nominate_compact_mixed(
    draws: np.ndarray,
    cm: np.ndarray,
    bp: np.ndarray,
    maf: np.ndarray,
    *,
    width: float = 0.25,
    short_width: float = 0.05,
    top_k: int = 3,
    common_top_k: int = 2,
    max_size: int = 8,
    common_max_size: int = 5,
    common_maf_cut: float = 0.10,
    max_joint_exp: float = 0.10,
    min_score: float = 2.0,
    min_triple_excess: float = 6.0,
    min_group_excess: float = 12.0,
) -> tuple[dict[tuple[tuple[int, ...], tuple[int, ...]], float], Counter]:
    """Route 1: compact mixed-polarity microhaplotypes & cores (`<= 0.25 cM`, `MAF < 25%`).

    Retains top-`k` non-redundant triples per `(focal, span)` and all qualifying
    intermediate `3..m` sub-cores along greedy expansions.
    """
    counts: Counter = Counter()
    m = len(cm)
    if m < 3:
        return {}, counts
    if np.any(np.diff(cm) < 0) or np.any(np.diff(bp) < 0):
        raise ValueError("Markers must be sorted in map and base-pair order")

    n_ab, n1_a, n1_b, x11, stop = signed_band_moments(draws, cm, width)
    best: dict[Any, list[tuple[float, tuple[int, ...], tuple[int, ...]]]] = {}
    polarities = ((1, 1, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 0, 0), (0, 1, 0), (0, 0, 1))

    tri_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for a, end in enumerate(stop):
        span_n = int(end - a - 1)
        if span_n < 2:
            continue
        if span_n not in tri_cache:
            ti, tj = np.triu_indices(span_n, k=1)
            tri_cache[span_n] = (ti + 1, tj + 1)
        db, dc = tri_cache[span_n]
        b, c = a + db, a + dc
        valid = (bp[a] != bp[b]) & (bp[b] != bp[c])
        if not valid.any():
            continue
        b, c = b[valid], c[valid]
        counts["route1_triples_scanned"] += len(b)

        # Fast vectorized pre-screen: impossible for any polarity to hit min_triple_excess
        ab_abs = np.abs(x11[a, b - a])
        ac_abs = np.abs(x11[a, c - a])
        bc_abs = np.abs(x11[b, c - b])
        cand_mask = (ab_abs + ac_abs + bc_abs) >= min_triple_excess
        if not cand_mask.any():
            continue
        b, c = b[cand_mask], c[cand_mask]
        a_arr = np.full_like(b, a)

        for sa, sb, sc in polarities:
            pa = maf[a] if sa == 1 else (1.0 - maf[a])
            pb = maf[b] if sb == 1 else (1.0 - maf[b])
            pc = maf[c] if sc == 1 else (1.0 - maf[c])
            prod_ok = (pa * pb * pc) <= max_joint_exp
            if sa + sb + sc == 1:
                rare_ok = (maf[a] < 0.05) if sa == 1 else ((maf[b] < 0.05) if sb == 1 else (maf[c] < 0.05))
                prod_ok = prod_ok & rare_ok
            if not np.any(prod_ok):
                continue
            aa = a_arr[prod_ok]
            bb = b[prod_ok]
            cc = c[prod_ok]
            eab, xab = _signed_pair_stats(n_ab, n1_a, n1_b, x11, aa, bb, sa, sb)
            eac, xac = _signed_pair_stats(n_ab, n1_a, n1_b, x11, aa, cc, sa, sc)
            ebc, xbc = _signed_pair_stats(n_ab, n1_a, n1_b, x11, bb, cc, sb, sc)
            tot_x = xab + xac + xbc
            score = np.minimum(
                np.minimum((xab + xac) / np.sqrt(1.0 + eab + eac), (xab + xbc) / np.sqrt(1.0 + eab + ebc)),
                (xac + xbc) / np.sqrt(1.0 + eac + ebc),
            )
            ok = (score >= min_score) & (tot_x >= min_triple_excess)
            # For mixed-polarity triples with two minor alleles and one major (0) allele,
            # pairwise repulsion against the 0-allele is diluted by non-carriers of the third
            # marker. Check exact 3-way conditional enrichment of the 0-allele inside the
            # linked minor-minor pair whenever the minor pair itself is strongly positive.
            if sa + sb + sc == 2:
                if sa == 0:
                    minor_z = xbc / np.sqrt(1.0 + ebc)
                    zero_x = xab + xac
                    zero_pos = 0
                elif sb == 0:
                    minor_z = xac / np.sqrt(1.0 + eac)
                    zero_x = xab + xbc
                    zero_pos = 1
                else:
                    minor_z = xab / np.sqrt(1.0 + eab)
                    zero_x = xac + xbc
                    zero_pos = 2
                rescue_cand = (~ok) & (minor_z >= min_score) & (zero_x > 0.0) & (tot_x >= min_triple_excess)
                if np.any(rescue_cand):
                    # Cache per-marker marginal P(draw == 0) once
                    if "p0_cache" not in tri_cache:
                        tri_cache["p0_cache"] = (draws == 0).sum(axis=1) / np.maximum(1.0, (draws >= 0).sum(axis=1))
                    p0_arr = tri_cache["p0_cache"]
                    for k_r in np.flatnonzero(rescue_cand):
                        tri_ix = (int(aa[k_r]), int(bb[k_r]), int(cc[k_r]))
                        z_ix = tri_ix[zero_pos]
                        m1_ix, m2_ix = [tri_ix[u] for u in range(3) if u != zero_pos]
                        both_m = (draws[m1_ix] == 1) & (draws[m2_ix] == 1) & (draws[z_ix] >= 0)
                        n_bm = int(both_m.sum())
                        if n_bm < 6:
                            continue
                        obs_z0 = int((draws[z_ix, both_m] == 0).sum())
                        p_z0 = float(p0_arr[z_ix])
                        exp_z0 = n_bm * p_z0
                        var_z0 = n_bm * p_z0 * (1.0 - p_z0)
                        z_cond = (obs_z0 - exp_z0) / math.sqrt(1.0 + var_z0)
                        if z_cond >= min_score:
                            ok[k_r] = True
                            score[k_r] = min(float(minor_z[k_r]), z_cond)
            if not np.any(ok):
                continue
            counts["route1_qualifying_triples"] += int(ok.sum())
            states = (sa, sb, sc)
            for k_idx in np.flatnonzero(ok):
                code = (a, int(bb[k_idx]), int(cc[k_idx]))
                sc_val = float(score[k_idx])
                is_short = (cm[code[2]] - cm[code[0]]) <= short_width + 1e-10
                is_common = (maf[code[0]] >= common_maf_cut) or (maf[code[1]] >= common_maf_cut) or (maf[code[2]] >= common_maf_cut)
                k_lim = common_top_k if is_common else top_k
                band_tag = "c" if is_common else "r"
                for focal in code:
                    _push_top_k(best, (focal, band_tag, "all"), sc_val, code, states, k_lim)
                    if is_short:
                        _push_top_k(best, (focal, band_tag, "short"), sc_val, code, states, k_lim)

    # Collect unique surviving triples and expand greedily up to max_size, preserving every 3..m sub-core
    nominated: dict[tuple[tuple[int, ...], tuple[int, ...]], float] = {}
    seed_triples: dict[tuple[tuple[int, ...], tuple[int, ...]], float] = {}
    for bucket in best.values():
        for sc_val, code, states in bucket:
            key = (code, states)
            if key not in seed_triples or sc_val > seed_triples[key]:
                seed_triples[key] = sc_val
                nominated[key] = sc_val

    if max_size > 3 and seed_triples:
        # Precompute exact 2x2 variance matrix once for fast vectorized expansion
        c0a_mat = np.maximum(0.0, n_ab - n1_a)
        c0b_mat = np.maximum(0.0, n_ab - n1_b)
        var_mat = (n1_a * c0a_mat * n1_b * c0b_mat) / (np.maximum(1.0, n_ab) ** 2 * np.maximum(1.0, n_ab - 1.0))
        left_lim = np.searchsorted(cm, cm - width - 1e-10, side="left")
        right_lim = np.searchsorted(cm, cm + width + 1e-10, side="right")
        for (code, states), _ in sorted(seed_triples.items(), key=lambda kv: (-kv[1], kv[0])):
            cur_idx = list(code)
            cur_st = list(states)
            used_bp = {int(bp[i]) for i in cur_idx}
            cur_prod = 1.0
            has_common = False
            for i, s in zip(cur_idx, cur_st):
                cur_prod *= float(maf[i] if s == 1 else (1.0 - maf[i]))
                if maf[i] >= common_maf_cut:
                    has_common = True
            lim_size = common_max_size if has_common else max_size

            while len(cur_idx) < lim_size:
                lo_i = max(0, int(left_lim[cur_idx[-1]]))
                hi_i = min(m, int(right_lim[cur_idx[0]]))
                if hi_i <= lo_i:
                    break
                cands = np.arange(lo_i, hi_i, dtype=np.int64)
                # Filter span and duplicate bp vectorized
                span_ok = (np.maximum(cm[cands], cm[cur_idx[-1]]) - np.minimum(cm[cands], cm[cur_idx[0]])) <= width + 1e-10
                cands = cands[span_ok]
                if len(cands) == 0:
                    break
                bp_ok = np.array([int(bp[j]) not in used_bp for j in cands], dtype=bool)
                cands = cands[bp_ok]
                if len(cands) == 0:
                    break

                # Vectorized sum_x (for sj=1 and sj=0) and sum_v across current members
                sum_x1 = np.zeros(len(cands), dtype=np.float64)
                sum_v = np.zeros(len(cands), dtype=np.float64)
                for u, su in zip(cur_idx, cur_st):
                    lo_p = np.minimum(cands, u)
                    hi_p = np.maximum(cands, u)
                    off = hi_p - lo_p
                    sum_v += var_mat[lo_p, off]
                    xv = x11[lo_p, off]
                    sum_x1 += xv if su == 1 else -xv
                inv_sd = 1.0 / np.sqrt(1.0 + sum_v)
                z1 = np.where(cur_prod * maf[cands] <= max_joint_exp, sum_x1 * inv_sd, -1.0)
                z0 = np.where(cur_prod * (1.0 - maf[cands]) <= max_joint_exp, -sum_x1 * inv_sd, -1.0)
                b1 = int(np.argmax(z1))
                b0 = int(np.argmax(z0))
                if z1[b1] <= 0.0 and z0[b0] <= 0.0:
                    break
                if z1[b1] >= z0[b0]:
                    j_add, sj_add, pj_add = int(cands[b1]), 1, float(maf[cands[b1]])
                else:
                    j_add, sj_add, pj_add = int(cands[b0]), 0, float(1.0 - maf[cands[b0]])

                cand_pairs = sorted(zip(cur_idx + [j_add], cur_st + [sj_add]))
                cand_idx = tuple(p[0] for p in cand_pairs)
                cand_st = tuple(p[1] for p in cand_pairs)
                weak_sc, tot_x = _group_signed_score(n_ab, n1_a, n1_b, x11, cand_idx, cand_st)
                if weak_sc < min_score or tot_x < min_group_excess:
                    break
                cur_idx = list(cand_idx)
                cur_st = list(cand_st)
                used_bp.add(int(bp[j_add]))
                cur_prod *= pj_add
                if maf[j_add] >= common_maf_cut:
                    has_common = True
                    lim_size = common_max_size
                key = (cand_idx, cand_st)
                if key not in nominated or weak_sc > nominated[key]:
                    nominated[key] = weak_sc
                    counts["route1_expanded_groups"] += 1

    counts["route1_nominated"] = len(nominated)
    return nominated, counts


def nominate_wider_collective(
    draws: np.ndarray,
    cm: np.ndarray,
    bp: np.ndarray,
    maf: np.ndarray,
    *,
    max_maf: float = 0.10,
    width: float = 1.0,
    short_width: float = 0.10,
    top_k: int = 3,
    max_size: int = 8,
    min_score: float = 2.0,
    min_triple_excess: float = 6.0,
    min_group_excess: float = 12.0,
) -> tuple[dict[tuple[tuple[int, ...], tuple[int, ...]], float], Counter]:
    """Route 2: wider rare/moderate collective cores (`<= 1.0 cM`, `MAF < 10%`, minor-coded).

    Indices returned are relative to the input arrays (caller's chromosome slice).
    Retains top-`k` non-redundant triples per `(focal, span)` and all `3..m` sub-cores.
    """
    counts: Counter = Counter()
    sub_ix = np.flatnonzero(maf < max_maf)
    m = len(sub_ix)
    if m < 3:
        return {}, counts
    d_sub = draws[sub_ix]
    cm_sub = cm[sub_ix]
    bp_sub = bp[sub_ix]

    n_ab, n1_a, n1_b, x11, stop = signed_band_moments(d_sub, cm_sub, width)
    e11 = n1_a * n1_b / np.maximum(1.0, n_ab)
    best: dict[Any, list[tuple[float, tuple[int, ...], tuple[int, ...]]]] = {}
    tri_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}

    for a, end in enumerate(stop):
        span_n = int(end - a - 1)
        if span_n < 2:
            continue
        if span_n not in tri_cache:
            ti, tj = np.triu_indices(span_n, k=1)
            tri_cache[span_n] = (ti + 1, tj + 1)
        db, dc = tri_cache[span_n]
        b, c = a + db, a + dc
        valid = (bp_sub[a] != bp_sub[b]) & (bp_sub[b] != bp_sub[c])
        if not valid.any():
            continue
        b, c = b[valid], c[valid]
        counts["route2_triples_scanned"] += len(b)
        eab, xab = e11[a, b - a], x11[a, b - a]
        eac, xac = e11[a, c - a], x11[a, c - a]
        ebc, xbc = e11[b, c - b], x11[b, c - b]
        tot_x = xab + xac + xbc
        score = np.minimum(
            np.minimum((xab + xac) / np.sqrt(1.0 + eab + eac), (xab + xbc) / np.sqrt(1.0 + eab + ebc)),
            (xac + xbc) / np.sqrt(1.0 + eac + ebc),
        )
        ok = (score >= min_score) & (tot_x >= min_triple_excess)
        if not np.any(ok):
            continue
        counts["route2_qualifying_triples"] += int(ok.sum())
        ones3 = (1, 1, 1)
        for k_idx in np.flatnonzero(ok):
            code = (a, int(b[k_idx]), int(c[k_idx]))
            sc_val = float(score[k_idx])
            is_short = (cm_sub[code[2]] - cm_sub[code[0]]) <= short_width + 1e-10
            for focal in code:
                _push_top_k(best, (focal, "all"), sc_val, code, ones3, top_k)
                if is_short:
                    _push_top_k(best, (focal, "short"), sc_val, code, ones3, top_k)

    # Focal neighborhoods up to max_size within +-0.5 cM, retaining all qualifying intermediate sizes
    start_half = np.searchsorted(cm_sub, cm_sub - 0.5 * width - 1e-10, side="left")
    end_half = np.searchsorted(cm_sub, cm_sub + 0.5 * width + 1e-10, side="right")
    nominated: dict[tuple[tuple[int, ...], tuple[int, ...]], float] = {}
    for bucket in best.values():
        for sc_val, code, states in bucket:
            orig_code = tuple(int(sub_ix[i]) for i in code)
            key = (orig_code, states)
            if key not in nominated or sc_val > nominated[key]:
                nominated[key] = sc_val

    for a in range(m):
        ix = np.arange(start_half[a], end_half[a])
        lo_i = np.minimum(a, ix)
        hi_i = np.maximum(a, ix)
        off = hi_i - lo_i
        y = x11[lo_i, off]
        f = e11[lo_i, off]
        order = np.argsort(-y / np.sqrt(1.0 + f), kind="stable")
        choices = [a]
        used_bp = {int(bp_sub[a])}
        for k in order:
            if y[k] <= 0.0 or len(choices) >= max_size:
                break
            j = int(ix[k])
            if j == a or int(bp_sub[j]) in used_bp:
                continue
            choices.append(j)
            used_bp.add(int(bp_sub[j]))
        if len(choices) < 4:
            continue
        ii = np.asarray(choices, dtype=np.int64)
        lo_m = np.minimum.outer(ii, ii)
        hi_m = np.maximum.outer(ii, ii)
        fm = e11[lo_m, hi_m - lo_m]
        ym = x11[lo_m, hi_m - lo_m]
        for sz in range(3, len(ii) + 1):
            sums_y = ym[:sz, :sz].sum(axis=1)
            sums_f = fm[:sz, :sz].sum(axis=1)
            sc = float(np.min(sums_y / np.sqrt(1.0 + sums_f)))
            tot_x = float(sums_y.sum()) * 0.5
            req_x = min_triple_excess if sz == 3 else min_group_excess
            if sc >= min_score and tot_x >= req_x:
                orig_code = tuple(sorted(int(sub_ix[j]) for j in choices[:sz]))
                key = (orig_code, (1,) * sz)
                if key not in nominated or sc > nominated[key]:
                    nominated[key] = sc
                    counts["route2_group_subcores"] += 1

    counts["route2_nominated"] = len(nominated)
    return nominated, counts


# ---------------------------------------------------------------------------
# Route 3: Direct K=1 vs K=2 two-copy EM branched-family discovery
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class BranchedNomination:
    """Training-nominated K=2 branched or nested family on chromosome-local indices."""

    kind: str                          # "branched" (Tier 2B) or "nested_k2" (Tier 2A)
    interval_id: str
    comp_indices: tuple[int, ...]      # indices into chromosome marker arrays
    core_indices: tuple[int, ...]
    core_states: tuple[int, ...]       # allele state (0 or 1) shared by h1 and h2
    ext_a_indices: tuple[int, ...]
    ext_a_states: tuple[int, ...]      # allele state carried by h1 (opposite on h2)
    ext_b_indices: tuple[int, ...]
    ext_b_states: tuple[int, ...]      # allele state carried by h2 (opposite on h1)
    bic_gain: float
    mass_a: float
    mass_b: float
    model_k1: TwoCopyModel
    model_k2: TwoCopyModel


def fit_k2_two_copy_component(
    draws_nm: np.ndarray,
    p0: np.ndarray,
    *,
    error: float = ERROR_RATE,
    n_iter: int = 30,
    alpha_hap: float = 0.25,
    alpha_bg: float = 4.0,
) -> tuple[TwoCopyModel, float, TwoCopyModel, float, np.ndarray] | None:
    """Fit K=1 and K=2 (+ background) two-copy EM models on an LD component `(N, M)`.

    Uses deterministic PCA-eigenvector and mutually-exclusive-pair initializations.
    """
    n, m = draws_nm.shape
    if m < 4 or n < 16:
        return None
    p0_arr = np.clip(np.asarray(p0, dtype=np.float64), 1e-4, 1.0 - 1e-4)

    # K=1 baseline: background + 1 shared haplotype
    minor_cnt = (draws_nm == 1).sum(axis=1)
    carriers = minor_cnt >= 2
    if int(carriers.sum()) < 8:
        carriers = minor_cnt >= 1
    if int(carriers.sum()) < 6:
        return None

    sub_c = draws_nm[carriers]

    def _group_profile(mask: np.ndarray) -> np.ndarray:
        s_obs = sub_c[mask]
        c1 = (s_obs == 1).sum(axis=0).astype(np.float64)
        cn = (s_obs >= 0).sum(axis=0).astype(np.float64)
        return np.clip((c1 + 0.5) / (cn + 1.0), 0.05, 0.98)

    h_single = _group_profile(np.ones(len(sub_c), dtype=bool))
    pi1_init = np.array([0.92, 0.08], dtype=np.float64)
    mod1, ll1, _ = fit_two_copy_em(
        draws_nm, np.vstack([p0_arr, h_single]), pi1_init, p0_arr,
        error=error, n_iter=n_iter, update_theta=True, update_bg=True,
        alpha_bg=alpha_bg, alpha_hap=alpha_hap, pi_prior=pi1_init, alpha_pi=1.0,
    )

    inits: list[tuple[np.ndarray, np.ndarray]] = []
    # Init 1: top two PCA directions on carrier residual matrix
    x = np.where(sub_c == 1, 1.0, 0.0) - np.where(sub_c >= 0, p0_arr[None, :], 0.0)
    x -= x.mean(axis=0, keepdims=True)
    _, evecs = np.linalg.eigh(x.T @ x)
    for ev_col in (-1, -2):
        proj = x @ evecs[:, ev_col]
        pivot = int(np.argmax(np.abs(proj)))
        if proj[pivot] < 0.0:
            proj = -proj
        med = float(np.median(proj))
        g_hi = proj >= med
        g_lo = ~g_hi
        if int(g_hi.sum()) >= 3 and int(g_lo.sum()) >= 3:
            ha, hb = _group_profile(g_hi), _group_profile(g_lo)
            if float(np.abs(ha - hb).mean()) >= 0.05:
                inits.append((ha, hb))

    # Init 2: mutually exclusive marker pair among polymorphic carrier sites
    c_obs = (sub_c >= 0).astype(np.float64)
    c_y = (sub_c == 1).astype(np.float64)
    c_rate = (c_y.sum(axis=0) + 0.5) / (c_obs.sum(axis=0) + 1.0)
    ext_cands = np.flatnonzero((c_rate >= 0.08) & (c_rate <= 0.85))
    if len(ext_cands) >= 2:
        n_pair, k_pair, k_first = marker_pair_counts(sub_c[:, ext_cands])
        ii, jj = np.triu_indices(len(ext_cands), k=1)
        n11 = k_pair[ii, jj]
        n10 = k_first[ii, jj] - n11
        n01 = k_first[jj, ii] - n11
        valid = (n_pair[ii, jj] >= 6) & (n10 >= 2) & (n01 >= 2)
        if valid.any():
            scores = (n11[valid] + 0.5) / np.sqrt(n10[valid] * n01[valid])
            best_i = np.flatnonzero(valid)[int(np.argmin(scores))]
            a_col, b_col = int(ext_cands[ii[best_i]]), int(ext_cands[jj[best_i]])
            ga = (sub_c[:, a_col] == 1) & (sub_c[:, b_col] != 1)
            gb = (sub_c[:, b_col] == 1) & (sub_c[:, a_col] != 1)
            if int(ga.sum()) >= 2 and int(gb.sum()) >= 2:
                inits.append((_group_profile(ga), _group_profile(gb)))

    # Init 3: core + rarer nested subset split (catches asymmetric nested subclades!)
    hi_markers = np.flatnonzero(c_rate >= 0.65)
    lo_markers = np.flatnonzero((c_rate >= 0.10) & (c_rate <= 0.45))
    if len(hi_markers) >= 2 and len(lo_markers) >= 1:
        sub_has = (sub_c[:, lo_markers] == 1).any(axis=1)
        if int(sub_has.sum()) >= 3 and int((~sub_has).sum()) >= 3:
            inits.append((_group_profile(sub_has), _group_profile(~sub_has)))

    if not inits:
        return None

    best_k2: tuple[TwoCopyModel, float, np.ndarray] | None = None
    pi2_init = np.array([0.90, 0.05, 0.05], dtype=np.float64)
    for ha, hb in inits:
        mod2, ll2, mass2 = fit_two_copy_em(
            draws_nm, np.vstack([p0_arr, ha, hb]), pi2_init, p0_arr,
            error=error, n_iter=n_iter, update_theta=True, update_bg=True,
            alpha_bg=alpha_bg, alpha_hap=alpha_hap, pi_prior=pi2_init, alpha_pi=1.0,
        )
        if best_k2 is None or ll2 > best_k2[1] + 1e-9:
            best_k2 = (mod2, ll2, mass2)
    assert best_k2 is not None
    return mod1, ll1, best_k2[0], best_k2[1], best_k2[2]


def discover_branched_families(
    draws_mn: np.ndarray,
    chrom: int,
    cols: np.ndarray,
    bp: np.ndarray,
    cm: np.ndarray,
    maf: np.ndarray,
    side: np.ndarray,
    *,
    width_cm: float = 0.9,
    offset_cm: float = 0.45,
    z_pair_min: float = 3.0,
    min_joint: int = 4,
    min_bic_gain: float = 6.0,
    min_mass: float = 6.0,
    hi_cut: float = 0.75,
    lo_cut: float = 0.25,
) -> tuple[list[BranchedNomination], Counter]:
    """Route 3: discover K=2 branched and nested families on dual overlapping 0.9 cM grids.

    `draws_mn`: (M, N_train) int8 in {-1, 0, 1}.
    """
    counts: Counter = Counter()
    m_tot, n_train = draws_mn.shape
    if m_tot < 4 or n_train < 16:
        return [], counts

    col_to_ix = {int(c): i for i, c in enumerate(cols)}
    minor_dummy = np.ones(m_tot, dtype=np.int8)
    intervals = tile_intervals_dual_grid(
        chrom, cols.tolist(), bp.tolist(), cm.tolist(), maf.tolist(),
        minor_dummy.tolist(), side.tolist(), width_cm=width_cm, offset_cm=offset_cm,
    )
    counts["route3_intervals"] = len(intervals)
    seen_sigs: set[tuple[Any, ...]] = set()
    nominations: list[BranchedNomination] = []

    for iv in intervals:
        if iv.n_markers < 4:
            continue
        iv_ix = np.array([col_to_ix[c] for c in iv.cols], dtype=np.int64)
        sub_nm = draws_mn[iv_ix].T  # (N_train, M_iv)
        comps = prescreen_visible_components(
            sub_nm, z_pair_min=z_pair_min, min_joint=min_joint, min_comp_size=4, max_comp_size=24,
        )
        counts["route3_components"] += len(comps)
        for comp in comps:
            comp_chr_ix = tuple(int(iv_ix[k]) for k in comp)
            comp_draws = sub_nm[:, list(comp)]
            comp_p0 = maf[list(comp_chr_ix)]
            fitted = fit_k2_two_copy_component(comp_draws, comp_p0)
            if fitted is None:
                continue
            mod1, ll1, mod2, ll2, mass2 = fitted
            mass_a, mass_b = float(mass2[1]), float(mass2[2])
            # Penalize extra K=2 parameters by effective carrier chromosomes informing the split
            n_eff_car = max(20.0, mass_a + mass_b)
            lrt = 2.0 * (ll2 - ll1)
            bic_gain = lrt - (len(comp) + 1) * math.log(n_eff_car)
            if lrt < max(16.0, 2.0 * (len(comp) + 1) + 6.0) or bic_gain < 2.0 or min(mass_a, mass_b) < min_mass:
                continue

            h1, h2 = mod2.theta[1], mod2.theta[2]
            core_ix: list[int] = []
            core_st: list[int] = []
            ea_ix: list[int] = []
            ea_st: list[int] = []
            eb_ix: list[int] = []
            eb_st: list[int] = []

            for loc_j, chr_j in enumerate(comp_chr_ix):
                p1, p2 = float(h1[loc_j]), float(h2[loc_j])
                # Shared core marker: both haplotypes strongly carry same allele (diff from bg or high minor)
                if p1 >= hi_cut and p2 >= hi_cut:
                    core_ix.append(chr_j)
                    core_st.append(1)
                elif p1 <= lo_cut and p2 <= lo_cut and comp_p0[loc_j] >= 0.10:
                    # Only treat shared 0 as core marker if minor is common enough to be informative
                    core_ix.append(chr_j)
                    core_st.append(0)
                elif p1 >= hi_cut and p2 <= lo_cut:
                    ea_ix.append(chr_j)
                    ea_st.append(1)
                elif p2 >= hi_cut and p1 <= lo_cut:
                    eb_ix.append(chr_j)
                    eb_st.append(1)

            # Require at least one shared minor allele in core so background (0..0) cannot pose as core
            if sum(core_st) < 1:
                continue

            if len(core_ix) >= 2 and len(ea_ix) >= 1 and len(eb_ix) >= 1:
                # Canonicalize branch order (A vs B) deterministically by first marker index
                if (tuple(ea_ix), tuple(ea_st)) > (tuple(eb_ix), tuple(eb_st)):
                    ea_ix, eb_ix = eb_ix, ea_ix
                    ea_st, eb_st = eb_st, ea_st
                    mass_a, mass_b = mass_b, mass_a
                    mod2 = TwoCopyModel(
                        theta=mod2.theta[[0, 2, 1]], pi=mod2.pi[[0, 2, 1]], error=mod2.error,
                    )
                sig = ("branched", tuple(core_ix), tuple(core_st), tuple(ea_ix), tuple(ea_st), tuple(eb_ix), tuple(eb_st))
                if sig in seen_sigs:
                    continue
                seen_sigs.add(sig)
                counts["route3_branched_nominated"] += 1
                nominations.append(BranchedNomination(
                    kind="branched", interval_id=iv.interval_id, comp_indices=comp_chr_ix,
                    core_indices=tuple(core_ix), core_states=tuple(core_st),
                    ext_a_indices=tuple(ea_ix), ext_a_states=tuple(ea_st),
                    ext_b_indices=tuple(eb_ix), ext_b_states=tuple(eb_st),
                    bic_gain=float(bic_gain), mass_a=mass_a, mass_b=mass_b,
                    model_k1=mod1, model_k2=mod2,
                ))
            elif len(core_ix) >= 3 and ((len(ea_ix) >= 1) != (len(eb_ix) >= 1)):
                if len(eb_ix) >= 1:
                    ea_ix, ea_st = eb_ix, eb_st
                    mass_a, mass_b = mass_b, mass_a
                    mod2 = TwoCopyModel(
                        theta=mod2.theta[[0, 2, 1]], pi=mod2.pi[[0, 2, 1]], error=mod2.error,
                    )
                sig = ("nested_k2", tuple(core_ix), tuple(core_st), tuple(ea_ix), tuple(ea_st))
                if sig in seen_sigs:
                    continue
                seen_sigs.add(sig)
                counts["route3_nested_k2_nominated"] += 1
                nominations.append(BranchedNomination(
                    kind="nested_k2", interval_id=iv.interval_id, comp_indices=comp_chr_ix,
                    core_indices=tuple(core_ix), core_states=tuple(core_st),
                    ext_a_indices=tuple(ea_ix), ext_a_states=tuple(ea_st),
                    ext_b_indices=(), ext_b_states=(),
                    bic_gain=float(bic_gain), mass_a=mass_a, mass_b=mass_b,
                    model_k1=mod1, model_k2=mod2,
                ))
    return nominations, counts


# ---------------------------------------------------------------------------
# Route 4: Asymmetric extension search around cores and templates
# ---------------------------------------------------------------------------

def nominate_asymmetric_extensions(
    draws_train: np.ndarray,
    cm: np.ndarray,
    bp: np.ndarray,
    maf: np.ndarray,
    side: np.ndarray,
    core_seeds: Sequence[tuple[tuple[int, ...], tuple[int, ...]]],
    *,
    flank_cm: float = 0.5,
    rare_flank_cm: float = 1.0,
    top_per_side: int = 3,
    min_containment: float = 0.40,
    min_joint: int = 4,
) -> tuple[list[tuple[tuple[int, ...], tuple[int, ...], int, int, float]], Counter]:
    """Route 4: rank candidate derived or flanking extensions `D` asymmetrically around cores `C`.

    Returns list of `(core_indices, core_states, d_index, d_state, train_score)`.
    """
    counts: Counter = Counter()
    m_tot, n_train = draws_train.shape
    out: list[tuple[tuple[int, ...], tuple[int, ...], int, int, float]] = []
    seen: set[tuple[tuple[int, ...], tuple[int, ...], int, int]] = set()

    for core_ix, core_st in core_seeds:
        if len(core_ix) < 2:
            continue
        c_arr = np.asarray(core_ix, dtype=np.int64)
        s_arr = np.asarray(core_st, dtype=np.int8)
        oriented = np.where(draws_train[c_arr] >= 0, (draws_train[c_arr] == s_arr[:, None]).astype(np.int8), -1)
        p_core = np.where(s_arr == 1, maf[c_arr], 1.0 - maf[c_arr])
        core_obs = (oriented >= 0).astype(np.float64)   # (m_c, N_train)
        core_hit = (oriented == 1).astype(np.float64)   # (m_c, N_train)
        if int((core_obs.sum(axis=0) > 0).sum()) < 16:
            continue
        p_core_emp = (core_hit.sum(axis=1) + 0.5) / (core_obs.sum(axis=1) + 1.0)
        mean_core_rate = float(p_core_emp.mean())
        if mean_core_rate <= 1e-6 or mean_core_rate >= 0.45:
            continue

        lo_cm, hi_cm = float(cm[c_arr[0]]), float(cm[c_arr[-1]])
        c_side = side[c_arr[0]]
        core_bps = set(int(bp[i]) for i in core_ix)
        cand_mask = (
            (side == c_side)
            & (
                ((cm >= lo_cm - flank_cm - 1e-10) & (cm <= hi_cm + flank_cm + 1e-10))
                | ((maf < 0.05) & (cm >= lo_cm - rare_flank_cm - 1e-10) & (cm <= hi_cm + rare_flank_cm + 1e-10))
            )
        )
        cand_ix = np.flatnonzero(cand_mask)
        if not len(cand_ix):
            continue
        cand_ix = np.array([j for j in cand_ix if int(bp[j]) not in core_bps], dtype=np.int64)
        if not len(cand_ix):
            continue
        counts["route4_pairs_tested"] += len(cand_ix)

        sub_d = draws_train[cand_ix]  # (K, N_train)
        per_region: dict[str, list[tuple[float, int, int]]] = {"L": [], "I": [], "R": []}
        for s_d in (1, 0):
            if s_d == 0:
                use_mask = (maf[cand_ix] >= 0.05) & (cm[cand_ix] >= lo_cm - 0.25) & (cm[cand_ix] <= hi_cm + 0.25)
                if not use_mask.any():
                    continue
                loc_indices = np.flatnonzero(use_mask)
            else:
                loc_indices = np.arange(len(cand_ix))

            d_hit = (sub_d[loc_indices] == s_d).astype(np.float64)    # (K_use, N_train)
            # Vectorized chromosome-level containment q_hat(C | D = s_d):
            # In a heterozygote carrying D=s_d on copy 1, P(X_c=1 | D=s_d) = 0.5*q_c + 0.5*p_bg_c
            # => q_hat_c = clip((2 * obs_rate_c_given_d - p_core_emp_c) / (1 - 2*err), 0, 1)
            n_cd = d_hit @ core_obs.T          # (K_use, m_c): core calls among D==s_d
            k_cd = d_hit @ core_hit.T          # (K_use, m_c): core hits among D==s_d
            n_d_tot = d_hit.sum(axis=1)        # (K_use,)
            rate_cd = k_cd / np.maximum(1.0, n_cd)
            q_hat_mat = np.clip((2.0 * rate_cd - p_core_emp[None, :]) / (1.0 - 2.0 * ERROR_RATE), 0.0, 1.0)
            valid_m = (n_cd >= 2.0).all(axis=1)
            q_hat = q_hat_mat.mean(axis=1)
            excess = (k_cd - n_cd * p_core_emp[None, :]).sum(axis=1)
            ok = valid_m & (n_d_tot >= min_joint) & (excess > 0.0) & (
                q_hat >= max(min_containment, 3.0 * mean_core_rate)
            )
            for k in np.flatnonzero(ok):
                j = int(cand_ix[loc_indices[k]])
                reg = "L" if j < core_ix[0] else ("R" if j > core_ix[-1] else "I")
                sc = float(q_hat[k] * math.sqrt(float(excess[k])))
                per_region[reg].append((sc, j, s_d))

        for reg, items in per_region.items():
            items.sort(key=lambda t: (-t[0], t[1], t[2]))
            for sc, j, s_d in items[:top_per_side]:
                key = (core_ix, core_st, j, s_d)
                if key not in seen:
                    seen.add(key)
                    out.append((core_ix, core_st, j, s_d, sc))
    counts["route4_nominated"] = len(out)
    return out, counts


# ---------------------------------------------------------------------------
# Continuous two-copy out-of-sample evaluation (Tiers 1, 2A, 2B)
# ---------------------------------------------------------------------------

def _oriented_draws(draws: np.ndarray, states: Sequence[int]) -> np.ndarray:
    """Orient `(M, N)` draws in `{-1, 0, 1}` so state `states[j]` maps to `1`."""
    st = np.asarray(states, dtype=np.int8)[:, None]
    return np.where(draws >= 0, (draws == st).astype(np.int8), -1)


def _oriented_probs(probs: np.ndarray, states: Sequence[int]) -> np.ndarray:
    """Orient `(M, N)` background probabilities to match `states`."""
    st = np.asarray(states, dtype=np.int8)[:, None]
    return np.clip(np.where(st == 1, probs, 1.0 - probs), ERROR_RATE, 1.0 - ERROR_RATE)


def _binary_ll(y: np.ndarray, p: np.ndarray) -> np.ndarray:
    pc = np.clip(p, _EPS, 1.0 - _EPS)
    return np.where(y == 1, np.log(pc), np.log1p(-pc))


def site_cluster_bootstrap_ci(
    deltas: np.ndarray,
    sites: Sequence[Any] | np.ndarray,
    *,
    n_boot: int = 1000,
    seed_key: str = "boot",
    site_codes: np.ndarray | None = None,
    n_sites: int | None = None,
) -> tuple[float, float]:
    """Return `(observed_sum, lower_95_site_cluster_bound)` over per-person log-lik gains."""
    obs = float(np.sum(deltas))
    if len(deltas) == 0 or n_boot <= 0:
        return obs, obs
    if site_codes is not None and n_sites is not None:
        if n_sites < 2:
            return obs, float("nan")
        vals = np.bincount(site_codes, weights=deltas, minlength=n_sites)
    else:
        site_sums: dict[Any, float] = defaultdict(float)
        for d, s in zip(deltas, sites):
            site_sums[s] += float(d)
        vals = np.asarray([site_sums[k] for k in sorted(site_sums)], dtype=np.float64)
        n_sites = len(vals)
        if n_sites < 2:
            return obs, float("nan")
    rng = np.random.default_rng(deterministic_seed(seed_key))
    idx = rng.integers(0, n_sites, size=(n_boot, n_sites))
    boot_sums = vals[idx].sum(axis=1)
    return obs, float(np.quantile(boot_sums, 0.05))


def _calibrate_carrier_threshold(
    post_train: np.ndarray,
    seen_train: np.ndarray,
    y_train: np.ndarray,
) -> float:
    """Choose carrier cutoff strictly on training data maximizing F1 over fixed grid."""
    valid = np.isfinite(post_train) & (y_train >= 0)
    if not valid.any():
        return 0.25
    best_tau = 0.25
    best_f1 = -1.0
    yt = y_train[valid] == 1
    pt = post_train[valid]
    st = seen_train[valid]
    for tau in (0.10, 0.25, 0.50, 0.75):
        pred = st & (pt >= tau)
        tp = int((pred & yt).sum())
        if tp == 0:
            continue
        fp = int((pred & ~yt).sum())
        fn = int((~pred & yt).sum())
        f1 = (2.0 * tp) / max(1, 2 * tp + fp + fn)
        if f1 > best_f1:
            best_f1 = f1
            best_tau = tau
    return best_tau


_PAT_CACHE: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}


def _base3_table(m_vis: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cached `(zeros_u, ones_u, valid_u)` for all `3^m_vis` ternary patterns (`m_vis <= 5`)."""
    cached = _PAT_CACHE.get(m_vis)
    if cached is not None:
        return cached
    u = 3 ** m_vis
    codes = np.arange(u, dtype=np.int64)
    pats = np.empty((u, m_vis), dtype=np.int8)
    rem = codes.copy()
    for k in range(m_vis):
        pats[:, k] = (rem % 3) - 1
        rem //= 3
    res = ((pats == 0).astype(np.float64), (pats == 1).astype(np.float64), (pats >= 0).any(axis=1))
    _PAT_CACHE[m_vis] = res
    return res


def _fit_exact_two_copy_posterior(
    vis_draws_train: np.ndarray,
    vis_draws_eval: np.ndarray,
    p_bg_vis: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Pattern-compressed exact two-copy EM for K=1 fixed template + updated background.

    Uses O(N) direct ternary indexing for `m_vis <= 5` (no sorting/unique calls),
    falling back to `np.unique` for `m_vis >= 6`.
    """
    m_vis, n_tr = vis_draws_train.shape
    n_ev = vis_draws_eval.shape[1]
    p_vis = np.clip(np.asarray(p_bg_vis, dtype=np.float64), 1e-4, 1.0 - 1e-4)
    weights_3 = (3 ** np.arange(m_vis, dtype=np.int64))
    inv_tr = weights_3 @ (vis_draws_train + 1).astype(np.int64)
    inv_ev = weights_3 @ (vis_draws_eval + 1).astype(np.int64)

    if m_vis <= 5:
        u = 3 ** m_vis
        zeros_u, ones_u, valid_u = _base3_table(m_vis)
        w_tr = np.bincount(inv_tr, minlength=u).astype(np.float64)
        # Restrict EM math strictly to patterns observed in train or eval
        used = (w_tr > 0) | (np.bincount(inv_ev, minlength=u) > 0)
        if used.all():
            pass
        else:
            # Map directly without sorting
            active_idx = np.flatnonzero(used)
            remap = np.zeros(u, dtype=np.int64)
            remap[active_idx] = np.arange(len(active_idx), dtype=np.int64)
            inv_tr = remap[inv_tr]
            inv_ev = remap[inv_ev]
            zeros_u = zeros_u[active_idx]
            ones_u = ones_u[active_idx]
            valid_u = valid_u[active_idx]
            w_tr = w_tr[active_idx]
            u = len(active_idx)
    else:
        both = np.concatenate([vis_draws_train, vis_draws_eval], axis=1)
        codes = np.concatenate([inv_tr, inv_ev])
        uniq_codes, inv_all = np.unique(codes, return_inverse=True)
        inv_tr = inv_all[:n_tr]
        inv_ev = inv_all[n_tr:]
        u = len(uniq_codes)
        first_pos = np.empty(u, dtype=np.int64)
        first_pos[inv_all] = np.arange(len(codes), dtype=np.int64)
        pats = both[:, first_pos].T
        valid_u = (pats >= 0).any(axis=1)
        zeros_u = (pats == 0).astype(np.float64)
        ones_u = (pats == 1).astype(np.float64)
        w_tr = np.bincount(inv_tr, minlength=u).astype(np.float64)

    w_valid = w_tr * valid_u
    n_eff = float(w_valid.sum())
    if n_eff == 0.0:
        g_tr = np.zeros((n_tr, 2, 2), dtype=np.float64)
        g_ev = np.zeros((n_ev, 2, 2), dtype=np.float64)
        g_tr[:, 0, 0] = 1.0
        g_ev[:, 0, 0] = 1.0
        return g_tr, g_ev, 0.0

    pi1 = float(min(0.35, max(1e-4, min(0.05, float(p_vis.min())))))
    pi0 = 1.0 - pi1
    pi_prior0, pi_prior1 = pi0, pi1
    th0 = p_vis.copy()
    span = 1.0 - 2.0 * ERROR_RATE
    inv_span = 1.0 / span
    mu1 = np.full(m_vis, ERROR_RATE + span * (1.0 - ERROR_RATE), dtype=np.float64)
    log_mu1 = np.log(mu1)
    log1m_mu1 = np.log1p(-mu1)
    ll11_base = ones_u @ log_mu1 + zeros_u @ log1m_mu1
    a0 = 4.0 * p_vis
    b0 = 4.0 * (1.0 - p_vis)
    update_bg = m_vis >= 2
    inv_denom_pi = 1.0 / (2.0 * n_eff + 1.0)
    has_invalid = not bool(valid_u.all())

    def _post_u(bg_th: np.ndarray, p0_v: float, p1_v: float) -> tuple[np.ndarray, np.ndarray]:
        mu0 = ERROR_RATE + span * bg_th
        r01 = 0.5 * (mu0 + mu1)
        lp0 = math.log(max(p0_v, 1e-12))
        lp1 = math.log(max(p1_v, 1e-12))
        ll00 = ones_u @ np.log(mu0) + zeros_u @ np.log1p(-mu0) + 2.0 * lp0
        ll01 = ones_u @ np.log(r01) + zeros_u @ np.log1p(-r01) + lp0 + lp1
        ll11 = ll11_base + 2.0 * lp1
        mmax = np.maximum(np.maximum(ll00, ll01), ll11)
        e00 = np.exp(ll00 - mmax)
        e01 = np.exp(ll01 - mmax)
        e11 = np.exp(ll11 - mmax)
        z = e00 + 2.0 * e01 + e11
        inv_z = 1.0 / z
        gu = np.empty((u, 2, 2), dtype=np.float64)
        gu[:, 0, 0] = e00 * inv_z
        gu[:, 0, 1] = e01 * inv_z
        gu[:, 1, 0] = gu[:, 0, 1]
        gu[:, 1, 1] = e11 * inv_z
        if has_invalid:
            gu[~valid_u] = 0.0
            gu[~valid_u, 0, 0] = 1.0
        return gu, mu0

    prev_pi1 = -1.0
    for _ in range(16):
        gu, mu0 = _post_u(th0, pi0, pi1)
        m1 = float((w_valid * (2.0 * gu[:, 0, 1] + 2.0 * gu[:, 1, 1])).sum())
        new_pi1 = (m1 + pi_prior1) * inv_denom_pi
        new_pi0 = (2.0 * n_eff - m1 + pi_prior0) * inv_denom_pi
        if update_bg:
            wg00 = w_valid * gu[:, 0, 0]
            wg01 = w_valid * (2.0 * gu[:, 0, 1])
            r1_01 = mu0 / (mu0 + mu1)
            r0_01 = (1.0 - mu0) / ((1.0 - mu0) + (1.0 - mu1))
            e1 = 2.0 * (wg00 @ ones_u) + (wg01 @ ones_u) * r1_01
            e0 = 2.0 * (wg00 @ zeros_u) + (wg01 @ zeros_u) * r0_01
            mu_hat = (e1 + a0) / np.maximum(e1 + e0 + a0 + b0, 1e-12)
            th0 = np.clip((mu_hat - ERROR_RATE) * inv_span, 1e-4, 1.0 - 1e-4)
        pi0, pi1 = new_pi0, new_pi1
        if abs(pi1 - prev_pi1) < 1e-4:
            break
        prev_pi1 = pi1

    gu, _ = _post_u(th0, pi0, pi1)
    return gu[inv_tr], gu[inv_ev], float(pi1)


def _fit_joint_k1_compressed(
    draws_train: np.ndarray,
    p_bg_init: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Fit K=1 fixed template + background rates ONCE on all `m` training markers.

    Returns `(th0, pi1)` using O(N) ternary compression for `m <= 5` and `np.unique`
    for `m >= 6`. Zero evaluation data is accessed.
    """
    m, n_tr = draws_train.shape
    p_vis = np.clip(np.asarray(p_bg_init, dtype=np.float64), 1e-4, 1.0 - 1e-4)
    weights_3 = (3 ** np.arange(m, dtype=np.int64))
    inv_tr = weights_3 @ (draws_train + 1).astype(np.int64)

    if m <= 5:
        u = 3 ** m
        zeros_u, ones_u, valid_u = _base3_table(m)
        w_tr = np.bincount(inv_tr, minlength=u).astype(np.float64)
        used = w_tr > 0
        if not used.all():
            active_idx = np.flatnonzero(used)
            zeros_u = zeros_u[active_idx]
            ones_u = ones_u[active_idx]
            valid_u = valid_u[active_idx]
            w_tr = w_tr[active_idx]
            u = len(active_idx)
    else:
        uniq_codes, inv_all = np.unique(inv_tr, return_inverse=True)
        u = len(uniq_codes)
        first_pos = np.empty(u, dtype=np.int64)
        first_pos[inv_all] = np.arange(n_tr, dtype=np.int64)
        pats = draws_train[:, first_pos].T
        valid_u = (pats >= 0).any(axis=1)
        zeros_u = (pats == 0).astype(np.float64)
        ones_u = (pats == 1).astype(np.float64)
        w_tr = np.bincount(inv_all, minlength=u).astype(np.float64)

    w_valid = w_tr * valid_u
    n_eff = float(w_valid.sum())
    if n_eff == 0.0:
        return p_vis, 0.0

    pi1 = float(min(0.35, max(1e-4, min(0.05, float(p_vis.min())))))
    pi0 = 1.0 - pi1
    pi_prior0, pi_prior1 = pi0, pi1
    th0 = p_vis.copy()
    span = 1.0 - 2.0 * ERROR_RATE
    inv_span = 1.0 / span
    mu1 = np.full(m, ERROR_RATE + span * (1.0 - ERROR_RATE), dtype=np.float64)
    ll11_base = ones_u @ np.log(mu1) + zeros_u @ np.log1p(-mu1)
    a0 = 4.0 * p_vis
    b0 = 4.0 * (1.0 - p_vis)
    inv_denom_pi = 1.0 / (2.0 * n_eff + 1.0)
    has_invalid = not bool(valid_u.all())
    update_bg = m >= 2

    prev_pi1 = -1.0
    for _ in range(18):
        mu0 = ERROR_RATE + span * th0
        r01 = 0.5 * (mu0 + mu1)
        lp0 = math.log(max(pi0, 1e-12))
        lp1 = math.log(max(pi1, 1e-12))
        ll00 = ones_u @ np.log(mu0) + zeros_u @ np.log1p(-mu0) + 2.0 * lp0
        ll01 = ones_u @ np.log(r01) + zeros_u @ np.log1p(-r01) + lp0 + lp1
        ll11 = ll11_base + 2.0 * lp1
        mmax = np.maximum(np.maximum(ll00, ll01), ll11)
        e00 = np.exp(ll00 - mmax)
        e01 = np.exp(ll01 - mmax)
        e11 = np.exp(ll11 - mmax)
        inv_z = 1.0 / (e00 + 2.0 * e01 + e11)
        g00 = e00 * inv_z
        g01 = e01 * inv_z
        g11 = e11 * inv_z
        if has_invalid:
            g00[~valid_u] = 1.0
            g01[~valid_u] = 0.0
            g11[~valid_u] = 0.0

        m1 = float((w_valid * (2.0 * g01 + 2.0 * g11)).sum())
        new_pi1 = (m1 + pi_prior1) * inv_denom_pi
        new_pi0 = (2.0 * n_eff - m1 + pi_prior0) * inv_denom_pi
        if update_bg:
            wg00 = w_valid * g00
            wg01 = w_valid * (2.0 * g01)
            r1_01 = mu0 / (mu0 + mu1)
            r0_01 = (1.0 - mu0) / ((1.0 - mu0) + (1.0 - mu1))
            e1 = 2.0 * (wg00 @ ones_u) + (wg01 @ ones_u) * r1_01
            e0 = 2.0 * (wg00 @ zeros_u) + (wg01 @ zeros_u) * r0_01
            mu_hat = (e1 + a0) / np.maximum(e1 + e0 + a0 + b0, 1e-12)
            th0 = np.clip((mu_hat - ERROR_RATE) * inv_span, 1e-4, 1.0 - 1e-4)
        pi0, pi1 = new_pi0, new_pi1
        if abs(pi1 - prev_pi1) < 1e-4:
            break
        prev_pi1 = pi1
    return th0, float(pi1)


def _posterior_k1_eval_compressed(
    vis_tr: np.ndarray,
    vis_ev: np.ndarray,
    th0_vis: np.ndarray,
    pi1: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Single-pass compressed posterior lookup `(post_tr, post_ev, c_marg_tr, c_marg_ev)`."""
    m_vis, n_tr = vis_tr.shape
    weights_3 = (3 ** np.arange(m_vis, dtype=np.int64))
    inv_tr = weights_3 @ (vis_tr + 1).astype(np.int64)
    inv_ev = weights_3 @ (vis_ev + 1).astype(np.int64)

    if m_vis <= 5:
        zeros_u, ones_u, valid_u = _base3_table(m_vis)
    else:
        both = np.concatenate([vis_tr, vis_ev], axis=1)
        codes = np.concatenate([inv_tr, inv_ev])
        uniq_codes, inv_all = np.unique(codes, return_inverse=True)
        inv_tr = inv_all[:n_tr]
        inv_ev = inv_all[n_tr:]
        u = len(uniq_codes)
        first_pos = np.empty(u, dtype=np.int64)
        first_pos[inv_all] = np.arange(len(codes), dtype=np.int64)
        pats = both[:, first_pos].T
        valid_u = (pats >= 0).any(axis=1)
        zeros_u = (pats == 0).astype(np.float64)
        ones_u = (pats == 1).astype(np.float64)

    span = 1.0 - 2.0 * ERROR_RATE
    mu0 = ERROR_RATE + span * np.clip(th0_vis, 1e-4, 1.0 - 1e-4)
    mu1 = np.full(m_vis, ERROR_RATE + span * (1.0 - ERROR_RATE), dtype=np.float64)
    r01 = 0.5 * (mu0 + mu1)
    pi0 = max(1e-12, 1.0 - pi1)
    lp0 = math.log(pi0)
    lp1 = math.log(max(1e-12, pi1))
    ll00 = ones_u @ np.log(mu0) + zeros_u @ np.log1p(-mu0) + 2.0 * lp0
    ll01 = ones_u @ np.log(r01) + zeros_u @ np.log1p(-r01) + lp0 + lp1
    ll11 = ones_u @ np.log(mu1) + zeros_u @ np.log1p(-mu1) + 2.0 * lp1
    mmax = np.maximum(np.maximum(ll00, ll01), ll11)
    e00 = np.exp(ll00 - mmax)
    e01 = np.exp(ll01 - mmax)
    e11 = np.exp(ll11 - mmax)
    inv_z = 1.0 / (e00 + 2.0 * e01 + e11)
    post_u = np.where(valid_u, 1.0 - e00 * inv_z, np.nan)
    cm_u = np.where(valid_u, (e01 + e11) * inv_z, pi1)
    return post_u[inv_tr], post_u[inv_ev], cm_u[inv_tr], cm_u[inv_ev]


def evaluate_core(
    draws_train: np.ndarray,
    draws_eval: np.ndarray,
    states: Sequence[int],
    p_m0_train: np.ndarray,
    p_m0_eval: np.ndarray,
    maf_sub: np.ndarray,
    eval_strata: np.ndarray,
    eval_sites: Sequence[Any] | np.ndarray,
    *,
    n_boot: int = 500,
    boot_seed: str = "core",
    eval_site_codes: np.ndarray | None = None,
    n_eval_sites: int | None = None,
    max_pi_train: float | None = None,
) -> dict[str, Any]:
    """Evaluate Tier 1 reciprocal core across ALL `m` marker cuts with continuous two-copy scoring.

    `draws_train`: `(M, N_train)`, `draws_eval`: `(M, N_eval)` in `{-1, 0, 1}`.
    `p_m0_train`, `p_m0_eval`: `(M, N_*)` precomputed ancestry/assay/coverage baseline P(minor=1).
    If `max_pi_train` is set and training carrier frequency exceeds it, returns early without
    evaluating held-out data (strictly training-only filter).
    """
    m, n_tr = draws_train.shape
    n_ev = draws_eval.shape[1]
    o_tr = _oriented_draws(draws_train, states)
    o_ev = _oriented_draws(draws_eval, states)
    bg_tr = _oriented_probs(p_m0_train, states)
    bg_ev = _oriented_probs(p_m0_eval, states)
    p_ref_o = np.clip(np.where(np.asarray(states) == 1, maf_sub, 1.0 - maf_sub), 1e-4, 1.0 - 1e-4)

    # Fit ONE joint K=1 two-copy model strictly on all `m` training markers (zero eval access!)
    th0_full, pi_full = _fit_joint_k1_compressed(o_tr, p_ref_o)
    if max_pi_train is not None and pi_full > max_pi_train:
        return {"pi_full": pi_full, "skipped_pi": True}

    cuts: list[dict[str, Any]] = []
    pooled_deltas = np.zeros(n_ev, dtype=np.float64)
    all_suff = True
    mu_h_const = ERROR_RATE + (1.0 - 2.0 * ERROR_RATE) * (1.0 - ERROR_RATE)
    denom_bg = max(0.05, 1.0 - pi_full)

    for j in range(m):
        vis = [k for k in range(m) if k != j]
        x_tr, x_ev = o_tr[vis], o_ev[vis]
        y_tr, y_ev = o_tr[j], o_ev[j]
        bg_j_tr, bg_j_ev = bg_tr[j], bg_ev[j]

        has_tr = (x_tr >= 0).any(axis=0)
        has_ev = (x_ev >= 0).any(axis=0)
        valid_tr = has_tr & (y_tr >= 0)
        valid_ev = has_ev & (y_ev >= 0)

        # Strictly hide marker j on evaluation: compute posteriors using ONLY visible markers `vis`
        post_tr, post_ev, _, c_marg_ev = _posterior_k1_eval_compressed(x_tr, x_ev, th0_full[vis], pi_full)
        bg0_ev = np.clip((bg_j_ev - pi_full * mu_h_const) / denom_bg, ERROR_RATE, 1.0 - ERROR_RATE)
        p_hat_ev = np.clip((1.0 - c_marg_ev) * bg0_ev + c_marg_ev * mu_h_const, ERROR_RATE, 1.0 - ERROR_RATE)

        ll_pat_ev = np.where(valid_ev, _binary_ll(y_ev, p_hat_ev), 0.0)
        ll_m0_ev = np.where(valid_ev, _binary_ll(y_ev, bg_j_ev), 0.0)
        delta_ev = ll_pat_ev - ll_m0_ev
        pooled_deltas += delta_ev
        gain_m0 = float(delta_ev.sum())

        # Best single visible marker on training log-likelihood lift over M0 (falling back to M0 when missing)
        best_single = None
        ll_m0_tr = np.where(valid_tr, _binary_ll(y_tr, bg_j_tr), 0.0)
        for v_loc in vis:
            xv_tr, xv_ev = o_tr[v_loc], o_ev[v_loc]
            jt_tr = valid_tr & (xv_tr >= 0)
            m1 = jt_tr & (xv_tr == 1)
            m0_v = jt_tr & (xv_tr == 0)
            r1 = (float((y_tr[m1] == 1).sum()) + 0.5) / (float(m1.sum()) + 1.0)
            r0 = (float((y_tr[m0_v] == 1).sum()) + 0.5) / (float(m0_v.sum()) + 1.0)
            ps_tr = np.where(xv_tr == 1, r1, np.where(xv_tr == 0, r0, bg_j_tr))
            ps_ev = np.where(xv_ev == 1, r1, np.where(xv_ev == 0, r0, bg_j_ev))
            tr_gain = float((np.where(valid_tr, _binary_ll(y_tr, ps_tr), 0.0) - ll_m0_tr).sum()) if valid_tr.any() else -1e9
            if best_single is None or tr_gain > best_single[0]:
                ll_s_ev = np.where(valid_ev, _binary_ll(y_ev, ps_ev), 0.0)
                ev_delta = float((ll_pat_ev - ll_s_ev).sum())
                best_single = (tr_gain, v_loc, int(valid_ev.sum()), ev_delta)
        assert best_single is not None

        # Training-calibrated binary carrier indicator for exact stratified conditional test
        seen_tr = (x_tr == 1).any(axis=0)
        seen_ev = (x_ev == 1).any(axis=0)
        tau = _calibrate_carrier_threshold(post_tr, seen_tr, y_tr)
        exposed_ev = seen_ev & (post_ev >= tau) & valid_ev
        el_mask = valid_ev
        x_bin = exposed_ev[el_mask]
        y_bin = y_ev[el_mask] == 1
        n_exp = int(x_bin.sum())
        n_targ = int(y_bin.sum())
        if n_exp >= 3 and n_targ >= 3:
            p_val, floor_val = conditional(x_bin, y_bin, eval_strata[el_mask])
        else:
            p_val, floor_val = 1.0, 1.0
        hit_mask = exposed_ev & (y_ev == 1)
        hits = int(hit_mask.sum())
        n_sites = len(set(eval_sites[i] for i in np.flatnonzero(hit_mask))) if hits >= 3 else (1 if hits > 0 else 0)
        suff = hits >= 3 and n_sites >= 2 and gain_m0 > 0.0
        if not suff:
            all_suff = False

        cuts.append({
            "pos": j,
            "tau": tau,
            "visible_pi": pi_full,
            "phi_hat": 1.0 - ERROR_RATE,
            "measured": int(el_mask.sum()),
            "exposed": n_exp,
            "target_allele": n_targ,
            "hits": hits,
            "sites": n_sites,
            "p": p_val,
            "floor": floor_val,
            "gain_m0": gain_m0,
            "single_pos": int(best_single[1]),
            "paired_single": int(best_single[2]),
            "gain_over_single": float(best_single[3]),
            "sufficient": suff,
        })

    max_floor = max(c["floor"] for c in cuts)
    max_p = max(c["p"] for c in cuts) if all_suff else 1.0
    pooled_gain = float(pooled_deltas.sum())
    pooled_over_single = sum(c["gain_over_single"] for c in cuts)
    # Run site-cluster bootstrap only when candidate has all-cut support, beats single SNP, & promising p
    if all_suff and pooled_over_single > 0.0 and max_p <= 1e-2 and pooled_gain > 0.0:
        _, ci_lo = site_cluster_bootstrap_ci(
            pooled_deltas, eval_sites, n_boot=n_boot, seed_key=boot_seed,
            site_codes=eval_site_codes, n_sites=n_eval_sites,
        )
    else:
        ci_lo = float("nan")

    return {
        "pi_full": pi_full,
        "all_sufficient": all_suff,
        "max_floor": max_floor,
        "max_p": max_p,
        "pooled_gain_m0": pooled_gain,
        "pooled_ci_lo": ci_lo,
        "pooled_over_single": pooled_over_single,
        "cuts": cuts,
    }


def evaluate_nested_extension(
    draws_core_tr: np.ndarray,
    draws_core_ev: np.ndarray,
    core_states: Sequence[int],
    draw_d_tr: np.ndarray,
    draw_d_ev: np.ndarray,
    state_d: int,
    p_m0_core_tr: np.ndarray,
    p_m0_core_ev: np.ndarray,
    p_m0_d_tr: np.ndarray,
    p_m0_d_ev: np.ndarray,
    maf_core: np.ndarray,
    eval_strata: np.ndarray,
    eval_sites: Sequence[Any] | np.ndarray,
    *,
    is_interior: bool = False,
) -> dict[str, Any]:
    """Evaluate Tier 2A asymmetric nested subclade / flanking extension (`D -> C` and `C -> D`)."""
    n_tr = draws_core_tr.shape[1]
    n_ev = draws_core_ev.shape[1]
    oc_tr = _oriented_draws(draws_core_tr, core_states)
    oc_ev = _oriented_draws(draws_core_ev, core_states)
    bgc_tr = _oriented_probs(p_m0_core_tr, core_states)
    bgc_ev = _oriented_probs(p_m0_core_ev, core_states)
    p_ref_c = np.clip(np.where(np.asarray(core_states) == 1, maf_core, 1.0 - maf_core), 1e-4, 1.0 - 1e-4)

    od_tr = np.where(draw_d_tr >= 0, (draw_d_tr == state_d).astype(np.int8), -1)
    od_ev = np.where(draw_d_ev >= 0, (draw_d_ev == state_d).astype(np.int8), -1)
    bgd_tr = np.clip(p_m0_d_tr if state_d == 1 else (1.0 - p_m0_d_tr), ERROR_RATE, 1.0 - ERROR_RATE)
    bgd_ev = np.clip(p_m0_d_ev if state_d == 1 else (1.0 - p_m0_d_ev), ERROR_RATE, 1.0 - ERROR_RATE)

    # Core carrier two-copy posterior (computed strictly without D)
    g_tr, g_ev, pi_c = _fit_exact_two_copy_posterior(oc_tr, oc_ev, p_ref_c)
    has_c_tr = (oc_tr >= 0).any(axis=0)
    has_c_ev = (oc_ev >= 0).any(axis=0)
    post_c_tr = np.where(has_c_tr, 1.0 - g_tr[:, 0, 0], np.nan)
    post_c_ev = np.where(has_c_ev, 1.0 - g_ev[:, 0, 0], np.nan)

    # --- Forward (C -> D): does carrying core C enrich for D above M0? ---
    val_fwd_tr = has_c_tr & (od_tr >= 0)
    val_fwd_ev = has_c_ev & (od_ev >= 0)
    if val_fwd_tr.any():
        phi_d_mat = fit_hidden_profiles_two_copy(
            od_tr[val_fwd_tr, None], g_tr[val_fwd_tr], bgd_tr[val_fwd_tr, None],
            np.array([0.40], dtype=np.float64), alpha_prior=1.0, error=ERROR_RATE,
        )
        phi_d_val = float(phi_d_mat[0, 0])
    else:
        phi_d_val = 0.40
    mu_hd = ERROR_RATE + (1.0 - 2.0 * ERROR_RATE) * phi_d_val
    c_marg_ev = 0.5 * (g_ev[:, 0, 1] + g_ev[:, 1, 0]) + g_ev[:, 1, 1]
    bgd0_ev = np.clip((bgd_ev - pi_c * mu_hd) / max(0.05, 1.0 - pi_c), ERROR_RATE, 1.0 - ERROR_RATE)
    p_d_ev = np.clip((1.0 - c_marg_ev) * bgd0_ev + c_marg_ev * mu_hd, ERROR_RATE, 1.0 - ERROR_RATE)
    gain_fwd = float((_binary_ll(od_ev[val_fwd_ev], p_d_ev[val_fwd_ev]) - _binary_ll(od_ev[val_fwd_ev], bgd_ev[val_fwd_ev])).sum()) if val_fwd_ev.any() else 0.0

    tau_c = _calibrate_carrier_threshold(post_c_tr, (oc_tr == 1).any(axis=0), od_tr)
    exp_c_ev = (oc_ev == 1).any(axis=0) & (post_c_ev >= tau_c) & val_fwd_ev
    hit_fwd_mask = exp_c_ev & (od_ev == 1)
    hits_fwd = int(hit_fwd_mask.sum())
    sites_fwd = len(set(eval_sites[i] for i in np.flatnonzero(hit_fwd_mask)))
    p_fwd, floor_fwd = conditional(exp_c_ev[val_fwd_ev], od_ev[val_fwd_ev] == 1, eval_strata[val_fwd_ev]) if val_fwd_ev.any() else (1.0, 1.0)

    # --- Reverse (D -> C): does seeing D=state_d strongly imply core C? ---
    # 1. Held-out log-likelihood predicting core markers from D alone over M0
    gain_rev = 0.0
    for c_j in range(oc_tr.shape[0]):
        jt_tr = (od_tr >= 0) & (oc_tr[c_j] >= 0)
        jt_ev = (od_ev >= 0) & (oc_ev[c_j] >= 0)
        if not jt_tr.any() or not jt_ev.any():
            continue
        # Two-copy shift on D==1 vs D==0 calibrated strictly on training half
        m1 = jt_tr & (od_tr == 1)
        if int(m1.sum()) == 0:
            continue
        # Shrinkage rate on D==1 toward training mean; use M0 background when D==0
        r1 = (float((oc_tr[c_j, m1] == 1).sum()) + 1.0 * float(bgc_tr[c_j, m1].mean())) / (float(m1.sum()) + 1.0)
        p_rev_ev = np.where(od_ev[jt_ev] == 1, np.clip(r1, ERROR_RATE, 1.0 - ERROR_RATE), bgc_ev[c_j, jt_ev])
        gain_rev += float((_binary_ll(oc_ev[c_j, jt_ev], p_rev_ev) - _binary_ll(oc_ev[c_j, jt_ev], bgc_ev[c_j, jt_ev])).sum())

    # 2. Chromosome-level containment q_hat(C | D = s_D) accounting for diploid 50%
    # other-copy sampling in pseudohaploid calls: P(X_c=1 | D=s_D) = 0.5*q_c + 0.5*p_m0_c
    d1_ev = val_fwd_ev & (od_ev == 1)
    q_per_marker = []
    marg_rates = []
    for c_j in range(oc_ev.shape[0]):
        c_obs_d1 = d1_ev & (oc_ev[c_j] >= 0)
        c_obs_all = val_fwd_ev & (oc_ev[c_j] >= 0)
        if c_obs_d1.any() and c_obs_all.any():
            r_d1 = float((oc_ev[c_j, c_obs_d1] == 1).mean())
            r_bg = float(bgc_ev[c_j, c_obs_d1].mean())
            q_c = float(np.clip((2.0 * r_d1 - r_bg) / (1.0 - 2.0 * ERROR_RATE), 0.0, 1.0))
            q_per_marker.append(q_c)
            marg_rates.append(float((oc_ev[c_j, c_obs_all] == 1).mean()))
    chrom_containment = float(np.mean(q_per_marker)) if q_per_marker else 0.0
    mean_post_given_d1 = float(post_c_ev[d1_ev].mean()) if d1_ev.any() else 0.0
    mean_post_marginal = float(post_c_ev[val_fwd_ev].mean()) if val_fwd_ev.any() else 0.0
    containment_ratio = mean_post_given_d1 / max(1e-6, mean_post_marginal)

    # 3. Exact conditional hypergeometric test for (D == s_D) predicting core carrier (post >= tau_c)
    core_conf_ev = (oc_ev == 1).any(axis=0) & (post_c_ev >= tau_c) & val_fwd_ev
    p_rev, floor_rev = conditional(d1_ev[val_fwd_ev], core_conf_ev[val_fwd_ev], eval_strata[val_fwd_ev]) if val_fwd_ev.any() else (1.0, 1.0)
    rev_hits_mask = d1_ev & core_conf_ev
    rev_hits = int(rev_hits_mask.sum())
    rev_sites = len(set(eval_sites[i] for i in np.flatnonzero(rev_hits_mask)))

    suff = (
        hits_fwd >= 3
        and sites_fwd >= 2
        and gain_fwd > 0.0
        and rev_hits >= 3
        and rev_sites >= 2
        and gain_rev > 0.0
        and chrom_containment >= 0.50
        and containment_ratio >= 3.0
    )
    return {
        "tag": "interior_nested" if is_interior else "flanking_extension",
        "pi_core": pi_c,
        "hits_fwd": hits_fwd,
        "sites_fwd": sites_fwd,
        "gain_fwd_m0": gain_fwd,
        "p_fwd": p_fwd,
        "floor_fwd": floor_fwd,
        "hits_rev": rev_hits,
        "sites_rev": rev_sites,
        "gain_rev_m0": gain_rev,
        "p_rev": p_rev if suff else 1.0,
        "floor_rev": floor_rev,
        "chrom_containment": chrom_containment,
        "mean_post_given_d1": mean_post_given_d1,
        "mean_post_marginal": mean_post_marginal,
        "containment_ratio": containment_ratio,
        "sufficient": suff,
    }


def fit_branch_templates(
    o_tr: np.ndarray, p_ref: np.ndarray, m_c: int, m_a: int, *, pi_core: float | None = None,
) -> tuple[TwoCopyModel, TwoCopyModel]:
    """Fit the survey rivals on oriented training draws in core, A, B order.

    Rows are markers. Supply the training core frequency if already estimated.
    External prediction can reconstruct both fits without any evaluation rows.
    """
    m_b = len(o_tr) - m_c - m_a
    if m_c < 2 or min(m_a, m_b) < 1 or p_ref.shape != (len(o_tr),):
        raise ValueError("Expected a core, two extensions and aligned reference frequencies")
    if pi_core is None:
        _, _, pi_core = _fit_exact_two_copy_posterior(o_tr[:m_c], o_tr[:m_c, :0], p_ref[:m_c])
    k1_init = np.array([0.92] * m_c + [0.48] * (m_a + m_b), dtype=np.float64)
    pi1_init = np.array([max(0.5, 1.0 - pi_core), min(0.5, max(0.01, pi_core))], dtype=np.float64)
    pi1_init /= pi1_init.sum()
    mod_k1_full, _, _ = fit_two_copy_em(
        o_tr.T, np.vstack([p_ref, k1_init]), pi1_init, p_ref,
        error=ERROR_RATE, n_iter=30, update_theta=True, update_bg=True,
        alpha_bg=4.0, alpha_hap=0.25, pi_prior=pi1_init, alpha_pi=1.0,
    )

    ha_init = np.array([0.92] * m_c + [0.92] * m_a + [0.02] * m_b, dtype=np.float64)
    hb_init = np.array([0.92] * m_c + [0.02] * m_a + [0.92] * m_b, dtype=np.float64)
    pi2_init = np.array([max(0.5, 1.0 - pi_core), 0.5 * max(0.01, pi_core), 0.5 * max(0.01, pi_core)], dtype=np.float64)
    pi2_init /= pi2_init.sum()
    mod_k2_full, _, _ = fit_two_copy_em(
        o_tr.T, np.vstack([p_ref, ha_init, hb_init]), pi2_init, p_ref,
        error=ERROR_RATE, n_iter=30, update_theta=True, update_bg=True,
        alpha_bg=4.0, alpha_hap=0.25, pi_prior=pi2_init, alpha_pi=1.0,
    )
    return mod_k1_full, mod_k2_full


def evaluate_branched_family(
    draws_train: np.ndarray,
    draws_eval: np.ndarray,
    core_loc: Sequence[int],
    ext_a_loc: Sequence[int],
    ext_b_loc: Sequence[int],
    core_states: Sequence[int],
    ext_a_states: Sequence[int],
    ext_b_states: Sequence[int],
    p_m0_train: np.ndarray,
    p_m0_eval: np.ndarray,
    maf_all: np.ndarray,
    eval_strata: np.ndarray,
    eval_sites: Sequence[Any] | np.ndarray,
    *,
    n_boot: int = 500,
    boot_seed: str = "branch",
) -> dict[str, Any]:
    """Evaluate Tier 2B multi-branch family (K=2: C+A vs C+B) strictly out-of-sample.

    Tests:
      1. Core C beats ancestry baseline M0 (`delta_core_m0 > 0`, site bootstrap `ci_lo > 0`).
      2. Both branches A and B individually show >= 3 held-out hits across >= 2 sites and
         positive `ext -> core` containment lift over M0.
      3. Two-branch model `M_branch` beats core-only `M1` and independent-branches `M_opp`
         when hiding each extension marker in turn (capturing both same-branch coupling when
         `len(ext) >= 2` and mutual exclusion on core carriers when `len(ext) == 1`), with
         positive weaker-branch gain and site-cluster bootstrap lower bound.
      4. Incompatible `A + B` co-occurrence stays consistent with opposite-copy heterozygote
         + error expectation (`ratio <= 1.5` or excess `p > 0.05`).
    """
    n_tr = draws_train.shape[1]
    n_ev = draws_eval.shape[1]
    all_loc = list(core_loc) + list(ext_a_loc) + list(ext_b_loc)
    all_st = list(core_states) + list(ext_a_states) + list(ext_b_states)
    m_c, m_a, m_b = len(core_loc), len(ext_a_loc), len(ext_b_loc)
    m_all = len(all_loc)

    o_tr = _oriented_draws(draws_train[all_loc], all_st)
    o_ev = _oriented_draws(draws_eval[all_loc], all_st)
    bg_tr = _oriented_probs(p_m0_train[all_loc], all_st)
    bg_ev = _oriented_probs(p_m0_eval[all_loc], all_st)
    p_ref = np.clip(np.where(np.asarray(all_st) == 1, maf_all[all_loc], 1.0 - maf_all[all_loc]), 1e-4, 1.0 - 1e-4)

    # --- 1. Core prediction M1 > M0 ---
    core_deltas = np.zeros(n_ev, dtype=np.float64)
    for j in range(m_c):
        vis = [k for k in range(m_c) if k != j]
        x_tr, x_ev = o_tr[vis], o_ev[vis]
        y_tr, y_ev = o_tr[j], o_ev[j]
        valid_tr = (x_tr >= 0).any(axis=0) & (y_tr >= 0)
        valid_ev = (x_ev >= 0).any(axis=0) & (y_ev >= 0)
        g_tr, g_ev, _ = _fit_exact_two_copy_posterior(x_tr, x_ev, p_ref[vis])
        phi_j = fit_hidden_profiles_two_copy(
            y_tr[valid_tr, None], g_tr[valid_tr], bg_tr[j, valid_tr, None],
            np.array([0.85], dtype=np.float64), alpha_prior=1.0, error=ERROR_RATE,
        ) if valid_tr.any() else np.array([[0.85]], dtype=np.float64)
        p_ev = two_copy_hidden_probs(g_ev, bg_ev[j, :, None], phi_j, error=ERROR_RATE)[:, 0]
        core_deltas += np.where(valid_ev, _binary_ll(y_ev, p_ev) - _binary_ll(y_ev, bg_ev[j]), 0.0)
    core_gain, core_ci_lo = site_cluster_bootstrap_ci(core_deltas, eval_sites, n_boot=n_boot, seed_key=boot_seed + "|core")

    # Core-only K=1 posterior on all m_c core markers
    g_core_tr, g_core_ev, pi_core = _fit_exact_two_copy_posterior(o_tr[:m_c], o_ev[:m_c], p_ref[:m_c])
    has_core_tr = (o_tr[:m_c] >= 0).any(axis=0)
    has_core_ev = (o_ev[:m_c] >= 0).any(axis=0)
    post_core_ev = np.where(has_core_ev, 1.0 - g_core_ev[:, 0, 0], 0.0)

    # --- 2. Fit K=1 (core-only shared haplotype) and K=2 (C+A vs C+B) jointly on training half ---
    # Both models see identical training markers and strictly hide marker j on the evaluation half.
    mod_k1_full, mod_k2_full = fit_branch_templates(o_tr, p_ref, m_c, m_a, pi_core=pi_core)

    # --- 3. Leave-one-extension-marker-out comparison: M_branch (K=2) vs M1 (K=1) & M0 ---
    branch_deltas_vs_m1 = {0: np.zeros(n_ev, dtype=np.float64), 1: np.zeros(n_ev, dtype=np.float64)}
    branch_deltas_vs_m0 = {0: np.zeros(n_ev, dtype=np.float64), 1: np.zeros(n_ev, dtype=np.float64)}
    branch_hits = [0, 0]
    branch_sites = [0, 0]

    for b_idx, ext_slice in ((0, range(m_c, m_c + m_a)), (1, range(m_c + m_a, m_all))):
        for j in ext_slice:
            vis = [k for k in range(m_all) if k != j]
            y_ev = o_ev[j]
            valid_ev = (o_ev[vis] >= 0).any(axis=0) & (y_ev >= 0)
            if not valid_ev.any():
                continue

            # M1 (K=1 shared core): hide marker j on evaluation, predict j via training-fitted mod_k1_full
            vm1 = TwoCopyModel(theta=mod_k1_full.theta[:, vis], pi=mod_k1_full.pi, error=ERROR_RATE)
            g1_ev, _ = two_copy_posterior(o_ev[vis].T, vm1)
            p_m1_ev = two_copy_hidden_probs(g1_ev, bg_ev[j, :, None], mod_k1_full.theta[1:, [j]], error=ERROR_RATE)[:, 0]

            # M_branch (K=2 competing branches): hide marker j on evaluation, predict j via mod_k2_full
            vm2 = TwoCopyModel(theta=mod_k2_full.theta[:, vis], pi=mod_k2_full.pi, error=ERROR_RATE)
            g2_ev, _ = two_copy_posterior(o_ev[vis].T, vm2)
            p_br_ev = two_copy_hidden_probs(g2_ev, bg_ev[j, :, None], mod_k2_full.theta[1:, [j]], error=ERROR_RATE)[:, 0]

            ll_br = _binary_ll(y_ev, p_br_ev)
            ll_m1 = _binary_ll(y_ev, p_m1_ev)
            ll_m0 = _binary_ll(y_ev, bg_ev[j])
            branch_deltas_vs_m1[b_idx] += np.where(valid_ev, ll_br - ll_m1, 0.0)
            branch_deltas_vs_m0[b_idx] += np.where(valid_ev, ll_br - ll_m0, 0.0)

    # Branch carrier hits & conditional containment tests (ext_k -> core AND mutual exclusion)
    a_obs_ev = (o_ev[m_c:m_c + m_a] >= 0).any(axis=0)
    b_obs_ev = (o_ev[m_c + m_a:m_all] >= 0).any(axis=0)
    a_hit_ev = (o_ev[m_c:m_c + m_a] == 1).any(axis=0)
    b_hit_ev = (o_ev[m_c + m_a:m_all] == 1).any(axis=0)
    core_conf_ev = (o_ev[:m_c] == 1).any(axis=0) & (post_core_ev >= 0.50)

    p_cont = []
    floor_cont = []
    for b_idx, (obs_k, hit_k) in enumerate(((a_obs_ev, a_hit_ev), (b_obs_ev, b_hit_ev))):
        val_k = has_core_ev & obs_k
        both_k = val_k & hit_k & core_conf_ev
        branch_hits[b_idx] = int(both_k.sum())
        branch_sites[b_idx] = len(set(eval_sites[i] for i in np.flatnonzero(both_k)))
        pk, fk = conditional(hit_k[val_k], core_conf_ev[val_k], eval_strata[val_k]) if val_k.any() else (1.0, 1.0)
        p_cont.append(pk)
        floor_cont.append(fk)

    # Incompatible A+B check: compare observed A & B co-occurrence against opposite-copy + error expectation
    # Expected rate under K=2 (C+A at pi_a, C+B at pi_b, no C+A+B haplotype):
    # A person shows both A=1 and B=1 if heterozygote (C+A, C+B) -> 2*pi_a*pi_b*(0.5)*(0.5) per pair,
    # plus background/error co-occurrence. Compute exact expectation from fitted K=2 model on eval callability!
    g_k2_ev, _ = two_copy_posterior(o_ev.T, mod_k2_full)
    both_obs_ab = a_obs_ev & b_obs_ev
    obs_ab = int((both_obs_ab & a_hit_ev & b_hit_ev).sum())
    # Exact expected P(any A=1 and any B=1 | K=2 model, observed mask) under mod_k2_full
    mu_k2 = error_adjusted(mod_k2_full.theta, ERROR_RATE)  # (3, M_all)
    pi_k2 = mod_k2_full.pi
    exp_ab = 0.0
    for i in np.flatnonzero(both_obs_ab):
        obs_a_i = np.flatnonzero(o_ev[m_c:m_c + m_a, i] >= 0) + m_c
        obs_b_i = np.flatnonzero(o_ev[m_c + m_a:m_all, i] >= 0) + (m_c + m_a)
        p_i = 0.0
        for s1 in range(3):
            for s2 in range(3):
                w = float(pi_k2[s1] * pi_k2[s2])
                p_no_a = float(np.prod(1.0 - 0.5 * (mu_k2[s1, obs_a_i] + mu_k2[s2, obs_a_i])))
                p_no_b = float(np.prod(1.0 - 0.5 * (mu_k2[s1, obs_b_i] + mu_k2[s2, obs_b_i])))
                p_i += w * (1.0 - p_no_a) * (1.0 - p_no_b)
        exp_ab += p_i
    incompat_ratio = obs_ab / max(0.5, exp_ab)

    # Conditional mutual exclusion among core carriers: test whether A=1 predicts B=0 (anti-correlation)
    # and compute site-cluster bootstrap on weaker branch vs M1!
    gain_a_m1 = float(branch_deltas_vs_m1[0].sum())
    gain_b_m1 = float(branch_deltas_vs_m1[1].sum())
    weaker_gain_m1 = min(gain_a_m1, gain_b_m1)
    weaker_gain_m0 = min(float(branch_deltas_vs_m0[0].sum()), float(branch_deltas_vs_m0[1].sum()))

    suff = (
        core_gain > 0.0
        and (math.isfinite(core_ci_lo) and core_ci_lo > 0.0)
        and min(branch_hits) >= 3
        and min(branch_sites) >= 2
        and weaker_gain_m1 > 0.0
        and weaker_gain_m0 > 0.0
        and incompat_ratio <= 1.5
    )
    if suff:
        pooled_m1 = branch_deltas_vs_m1[0] + branch_deltas_vs_m1[1]
        _, pooled_ci_lo = site_cluster_bootstrap_ci(pooled_m1, eval_sites, n_boot=n_boot, seed_key=boot_seed + "|pool")
        _, ci_a = site_cluster_bootstrap_ci(branch_deltas_vs_m1[0], eval_sites, n_boot=n_boot, seed_key=boot_seed + "|a")
        _, ci_b = site_cluster_bootstrap_ci(branch_deltas_vs_m1[1], eval_sites, n_boot=n_boot, seed_key=boot_seed + "|b")
        weaker_ci_lo = min(ci_a, ci_b)
    else:
        pooled_ci_lo = float("nan")
        weaker_ci_lo = float("nan")

    # Combined exact test: worst of the two branch containment tails (floor = max of both)
    max_floor = max(floor_cont)
    boot_ok = math.isfinite(pooled_ci_lo) and pooled_ci_lo > 0.0
    max_p = max(p_cont) if (suff and boot_ok) else 1.0

    return {
        "pi_core": pi_core,
        "core_gain_m0": core_gain,
        "core_ci_lo": core_ci_lo,
        "branch_hits": branch_hits,
        "branch_sites": branch_sites,
        "gain_a_vs_m1": gain_a_m1,
        "gain_b_vs_m1": gain_b_m1,
        "pooled_gain_m1": gain_a_m1 + gain_b_m1,
        "pooled_ci_lo": pooled_ci_lo,
        "weaker_gain_m1": weaker_gain_m1,
        "weaker_gain_m0": weaker_gain_m0,
        "weaker_ci_lo": weaker_ci_lo,
        "obs_incompat_ab": obs_ab,
        "exp_incompat_ab": exp_ab,
        "incompat_ratio": incompat_ratio,
        "p_cont": p_cont,
        "floor_cont": floor_cont,
        "max_floor": max_floor,
        "max_p": max_p,
        "sufficient": bool(suff and boot_ok),
    }


# ---------------------------------------------------------------------------
# Planted-truth synthetic generator for all 7 pre-registered control scenarios
# ---------------------------------------------------------------------------

def simulate_lineage_scenario(
    scenario: str,
    seed: int,
    *,
    n_train: int = 4293,
    n_eval: int = 4293,
    call_rate: float = 0.65,
    n_sites: int = 80,
    error: float = ERROR_RATE,
) -> dict[str, Any]:
    """Generate realistic diploid->pseudohaploid ancient draws for pre-scoring unit calibration.

    Scenarios:
      - `POS_rare_core`: m=3 rare core (MAF=1.5%, pi=0.015)
      - `POS_microhap_mixed`: m=3 mixed-polarity (1,0,1) on intermediate SNPs (MAF=15%-20%, pi=0.04)
      - `POS_nested_subclade`: m=3 core ABC (pi=0.04) + derived D on 30% of ABC copies
      - `POS_2marker_branched`: 2-marker core AB (pi=0.06) split into AB+C (3%) and AB+D (3%)
      - `POS_recomb_flank_and_lowcov`: m=4 core where marker 3 has 70% missingness + 40% recomb
      - `NULL_unlinked_ancestry`: m=4 independent markers driven purely by an ancestry PC cline
      - `NULL_opposite_copy`: m=3 where marker 2 sits strictly on opposite copy (repulsion / null cis)
    """
    rng = np.random.default_rng(seed)
    n_tot = n_train + n_eval
    # Ancestry PC1 + 16 strata per half + disjoint sites per half
    pc = rng.normal(0.0, 1.0, size=n_tot)
    strata_tr = np.digitize(pc[:n_train], np.quantile(pc[:n_train], np.linspace(0, 1, 17)[1:-1]))
    strata_ev = np.digitize(pc[n_train:], np.quantile(pc[n_train:], np.linspace(0, 1, 17)[1:-1]))
    sites_tr = np.array([f"S_tr_{i}" for i in rng.integers(0, n_sites, size=n_train)])
    sites_ev = np.array([f"S_ev_{i}" for i in rng.integers(0, n_sites, size=n_eval)])

    if scenario == "POS_rare_core":
        m = 3
        p_bg = np.array([0.005, 0.005, 0.005])
        haps = [(0.015, np.array([1, 1, 1], dtype=np.int8))]
        col_cr = np.full(m, call_rate)
    elif scenario == "POS_microhap_mixed":
        m = 3
        # Valid infinite-sites Kidd-style microhaplotype: individual MAFs ~12%-23% (invisible to <10%),
        # where target (1,0,1) sits at 7% on the b=0 background while b=1 sits at 22% on (0,1,0)
        p_bg = np.array([0.05, 0.02, 0.05])
        haps = [
            (0.07, np.array([1, 0, 1], dtype=np.int8)),
            (0.22, np.array([0, 1, 0], dtype=np.int8)),
        ]
        col_cr = np.full(m, call_rate)
    elif scenario == "POS_nested_subclade":
        m = 4
        p_bg = np.array([0.01, 0.01, 0.01, 0.002])
        # 70% unbranched ABC (0.028), 30% derived ABCD (0.012) -> total ABC = 0.04
        haps = [
            (0.028, np.array([1, 1, 1, 0], dtype=np.int8)),
            (0.012, np.array([1, 1, 1, 1], dtype=np.int8)),
        ]
        col_cr = np.full(m, call_rate)
    elif scenario == "POS_2marker_branched":
        m = 4
        p_bg = np.array([0.01, 0.01, 0.005, 0.005])
        # 2-marker core AB (0.06) split evenly into AB+C (0.03) and AB+D (0.03)
        haps = [
            (0.03, np.array([1, 1, 1, 0], dtype=np.int8)),
            (0.03, np.array([1, 1, 0, 1], dtype=np.int8)),
        ]
        col_cr = np.full(m, call_rate)
    elif scenario == "POS_recomb_flank_and_lowcov":
        m = 4
        p_bg = np.array([0.01, 0.01, 0.01, 0.02])
        # Inner 3-marker core intact at 0.035; marker 3 recombines off on 40% of copies & has 30% call rate
        haps = [
            (0.021, np.array([1, 1, 1, 1], dtype=np.int8)),
            (0.014, np.array([1, 1, 1, 0], dtype=np.int8)),
        ]
        col_cr = np.array([call_rate, call_rate, call_rate, 0.30])
    elif scenario == "NULL_unlinked_ancestry":
        m = 4
        p_bg = np.full(m, 0.04)
        haps = []
        col_cr = np.full(m, call_rate)
    elif scenario == "NULL_opposite_copy":
        m = 3
        p_bg = np.array([0.02, 0.02, 0.02])
        haps = []
        col_cr = np.full(m, call_rate)
    else:
        raise ValueError(f"Unknown scenario: {scenario}")

    # Sample two chromosome copies per individual
    c1 = np.zeros((m, n_tot), dtype=np.int8)
    c2 = np.zeros((m, n_tot), dtype=np.int8)
    p_m0 = np.zeros((m, n_tot), dtype=np.float64)

    if scenario == "NULL_unlinked_ancestry":
        # Strong ancestry cline drives identical allele-frequency shift across all m independent markers
        logits = -3.4 + 1.4 * pc[None, :]
        p_ind = 1.0 / (1.0 + np.exp(-logits))
        c1 = (rng.random((m, n_tot)) < p_ind).astype(np.int8)
        c2 = (rng.random((m, n_tot)) < p_ind).astype(np.int8)
        p_m0[:] = p_ind
    elif scenario == "NULL_opposite_copy":
        # Background independent draws, plus planted opposite-copy individuals carrying (1,1,0) on copy 1
        # and (0,0,1) on copy 2 (zero cis 3-marker haplotype!)
        c1 = (rng.random((m, n_tot)) < p_bg[:, None]).astype(np.int8)
        c2 = (rng.random((m, n_tot)) < p_bg[:, None]).astype(np.int8)
        opp_a = rng.random(n_tot) < 0.04
        opp_b = rng.random(n_tot) < 0.04
        c1[0, opp_a] = 1
        c1[1, opp_a] = 1
        c1[2, opp_a] = 0
        c2[0, opp_b] = 0
        c2[1, opp_b] = 0
        c2[2, opp_b] = 1
        p_m0[:] = np.clip(c1.mean(axis=1, keepdims=True) * 0.5 + c2.mean(axis=1, keepdims=True) * 0.5, 1e-4, 0.99)
    else:
        pi_sum = sum(w for w, _ in haps)
        probs = np.array([1.0 - pi_sum] + [w for w, _ in haps], dtype=np.float64)
        for copy in (c1, c2):
            st_draw = rng.choice(len(probs), size=n_tot, p=probs)
            bg_mask = st_draw == 0
            copy[:, bg_mask] = (rng.random((m, int(bg_mask.sum()))) < p_bg[:, None]).astype(np.int8)
            for idx_h, (_, vec) in enumerate(haps, 1):
                hm = st_draw == idx_h
                if hm.any():
                    copy[:, hm] = vec[:, None]
        # True marginal frequency as M0 baseline
        marg = np.clip(0.5 * (c1[:, :n_train].mean(axis=1) + c2[:, :n_train].mean(axis=1)), 1e-4, 0.99)
        p_m0[:] = marg[:, None]

    # Sample pseudohaploid draws with symmetric error and missingness
    pick = rng.random((m, n_tot)) < 0.5
    raw = np.where(pick, c1, c2)
    flip = rng.random((m, n_tot)) < error
    raw = np.where(flip, 1 - raw, raw).astype(np.int8)
    miss = rng.random((m, n_tot)) >= col_cr[:, None]
    draws = np.where(miss, -1, raw).astype(np.int8)

    maf_est = np.clip((draws[:, :n_train] == 1).sum(axis=1) / np.maximum(1, (draws[:, :n_train] >= 0).sum(axis=1)), 1e-4, 0.49)
    cm = np.linspace(0.0, 0.02 * (m - 1), m)
    bp = np.arange(10000, 10000 + 5000 * m, 5000, dtype=np.int64)
    return {
        "draws_train": draws[:, :n_train],
        "draws_eval": draws[:, n_train:],
        "p_m0_train": p_m0[:, :n_train],
        "p_m0_eval": p_m0[:, n_train:],
        "maf": maf_est,
        "cm": cm,
        "bp": bp,
        "side": np.zeros(m, dtype=np.int8),
        "strata_train": strata_tr,
        "strata_eval": strata_ev,
        "sites_train": sites_tr,
        "sites_eval": sites_ev,
    }
