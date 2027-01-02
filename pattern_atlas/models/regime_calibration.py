"""Pure numerical models for calibrating `mini-Y` vs. `mini-X` vs. autosomal haplotype regimes.

Zero I/O or study pins. Provides:
- Exact vectorized four-gamete violation rate (`f_4gam`), pairwise `|D'|` and `r^2`, and
  haplotype concentration (`n_haps_80pct`, `H_e`) with exact superpopulation-matched
  subsampling (e.g. `N = 688` matching clean hemizygous `1000G` males).
- Deterministic `1:1` physical-span and marker-count window matching (`chrX_matched` and
  `auto_bg` controls).
- Hemizygous `chrX` branched-family discovery (`Roles 0+1`) and held-out out-of-sample
  evaluation (`Role 2`) with `±100 kb` marker densification.
- Empirical quantile summaries and regime placement against calibrated `chrX` and autosomal
  reference distributions.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.stats import fisher_exact

from .evolutionary_order import holm_adjust
from .sampling import deterministic_seed


def _core_ld_and_diversity(
    hap_mat: np.ndarray,
    *,
    min_maf: float = 0.02,
    min_gamete: int = 2,
) -> dict[str, Any]:
    """Compute exact four-gamete rate, `|D'|`, `r^2`, and haplotype diversity on `(L, H)` binary matrix."""
    mat = np.asarray(hap_mat, dtype=np.int8)
    L, H = mat.shape
    if L == 0 or H < 2:
        return {
            "n_markers": L,
            "n_haps": H,
            "n_poly": 0,
            "n_pairs": 0,
            "f_4gam": None,
            "mean_dprime": None,
            "frac_dprime_ge95": None,
            "mean_r2": None,
            "n_distinct_haps": 0,
            "top1_share": None,
            "top2_share": None,
            "n_haps_80pct": 0,
            "haplotype_diversity_he": None,
        }

    # Haplotype concentration across all supplied markers
    counts = Counter(mat[:, i].tobytes() for i in range(H))
    freqs = sorted(counts.values(), reverse=True)
    top1 = freqs[0] / float(H)
    top2 = sum(freqs[:2]) / float(H)
    cum = 0
    n80 = 0
    for c in freqs:
        cum += c
        n80 += 1
        if cum >= 0.80 * H:
            break
    sum_p2 = sum((c / float(H)) ** 2 for c in freqs)
    he = (float(H) / float(H - 1)) * (1.0 - sum_p2)

    # Filter polymorphic markers for pairwise LD / four-gamete test
    p = mat.mean(axis=1, dtype=np.float64)
    maf = np.minimum(p, 1.0 - p)
    poly = maf >= float(min_maf)
    n_poly = int(poly.sum())
    if n_poly < 2:
        return {
            "n_markers": L,
            "n_haps": H,
            "n_poly": n_poly,
            "n_pairs": 0,
            "f_4gam": None,
            "mean_dprime": None,
            "frac_dprime_ge95": None,
            "mean_r2": None,
            "n_distinct_haps": len(freqs),
            "top1_share": round(top1, 4),
            "top2_share": round(top2, 4),
            "n_haps_80pct": n80,
            "haplotype_diversity_he": round(he, 4),
        }

    X = mat[poly].astype(np.float64)  # (P, H)
    k = X.sum(axis=1)  # (P,)
    n11 = X @ X.T  # (P, P)
    n10 = k[:, None] - n11
    n01 = k[None, :] - n11
    n00 = float(H) - k[:, None] - k[None, :] + n11

    iu, ju = np.triu_indices(n_poly, k=1)
    c11 = n11[iu, ju]
    c10 = n10[iu, ju]
    c01 = n01[iu, ju]
    c00 = n00[iu, ju]
    min_gam = np.minimum(np.minimum(c00, c01), np.minimum(c10, c11))
    f_4gam = float((min_gam >= float(min_gamete)).mean())

    pi = (k / float(H))[iu]
    pj = (k / float(H))[ju]
    D = (c11 / float(H)) - pi * pj
    dmax = np.where(D >= 0.0, np.minimum(pi * (1.0 - pj), (1.0 - pi) * pj), np.minimum(pi * pj, (1.0 - pi) * (1.0 - pj)))
    dprime = np.where(dmax > 1e-12, np.abs(D) / np.maximum(dmax, 1e-12), 0.0)
    dprime = np.clip(dprime, 0.0, 1.0)
    denom_r2 = pi * (1.0 - pi) * pj * (1.0 - pj)
    r2 = np.where(denom_r2 > 1e-12, (D * D) / np.maximum(denom_r2, 1e-12), 0.0)
    r2 = np.clip(r2, 0.0, 1.0)

    return {
        "n_markers": L,
        "n_haps": H,
        "n_poly": n_poly,
        "n_pairs": int(len(iu)),
        "f_4gam": round(f_4gam, 5),
        "mean_dprime": round(float(dprime.mean()), 5),
        "frac_dprime_ge95": round(float((dprime >= 0.95).mean()), 5),
        "mean_r2": round(float(r2.mean()), 5),
        "n_distinct_haps": len(freqs),
        "top1_share": round(top1, 4),
        "top2_share": round(top2, 4),
        "n_haps_80pct": n80,
        "haplotype_diversity_he": round(he, 4),
    }


def subsample_superpop_indices(
    superpops: Sequence[str],
    target_sp_counts: Mapping[str, int],
    *,
    seed_label: str = "sp-subsample",
) -> np.ndarray:
    """Deterministically draw exact superpopulation-matched chromosome indices."""
    by_sp: dict[str, list[int]] = defaultdict(list)
    for i, sp in enumerate(superpops):
        by_sp[str(sp)].append(i)
    rng = np.random.default_rng(deterministic_seed(seed_label))
    chosen: list[int] = []
    for sp in sorted(target_sp_counts):
        want = int(target_sp_counts[sp])
        pool = by_sp.get(sp, [])
        if want <= 0:
            continue
        if len(pool) < want:
            raise ValueError(f"Insufficient chromosomes in superpop {sp}: need {want}, have {len(pool)}")
        pick = rng.choice(pool, size=want, replace=False)
        chosen.extend(int(x) for x in pick)
    chosen.sort()
    return np.asarray(chosen, dtype=np.int64)


def compute_haplotype_regime_metrics(
    hap_mat: np.ndarray,
    *,
    superpops: Sequence[str] | None = None,
    target_sp_counts: Mapping[str, int] | None = None,
    min_maf: float = 0.02,
    min_gamete: int = 2,
    seed_label: str = "regime",
) -> dict[str, Any]:
    """Compute full-sample, exact `N = target` superpop-matched, and `EUR`-only regime metrics."""
    mat = np.asarray(hap_mat, dtype=np.int8)
    full = _core_ld_and_diversity(mat, min_maf=min_maf, min_gamete=min_gamete)
    out: dict[str, Any] = {"full": full}

    if superpops is not None and target_sp_counts is not None:
        sub_ix = subsample_superpop_indices(superpops, target_sp_counts, seed_label=f"{seed_label}|sub")
        out["matched_n"] = _core_ld_and_diversity(mat[:, sub_ix], min_maf=min_maf, min_gamete=min_gamete)
    else:
        out["matched_n"] = None

    if superpops is not None:
        eur_ix = np.array([i for i, sp in enumerate(superpops) if sp == "EUR"], dtype=np.int64)
        if len(eur_ix) >= 20:
            out["eur"] = _core_ld_and_diversity(mat[:, eur_ix], min_maf=min_maf, min_gamete=min_gamete)
        else:
            out["eur"] = None
    else:
        out["eur"] = None
    return out


def match_control_window(
    target_span_bp: int,
    target_n_markers: int,
    target_med_maf: float,
    chrom_positions: np.ndarray,
    chrom_mafs: np.ndarray,
    *,
    exclude_intervals: Sequence[tuple[int, int]] = (),
    used_intervals: Sequence[tuple[int, int]] = (),
    min_bp: int = 0,
    max_bp: int = 10**12,
    span_tol: float = 0.25,
) -> dict[str, Any] | None:
    """Deterministically pick a contiguous marker window matched in span (`bp`), count `L`, and MAF."""
    pos = np.asarray(chrom_positions, dtype=np.int64)
    mafs = np.asarray(chrom_mafs, dtype=np.float64)
    n = len(pos)
    L = int(target_n_markers)
    if L < 2 or n < L:
        return None

    in_bounds = (pos >= int(min_bp)) & (pos <= int(max_bp))
    # Pre-mask excluded positions
    allowed = in_bounds.copy()
    for lo, hi in exclude_intervals:
        allowed &= ~((pos >= int(lo)) & (pos <= int(hi)))

    def _overlaps_used(lo: int, hi: int) -> bool:
        for ulo, uhi in used_intervals:
            if not (hi < ulo or lo > uhi):
                return True
        return False

    spans = pos[L - 1:] - pos[:n - L + 1]
    # Prefix sum of disallowed positions to check window cleanliness in O(1)
    bad_csum = np.r_[0, np.cumsum((~allowed).astype(np.int64))]
    clean_win = (bad_csum[L:] - bad_csum[:n - L + 1]) == 0
    tgt = float(max(target_span_bp, 1))

    for tol, allow_used in ((span_tol, False), (0.50, False), (span_tol, True), (0.50, True), (1.00, True)):
        ok = clean_win & (np.abs(spans - tgt) <= tol * tgt)
        cand_ix = np.flatnonzero(ok)
        if len(cand_ix) == 0:
            continue
        best_cost = float("inf")
        best_i0 = -1
        best_med_maf = 0.0
        for i0 in cand_ix:
            lo = int(pos[i0])
            hi = int(pos[i0 + L - 1])
            if (not allow_used) and _overlaps_used(lo, hi):
                continue
            w = float(max(hi - lo, 1))
            mm = float(np.median(mafs[i0:i0 + L]))
            cost = abs(math.log(w / tgt)) + 2.0 * abs(mm - float(target_med_maf))
            if cost < best_cost:
                best_cost = cost
                best_i0 = int(i0)
                best_med_maf = mm
        if best_i0 >= 0:
            return {
                "start_idx": best_i0,
                "end_idx": best_i0 + L,
                "start_bp": int(pos[best_i0]),
                "end_bp": int(pos[best_i0 + L - 1]),
                "span_bp": int(pos[best_i0 + L - 1] - pos[best_i0]),
                "n_markers": L,
                "median_maf": round(best_med_maf, 4),
                "tol_used": tol,
                "reused_overlap": allow_used,
            }
    return None


def _pair_corr_hemizygous(mat: np.ndarray, i: int, j: int, *, min_obs: int = 100) -> tuple[float, int]:
    """Pearson r between two binary rows with `-1` missingness."""
    a = mat[i]
    b = mat[j]
    ok = (a >= 0) & (b >= 0)
    n = int(ok.sum())
    if n < min_obs:
        return 0.0, n
    xa = a[ok].astype(np.float64)
    xb = b[ok].astype(np.float64)
    va = xa.var()
    vb = xb.var()
    if va <= 1e-12 or vb <= 1e-12:
        return 0.0, n
    r = float(((xa - xa.mean()) * (xb - xb.mean())).mean() / math.sqrt(va * vb))
    return r, n


def _z_assoc_hemizygous(y: np.ndarray, x: np.ndarray, *, min_obs: int = 50) -> tuple[float, int]:
    """Standardized correlation `z = r * sqrt(n)` on non-missing hemizygous calls."""
    ok = (y >= 0) & (x >= 0)
    n = int(ok.sum())
    if n < min_obs:
        return 0.0, n
    yy = y[ok].astype(np.float64)
    xx = x[ok].astype(np.float64)
    vy = yy.var()
    vx = xx.var()
    if vy <= 1e-12 or vx <= 1e-12:
        return 0.0, n
    r = float(((yy - yy.mean()) * (xx - xx.mean())).mean() / math.sqrt(vy * vx))
    return r * math.sqrt(float(n)), n


def discover_hemizygous_branched_families(
    draws_r0: np.ndarray,
    draws_r1: np.ndarray,
    draws_r2: np.ndarray,
    positions: np.ndarray,
    cm_pos: np.ndarray,
    *,
    min_maf: float = 0.03,
    max_maf: float = 0.25,
    min_call_rate: float = 0.60,
    max_bp: int = 500_000,
    max_cm: float = 0.50,
    min_pair_r: float = 0.25,
    min_branch_n: int = 10,
    max_incompat: float = 0.50,
    min_core_z: float = 3.0,
) -> dict[str, Any]:
    """Discover competing two-branch families on hemizygous `Roles 0+1` males and evaluate on `Role 2`.

    Inputs `draws_r0`, `draws_r1`, `draws_r2` have shape `(M, N_r)` in `{-1, 0, 1}` (oriented as
    first-allele draw before minor-allele orientation inside `Roles 0+1`).
    """
    pos = np.asarray(positions, dtype=np.int64)
    cm = np.asarray(cm_pos, dtype=np.float64)
    M = len(pos)
    d01 = np.hstack((draws_r0, draws_r1))
    obs01 = d01 >= 0
    call_rate = obs01.mean(axis=1)
    n_obs01 = obs01.sum(axis=1)
    p1_01 = np.where(n_obs01 > 0, (d01 == 1).sum(axis=1) / np.maximum(n_obs01, 1), 0.0)
    minor_is_1 = p1_01 <= 0.5
    maf01 = np.where(minor_is_1, p1_01, 1.0 - p1_01)

    elig_idx = np.flatnonzero((call_rate >= min_call_rate) & (maf01 >= min_maf) & (maf01 <= max_maf))
    if len(elig_idx) < 4:
        return {"n_eligible_markers": int(len(elig_idx)), "n_components": 0, "n_nominated": 0, "n_replicated": 0, "loci": []}

    # Orient strictly using Roles 0+1 minor allele (1 = minor)
    def _orient(mat: np.ndarray) -> np.ndarray:
        sub = mat[elig_idx]
        m1 = minor_is_1[elig_idx][:, None]
        return np.where(sub < 0, -1, np.where(m1, sub, 1 - sub)).astype(np.int8)

    o0 = _orient(draws_r0)
    o1 = _orient(draws_r1)
    o2 = _orient(draws_r2)
    o01 = np.hstack((o0, o1))
    epos = pos[elig_idx]
    ecm = cm[elig_idx]
    E = len(elig_idx)

    # Build positive-LD adjacency graph across pairs within (max_bp, max_cm) in BOTH Role 0 and Role 1
    adj: list[list[int]] = [[] for _ in range(E)]
    for i in range(E):
        pi_bp = int(epos[i])
        pi_cm = float(ecm[i])
        j = i + 1
        while j < E and (int(epos[j]) - pi_bp) <= max_bp:
            if (float(ecm[j]) - pi_cm) <= max_cm:
                r0, _ = _pair_corr_hemizygous(o0, i, j, min_obs=150)
                if r0 >= min_pair_r:
                    r1, _ = _pair_corr_hemizygous(o1, i, j, min_obs=150)
                    if r1 >= min_pair_r:
                        adj[i].append(j)
                        adj[j].append(i)
            j += 1

    # Connected components of size >= 4
    seen = [False] * E
    comps: list[list[int]] = []
    for i in range(E):
        if seen[i] or not adj[i]:
            continue
        stack = [i]
        seen[i] = True
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
        if len(comp) >= 4:
            comp.sort()
            comps.append(comp)

    # Search each component for competing two-branch families (C, A, B) strictly on Roles 0+1
    raw_cands: list[dict[str, Any]] = []
    for comp in comps:
        # Cap local search to top 24 highest-degree markers inside a giant component
        nodes = sorted(comp, key=lambda u: (-len(adj[u]), u))[:24]
        nodes.sort()
        best_cand: dict[str, Any] | None = None
        # Candidate 2-marker cores (adjacent/linked pairs in nodes)
        node_set = set(nodes)
        core_pairs = []
        for idx_i, u in enumerate(nodes):
            for v in adj[u]:
                if v > u and v in node_set:
                    core_pairs.append((u, v))
        # Prioritize pairs with highest joint core carrier count (at least 30 in Roles 0+1)
        scored_cores = []
        for u, v in core_pairs:
            c01 = (o01[u] == 1) & (o01[v] == 1)
            nc = int(c01.sum())
            if nc >= 30:
                scored_cores.append((nc, u, v))
        scored_cores.sort(reverse=True)

        for _, c1, c2 in scored_cores[:25]:
            c_mask0 = (o0[c1] == 1) & (o0[c2] == 1)
            c_mask1 = (o1[c1] == 1) & (o1[c2] == 1)
            c_mask01 = (o01[c1] == 1) & (o01[c2] == 1)
            c_bin0 = np.where((o0[c1] >= 0) & (o0[c2] >= 0), c_mask0.astype(np.int8), -1)
            c_bin1 = np.where((o1[c1] >= 0) & (o1[c2] >= 0), c_mask1.astype(np.int8), -1)

            # Find component markers positively associated with core in BOTH Role 0 and Role 1
            ext_pool = []
            for u in nodes:
                if u == c1 or u == c2:
                    continue
                z0, _ = _z_assoc_hemizygous(o0[u], c_bin0, min_obs=150)
                if z0 < min_core_z:
                    continue
                z1, _ = _z_assoc_hemizygous(o1[u], c_bin1, min_obs=150)
                if z1 < min_core_z:
                    continue
                # Must not be trivially fixed (>= 0.90) on core
                u_on_c = o01[u, c_mask01]
                u_obs = u_on_c >= 0
                if int(u_obs.sum()) < 25:
                    continue
                freq_on_c = float((u_on_c[u_obs] == 1).mean())
                if 0.08 <= freq_on_c <= 0.88:
                    ext_pool.append(u)

            if len(ext_pool) < 2:
                continue

            # Find strongest mutually exclusive pair (a0, b0) on core carriers in Roles 0+1
            for ia in range(len(ext_pool)):
                a0 = ext_pool[ia]
                for ib in range(ia + 1, len(ext_pool)):
                    b0 = ext_pool[ib]
                    # Check both roles individually (negative association on core) and combined Roles 0+1
                    ok_pair = True
                    for om, cmask in ((o0, c_mask0), (o1, c_mask1)):
                        sub_a = om[a0, cmask]
                        sub_b = om[b0, cmask]
                        both = (sub_a >= 0) & (sub_b >= 0)
                        nb = int(both.sum())
                        if nb < 15:
                            ok_pair = False
                            break
                        na1 = int((sub_a[both] == 1).sum())
                        nb1 = int((sub_b[both] == 1).sum())
                        nab = int(((sub_a[both] == 1) & (sub_b[both] == 1)).sum())
                        exp_ab = (na1 * nb1) / float(nb)
                        if nab >= exp_ab:
                            ok_pair = False
                            break
                    if not ok_pair:
                        continue

                    sa = o01[a0, c_mask01]
                    sb = o01[b0, c_mask01]
                    both = (sa >= 0) & (sb >= 0)
                    nt = int(both.sum())
                    a_only = int(((sa[both] == 1) & (sb[both] == 0)).sum())
                    b_only = int(((sa[both] == 0) & (sb[both] == 1)).sum())
                    ab_both = int(((sa[both] == 1) & (sb[both] == 1)).sum())
                    c_zero = int(((sa[both] == 0) & (sb[both] == 0)).sum())
                    if a_only < min_branch_n or b_only < min_branch_n:
                        continue
                    exp_ab = ((a_only + ab_both) * (b_only + ab_both)) / float(max(nt, 1))
                    incompat = ab_both / max(exp_ab, 1e-6)
                    if incompat > max_incompat:
                        continue
                    _, fp01 = fisher_exact([[ab_both, a_only], [b_only, c_zero]], alternative="less")
                    if fp01 > 0.005:
                        continue

                    # Expand A and B with strongly co-segregating extension markers inside ext_pool
                    a_set = [a0]
                    b_set = [b0]
                    for u in ext_pool:
                        if u == a0 or u == b0:
                            continue
                        su = o01[u, c_mask01]
                        ok_u = both & (su >= 0)
                        if int(ok_u.sum()) < 25:
                            continue
                        ma_u = ok_u & (sa == 1) & (sb == 0)
                        mb_u = ok_u & (sb == 1) & (sa == 0)
                        if int(ma_u.sum()) < 8 or int(mb_u.sum()) < 8:
                            continue
                        fa = float((su[ma_u] == 1).mean())
                        fb = float((su[mb_u] == 1).mean())
                        if fa >= 0.80 and fb <= 0.15:
                            a_set.append(u)
                        elif fb >= 0.80 and fa <= 0.15:
                            b_set.append(u)
                    a_set.sort()
                    b_set.sort()
                    # Canonical branch ordering by lower bp of first marker
                    if epos[b_set[0]] < epos[a_set[0]]:
                        a_set, b_set = b_set, a_set
                    c_set = sorted([c1, c2])
                    all_u = sorted(c_set + a_set + b_set)
                    score = -math.log10(max(float(fp01), 1e-300))
                    if best_cand is None or score > best_cand["disc_score"]:
                        best_cand = {
                            "core_elig": c_set,
                            "a_elig": a_set,
                            "b_elig": b_set,
                            "core_raw": [int(elig_idx[u]) for u in c_set],
                            "a_raw": [int(elig_idx[u]) for u in a_set],
                            "b_raw": [int(elig_idx[u]) for u in b_set],
                            "core_minor_is_1": [bool(minor_is_1[elig_idx[u]]) for u in c_set],
                            "a_minor_is_1": [bool(minor_is_1[elig_idx[u]]) for u in a_set],
                            "b_minor_is_1": [bool(minor_is_1[elig_idx[u]]) for u in b_set],
                            "start_bp": int(epos[all_u[0]]),
                            "end_bp": int(epos[all_u[-1]]),
                            "span_cm": round(float(ecm[all_u[-1]] - ecm[all_u[0]]), 4),
                            "disc_score": round(score, 4),
                            "disc_fisher_p": float(fp01),
                            "disc_counts_01": {"a_only": a_only, "b_only": b_only, "ab": ab_both, "c0": c_zero, "incompat": round(incompat, 4)},
                        }
        if best_cand is not None:
            raw_cands.append(best_cand)

    # Merge overlapping nominated intervals (greedy by highest disc_score, preserving disjoint loci)
    raw_cands.sort(key=lambda r: (-r["disc_score"], r["start_bp"]))
    nominated: list[dict[str, Any]] = []
    for c in raw_cands:
        if any(not (c["end_bp"] < k["start_bp"] or c["start_bp"] > k["end_bp"]) for k in nominated):
            continue
        nominated.append(c)
    nominated.sort(key=lambda r: r["start_bp"])

    # Held-out Role 2 evaluation on frozen nominated loci
    p_eval: list[float] = []
    for cand in nominated:
        ce = cand["core_elig"]
        ae = cand["a_elig"]
        be = cand["b_elig"]
        c_ok = (o2[ce] >= 0).all(axis=0) & (o2[ce] == 1).all(axis=0)
        a_obs = (o2[ae] >= 0).all(axis=0)
        b_obs = (o2[be] >= 0).all(axis=0)
        ev = c_ok & a_obs & b_obs
        a_hit = (o2[ae] == 1).all(axis=0)
        a_zer = (o2[ae] == 0).all(axis=0)
        b_hit = (o2[be] == 1).all(axis=0)
        b_zer = (o2[be] == 0).all(axis=0)
        a_o = int((ev & a_hit & b_zer).sum())
        b_o = int((ev & b_hit & a_zer).sum())
        ab_o = int((ev & a_hit & b_hit).sum())
        c0_o = int((ev & a_zer & b_zer).sum())
        # For exact 2x2 Fisher mutual exclusion on Role 2 core carriers:
        # classify any non-A-full as 0 and any A-full as 1 (strict)
        a_any_full = ev & a_hit
        b_any_full = ev & b_hit
        t11 = int((a_any_full & b_any_full).sum())
        t10 = int((a_any_full & (~b_any_full)).sum())
        t01 = int(((~a_any_full) & b_any_full).sum())
        t00 = int(((~a_any_full) & (~b_any_full) & ev).sum())
        n_ev = t11 + t10 + t01 + t00
        if n_ev >= 5 and (t11 + t10) > 0 and (t11 + t01) > 0:
            _, fp2 = fisher_exact([[t11, t10], [t01, t00]], alternative="less")
            exp2 = ((t11 + t10) * (t11 + t01)) / float(n_ev)
            inc2 = t11 / max(exp2, 1e-6)
        else:
            fp2 = 1.0
            inc2 = float("nan")
        cand["eval_r2"] = {
            "n_core_obs": n_ev,
            "a_only_strict": a_o,
            "b_only_strict": b_o,
            "ab_strict": ab_o,
            "c0_strict": c0_o,
            "incompat_r2": round(inc2, 4) if math.isfinite(inc2) else None,
            "fisher_p_r2": round(float(fp2), 6),
        }
        p_eval.append(float(fp2))

    holm_p = holm_adjust(p_eval)
    for cand, q in zip(nominated, holm_p, strict=True):
        cand["eval_r2"]["holm_p_r2"] = round(float(q), 6)
        cand["replicated_r2"] = bool(q <= 0.05 and cand["eval_r2"]["a_only_strict"] >= 3 and cand["eval_r2"]["b_only_strict"] >= 3)

    return {
        "n_eligible_markers": int(len(elig_idx)),
        "n_components": len(comps),
        "n_nominated": len(nominated),
        "n_replicated": sum(1 for c in nominated if c["replicated_r2"]),
        "loci": nominated,
    }


def summarize_quantiles(values: Sequence[float | None]) -> dict[str, Any]:
    """Return exact descriptive quantiles over finite numeric values."""
    arr = np.array([float(v) for v in values if v is not None and math.isfinite(float(v))], dtype=np.float64)
    if len(arr) == 0:
        return {"n": 0}
    return {
        "n": int(len(arr)),
        "min": round(float(arr.min()), 4),
        "p10": round(float(np.quantile(arr, 0.10)), 4),
        "p25": round(float(np.quantile(arr, 0.25)), 4),
        "median": round(float(np.median(arr)), 4),
        "p75": round(float(np.quantile(arr, 0.75)), 4),
        "p90": round(float(np.quantile(arr, 0.90)), 4),
        "max": round(float(arr.max()), 4),
        "mean": round(float(arr.mean()), 4),
    }
