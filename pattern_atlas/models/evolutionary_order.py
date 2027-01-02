"""Pure numerical models for evolutionary-order rooting and closed family biographies.

Operates strictly on supplied NumPy arrays and plain records with zero I/O or study pins:
- Outgroup-polarized branch-private derived allele decomposition (Layer 1).
- Convergent multi-clock evolutionary polarity separating branching topology (`bifurcating`,
  `nested`) from relative clonal age (`A_younger`, `B_younger`, `symmetric`) and archaic
  introgression (Layer 2), with donor-clustered permutation tests.
- Exact Wald-Wolfowitz spatial runs test and classification of recurring partial/intermediate
  and core-only haplotypes into ancestral trunk precursors, mutational nested precursors,
  single-crossover recombinants, spatially clipped partials, or conserved third lineages (Layer 3).
- Pseudohaploid compound-heterozygote baseline expectations and within-stratum date permutation
  tests for Holocene sub-clade emergence and flanking haplotype decay (Layer 4).
- Deterministic rule-based biography closure synthesis (Layer 5).
"""
from __future__ import annotations

from collections import Counter, defaultdict
import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.stats import fisher_exact, poisson, rankdata

from .sampling import deterministic_seed


def holm_adjust(p_values: Sequence[float]) -> list[float]:
    """Exact step-down Holm-Bonferroni adjusted p-values preserving input order."""
    m = len(p_values)
    if m == 0:
        return []
    indexed = sorted(enumerate(float(p) for p in p_values), key=lambda kv: (kv[1], kv[0]))
    adj = [1.0] * m
    running = 0.0
    for rank, (orig_i, pval) in enumerate(indexed):
        val = min(1.0, pval * float(m - rank))
        running = max(running, val)
        adj[orig_i] = running
    return adj


def exact_binary_runs_pvalue(seq: Sequence[int]) -> dict[str, Any]:
    """Exact one-sided Wald-Wolfowitz runs test for spatial clustering (`P(R <= R_obs)`).

    Returns number of runs `n_runs`, `n_ones`, `n_zeros`, exact combinatorial `p_clustered`,
    and whether the sequence is a single prefix/suffix (`n_runs == 2`) or single contiguous
    interior block (`n_runs == 3`).
    """
    arr = [1 if int(v) != 0 else 0 for v in seq]
    n = len(arr)
    k = sum(arr)
    m = n - k
    if n == 0 or k == 0 or m == 0:
        return {
            "n": n,
            "n_ones": k,
            "n_zeros": m,
            "n_runs": 1 if n > 0 else 0,
            "p_clustered": 1.0,
            "is_prefix_or_suffix": False,
        }
    n_runs = 1 + sum(1 for i in range(1, n) if arr[i] != arr[i - 1])
    total = math.comb(n, k)
    ways = 0
    for r in range(2, n_runs + 1):
        if r % 2 == 0:
            t = r // 2
            if t <= k and t <= m:
                ways += 2 * math.comb(k - 1, t - 1) * math.comb(m - 1, t - 1)
        else:
            t = (r - 1) // 2
            if (t + 1) <= k and t <= m:
                ways += math.comb(k - 1, t) * math.comb(m - 1, t - 1)
            if t <= k and (t + 1) <= m:
                ways += math.comb(k - 1, t - 1) * math.comb(m - 1, t)
    p_val = min(1.0, ways / float(total))
    return {
        "n": n,
        "n_ones": k,
        "n_zeros": m,
        "n_runs": n_runs,
        "p_clustered": round(float(p_val), 6),
        "is_prefix_or_suffix": bool(n_runs == 2),
    }


def _mean_pairwise_hamming(mat: np.ndarray) -> float:
    """Exact O(L) mean pairwise Hamming mismatch rate across binary columns of shape `(L, N)`."""
    L, N = mat.shape
    if L == 0 or N < 2:
        return float("nan")
    k = mat.sum(axis=1, dtype=np.float64)
    return float(np.mean(2.0 * k * (float(N) - k) / (float(N) * float(N - 1))))


def _top1_haplotype_share(mat: np.ndarray) -> tuple[float, int, str]:
    """Return `(share, copies, bitstring)` of the most frequent exact haplotype column."""
    L, N = mat.shape
    if L == 0 or N == 0:
        return 0.0, 0, ""
    counts = Counter(mat[:, i].tobytes() for i in range(N))
    key, cnt = counts.most_common(1)[0]
    arr = np.frombuffer(key, dtype=np.int8)
    pat = "".join("1" if int(v) == 1 else "0" for v in arr)
    return float(cnt) / float(N), int(cnt), pat


def _donor_clustered_pi_permutation(
    mat: np.ndarray,
    mask_a: np.ndarray,
    mask_b: np.ndarray,
    donor_ids: Sequence[int],
    *,
    n_perm: int = 1000,
    seed_label: str = "donor-pi",
) -> float:
    """Two-sided donor-clustered permutation test for `|pi_A - pi_B|`.

    Preserves diploid donor pairing: donors carrying only A (1 or 2 copies) and donors carrying
    only B (1 or 2 copies) are shuffled as intact donor units, while compound A/B heterozygote
    donors randomly flip their A/B chromosome assignment 50/50.
    """
    a_idx = np.flatnonzero(mask_a)
    b_idx = np.flatnonzero(mask_b)
    if len(a_idx) < 2 or len(b_idx) < 2:
        return float("nan")
    pi_a = _mean_pairwise_hamming(mat[:, a_idx])
    pi_b = _mean_pairwise_hamming(mat[:, b_idx])
    obs_diff = abs(pi_a - pi_b)
    if n_perm <= 0:
        return float("nan")

    by_donor: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for i in a_idx:
        by_donor[int(donor_ids[int(i)])].append((int(i), 0))
    for i in b_idx:
        by_donor[int(donor_ids[int(i)])].append((int(i), 1))

    pure_units: list[tuple[np.ndarray, int]] = []  # (col_sum_vector, n_copies)
    pure_n_a = 0
    het_pairs: list[tuple[np.ndarray, np.ndarray]] = []  # (vec_0, vec_1)

    for items in by_donor.values():
        labels = {lb for _, lb in items}
        if len(labels) == 1:
            cols = [idx for idx, _ in items]
            lb = items[0][1]
            pure_units.append((mat[:, cols].sum(axis=1, dtype=np.int32), len(cols)))
            if lb == 0:
                pure_n_a += 1
        else:
            a_cols = [idx for idx, lb in items if lb == 0]
            b_cols = [idx for idx, lb in items if lb == 1]
            het_pairs.append((mat[:, a_cols].sum(axis=1, dtype=np.int32), mat[:, b_cols].sum(axis=1, dtype=np.int32)))

    n_pure = len(pure_units)
    if n_pure == 0 and not het_pairs:
        return 1.0
    pure_vecs = np.stack([u[0] for u in pure_units], axis=0) if n_pure > 0 else np.zeros((0, mat.shape[0]), dtype=np.int32)
    pure_cnts = np.array([u[1] for u in pure_units], dtype=np.int32) if n_pure > 0 else np.zeros(0, dtype=np.int32)
    tot_sum = mat[:, np.concatenate([a_idx, b_idx])].sum(axis=1, dtype=np.int32)
    tot_n = int(len(a_idx) + len(b_idx))

    rng = np.random.default_rng(deterministic_seed(seed_label))
    hits = 0
    n_het = len(het_pairs)
    het_v0 = np.stack([p[0] for p in het_pairs], axis=0) if n_het > 0 else None
    het_v1 = np.stack([p[1] for p in het_pairs], axis=0) if n_het > 0 else None
    het_n = n_het  # each het donor contributes 1 copy to A and 1 to B (standard diploid)

    for _ in range(n_perm):
        sum_a = np.zeros(mat.shape[0], dtype=np.int32)
        n_a = 0
        if n_pure > 0 and pure_n_a > 0:
            pick = rng.choice(n_pure, size=pure_n_a, replace=False)
            sum_a += pure_vecs[pick].sum(axis=0)
            n_a += int(pure_cnts[pick].sum())
        if n_het > 0:
            assert het_v0 is not None and het_v1 is not None
            flip = rng.integers(0, 2, size=n_het)
            sum_a += np.where(flip[:, None] == 0, het_v0, het_v1).sum(axis=0)
            n_a += het_n
        n_b = tot_n - n_a
        if n_a < 2 or n_b < 2:
            continue
        sum_b = tot_sum - sum_a
        pa = float(np.mean(2.0 * sum_a * (n_a - sum_a) / (float(n_a) * float(n_a - 1))))
        pb = float(np.mean(2.0 * sum_b * (n_b - sum_b) / (float(n_b) * float(n_b - 1))))
        if abs(pa - pb) >= obs_diff - 1e-12:
            hits += 1
    return float((hits + 1) / (n_perm + 1))


def score_evolutionary_polarity(
    hap_a_match: np.ndarray,
    anc_is_a: np.ndarray,
    is_flank: Sequence[bool],
    mask_a: np.ndarray,
    mask_b: np.ndarray,
    superpops: Sequence[str],
    donor_ids: Sequence[int],
    *,
    archaic_der_low_afr: Sequence[bool] | None = None,
    archaic_lineage: Sequence[int] | None = None,
    n_perm: int = 1000,
    seed_label: str = "polarity",
) -> dict[str, Any]:
    """Evaluate rooted topology, three-clock clonal age polarity, and archaic status.

    Parameters
    ----------
    hap_a_match : (L, H) int8 in {0, 1}, where 1 = Branch A-favored allele.
    anc_is_a : (L,) int8 in {-1, 0, 1}, where 1 means A-favored allele is ancestral (so 0 is
        derived), 0 means A-favored allele is derived, and -1 is unpolarized.
    is_flank : length-L bool (True for flanking markers outside original defining span).
    mask_a, mask_b : (H,) bool masks of living Branch A and Branch B chromosomes.
    superpops : length-H superpopulation labels (`"AFR"`, `"EUR"`, ...).
    donor_ids : length-H integer donor IDs preserving diploid chromosome pairs.
    archaic_der_low_afr : optional length-L bool (site is EPO-polarized, p_AFR_der < 0.02, and
        derived allele carried by primary Neanderthal/Denisovan genomes).
    archaic_lineage : optional length-L int8 (`0=none, 1=nean, 2=den, 3=shared`).
    """
    mat = np.asarray(hap_a_match, dtype=np.int8)
    anc = np.asarray(anc_is_a, dtype=np.int8)
    flk = np.asarray(is_flank, dtype=bool)
    ma = np.asarray(mask_a, dtype=bool)
    mb = np.asarray(mask_b, dtype=bool)
    sp = np.asarray(superpops)
    L, H = mat.shape

    na = int(ma.sum())
    nb = int(mb.sum())
    if L == 0 or na == 0 or nb == 0:
        return {
            "n_aligned": L,
            "n_polarized": int((anc >= 0).sum()),
            "n_polarized_interior": int(((anc >= 0) & (~flk)).sum()) if L > 0 else 0,
            "n_diff_polarized": 0,
            "n_a": na,
            "n_b": nb,
            "n_priv_der_a": 0,
            "n_priv_der_b": 0,
            "n_priv_der_a_int": 0,
            "n_priv_der_b_int": 0,
            "n_shared_der_trunk": 0,
            "n_shared_anc_bg": 0,
            "med_der_diff_a": None,
            "med_der_diff_b": None,
            "delta_der_diff": None,
            "delta_der_diff_int": None,
            "med_der_all_a": None,
            "med_der_all_b": None,
            "delta_der_all": None,
            "pi_a": None,
            "pi_b": None,
            "pi_perm_p": None,
            "top1_share_a": None,
            "top1_copies_a": 0,
            "top1_pattern_a": "",
            "top1_share_b": None,
            "top1_copies_b": 0,
            "top1_pattern_b": "",
            "flank_hom_a": None,
            "flank_hom_b": None,
            "afr_copies_a": 0,
            "afr_copies_b": 0,
            "afr_share_a": None,
            "afr_share_b": None,
            "afr_fisher_p": None,
            "n_arch_der_low_afr_a": 0,
            "n_arch_der_low_afr_b": 0,
            "arch_lineage_a": {},
            "arch_lineage_b": {},
            "archaic_status": "modern_human_derived",
            "split_topology": "undifferentiated_or_unpolarized",
            "age_polarity": "both_deep_or_symmetric",
            "clocks_a_younger": [],
            "clocks_b_younger": [],
            "priv_a_indices": [],
            "priv_b_indices": [],
            "trunk_indices": [],
            "p_der_a": [None] * L,
            "p_der_b": [None] * L,
            "p_der_bg": [None] * L,
            "p_der_afr": [None] * L,
        }

    # Build derived-allele matrix `(L, H)` in `{-1, 0, 1}`
    pol = anc >= 0
    hap_der = np.full((L, H), -1, dtype=np.int8)
    hap_der[anc == 0] = mat[anc == 0]
    hap_der[anc == 1] = 1 - mat[anc == 1]

    p_der_a = np.where(pol, hap_der[:, ma].mean(axis=1), np.nan)
    p_der_b = np.where(pol, hap_der[:, mb].mean(axis=1), np.nan)
    bg_mask = (~ma) & (~mb)
    p_der_bg = np.where(pol, hap_der[:, bg_mask].mean(axis=1), np.nan) if bg_mask.any() else np.full(L, np.nan)
    afr_mask = sp == "AFR"
    p_der_afr = np.where(pol, hap_der[:, afr_mask].mean(axis=1), np.nan) if afr_mask.any() else np.full(L, np.nan)

    # Marker-level evolutionary roles
    priv_a = pol & (p_der_a >= 0.70) & (p_der_b <= 0.15) & ((p_der_a - p_der_b) >= 0.55)
    priv_b = pol & (p_der_b >= 0.70) & (p_der_a <= 0.15) & ((p_der_b - p_der_a) >= 0.55)
    trunk = pol & (p_der_a >= 0.70) & (p_der_b >= 0.70)
    shared_anc = pol & (p_der_a <= 0.15) & (p_der_b <= 0.15)
    diff_pol = pol & (np.abs(p_der_a - p_der_b) >= 0.25)

    n_pol = int(pol.sum())
    n_pol_int = int((pol & (~flk)).sum())
    n_priv_a = int(priv_a.sum())
    n_priv_b = int(priv_b.sum())
    n_priv_a_int = int((priv_a & (~flk)).sum())
    n_priv_b_int = int((priv_b & (~flk)).sum())
    n_trunk = int(trunk.sum())
    n_diff_pol = int(diff_pol.sum())

    # Clock 1: Derived burden on branch-differentiating polarized markers (and all polarized)
    if n_diff_pol > 0:
        med_der_diff_a = float(np.median(hap_der[diff_pol][:, ma].mean(axis=0)))
        med_der_diff_b = float(np.median(hap_der[diff_pol][:, mb].mean(axis=0)))
        delta_der_diff = med_der_diff_b - med_der_diff_a
    else:
        med_der_diff_a = med_der_diff_b = delta_der_diff = float("nan")

    if n_pol > 0:
        med_der_all_a = float(np.median(hap_der[pol][:, ma].mean(axis=0)))
        med_der_all_b = float(np.median(hap_der[pol][:, mb].mean(axis=0)))
        delta_der_all = med_der_all_b - med_der_all_a
    else:
        med_der_all_a = med_der_all_b = delta_der_all = float("nan")

    diff_int = diff_pol & (~flk)
    if diff_int.any():
        delta_der_diff_int = float(
            np.median(hap_der[diff_int][:, mb].mean(axis=0))
            - np.median(hap_der[diff_int][:, ma].mean(axis=0))
        )
    else:
        delta_der_diff_int = float("nan")

    # Clock 2: Internal haplotype diversity, monomorphism, and flanking homogeneity
    pi_a = _mean_pairwise_hamming(mat[:, ma])
    pi_b = _mean_pairwise_hamming(mat[:, mb])
    pi_perm_p = _donor_clustered_pi_permutation(
        mat, ma, mb, donor_ids, n_perm=n_perm, seed_label=f"{seed_label}|pi"
    )
    top1_a, top1_cnt_a, top1_pat_a = _top1_haplotype_share(mat[:, ma])
    top1_b, top1_cnt_b, top1_pat_b = _top1_haplotype_share(mat[:, mb])

    flk_hom_a = flk_hom_b = float("nan")
    if int(flk.sum()) >= 3:
        flk_hom_a = 1.0 - _mean_pairwise_hamming(mat[flk][:, ma]) if na >= 2 else float("nan")
        flk_hom_b = 1.0 - _mean_pairwise_hamming(mat[flk][:, mb]) if nb >= 2 else float("nan")

    # Clock 3: African root share (jointly interpreted with derived burden & archaic status)
    afr_a = int((ma & afr_mask).sum())
    afr_b = int((mb & afr_mask).sum())
    afr_share_a = float(afr_a) / float(na)
    afr_share_b = float(afr_b) / float(nb)
    _, afr_fisher_p = fisher_exact([[afr_a, na - afr_a], [afr_b, nb - afr_b]], alternative="two-sided")

    # Clock 4: Archaic introgression per branch (low-AFR archaic-derived markers)
    n_arch_a = n_arch_b = 0
    arch_a_lin = Counter()
    arch_b_lin = Counter()
    lin_names = {1: "nean", 2: "den", 3: "shared"}
    if archaic_der_low_afr is not None:
        arch_arr = np.asarray(archaic_der_low_afr, dtype=bool)
        lin_arr = np.asarray(archaic_lineage, dtype=np.int8) if archaic_lineage is not None else np.zeros(L, dtype=np.int8)
        a_arch_mask = pol & arch_arr & (p_der_a >= 0.50) & (p_der_b <= 0.15)
        b_arch_mask = pol & arch_arr & (p_der_b >= 0.50) & (p_der_a <= 0.15)
        n_arch_a = int(a_arch_mask.sum())
        n_arch_b = int(b_arch_mask.sum())
        for idx in np.flatnonzero(a_arch_mask):
            arch_a_lin[lin_names.get(int(lin_arr[idx]), "other")] += 1
        for idx in np.flatnonzero(b_arch_mask):
            arch_b_lin[lin_names.get(int(lin_arr[idx]), "other")] += 1

    if n_arch_a >= 2 and n_arch_a >= 2 * n_arch_b:
        archaic_status = "archaic_A"
    elif n_arch_b >= 2 and n_arch_b >= 2 * n_arch_a:
        archaic_status = "archaic_B"
    elif n_arch_a >= 2 and n_arch_b >= 2:
        archaic_status = "archaic_both"
    elif max(n_arch_a, n_arch_b) == 1:
        archaic_status = "single_archaic_site_note"
    else:
        archaic_status = "modern_human_derived"

    # Pre-registered Topology Classification (split_topology)
    if n_priv_a >= 2 and n_priv_b >= 2:
        split_topology = "bifurcating_sisters"
    elif n_priv_b >= 2 and n_priv_a <= 1 and np.isfinite(delta_der_diff) and delta_der_diff >= 0.15:
        split_topology = "nested_B_from_A"
    elif n_priv_a >= 2 and n_priv_b <= 1 and np.isfinite(delta_der_diff) and delta_der_diff <= -0.15:
        split_topology = "nested_A_from_B"
    else:
        split_topology = "undifferentiated_or_unpolarized"

    # Pre-registered Three-Clock Relative Age Polarity (`age_polarity`)
    votes_a_younger: list[str] = []
    votes_b_younger: list[str] = []

    # Clock 1: derived burden
    if np.isfinite(delta_der_diff) and n_diff_pol >= 2:
        if delta_der_diff >= 0.15:
            votes_b_younger.append("derived_burden")
        elif delta_der_diff <= -0.15:
            votes_a_younger.append("derived_burden")

    # Clock 2: clonal diversity / monomorphism
    b_more_clonal = (
        (np.isfinite(pi_a) and np.isfinite(pi_b) and np.isfinite(pi_perm_p)
         and pi_perm_p <= 0.01 and pi_a >= 2.0 * max(pi_b, 1e-6))
        or (top1_b >= 0.50 and (top1_b - top1_a) >= 0.25)
    )
    a_more_clonal = (
        (np.isfinite(pi_a) and np.isfinite(pi_b) and np.isfinite(pi_perm_p)
         and pi_perm_p <= 0.01 and pi_b >= 2.0 * max(pi_a, 1e-6))
        or (top1_a >= 0.50 and (top1_a - top1_b) >= 0.25)
    )
    if b_more_clonal and not a_more_clonal:
        votes_b_younger.append("clonal_diversity")
    elif a_more_clonal and not b_more_clonal:
        votes_a_younger.append("clonal_diversity")

    # Clock 3: African root asymmetry
    if afr_fisher_p <= 0.01:
        if afr_share_a >= 0.15 and afr_share_b <= 0.05:
            votes_b_younger.append("african_root")
        elif afr_share_b >= 0.15 and afr_share_a <= 0.05:
            votes_a_younger.append("african_root")

    if len(votes_b_younger) >= 2 and len(votes_a_younger) == 0:
        age_polarity = "B_younger_expansion"
    elif len(votes_a_younger) >= 2 and len(votes_b_younger) == 0:
        age_polarity = "A_younger_expansion"
    elif len(votes_a_younger) >= 1 and len(votes_b_younger) >= 1:
        age_polarity = "conflicting_clocks"
    else:
        age_polarity = "both_deep_or_symmetric"

    def _r(val: float, digits: int = 4) -> float | None:
        return round(float(val), digits) if np.isfinite(val) else None

    return {
        "n_aligned": L,
        "n_polarized": n_pol,
        "n_polarized_interior": n_pol_int,
        "n_diff_polarized": n_diff_pol,
        "n_a": na,
        "n_b": nb,
        "n_priv_der_a": n_priv_a,
        "n_priv_der_b": n_priv_b,
        "n_priv_der_a_int": n_priv_a_int,
        "n_priv_der_b_int": n_priv_b_int,
        "n_shared_der_trunk": n_trunk,
        "n_shared_anc_bg": int(shared_anc.sum()),
        "med_der_diff_a": _r(med_der_diff_a),
        "med_der_diff_b": _r(med_der_diff_b),
        "delta_der_diff": _r(delta_der_diff),
        "delta_der_diff_int": _r(delta_der_diff_int),
        "med_der_all_a": _r(med_der_all_a),
        "med_der_all_b": _r(med_der_all_b),
        "delta_der_all": _r(delta_der_all),
        "pi_a": _r(pi_a, 5),
        "pi_b": _r(pi_b, 5),
        "pi_perm_p": _r(pi_perm_p, 5),
        "top1_share_a": _r(top1_a),
        "top1_copies_a": top1_cnt_a,
        "top1_pattern_a": top1_pat_a,
        "top1_share_b": _r(top1_b),
        "top1_copies_b": top1_cnt_b,
        "top1_pattern_b": top1_pat_b,
        "flank_hom_a": _r(flk_hom_a),
        "flank_hom_b": _r(flk_hom_b),
        "afr_copies_a": afr_a,
        "afr_copies_b": afr_b,
        "afr_share_a": _r(afr_share_a),
        "afr_share_b": _r(afr_share_b),
        "afr_fisher_p": round(float(afr_fisher_p), 6),
        "n_arch_der_low_afr_a": n_arch_a,
        "n_arch_der_low_afr_b": n_arch_b,
        "arch_lineage_a": dict(sorted(arch_a_lin.items())),
        "arch_lineage_b": dict(sorted(arch_b_lin.items())),
        "archaic_status": archaic_status,
        "split_topology": split_topology,
        "age_polarity": age_polarity,
        "clocks_a_younger": votes_a_younger,
        "clocks_b_younger": votes_b_younger,
        "priv_a_indices": [int(i) for i in np.flatnonzero(priv_a)],
        "priv_b_indices": [int(i) for i in np.flatnonzero(priv_b)],
        "trunk_indices": [int(i) for i in np.flatnonzero(trunk)],
        "p_der_a": [None if not np.isfinite(x) else round(float(x), 4) for x in p_der_a],
        "p_der_b": [None if not np.isfinite(x) else round(float(x), 4) for x in p_der_b],
        "p_der_bg": [None if not np.isfinite(x) else round(float(x), 4) for x in p_der_bg],
        "p_der_afr": [None if not np.isfinite(x) else round(float(x), 4) for x in p_der_afr],
    }


def classify_intermediate_haplotype(
    hap_a_vec: np.ndarray,
    anc_is_a: np.ndarray,
    priv_a_indices: Sequence[int],
    priv_b_indices: Sequence[int],
    trunk_indices: Sequence[int],
    positions: Sequence[int],
    *,
    intact_thresh: float = 0.85,
) -> dict[str, Any]:
    """Classify one recurring non-canonical/intermediate haplotype using outgroup polarity and spatial runs.

    Distinguishes:
    - `ancestral_trunk_precursor`: ancestral at both A-private and B-private derived markers (`<= 15%` each).
    - `single_crossover_recombinant`: sharp spatial `A<->B` breakpoint across ordered markers.
    - `mutational_nested_precursor_A` / `_B`: carries `>= 2` derived alleles of one branch (`<= 10%` rival),
      spatially interspersed (`n_runs >= 4`, `runs_p > 0.05`) rather than a contiguous prefix/suffix.
    - `spatial_partial_or_clipped_A` / `_B`: carries a contiguous prefix/suffix/block of one branch's
      derived alleles (`n_runs <= 3`, `<= 10%` rival derived alleles).
    - `mosaic_or_third_lineage`: mixed derived alleles from both branches without a clean single crossover,
      or unpolarized intermediate.
    """
    vec = np.asarray(hap_a_vec, dtype=np.int8)
    anc = np.asarray(anc_is_a, dtype=np.int8)
    pos = np.asarray(positions, dtype=np.int64)
    L = len(vec)

    der = np.full(L, -1, dtype=np.int8)
    der[anc == 0] = vec[anc == 0]
    der[anc == 1] = 1 - vec[anc == 1]

    pa_ix = list(priv_a_indices)
    pb_ix = list(priv_b_indices)
    tr_ix = list(trunk_indices)

    k_pa = int((der[pa_ix] == 1).sum()) if pa_ix else 0
    k_pb = int((der[pb_ix] == 1).sum()) if pb_ix else 0
    k_tr = int((der[tr_ix] == 1).sum()) if tr_ix else 0

    f_pa = float(k_pa / len(pa_ix)) if pa_ix else 0.0
    f_pb = float(k_pb / len(pb_ix)) if pb_ix else 0.0
    f_tr = float(k_tr / len(tr_ix)) if tr_ix else None

    # 1. Check direct single-crossover A<->B switch across ALL aligned markers
    min_side = 3 if L >= 8 else 2
    best_xover = None
    if L >= 2 * min_side:
        csum = np.cumsum(vec, dtype=np.int32)
        tot = int(csum[-1])
        best_sc = -1.0
        for k in range(min_side, L - min_side + 1):
            lf = float(csum[k - 1]) / float(k)
            rf = float(tot - int(csum[k - 1])) / float(L - k)
            if lf >= intact_thresh and rf <= (1.0 - intact_thresh):
                sc = lf + (1.0 - rf)
                if sc > best_sc:
                    best_sc = sc
                    best_xover = {
                        "direction": "A_to_B",
                        "left_bp": int(pos[k - 1]),
                        "right_bp": int(pos[k]),
                        "left_f_a": round(lf, 4),
                        "right_f_a": round(rf, 4),
                    }
            elif lf <= (1.0 - intact_thresh) and rf >= intact_thresh:
                sc = (1.0 - lf) + rf
                if sc > best_sc:
                    best_sc = sc
                    best_xover = {
                        "direction": "B_to_A",
                        "left_bp": int(pos[k - 1]),
                        "right_bp": int(pos[k]),
                        "left_f_a": round(lf, 4),
                        "right_f_a": round(rf, 4),
                    }

    # 2. Check spatial runs on combined private derived markers (for A<->B switches)
    union_priv = sorted(set(pa_ix) | set(pb_ix))
    pa_set = set(pa_ix)
    union_active_labels = []
    for idx in union_priv:
        if der[idx] == 1:
            union_active_labels.append(1 if idx in pa_set else 0)
    union_runs = exact_binary_runs_pvalue(union_active_labels) if union_active_labels else None

    # 3. Check spatial runs within single-branch private derived sites
    runs_a = exact_binary_runs_pvalue([int(der[i] == 1) for i in pa_ix]) if len(pa_ix) >= 2 else None
    runs_b = exact_binary_runs_pvalue([int(der[i] == 1) for i in pb_ix]) if len(pb_ix) >= 2 else None

    # 4. Pre-registered classification hierarchy
    n_priv_tot = len(pa_ix) + len(pb_ix)
    if n_priv_tot < 2:
        if best_xover is not None:
            cls = "single_crossover_recombinant"
        else:
            cls = "unpolarized_intermediate"
    elif f_pa <= 0.15 and f_pb <= 0.15:
        cls = "ancestral_trunk_precursor"
    elif best_xover is not None:
        cls = "single_crossover_recombinant"
    elif (f_pa > 0.15 and f_pb > 0.15 and union_runs is not None
          and union_runs["n_runs"] == 2 and union_runs["p_clustered"] <= 0.05):
        cls = "single_crossover_recombinant"
    elif f_pa >= 0.85 and f_pb <= 0.10:
        cls = "branch_a_like"
    elif f_pb >= 0.85 and f_pa <= 0.10:
        cls = "branch_b_like"
    elif k_pa >= 1 and f_pb <= 0.10 and f_pa < 0.85:
        if k_pa >= 2 and runs_a is not None and runs_a["n_runs"] >= 4 and runs_a["p_clustered"] > 0.05:
            cls = "mutational_nested_precursor_A"
        else:
            cls = "spatial_partial_or_clipped_A"
    elif k_pb >= 1 and f_pa <= 0.10 and f_pb < 0.85:
        if k_pb >= 2 and runs_b is not None and runs_b["n_runs"] >= 4 and runs_b["p_clustered"] > 0.05:
            cls = "mutational_nested_precursor_B"
        else:
            cls = "spatial_partial_or_clipped_B"
    else:
        cls = "mosaic_or_third_lineage"

    return {
        "classification": cls,
        "f_a": round(float(vec.mean()), 4),
        "k_priv_a": k_pa,
        "n_priv_a": len(pa_ix),
        "f_priv_a": round(f_pa, 4),
        "k_priv_b": k_pb,
        "n_priv_b": len(pb_ix),
        "f_priv_b": round(f_pb, 4),
        "k_trunk": k_tr,
        "n_trunk": len(tr_ix),
        "f_trunk": round(f_tr, 4) if f_tr is not None else None,
        "xover": best_xover,
        "runs_a": runs_a,
        "runs_b": runs_b,
        "union_runs": union_runs,
    }


def compound_het_pseudohaploid_baseline(
    n_complete: int,
    obs_ab: int,
    obs_c_only: int,
    q_a_ref: float,
    q_b_ref: float,
    ma: int,
    mb: int,
) -> dict[str, Any]:
    """Expected pseudohaploid `C+A+B` and `C+~A+~B` draws from diploid `A/B` heterozygotes.

    In an `A/B` compound heterozygote carrying `C` on both copies and heterozygous at all `ma`
    Branch A and `mb` Branch B defining sites, a random pseudohaploid draw yields `C+A+B` with
    exact probability `(0.5)**(ma + mb)` and `C+~A+~B` with the exact same probability.
    """
    p_draw = 0.5 ** int(ma + mb)
    het_freq = 2.0 * float(q_a_ref) * float(q_b_ref)
    exp_ab = float(n_complete) * het_freq * p_draw
    # Upper-tail Poisson p-value P(X >= obs_ab | lambda = exp_ab)
    if exp_ab > 0.0:
        p_ge_ab = float(poisson.sf(obs_ab - 1, exp_ab)) if obs_ab > 0 else 1.0
        p_ge_c_only_from_ab = float(poisson.sf(obs_c_only - 1, exp_ab)) if obs_c_only > 0 else 1.0
    else:
        p_ge_ab = 0.0 if obs_ab > 0 else 1.0
        p_ge_c_only_from_ab = 0.0 if obs_c_only > 0 else 1.0
    ab_floor = max(float(obs_ab), exp_ab)
    return {
        "n_complete": int(n_complete),
        "ma": int(ma),
        "mb": int(mb),
        "het_freq_ref": round(het_freq, 6),
        "draw_prob_05_ma_mb": round(p_draw, 6),
        "expected_ab_from_het": round(exp_ab, 3),
        "obs_ab": int(obs_ab),
        "poisson_p_ge_obs_ab": round(p_ge_ab, 6),
        "obs_c_only": int(obs_c_only),
        "poisson_p_ge_obs_c_only_from_ab_het": round(p_ge_c_only_from_ab, 6),
        "c_only_excess_above_ab_het": round(float(obs_c_only) - ab_floor, 2),
        "ab_consistent_with_het": bool(obs_ab == 0 or p_ge_ab >= 0.01),
    }


def stratified_subclade_date_test(
    dates: Sequence[float],
    group_is_one: Sequence[bool],
    strata: Sequence[str],
    *,
    n_perm: int = 2000,
    seed_label: str = "subclade-date",
) -> dict[str, Any]:
    """Within-stratum permutation test comparing dates between two sub-clades (`group 1 - group 0`).

    Uses the sum across informative strata of centered within-stratum rank sums (equivalent to
    a stratified van Elteren / Mann-Whitney U test), reporting raw median difference alongside
    the exact within-stratum permutation p-value.
    """
    d = np.asarray(dates, dtype=np.float64)
    g = np.asarray(group_is_one, dtype=bool)
    st = np.asarray(strata)

    n0 = int((~g).sum())
    n1 = int(g.sum())
    if n0 < 2 or n1 < 2:
        return {"testable": False, "n0": n0, "n1": n1}

    blocks: list[tuple[np.ndarray, np.ndarray]] = []
    for s in sorted(set(strata)):
        ix = np.flatnonzero(st == s)
        gs = g[ix]
        if gs.any() and (~gs).any():
            rk = rankdata(d[ix])
            rk_centered = rk - float(rk.mean())
            blocks.append((rk_centered, gs))

    if not blocks:
        return {"testable": False, "n0": n0, "n1": n1, "n_informative_strata": 0}

    obs_stat = sum(float(rk[gs].sum()) for rk, gs in blocks)
    rng = np.random.default_rng(deterministic_seed(seed_label))
    hits = 0
    for _ in range(n_perm):
        perm_stat = 0.0
        for rk, gs in blocks:
            perm_g = rng.permutation(gs)
            perm_stat += float(rk[perm_g].sum())
        if abs(perm_stat) >= abs(obs_stat) - 1e-12:
            hits += 1

    med0 = float(np.median(d[~g]))
    med1 = float(np.median(d[g]))
    return {
        "testable": True,
        "n0": n0,
        "n1": n1,
        "n_informative_strata": len(blocks),
        "median_ce_0": round(med0, 1),
        "median_ce_1": round(med1, 1),
        "delta_median_ce_1_minus_0": round(med1 - med0, 1),
        "strat_rank_stat": round(obs_stat, 3),
        "perm_p_two_sided": round(float((hits + 1) / (n_perm + 1)), 6),
    }


def stratified_flank_decay_test(
    dates: Sequence[float],
    flank_match: Sequence[float],
    strata: Sequence[str],
    *,
    n_perm: int = 2000,
    seed_label: str = "flank-decay",
) -> dict[str, Any]:
    """Within-stratum rank-correlation test for Holocene flanking haplotype decay over time.

    Tests the one-sided hypothesis that flanking concordance (`flank_match`) declines as `dates`
    (`mean_ce`) increases (`rho_strat < 0`), permuting `dates` strictly within `strata`.
    """
    d = np.asarray(dates, dtype=np.float64)
    y = np.asarray(flank_match, dtype=np.float64)
    st = np.asarray(strata)

    valid = np.isfinite(d) & np.isfinite(y)
    d, y, st = d[valid], y[valid], st[valid]
    n = len(d)
    if n < 10:
        return {"testable": False, "n": n}

    blocks: list[tuple[np.ndarray, np.ndarray]] = []
    for s in sorted(set(st.tolist())):
        ix = np.flatnonzero(st == s)
        if len(ix) < 3:
            continue
        dx = rankdata(d[ix])
        dy = rankdata(y[ix])
        dx -= float(dx.mean())
        dy -= float(dy.mean())
        if float(np.dot(dx, dx)) > 0.0 and float(np.dot(dy, dy)) > 0.0:
            blocks.append((dx, dy))

    if not blocks:
        return {"testable": False, "n": n, "n_informative_strata": 0}

    num = sum(float(np.dot(dx, dy)) for dx, dy in blocks)
    den_x = sum(float(np.dot(dx, dx)) for dx, _ in blocks)
    den_y = sum(float(np.dot(dy, dy)) for _, dy in blocks)
    obs_rho = num / math.sqrt(den_x * den_y)

    rng = np.random.default_rng(deterministic_seed(seed_label))
    hits_neg = 0
    hits_two = 0
    for _ in range(n_perm):
        p_num = 0.0
        for dx, dy in blocks:
            p_num += float(np.dot(rng.permutation(dx), dy))
        p_rho = p_num / math.sqrt(den_x * den_y)
        if p_rho <= obs_rho + 1e-12:
            hits_neg += 1
        if abs(p_rho) >= abs(obs_rho) - 1e-12:
            hits_two += 1

    # Descriptive early vs late mean flank match (split at median date)
    med_ce = float(np.median(d))
    early = y[d <= med_ce]
    late = y[d > med_ce]
    return {
        "testable": True,
        "n": n,
        "n_informative_strata": len(blocks),
        "date_span_yr": round(float(d.max() - d.min()), 1),
        "min_ce": round(float(d.min()), 1),
        "max_ce": round(float(d.max()), 1),
        "median_ce": round(med_ce, 1),
        "early_mean_flank_match": round(float(early.mean()), 4) if len(early) > 0 else None,
        "late_mean_flank_match": round(float(late.mean()), 4) if len(late) > 0 else None,
        "strat_spearman_rho": round(float(obs_rho), 5),
        "perm_p_one_sided_decay": round(float((hits_neg + 1) / (n_perm + 1)), 6),
        "perm_p_two_sided": round(float((hits_two + 1) / (n_perm + 1)), 6),
    }


def synthesize_family_closure(
    *,
    locus_id: str,
    primary_def_id: str,
    diploid_a_certain: int,
    diploid_b_certain: int,
    diploid_a_earliest_ce: float | None,
    diploid_b_earliest_ce: float | None,
    atlas_a_complete_min_ce: float | None,
    atlas_b_complete_min_ce: float | None,
    atlas_a_attr_min_ce: float | None,
    atlas_b_attr_min_ce: float | None,
    p3_a_copies: int,
    p3_b_copies: int,
    p3_ab_copies: int | None,
    tax_exact_any: bool,
    tax_both_exact: bool,
    core_der_frac: float | None,
    polarity: Mapping[str, Any],
    intermediates: Sequence[Mapping[str, Any]],
    compound_het: Mapping[str, Any] | None,
    holocene_subclade_holm_pass: bool,
    holocene_decay_holm_pass: bool,
) -> dict[str, Any]:
    """Build deterministic per-family closure status, closed findings, rejections, and open gaps."""
    closed_dims: dict[str, str] = {}
    closed_findings: list[str] = []
    rejected: list[str] = []
    uncertainties: list[str] = []

    # 1. Physical antiquity & competing copies
    has_p3_both = (p3_a_copies >= 1) and (p3_b_copies >= 1)
    has_dip_both = (diploid_a_certain >= 1) and (diploid_b_certain >= 1)
    if has_p3_both and has_dip_both:
        closed_dims["physical_antiquity"] = "closed_diploid_and_phased"
        coexist_ce = max(
            diploid_a_earliest_ce if diploid_a_earliest_ce is not None else 99999.0,
            diploid_b_earliest_ce if diploid_b_earliest_ce is not None else 99999.0,
        )
        closed_findings.append(
            f"Both competing branches carry forced ancient diploid placements (A: {diploid_a_certain}, B: {diploid_b_certain}; "
            f"coexisting by ~{int(round(coexist_ce))} CE) and survive on separate living chromosomes (A={p3_a_copies}, B={p3_b_copies}"
            + (f", AB={p3_ab_copies})." if p3_ab_copies is not None else ").")
        )
        rejected.append("Single-copy overlap artifact or extinction of either sister branch.")
    elif has_p3_both:
        closed_dims["physical_antiquity"] = "closed_phased_living_ancient_attr"
        closed_findings.append(
            f"Both competing branches survive intact on living phased chromosomes (A={p3_a_copies}, B={p3_b_copies}"
            + (f", AB={p3_ab_copies}" if p3_ab_copies is not None else "")
            + f") with ancient diploid placements (A={diploid_a_certain}, B={diploid_b_certain})."
        )
        rejected.append("Extinction of either competing branch in living donors.")
        if diploid_a_certain == 0 or diploid_b_certain == 0:
            uncertainties.append("One or both branches lack a forced single-copy ancient diploid placement among the 101 high-coverage diploids.")
    else:
        closed_dims["physical_antiquity"] = "open_partial_alignment"
        uncertainties.append("Incomplete Phase 3 alignment or sparse ancient diploid coverage limits full physical placement.")

    # 2. Catalog unification
    if tax_both_exact:
        closed_dims["catalog_unification"] = "closed_dual_branch_exact"
        closed_findings.append("Unites distinct earlier Tier 1 catalog cores strictly onto both opposing sister branches.")
        rejected.append("Independent unrelated origin of the linked Tier 1 cores.")
    elif tax_exact_any:
        closed_dims["catalog_unification"] = "closed_single_or_core_exact"
        closed_findings.append("Contains exact prior Tier 1 catalog core(s) inside the branched family.")
    else:
        closed_dims["catalog_unification"] = "partial_overlap_only"

    # 3. Archaic vs modern-human origin & core polarity
    arch_st = str(polarity.get("archaic_status", "modern_human_derived"))
    if arch_st in ("archaic_A", "archaic_B", "archaic_both"):
        closed_dims["archaic_origin"] = f"closed_{arch_st}"
        closed_findings.append(
            f"Outgroup + archaic polarization links {arch_st.replace('_', ' ')} to low-AFR archaic-derived alleles "
            f"(A={polarity.get('n_arch_der_low_afr_a', 0)}, B={polarity.get('n_arch_der_low_afr_b', 0)})."
        )
        rejected.append("Purely modern-human de novo origin for the archaic-linked branch.")
    else:
        closed_dims["archaic_origin"] = "closed_modern_human_derived"
        if polarity.get("n_polarized", 0) >= 5:
            closed_findings.append(
                f"No multi-site low-AFR archaic introgression signal across {polarity.get('n_polarized', 0)} EPO-polarized markers "
                f"(archaic low-AFR sites: A={polarity.get('n_arch_der_low_afr_a', 0)}, B={polarity.get('n_arch_der_low_afr_b', 0)})."
            )
            rejected.append("High-density Neanderthal or Denisovan introgression across the defining/densified span.")

    if core_der_frac is not None:
        if core_der_frac >= 0.50:
            closed_findings.append(f"Shared core carries predominantly derived alleles ({core_der_frac:.0%}), supporting a derived parent trunk.")
        else:
            closed_findings.append(f"Shared core carries predominantly ancestral alleles ({1.0 - core_der_frac:.0%} ancestral), marking a retained ancestral background rather than a derived synapomorphy.")

    # 4. Branching topology & relative clonal age
    topo = str(polarity.get("split_topology", "undifferentiated_or_unpolarized"))
    age_p = str(polarity.get("age_polarity", "both_deep_or_symmetric"))
    if topo == "bifurcating_sisters":
        closed_dims["branch_topology"] = f"closed_{topo}"
        closed_findings.append(
            f"Bifurcating sister split: both branches accumulate branch-private derived alleles "
            f"(A={polarity.get('n_priv_der_a', 0)}, B={polarity.get('n_priv_der_b', 0)})."
        )
        rejected.append("Simple linear descent of one full branch directly from the other full branch.")
    elif topo in ("nested_A_from_B", "nested_B_from_A"):
        closed_dims["branch_topology"] = f"closed_{topo}"
        closed_findings.append(
            f"Nested directional topology ({topo}): private derived alleles concentrate on one arm "
            f"(A={polarity.get('n_priv_der_a', 0)}, B={polarity.get('n_priv_der_b', 0)}, Δ_der={polarity.get('delta_der_diff')})."
        )
        rejected.append("Symmetric bidirectional divergence across the aligned polarized grid.")
    else:
        closed_dims["branch_topology"] = "open_undifferentiated"
        uncertainties.append("Too few polarized branch-private derived markers to separate nested descent from bifurcating sisters.")

    if age_p in ("A_younger_expansion", "B_younger_expansion"):
        closed_dims["age_polarity"] = f"closed_{age_p}"
        clocks = polarity.get("clocks_a_younger") if age_p == "A_younger_expansion" else polarity.get("clocks_b_younger")
        closed_findings.append(f"Multi-clock convergence favors {age_p.replace('_', ' ')} ({', '.join(clocks or [])}).")
    else:
        closed_dims["age_polarity"] = f"open_{age_p}"
        uncertainties.append(
            "Exact branching date and older-vs.-younger sister ordering remain open (split likely predates the Holocene archaeological window; requires pre-Holocene or African ancient genomes)."
        )

    # 5. Recurring partial / intermediate forms
    inter_classes = Counter(str(it.get("classification", "")) for it in intermediates)
    if intermediates:
        closed_dims["intermediate_resolution"] = "closed_classified"
        parts_txt = ", ".join(f"{k}={v}" for k, v in sorted(inter_classes.items()))
        closed_findings.append(f"Recurring living intermediate/core-only clusters ({len(intermediates)}) resolve as: {parts_txt}.")
        if inter_classes.get("single_crossover_recombinant", 0) > 0 or inter_classes.get("spatial_partial_or_clipped_A", 0) + inter_classes.get("spatial_partial_or_clipped_B", 0) > 0:
            rejected.append("Treating all recurring partial forms at this locus as simple pre-branching evolutionary precursors.")
    else:
        closed_dims["intermediate_resolution"] = "no_recurring_intermediates"

    if compound_het is not None and compound_het.get("obs_ab", 0) > 0 and compound_het.get("ab_consistent_with_het"):
        rejected.append(
            f"Interpreting ancient pseudohaploid C+A+B draws ({compound_het['obs_ab']}) as cis AB recombinants when living AB=0 and diploid A/B heterozygotes predict {compound_het['expected_ab_from_het']} draws."
        )
        if compound_het.get("obs_c_only", 0) > 0:
            uncertainties.append("Pseudohaploid ancient C+~A+~B draws mix true core-only haplotypes with diploid A/B heterozygotes; ancient diploid BAM calls are needed to separate them per burial.")

    # 6. Holocene dynamics
    if holocene_subclade_holm_pass or holocene_decay_holm_pass:
        closed_dims["holocene_dynamics"] = "holocene_signal_reserve_candidate"
        closed_findings.append("Dense-marker Holocene temporal test cleared Holm correction on non-reserve captures (eligible for one pre-registered reserve check).")
    else:
        closed_dims["holocene_dynamics"] = "no_holocene_transition_detected"
        uncertainties.append("No Holocene sub-clade shift or flanking decay cleared Holm correction on non-reserve captures.")

    return {
        "locus_id": locus_id,
        "primary_def_id": primary_def_id,
        "closed_dimensions": closed_dims,
        "n_closed_core_questions": sum(1 for v in closed_dims.values() if v.startswith("closed_")),
        "closed_findings": closed_findings,
        "rejected_explanations": rejected,
        "remaining_uncertainties": uncertainties,
        "reserve_candidate": bool(holocene_subclade_holm_pass or holocene_decay_holm_pass),
    }
