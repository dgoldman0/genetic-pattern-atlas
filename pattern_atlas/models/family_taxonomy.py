"""Exact allele-level pattern-family unification and phased-haplotype anatomy.

Pure numerical and set-theoretic operations (zero I/O or panel reads):
- Match Tier 1 catalog cores against Tier 2B branched definitions by exact marker identity
  and allele state (never by coordinate overlap alone).
- Summarize how branched loci organize previously separate catalog patterns into shared
  cores, rival sister branches, and single-template composites.
- Score phased living chromosomes across densified non-palindromic markers (`A/C`, `G/T`,
  `A/G`, `C/T`) to test physical same-copy linkage, branch separation, single-crossover
  recombination breakpoints, and conserved intermediate/ancestral haplotypes.
"""
from __future__ import annotations

from collections import Counter
from typing import Any, Mapping, Sequence

import numpy as np

from .sampling import deterministic_seed


def classify_core_in_branch_family(
    core_alleles: Mapping[int, int],
    br_core_alleles: Mapping[int, int],
    br_a_alleles: Mapping[int, int],
    br_b_alleles: Mapping[int, int],
) -> dict[str, Any]:
    """Compare one Tier 1 core against one Tier 2B branched family by exact marker+state identity.

    All mappings use `{marker_key: allele_state}` (e.g., `{col: state}` or `{bp: state}`)
    on a common allele orientation.
    """
    n_tot = len(core_alleles)
    m_c = c_c = 0
    m_a = c_a = 0
    m_b = c_b = 0
    n_out = 0
    matched_a_keys: list[int] = []
    matched_b_keys: list[int] = []
    matched_c_keys: list[int] = []

    for k, st in core_alleles.items():
        if k in br_core_alleles:
            if br_core_alleles[k] == st:
                m_c += 1
                matched_c_keys.append(k)
            else:
                c_c += 1
        elif k in br_a_alleles:
            if br_a_alleles[k] == st:
                m_a += 1
                matched_a_keys.append(k)
            else:
                c_a += 1
        elif k in br_b_alleles:
            if br_b_alleles[k] == st:
                m_b += 1
                matched_b_keys.append(k)
            else:
                c_b += 1
        else:
            n_out += 1

    # Determine relation
    if m_c + m_a + m_b + c_c + c_a + c_b == 0:
        rel = "disjoint"
    elif c_c > 0:
        rel = "core_conflict"
    elif m_a > 0 and m_b > 0:
        rel = "composite_ab"
    elif m_a > 0 and c_a == 0:
        # Compatible with core + Branch A (conflicts with ext_b are expected on rival branch)
        rel = "branch_a_exact" if (n_out == 0 and c_b == 0) else (
            "branch_a_exact_with_b_ref" if n_out == 0 else "branch_a_overlapping"
        )
    elif m_b > 0 and c_b == 0:
        rel = "branch_b_exact" if (n_out == 0 and c_a == 0) else (
            "branch_b_exact_with_a_ref" if n_out == 0 else "branch_b_overlapping"
        )
    elif m_c > 0 and m_a == 0 and m_b == 0 and c_a == 0 and c_b == 0:
        rel = "core_exact" if n_out == 0 else "core_overlapping"
    elif m_c > 0 and m_a == 0 and m_b == 0:
        # Core match plus anti-branch allele(s)
        if c_b > 0 and c_a == 0:
            rel = "core_anti_b"
        elif c_a > 0 and c_b == 0:
            rel = "core_anti_a"
        else:
            rel = "core_anti_both"
    else:
        rel = "conflicting"

    return {
        "relation": rel,
        "n_core_markers": n_tot,
        "match_core": m_c,
        "match_a": m_a,
        "match_b": m_b,
        "conflict_core": c_c,
        "conflict_a": c_a,
        "conflict_b": c_b,
        "n_outside": n_out,
        "matched_c_keys": matched_c_keys,
        "matched_a_keys": matched_a_keys,
        "matched_b_keys": matched_b_keys,
    }


def summarize_locus_unification(
    branch_defs: Sequence[dict[str, Any]],
    tier1_cores: Sequence[dict[str, Any]],
) -> dict[str, Any]:
    """Summarize exact allele-level links between one branched locus's definitions and Tier 1 cores.

    Each item in `branch_defs` must contain `id`, `core_map`, `ext_a_map`, `ext_b_map`
    (mappings `{marker_key: allele_state}`). Each item in `tier1_cores` must contain `id`,
    `chrom`, `start_bp`, `end_bp`, and `allele_map`.
    """
    best_def_summary: dict[str, Any] | None = None
    per_def = []

    for bdef in branch_defs:
        c_map = bdef["core_map"]
        a_map = bdef["ext_a_map"]
        b_map = bdef["ext_b_map"]
        b_keys = set(c_map) | set(a_map) | set(b_map)

        exact_a_ids: list[str] = []
        exact_b_ids: list[str] = []
        ov_a_ids: list[str] = []
        ov_b_ids: list[str] = []
        core_exact_ids: list[str] = []
        core_other_ids: list[str] = []
        comp_ids: list[str] = []
        cov_a_exact: set[int] = set()
        cov_b_exact: set[int] = set()
        cov_a_all: set[int] = set()
        cov_b_all: set[int] = set()
        a_shares_core = False
        b_shares_core = False

        for tc in tier1_cores:
            am = tc["allele_map"]
            if b_keys.isdisjoint(am):
                continue
            cls = classify_core_in_branch_family(am, c_map, a_map, b_map)
            rel = cls["relation"]
            if rel in ("branch_a_exact", "branch_a_exact_with_b_ref"):
                exact_a_ids.append(tc["id"])
                cov_a_exact.update(cls["matched_a_keys"])
                cov_a_all.update(cls["matched_a_keys"])
                if cls["match_core"] > 0:
                    a_shares_core = True
            elif rel == "branch_a_overlapping":
                ov_a_ids.append(tc["id"])
                cov_a_all.update(cls["matched_a_keys"])
                if cls["match_core"] > 0:
                    a_shares_core = True
            elif rel in ("branch_b_exact", "branch_b_exact_with_a_ref"):
                exact_b_ids.append(tc["id"])
                cov_b_exact.update(cls["matched_b_keys"])
                cov_b_all.update(cls["matched_b_keys"])
                if cls["match_core"] > 0:
                    b_shares_core = True
            elif rel == "branch_b_overlapping":
                ov_b_ids.append(tc["id"])
                cov_b_all.update(cls["matched_b_keys"])
                if cls["match_core"] > 0:
                    b_shares_core = True
            elif rel == "core_exact":
                core_exact_ids.append(tc["id"])
            elif rel in ("core_overlapping", "core_anti_a", "core_anti_b", "core_anti_both"):
                core_other_ids.append(tc["id"])
            elif rel == "composite_ab":
                comp_ids.append(tc["id"])

        any_a_ids = exact_a_ids + ov_a_ids
        any_b_ids = exact_b_ids + ov_b_ids
        all_core_ids = core_exact_ids + core_other_ids
        all_ext_covered_exact = (cov_a_exact == set(a_map)) and (cov_b_exact == set(b_map))
        all_ext_covered_any = (cov_a_all == set(a_map)) and (cov_b_all == set(b_map))
        rec = {
            "def_id": bdef["id"],
            "n_core_exact": len(core_exact_ids),
            "n_core_overlapping": len(core_other_ids),
            "n_core_links": len(all_core_ids),
            "n_branch_a_exact": len(exact_a_ids),
            "n_branch_b_exact": len(exact_b_ids),
            "n_branch_a_any": len(any_a_ids),
            "n_branch_b_any": len(any_b_ids),
            "n_composite_ab": len(comp_ids),
            "has_any_branch_core_exact": bool(exact_a_ids or exact_b_ids or core_exact_ids),
            "has_any_branch_core_consistent": bool(any_a_ids or any_b_ids or all_core_ids),
            "has_both_branches_exact": bool(exact_a_ids and exact_b_ids),
            "has_both_branches_any": bool(any_a_ids and any_b_ids),
            "both_branches_share_core": bool(any_a_ids and any_b_ids and a_shares_core and b_shares_core),
            "all_ext_covered_exact": all_ext_covered_exact,
            "all_ext_covered_any": all_ext_covered_any,
            "exact_a_ids": sorted(exact_a_ids)[:10],
            "exact_b_ids": sorted(exact_b_ids)[:10],
            "core_exact_ids": sorted(core_exact_ids)[:10],
            "core_overlapping_ids": sorted(core_other_ids)[:10],
            "core_ids": sorted(all_core_ids)[:10],
            "composite_ab_ids": sorted(comp_ids)[:10],
        }
        per_def.append(rec)
        score_key = (
            int(rec["all_ext_covered_exact"]),
            int(rec["has_both_branches_exact"]),
            int(rec["all_ext_covered_any"]),
            int(rec["both_branches_share_core"]),
            int(rec["has_both_branches_any"]),
            int(rec["has_any_branch_core_exact"]),
            int(rec["has_any_branch_core_consistent"]),
            rec["n_branch_a_any"] + rec["n_branch_b_any"] + rec["n_core_links"],
        )
        if best_def_summary is None or score_key > best_def_summary["_key"]:
            best_def_summary = {**rec, "_key": score_key}

    assert best_def_summary is not None
    best_def_summary.pop("_key")
    return {
        "best_def": best_def_summary,
        "any_core_or_branch_exact": any(d["has_any_branch_core_exact"] for d in per_def),
        "any_core_or_branch_consistent": any(d["has_any_branch_core_consistent"] for d in per_def),
        "any_both_branches_exact": any(d["has_both_branches_exact"] for d in per_def),
        "any_both_branches_any": any(d["has_both_branches_any"] for d in per_def),
        "any_both_share_core": any(d["both_branches_share_core"] for d in per_def),
        "any_all_ext_covered_exact": any(d["all_ext_covered_exact"] for d in per_def),
        "any_all_ext_covered_any": any(d["all_ext_covered_any"] for d in per_def),
        "n_defs": len(per_def),
        "per_def": per_def,
    }


def score_phased_densified_locus(
    hap_a_match: np.ndarray,
    positions: Sequence[int],
    is_flank: Sequence[bool],
    is_tv: Sequence[bool],
    superpops: Sequence[str] | None = None,
    *,
    def_core_mask: np.ndarray | None = None,
    def_a_mask: np.ndarray | None = None,
    def_b_mask: np.ndarray | None = None,
    def_core_only_strict_mask: np.ndarray | None = None,
    def_core_neither_full_mask: np.ndarray | None = None,
    intact_thresh: float = 0.85,
    n_sign_flips: int = 400,
    seed_label: str = "phased-densified",
) -> dict[str, Any]:
    """Evaluate physical same-copy linkage, branch separation, and recombination on phased haplotypes.

    `hap_a_match`: `(L, H)` int8 in `{0, 1}` ordered by `positions`, where `1` is the Branch A-favored
    allele (from Stage D `sign`) and `0` is the Branch B-favored allele.
    `is_flank`: length-`L` bool (`True` for `±100 kb` flanking markers outside original locus span).
    `is_tv`: length-`L` bool (`True` for transversions, `False` for transitions).
    `superpops`: optional length-`H` sequence of superpopulation labels (e.g. `"EUR"`, `"AFR"`, ...).
    `def_core_mask`, `def_a_mask`, `def_b_mask`: optional length-`H` boolean masks on the same `H`
    phased chromosomes for original defining core (`C`), strict Branch A (`C+A+all_B=0`), and strict
    Branch B (`C+B+all_A=0`).
    `def_core_only_strict_mask`: optional length-`H` boolean mask for strict zero-extension core-only
    chromosomes (`C` with all aligned A alleles `0` and all aligned B alleles `0`).
    `def_core_neither_full_mask`: optional length-`H` boolean mask for `C` chromosomes matching neither
    full A nor full B (`C & ~full_A & ~full_B`).
    """
    mat = np.asarray(hap_a_match, dtype=np.int8)
    pos = np.asarray(positions, dtype=np.int64)
    flk = np.asarray(is_flank, dtype=bool)
    tv = np.asarray(is_tv, dtype=bool)
    L, H = mat.shape
    if L == 0 or H == 0:
        return {"n_aligned": 0, "n_haps": H}

    # 1. Pairwise signed LD coherence across all polymorphic markers
    x = mat.astype(np.float64)
    means = x.mean(axis=1)
    stds = x.std(axis=1)
    poly = stds > 1e-12
    n_poly = int(poly.sum())

    mean_signed_r = float("nan")
    median_signed_r = float("nan")
    frac_pos_r = float("nan")
    int_flank_mean_r = float("nan")
    tv_ti_mean_r = float("nan")
    sign_flip_p = float("nan")

    if n_poly >= 2:
        z = (x[poly] - means[poly, None]) / stds[poly, None]
        R = (z @ z.T) / float(H)
        iu, ju = np.triu_indices(n_poly, k=1)
        vals = R[iu, ju]
        mean_signed_r = float(np.mean(vals))
        median_signed_r = float(np.median(vals))
        frac_pos_r = float(np.mean(vals > 0.0))

        flk_p = flk[poly]
        if flk_p.any() and (~flk_p).any():
            sub_if = R[np.ix_(~flk_p, flk_p)]
            int_flank_mean_r = float(np.mean(sub_if))
        tv_p = tv[poly]
        if tv_p.any() and (~tv_p).any():
            sub_tt = R[np.ix_(tv_p, ~tv_p)]
            tv_ti_mean_r = float(np.mean(sub_tt))

        # Exact sign-flip permutation test preserving all underlying LD structure
        if n_sign_flips > 0:
            rng = np.random.default_rng(deterministic_seed(seed_label))
            obs_sum = float(vals.sum())
            hits = 0
            for _ in range(n_sign_flips):
                s = rng.choice(np.array([-1.0, 1.0]), size=n_poly)
                # sum_{i<j} s_i s_j R_ij = 0.5 * (s^T R s - trace(R))
                perm_sum = 0.5 * (float(s @ (R @ s)) - float(n_poly))
                if perm_sum >= obs_sum - 1e-12:
                    hits += 1
            sign_flip_p = float((hits + 1) / (n_sign_flips + 1))

    # 2. Per-chromosome Branch A fraction and physical haplotype classification
    f_a = mat.mean(axis=0)  # (H,)
    a_intact = f_a >= intact_thresh
    b_intact = f_a <= (1.0 - intact_thresh)
    a_exact = f_a == 1.0
    b_exact = f_a == 0.0

    # Single-crossover spatial recombinant detection among intermediate chromosomes
    inter_idx = np.flatnonzero((~a_intact) & (~b_intact))
    recomb_mask = np.zeros(H, dtype=bool)
    breakpoint_counts: Counter[tuple[int, int]] = Counter()
    min_side = 3 if L >= 8 else 2

    if L >= 2 * min_side and len(inter_idx) > 0:
        sub_m = mat[:, inter_idx]  # (L, n_inter)
        csum = np.cumsum(sub_m, axis=0)  # (L, n_inter)
        tot = csum[-1]  # (n_inter,)
        best_score = np.full(len(inter_idx), -1.0, dtype=np.float64)
        best_k = np.full(len(inter_idx), -1, dtype=np.int64)

        for k in range(min_side, L - min_side + 1):
            left_f = csum[k - 1] / float(k)
            right_f = (tot - csum[k - 1]) / float(L - k)
            # Either A->B switch (left >= thresh, right <= 1-thresh) or B->A switch
            ab_ok = (left_f >= intact_thresh) & (right_f <= (1.0 - intact_thresh))
            ba_ok = (left_f <= (1.0 - intact_thresh)) & (right_f >= intact_thresh)
            sc_ab = np.where(ab_ok, left_f + (1.0 - right_f), -1.0)
            sc_ba = np.where(ba_ok, (1.0 - left_f) + right_f, -1.0)
            sc = np.maximum(sc_ab, sc_ba)
            better = sc > best_score
            best_score[better] = sc[better]
            best_k[better] = k

        for idx_pos, k_bp in enumerate(best_k):
            if k_bp >= 0:
                h_i = int(inter_idx[idx_pos])
                recomb_mask[h_i] = True
                breakpoint_counts[(int(pos[k_bp - 1]), int(pos[k_bp]))] += 1

    other_mask = (~a_intact) & (~b_intact) & (~recomb_mask)

    # 3. Cluster conserved intermediate/third-branch/ancestral haplotypes
    top_other_haps: list[dict[str, Any]] = []
    other_idx = np.flatnonzero(other_mask)
    if len(other_idx) > 0:
        hap_counts: Counter[bytes] = Counter()
        hap_eur: Counter[bytes] = Counter()
        for h_i in other_idx:
            key = mat[:, h_i].tobytes()
            hap_counts[key] += 1
            if superpops is not None and superpops[h_i] == "EUR":
                hap_eur[key] += 1
        for key, cnt in hap_counts.most_common(5):
            arr = np.frombuffer(key, dtype=np.int8)
            top_other_haps.append({
                "copies": int(cnt),
                "eur_copies": int(hap_eur[key]) if superpops is not None else None,
                "f_a": round(float(arr.mean()), 4),
                "pattern": "".join("1" if v == 1 else "0" for v in arr),
            })

    # Superpopulation summary
    pop_summary = None
    if superpops is not None:
        sp_arr = np.asarray(superpops)
        pop_summary = {}
        for sp in sorted(set(superpops)):
            m = sp_arr == sp
            pop_summary[sp] = {
                "n_haps": int(m.sum()),
                "branch_a_intact": int((a_intact & m).sum()),
                "branch_b_intact": int((b_intact & m).sum()),
                "recombinant_ab": int((recomb_mask & m).sum()),
                "intermediate_other": int((other_mask & m).sum()),
            }

    # 4. Cross-check against aligned original defining masks (when available)
    orig_check: dict[str, Any] = {}
    if def_a_mask is not None and def_b_mask is not None:
        da = np.asarray(def_a_mask, dtype=bool)
        db = np.asarray(def_b_mask, dtype=bool)
        orig_check["orig_a_copies"] = int(da.sum())
        orig_check["orig_b_copies"] = int(db.sum())
        orig_check["orig_a_median_fa"] = round(float(np.median(f_a[da])), 4) if da.any() else None
        orig_check["orig_b_median_fa"] = round(float(np.median(f_a[db])), 4) if db.any() else None
        orig_check["polarity_concordant"] = bool(
            da.any() and db.any() and float(np.median(f_a[da])) > float(np.median(f_a[db]))
        )
    if def_core_only_strict_mask is not None:
        csz = np.asarray(def_core_only_strict_mask, dtype=bool)
        orig_check["core_strict_zero_copies"] = int(csz.sum())
        if csz.any():
            orig_check["core_strict_zero_median_fa"] = round(float(np.median(f_a[csz])), 4)
            orig_check["core_strict_zero_a_intact"] = int((csz & a_intact).sum())
            orig_check["core_strict_zero_b_intact"] = int((csz & b_intact).sum())
            orig_check["core_strict_zero_recomb"] = int((csz & recomb_mask).sum())
            orig_check["core_strict_zero_other"] = int((csz & other_mask).sum())
    if def_core_neither_full_mask is not None:
        cnf = np.asarray(def_core_neither_full_mask, dtype=bool)
        orig_check["core_neither_full_copies"] = int(cnf.sum())
        if cnf.any():
            orig_check["core_neither_full_median_fa"] = round(float(np.median(f_a[cnf])), 4)
            orig_check["core_neither_full_recomb"] = int((cnf & recomb_mask).sum())
            orig_check["core_neither_full_other"] = int((cnf & other_mask).sum())
    if def_core_mask is not None and def_a_mask is not None and def_b_mask is not None:
        dc = np.asarray(def_core_mask, dtype=bool)
        da = np.asarray(def_a_mask, dtype=bool)
        db = np.asarray(def_b_mask, dtype=bool)
        c_res = dc & (~da) & (~db)
        orig_check["core_residual_copies"] = int(c_res.sum())

    top_bps = [
        {"left_bp": lo, "right_bp": hi, "copies": int(cnt)}
        for (lo, hi), cnt in breakpoint_counts.most_common(5)
    ]

    return {
        "n_aligned": L,
        "n_poly": n_poly,
        "n_tv_aligned": int(tv.sum()),
        "n_ti_aligned": int((~tv).sum()),
        "n_flank_aligned": int(flk.sum()),
        "n_haps": H,
        "mean_signed_r": round(mean_signed_r, 5) if np.isfinite(mean_signed_r) else None,
        "median_signed_r": round(median_signed_r, 5) if np.isfinite(median_signed_r) else None,
        "frac_pos_r": round(frac_pos_r, 4) if np.isfinite(frac_pos_r) else None,
        "int_flank_mean_r": round(int_flank_mean_r, 5) if np.isfinite(int_flank_mean_r) else None,
        "tv_ti_mean_r": round(tv_ti_mean_r, 5) if np.isfinite(tv_ti_mean_r) else None,
        "sign_flip_p": round(sign_flip_p, 5) if np.isfinite(sign_flip_p) else None,
        "branch_a_intact": int(a_intact.sum()),
        "branch_b_intact": int(b_intact.sum()),
        "branch_a_exact": int(a_exact.sum()),
        "branch_b_exact": int(b_exact.sum()),
        "both_branches_intact": bool(a_intact.sum() >= 1 and b_intact.sum() >= 1),
        "recombinant_ab": int(recomb_mask.sum()),
        "intermediate_other": int(other_mask.sum()),
        "max_conserved_other_copies": top_other_haps[0]["copies"] if top_other_haps else 0,
        "top_other_haps": top_other_haps,
        "top_recomb_breakpoints": top_bps,
        "superpops": pop_summary,
        "orig_defining_check": orig_check,
    }
