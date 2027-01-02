"""First-degree pedigree resolution, UDG transition calibration, and Mendelian branch phasing.

Pure numerical operations on supplied NumPy arrays and graphs (zero I/O or panel reads):
- Separate parent-offspring (PO: constant IBD1 across windows) from full-sibling (FS:
  alternating IBD0/IBD1/IBD2 across 10 Mb windows) using normalized window mismatch variance.
- Resolve directed nuclear trios and multi-child quartets strictly from PO/FS graph topology.
- Calibrate deamination-prone C->T / G->A transition excess against MAF-matched transversions
  on verified nuclear trios.
- Detect Mendelian parent-to-child intact branch transmissions and opposite-branch sibling
  segregation on pseudohaploid genotypes.
"""
from __future__ import annotations

from collections import defaultdict
import math
from typing import Any

import numpy as np


def window_mismatch_stats(
    draws_a: np.ndarray,
    draws_b: np.ndarray,
    p_ref: np.ndarray,
    win_ids: np.ndarray,
    *,
    min_sites: int = 50,
) -> dict[str, Any]:
    """Compute per-window normalized mismatch ratios for one pseudohaploid pair.

    `draws_a`, `draws_b`: `(M,)` int8 in `{-1, 0, 1}`.
    `p_ref`: `(M,)` reference allele-1 frequencies.
    `win_ids`: `(M,)` int64 window identifiers (unique across chromosomes).
    """
    a = np.asarray(draws_a, dtype=np.int8)
    b = np.asarray(draws_b, dtype=np.int8)
    pf = np.clip(np.asarray(p_ref, dtype=np.float64), 1e-4, 1.0 - 1e-4)
    both = (a >= 0) & (b >= 0)
    if not both.any():
        return {"n_sites": 0, "n_windows": 0, "r_global": float("nan"), "sd_excess": float("nan"),
                "frac_ibd0": float("nan"), "frac_ibd2": float("nan")}

    mm = (a[both] != b[both]).astype(np.float64)
    exp_u = 2.0 * pf[both] * (1.0 - pf[both])
    wids = np.asarray(win_ids, dtype=np.int64)[both]

    tot_exp = float(exp_u.sum())
    r_global = float(mm.sum() / tot_exp) if tot_exp > 0 else float("nan")

    uniq, inv = np.unique(wids, return_inverse=True)
    n_u = len(uniq)
    cnt = np.bincount(inv, minlength=n_u)
    sum_mm = np.bincount(inv, weights=mm, minlength=n_u)
    sum_exp = np.bincount(inv, weights=exp_u, minlength=n_u)

    ok = (cnt >= min_sites) & (sum_exp >= 5.0)
    n_win = int(ok.sum())
    if n_win < 10:
        return {"n_sites": int(both.sum()), "n_windows": n_win, "r_global": r_global,
                "sd_excess": float("nan"), "frac_ibd0": float("nan"), "frac_ibd2": float("nan")}

    rw = sum_mm[ok] / sum_exp[ok]
    # Expected binomial sampling variance of r_w under constant IBD1 (prob = r_global * exp_u_i)
    # Var(sum_mm) = sum_i p_i (1 - p_i) where p_i = clip(r_global * exp_u_i, 0.005, 0.995)
    p_site = np.clip(r_global * exp_u, 0.005, 0.995)
    var_mm_w = np.bincount(inv, weights=p_site * (1.0 - p_site), minlength=n_u)
    var_rw_binom = var_mm_w[ok] / (sum_exp[ok] ** 2)
    sd_binom = np.sqrt(np.maximum(var_rw_binom, 1e-9))
    zw = (rw - r_global) / sd_binom
    dispersion = float(np.mean(zw * zw))
    var_obs = float(np.var(rw, ddof=1))
    var_exc = max(0.0, var_obs - float(np.mean(var_rw_binom)))
    return {
        "n_sites": int(both.sum()),
        "n_windows": n_win,
        "r_global": float(r_global),
        "sd_obs": float(math.sqrt(var_obs)),
        "sd_excess": float(math.sqrt(var_exc)),
        "dispersion": dispersion,
        "frac_ibd0": float(np.mean((rw >= 0.88) & (zw >= 2.0))),
        "frac_ibd2": float(np.mean((rw <= 0.62) & (zw <= -2.0))),
    }


def classify_first_degree(stats: dict[str, Any], *, min_windows: int = 80) -> str:
    """Classify a first-degree candidate pair into PO, FS, twin_dup, second_or_distant, or ambiguous_1st."""
    r = stats.get("r_global", float("nan"))
    nw = int(stats.get("n_windows", 0))
    sd = stats.get("sd_excess", float("nan"))
    disp = stats.get("dispersion", float("nan"))
    f0 = stats.get("frac_ibd0", float("nan"))
    f2 = stats.get("frac_ibd2", float("nan"))
    if not (math.isfinite(r) and math.isfinite(sd) and math.isfinite(disp)) or nw < min_windows:
        return "insufficient_windows"
    if r < 0.60:
        return "twin_or_duplicate"
    if r > 0.83:
        return "second_or_distant"
    if 0.68 <= r <= 0.80 and sd <= 0.055 and disp <= 1.60 and (f0 + f2) <= 0.08:
        return "PO"
    if 0.66 <= r <= 0.82 and sd >= 0.085 and disp >= 2.00 and (f0 + f2) >= 0.12:
        return "FS"
    return "ambiguous_1st"


def resolve_nuclear_pedigrees(
    po_pairs: list[tuple[str, str]],
    fs_pairs: list[tuple[str, str]],
    sex_by_id: dict[str, str],
    related_pairs: set[tuple[str, str]],
) -> dict[str, Any]:
    """Infer directed trios (father, mother -> child) and multi-child parents from PO/FS topology.

    A node `u` with two PO neighbors `a, b` of opposite sex (`M`, `F`) where `(a, b)` is NOT
    in `related_pairs` is unambiguously the child of parents `(a, b)`. Similarly, a node `u`
    with >= 2 PO neighbors that are FS to each other is unambiguously their parent.
    """
    po_adj: dict[str, set[str]] = defaultdict(set)
    for a, b in po_pairs:
        po_adj[a].add(b)
        po_adj[b].add(a)

    fs_set = {tuple(sorted((a, b))) for a, b in fs_pairs}
    rel_set = {tuple(sorted((a, b))) for a, b in related_pairs} | fs_set | {tuple(sorted(p)) for p in po_pairs}

    trios: list[dict[str, str]] = []
    couple_children: dict[tuple[str, str], list[str]] = defaultdict(list)
    directed_parent_to_child: set[tuple[str, str]] = set()

    # 1. Directed M+F trios: child has 2 unrelated opposite-sex PO neighbors
    for u in sorted(po_adj):
        nbrs = sorted(po_adj[u])
        if len(nbrs) < 2:
            continue
        for i in range(len(nbrs)):
            for j in range(i + 1, len(nbrs)):
                a, b = nbrs[i], nbrs[j]
                if tuple(sorted((a, b))) in rel_set:
                    continue
                sa, sb = sex_by_id.get(a, ""), sex_by_id.get(b, "")
                if {sa, sb} == {"M", "F"}:
                    father, mother = (a, b) if sa == "M" else (b, a)
                    trios.append({"child": u, "father": father, "mother": mother})
                    couple_children[(father, mother)].append(u)
                    directed_parent_to_child.add((father, u))
                    directed_parent_to_child.add((mother, u))

    # 2. Directed single-parent multi-child families: parent has >=2 PO neighbors who are FS
    parent_children: dict[str, set[str]] = defaultdict(set)
    for p, c in directed_parent_to_child:
        parent_children[p].add(c)

    for u in sorted(po_adj):
        nbrs = sorted(po_adj[u])
        if len(nbrs) < 2:
            continue
        fs_children: set[str] = set()
        for i in range(len(nbrs)):
            for j in range(i + 1, len(nbrs)):
                if tuple(sorted((nbrs[i], nbrs[j]))) in fs_set:
                    fs_children.add(nbrs[i])
                    fs_children.add(nbrs[j])
        for ch in fs_children:
            # Guard against conflicting direction (if ch was already resolved as parent of u)
            if (ch, u) not in directed_parent_to_child:
                parent_children[u].add(ch)
                directed_parent_to_child.add((u, ch))

    # 3. Multi-child couples (quartets or larger): father + mother with >=2 children who are FS
    quartets: list[dict[str, Any]] = []
    for (father, mother), chs in sorted(couple_children.items()):
        if len(chs) < 2:
            continue
        fs_chs = sorted(c for c in chs if any(tuple(sorted((c, c2))) in fs_set for c2 in chs if c2 != c))
        if len(fs_chs) >= 2:
            quartets.append({"father": father, "mother": mother, "children": fs_chs})

    multi_child_parents = {p: sorted(cs) for p, cs in sorted(parent_children.items()) if len(cs) >= 2}
    return {
        "trios": trios,
        "quartets": quartets,
        "multi_child_parents": multi_child_parents,
        "directed_po": sorted(directed_parent_to_child),
    }


def trio_deamination_counts(
    child_minor: np.ndarray,
    father_minor: np.ndarray,
    mother_minor: np.ndarray,
    mut_class: np.ndarray,
    maf_bin: np.ndarray,
    *,
    n_classes: int = 3,
    n_bins: int = 5,
) -> tuple[np.ndarray, np.ndarray]:
    """Accumulate (n_parent00, n_child_minor) by (mut_class, maf_bin) for one trio.

    `mut_class`: 0 = transversion, 1 = deamination-prone transition (major C->minor T or
    major G->minor A), 2 = non-deamination transition (major T->minor C or major A->minor G).
    All arrays have shape `(M,)` with `*_minor` in `{-1, 0, 1}`.
    """
    valid = (father_minor == 0) & (mother_minor == 0) & (child_minor >= 0) & (mut_class >= 0) & (maf_bin >= 0)
    denom = np.zeros((n_classes, n_bins), dtype=np.int64)
    numer = np.zeros((n_classes, n_bins), dtype=np.int64)
    if not valid.any():
        return denom, numer
    idx = mut_class[valid] * n_bins + maf_bin[valid]
    c1 = (child_minor[valid] == 1).astype(np.int64)
    denom = np.bincount(idx, minlength=n_classes * n_bins).reshape(n_classes, n_bins)
    numer = np.bincount(idx, weights=c1, minlength=n_classes * n_bins).reshape(n_classes, n_bins).astype(np.int64)
    return denom, numer


def score_trio_branch_transmissions(
    draws: np.ndarray,
    mc: int,
    ma: int,
    trios_idx: list[tuple[int, int, int]],
    sib_pairs_idx: list[tuple[int, int]],
) -> dict[str, int]:
    """Count familial branch co-segregation in pseudohaploid trios and sibling pairs.

    IMPORTANT PHYSICAL LIMIT: On pseudohaploid calls (one random allele per site), an
    observed `0` in a co-parent does not exclude that co-parent from carrying `1` on its
    unobserved chromosome copy. A matching trio count therefore measures familial
    co-segregation consistent with intact transmission, NOT forced single-copy cis phase
    (which requires diploid genotypes or phased chromosomes to exclude trans inheritance
    of the core from one parent and an extension allele from the other).

    `draws`: `(M_shared, N)` oriented in `{-1, 0, 1}` in `(core, A, B)` order where `1`
    matches the branch allele.
    `trios_idx`: list of `(child_i, father_i, mother_i)` column indices into `draws`.
    `sib_pairs_idx`: list of `(sib1_i, sib2_i)` full-sibling column indices into `draws`.
    """
    m = draws.shape[0]
    b_start = mc + ma

    def exact_branch(col_idx: int) -> tuple[bool, bool, bool]:
        col = draws[:, col_idx]
        if (col < 0).any():
            return False, False, False
        core_ok = bool((col[:mc] == 1).all())
        if not core_ok:
            return False, False, False
        a_all = bool((col[mc:b_start] == 1).all())
        a_zero = bool((col[mc:b_start] == 0).all())
        b_all = bool((col[b_start:] == 1).all())
        b_zero = bool((col[b_start:] == 0).all())
        return (a_all and b_zero), (b_all and a_zero), (a_all and b_all)

    def parent_supports(col_idx: int, side: str) -> tuple[bool, bool]:
        """Return (can_donate_branch, excludes_branch) for a parent with possible missing sites."""
        col = draws[:, col_idx]
        c_part = col[:mc]
        a_part = col[mc:b_start]
        b_part = col[b_start:]
        ext = a_part if side == "A" else b_part
        # Donor: every core and target extension allele observed and == 1
        can_donate = bool((c_part == 1).all() and (ext == 1).all())
        # Non-donor exclusion: >=1 target ext allele observed and ALL observed ext alleles == 0,
        # OR core fully observed with 0 core alleles == 1
        ext_obs = ext >= 0
        excludes = bool((ext_obs.any() and (ext[ext_obs] == 0).all()) or ((c_part >= 0).all() and (c_part == 0).all()))
        return can_donate, excludes

    trio_a = trio_b = trio_ab = 0
    po_a = po_b = 0
    for ch, fa, mo in trios_idx:
        ca, cb, cab = exact_branch(ch)
        if not (ca or cb or cab):
            continue
        if ca:
            fa_don, fa_ex = parent_supports(fa, "A")
            mo_don, mo_ex = parent_supports(mo, "A")
            if fa_don or mo_don:
                po_a += 1
            if (fa_don and mo_ex) or (mo_don and fa_ex):
                trio_a += 1
        elif cb:
            fa_don, fa_ex = parent_supports(fa, "B")
            mo_don, mo_ex = parent_supports(mo, "B")
            if fa_don or mo_don:
                po_b += 1
            if (fa_don and mo_ex) or (mo_don and fa_ex):
                trio_b += 1
        elif cab:
            fa_a, _ = parent_supports(fa, "A")
            fa_b, _ = parent_supports(fa, "B")
            mo_a, _ = parent_supports(mo, "A")
            mo_b, _ = parent_supports(mo, "B")
            # Opposite-copy heterozygote child receiving A from one parent and B from the other
            if (fa_a and mo_b) or (mo_a and fa_b):
                trio_ab += 1

    sib_opp = 0
    for s1, s2 in sib_pairs_idx:
        a1, b1, _ = exact_branch(s1)
        a2, b2, _ = exact_branch(s2)
        if (a1 and b2) or (b1 and a2):
            sib_opp += 1

    return {
        "trio_tx_a": trio_a,
        "trio_tx_b": trio_b,
        "trio_both_tx": int(trio_a > 0 and trio_b > 0),
        "trio_opp_copy_ab": trio_ab,
        "po_co_a": po_a,
        "po_co_b": po_b,
        "sib_opp_seg": sib_opp,
    }


def score_po_pair_branch_cosegregation(
    draws: np.ndarray,
    mc: int,
    ma: int,
    po_pairs_idx: list[tuple[int, int]],
    *,
    return_pairs: bool = False,
) -> dict[str, Any]:
    """Count exact intact branch co-sharing across all verified parent-offspring pairs.

    A pair `(u, v)` is counted for Branch A (`all_po_a`) when BOTH individuals have complete
    observed calls matching `core == 1`, `ext_a == 1`, and `ext_b == 0` (and symmetrically
    for Branch B). As with trios on pseudohaploid calls, co-sharing reflects familial
    co-segregation rather than forced physical cis phase.
    """
    b_start = mc + ma

    def exact_branch(col_idx: int) -> tuple[bool, bool]:
        col = draws[:, col_idx]
        if (col < 0).any():
            return False, False
        if not bool((col[:mc] == 1).all()):
            return False, False
        a_all = bool((col[mc:b_start] == 1).all())
        a_zero = bool((col[mc:b_start] == 0).all())
        b_all = bool((col[b_start:] == 1).all())
        b_zero = bool((col[b_start:] == 0).all())
        return (a_all and b_zero), (b_all and a_zero)

    # Cache per individual referenced in po_pairs_idx
    cache: dict[int, tuple[bool, bool]] = {}
    po_a = po_b = 0
    pairs_a: list[tuple[int, int]] = []
    pairs_b: list[tuple[int, int]] = []
    for u, v in po_pairs_idx:
        if u not in cache:
            cache[u] = exact_branch(u)
        if v not in cache:
            cache[v] = exact_branch(v)
        au, bu = cache[u]
        av, bv = cache[v]
        if au and av:
            po_a += 1
            if return_pairs:
                pairs_a.append((u, v))
        if bu and bv:
            po_b += 1
            if return_pairs:
                pairs_b.append((u, v))

    out: dict[str, Any] = {
        "all_po_a": po_a,
        "all_po_b": po_b,
        "all_po_both": int(po_a > 0 and po_b > 0),
    }
    if return_pairs:
        out["matched_pairs_a"] = pairs_a
        out["matched_pairs_b"] = pairs_b
    return out


def sample_component_excluded_controls(
    rng: np.random.Generator,
    trio_specs: list[tuple[int, str, str]],
    po_regions: list[str],
    sib_regions: list[str],
    region_sex_entries: dict[str, dict[str, list[tuple[int, str]]]],
    region_all_entries: dict[str, list[tuple[int, str]]],
) -> tuple[list[tuple[int, int, int]], list[tuple[int, int]], list[tuple[int, int]]]:
    """Sample matched-region unrelated parents and pairs strictly outside each kin component.

    - For each trio `(child_idx, region, child_comp)`, draws a male adult `fa` with
      `comp(fa) != child_comp` and a female adult `mo` with `comp(mo) not in {child_comp, comp(fa)}`.
    - For each PO or sibling pair in `region`, draws two individuals `(i1, i2)` from
      distinct kin components (`comp(i1) != comp(i2)`).
    """
    fake_trios: list[tuple[int, int, int]] = []
    for ch, reg, ch_comp in trio_specs:
        m_pool = [e for e in region_sex_entries.get(reg, {}).get("M", ()) if e[1] != ch_comp]
        f_pool = [e for e in region_sex_entries.get(reg, {}).get("F", ()) if e[1] != ch_comp]
        if not m_pool or not f_pool:
            continue
        fa_idx, fa_comp = m_pool[int(rng.integers(len(m_pool)))]
        f_elig = [e for e in f_pool if e[1] != fa_comp]
        if not f_elig:
            continue
        mo_idx, _ = f_elig[int(rng.integers(len(f_elig)))]
        fake_trios.append((ch, fa_idx, mo_idx))

    def _draw_unrel_pairs(regs: list[str]) -> list[tuple[int, int]]:
        out: list[tuple[int, int]] = []
        for reg in regs:
            pool = region_all_entries.get(reg, ())
            if len(pool) < 2:
                continue
            i1, c1 = pool[int(rng.integers(len(pool)))]
            other = [e for e in pool if e[1] != c1]
            if not other:
                continue
            i2, _ = other[int(rng.integers(len(other)))]
            out.append((i1, i2))
        return out

    return fake_trios, _draw_unrel_pairs(po_regions), _draw_unrel_pairs(sib_regions)
