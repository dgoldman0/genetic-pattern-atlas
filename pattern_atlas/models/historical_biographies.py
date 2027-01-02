"""Pure numerical models for complete historical biographies across autosomal branched families.

Zero I/O or study pins. Implements:
- Canonical `DEFINITIONS.md` haplotype regime classification (`mini_y_near_limit`, `mini_x`,
  `broad_window` with `local_branch_island` flag).
- Stratified within-epoch geographic divergence permutation test (testing Branch A vs. B
  regional separation within the same prehistoric epochs).
- Stratified within-region temporal shift permutation test (testing Branch A vs. B date
  divergence strictly within the same macro-regions).
- Systematic ancient-to-modern exact multi-marker haplotype survival matching (separating
  intact branch continuity from earliest dated recombinant/intermediate survival, with
  explicit compound-heterozygote chance-match bounds).
- Prehistoric epoch and macro-region trajectory summaries.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import math
from typing import Any, Mapping, Sequence

import numpy as np

from .sampling import deterministic_seed

AUTO_BG_MEDIAN_F4 = 0.7838


def classify_haplotype_regime(
    *,
    win_f4: float | None,
    n_br_int: int,
    br_int_f4: float | None,
    br_int_dprime: float | None,
    recomb_frac_int: float | None,
    ab_frac: float | None,
    n_internal_crossover_clusters: int = 0,
    auto_bg_median_f4: float = AUTO_BG_MEDIAN_F4,
) -> dict[str, Any]:
    """Classify one replicated branched locus under the canonical `DEFINITIONS.md` gates."""
    passes_miniy = bool(
        int(n_br_int) >= 5
        and br_int_f4 is not None and float(br_int_f4) <= 0.10
        and br_int_dprime is not None and float(br_int_dprime) >= 0.95
        and recomb_frac_int is not None and float(recomb_frac_int) <= 0.02
        and ab_frac is not None and float(ab_frac) <= 0.005
        and int(n_internal_crossover_clusters) == 0
    )
    local_island = bool(
        int(n_br_int) >= 5
        and recomb_frac_int is not None
        and float(recomb_frac_int) <= 0.05
    )

    if passes_miniy:
        regime = "mini_y_near_limit"
    elif win_f4 is None or not math.isfinite(float(win_f4)):
        regime = "underpowered_window"
    elif float(win_f4) <= float(auto_bg_median_f4):
        regime = "mini_x"
    else:
        regime = "broad_window"

    return {
        "regime": regime,
        "passes_mini_y_near_limit": passes_miniy,
        "local_branch_island": bool(regime == "broad_window" and local_island),
    }


def _chi2_from_label_region(is_a: np.ndarray, reg_codes: np.ndarray, n_regs: int) -> float:
    """Fast contingency Pearson chi-squared for binary `is_a` x `n_regs` categories."""
    n = len(is_a)
    na = int(is_a.sum())
    nb = n - na
    if n == 0 or na == 0 or nb == 0 or n_regs < 2:
        return 0.0
    ca = np.bincount(reg_codes[is_a], minlength=n_regs).astype(np.float64)
    cb = np.bincount(reg_codes[~is_a], minlength=n_regs).astype(np.float64)
    tot = ca + cb
    active = tot > 0
    if int(active.sum()) < 2:
        return 0.0
    ea = tot[active] * (na / float(n))
    eb = tot[active] * (nb / float(n))
    return float(np.sum((ca[active] - ea) ** 2 / ea + (cb[active] - eb) ** 2 / eb))


def stratified_geographic_divergence_test(
    is_branch_a: Sequence[bool],
    regions: Sequence[str],
    epochs: Sequence[str],
    *,
    min_per_branch_epoch: int = 3,
    n_perm: int = 2000,
    seed_label: str = "geo-div",
) -> dict[str, Any]:
    """Within-epoch permutation test of Branch A vs. Branch B geographic separation.

    Preserves exact epoch sample sizes, regional composition within each epoch, and epoch-level
    A/B counts by permuting branch labels strictly inside each eligible epoch.
    """
    n = len(is_branch_a)
    if n != len(regions) or n != len(epochs):
        raise ValueError("Mismatched input lengths")

    by_ep: dict[str, list[int]] = defaultdict(list)
    for i in range(n):
        by_ep[str(epochs[i])].append(i)

    strata: list[tuple[str, np.ndarray, np.ndarray, int]] = []
    reg_a_tot: Counter[str] = Counter()
    reg_b_tot: Counter[str] = Counter()
    n_used = 0
    n_a_used = 0
    n_b_used = 0

    for ep in sorted(by_ep):
        idxs = by_ep[ep]
        ia = np.array([bool(is_branch_a[i]) for i in idxs], dtype=bool)
        na = int(ia.sum())
        nb = len(idxs) - na
        if na < min_per_branch_epoch or nb < min_per_branch_epoch:
            continue
        ep_regs = [str(regions[i]) for i in idxs]
        uniq_r = sorted(set(ep_regs))
        if len(uniq_r) < 2:
            continue
        r2c = {r: k for k, r in enumerate(uniq_r)}
        rc = np.array([r2c[r] for r in ep_regs], dtype=np.int64)
        strata.append((ep, ia, rc, len(uniq_r)))
        n_used += len(idxs)
        n_a_used += na
        n_b_used += nb
        for flag, rg in zip(ia.tolist(), ep_regs, strict=True):
            if flag:
                reg_a_tot[rg] += 1
            else:
                reg_b_tot[rg] += 1

    if not strata or n_used < 12:
        return {
            "testable": False,
            "n_used": n_used,
            "n_a": n_a_used,
            "n_b": n_b_used,
            "n_epochs_used": len(strata),
            "chi2_stat": None,
            "cramers_v": None,
            "perm_p": None,
            "top_a_region": None,
            "top_b_region": None,
        }

    obs_chi2 = sum(_chi2_from_label_region(ia, rc, nr) for _, ia, rc, nr in strata)
    cramers_v = math.sqrt(obs_chi2 / float(n_used)) if n_used > 0 else 0.0

    rng = np.random.default_rng(deterministic_seed(seed_label))
    hits = 0
    for _ in range(n_perm):
        p_chi2 = 0.0
        for _, ia, rc, nr in strata:
            perm_ia = rng.permutation(ia)
            p_chi2 += _chi2_from_label_region(perm_ia, rc, nr)
        if p_chi2 >= obs_chi2 - 1e-12:
            hits += 1
    pval = float((hits + 1) / (n_perm + 1))

    # Identify regions most enriched for Branch A vs. Branch B (minimum 5 total carriers)
    all_regs = sorted(set(reg_a_tot) | set(reg_b_tot))
    base_a = n_a_used / float(n_used)
    reg_deltas = []
    for rg in all_regs:
        tot_r = reg_a_tot[rg] + reg_b_tot[rg]
        if tot_r >= 5:
            reg_deltas.append((reg_a_tot[rg] / float(tot_r) - base_a, rg, reg_a_tot[rg], reg_b_tot[rg]))
    reg_deltas.sort()
    top_b_reg = {"region": reg_deltas[0][1], "n_a": reg_deltas[0][2], "n_b": reg_deltas[0][3], "a_share": round(reg_deltas[0][2] / float(reg_deltas[0][2] + reg_deltas[0][3]), 4)} if reg_deltas else None
    top_a_reg = {"region": reg_deltas[-1][1], "n_a": reg_deltas[-1][2], "n_b": reg_deltas[-1][3], "a_share": round(reg_deltas[-1][2] / float(reg_deltas[-1][2] + reg_deltas[-1][3]), 4)} if reg_deltas else None

    return {
        "testable": True,
        "n_used": n_used,
        "n_a": n_a_used,
        "n_b": n_b_used,
        "n_epochs_used": len(strata),
        "chi2_stat": round(obs_chi2, 4),
        "cramers_v": round(cramers_v, 4),
        "perm_p": round(pval, 6),
        "top_a_region": top_a_reg,
        "top_b_region": top_b_reg,
    }


def stratified_temporal_shift_test(
    dates_ce: Sequence[float],
    is_branch_a: Sequence[bool],
    regions: Sequence[str],
    *,
    min_per_branch_region: int = 5,
    n_perm: int = 2000,
    seed_label: str = "temp-shift",
) -> dict[str, Any]:
    """Within-region permutation test of Branch A vs. Branch B burial-date shift.

    Computes the precision-weighted mean within-region difference `mean(date_A) - mean(date_B)`
    strictly inside macro-regions containing at least `min_per_branch_region` carriers of each
    branch. Positive `delta_ce` means Branch A is younger (later CE) than Branch B within the
    same regions; negative means Branch B is younger (later CE).
    """
    n = len(dates_ce)
    if n != len(is_branch_a) or n != len(regions):
        raise ValueError("Mismatched input lengths")

    by_reg: dict[str, list[int]] = defaultdict(list)
    for i in range(n):
        d = float(dates_ce[i])
        if math.isfinite(d):
            by_reg[str(regions[i])].append(i)

    strata: list[tuple[str, np.ndarray, np.ndarray, float]] = []
    n_a_tot = n_b_tot = 0
    for rg in sorted(by_reg):
        idxs = by_reg[rg]
        da = np.array([float(dates_ce[i]) for i in idxs], dtype=np.float64)
        ia = np.array([bool(is_branch_a[i]) for i in idxs], dtype=bool)
        na = int(ia.sum())
        nb = len(idxs) - na
        if na < min_per_branch_region or nb < min_per_branch_region:
            continue
        w = (na * nb) / float(na + nb)
        strata.append((rg, da, ia, w))
        n_a_tot += na
        n_b_tot += nb

    if not strata:
        return {
            "testable": False,
            "n_a": n_a_tot,
            "n_b": n_b_tot,
            "n_regions_used": 0,
            "delta_ce_a_minus_b": None,
            "perm_p_two_sided": None,
            "direction": "untestable",
        }

    w_sum = sum(w for _, _, _, w in strata)

    def _stat(perm_rng: np.random.Generator | None) -> float:
        num = 0.0
        for _, da, ia, w in strata:
            mask = ia if perm_rng is None else perm_rng.permutation(ia)
            num += w * (float(da[mask].mean()) - float(da[~mask].mean()))
        return num / w_sum

    obs = _stat(None)
    rng = np.random.default_rng(deterministic_seed(seed_label))
    hits = 0
    for _ in range(n_perm):
        if abs(_stat(rng)) >= abs(obs) - 1e-12:
            hits += 1
    pval = float((hits + 1) / (n_perm + 1))
    direction = "A_later_within_region" if obs > 0 else ("B_later_within_region" if obs < 0 else "symmetric")
    return {
        "testable": True,
        "n_a": n_a_tot,
        "n_b": n_b_tot,
        "n_regions_used": len(strata),
        "delta_ce_a_minus_b": round(obs, 1),
        "perm_p_two_sided": round(pval, 6),
        "direction": direction,
    }


def match_ancient_to_modern_haplotypes(
    anc_mat: np.ndarray,
    anc_meta: Sequence[Mapping[str, Any]],
    p3_mat: np.ndarray,
    p3_classes: Sequence[str],
    p3_superpops: Sequence[str],
    *,
    min_obs: int = 10,
    min_living_copies: int = 2,
    max_examples_per_class: int = 3,
) -> dict[str, Any]:
    """Match dated ancient single-copy/pseudohaploid vectors to exact living `1000G` haplotypes.

    Parameters
    ----------
    anc_mat : `(L, N_anc)` int8 in `{-1, 0, 1}` (oriented `1 = Branch A-favored`).
    anc_meta : length-`N_anc` metadata records with `genetic_id`, `country`, `region`, `mean_ce`.
    p3_mat : `(L, H)` int8 in `{0, 1}` living phased chromosomes on the exact same `L` markers.
    p3_classes : length-`H` living haplotype class labels (`A_intact`, `B_intact`,
        `ancestral_trunk_precursor`, `single_crossover_recombinant`, `spatial_partial_or_clipped_A/B`,
        `mutational_nested_precursor_A/B`, `mosaic_or_third_lineage`, `other`).
    p3_superpops : length-`H` superpopulation labels.
    """
    anc = np.asarray(anc_mat, dtype=np.int8)
    p3 = np.asarray(p3_mat, dtype=np.int8)
    L, N_anc = anc.shape
    if L == 0 or N_anc == 0 or p3.shape[1] == 0:
        return {"n_markers": L, "n_eligible_ancient": 0, "n_matched_unique": 0, "n_matched_class_unanimous": 0, "by_class": {}}

    # Collapse living chromosomes into distinct haplotypes with >= min_living_copies
    by_hap: dict[bytes, list[int]] = defaultdict(list)
    for h_i in range(p3.shape[1]):
        by_hap[p3[:, h_i].tobytes()].append(h_i)

    liv_vecs: list[np.ndarray] = []
    liv_info: list[dict[str, Any]] = []
    for h_bytes, idxs in sorted(by_hap.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        if len(idxs) < min_living_copies:
            continue
        vec = np.frombuffer(h_bytes, dtype=np.int8)
        cls_counts = Counter(p3_classes[i] for i in idxs)
        sp_counts = Counter(p3_superpops[i] for i in idxs)
        liv_vecs.append(vec)
        liv_info.append({
            "copies": len(idxs),
            "class": cls_counts.most_common(1)[0][0],
            "superpops": dict(sorted(sp_counts.items())),
            "pattern": "".join("1" if int(v) == 1 else "0" for v in vec),
        })

    if not liv_vecs:
        return {"n_markers": L, "n_eligible_ancient": 0, "n_matched_unique": 0, "n_matched_class_unanimous": 0, "by_class": {}}

    liv_mat = np.stack(liv_vecs, axis=0)  # (U, L)
    eff_min_obs = min_obs if L > 20 else max(min_obs, int(math.ceil(0.5 * L)))
    if L < eff_min_obs:
        return {"n_markers": L, "n_eligible_ancient": 0, "n_matched_unique": 0, "n_matched_class_unanimous": 0, "by_class": {}}

    n_elig = 0
    n_unique = 0
    n_unanimous = 0
    matches_by_class: dict[str, list[dict[str, Any]]] = defaultdict(list)

    for a_i in range(N_anc):
        meta = anc_meta[a_i]
        ce = float(meta.get("mean_ce", float("nan")))
        if not math.isfinite(ce):
            continue
        v = anc[:, a_i]
        obs = v >= 0
        n_obs = int(obs.sum())
        if n_obs < eff_min_obs:
            continue
        n_elig += 1
        # Zero mismatches against every observed site
        mm = (liv_mat[:, obs] != v[obs][None, :]).any(axis=1)
        hit_ix = np.flatnonzero(~mm)
        if len(hit_ix) == 0:
            continue
        hit_classes = {liv_info[int(u)]["class"] for u in hit_ix}
        if len(hit_classes) != 1:
            continue
        cls = next(iter(hit_classes))
        n_unanimous += 1
        is_uniq = len(hit_ix) == 1
        if is_uniq:
            n_unique += 1
        tot_liv_copies = sum(liv_info[int(u)]["copies"] for u in hit_ix)
        top_u = int(hit_ix[0])
        matches_by_class[cls].append({
            "genetic_id": str(meta.get("genetic_id", "")),
            "country": str(meta.get("country", "")),
            "region": str(meta.get("region", "")),
            "mean_ce": round(ce, 1),
            "n_obs": n_obs,
            "n_total": L,
            "cov_frac": round(n_obs / float(L), 4),
            "n_matching_living_haps": int(len(hit_ix)),
            "unique_living_hap": is_uniq,
            "living_copies": int(tot_liv_copies),
            "top_living_superpops": liv_info[top_u]["superpops"],
            "het_chance_bound": round(0.5 ** n_obs, 8),
        })

    by_class_out: dict[str, Any] = {}
    for cls, items in sorted(matches_by_class.items()):
        items.sort(key=lambda r: (r["mean_ce"], -r["n_obs"], r["genetic_id"]))
        uniq_items = [r for r in items if r["unique_living_hap"]]
        by_class_out[cls] = {
            "n_ancient_matches": len(items),
            "n_unique_hap_matches": len(uniq_items),
            "n_regions": len({r["region"] for r in items}),
            "earliest_ce": items[0]["mean_ce"],
            "earliest_unique_ce": uniq_items[0]["mean_ce"] if uniq_items else None,
            "earliest_examples": items[:max_examples_per_class],
        }

    return {
        "n_markers": L,
        "eff_min_obs": eff_min_obs,
        "n_living_templates": len(liv_vecs),
        "n_eligible_ancient": n_elig,
        "n_matched_unique": n_unique,
        "n_matched_class_unanimous": n_unanimous,
        "by_class": by_class_out,
    }


def summarize_epoch_trajectory(
    dates_ce: Sequence[float],
    is_a: Sequence[bool],
    is_b: Sequence[bool],
    regions: Sequence[str],
    epoch_labels: Sequence[str],
    epoch_fn: Any,
) -> dict[str, Any]:
    """Summarize per-epoch and per-region Branch A / Branch B counts and A-share trajectory."""
    ep_a: Counter[str] = Counter()
    ep_b: Counter[str] = Counter()
    rg_a: Counter[str] = Counter()
    rg_b: Counter[str] = Counter()
    for ce, a_flag, b_flag, rg in zip(dates_ce, is_a, is_b, regions, strict=True):
        if a_flag:
            rg_a[str(rg)] += 1
            if math.isfinite(float(ce)):
                ep_a[epoch_fn(float(ce))] += 1
        elif b_flag:
            rg_b[str(rg)] += 1
            if math.isfinite(float(ce)):
                ep_b[epoch_fn(float(ce))] += 1

    epochs_out = {}
    for ep in epoch_labels:
        na, nb = int(ep_a.get(ep, 0)), int(ep_b.get(ep, 0))
        epochs_out[ep] = {
            "n_a": na,
            "n_b": nb,
            "a_share": round(na / float(na + nb), 4) if (na + nb) > 0 else None,
        }
    regions_out = {}
    for rg in sorted(set(rg_a) | set(rg_b)):
        na, nb = int(rg_a.get(rg, 0)), int(rg_b.get(rg, 0))
        regions_out[rg] = {
            "n_a": na,
            "n_b": nb,
            "a_share": round(na / float(na + nb), 4) if (na + nb) > 0 else None,
        }
    return {"by_epoch": epochs_out, "by_region": regions_out}
