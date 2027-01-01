"""Pure numerical models for archaic hominin & ancestral-outgroup pattern analysis.

Operates strictly on supplied NumPy arrays with zero I/O or study-specific pins:
- Two-tier ancestral polarization (Tier 1 strict Chimp==Gorilla; Tier 2 Ensembl EPO
  cross-validated against Tier 1 with hard concordance gate).
- Site-level archaic-derived vs. retained-ancestral vs. modern-derived classification
  with explicit `both_lineages_callable` missingness guards.
- Multi-marker pattern classification & single-copy diploid archaic verification.
- Two-site-half companion haplotype discovery and spacing+MAF matched control pairing.
- Bait-ascertainment-stratified bin enrichment testing.
"""
from __future__ import annotations

from collections import defaultdict
import math
from typing import Any

import numpy as np

from .recognition import polarize_minor_diploid
from .sampling import deterministic_seed


def polarize_ancestral_tier1(
    chimp_dose: np.ndarray,
    gorilla_dose: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Return strict homozygous Chimp==Gorilla ancestral dosage (`0`/`2`/`-1`) and derived bit.

    In `single_draws` coding (`0` = hom allele 2, `1` = hom allele 1), if ancestral is `2`
    (allele 1), the derived allele bit is `0`; if ancestral is `0` (allele 2), derived bit is `1`.
    """
    ch = np.asarray(chimp_dose, dtype=np.int8)
    go = np.asarray(gorilla_dose, dtype=np.int8)
    agree = ((ch == 0) & (go == 0)) | ((ch == 2) & (go == 2))
    anc = np.where(agree, ch, -1).astype(np.int8)
    der = np.where(anc == 0, 1, np.where(anc == 2, 0, -1)).astype(np.int8)
    return anc, der


def validate_tier2_ancestral(
    tier1_anc: np.ndarray,
    tier2_anc: np.ndarray,
    *,
    min_concordance: float = 0.99,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Cross-validate Tier 2 EPO ancestral calls against Tier 1 and build merged Tier 1+2.

    Raises `ValueError` if overlapping concordance falls below `min_concordance`. Any
    site where Tier 1 and Tier 2 disagree is masked (`-1`) in the merged Tier 1+2 array.
    """
    t1 = np.asarray(tier1_anc, dtype=np.int8)
    t2 = np.asarray(tier2_anc, dtype=np.int8)
    if t1.shape != t2.shape:
        raise ValueError(f"Shape mismatch between Tier 1 {t1.shape} and Tier 2 {t2.shape}")
    both = (t1 >= 0) & (t2 >= 0)
    n_both = int(both.sum())
    if n_both == 0:
        raise ValueError("Zero overlapping sites between Tier 1 and Tier 2 ancestral calls")
    n_agree = int((t1[both] == t2[both]).sum())
    conc = float(n_agree / n_both)
    if conc < min_concordance:
        raise ValueError(
            f"Tier 2 ancestral concordance {conc:.5f} ({n_agree}/{n_both}) below gate {min_concordance:.4f}"
        )
    merged = np.full(t1.shape, -1, dtype=np.int8)
    # Keep Tier 1 where Tier 2 agrees or is missing; add Tier 2 where Tier 1 is missing
    discordant = both & (t1 != t2)
    merged[(t1 >= 0) & (~discordant)] = t1[(t1 >= 0) & (~discordant)]
    added_mask = (t1 < 0) & (t2 >= 0)
    merged[added_mask] = t2[added_mask]
    der = np.where(merged == 0, 1, np.where(merged == 2, 0, -1)).astype(np.int8)
    stats = {
        "n_tier1": int((t1 >= 0).sum()),
        "n_tier2_raw": int((t2 >= 0).sum()),
        "n_overlap": n_both,
        "n_agree": n_agree,
        "n_discordant_masked": int(discordant.sum()),
        "concordance": round(conc, 6),
        "n_tier2_added": int(added_mask.sum()),
        "n_merged_total": int((merged >= 0).sum()),
    }
    return merged, der, stats


def classify_archaic_sites(
    anc_dose: np.ndarray,
    nean_doses: np.ndarray,
    den_doses: np.ndarray,
    p_ssa_a1: np.ndarray,
    p_ref_a1: np.ndarray,
    *,
    extra_archaic_doses: np.ndarray | None = None,
    max_ssa: float = 0.01,
    min_ref_maf: float = 0.005,
    max_ref_maf: float = 0.50,
    min_ssa_obs: np.ndarray | None = None,
    min_ssa_n: int = 20,
) -> dict[str, np.ndarray]:
    """Classify polarized autosomal transversions by archaic carriage, lineage, and SSA frequency.

    Parameters
    ----------
    anc_dose : (M,) int8 in {-1, 0, 2}
    nean_doses : (K_n, M) int8 in {-1, 0, 1, 2}
    den_doses : (K_d, M) int8 in {-1, 0, 1, 2}
    p_ssa_a1, p_ref_a1 : (M,) float64 allele-1 frequencies in SSA and human reference.
    extra_archaic_doses : optional (K_e, M) int8 additional archaic genomes (`Ext4`) excluded
        from `human_derived` controls whenever carrying >= 1 derived allele.
    """
    anc = np.asarray(anc_dose, dtype=np.int8)
    nean = np.asarray(nean_doses, dtype=np.int8)
    den = np.asarray(den_doses, dtype=np.int8)
    if nean.ndim == 1:
        nean = nean[None, :]
    if den.ndim == 1:
        den = den[None, :]
    p_ssa = np.asarray(p_ssa_a1, dtype=np.float64)
    p_ref = np.asarray(p_ref_a1, dtype=np.float64)

    der_bit = np.where(anc == 0, 1, np.where(anc == 2, 0, -1)).astype(np.int8)

    def _derived_presence(mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        callable_any = (mat >= 0).any(axis=0) & (anc >= 0)
        present = np.zeros(len(anc), dtype=bool)
        for r in range(mat.shape[0]):
            row = mat[r]
            ok = (row >= 0) & (anc >= 0)
            dc = np.where(ok, np.where(anc == 0, row, 2 - row), -1)
            present |= dc >= 1
        return present, callable_any

    nean_pres, nean_call = _derived_presence(nean)
    den_pres, den_call = _derived_presence(den)
    both_lin_call = nean_call & den_call
    if extra_archaic_doses is not None:
        ext = np.asarray(extra_archaic_doses, dtype=np.int8)
        if ext.ndim == 1:
            ext = ext[None, :]
        ext_pres, ext_call = _derived_presence(ext)
    else:
        ext_pres = np.zeros(len(anc), dtype=bool)
        ext_call = np.zeros(len(anc), dtype=bool)

    p_ref_der = np.where(der_bit == 1, p_ref, np.where(der_bit == 0, 1.0 - p_ref, np.nan))
    p_ssa_der = np.where(der_bit == 1, p_ssa, np.where(der_bit == 0, 1.0 - p_ssa, np.nan))

    ssa_ok = np.isfinite(p_ssa_der)
    if min_ssa_obs is not None:
        ssa_ok &= np.asarray(min_ssa_obs, dtype=np.int64) >= int(min_ssa_n)
    maf_ok = np.isfinite(p_ref_der) & (p_ref_der >= min_ref_maf) & (p_ref_der <= max_ref_maf)

    in_primary = nean_pres | den_pres
    in_any_arch = in_primary | ext_pres
    arch_derived = (anc >= 0) & in_primary & ssa_ok & (p_ssa_der < max_ssa) & maf_ok
    # Strict human-derived: callable in at least one archaic, 0 derived copies in ALL Core4 + Ext4 archaics
    human_derived = (anc >= 0) & (nean_call | den_call | ext_call) & (~in_any_arch) & ssa_ok & maf_ok
    # Lineage code: 0=none, 1=nean_only, 2=den_only, 3=shared
    lineage = np.zeros(len(anc), dtype=np.int8)
    lineage[arch_derived & nean_pres & (~den_pres)] = 1
    lineage[arch_derived & (~nean_pres) & den_pres] = 2
    lineage[arch_derived & nean_pres & den_pres] = 3

    return {
        "derived_bit": der_bit,
        "p_ref_derived": p_ref_der,
        "p_ssa_derived": p_ssa_der,
        "archaic_derived": arch_derived,
        "human_derived": human_derived,
        "nean_present": nean_pres,
        "den_present": den_pres,
        "nean_callable": nean_call,
        "den_callable": den_call,
        "both_lineages_callable": both_lin_call,
        "lineage": lineage,
    }


def classify_archaic_pattern(
    minor_bits: np.ndarray,
    archaic_dosages: np.ndarray,
    archaic_names: list[str],
    nean_names: tuple[str, ...] | list[str],
    den_names: tuple[str, ...] | list[str],
    anc_dose: np.ndarray,
    p_ssa_minor: np.ndarray,
    *,
    primary_names: tuple[str, ...] | list[str] | None = None,
    max_ssa: float = 0.02,
) -> dict[str, Any]:
    """Classify a multi-marker pattern against ancestral outgroup, archaics, and SSA.

    Parameters
    ----------
    minor_bits : (M,) int8 in {0, 1} (`single_draws` value of the pattern's minor allele)
    archaic_dosages : (K, M) int8 in {-1, 0, 1, 2} (raw dosages at the M pattern sites)
    anc_dose : (M,) int8 in {-1, 0, 2} (raw ancestral dosage at the M pattern sites)
    p_ssa_minor : (M,) float64 minor-allele frequency in Sub-Saharan Africa
    """
    mb = np.asarray(minor_bits, dtype=np.int8)
    m = len(mb)
    pol = polarize_minor_diploid(np.asarray(archaic_dosages, dtype=np.int8), mb)  # (K, M) in {-1,0,1,2}
    anc_pol = polarize_minor_diploid(np.asarray(anc_dose, dtype=np.int8)[None, :], mb)[0]  # (M,) in {-1,0,2}
    p_ssa = np.asarray(p_ssa_minor, dtype=np.float64)

    idx_n = {n: i for i, n in enumerate(archaic_names)}
    nean_idxs = [idx_n[n] for n in nean_names if n in idx_n]
    den_idxs = [idx_n[n] for n in den_names if n in idx_n]
    prim_set = set(primary_names) if primary_names is not None else (set(nean_names) | set(den_names))

    n_pol = 0
    n_anc = 0
    n_der = 0
    n_arch_any = 0
    n_arch_low_ssa = 0
    n_nean_only = 0
    n_den_only = 0
    n_both_arch = 0
    n_modern_der = 0
    n_both_lin_call = 0

    for j in range(m):
        av = int(anc_pol[j])
        if av not in (0, 2):
            continue
        n_pol += 1
        nean_vals = [int(pol[i, j]) for i in nean_idxs if pol[i, j] >= 0]
        den_vals = [int(pol[i, j]) for i in den_idxs if pol[i, j] >= 0]
        if nean_vals and den_vals:
            n_both_lin_call += 1
        in_nean = any(v >= 1 for v in nean_vals)
        in_den = any(v >= 1 for v in den_vals)
        if av == 2:
            n_anc += 1
        else:
            n_der += 1
            if in_nean or in_den:
                n_arch_any += 1
                if in_nean and in_den:
                    n_both_arch += 1
                elif in_nean:
                    n_nean_only += 1
                else:
                    n_den_only += 1
                if math.isfinite(p_ssa[j]) and p_ssa[j] < max_ssa:
                    n_arch_low_ssa += 1
            elif nean_vals or den_vals:
                n_modern_der += 1

    forced_any = False
    forced_nean = False
    forced_den = False
    possible_any = False
    best_name = ""
    best_frac = -1.0
    per_arch: dict[str, dict[str, Any]] = {}
    nean_set = set(nean_names)
    den_set = set(den_names)

    for i, nm in enumerate(archaic_names):
        row = pol[i]
        nc = int((row >= 0).sum())
        has_min = int((row >= 1).sum())
        hom_min = int((row == 2).sum())
        het = int((row == 1).sum())
        hom_maj = int((row == 0).sum())
        possible = (nc >= max(1, math.ceil(0.5 * m))) and (hom_maj == 0)
        forced = (nc == m) and (hom_maj == 0) and (het <= 1)
        frac = has_min / max(nc, 1)
        per_arch[nm] = {
            "called": nc,
            "has_min": has_min,
            "hom_min": hom_min,
            "het": het,
            "possible": possible,
            "forced": forced,
        }
        if nm in prim_set:
            if forced:
                forced_any = True
                if nm in nean_set:
                    forced_nean = True
                if nm in den_set:
                    forced_den = True
            if possible:
                possible_any = True
            if nc >= max(2, math.ceil(0.5 * m)) and frac > best_frac:
                best_frac = frac
                best_name = nm

    if n_pol == 0:
        pclass = "unpolarized"
    elif n_arch_low_ssa >= max(2, math.ceil(0.5 * n_pol)):
        if n_den_only > n_nean_only and n_den_only >= 1:
            pclass = "archaic_derived_denisovan"
        elif n_nean_only > n_den_only and n_nean_only >= 1:
            pclass = "archaic_derived_neanderthal"
        else:
            pclass = "archaic_derived_shared"
    elif n_arch_low_ssa >= 1 and (n_modern_der >= 1 or n_anc >= 1):
        pclass = "mixed_archaic_composite"
    elif n_anc >= math.ceil(0.5 * n_pol):
        pclass = "ancestral_retained_ils"
    elif n_arch_any >= max(2, math.ceil(0.5 * n_pol)):
        pclass = "deep_archaic_ssa_shared"
    else:
        pclass = "modern_human_derived"

    return {
        "n_markers": m,
        "n_polarized": n_pol,
        "n_both_lineages_callable": n_both_lin_call,
        "n_ancestral": n_anc,
        "n_derived": n_der,
        "n_arch_derived_any_ssa": n_arch_any,
        "n_arch_derived_low_ssa": n_arch_low_ssa,
        "n_nean_only": n_nean_only,
        "n_den_only": n_den_only,
        "n_both_arch": n_both_arch,
        "n_modern_derived": n_modern_der,
        "forced_any_primary": forced_any,
        "forced_nean": forced_nean,
        "forced_den": forced_den,
        "possible_any_primary": possible_any,
        "best_primary_name": best_name,
        "best_primary_hit_frac": round(best_frac, 4) if best_frac >= 0 else None,
        "pattern_class": pclass,
        "per_archaic": per_arch,
    }


def score_two_half_pair(
    xi: np.ndarray,
    xj: np.ndarray,
    half1_mask: np.ndarray,
    half2_mask: np.ndarray,
    *,
    min_both: int = 50,
    min_a11: int = 5,
    min_z: float = 4.0,
) -> tuple[bool, float, float]:
    """Check replicated positive LD between two polarized single-draw columns across two site halves."""
    zs: list[float] = []
    for hmask in (half1_mask, half2_mask):
        a = xi[hmask]
        b = xj[hmask]
        both = (a >= 0) & (b >= 0)
        nb = int(both.sum())
        if nb < min_both:
            return False, float("nan"), float("nan")
        a1 = a[both] == 1
        b1 = b[both] == 1
        a11 = int((a1 & b1).sum())
        if a11 < min_a11:
            return False, float("nan"), float("nan")
        p1 = float(a1.mean())
        p2 = float(b1.mean())
        denom = math.sqrt(max(p1 * (1.0 - p1) * p2 * (1.0 - p2), 1e-12))
        r = ((a11 / nb) - p1 * p2) / denom
        z = r * math.sqrt(nb)
        if z < min_z:
            return False, float(z), float("nan")
        zs.append(float(z))
    return True, zs[0], zs[1]


def discover_replicated_pairs(
    dr_cat: np.ndarray,
    half1_mask: np.ndarray,
    half2_mask: np.ndarray,
    bps: np.ndarray,
    cms: np.ndarray,
    *,
    min_bp: int = 1_000,
    max_bp: int = 500_000,
    max_cm: float = 0.5,
    min_both: int = 50,
    min_a11: int = 5,
    min_z: float = 4.0,
) -> tuple[list[tuple[int, int, int, float]], list[tuple[int, int, float, float]]]:
    """Scan all intra-chromosomal pairs within [min_bp, max_bp] and <= max_cm across two halves.

    Returns `(tested_pairs, passed_pairs)` where `tested_pairs` holds `(i, j, bp_dist, cm_dist)`
    and `passed_pairs` holds `(i, j, z1, z2)`.
    """
    m = len(bps)
    tested: list[tuple[int, int, int, float]] = []
    passed: list[tuple[int, int, float, float]] = []
    for i in range(m):
        xi = dr_cat[:, i]
        for j in range(i + 1, m):
            d_cm = float(cms[j] - cms[i])
            d_bp = int(bps[j] - bps[i])
            if d_cm > max_cm or d_bp > max_bp:
                break
            if d_bp < min_bp:
                continue
            tested.append((i, j, d_bp, d_cm))
            ok, z1, z2 = score_two_half_pair(
                xi, dr_cat[:, j], half1_mask, half2_mask,
                min_both=min_both, min_a11=min_a11, min_z=min_z,
            )
            if ok:
                passed.append((i, j, z1, z2))
    return tested, passed


def match_spacing_control_pairs(
    target_pairs: list[tuple[int, int, int, float]],
    target_mafs: np.ndarray,
    ctrl_bps: np.ndarray,
    ctrl_cms: np.ndarray,
    ctrl_mafs: np.ndarray,
    *,
    target_local_density: np.ndarray | None = None,
    ctrl_local_density: np.ndarray | None = None,
    min_bp: int = 1_000,
    max_bp: int = 500_000,
    max_cm: float = 0.5,
    max_log_bp_diff: float = 0.25,
    max_cm_diff: float = 0.05,
    max_maf_diff: float = 0.02,
    return_target_indices: bool = False,
    seed_label: str = "archaic_ctrl2",
) -> list[tuple[int, int]] | list[tuple[int, int, int]]:
    """Match each tested archaic pair 1:1 to a strictly spacing- and MAF-matched control pair.

    Enforces exact pre-registered tolerances (`|log(bp'/bp)| <= max_log_bp_diff`,
    `|cm' - cm| <= max_cm_diff`, `|maf' - maf| <= max_maf_diff`) with zero MAF-relaxing
    fallback. When `target_local_density` and `ctrl_local_density` are supplied, local
    marker density similarity enters the candidate ranking inside the strict tolerance box.
    """
    if not target_pairs or len(ctrl_bps) < 2:
        return []
    # Enumerate candidate control pairs within [min_bp, max_bp] and <= max_cm
    c_i: list[int] = []
    c_j: list[int] = []
    c_lbp: list[float] = []
    c_cm: list[float] = []
    c_maf: list[float] = []
    c_dens: list[float] = []
    use_dens = target_local_density is not None and ctrl_local_density is not None
    mc = len(ctrl_bps)
    for i in range(mc):
        for j in range(i + 1, mc):
            d_cm = float(ctrl_cms[j] - ctrl_cms[i])
            d_bp = int(ctrl_bps[j] - ctrl_bps[i])
            if d_cm > max_cm or d_bp > max_bp:
                break
            if d_bp < min_bp:
                continue
            c_i.append(i)
            c_j.append(j)
            c_lbp.append(math.log(float(d_bp)))
            c_cm.append(d_cm)
            c_maf.append(0.5 * float(ctrl_mafs[i] + ctrl_mafs[j]))
            if use_dens:
                c_dens.append(0.5 * float(ctrl_local_density[i] + ctrl_local_density[j]))
    if not c_i:
        return []

    arr_lbp = np.array(c_lbp, dtype=np.float64)
    arr_cm = np.array(c_cm, dtype=np.float64)
    arr_maf = np.array(c_maf, dtype=np.float64)
    arr_dens = np.array(c_dens, dtype=np.float64) if use_dens else None
    dens_scale = max(float(np.std(arr_dens)), 1.0) if arr_dens is not None and len(arr_dens) > 1 else 1.0
    used = np.zeros(len(c_i), dtype=bool)
    rng = np.random.default_rng(deterministic_seed(f"archaic_ctrl2:{seed_label}"))

    matched_pairs: list[tuple[int, int]] = []
    matched_with_target: list[tuple[int, int, int]] = []
    for t_idx, (ti, tj, d_bp, d_cm) in enumerate(target_pairs):
        tlbp = math.log(max(float(d_bp), 1.0))
        tmaf = 0.5 * float(target_mafs[ti] + target_mafs[tj])
        ok = (
            (~used)
            & (np.abs(arr_lbp - tlbp) <= max_log_bp_diff)
            & (np.abs(arr_cm - d_cm) <= max_cm_diff)
            & (np.abs(arr_maf - tmaf) <= max_maf_diff)
        )
        cands = np.flatnonzero(ok)
        if len(cands) == 0:
            continue
        score = (
            ((arr_lbp[cands] - tlbp) / max_log_bp_diff) ** 2
            + ((arr_cm[cands] - d_cm) / max_cm_diff) ** 2
            + ((arr_maf[cands] - tmaf) / max_maf_diff) ** 2
        )
        if arr_dens is not None and target_local_density is not None:
            tdens = 0.5 * float(target_local_density[ti] + target_local_density[tj])
            score = score + 0.5 * (((arr_dens[cands] - tdens) / dens_scale) ** 2)
        best_rel = int(np.argmin(score + rng.uniform(0.0, 1e-9, size=len(cands))))
        pick = int(cands[best_rel])
        used[pick] = True
        matched_pairs.append((c_i[pick], c_j[pick]))
        matched_with_target.append((t_idx, c_i[pick], c_j[pick]))
    return matched_with_target if return_target_indices else matched_pairs


def connected_components_from_pairs(
    pairs: list[tuple[int, int, float, float]] | list[tuple[int, int]],
    *,
    min_size: int = 3,
) -> list[list[int]]:
    """Build deterministic sorted connected components from undirected pair edges."""
    adj: dict[int, set[int]] = defaultdict(set)
    for row in pairs:
        u, v = int(row[0]), int(row[1])
        adj[u].add(v)
        adj[v].add(u)
    visited: set[int] = set()
    comps: list[list[int]] = []
    for start in sorted(adj):
        if start in visited:
            continue
        comp = []
        stack = [start]
        visited.add(start)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in sorted(adj[u]):
                if v not in visited:
                    visited.add(v)
                    stack.append(v)
        comp.sort()
        if len(comp) >= min_size:
            comps.append(comp)
    return comps


def stratified_bin_enrichment(
    values: np.ndarray,
    target_mask: np.ndarray,
    strata: list[tuple[Any, ...]],
    *,
    n_perm: int = 999,
    seed_label: str = "archaic_bait_enrichment",
) -> dict[str, Any]:
    """Confound-stratified permutation test across genomic bins (e.g. controlling bait density)."""
    vals = np.asarray(values, dtype=np.float64)
    tmask = np.asarray(target_mask, dtype=bool)
    n_t = int(tmask.sum())
    if n_t == 0:
        return {"n_target_bins": 0, "obs_mean": None, "null_mean": None, "p_ge": None}
    obs_mean = float(vals[tmask].mean())

    by_stratum: dict[tuple[Any, ...], list[int]] = defaultdict(list)
    target_per_stratum: dict[tuple[Any, ...], int] = defaultdict(int)
    for i, st in enumerate(strata):
        by_stratum[st].append(i)
        if tmask[i]:
            target_per_stratum[st] += 1

    pools = [(np.array(by_stratum[st], dtype=np.int64), cnt) for st, cnt in sorted(target_per_stratum.items())]
    rng = np.random.default_rng(deterministic_seed(f"archaic_bait_enrichment:{seed_label}"))
    null_means = np.empty(n_perm, dtype=np.float64)
    for b in range(n_perm):
        total = 0.0
        for pool, cnt in pools:
            pick = rng.choice(pool, size=cnt, replace=False) if len(pool) >= cnt else rng.choice(pool, size=cnt, replace=True)
            total += float(vals[pick].sum())
        null_means[b] = total / n_t
    p_ge = float((1 + int((null_means >= obs_mean - 1e-12).sum())) / (n_perm + 1))
    return {
        "n_target_bins": n_t,
        "obs_mean": round(obs_mean, 5),
        "null_mean": round(float(null_means.mean()), 5),
        "fold": round(obs_mean / max(float(null_means.mean()), 1e-9), 3),
        "p_ge": round(p_ge, 5),
    }
