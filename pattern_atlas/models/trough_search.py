"""Pure numerical models for targeted autosomal recombination-trough `mini-Y` searches.

Zero I/O or study pins. Implements:
- Unascertained dual-scale (`20 kb` + `50 kb`) recombination-trough selection with cross-map
  concordance filtering and `<= 80 kb` window tiling for longer deserts.
- Diploid two-copy `K = 1` vs. `K = 2` EM discovery inside troughs strictly on `Roles 0+1`,
  with a `pi_bg >= 0.30` trunk gate (excluding 2-haplotype Yin-Yang blocks), physical spacing
  checks, internal two-role consistency, and greedy disjoint deduplication.
- Out-of-sample evaluation of secondary linear nested `K = 2` chains (`C` vs. `C+D`).
- Exact within-superpopulation Hardy-Weinberg equilibrium (`F_IS` + exact Wigginton tail)
  paralog / segmental-duplication screening on diploid `1000G` Phase 3 donors.
- Physical-spacing and UDG transition-class balance audits.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from hashlib import sha256
import math
from typing import Any, Mapping, Sequence

import numpy as np

from .lineage_families import (
    evaluate_core,
    evaluate_nested_extension,
    fit_k2_two_copy_component,
)
from .markers import prescreen_visible_components

TV_NON_PAL = frozenset({("A", "C"), ("C", "A"), ("G", "T"), ("T", "G")})
DEAM_TI = frozenset({("C", "T"), ("T", "C"), ("G", "A"), ("A", "G")})
# Distinguishing C/T vs G/A (both C->T / G->A deamination channels vs T->C / A->G depends on ancestral/minor direction;
# at the SNP-pair level on 1240K, C/T and G/A are all pyrimidine/purine transitions: C/T (and G/A on reverse strand)
# are the deamination-susceptible SNP pairs when T/A is minor, whereas A/G (or T/C) when G/C is minor are non-deamination).
CT_GA_PAIRS = frozenset({("C", "T"), ("T", "C"), ("G", "A"), ("A", "G")})


def count_spaced_positions(bps: Sequence[int], min_gap_bp: int = 500) -> int:
    """Count maximum subset of sorted positions mutually separated by `>= min_gap_bp`."""
    if not bps:
        return 0
    ordered = sorted(int(b) for b in bps)
    cnt = 1
    last = ordered[0]
    for b in ordered[1:]:
        if b - last >= min_gap_bp:
            cnt += 1
            last = b
    return cnt


def select_recombination_troughs(
    chrom: int,
    bps: np.ndarray,
    cms: np.ndarray,
    atlas_bps: np.ndarray,
    atlas_cms: np.ndarray,
    is_tv: np.ndarray,
    *,
    catalog_intervals: Sequence[tuple[int, int, str]] = (),
    win_sizes_bp: Sequence[int] = (20_000, 50_000),
    step_bp: int = 10_000,
    min_markers: int = 8,
    min_span_bp: int = 10_000,
    max_gap_bp: int = 50_000,
    max_rate_cm_mb: float = 0.10,
    max_atlas_rate_cm_mb: float = 0.20,
    tile_width_bp: int = 80_000,
    tile_step_bp: int = 40_000,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Select unascertained `< max_rate_cm_mb` troughs and `<= tile_width_bp` search windows.

    All inputs must already exclude structural masks (MHC, `8p23`, `17q21.31`, centromeres)
    and be sorted strictly by increasing `bps`.
    """
    pos = np.asarray(bps, dtype=np.int64)
    cm_arr = np.asarray(cms, dtype=np.float64)
    abps = np.asarray(atlas_bps, dtype=np.int64)
    acms = np.asarray(atlas_cms, dtype=np.float64)
    tv_arr = np.asarray(is_tv, dtype=bool)
    n = len(pos)
    if n < min_markers or len(abps) < 2:
        return [], []
    if np.any(np.diff(pos) <= 0):
        raise ValueError("bps must be strictly increasing")

    raw_iv: list[tuple[int, int, int, int]] = []
    lo_chr, hi_chr = int(pos[0]), int(pos[-1])
    for win_bp in win_sizes_bp:
        for s in range(lo_chr, hi_chr - min_span_bp + 1, step_bp):
            e = s + int(win_bp)
            i0 = int(np.searchsorted(pos, s, side="left"))
            i1 = int(np.searchsorted(pos, e, side="right")) - 1
            if i1 - i0 + 1 < min_markers:
                continue
            span = int(pos[i1] - pos[i0])
            if span < min_span_bp:
                continue
            if int(np.diff(pos[i0:i1 + 1]).max()) > max_gap_bp:
                continue
            rate = float((cm_arr[i1] - cm_arr[i0]) / (span / 1e6))
            if rate < max_rate_cm_mb:
                raw_iv.append((int(pos[i0]), int(pos[i1]), i0, i1))

    if not raw_iv:
        return [], []

    raw_iv.sort()
    merged: list[list[int]] = []
    for s_bp, e_bp, i0, i1 in raw_iv:
        if not merged or s_bp > merged[-1][1]:
            merged.append([s_bp, e_bp, i0, i1])
        else:
            if e_bp > merged[-1][1]:
                merged[-1][1] = e_bp
                merged[-1][3] = i1

    troughs: list[dict[str, Any]] = []
    search_wins: list[dict[str, Any]] = []
    for s_bp, e_bp, i0, i1 in merged:
        span = e_bp - s_bp
        if span < min_span_bp:
            continue
        rn = float((cm_arr[i1] - cm_arr[i0]) / (span / 1e6))
        ra = float((float(np.interp(e_bp, abps, acms)) - float(np.interp(s_bp, abps, acms))) / (span / 1e6))
        if rn >= max_rate_cm_mb or ra >= max_atlas_rate_cm_mb:
            continue
        n_m = i1 - i0 + 1
        n_tv = int(tv_arr[i0:i1 + 1].sum())
        ov_loci = sorted({lid for clo, chi, lid in catalog_intervals if not (e_bp < clo or s_bp > chi)})
        cat_ov = "subtrough_inside_catalog" if ov_loci else "novel_trough"
        rate_band = "ultra_deep_lt005" if rn < 0.05 else "deep_005_010"
        tid = f"tr_c{chrom:02d}_{s_bp}_{e_bp}"
        troughs.append({
            "trough_id": tid,
            "chrom": int(chrom),
            "start_bp": int(s_bp),
            "end_bp": int(e_bp),
            "i0": int(i0),
            "i1": int(i1),
            "span_bp": int(span),
            "rate_native": round(rn, 5),
            "rate_atlas": round(ra, 5),
            "n_markers": int(n_m),
            "n_tv": int(n_tv),
            "rate_band": rate_band,
            "catalog_overlap": cat_ov,
            "overlap_loci": ov_loci,
        })

        if span <= tile_width_bp:
            search_wins.append({
                "win_id": f"{tid}_w0",
                "trough_id": tid,
                "chrom": int(chrom),
                "start_bp": int(s_bp),
                "end_bp": int(e_bp),
                "i0": int(i0),
                "i1": int(i1),
                "span_bp": int(span),
                "rate_native": round(rn, 5),
                "rate_atlas": round(ra, 5),
                "rate_band": rate_band,
                "trough_class": "compact_10_80kb",
                "catalog_overlap": cat_ov,
                "overlap_loci": ov_loci,
            })
        else:
            cur = s_bp
            w_idx = 0
            while cur < e_bp:
                w_end = min(e_bp, cur + tile_width_bp)
                j0 = int(np.searchsorted(pos, cur, side="left"))
                j1 = int(np.searchsorted(pos, w_end, side="right")) - 1
                if j1 - j0 + 1 >= min_markers and int(pos[j1] - pos[j0]) >= min_span_bp:
                    w_span = int(pos[j1] - pos[j0])
                    w_rn = float((cm_arr[j1] - cm_arr[j0]) / (w_span / 1e6))
                    w_ra = float((float(np.interp(int(pos[j1]), abps, acms)) - float(np.interp(int(pos[j0]), abps, acms))) / (w_span / 1e6))
                    search_wins.append({
                        "win_id": f"{tid}_w{w_idx}",
                        "trough_id": tid,
                        "chrom": int(chrom),
                        "start_bp": int(pos[j0]),
                        "end_bp": int(pos[j1]),
                        "i0": int(j0),
                        "i1": int(j1),
                        "span_bp": w_span,
                        "rate_native": round(w_rn, 5),
                        "rate_atlas": round(w_ra, 5),
                        "rate_band": rate_band,
                        "trough_class": "tiled_80kb_in_long_trough",
                        "catalog_overlap": cat_ov,
                        "overlap_loci": ov_loci,
                    })
                    w_idx += 1
                if w_end >= e_bp:
                    break
                cur += tile_step_bp

    return troughs, search_wins


def _strict_part_masks(
    mat: np.ndarray,
    indices: Sequence[int],
    states: Sequence[int],
) -> tuple[np.ndarray, np.ndarray]:
    """Return `(any_match_no_mismatch, zero_match)` across individuals on `(indices, states)`."""
    sub = mat[list(indices)]
    st = np.asarray(states, dtype=np.int8)[:, None]
    obs = sub >= 0
    hit = sub == st
    any_ok = (obs.sum(axis=0) >= 1) & ((obs & (~hit)).sum(axis=0) == 0)
    zero_hit = (obs & hit).sum(axis=0) == 0
    return any_ok, zero_hit


def _def_id(prefix: str, chrom: int, bps: Sequence[int], states: Sequence[int]) -> str:
    body = f"{prefix}|{chrom}|" + ",".join(f"{b}={s}" for b, s in zip(bps, states, strict=True))
    return f"{prefix}_" + sha256(body.encode()).hexdigest()[:16]


def discover_trough_candidates(
    chrom: int,
    draws_r0: np.ndarray,
    draws_r1: np.ndarray,
    bps: np.ndarray,
    search_windows: Sequence[Mapping[str, Any]],
    *,
    min_call_rate: float = 0.50,
    min_maf: float = 0.02,
    max_maf: float = 0.35,
    z_pair_min: float = 3.0,
    min_joint: int = 6,
    min_comp_size: int = 5,
    max_comp_size: int = 24,
    min_mass: float = 10.0,
    min_pi_bg: float = 0.30,
    hi_cut: float = 0.75,
    lo_cut: float = 0.25,
    core_bg_sep: float = 0.45,
    min_def_span_bp: int = 5_000,
    max_def_span_bp: int = 80_000,
    min_spaced_markers: int = 3,
    min_spacing_bp: int = 500,
    min_role_hits: int = 3,
) -> dict[str, Any]:
    """Discover diploid `K = 2` branched and linear nested candidates inside `search_windows`.

    All allele-frequency estimation, polarity orientation, component extraction, EM fitting,
    two-role filtering, and disjoint deduplication run strictly on `draws_r0` and `draws_r1`.
    Input draws have shape `(M, N_r)` in `{-1, 0, 1}` (first-allele coded).
    """
    pos = np.asarray(bps, dtype=np.int64)
    d0 = np.asarray(draws_r0, dtype=np.int8)
    d1 = np.asarray(draws_r1, dtype=np.int8)
    M = len(pos)
    if d0.shape[0] != M or d1.shape[0] != M:
        raise ValueError("draws_r0/draws_r1 row count must match bps")

    d01 = np.hstack((d0, d1))
    obs01 = d01 >= 0
    call_rate = obs01.mean(axis=1)
    n_obs01 = obs01.sum(axis=1)
    p1_01 = np.where(n_obs01 > 0, (d01 == 1).sum(axis=1) / np.maximum(n_obs01, 1), 0.0)
    minor_is_1 = p1_01 <= 0.5
    maf01 = np.where(minor_is_1, p1_01, 1.0 - p1_01)
    elig_mask = (call_rate >= min_call_rate) & (maf01 >= min_maf) & (maf01 <= max_maf)

    # Orient strictly using Roles 0+1 minor allele (1 = minor)
    m1_col = minor_is_1[:, None]
    o0 = np.where(d0 < 0, -1, np.where(m1_col, d0, 1 - d0)).astype(np.int8)
    o1 = np.where(d1 < 0, -1, np.where(m1_col, d1, 1 - d1)).astype(np.int8)
    o01 = np.hstack((o0, o1))

    counts: Counter = Counter()
    raw_branched: list[dict[str, Any]] = []
    raw_nested: list[dict[str, Any]] = []
    seen_sigs: set[tuple[Any, ...]] = set()

    for win in search_windows:
        counts["windows_scanned"] += 1
        i0, i1 = int(win["i0"]), int(win["i1"])
        loc_ix = np.arange(i0, i1 + 1, dtype=np.int64)
        loc_elig = loc_ix[elig_mask[loc_ix]]
        if len(loc_elig) < min_comp_size:
            continue
        counts["windows_with_min_elig"] += 1
        sub_nm = o01[loc_elig].T  # (N_01, M_w)
        comps = prescreen_visible_components(
            sub_nm,
            z_pair_min=z_pair_min,
            min_joint=min_joint,
            min_comp_size=min_comp_size,
            max_comp_size=max_comp_size,
        )
        counts["components_tested"] += len(comps)
        for comp in comps:
            chr_ix = tuple(int(loc_elig[k]) for k in comp)
            comp_draws = sub_nm[:, list(comp)]
            comp_p0 = maf01[list(chr_ix)]
            fitted = fit_k2_two_copy_component(comp_draws, comp_p0)
            if fitted is None:
                continue
            mod1, ll1, mod2, ll2, mass2 = fitted
            pi_bg = float(mod2.pi[0])
            mass_a, mass_b = float(mass2[1]), float(mass2[2])
            lrt = 2.0 * (ll2 - ll1)
            n_eff = max(20.0, mass_a + mass_b)
            bic_gain = lrt - (len(comp) + 1) * math.log(n_eff)

            if lrt < max(16.0, 2.0 * (len(comp) + 1) + 6.0) or bic_gain < 2.0:
                continue
            if min(mass_a, mass_b) < min_mass:
                continue
            if pi_bg < min_pi_bg:
                counts["rejected_yinyang_pi_bg"] += 1
                continue

            bg = mod2.theta[0]
            h1 = mod2.theta[1]
            h2 = mod2.theta[2]
            c_ix: list[int] = []
            c_st: list[int] = []
            a_ix: list[int] = []
            a_st: list[int] = []
            b_ix: list[int] = []
            b_st: list[int] = []

            for loc_j, cj in enumerate(chr_ix):
                p_bg, p1, p2 = float(bg[loc_j]), float(h1[loc_j]), float(h2[loc_j])
                if p1 >= hi_cut and p2 >= hi_cut and (min(p1, p2) - p_bg) >= core_bg_sep:
                    c_ix.append(cj)
                    c_st.append(1)
                elif p1 <= lo_cut and p2 <= lo_cut and p_bg >= 0.15 and (p_bg - max(p1, p2)) >= core_bg_sep:
                    c_ix.append(cj)
                    c_st.append(0)
                elif p1 >= hi_cut and p2 <= lo_cut:
                    a_ix.append(cj)
                    a_st.append(1)
                elif p2 >= hi_cut and p1 <= lo_cut:
                    b_ix.append(cj)
                    b_st.append(1)

            if sum(c_st) < 1:
                continue

            # Branching case: shared core >= 2, both A >= 1 and B >= 1
            if len(c_ix) >= 2 and len(a_ix) >= 1 and len(b_ix) >= 1:
                if (tuple(a_ix), tuple(a_st)) > (tuple(b_ix), tuple(b_st)):
                    a_ix, b_ix = b_ix, a_ix
                    a_st, b_st = b_st, a_st
                    mass_a, mass_b = mass_b, mass_a
                all_ix = sorted(c_ix + a_ix + b_ix)
                all_bps = [int(pos[u]) for u in all_ix]
                s_bp, e_bp = all_bps[0], all_bps[-1]
                span = e_bp - s_bp
                if span < min_def_span_bp or span > max_def_span_bp:
                    counts["rejected_span_branched"] += 1
                    continue
                if count_spaced_positions(all_bps, min_gap_bp=min_spacing_bp) < min_spaced_markers:
                    counts["rejected_spacing_branched"] += 1
                    continue

                # Internal two-role consistency strictly inside Roles 0 and 1
                r0_c_ok, _ = _strict_part_masks(o0, c_ix, c_st)
                r0_a_ok, r0_a_z = _strict_part_masks(o0, a_ix, a_st)
                r0_b_ok, r0_b_z = _strict_part_masks(o0, b_ix, b_st)
                n_a0 = int((r0_c_ok & r0_a_ok & r0_b_z).sum())
                n_b0 = int((r0_c_ok & r0_b_ok & r0_a_z).sum())

                r1_c_ok, _ = _strict_part_masks(o1, c_ix, c_st)
                r1_a_ok, r1_a_z = _strict_part_masks(o1, a_ix, a_st)
                r1_b_ok, r1_b_z = _strict_part_masks(o1, b_ix, b_st)
                n_a1 = int((r1_c_ok & r1_a_ok & r1_b_z).sum())
                n_b1 = int((r1_c_ok & r1_b_ok & r1_a_z).sum())

                if min(n_a0, n_b0, n_a1, n_b1) < min_role_hits:
                    counts["rejected_role_consistency_branched"] += 1
                    continue

                sig = ("br", tuple(c_ix), tuple(c_st), tuple(a_ix), tuple(a_st), tuple(b_ix), tuple(b_st))
                if sig in seen_sigs:
                    continue
                seen_sigs.add(sig)
                all_ordered_ix = c_ix + a_ix + b_ix
                all_ordered_st = c_st + a_st + b_st
                did = _def_id("trbr", chrom, [int(pos[u]) for u in all_ordered_ix], all_ordered_st)
                counts["raw_branched_nominated"] += 1
                raw_branched.append({
                    "kind": "branched",
                    "def_id": did,
                    "chrom": int(chrom),
                    "trough_id": str(win["trough_id"]),
                    "win_id": str(win["win_id"]),
                    "trough_class": str(win["trough_class"]),
                    "rate_band": str(win["rate_band"]),
                    "trough_rate_native": float(win["rate_native"]),
                    "trough_rate_atlas": float(win["rate_atlas"]),
                    "catalog_overlap": str(win["catalog_overlap"]),
                    "overlap_loci": list(win["overlap_loci"]),
                    "core_ix": list(c_ix),
                    "core_st": list(c_st),
                    "ext_a_ix": list(a_ix),
                    "ext_a_st": list(a_st),
                    "ext_b_ix": list(b_ix),
                    "ext_b_st": list(b_st),
                    "start_bp": int(s_bp),
                    "end_bp": int(e_bp),
                    "span_bp": int(span),
                    "span_class": "span_10_80kb" if span >= 10_000 else "span_5_10kb",
                    "lrt": round(float(lrt), 4),
                    "bic_gain": round(float(bic_gain), 4),
                    "pi_bg": round(pi_bg, 4),
                    "mass_a": round(mass_a, 2),
                    "mass_b": round(mass_b, 2),
                    "r0_a_only": n_a0,
                    "r0_b_only": n_b0,
                    "r1_a_only": n_a1,
                    "r1_b_only": n_b1,
                })

            # Secondary linear nested K=2 case: core >= 3, one derived branch >= 2, rival == 0
            elif len(c_ix) >= 3 and ((len(a_ix) >= 2 and len(b_ix) == 0) or (len(b_ix) >= 2 and len(a_ix) == 0)):
                d_ix, d_st = (a_ix, a_st) if len(a_ix) >= 2 else (b_ix, b_st)
                all_ix = sorted(c_ix + d_ix)
                all_bps = [int(pos[u]) for u in all_ix]
                s_bp, e_bp = all_bps[0], all_bps[-1]
                span = e_bp - s_bp
                if span < min_def_span_bp or span > max_def_span_bp:
                    counts["rejected_span_nested"] += 1
                    continue
                if count_spaced_positions(all_bps, min_gap_bp=min_spacing_bp) < min_spaced_markers:
                    counts["rejected_spacing_nested"] += 1
                    continue

                # Internal two-role check: both C+D and C-only present in Role 0 and Role 1
                ok_roles = True
                role_cd = []
                role_c0 = []
                for om in (o0, o1):
                    c_ok, _ = _strict_part_masks(om, c_ix, c_st)
                    d_ok, d_z = _strict_part_masks(om, d_ix, d_st)
                    d_obs_any = (om[list(d_ix)] >= 0).any(axis=0)
                    n_cd = int((c_ok & d_ok).sum())
                    n_c0 = int((c_ok & d_obs_any & d_z).sum())
                    if n_cd < min_role_hits or n_c0 < min_role_hits:
                        ok_roles = False
                        break
                    role_cd.append(n_cd)
                    role_c0.append(n_c0)
                if not ok_roles:
                    counts["rejected_role_consistency_nested"] += 1
                    continue

                sig = ("nst", tuple(c_ix), tuple(c_st), tuple(d_ix), tuple(d_st))
                if sig in seen_sigs:
                    continue
                seen_sigs.add(sig)
                did = _def_id("trnst", chrom, [int(pos[u]) for u in (c_ix + d_ix)], c_st + d_st)
                counts["raw_nested_nominated"] += 1
                raw_nested.append({
                    "kind": "nested_k2",
                    "def_id": did,
                    "chrom": int(chrom),
                    "trough_id": str(win["trough_id"]),
                    "win_id": str(win["win_id"]),
                    "trough_class": str(win["trough_class"]),
                    "rate_band": str(win["rate_band"]),
                    "trough_rate_native": float(win["rate_native"]),
                    "trough_rate_atlas": float(win["rate_atlas"]),
                    "catalog_overlap": str(win["catalog_overlap"]),
                    "overlap_loci": list(win["overlap_loci"]),
                    "core_ix": list(c_ix),
                    "core_st": list(c_st),
                    "ext_d_ix": list(d_ix),
                    "ext_d_st": list(d_st),
                    "start_bp": int(s_bp),
                    "end_bp": int(e_bp),
                    "span_bp": int(span),
                    "span_class": "span_10_80kb" if span >= 10_000 else "span_5_10kb",
                    "lrt": round(float(lrt), 4),
                    "bic_gain": round(float(bic_gain), 4),
                    "pi_bg": round(pi_bg, 4),
                    "mass_a": round(mass_a, 2),
                    "mass_b": round(mass_b, 2),
                    "r0_cd": role_cd[0],
                    "r1_cd": role_cd[1],
                    "r0_c0": role_c0[0],
                    "r1_c0": role_c0[1],
                })

    def _dedup_disjoint(items: list[dict[str, Any]]) -> list[dict[str, Any]]:
        items.sort(key=lambda r: (-r["bic_gain"], r["start_bp"], r["end_bp"], r["def_id"]))
        kept: list[dict[str, Any]] = []
        for c in items:
            if any(not (c["end_bp"] < k["start_bp"] or c["start_bp"] > k["end_bp"]) for k in kept):
                continue
            kept.append(c)
        kept.sort(key=lambda r: (r["start_bp"], r["end_bp"], r["def_id"]))
        return kept

    disjoint_br = _dedup_disjoint(raw_branched)
    disjoint_nst = _dedup_disjoint(raw_nested)
    counts["disjoint_branched"] = len(disjoint_br)
    counts["disjoint_nested"] = len(disjoint_nst)

    return {
        "minor_is_1": minor_is_1,
        "maf01": maf01,
        "call_rate": call_rate,
        "o0": o0,
        "o1": o1,
        "o01": o01,
        "branched": disjoint_br,
        "nested": disjoint_nst,
        "counts": dict(counts),
    }


def evaluate_nested_k2_candidate(
    draws_train: np.ndarray,
    draws_eval: np.ndarray,
    core_loc: Sequence[int],
    ext_d_loc: Sequence[int],
    core_states: Sequence[int],
    ext_d_states: Sequence[int],
    p_m0_train: np.ndarray,
    p_m0_eval: np.ndarray,
    maf_all: np.ndarray,
    eval_strata: np.ndarray,
    eval_sites: Sequence[Any] | np.ndarray,
    *,
    n_boot: int = 1000,
    boot_seed: str = "nested",
) -> dict[str, Any]:
    """Evaluate a secondary linear `nested_k2` candidate (`C` vs. `C+D`) strictly out-of-sample."""
    c_ix = list(core_loc)
    d_ix = list(ext_d_loc)
    core_res = evaluate_core(
        draws_train[c_ix],
        draws_eval[c_ix],
        core_states,
        p_m0_train[c_ix],
        p_m0_eval[c_ix],
        maf_all[c_ix],
        eval_strata,
        eval_sites,
        n_boot=n_boot,
        boot_seed=boot_seed + "|core",
    )

    ext_res = []
    for k, dj in enumerate(d_ix):
        er = evaluate_nested_extension(
            draws_train[c_ix],
            draws_eval[c_ix],
            core_states,
            draws_train[dj],
            draws_eval[dj],
            int(ext_d_states[k]),
            p_m0_train[c_ix],
            p_m0_eval[c_ix],
            p_m0_train[dj],
            p_m0_eval[dj],
            maf_all[c_ix],
            eval_strata,
            eval_sites,
            is_interior=True,
        )
        ext_res.append(er)

    core_ok = (
        bool(core_res["all_sufficient"])
        and float(core_res["pooled_gain_m0"]) > 0.0
        and math.isfinite(float(core_res["pooled_ci_lo"]))
        and float(core_res["pooled_ci_lo"]) > 0.0
    )

    def _ext_ok(e: Mapping[str, Any]) -> bool:
        return (
            int(e["hits_fwd"]) >= 3
            and int(e["sites_fwd"]) >= 2
            and float(e["gain_fwd_m0"]) > 0.0
            and int(e["hits_rev"]) >= 3
            and int(e["sites_rev"]) >= 2
            and float(e["gain_rev_m0"]) > 0.0
            and float(e["chrom_containment"]) >= 0.50
            and float(e["mean_post_given_d1"]) >= float(e["mean_post_marginal"]) + 0.15
        )

    all_ext_ok = bool(ext_res) and all(_ext_ok(e) for e in ext_res)
    max_floor = max([float(core_res["max_floor"])] + [float(e["floor_fwd"]) for e in ext_res])
    max_p = max([float(core_res["max_p"])] + [float(e["p_fwd"]) for e in ext_res]) if (core_ok and all_ext_ok) else 1.0
    min_cont = min(float(e["chrom_containment"]) for e in ext_res) if ext_res else 0.0
    min_hits = min(int(e["hits_rev"]) for e in ext_res) if ext_res else 0
    pooled_fwd = sum(float(e["gain_fwd_m0"]) for e in ext_res)
    pooled_rev = sum(float(e["gain_rev_m0"]) for e in ext_res)

    return {
        "core_gain_m0": round(float(core_res["pooled_gain_m0"]), 4),
        "core_ci_lo": round(float(core_res["pooled_ci_lo"]), 4) if math.isfinite(float(core_res["pooled_ci_lo"])) else None,
        "core_ok": core_ok,
        "all_ext_ok": all_ext_ok,
        "n_ext_d": len(d_ix),
        "min_hits_rev": min_hits,
        "min_chrom_containment": round(min_cont, 4),
        "pooled_gain_fwd_m0": round(pooled_fwd, 4),
        "pooled_gain_rev_m0": round(pooled_rev, 4),
        "max_floor": float(max_floor),
        "max_p": float(max_p),
        "sufficient": bool(core_ok and all_ext_ok),
    }


def exact_hwe_two_sided_p(n_aa: int, n_ab: int, n_bb: int) -> float:
    """Exact two-sided Hardy-Weinberg equilibrium p-value (Wigginton et al. 2005)."""
    n_aa, n_ab, n_bb = int(n_aa), int(n_ab), int(n_bb)
    n = n_aa + n_ab + n_bb
    if n <= 0:
        return 1.0
    n_a = 2 * n_aa + n_ab
    n_b = 2 * n_bb + n_ab
    if n_a == 0 or n_b == 0:
        return 1.0
    rare = min(n_a, n_b)
    # Constant log factor: log(N!) + log(n_a!) + log(n_b!) - log((2N)!)
    c_log = math.lgamma(n + 1) + math.lgamma(n_a + 1) + math.lgamma(n_b + 1) - math.lgamma(2 * n + 1)
    log2 = math.log(2.0)

    def _log_p(k_het: int) -> float:
        r_hom = (rare - k_het) // 2
        c_hom = n - k_het - r_hom
        return c_log + k_het * log2 - math.lgamma(r_hom + 1) - math.lgamma(k_het + 1) - math.lgamma(c_hom + 1)

    start_k = rare & 1
    log_ps = [_log_p(k) for k in range(start_k, rare + 1, 2)]
    obs_idx = (n_ab - start_k) // 2
    obs_lp = log_ps[obs_idx]
    max_lp = max(log_ps)
    probs = [math.exp(lp - max_lp) for lp in log_ps]
    tot = sum(probs)
    # Include all outcomes with probability <= observed probability (with tiny float tolerance)
    tail = sum(p for lp, p in zip(log_ps, probs, strict=True) if lp <= obs_lp + 1e-12)
    return min(1.0, max(0.0, tail / tot))


def hwe_paralog_audit(
    gt_diploid: np.ndarray,
    superpops: Sequence[str],
    bps: Sequence[int] | None = None,
    *,
    check_superpops: Sequence[str] = ("AFR", "EAS", "EUR", "SAS"),
    min_sp_n: int = 50,
    min_maf: float = 0.02,
    fis_cut: float = -0.15,
    p_cut: float = 1e-4,
    min_flagged_markers: int = 2,
) -> dict[str, Any]:
    """Screen a locus's diploid genotypes `(L, N_donors, 2)` for within-superpopulation HWE excess heterozygosity.

    Paralogous mapping / segmental-duplication collapses create strong heterozygote excess
    (`F_IS << 0`, exact HWE `p << 1e-4`) inside homogeneous superpopulations.
    """
    gt = np.asarray(gt_diploid, dtype=np.int8)
    if gt.ndim != 3 or gt.shape[2] != 2:
        raise ValueError("gt_diploid must have shape (L, N_donors, 2)")
    L, N, _ = gt.shape
    if len(superpops) != N:
        raise ValueError("superpops length must match N_donors")

    sp_indices: dict[str, np.ndarray] = {}
    for sp in check_superpops:
        ix = np.array([i for i, s in enumerate(superpops) if s == sp], dtype=np.int64)
        if len(ix) >= min_sp_n:
            sp_indices[sp] = ix

    dos = gt[:, :, 0] + gt[:, :, 1]  # (L, N) in {0, 1, 2}
    min_fis = 1.0
    min_p_excess = 1.0
    flagged_markers: list[dict[str, Any]] = []
    n_tested_markers = 0

    for j in range(L):
        row = dos[j]
        marker_worst_fis = 1.0
        marker_worst_p = 1.0
        marker_worst_sp = ""
        tested = False
        for sp, ix in sp_indices.items():
            sub = row[ix]
            n_sp = len(sub)
            n0 = int((sub == 0).sum())
            n1 = int((sub == 1).sum())
            n2 = int((sub == 2).sum())
            p_alt = (n1 + 2 * n2) / (2.0 * n_sp)
            maf = min(p_alt, 1.0 - p_alt)
            if maf < min_maf:
                continue
            tested = True
            h_exp = 2.0 * p_alt * (1.0 - p_alt)
            h_obs = n1 / float(n_sp)
            fis = 1.0 - (h_obs / h_exp)
            if fis < marker_worst_fis:
                marker_worst_fis = fis
            if fis < 0.0:
                ph = exact_hwe_two_sided_p(n0, n1, n2)
                if fis < fis_cut and ph < p_cut and ph < marker_worst_p:
                    marker_worst_p = ph
                    marker_worst_sp = sp
                if ph < min_p_excess:
                    min_p_excess = ph
        if tested:
            n_tested_markers += 1
            if marker_worst_fis < min_fis:
                min_fis = marker_worst_fis
        if marker_worst_sp:
            flagged_markers.append({
                "index": j,
                "bp": int(bps[j]) if bps is not None else j,
                "superpop": marker_worst_sp,
                "fis": round(marker_worst_fis, 4),
                "p_hwe": float(f"{marker_worst_p:.3e}"),
            })

    return {
        "n_markers": L,
        "n_tested_markers": n_tested_markers,
        "min_fis": round(min_fis, 4) if n_tested_markers > 0 else None,
        "min_p_hwe_excess": float(f"{min_p_excess:.3e}") if n_tested_markers > 0 else None,
        "n_flagged_markers": len(flagged_markers),
        "paralog_hwe_flag": bool(len(flagged_markers) >= min_flagged_markers),
        "flagged_markers": flagged_markers,
    }


def spacing_and_udg_audit(
    bps: Sequence[int],
    alleles: Sequence[tuple[str, str]],
    *,
    living_concordant: Sequence[bool] | None = None,
) -> dict[str, Any]:
    """Summarize physical inter-marker spacing, TV/Ti composition, and living orientation agreement."""
    L = len(bps)
    if L == 0:
        return {
            "n_markers": 0,
            "span_bp": 0,
            "min_gap_bp": None,
            "median_gap_bp": None,
            "n_spaced_500bp": 0,
            "n_tv": 0,
            "n_ti": 0,
            "n_living_concordant": 0,
            "n_living_discordant": 0,
        }
    ord_bps = sorted(int(b) for b in bps)
    gaps = [ord_bps[i + 1] - ord_bps[i] for i in range(L - 1)]
    n_tv = sum(1 for a1, a2 in alleles if (a1, a2) in TV_NON_PAL)
    n_ti = sum(1 for a1, a2 in alleles if (a1, a2) in CT_GA_PAIRS)
    n_conc = sum(1 for x in living_concordant if x) if living_concordant is not None else 0
    n_disc = sum(1 for x in living_concordant if not x) if living_concordant is not None else 0
    return {
        "n_markers": L,
        "span_bp": int(ord_bps[-1] - ord_bps[0]),
        "min_gap_bp": int(min(gaps)) if gaps else None,
        "median_gap_bp": round(float(np.median(gaps)), 1) if gaps else None,
        "n_spaced_500bp": count_spaced_positions(ord_bps, min_gap_bp=500),
        "n_tv": n_tv,
        "n_ti": n_ti,
        "n_living_concordant": n_conc,
        "n_living_discordant": n_disc,
    }
