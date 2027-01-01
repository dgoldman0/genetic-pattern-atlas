"""Pre-registered audit: Copy-constrained single-chromosome sparsity repair using close kin.

Implements Modules C1 and C2 specified in `audits/KIN_REPAIR_DESIGN.md` read-only on frozen
`atlas-catalog` (`91f503e7...`) and `genetic-networks` release `5b5f6c49...` (plus a separate
sensitivity slice on refit release `5d425938...`):
- Module C1: 1 cM & 2 cM contiguous withheld parental block reconstruction across all 22
  autosomes (reporting strictly unpeeked `chr 1-20` separately from `chr 1-22`), comparing
  global ref, matched disjoint-component unrelated k-groups, blind strongest single child,
  exchangeable diploid Bayes, and sibling copy-state Bayes, plus Module C1b co-parent-
  conditioned copy-state reconstruction on M+F multi-child couples.
- Module C2: Masked core-marker repair across `deep31`, `reg29`, and `s73_tier1` (`focal_EM`
  vs. `focal + unrelated`, `focal + blind kin1`, `focal + IBD-spanning`, and flanking
  opposite-copy abstention gating), plus Module C2b strict frequency-matched single-SNP trio
  controls and missingness-blocked trio rescue audit.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
import json
import math
import multiprocessing
from pathlib import Path
import time
from typing import Any

import numpy as np

from pattern_atlas import __version__, canonical_json
from pattern_atlas.adapters.discovery import (
    file_sha256,
    in_masked_region,
    read_intervals,
    read_pedigree_network,
    related_components,
    unpack_dosage,
)
from pattern_atlas.builders.inputs import CHROMS, COLLECTION, REFIT_COLLECTION
from pattern_atlas.components import rare_components
from pattern_atlas.models.kin_repair import (
    bernoulli_brier,
    bernoulli_logloss,
    classify_sibling_copy_groups,
    combine_focal_em_and_kin,
    component_cluster_bootstrap_diff,
    coparent_conditioned_parent_posterior,
    copy_state_parent_posterior,
    exchangeable_parent_posterior,
    flank_opposite_copy_check,
)
from pattern_atlas.models.recognition import (
    fit_rare_cluster,
    polarize_minor_draws,
    two_copy_carrier_posterior,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.inputs import catalog_pins, load_catalog

DESIGN_FILE = Path(__file__).with_name("KIN_REPAIR_DESIGN.md")
DESIGN_SHA256 = "dfc3ad4b3a9003a29373919b5073ee99a3152866f0e6db9ddc47cc9df8716625"
PIN_STUDY73_TSV = "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58"

_C1_CTX: dict[str, Any] = {}


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, np.floating):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, dict):
        return {k: _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    return obj


def _parse_chroms(spec: str | None) -> list[int]:
    if not spec:
        return list(CHROMS)
    out: list[int] = []
    for tok in spec.split(","):
        tok = tok.strip()
        if not tok:
            continue
        if "-" in tok:
            a, b = map(int, tok.split("-", 1))
            out.extend(range(a, b + 1))
        else:
            out.append(int(tok))
    return sorted(set(out))


def _build_comp_by_mid(cohort: Any, source: Any) -> dict[str, int]:
    """Deterministic integer connected-component IDs by master_id."""
    by_fam: dict[str, list[str]] = defaultdict(list)
    for m in cohort.members:
        by_fam[m.family].append(m.genetic_id)
    fam_edges = [(gids[0], gids[j]) for gids in by_fam.values() for j in range(1, len(gids))]
    raw_comps = related_components(source, fam_edges)
    groups: dict[Any, list[str]] = defaultdict(list)
    for m in cohort.members:
        groups[raw_comps.get(m.genetic_id, f"singleton:{m.master_id}")].append(m.master_id)
    comp_by_mid: dict[str, int] = {}
    for cid, ms in enumerate(sorted(groups.values(), key=min)):
        for mid in ms:
            comp_by_mid[mid] = cid
    return comp_by_mid


def _build_family_structures(
    cohort: Any,
    ped_net: dict[str, Any],
    comp_by_mid: dict[str, int],
) -> dict[str, Any]:
    """Extract held-out `fit` multi-child parents, M+F couples, trios, kin1, and IBD maps."""
    idx_by_mid = cohort.index_by_person
    members = cohort.members
    fit_mids = {members[int(i)].master_id for i in cohort.fit}

    children_of: dict[str, set[str]] = defaultdict(set)
    parents_of: dict[str, set[str]] = defaultdict(set)
    kin1: dict[str, set[str]] = defaultdict(set)
    for p, c, _ in ped_net["directed_pc"]:
        if p in fit_mids and c in fit_mids:
            children_of[p].add(c)
            parents_of[c].add(p)
            kin1[p].add(c)
            kin1[c].add(p)
    for a, b in ped_net["undirected_pc"]:
        if a in fit_mids and b in fit_mids:
            kin1[a].add(b)
            kin1[b].add(a)
    for a, b, _ in ped_net["full_sibs"]:
        if a in fit_mids and b in fit_mids:
            kin1[a].add(b)
            kin1[b].add(a)

    sex_by_mid = ped_net["sex_by_mid"]
    trios_mf: list[tuple[str, str, str]] = []
    couple_children: dict[tuple[str, str], set[str]] = defaultdict(set)
    for c, ps in sorted(parents_of.items()):
        if len(ps) == 2:
            p1, p2 = sorted(ps)
            s1, s2 = sex_by_mid.get(p1, "?"), sex_by_mid.get(p2, "?")
            if {s1, s2} == {"M", "F"}:
                fa = p1 if s1 == "M" else p2
                mo = p1 if s1 == "F" else p2
                trios_mf.append((fa, mo, c))
                couple_children[(fa, mo)].add(c)

    mc_parents = {p: sorted(cs) for p, cs in sorted(children_of.items()) if len(cs) >= 2}
    mc_couples = {k: sorted(v) for k, v in sorted(couple_children.items()) if len(v) >= 2}

    comp_mc_counts = Counter(comp_by_mid[p] for p in mc_parents)
    top2_comps = sorted(cid for cid, _ in comp_mc_counts.most_common(2))

    ibd_by_pc: dict[tuple[str, int], list[tuple[str, int, int, float, float]]] = defaultdict(list)
    for seg in ped_net["ibd_segments"]:
        a, b = seg["a"], seg["b"]
        if a in fit_mids and b in fit_mids:
            ch = int(seg["chrom"])
            ibd_by_pc[(a, ch)].append((b, int(seg["start_bp"]), int(seg["end_bp"]), float(seg["start_cm"]), float(seg["end_cm"])))
            ibd_by_pc[(b, ch)].append((a, int(seg["start_bp"]), int(seg["end_bp"]), float(seg["start_cm"]), float(seg["end_cm"])))

    # Deterministic disjoint-component unrelated comparators (fit + reference, NEVER catalog)
    by_site: dict[int, list[str]] = defaultdict(list)
    by_panel: dict[str, list[str]] = defaultdict(list)
    for i in sorted(set(int(x) for x in np.concatenate([cohort.fit, cohort.reference]))):
        m = members[i]
        by_site[m.site_id].append(m.master_id)
        by_panel[m.primary_panel].append(m.master_id)
    for k in by_site:
        by_site[k].sort()
    for k in by_panel:
        by_panel[k].sort()

    unrel_for_parent: dict[str, tuple[list[str], str]] = {}
    for p, cs in sorted(mc_parents.items()):
        pc = comp_by_mid[p]
        mp = members[idx_by_mid[p]]
        cand = [u for u in by_site[mp.site_id] if comp_by_mid[u] != pc]
        src_kind = "same_site"
        if len(cand) < len(cs):
            cand = [u for u in by_panel[mp.primary_panel] if comp_by_mid[u] != pc]
            src_kind = "panel_fallback"
        if len(cand) >= len(cs):
            rng = np.random.default_rng(deterministic_seed(f"kin_repair_unrel_parent:{p}"))
            picks = sorted(int(x) for x in rng.choice(len(cand), size=len(cs), replace=False))
            unrel_for_parent[p] = ([cand[x] for x in picks], src_kind)

    unrel_single: dict[str, tuple[str, str]] = {}
    for i in sorted(int(x) for x in cohort.fit):
        m = members[i]
        u = m.master_id
        uc = comp_by_mid[u]
        cand = [v for v in by_site[m.site_id] if comp_by_mid[v] != uc]
        src_kind = "same_site"
        if not cand:
            cand = [v for v in by_panel[m.primary_panel] if comp_by_mid[v] != uc]
            src_kind = "panel_fallback"
        if cand:
            rng = np.random.default_rng(deterministic_seed(f"kin_repair_unrel_single:{u}"))
            unrel_single[u] = (cand[int(rng.integers(len(cand)))], src_kind)

    # Multi-IBD focal summary (for refit delta tracking)
    focal_multi_ibd = set()
    for (u, _ch), segs in ibd_by_pc.items():
        by_p: dict[str, list[tuple[float, float]]] = defaultdict(list)
        for v, _, _, sc, ec in segs:
            by_p[v].append((sc, ec))
        partners = sorted(by_p)
        if len(partners) < 2:
            continue
        found = False
        for a in range(len(partners)):
            for b in range(a + 1, len(partners)):
                for s1, e1 in by_p[partners[a]]:
                    for s2, e2 in by_p[partners[b]]:
                        if min(e1, e2) - max(s1, s2) >= 2.0:
                            found = True
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                break
        if found:
            focal_multi_ibd.add(u)

    return {
        "mc_parents": mc_parents,
        "mc_couples": mc_couples,
        "trios_mf": trios_mf,
        "kin1": {k: sorted(v) for k, v in kin1.items()},
        "ibd_by_pc": ibd_by_pc,
        "top2_comps": top2_comps,
        "unrel_for_parent": unrel_for_parent,
        "unrel_single": unrel_single,
        "focal_multi_ibd": sorted(focal_multi_ibd),
    }


def _c1_chrom_worker(chrom: int) -> dict[str, Any]:
    """Evaluate Module C1 (1 cM & 2 cM blocks) and Module C1b (couples) on one chromosome."""
    ctx = _C1_CTX
    packed = ctx["packed"]
    positions = ctx["positions"]
    cms_raw, cols_raw = ctx["tv"][chrom]
    bps_raw = np.array([positions[int(c)] for c in cols_raw], dtype=np.int64)
    keep = np.array([not in_masked_region(chrom, int(bp), int(bp)) for bp in bps_raw], dtype=bool)
    cms = cms_raw[keep]
    cols = cols_raw[keep]

    needed_prows = ctx["needed_prows"]
    ref_prows = ctx["ref_prows"]
    m2l = ctx["m2l"]
    mc_parents: dict[str, list[str]] = ctx["mc_parents"]
    unrel_for_parent: dict[str, tuple[list[str], str]] = ctx["unrel_for_parent"]
    mc_couples: dict[tuple[str, str], list[str]] = ctx["mc_couples"]
    comp_by_mid: dict[str, int] = ctx["comp_by_mid"]

    dr = single_draws(unpack_dosage(packed, needed_prows, cols))
    obs = dr >= 0
    dr_ref = single_draws(unpack_dosage(packed, ref_prows, cols))
    p_ref = np.clip(((dr_ref == 1).sum(axis=0) + 0.5) / ((dr_ref >= 0).sum(axis=0) + 1.0), 1e-4, 1.0 - 1e-4)

    # Accumulators keyed by (bcm_key, comp_id) for exact component-equalized aggregation
    # Metrics per slice: (brier_sum, ll_sum) for each model
    c1_models = ("ref", "unrel_shrink", "unrel_k", "best_child", "sib_exch", "sib_copy")
    c1_slices = ("whole", "gap", "both")
    c1_out: dict[str, dict[str, Any]] = {}

    for bcm in (1.0, 2.0):
        bkey = f"{int(bcm)}cm"
        per_parent: dict[str, dict[str, Any]] = {}
        b_ids = np.floor(cms / bcm).astype(np.int64)
        uniq_b, starts, counts = np.unique(b_ids, return_index=True, return_counts=True)
        for _bi, si, cnt in zip(uniq_b, starts, counts):
            if cnt < 20:
                continue
            sl = slice(int(si), int(si + cnt))
            pf = p_ref[sl]
            b_dr = dr[:, sl]
            b_ob = obs[:, sl]

            for p in sorted(mc_parents):
                if p not in unrel_for_parent:
                    continue
                pi = m2l[p]
                p_ob = b_ob[pi]
                n_p = int(p_ob.sum())
                if n_p < 15:
                    continue
                c_idxs = [m2l[c] for c in mc_parents[p]]
                vc = [j for j in c_idxs if int(b_ob[j].sum()) >= 5]
                if len(vc) < 2:
                    continue
                u_list, _ = unrel_for_parent[p]
                u_idxs = [m2l[u] for u in u_list]
                vu = [j for j in u_idxs if int(b_ob[j].sum()) >= 5]
                if len(vu) < 2:
                    continue

                y = b_dr[pi, p_ob].astype(np.float64)
                pf_p = pf[p_ob]
                best_k = int(np.argmax([int(b_ob[j].sum()) for j in vc]))
                best_j = vc[best_k]
                b_ob_p = b_ob[best_j, p_ob]

                vc_dr_blk = b_dr[vc]
                copy_groups = classify_sibling_copy_groups(vc_dr_blk, pf, best_k, min_shared=5, compat_ratio=0.65)

                vc_dr_p = b_dr[vc][:, p_ob]
                vu_dr_p = b_dr[vu][:, p_ob]
                preds = {
                    "ref": pf_p,
                    "unrel_k": exchangeable_parent_posterior(vu_dr_p, pf_p)[0],
                    "best_child": exchangeable_parent_posterior(vc_dr_p[best_k : best_k + 1], pf_p)[0],
                    "sib_exch": exchangeable_parent_posterior(vc_dr_p, pf_p)[0],
                    "sib_copy": copy_state_parent_posterior(vc_dr_p, copy_groups, pf_p)[0],
                }
                u_cnt = (vu_dr_p >= 0).sum(axis=0).astype(np.float64)
                u_sum = (vu_dr_p == 1).sum(axis=0).astype(np.float64)
                preds["unrel_shrink"] = (u_sum + 4.0 * pf_p) / (u_cnt + 4.0)

                other_ob = np.zeros(n_p, dtype=bool)
                for k_i in range(len(vc)):
                    if k_i != best_k:
                        other_ob |= vc_dr_p[k_i] >= 0
                masks = {
                    "whole": np.ones(n_p, dtype=bool),
                    "gap": (~b_ob_p) & other_ob,
                    "both": b_ob_p & other_ob,
                }

                rec = per_parent.get(p)
                if rec is None:
                    rec = {
                        "comp_id": int(comp_by_mid[p]),
                        "n_blocks": 0,
                        "best_child_cov": 0,
                        "union_cov": 0,
                        "parent_obs": 0,
                        "counts": {s: 0 for s in c1_slices},
                        "brier": {s: {m: 0.0 for m in c1_models} for s in c1_slices},
                        "logloss": {s: {m: 0.0 for m in c1_models} for s in c1_slices},
                    }
                    per_parent[p] = rec
                rec["n_blocks"] += 1
                rec["parent_obs"] += n_p
                rec["best_child_cov"] += int(b_ob_p.sum())
                rec["union_cov"] += int((b_ob_p | other_ob).sum())
                for sname, sm in masks.items():
                    ns = int(sm.sum())
                    if ns == 0:
                        continue
                    rec["counts"][sname] += ns
                    ys = y[sm]
                    for mname in c1_models:
                        ps = preds[mname][sm]
                        rec["brier"][sname][mname] += float(bernoulli_brier(ps, ys).sum())
                        rec["logloss"][sname][mname] += float(bernoulli_logloss(ps, ys).sum())
        c1_out[bkey] = per_parent

    # Module C1b: Co-parent-conditioned copy-state reconstruction on M+F multi-child couples (2 cM blocks)
    c1b_models = ("ref", "best_child", "sib_exch", "coparent_exch", "coparent_copy")
    per_couple_parent: dict[str, dict[str, Any]] = {}
    b_ids2 = np.floor(cms / 2.0).astype(np.int64)
    uniq_b2, starts2, counts2 = np.unique(b_ids2, return_index=True, return_counts=True)
    for _bi, si, cnt in zip(uniq_b2, starts2, counts2):
        if cnt < 20:
            continue
        sl = slice(int(si), int(si + cnt))
        pf = p_ref[sl]
        b_dr = dr[:, sl]
        b_ob = obs[:, sl]
        for (fa, mo), cs in sorted(mc_couples.items()):
            c_idxs = [m2l[c] for c in cs]
            vc = [j for j in c_idxs if int(b_ob[j].sum()) >= 5]
            if len(vc) < 2:
                continue
            for focal, copar in ((fa, mo), (mo, fa)):
                fi, ci = m2l[focal], m2l[copar]
                p_ob = b_ob[fi]
                n_p = int(p_ob.sum())
                if n_p < 15 or int(b_ob[ci].sum()) < 10:
                    continue
                y = b_dr[fi, p_ob].astype(np.float64)
                pf_p = pf[p_ob]
                best_k = int(np.argmax([int(b_ob[j].sum()) for j in vc]))
                vc_dr_blk = b_dr[vc]
                cp_blk = b_dr[ci]
                cgroups = classify_sibling_copy_groups(vc_dr_blk, pf, best_k, min_shared=5, compat_ratio=0.65, coparent_draw=cp_blk)
                vc_dr_p = vc_dr_blk[:, p_ob]
                cp_p = cp_blk[p_ob]
                b_ob_p = vc_dr_p[best_k] >= 0
                other_ob = np.zeros(n_p, dtype=bool)
                for k_i in range(len(vc)):
                    if k_i != best_k:
                        other_ob |= vc_dr_p[k_i] >= 0

                preds_c = {
                    "ref": pf_p,
                    "best_child": exchangeable_parent_posterior(vc_dr_p[best_k : best_k + 1], pf_p)[0],
                    "sib_exch": exchangeable_parent_posterior(vc_dr_p, pf_p)[0],
                    "coparent_exch": coparent_conditioned_parent_posterior(vc_dr_p, cp_p, pf_p, copy_groups=None)[0],
                    "coparent_copy": coparent_conditioned_parent_posterior(vc_dr_p, cp_p, pf_p, copy_groups=cgroups)[0],
                }
                masks_c = {
                    "whole": np.ones(n_p, dtype=bool),
                    "gap": (~b_ob_p) & other_ob,
                    "both": b_ob_p & other_ob,
                }
                key_cp = f"{focal}|{copar}"
                rec = per_couple_parent.get(key_cp)
                if rec is None:
                    rec = {
                        "focal": focal,
                        "coparent": copar,
                        "comp_id": int(comp_by_mid[focal]),
                        "n_blocks": 0,
                        "counts": {s: 0 for s in c1_slices},
                        "brier": {s: {m: 0.0 for m in c1b_models} for s in c1_slices},
                        "logloss": {s: {m: 0.0 for m in c1b_models} for s in c1_slices},
                    }
                    per_couple_parent[key_cp] = rec
                rec["n_blocks"] += 1
                for sname, sm in masks_c.items():
                    ns = int(sm.sum())
                    if ns == 0:
                        continue
                    rec["counts"][sname] += ns
                    ys = y[sm]
                    for mname in c1b_models:
                        ps = preds_c[mname][sm]
                        rec["brier"][sname][mname] += float(bernoulli_brier(ps, ys).sum())
                        rec["logloss"][sname][mname] += float(bernoulli_logloss(ps, ys).sum())

    return {"chrom": chrom, "c1": c1_out, "c1b_couples": per_couple_parent}


def _aggregate_c1(
    chrom_results: dict[int, dict[str, Any]],
    chrom_subset: list[int],
    cohort: Any,
    top2_comps: set[int],
    n_boot: int,
) -> dict[str, Any]:
    """Aggregate per-chromosome Module C1 & C1b sums with component-clustered bootstrap."""
    idx_by_mid = cohort.index_by_person
    members = cohort.members
    c1_models = ("ref", "unrel_shrink", "unrel_k", "best_child", "sib_exch", "sib_copy")
    c1b_models = ("ref", "best_child", "sib_exch", "coparent_exch", "coparent_copy")
    slices = ("whole", "gap", "both")

    def _keep_stratum(mid: str, comp_id: int, stratum: str) -> bool:
        if stratum == "all_fit":
            return True
        if stratum == "excl_top2_carpathian":
            return comp_id not in top2_comps
        return members[idx_by_mid[mid]].primary_panel != "carpathian_migration"

    out_c1: dict[str, Any] = {}
    for bkey in ("1cm", "2cm"):
        out_c1[bkey] = {}
        for stratum in ("all_fit", "excl_top2_carpathian", "leave_carpathian_out"):
            # Collapse per-parent records into per-component totals
            comp_n: dict[str, dict[int, int]] = {s: defaultdict(int) for s in slices}
            comp_brier: dict[str, dict[str, dict[int, float]]] = {s: {m: defaultdict(float) for m in c1_models} for s in slices}
            comp_ll: dict[str, dict[str, dict[int, float]]] = {s: {m: defaultdict(float) for m in c1_models} for s in slices}
            parents_seen: set[str] = set()
            n_blocks = 0
            sum_p_obs = sum_best_cov = sum_union_cov = 0
            for ch in chrom_subset:
                for p, rec in chrom_results[ch]["c1"][bkey].items():
                    cid = int(rec["comp_id"])
                    if not _keep_stratum(p, cid, stratum):
                        continue
                    parents_seen.add(p)
                    n_blocks += int(rec["n_blocks"])
                    sum_p_obs += int(rec["parent_obs"])
                    sum_best_cov += int(rec["best_child_cov"])
                    sum_union_cov += int(rec["union_cov"])
                    for s in slices:
                        cnt = int(rec["counts"][s])
                        if cnt == 0:
                            continue
                        comp_n[s][cid] += cnt
                        for m in c1_models:
                            comp_brier[s][m][cid] += float(rec["brier"][s][m])
                            comp_ll[s][m][cid] += float(rec["logloss"][s][m])

            def _contrast(s: str, ma: str, mb: str, loss_map: dict[str, dict[str, dict[int, float]]], tag: str) -> dict[str, Any]:
                cstats = {
                    cid: (loss_map[s][ma][cid], loss_map[s][mb][cid], n)
                    for cid, n in comp_n[s].items() if n > 0
                }
                return component_cluster_bootstrap_diff(cstats, n_boot=n_boot, seed_label=f"{bkey}:{stratum}:{s}:{tag}:{ma}_vs_{mb}")

            out_c1[bkey][stratum] = {
                "n_blocks": n_blocks,
                "n_parents": len(parents_seen),
                "n_components": len(comp_n["whole"]),
                "best_child_cov_frac": round(sum_best_cov / max(sum_p_obs, 1), 4),
                "union_children_cov_frac": round(sum_union_cov / max(sum_p_obs, 1), 4),
                "rescued_gap_frac": round((sum_union_cov - sum_best_cov) / max(sum_p_obs, 1), 4),
                "brier": {
                    s: {
                        "sib_exch_vs_best_child": _contrast(s, "sib_exch", "best_child", comp_brier, "brier"),
                        "sib_exch_vs_unrel_k": _contrast(s, "sib_exch", "unrel_k", comp_brier, "brier"),
                        "sib_exch_vs_ref": _contrast(s, "sib_exch", "ref", comp_brier, "brier"),
                        "sib_copy_vs_sib_exch": _contrast(s, "sib_copy", "sib_exch", comp_brier, "brier"),
                        "unrel_shrink_vs_ref": _contrast(s, "unrel_shrink", "ref", comp_brier, "brier"),
                    }
                    for s in slices
                },
                "logloss": {
                    s: {
                        "sib_exch_vs_best_child": _contrast(s, "sib_exch", "best_child", comp_ll, "ll"),
                        "sib_exch_vs_unrel_k": _contrast(s, "sib_exch", "unrel_k", comp_ll, "ll"),
                        "sib_copy_vs_sib_exch": _contrast(s, "sib_copy", "sib_exch", comp_ll, "ll"),
                    }
                    for s in slices
                },
            }

    # Module C1b couples
    out_c1b: dict[str, Any] = {}
    for stratum in ("all_fit", "excl_top2_carpathian", "leave_carpathian_out"):
        comp_n = {s: defaultdict(int) for s in slices}
        comp_brier = {s: {m: defaultdict(float) for m in c1b_models} for s in slices}
        comp_ll = {s: {m: defaultdict(float) for m in c1b_models} for s in slices}
        cp_seen: set[str] = set()
        n_blocks = 0
        for ch in chrom_subset:
            for key_cp, rec in chrom_results[ch]["c1b_couples"].items():
                cid = int(rec["comp_id"])
                if not _keep_stratum(rec["focal"], cid, stratum):
                    continue
                cp_seen.add(key_cp)
                n_blocks += int(rec["n_blocks"])
                for s in slices:
                    cnt = int(rec["counts"][s])
                    if cnt == 0:
                        continue
                    comp_n[s][cid] += cnt
                    for m in c1b_models:
                        comp_brier[s][m][cid] += float(rec["brier"][s][m])
                        comp_ll[s][m][cid] += float(rec["logloss"][s][m])

        def _cc(s: str, ma: str, mb: str, loss_map: dict[str, dict[str, dict[int, float]]], tag: str) -> dict[str, Any]:
            cstats = {cid: (loss_map[s][ma][cid], loss_map[s][mb][cid], n) for cid, n in comp_n[s].items() if n > 0}
            return component_cluster_bootstrap_diff(cstats, n_boot=n_boot, seed_label=f"c1b:{stratum}:{s}:{tag}:{ma}_vs_{mb}")

        out_c1b[stratum] = {
            "n_blocks": n_blocks,
            "n_couple_parents": len(cp_seen),
            "n_components": len(comp_n["whole"]),
            "brier": {
                s: {
                    "coparent_exch_vs_sib_exch": _cc(s, "coparent_exch", "sib_exch", comp_brier, "brier"),
                    "coparent_copy_vs_coparent_exch": _cc(s, "coparent_copy", "coparent_exch", comp_brier, "brier"),
                    "coparent_exch_vs_best_child": _cc(s, "coparent_exch", "best_child", comp_brier, "brier"),
                }
                for s in slices
            },
            "logloss": {
                s: {
                    "coparent_exch_vs_sib_exch": _cc(s, "coparent_exch", "sib_exch", comp_ll, "ll"),
                    "coparent_copy_vs_coparent_exch": _cc(s, "coparent_copy", "coparent_exch", comp_ll, "ll"),
                }
                for s in slices
            },
        }
    return {"parental_blocks": out_c1, "coparent_couples_2cm": out_c1b}


def _load_mini_y_sets(cat: Any, core_triage_path: Path, locus_inv_path: Path, s73_path: Path) -> dict[str, list[dict[str, Any]]]:
    triage_by_id = {r["id"]: r for r in _read_tsv(core_triage_path)}
    deep31: list[dict[str, Any]] = []
    reg29: list[dict[str, Any]] = []
    for r in _read_tsv(locus_inv_path):
        if r.get("is_locus_rep") != "1":
            continue
        tr = triage_by_id.get(r["id"])
        if not tr:
            continue
        entry = {
            "id": r["id"],
            "chrom": int(tr["chrom"]),
            "bp_start": int(tr["bp_start"]),
            "bp_end": int(tr["bp_end"]),
            "cols": np.array([int(x) for x in tr["cols"].split(",")], dtype=np.int64),
            "minor": np.array([int(ch) for ch in tr["minor_bits"]], dtype=np.int8),
        }
        if r["group"] == "deep43":
            deep31.append(entry)
        elif r["group"] == "reg58":
            reg29.append(entry)

    s73_cids = {r["cluster_id"] for r in _read_tsv(s73_path) if r.get("regional_tier") == "tier1_mini_y"}
    rc_map = {c.cluster_id: c for c in rare_components(cat.store)}
    s73_t1 = [
        {
            "id": cid,
            "chrom": int(rc_map[cid].chrom),
            "bp_start": int(min(rc_map[cid].bps)),
            "bp_end": int(max(rc_map[cid].bps)),
            "cols": np.asarray(rc_map[cid].cols, dtype=np.int64),
            "minor": np.asarray(rc_map[cid].minor_draws, dtype=np.int8),
        }
        for cid in sorted(s73_cids)
        if cid in rc_map
    ]
    return {"deep31": deep31, "reg29": reg29, "s73_tier1": s73_t1}


def _run_module_c2(
    cat: Any,
    fam: dict[str, Any],
    comp_by_mid: dict[str, int],
    mini_y_sets: dict[str, list[dict[str, Any]]],
    n_boot: int,
) -> dict[str, Any]:
    """Execute Module C2a (masked mini-Y repair + opposite-copy abstention) & C2b (trio controls)."""
    cohort = cat.cohort
    members = cohort.members
    idx_by_mid = cohort.index_by_person
    panel_rows = cohort.panel_rows
    cat_idx = cohort.catalog
    ref_idx = cohort.reference
    fit_idxs = [int(i) for i in cohort.fit]
    top2 = set(fam["top2_comps"])
    kin1 = fam["kin1"]
    ibd_by_pc = fam["ibd_by_pc"]
    unrel_single = fam["unrel_single"]
    trios_mf = fam["trios_mf"]

    # Pre-index per-chrom unmasked transversions for ±1 cM flanking opposite-copy checks & freq-matched single SNPs
    chrom_tv_info: dict[int, dict[str, Any]] = {}
    for ch in CHROMS:
        cms_c, cols_c = cat.tv[ch]
        bps_c = np.array([cat.positions[int(c)] for c in cols_c], dtype=np.int64)
        ok = np.array([not in_masked_region(ch, int(bp), int(bp)) for bp in bps_c], dtype=bool)
        cols_ok = cols_c[ok]
        dr_ref_c = single_draws(unpack_dosage(cat.packed, panel_rows[ref_idx], cols_ok))
        n_ref_c = (dr_ref_c >= 0).sum(axis=0)
        p_a1_c = np.clip(((dr_ref_c == 1).sum(axis=0) + 0.5) / (n_ref_c + 1.0), 1e-4, 1.0 - 1e-4)
        maf_c = np.minimum(p_a1_c, 1.0 - p_a1_c)
        min_bit_c = (p_a1_c < 0.5).astype(np.int8)
        chrom_tv_info[ch] = {
            "cms": cms_c[ok],
            "bps": bps_c[ok],
            "cols": cols_ok,
            "p_a1": p_a1_c,
            "maf": maf_c,
            "min_bit": min_bit_c,
            "n_ref": n_ref_c,
        }

    def _strata_of(mid: str) -> list[str]:
        out = ["all_fit"]
        if comp_by_mid[mid] not in top2:
            out.append("excl_top2_carpathian")
        if members[idx_by_mid[mid]].primary_panel != "carpathian_migration":
            out.append("leave_carpathian_out")
        return out

    # Module C2a: Masked single-marker repair
    c2a_out: dict[str, Any] = {}
    c2_models = ("ref", "focal_em", "focal_unrel", "focal_kin", "focal_kin_gated")
    for set_name, loci in mini_y_sets.items():
        set_res: dict[str, Any] = {"n_loci": len(loci), "modes": {}}
        for rel_mode in ("ibd_spanning", "kin1"):
            # Per stratum & ctx ("ALL", "CAR"), store per-component sums
            comp_n = {st: {ctx: defaultdict(int) for ctx in ("ALL", "CAR")} for st in ("all_fit", "excl_top2_carpathian", "leave_carpathian_out")}
            comp_brier = {st: {ctx: {m: defaultdict(float) for m in c2_models} for ctx in ("ALL", "CAR")} for st in ("all_fit", "excl_top2_carpathian", "leave_carpathian_out")}
            comp_ll = {st: {ctx: {m: defaultdict(float) for m in c2_models} for ctx in ("ALL", "CAR")} for st in ("all_fit", "excl_top2_carpathian", "leave_carpathian_out")}
            abst_counts = {st: {"pairs_checked": 0, "pairs_tested": 0, "pairs_abstained": 0} for st in ("all_fit", "excl_top2_carpathian", "leave_carpathian_out")}

            for loc in loci:
                ch, s_bp, e_bp = loc["chrom"], loc["bp_start"], loc["bp_end"]
                cols, minor = loc["cols"], loc["minor"]
                m = len(cols)
                if m < 2:
                    continue
                dr = polarize_minor_draws(single_draws(unpack_dosage(cat.packed, panel_rows, cols)), minor)
                p_ref = np.clip(((dr[ref_idx] == 1).sum(axis=0) + 0.5) / ((dr[ref_idx] >= 0).sum(axis=0) + 1.0), 1e-4, 0.5)
                mod = fit_rare_cluster(dr[cat_idx], p_ref, max_k=1)
                if mod.n_states < 2:
                    continue
                mu = mod.mu()
                pi1 = float(mod.pi[1])
                w_prior = np.array([(1.0 - pi1) ** 2, 2.0 * pi1 * (1.0 - pi1), pi1 ** 2], dtype=np.float64)
                em = np.stack([mu[0], 0.5 * (mu[0] + mu[1]), mu[1]], axis=0)

                # Flanking ±1 cM transversions (excluding core cols) for opposite-copy gating
                ctv = chrom_tv_info[ch]
                mid_bp = (s_bp + e_bp) // 2
                mid_pos = int(np.searchsorted(ctv["bps"], mid_bp))
                mid_cm = float(ctv["cms"][min(mid_pos, len(ctv["cms"]) - 1)])
                core_col_set = set(cols.tolist())
                flank_mask = (np.abs(ctv["cms"] - mid_cm) <= 1.0) & np.array([int(c) not in core_col_set for c in ctv["cols"]], dtype=bool)
                flank_cols = ctv["cols"][flank_mask]
                flank_p = ctv["p_a1"][flank_mask]
                # Unpack flanks lazily only for people who have candidate relatives at this locus
                flank_cache: dict[int, np.ndarray] = {}

                def _get_flank(member_idx: int) -> np.ndarray:
                    arr = flank_cache.get(member_idx)
                    if arr is None:
                        if len(flank_cols) == 0:
                            arr = np.empty(0, dtype=np.int8)
                        else:
                            arr = single_draws(unpack_dosage(cat.packed, panel_rows[member_idx : member_idx + 1], flank_cols))[0]
                        flank_cache[member_idx] = arr
                    return arr

                for fi in fit_idxs:
                    u = members[fi].master_id
                    row_u = dr[fi]
                    obs_u = np.flatnonzero(row_u >= 0)
                    if len(obs_u) < 2:
                        continue
                    if rel_mode == "ibd_spanning":
                        rel_ids = sorted({v for v, sb, eb, _, _ in ibd_by_pc.get((u, ch), ()) if sb <= e_bp and eb >= s_bp})
                    else:
                        rel_ids = kin1.get(u, [])
                    if not rel_ids or u not in unrel_single:
                        continue
                    ui = idx_by_mid[unrel_single[u][0]]

                    # Precompute flanking opposite-copy gate per relative once per (u, locus)
                    sts_u = _strata_of(u)
                    compat_rel_ids: list[str] = []
                    fu_flank = _get_flank(fi)
                    for v in rel_ids:
                        vi = idx_by_mid[v]
                        chk = flank_opposite_copy_check(fu_flank, _get_flank(vi), flank_p, min_shared=10, max_mismatch_ratio=0.75)
                        for st in sts_u:
                            abst_counts[st]["pairs_checked"] += 1
                            if chk["tested"]:
                                abst_counts[st]["pairs_tested"] += 1
                            if chk["abstained"]:
                                abst_counts[st]["pairs_abstained"] += 1
                        if chk["compatible"]:
                            compat_rel_ids.append(v)

                    cid = comp_by_mid[u]
                    for j in obs_u:
                        rel_vals = [int(dr[idx_by_mid[v], j]) for v in rel_ids if dr[idx_by_mid[v], j] >= 0]
                        if not rel_vals or dr[ui, j] < 0:
                            continue
                        gated_vals = [int(dr[idx_by_mid[v], j]) for v in compat_rel_ids if dr[idx_by_mid[v], j] >= 0]
                        y = float(row_u[j])
                        pj = float(p_ref[j])

                        lp = np.log(np.clip(w_prior, 1e-12, 1.0)).copy()
                        for k in obs_u:
                            if k == j:
                                continue
                            xk = int(row_u[k])
                            lp += np.log(np.clip(em[:, k] if xk == 1 else (1.0 - em[:, k]), 1e-9, 1.0))
                        lp -= lp.max()
                        post_z = np.exp(lp)
                        post_z /= post_z.sum()
                        p_focal = float((post_z * em[:, j]).sum())

                        p_kin = combine_focal_em_and_kin(p_focal, rel_vals, pj, sharing_prob=1.0)
                        p_gated = combine_focal_em_and_kin(p_focal, gated_vals, pj, sharing_prob=1.0) if gated_vals else p_focal
                        p_unrel = combine_focal_em_and_kin(p_focal, [int(dr[ui, j])], pj, sharing_prob=1.0)

                        preds_m = {
                            "ref": pj,
                            "focal_em": p_focal,
                            "focal_unrel": p_unrel,
                            "focal_kin": p_kin,
                            "focal_kin_gated": p_gated,
                        }
                        is_car = any(row_u[k] == 1 for k in obs_u if k != j) or any(rv == 1 for rv in rel_vals)
                        ctxs = ("ALL", "CAR") if is_car else ("ALL",)
                        for st in sts_u:
                            for ctx_k in ctxs:
                                comp_n[st][ctx_k][cid] += 1
                                for mname, pv in preds_m.items():
                                    comp_brier[st][ctx_k][mname][cid] += (pv - y) ** 2
                                    pc = min(max(pv, 1e-6), 1.0 - 1e-6)
                                    comp_ll[st][ctx_k][mname][cid] += -(y * math.log(pc) + (1.0 - y) * math.log(1.0 - pc))

            mode_summary: dict[str, Any] = {}
            for st in ("all_fit", "excl_top2_carpathian", "leave_carpathian_out"):
                st_out: dict[str, Any] = {"flank_abstention": abst_counts[st]}
                for ctx_k in ("ALL", "CAR"):
                    def _c2b(ma: str, mb: str, lmap: dict[str, dict[str, dict[str, dict[int, float]]]], tag: str) -> dict[str, Any]:
                        cstats = {cid: (lmap[st][ctx_k][ma][cid], lmap[st][ctx_k][mb][cid], n) for cid, n in comp_n[st][ctx_k].items() if n > 0}
                        return component_cluster_bootstrap_diff(cstats, n_boot=n_boot, seed_label=f"c2a:{set_name}:{rel_mode}:{st}:{ctx_k}:{tag}:{ma}_vs_{mb}")

                    st_out[ctx_k] = {
                        "brier": {
                            "focal_kin_vs_focal_em": _c2b("focal_kin", "focal_em", comp_brier, "brier"),
                            "focal_kin_vs_focal_unrel": _c2b("focal_kin", "focal_unrel", comp_brier, "brier"),
                            "focal_kin_gated_vs_focal_em": _c2b("focal_kin_gated", "focal_em", comp_brier, "brier"),
                            "focal_kin_gated_vs_focal_kin": _c2b("focal_kin_gated", "focal_kin", comp_brier, "brier"),
                            "focal_em_vs_ref": _c2b("focal_em", "ref", comp_brier, "brier"),
                        },
                        "logloss": {
                            "focal_kin_vs_focal_em": _c2b("focal_kin", "focal_em", comp_ll, "ll"),
                            "focal_kin_vs_focal_unrel": _c2b("focal_kin", "focal_unrel", comp_ll, "ll"),
                            "focal_kin_gated_vs_focal_em": _c2b("focal_kin_gated", "focal_em", comp_ll, "ll"),
                        },
                    }
                mode_summary[st] = st_out
            set_res["modes"][rel_mode] = mode_summary
        c2a_out[set_name] = set_res

    # Module C2b: Frequency-matched single-SNP trio controls (20 matched SNPs x 20 error seeds) + missingness rescue
    trio_rows = np.array(
        sorted({idx_by_mid[x] for fa, mo, ch_id in trios_mf for x in (fa, mo, ch_id)}),
        dtype=np.int64,
    )
    trio_pos = {int(i): k for k, i in enumerate(trio_rows)}
    trio_triples = [(trio_pos[idx_by_mid[fa]], trio_pos[idx_by_mid[mo]], trio_pos[idx_by_mid[ch_id]], fa, mo, ch_id) for fa, mo, ch_id in trios_mf]
    trio_panel_rows = panel_rows[trio_rows]

    def _eval_trio_set(dr_trio: np.ndarray, mod: Any, m: int, err_rate: float, seed_tag: str, n_seeds: int) -> dict[str, float]:
        min_half = math.ceil(m / 2.0)
        if err_rate == 0.0:
            n_seeds = 1
        po_tot = t0_pos = t0_den = par_drop = cand_child = 0.0
        for s_i in range(n_seeds):
            if err_rate > 0.0:
                rng = np.random.default_rng(deterministic_seed(f"trio_err:{seed_tag}:{err_rate}:{s_i}"))
                obs = dr_trio >= 0
                flip = obs & (rng.random(dr_trio.shape) < err_rate)
                cur = np.where(flip, 1 - dr_trio, dr_trio)
            else:
                cur = dr_trio
            n_obs = (cur >= 0).sum(axis=1)
            n_min = (cur == 1).sum(axis=1)
            if m == 1:
                post = np.where(n_obs > 0, (cur[:, 0] == 1).astype(np.float64), np.nan)
                req_min = 1
            else:
                post = two_copy_carrier_posterior(cur, mod, mode="pseudohaploid")[:, 0] if mod.n_states > 1 else np.zeros(len(cur))
                req_min = 2
            for ifa, imo, ich, _, _, _ in trio_triples:
                if n_obs[ifa] < min_half or n_obs[imo] < min_half or n_obs[ich] < min_half:
                    continue
                c_pos = (post[ich] >= 0.80) and (n_min[ich] >= req_min)
                f_pos = (post[ifa] >= 0.80) and (n_min[ifa] >= req_min)
                m_pos = (post[imo] >= 0.80) and (n_min[imo] >= req_min)
                f_neg = (post[ifa] <= 0.05) and (n_min[ifa] == 0)
                m_neg = (post[imo] <= 0.05) and (n_min[imo] == 0)
                if f_neg and m_neg:
                    t0_den += 1.0
                    if c_pos:
                        t0_pos += 1.0
                if c_pos:
                    cand_child += 1.0
                    if (f_pos and m_neg) or (m_pos and f_neg):
                        po_tot += 1.0
                    elif f_neg and m_neg:
                        par_drop += 1.0
        return {
            "po_labels": po_tot / n_seeds,
            "t0_pos": t0_pos / n_seeds,
            "t0_den": t0_den / n_seeds,
            "cand_child": cand_child / n_seeds,
            "par_drop": par_drop / n_seeds,
        }

    c2b_out: dict[str, Any] = {"n_mf_trios": len(trios_mf), "sets": {}}
    for set_name in ("deep31", "reg29"):
        loci = mini_y_sets[set_name]
        core_by_err = {e: Counter() for e in (0.0, 0.01, 0.02)}
        freq_snp_by_err = {e: Counter() for e in (0.0, 0.01, 0.02)}
        enrich_snp_by_err = {e: Counter() for e in (0.0, 0.01, 0.02)}
        n_matched_snps_per_locus = 20
        rescue_stats = {
            "baseline_po_resolved": 0,
            "blocked_by_missingness_with_minor": 0,
            "rescued_po_via_kin1_compat": 0,
            "rescued_t0_added": 0,
            "rescued_both_parents_conflict": 0,
        }

        for loc in loci:
            ch, cols, minor = loc["chrom"], loc["cols"], loc["minor"]
            m = len(cols)
            dr_all = polarize_minor_draws(single_draws(unpack_dosage(cat.packed, panel_rows, cols)), minor)
            p_ref = np.clip(((dr_all[ref_idx] == 1).sum(axis=0) + 0.5) / ((dr_all[ref_idx] >= 0).sum(axis=0) + 1.0), 1e-4, 0.5)
            mod = fit_rare_cluster(dr_all[cat_idx], p_ref, max_k=1)
            dr_tr = dr_all[trio_rows]

            # Enrichment-selected constituent SNP (matching Study 92's comparator)
            if mod.n_states > 1:
                enr = mod.theta[1] / np.maximum(mod.theta[0], 1e-4)
                best_col_j = int(np.argmax(enr))
            else:
                best_col_j = 0
            dr_enr = dr_tr[:, best_col_j : best_col_j + 1]

            # Strict frequency-matched single transversions on the same chromosome (excluding core cols)
            ctv = chrom_tv_info[ch]
            target_maf = float(np.median(p_ref))
            core_set = set(cols.tolist())
            elig = np.array([int(c) not in core_set for c in ctv["cols"]], dtype=bool) & (ctv["n_ref"] >= 500)
            diffs = np.abs(ctv["maf"] - target_maf)
            in_band = np.flatnonzero(elig & (diffs <= 0.005))
            if len(in_band) < n_matched_snps_per_locus:
                order = np.argsort(np.where(elig, diffs, 9.0))
                picks = order[:n_matched_snps_per_locus]
            else:
                rng_m = np.random.default_rng(deterministic_seed(f"freq_match:{set_name}:{loc['id']}"))
                picks = in_band[rng_m.choice(len(in_band), size=n_matched_snps_per_locus, replace=False)]
            m_cols = ctv["cols"][picks]
            m_bits = ctv["min_bit"][picks]
            dr_freq_tr = polarize_minor_draws(single_draws(unpack_dosage(cat.packed, trio_panel_rows, m_cols)), m_bits)

            for err in (0.0, 0.01, 0.02):
                r_core = _eval_trio_set(dr_tr, mod, m, err, f"core:{loc['id']}", 20)
                r_enr = _eval_trio_set(dr_enr, None, 1, err, f"enr:{loc['id']}", 20)
                for k, v in r_core.items():
                    core_by_err[err][k] += v
                for k, v in r_enr.items():
                    enrich_snp_by_err[err][k] += v
                # Average across the 20 strictly frequency-matched single SNPs (20 error seeds each)
                for s_k in range(len(m_cols)):
                    r_f = _eval_trio_set(dr_freq_tr[:, s_k : s_k + 1], None, 1, err, f"freq:{loc['id']}:{s_k}", 20)
                    for k, v in r_f.items():
                        freq_snp_by_err[err][k] += v / len(m_cols)

            # Missingness-blocked trio rescue via external kin1 filling missing core sites (at err=0)
            if mod.n_states > 1:
                min_half = math.ceil(m / 2.0)
                post_all = two_copy_carrier_posterior(dr_all, mod, mode="pseudohaploid")[:, 0]
                n_obs_all = (dr_all >= 0).sum(axis=1)
                n_min_all = (dr_all == 1).sum(axis=1)
                for _, _, _, fa, mo, ch_id in trio_triples:
                    ifa, imo, ich = idx_by_mid[fa], idx_by_mid[mo], idx_by_mid[ch_id]
                    all_half = (n_obs_all[ifa] >= min_half) and (n_obs_all[imo] >= min_half) and (n_obs_all[ich] >= min_half)
                    c_pos = (post_all[ich] >= 0.80) and (n_min_all[ich] >= 2)
                    f_pos = (post_all[ifa] >= 0.80) and (n_min_all[ifa] >= 2)
                    m_pos = (post_all[imo] >= 0.80) and (n_min_all[imo] >= 2)
                    f_neg = (post_all[ifa] <= 0.05) and (n_min_all[ifa] == 0)
                    m_neg = (post_all[imo] <= 0.05) and (n_min_all[imo] == 0)
                    if all_half and c_pos and ((f_pos and m_neg) or (m_pos and f_neg)):
                        rescue_stats["baseline_po_resolved"] += 1
                        continue
                    any_min = (n_min_all[ich] >= 1) and ((n_min_all[ifa] >= 1) or (n_min_all[imo] >= 1) or (n_obs_all[ifa] < m) or (n_obs_all[imo] < m))
                    any_miss = (n_obs_all[ifa] < m) or (n_obs_all[imo] < m) or (n_obs_all[ich] < m)
                    if not (any_min and any_miss):
                        continue
                    rescue_stats["blocked_by_missingness_with_minor"] += 1
                    # Try filling missing markers of each trio member using IBD-spanning external kin (strict copy gate!)
                    trio_set = {fa, mo, ch_id}
                    filled = {}
                    for mid_m, idx_m in ((fa, ifa), (mo, imo), (ch_id, ich)):
                        row_m = dr_all[idx_m].copy()
                        if (row_m < 0).any():
                            ext_ibd = [
                                v for v, sb, eb, _, _ in ibd_by_pc.get((mid_m, ch), ())
                                if v not in trio_set and sb <= loc["bp_end"] and eb >= loc["bp_start"]
                            ]
                            for j in range(m):
                                if row_m[j] < 0 and ext_ibd:
                                    vals = [int(dr_all[idx_by_mid[v], j]) for v in ext_ibd if dr_all[idx_by_mid[v], j] >= 0]
                                    if vals and all(x == vals[0] for x in vals):
                                        row_m[j] = vals[0]
                        filled[mid_m] = row_m
                    mat_f = np.stack([filled[fa], filled[mo], filled[ch_id]], axis=0)
                    pf_f = two_copy_carrier_posterior(mat_f, mod, mode="pseudohaploid")[:, 0]
                    no_f = (mat_f >= 0).sum(axis=1)
                    nm_f = (mat_f == 1).sum(axis=1)
                    if no_f[0] >= min_half and no_f[1] >= min_half and no_f[2] >= min_half:
                        cp2 = (pf_f[2] >= 0.80) and (nm_f[2] >= 2)
                        fp2 = (pf_f[0] >= 0.80) and (nm_f[0] >= 2)
                        mp2 = (pf_f[1] >= 0.80) and (nm_f[1] >= 2)
                        fn2 = (pf_f[0] <= 0.05) and (nm_f[0] == 0)
                        mn2 = (pf_f[1] <= 0.05) and (nm_f[1] == 0)
                        if cp2 and ((fp2 and mn2) or (mp2 and fn2)):
                            rescue_stats["rescued_po_via_kin1_compat"] += 1
                        elif cp2 and fn2 and mn2:
                            rescue_stats["rescued_t0_added"] += 1
                        elif cp2 and fp2 and mp2:
                            rescue_stats["rescued_both_parents_conflict"] += 1

        def _fmt_err(tbl: dict[float, Counter]) -> dict[str, Any]:
            out = {}
            for err, c in tbl.items():
                t0d = max(c["t0_den"], 1e-9)
                cd = max(c["cand_child"], 1e-9)
                out[f"err_{int(round(err * 100))}pct"] = {
                    "po_labels": round(c["po_labels"], 2),
                    "t0_pos": round(c["t0_pos"], 2),
                    "t0_den": round(c["t0_den"], 1),
                    "t0_rate_pct": round(100.0 * c["t0_pos"] / t0d, 3),
                    "parent_dropout_share_pct": round(100.0 * c["par_drop"] / cd, 2),
                }
            return out

        c2b_out["sets"][set_name] = {
            "n_loci": len(loci),
            "multi_marker_core": _fmt_err(core_by_err),
            "freq_matched_single_snp_mean20": _fmt_err(freq_snp_by_err),
            "enrichment_selected_constituent_snp": _fmt_err(enrich_snp_by_err),
            "ibd_missingness_rescue": rescue_stats,
        }

    return {"module_c2a_masked_repair": c2a_out, "module_c2b_trio_controls": c2b_out}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--study73-tsv", type=Path, required=True)
    parser.add_argument("--core-triage-tsv", type=Path, required=True)
    parser.add_argument("--locus-inventory-tsv", type=Path, required=True)
    parser.add_argument("--refit-store", type=Path, default=None)
    parser.add_argument("--refit-release-dir", type=Path, default=None)
    parser.add_argument("--chroms", type=str, default="1-22")
    parser.add_argument("--verify-serial-chroms", type=str, default="21,22")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--n-boot", type=int, default=1000)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    t0 = time.monotonic()
    design_sha = file_sha256(DESIGN_FILE)
    if design_sha != DESIGN_SHA256:
        raise ValueError(f"KIN_REPAIR_DESIGN.md digest mismatch: {design_sha} != {DESIGN_SHA256}")
    if file_sha256(args.study73_tsv) != PIN_STUDY73_TSV:
        raise ValueError("Study 73 all_rare_haplotypes.tsv digest mismatch")

    chroms = _parse_chroms(args.chroms)
    serial_chroms = [c for c in _parse_chroms(args.verify_serial_chroms) if c in chroms]

    print(f"[{time.monotonic() - t0:.1f}s] Loading frozen 5b5f6c49 catalog...", flush=True)
    cat = load_catalog(args.store, args.panel_dir, args.release_dir, collection=COLLECTION)
    src = read_intervals(args.release_dir, COLLECTION)
    ped_net = read_pedigree_network(src)
    comp_by_mid = _build_comp_by_mid(cat.cohort, src)
    fam = _build_family_structures(cat.cohort, ped_net, comp_by_mid)

    # Prepare worker context for Module C1
    cohort = cat.cohort
    idx_by_mid = cohort.index_by_person
    members = cohort.members
    needed_mids = sorted(
        set(fam["mc_parents"])
        | {c for cs in fam["mc_parents"].values() for c in cs}
        | {u for us, _ in fam["unrel_for_parent"].values() for u in us}
        | {p for pair in fam["mc_couples"] for p in pair}
    )
    m2l = {m: i for i, m in enumerate(needed_mids)}
    needed_prows = np.array([members[idx_by_mid[m]].panel_row for m in needed_mids], dtype=np.int64)
    ref_prows = cohort.panel_rows[cohort.reference]

    _C1_CTX.clear()
    _C1_CTX.update({
        "packed": cat.packed,
        "positions": cat.positions,
        "tv": cat.tv,
        "needed_prows": needed_prows,
        "ref_prows": ref_prows,
        "m2l": m2l,
        "mc_parents": fam["mc_parents"],
        "unrel_for_parent": fam["unrel_for_parent"],
        "mc_couples": fam["mc_couples"],
        "comp_by_mid": comp_by_mid,
    })

    print(f"[{time.monotonic() - t0:.1f}s] Running Module C1 across {len(chroms)} chroms ({args.workers} workers)...", flush=True)
    chrom_results: dict[int, dict[str, Any]] = {}
    if args.workers > 1 and len(chroms) > 1:
        mp_ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp_ctx) as ex:
            for res in ex.map(_c1_chrom_worker, chroms):
                chrom_results[int(res["chrom"])] = res
    else:
        for ch in chroms:
            chrom_results[ch] = _c1_chrom_worker(ch)

    # In-process serial determinism verification before freeing loaded state
    serial_checks: dict[str, Any] = {}
    all_byte_identical = True
    for ch in serial_chroms:
        ser = _c1_chrom_worker(ch)
        h_par = sha256(canonical_json(_sanitize_json(chrom_results[ch])).encode("utf-8")).hexdigest()
        h_ser = sha256(canonical_json(_sanitize_json(ser)).encode("utf-8")).hexdigest()
        eq = h_par == h_ser
        all_byte_identical &= eq
        serial_checks[f"chr{ch}"] = {"worker_sha256": h_par, "serial_sha256": h_ser, "byte_identical": eq}
    if not all_byte_identical:
        raise RuntimeError(f"Serial determinism failure: {serial_checks}")
    print(f"[{time.monotonic() - t0:.1f}s] Serial determinism verified byte-identical on {serial_chroms}.", flush=True)

    unpeeked_chroms = [c for c in chroms if c <= 20]
    top2 = set(fam["top2_comps"])
    c1_unpeeked = _aggregate_c1(chrom_results, unpeeked_chroms, cohort, top2, args.n_boot) if unpeeked_chroms else {}
    c1_all22 = _aggregate_c1(chrom_results, chroms, cohort, top2, args.n_boot)

    print(f"[{time.monotonic() - t0:.1f}s] Running Module C2 (masked mini-Y repair & trio controls)...", flush=True)
    mini_y_sets = _load_mini_y_sets(cat, args.core_triage_tsv, args.locus_inventory_tsv, args.study73_tsv)
    c2_res = _run_module_c2(cat, fam, comp_by_mid, mini_y_sets, args.n_boot)

    # Separate read-only 5d425938 refit sensitivity slice
    refit_sens: dict[str, Any] = {"included": False}
    if args.refit_store and args.refit_release_dir:
        print(f"[{time.monotonic() - t0:.1f}s] Running separate refit 5d425938 sensitivity slice...", flush=True)
        cat_r = load_catalog(args.refit_store, args.panel_dir, args.refit_release_dir, collection=REFIT_COLLECTION)
        src_r = read_intervals(args.refit_release_dir, REFIT_COLLECTION)
        ped_r = read_pedigree_network(src_r)
        comp_r = _build_comp_by_mid(cat_r.cohort, src_r)
        fam_r = _build_family_structures(cat_r.cohort, ped_r, comp_r)
        refit_sens = {
            "included": True,
            "collection": REFIT_COLLECTION,
            "n_multi_child_parents": len(fam_r["mc_parents"]),
            "n_mf_couples_k2": len(fam_r["mc_couples"]),
            "n_mf_trios": len(fam_r["trios_mf"]),
            "n_focal_multi_ibd_all": len(fam_r["focal_multi_ibd"]),
            "n_focal_multi_ibd_excl_top2": sum(1 for u in fam_r["focal_multi_ibd"] if comp_r[u] not in set(fam_r["top2_comps"])),
            "note": "Read-only refit sensitivity slice; kept strictly separate from primary 5b5f6c49 scoring.",
        }

    # Unrelated fallback diagnostics
    unrel_parent_src = dict(Counter(src_k for _, src_k in fam["unrel_for_parent"].values()))
    unrel_single_src = dict(Counter(src_k for _, src_k in fam["unrel_single"].values()))

    # Evaluate pre-registered decision gates directly from unpeeked chr 1-20 & Module C2
    gates: dict[str, Any] = {}
    if unpeeked_chroms:
        c1_lco_b = c1_unpeeked["parental_blocks"]["2cm"]["leave_carpathian_out"]["brier"]
        g_w_bc = c1_lco_b["whole"]["sib_exch_vs_best_child"]
        g_w_un = c1_lco_b["whole"]["sib_exch_vs_unrel_k"]
        g_g_bc = c1_lco_b["gap"]["sib_exch_vs_best_child"]
        g_g_un = c1_lco_b["gap"]["sib_exch_vs_unrel_k"]
        g_g_ref = c1_lco_b["gap"]["sib_exch_vs_ref"]
        c1a_checks = {
            "whole_vs_best_child": g_w_bc,
            "whole_vs_unrel_k": g_w_un,
            "gap_vs_best_child": g_g_bc,
            "gap_vs_unrel_k": g_g_un,
        }
        gates["gate_c1a_unpeeked_chr1_20_2cm_leave_carp"] = {
            "passed": bool(
                all(
                    (rec["p_a_lt_b"] or 1.0) <= 0.01 and (rec["comp_win_frac"] or 0.0) >= 0.70
                    for rec in c1a_checks.values()
                )
            ),
            "whole_vs_best_child_p": g_w_bc["p_a_lt_b"],
            "whole_vs_best_child_win_frac": g_w_bc["comp_win_frac"],
            "whole_vs_unrel_k_p": g_w_un["p_a_lt_b"],
            "whole_vs_unrel_k_win_frac": g_w_un["comp_win_frac"],
            "gap_vs_best_child_p": g_g_bc["p_a_lt_b"],
            "gap_vs_best_child_win_frac": g_g_bc["comp_win_frac"],
            "gap_vs_unrel_k_p": g_g_un["p_a_lt_b"],
            "gap_vs_unrel_k_win_frac": g_g_un["comp_win_frac"],
            "gap_vs_ref_p": g_g_ref["p_a_lt_b"],
        }
        g_cp = c1_lco_b["whole"]["sib_copy_vs_sib_exch"]
        c1b_lco_b = c1_unpeeked["coparent_couples_2cm"]["leave_carpathian_out"]["brier"]["whole"]
        g_c1b_exch = c1b_lco_b["coparent_exch_vs_sib_exch"]
        g_c1b_copy = c1b_lco_b["coparent_copy_vs_coparent_exch"]
        gates["gate_c1b_copy_state_and_coparent"] = {
            "unconditioned_copy_state_beats_exch_p01": bool((g_cp["p_a_lt_b"] or 1.0) <= 0.01),
            "unconditioned_copy_vs_exch_p": g_cp["p_a_lt_b"],
            "coparent_copy_state_beats_coparent_exch_p01": bool((g_c1b_copy["p_a_lt_b"] or 1.0) <= 0.01),
            "coparent_copy_vs_coparent_exch_p": g_c1b_copy["p_a_lt_b"],
            "coparent_exch_beats_uncond_exch_p01": bool((g_c1b_exch["p_a_lt_b"] or 1.0) <= 0.01),
            "coparent_exch_vs_sib_exch_p": g_c1b_exch["p_a_lt_b"],
        }

    # Gate C2a checks all 16 pre-registered comparisons:
    # {reg29, s73_tier1} x {ALL, CAR} x {brier, logloss} x {vs_focal_em, vs_focal_unrel} at p <= 0.01
    c2a_checks: dict[str, dict[str, Any]] = {}
    for lset in ("reg29", "s73_tier1"):
        lco_ibd = c2_res["module_c2a_masked_repair"][lset]["modes"]["ibd_spanning"]["leave_carpathian_out"]
        for ctx_k in ("ALL", "CAR"):
            for metric in ("brier", "logloss"):
                for comp_k in ("focal_kin_vs_focal_em", "focal_kin_vs_focal_unrel"):
                    rec = lco_ibd[ctx_k][metric][comp_k]
                    p_val = rec["p_a_lt_b"]
                    c2a_checks[f"{lset}_{ctx_k}_{metric}_{comp_k}"] = {
                        "p": p_val,
                        "rel_pct": rec["comp_eq_rel_pct"],
                        "passed_p01": bool((p_val or 1.0) <= 0.01),
                    }
    n_c2a_pass = sum(1 for v in c2a_checks.values() if v["passed_p01"])
    gates["gate_c2a_ibd_mini_y_repair_leave_carp"] = {
        "passed": bool(n_c2a_pass == len(c2a_checks)),
        "n_passed": n_c2a_pass,
        "n_required": len(c2a_checks),
        "checks": c2a_checks,
    }

    payload = _sanitize_json({
        "pattern_atlas_version": __version__,
        "design_file": DESIGN_FILE.name,
        "design_sha256": design_sha,
        "elapsed_sec": round(time.monotonic() - t0, 2),
        "pins": {
            **catalog_pins(COLLECTION),
            "study73_all_rare_haplotypes_tsv": file_sha256(args.study73_tsv),
            "study91_core_triage_tsv": file_sha256(args.core_triage_tsv),
            "study92_locus_inventory_tsv": file_sha256(args.locus_inventory_tsv),
        },
        "toolkit_versions": cat.versions,
        "config": {
            "chroms": chroms,
            "workers": args.workers,
            "n_boot": args.n_boot,
            "top2_carpathian_comp_ids": fam["top2_comps"],
            "unrel_parent_source_counts": unrel_parent_src,
            "unrel_single_source_counts": unrel_single_src,
        },
        "serial_determinism": {
            "checked_chroms": serial_chroms,
            "all_byte_identical": all_byte_identical,
            "chrom_digests": serial_checks,
        },
        "decision_gates": gates,
        "module_c1_unpeeked_chr1_20": c1_unpeeked,
        "module_c1_all_22_autosomes": c1_all22,
        "module_c2": c2_res,
        "refit_5d425938_sensitivity": refit_sens,
    })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(payload) + "\n", encoding="utf-8")
    print(f"[{time.monotonic() - t0:.1f}s] Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
