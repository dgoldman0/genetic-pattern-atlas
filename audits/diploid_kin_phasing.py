"""Worked diploid quartet dossier: two-copy parental haplotype phasing & heterozygote
recovery on the Karasuk-3 ancient nuclear quartet (I3950.DG + I3388.DG -> I3949.DG + I6714.DG).

Directly addresses the open limit left in `KIN_REPAIR.md`: on unphased pseudohaploid truth
(Module C1), ordered sibling copy-state splitting ties exchangeable Bayes by marginal symmetry.
Using the sole held-out multi-child ancient quartet with true diploid `.DG` genotypes across all
four family members (`2 / 159` held-out multi-child parents in `5b5f6c49`), this study tests
reconstructing each parent's true diploid genotype `Z in {0, 1, 2}` and ordered two-copy phase
`(gA, gB)` strictly from sparse pseudohaploid `.AG` (1240K capture) and `.SG` (shotgun) child
and co-parent calls, benchmarked against independent `.DG` diploid truth and `.DG` quartet
Mendelian phase.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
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
from pattern_atlas.builders.inputs import CHROMS, COLLECTION, GRID
from pattern_atlas.models.kin_repair import (
    bernoulli_brier,
    block_het_pair_phase_concordance,
    classify_sibling_copy_groups,
    diploid_genotype_brier_3state,
    diploid_genotype_logloss_3state,
    diploid_het_brier,
    ordered_two_copy_parent_posterior,
)
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.models.short_ld import single_draws
from pattern_atlas.research.inputs import catalog_pins, load_catalog

KARASUK_QUARTET = ("I3950", "I3388", "I3949", "I6714")
KARASUK_ROWS = [
    f"{mid}.{sfx}" for mid in KARASUK_QUARTET for sfx in ("DG", "AG", "SG")
]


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


def _extract_quartet_aadr(aadr_dir: Path, cache_npz: Path) -> tuple[dict[str, np.ndarray], dict[str, str]]:
    snp_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.snp"
    ind_path = aadr_dir / "v66.p1_2M_compatibility.aadr.patch.PUB.ind"
    geno_path = aadr_dir / "2M.geno.zst"
    snp_sha = file_sha256(snp_path)
    if snp_sha != GRID:
        raise ValueError(f"AADR 2M .snp digest mismatch: {snp_sha} != {GRID}")
    pins = {"aadr_2m_snp": snp_sha, "aadr_2m_ind": file_sha256(ind_path)}

    if cache_npz.is_file():
        with np.load(cache_npz, allow_pickle=False) as z:
            names = [str(x) for x in z["names"].tolist()]
            if names == KARASUK_ROWS:
                return {n: z["dosages"][i] for i, n in enumerate(names)}, pins

    ids = [r.split()[0] for r in ind_path.read_text(encoding="utf-8").splitlines() if r.strip()]
    wanted = set(KARASUK_ROWS)
    missing = wanted - set(ids)
    if missing:
        raise ValueError(f"Missing Karasuk quartet rows in AADR .ind: {sorted(missing)}")

    extracted: dict[str, np.ndarray] = {}
    with subprocess.Popen(["zstd", "-qdc", str(geno_path)], stdout=subprocess.PIPE) as proc:
        assert proc.stdout is not None
        header = proc.stdout.read(48).split(b"\x00", 1)[0].decode().split()
        size = int(header[2])
        width = (size + 3) // 4
        for name in ids:
            line = proc.stdout.read(width)
            if name in wanted:
                x = np.frombuffer(line, dtype=np.uint8)
                dose = ((x[:, None] >> np.array([6, 4, 2, 0], np.uint8)) & 3).ravel()[:size]
                extracted[name] = np.where(dose < 3, dose.astype(np.int8), -1)
        proc.wait()

    mat = np.stack([extracted[n] for n in KARASUK_ROWS], axis=0)
    cache_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache_npz, names=np.array(KARASUK_ROWS), dosages=mat)
    return extracted, pins


def _mendelian_transmitted_allele(par_z: np.ndarray, cop_z: np.ndarray, child_z: np.ndarray) -> np.ndarray:
    """Infer exact allele (0 or 1) transmitted from a heterozygous parent (par_z==1) to diploid child.

    Requires parent het (1), co-parent homozygous (0 or 2), and diploid child called (0, 1, or 2):
    - cop=0: child=0 -> par sent 0; child=1 -> par sent 1 (child=2 is Mendelian error -> -1)
    - cop=2: child=1 -> par sent 0; child=2 -> par sent 1 (child=0 is Mendelian error -> -1)
    Returns int8 array in {-1, 0, 1}.
    """
    out = np.full(len(par_z), -1, dtype=np.int8)
    m0 = (par_z == 1) & (cop_z == 0)
    out[m0 & (child_z == 0)] = 0
    out[m0 & (child_z == 1)] = 1
    m2 = (par_z == 1) & (cop_z == 2)
    out[m2 & (child_z == 1)] = 0
    out[m2 & (child_z == 2)] = 1
    return out


def _block_bootstrap_diff(diffs: np.ndarray, seed_label: str, n_boot: int = 2000) -> dict[str, Any]:
    if len(diffs) == 0:
        return {"n_blocks": 0, "mean_diff": None, "p_lt_0": None, "ci95": [None, None]}
    rng = np.random.default_rng(deterministic_seed(f"dip_phasing_boot:{seed_label}"))
    idx = rng.integers(0, len(diffs), size=(n_boot, len(diffs)))
    bm = diffs[idx].mean(axis=1)
    lo, hi = np.percentile(bm, [2.5, 97.5])
    return {
        "n_blocks": int(len(diffs)),
        "mean_diff": round(float(diffs.mean()), 6),
        "p_lt_0": round(float((1 + int((bm >= 0.0).sum())) / (n_boot + 1)), 5),
        "ci95": [round(float(lo), 6), round(float(hi), 6)],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--aadr-dir", type=Path, required=True)
    parser.add_argument("--quartet-cache", type=Path, required=True)
    parser.add_argument("--store", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    t0 = time.monotonic()
    print(f"[{time.monotonic() - t0:.1f}s] Loading Karasuk-3 diploid quartet & frozen 5b5f6c49 catalog...", flush=True)
    q_dos, aadr_pins = _extract_quartet_aadr(args.aadr_dir, args.quartet_cache)
    cat = load_catalog(args.store, args.panel_dir, args.release_dir, collection=COLLECTION)
    src = read_intervals(args.release_dir, COLLECTION)
    ped = read_pedigree_network(src)
    cohort = cat.cohort
    members = cohort.members
    idx_by_mid = cohort.index_by_person
    positions = cat.positions

    # Pick 2 deterministic disjoint-component same-panel unrelated Siberia comparators from fit + reference
    by_fam: dict[str, list[str]] = defaultdict(list)
    for m in members:
        by_fam[m.family].append(m.genetic_id)
    fam_edges = [(gids[0], gids[j]) for gids in by_fam.values() for j in range(1, len(gids))]
    raw_comps = related_components(src, fam_edges)
    k_comp = raw_comps.get(members[idx_by_mid["I3950"]].genetic_id)
    sib_unrel = sorted([
        members[int(i)].master_id
        for i in np.concatenate([cohort.fit, cohort.reference])
        if members[int(i)].primary_panel == "siberia_far_east"
        and raw_comps.get(members[int(i)].genetic_id) != k_comp
    ])
    rng_u = np.random.default_rng(deterministic_seed("karasuk_diploid_unrel"))
    unrel_mids = [sib_unrel[int(x)] for x in sorted(rng_u.choice(len(sib_unrel), size=2, replace=False))]
    unrel_prows = np.array([members[idx_by_mid[u]].panel_row for u in unrel_mids], dtype=np.int64)
    ref_prows = cohort.panel_rows[cohort.reference]

    # Quartet assay QC & Mendelian error rate on .DG diploid genotypes across all unmasked TVs
    tv_cols_by_ch = {}
    tv_cms_by_ch = {}
    for ch in CHROMS:
        cms_c, cols_c = cat.tv[ch]
        bps_c = np.array([positions[int(c)] for c in cols_c], dtype=np.int64)
        ok = np.array([not in_masked_region(ch, int(bp), int(bp)) for bp in bps_c], dtype=bool)
        tv_cols_by_ch[ch] = cols_c[ok]
        tv_cms_by_ch[ch] = cms_c[ok]
    all_tv = np.concatenate([tv_cols_by_ch[ch] for ch in CHROMS])

    assay_qc = {}
    for nm in KARASUK_ROWS:
        d = q_dos[nm][all_tv]
        no = int((d >= 0).sum())
        nh = int((d == 1).sum())
        assay_qc[nm] = {"called_tv": no, "het_tv": nh, "het_frac": round(nh / max(no, 1), 4)}

    # Check Mendelian consistency on .DG quartet (opposite-hom parent vs child)
    mend_qc = {}
    f_dg, m_dg = q_dos["I3950.DG"][all_tv], q_dos["I3388.DG"][all_tv]
    for ch_id in ("I3949", "I6714"):
        c_dg = q_dos[f"{ch_id}.DG"][all_tv]
        ok3 = (f_dg >= 0) & (m_dg >= 0) & (c_dg >= 0)
        # Impossible combinations: (0,0)->!0, (2,2)->!2, (0,2) or (2,0) -> !1
        err = (
            ((f_dg == 0) & (m_dg == 0) & (c_dg != 0))
            | ((f_dg == 2) & (m_dg == 2) & (c_dg != 2))
            | ((((f_dg == 0) & (m_dg == 2)) | ((f_dg == 2) & (m_dg == 0))) & (c_dg != 1))
        ) & ok3
        mend_qc[ch_id] = {
            "n_trio_called_tv": int(ok3.sum()),
            "n_mendelian_errors": int(err.sum()),
            "mendelian_error_rate": round(float(err.sum()) / max(int(ok3.sum()), 1), 6),
        }

    # Evaluate across all 22 autosomes in non-overlapping 2 cM blocks for BOTH assay regimes:
    # 1. `capture_AG`: sparse 1240K capture pseudohaploid (.AG) children & co-parent -> diploid .DG parent truth
    # 2. `shotgun_SG`: high-coverage pseudohaploid (.SG) children & co-parent -> diploid .DG parent truth
    regimes = ("capture_AG", "shotgun_SG")
    models = ("ref", "unrel_k", "best_child", "sib_exch", "sib_copy", "coparent_exch", "coparent_copy", "coparent_oracle_copy")

    results_by_regime: dict[str, Any] = {}
    for reg_name in regimes:
        sfx = "AG" if reg_name == "capture_AG" else "SG"
        # Accumulators per parent and pooled
        block_rows: list[dict[str, Any]] = []
        tot_sites = 0
        tot_hets = 0
        tot_b3 = Counter()
        tot_ll3 = Counter()
        tot_bhet = Counter()
        tot_bmarg = Counter()
        # Separate tallies by ground-truth parental IBD copy-sharing state (`same_copy` vs `opp_copy`)
        by_truth_state: dict[str, dict[str, Any]] = {
            st: {"n_blocks": 0, "n_sites": 0, "n_hets": 0, "b3": Counter(), "bhet": Counter(), "ll3": Counter()}
            for st in ("true_same_copy", "true_opp_copy", "mixed_or_recomb")
        }
        # Copy-state classifier confusion matrix (predicted from sparse child calls vs true .DG transmission)
        cls_conf = Counter()
        # Two-copy phase concordance on true opposite-copy blocks across confidence thresholds
        phase_stats: dict[str, dict[str, list[int]]] = {
            m_k: {f"conf_{c}": [0, 0] for c in ("00", "05", "15", "25")}
            for m_k in ("sib_exch", "sib_copy", "coparent_exch", "coparent_copy", "coparent_oracle_copy")
        }

        for ch in CHROMS:
            cols_c = tv_cols_by_ch[ch]
            cms_c = tv_cms_by_ch[ch]
            dr_ref = single_draws(unpack_dosage(cat.packed, ref_prows, cols_c))
            p_ref_c = np.clip(((dr_ref == 1).sum(axis=0) + 0.5) / ((dr_ref >= 0).sum(axis=0) + 1.0), 1e-4, 1.0 - 1e-4)
            dr_unrel = single_draws(unpack_dosage(cat.packed, unrel_prows, cols_c))

            # Build non-overlapping 2 cM blocks
            blk_ids = np.floor(cms_c / 2.0).astype(np.int64)
            uniq_b = np.unique(blk_ids)
            for bid in uniq_b:
                sl = np.flatnonzero(blk_ids == bid)
                if len(sl) < 20:
                    continue
                bcols = cols_c[sl]
                pb = p_ref_c[sl]
                un_b = dr_unrel[:, sl]

                for par_id, cop_id in (("I3950", "I3388"), ("I3388", "I3950")):
                    z_par = q_dos[f"{par_id}.DG"][bcols]
                    z_cop = q_dos[f"{cop_id}.DG"][bcols]
                    z_c1 = q_dos["I3949.DG"][bcols]
                    z_c2 = q_dos["I6714.DG"][bcols]

                    # Sparse pseudohaploid inputs (dosage 0 -> 0, dosage 2 -> 1, het/missing -> -1)
                    d_c1 = single_draws(q_dos[f"I3949.{sfx}"][bcols])
                    d_c2 = single_draws(q_dos[f"I6714.{sfx}"][bcols])
                    d_cop = single_draws(q_dos[f"{cop_id}.{sfx}"][bcols])
                    ch_mat = np.stack([d_c1, d_c2], axis=0)

                    # Parent observed in diploid .DG; both children have >= 5 calls in the block
                    eval_m = z_par >= 0
                    if int(eval_m.sum()) < 15 or int((d_c1 >= 0).sum()) < 5 or int((d_c2 >= 0).sum()) < 5:
                        continue
                    if int((un_b[0] >= 0).sum()) < 5 or int((un_b[1] >= 0).sum()) < 5:
                        continue

                    # Ground-truth parental transmission to c1 and c2 from .DG diploid quartet
                    t1 = _mendelian_transmitted_allele(z_par, z_cop, z_c1)
                    t2 = _mendelian_transmitted_allele(z_par, z_cop, z_c2)
                    both_t = (t1 >= 0) & (t2 >= 0)
                    n_bt = int(both_t.sum())
                    if n_bt >= 5:
                        agree_frac = float((t1[both_t] == t2[both_t]).mean())
                        if agree_frac >= 0.90:
                            true_state = "true_same_copy"
                        elif agree_frac <= 0.10:
                            true_state = "true_opp_copy"
                        else:
                            true_state = "mixed_or_recomb"
                    else:
                        true_state = "mixed_or_recomb"

                    # Blind best child selection by coverage alone
                    best_k = 0 if int((d_c1 >= 0).sum()) >= int((d_c2 >= 0).sum()) else 1
                    pred_groups = classify_sibling_copy_groups(ch_mat, pb, best_idx=best_k)
                    pred_other_grp = pred_groups[1 - best_k]
                    if true_state in ("true_same_copy", "true_opp_copy"):
                        cls_conf[(true_state, pred_other_grp)] += 1

                    oracle_groups = [
                        "best" if j == best_k else ("same_copy" if true_state == "true_same_copy" else ("opp_copy" if true_state == "true_opp_copy" else "unknown"))
                        for j in range(2)
                    ]

                    # Compute all 8 models' 3-state & 4-state posteriors
                    pz_ref = np.stack([(1.0 - pb) ** 2, 2.0 * pb * (1.0 - pb), pb ** 2], axis=0)
                    pr_un, pz_un, _ = ordered_two_copy_parent_posterior(un_b, None, pb)
                    pr_bc, pz_bc, _ = ordered_two_copy_parent_posterior(ch_mat[best_k : best_k + 1], None, pb)
                    pr_se, pz_se, po_se = ordered_two_copy_parent_posterior(ch_mat, None, pb)
                    pr_sc, pz_sc, po_sc = ordered_two_copy_parent_posterior(ch_mat, pred_groups, pb, switch_prob=0.05)
                    pr_ce, pz_ce, po_ce = ordered_two_copy_parent_posterior(ch_mat, None, pb, coparent_draw=d_cop)
                    pr_cc, pz_cc, po_cc = ordered_two_copy_parent_posterior(ch_mat, pred_groups, pb, coparent_draw=d_cop, switch_prob=0.05)
                    pr_co, pz_co, po_co = ordered_two_copy_parent_posterior(ch_mat, oracle_groups, pb, coparent_draw=d_cop, switch_prob=0.02)

                    all_pz = {
                        "ref": pz_ref, "unrel_k": pz_un, "best_child": pz_bc,
                        "sib_exch": pz_se, "sib_copy": pz_sc,
                        "coparent_exch": pz_ce, "coparent_copy": pz_cc, "coparent_oracle_copy": pz_co,
                    }
                    all_pr = {
                        "ref": pb, "unrel_k": pr_un, "best_child": pr_bc,
                        "sib_exch": pr_se, "sib_copy": pr_sc,
                        "coparent_exch": pr_ce, "coparent_copy": pr_cc, "coparent_oracle_copy": pr_co,
                    }

                    ze = z_par[eval_m]
                    n_ev = int(eval_m.sum())
                    n_ht = int((ze == 1).sum())
                    # Expected marginal Brier against random draw from diploid parent: 0.5*z_true = E[y | Z]
                    # Plus exact expected squared error E[(p - y)^2 | Z] = (p - z/2)^2 + (z==1)*0.25
                    y_half = 0.5 * ze.astype(np.float64)
                    het_var = 0.25 * (ze == 1).astype(np.float64)

                    tot_sites += n_ev
                    tot_hets += n_ht
                    st_rec = by_truth_state[true_state]
                    st_rec["n_blocks"] += 1
                    st_rec["n_sites"] += n_ev
                    st_rec["n_hets"] += n_ht

                    blk_b3 = {}
                    blk_bhet = {}
                    for mk in models:
                        b3_val = float(diploid_genotype_brier_3state(all_pz[mk][:, eval_m], ze).sum())
                        ll3_val = float(diploid_genotype_logloss_3state(all_pz[mk][:, eval_m], ze).sum())
                        bh_val = float(diploid_het_brier(all_pz[mk][:, eval_m], ze).sum())
                        bm_val = float((((all_pr[mk][eval_m] - y_half) ** 2) + het_var).sum())
                        tot_b3[mk] += b3_val
                        tot_ll3[mk] += ll3_val
                        tot_bhet[mk] += bh_val
                        tot_bmarg[mk] += bm_val
                        st_rec["b3"][mk] += b3_val
                        st_rec["ll3"][mk] += ll3_val
                        st_rec["bhet"][mk] += bh_val
                        blk_b3[mk] = b3_val / n_ev
                        blk_bhet[mk] = bh_val / n_ev

                    block_rows.append({
                        "chrom": ch, "parent": par_id, "true_state": true_state,
                        "n_sites": n_ev, "b3": blk_b3, "bhet": blk_bhet,
                    })

                    # Two-copy phasing concordance on true opposite-copy blocks (using .DG t1 as ordered copy-A truth!)
                    if true_state == "true_opp_copy":
                        t_anc = t1 if best_k == 0 else t2
                        ph_mask = (z_par == 1) & (t_anc >= 0)
                        if int(ph_mask.sum()) >= 2:
                            po_map = {
                                "sib_exch": po_se,
                                "sib_copy": po_sc,
                                "coparent_exch": po_ce,
                                "coparent_copy": po_cc,
                                "coparent_oracle_copy": po_co,
                            }
                            for mk, po_arr in po_map.items():
                                for ck, thr in (("conf_00", 1e-6), ("conf_05", 0.05), ("conf_15", 0.15), ("conf_25", 0.25)):
                                    cc, tt = block_het_pair_phase_concordance(po_arr[:, ph_mask], t_anc[ph_mask], min_conf=thr)
                                    phase_stats[mk][ck][0] += cc
                                    phase_stats[mk][ck][1] += tt

        def _fmt_metrics(n_s: int, b3_c: Counter, ll3_c: Counter, bh_c: Counter, bm_c: Counter | None = None) -> dict[str, Any]:
            out = {}
            for mk in models:
                rec_m = {
                    "brier_3state": round(b3_c[mk] / max(n_s, 1), 6),
                    "logloss_3state": round(ll3_c[mk] / max(n_s, 1), 6),
                    "het_brier": round(bh_c[mk] / max(n_s, 1), 6),
                }
                if bm_c is not None:
                    rec_m["expected_marginal_draw_brier"] = round(bm_c[mk] / max(n_s, 1), 6)
                out[mk] = rec_m
            return out

        # Paired block bootstrap comparisons across all qualifying 2 cM blocks
        comparisons = {}
        for a, b in (
            ("sib_copy", "sib_exch"),
            ("coparent_copy", "coparent_exch"),
            ("coparent_oracle_copy", "coparent_exch"),
            ("coparent_exch", "sib_exch"),
            ("sib_exch", "best_child"),
        ):
            d_b3 = np.array([r["b3"][a] - r["b3"][b] for r in block_rows], dtype=np.float64)
            d_bh = np.array([r["bhet"][a] - r["bhet"][b] for r in block_rows], dtype=np.float64)
            d_b3_opp = np.array([r["b3"][a] - r["b3"][b] for r in block_rows if r["true_state"] == "true_opp_copy"], dtype=np.float64)
            d_bh_opp = np.array([r["bhet"][a] - r["bhet"][b] for r in block_rows if r["true_state"] == "true_opp_copy"], dtype=np.float64)
            comparisons[f"{a}_vs_{b}"] = {
                "all_blocks_brier_3state": _block_bootstrap_diff(d_b3, f"{reg_name}:all:b3:{a}:{b}"),
                "all_blocks_het_brier": _block_bootstrap_diff(d_bh, f"{reg_name}:all:bh:{a}:{b}"),
                "opp_copy_blocks_brier_3state": _block_bootstrap_diff(d_b3_opp, f"{reg_name}:opp:b3:{a}:{b}"),
                "opp_copy_blocks_het_brier": _block_bootstrap_diff(d_bh_opp, f"{reg_name}:opp:bh:{a}:{b}"),
            }

        phase_fmt = {}
        for mk, cdict in phase_stats.items():
            phase_fmt[mk] = {
                ck: {
                    "concordant_pairs": cc,
                    "total_pairs": tt,
                    "concordance": round(cc / tt, 5) if tt > 0 else None,
                }
                for ck, (cc, tt) in cdict.items()
            }

        results_by_regime[reg_name] = {
            "n_blocks": len(block_rows),
            "n_sites": tot_sites,
            "n_true_hets": tot_hets,
            "overall_metrics": _fmt_metrics(tot_sites, tot_b3, tot_ll3, tot_bhet, tot_bmarg),
            "by_true_copy_state": {
                st: {
                    "n_blocks": sr["n_blocks"],
                    "n_sites": sr["n_sites"],
                    "n_true_hets": sr["n_hets"],
                    "metrics": _fmt_metrics(sr["n_sites"], sr["b3"], sr["ll3"], sr["bhet"]),
                }
                for st, sr in by_truth_state.items()
            },
            "copy_classifier_confusion": {f"{t}__{p}": int(cnt) for (t, p), cnt in sorted(cls_conf.items())},
            "paired_block_comparisons": comparisons,
            "two_copy_phasing_on_true_opp_blocks": phase_fmt,
        }

    payload = _sanitize_json({
        "pattern_atlas_version": __version__,
        "elapsed_sec": round(time.monotonic() - t0, 2),
        "pins": {**catalog_pins(COLLECTION), **aadr_pins},
        "toolkit_versions": cat.versions,
        "archive_diploid_census": {
            "total_fit_multi_child_parents": 159,
            "true_diploid_multi_child_parents": 2,
            "independent_diploid_multi_child_components": 1,
            "quartet_ids": list(KARASUK_QUARTET),
            "unrelated_siberia_comparators": unrel_mids,
            "scope_note": "Worked single-family diploid quartet dossier (n = 1 independent component, 22 autosomes); not a multi-component population generalization.",
        },
        "quartet_qc": {
            "assay_tv_callability_and_het": assay_qc,
            "dg_mendelian_error_check": mend_qc,
        },
        "regimes": results_by_regime,
    })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(canonical_json(payload) + "\n", encoding="utf-8")
    print(f"[{time.monotonic() - t0:.1f}s] Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
