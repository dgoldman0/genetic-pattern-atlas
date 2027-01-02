"""Planted-truth unit tests for `pattern_atlas.models.trough_search`."""
from __future__ import annotations

import unittest

import numpy as np

from pattern_atlas.models.historical_biographies import classify_haplotype_regime
from pattern_atlas.models.lineage_families import evaluate_branched_family, tarone_holm
from pattern_atlas.models.regime_calibration import compute_haplotype_regime_metrics
from pattern_atlas.models.trough_search import (
    count_spaced_positions,
    discover_trough_candidates,
    evaluate_nested_k2_candidate,
    exact_hwe_two_sided_p,
    hwe_paralog_audit,
    select_recombination_troughs,
    spacing_and_udg_audit,
)


def _sim_diploid_to_pseudohaploid(
    rng: np.random.Generator,
    haps: list[tuple[float, np.ndarray]],
    p_bg: np.ndarray,
    n_ind: int,
    *,
    call_rate: float = 0.78,
    error: float = 0.003,
) -> tuple[np.ndarray, np.ndarray]:
    """Return `(pseudohaploid_draws (M, N), diploid_gt (M, N, 2))`."""
    m = len(p_bg)
    pi_sum = sum(w for w, _ in haps)
    probs = np.array([max(0.0, 1.0 - pi_sum)] + [w for w, _ in haps], dtype=np.float64)
    probs /= probs.sum()
    copies = []
    for _ in range(2):
        c = np.zeros((m, n_ind), dtype=np.int8)
        st = rng.choice(len(probs), size=n_ind, p=probs)
        bg_m = st == 0
        if bg_m.any():
            c[:, bg_m] = (rng.random((m, int(bg_m.sum()))) < p_bg[:, None]).astype(np.int8)
        for idx_h, (_, vec) in enumerate(haps, 1):
            hm = st == idx_h
            if hm.any():
                c[:, hm] = vec[:, None]
        copies.append(c)
    gt = np.stack(copies, axis=2)  # (M, N, 2)
    pick = rng.random((m, n_ind)) < 0.5
    raw = np.where(pick, copies[0], copies[1])
    flip = rng.random((m, n_ind)) < error
    raw = np.where(flip, 1 - raw, raw).astype(np.int8)
    miss = rng.random((m, n_ind)) >= call_rate
    draws = np.where(miss, -1, raw).astype(np.int8)
    return draws, gt


class TroughSearchTests(unittest.TestCase):
    def test_select_recombination_troughs_cross_map_and_tiling(self):
        # Construct 3 regions:
        # 1) 0.10-0.14 Mb: genuine 40 kb deep trough (<0.05 cM/Mb on BOTH maps), 12 markers
        # 2) 0.50-0.54 Mb: single-map flat artifact (0.00 native, 1.50 atlas), 12 markers -> rejected
        # 3) 1.00-1.15 Mb: 150 kb long deep desert (<0.04 cM/Mb on BOTH maps), 30 markers -> tiled into <=80kb windows
        b1 = np.linspace(100_000, 140_000, 12, dtype=np.int64)
        c1 = np.linspace(0.100, 0.1015, 12)
        a1 = np.linspace(0.100, 0.1020, 12)

        b2 = np.linspace(500_000, 540_000, 12, dtype=np.int64)
        c2 = np.full(12, 0.500)
        a2 = np.linspace(0.500, 0.560, 12)  # 1.50 cM/Mb on Atlas -> must reject

        b3 = np.linspace(1_000_000, 1_150_000, 30, dtype=np.int64)
        c3 = np.linspace(1.000, 1.005, 30)
        a3 = np.linspace(1.000, 1.008, 30)

        bps = np.concatenate([b1, b2, b3])
        cms = np.concatenate([c1, c2, c3])
        acms = np.concatenate([a1, a2, a3])
        is_tv = np.zeros(len(bps), dtype=bool)
        is_tv[::4] = True

        troughs, wins = select_recombination_troughs(
            22, bps, cms, bps, acms, is_tv,
            catalog_intervals=[(950_000, 1_200_000, "loc_test")],
        )
        self.assertEqual(len(troughs), 2)
        self.assertEqual(troughs[0]["start_bp"], 100_000)
        self.assertEqual(troughs[0]["catalog_overlap"], "novel_trough")
        self.assertEqual(troughs[0]["rate_band"], "ultra_deep_lt005")
        self.assertEqual(troughs[1]["start_bp"], 1_000_000)
        self.assertEqual(troughs[1]["catalog_overlap"], "subtrough_inside_catalog")
        self.assertEqual(troughs[1]["overlap_loci"], ["loc_test"])

        # First trough = 1 compact window; second 150 kb trough = multiple overlapping <=80 kb tiled windows
        w_compact = [w for w in wins if w["trough_class"] == "compact_10_80kb"]
        w_tiled = [w for w in wins if w["trough_class"] == "tiled_80kb_in_long_trough"]
        self.assertEqual(len(w_compact), 1)
        self.assertGreaterEqual(len(w_tiled), 2)
        self.assertTrue(all(w["span_bp"] <= 80_000 for w in wins))

    def test_planted_mini_y_trough_recovery_and_regime_pass(self):
        rng = np.random.default_rng(20270102)
        m = 12
        bps = np.linspace(100_000, 144_000, m, dtype=np.int64)
        # 3 core + 4 Branch A + 5 Branch B inside a 44 kb compact trough, pi_bg = 0.72, A = 0.14, B = 0.14
        p_bg = np.full(m, 0.004)
        ha = np.array([1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0], dtype=np.int8)
        hb = np.array([1, 1, 1, 0, 0, 0, 0, 1, 1, 1, 1, 1], dtype=np.int8)
        n_r0, n_r1, n_r2 = 700, 700, 700
        draws_all, _ = _sim_diploid_to_pseudohaploid(rng, [(0.14, ha), (0.14, hb)], p_bg, n_r0 + n_r1 + n_r2)
        d0 = draws_all[:, :n_r0]
        d1 = draws_all[:, n_r0:n_r0 + n_r1]
        d2 = draws_all[:, n_r0 + n_r1:]

        win = [{
            "win_id": "tr_c22_w0", "trough_id": "tr_c22", "chrom": 22,
            "start_bp": int(bps[0]), "end_bp": int(bps[-1]), "i0": 0, "i1": m - 1,
            "span_bp": int(bps[-1] - bps[0]), "rate_native": 0.03, "rate_atlas": 0.04,
            "rate_band": "ultra_deep_lt005", "trough_class": "compact_10_80kb",
            "catalog_overlap": "novel_trough", "overlap_loci": [],
        }]
        disc = discover_trough_candidates(22, d0, d1, bps, win)
        self.assertEqual(len(disc["branched"]), 1)
        cand = disc["branched"][0]
        self.assertEqual(len(cand["core_ix"]), 3)
        self.assertEqual(sorted([len(cand["ext_a_ix"]), len(cand["ext_b_ix"])]), [4, 5])
        self.assertGreaterEqual(cand["pi_bg"], 0.60)

        # Out-of-sample Role 2 evaluation
        m1_col = disc["minor_is_1"][:, None]
        o2 = np.where(d2 < 0, -1, np.where(m1_col, d2, 1 - d2)).astype(np.int8)
        p_m0_tr = np.repeat(disc["maf01"][:, None], n_r0 + n_r1, axis=1)
        p_m0_ev = np.repeat(disc["maf01"][:, None], n_r2, axis=1)
        strata_r2 = np.arange(n_r2) % 16
        sites_r2 = np.array([f"comp_{i}" for i in range(n_r2)])
        ev = evaluate_branched_family(
            disc["o01"], o2,
            cand["core_ix"], cand["ext_a_ix"], cand["ext_b_ix"],
            cand["core_st"], cand["ext_a_st"], cand["ext_b_st"],
            p_m0_tr, p_m0_ev, disc["maf01"], strata_r2, sites_r2, n_boot=200, boot_seed="t_br",
        )
        self.assertTrue(ev["sufficient"])
        self.assertLess(ev["max_p"], 1e-6)
        self.assertLessEqual(ev["incompat_ratio"], 1.5)

        # Living 1000G N=688 regime check -> must classify as `mini_y_near_limit`
        _, gt_liv = _sim_diploid_to_pseudohaploid(rng, [(0.14, ha), (0.14, hb)], p_bg, 344, error=0.0)
        haps_688 = gt_liv.reshape(m, 688)
        br_ix = cand["ext_a_ix"] + cand["ext_b_ix"]
        # Orient 1 = Branch A-favored
        br_mat = np.vstack([
            haps_688[cand["ext_a_ix"]],
            1 - haps_688[cand["ext_b_ix"]],
        ])
        win_m = compute_haplotype_regime_metrics(haps_688, seed_label="t_win")["full"]
        br_m = compute_haplotype_regime_metrics(br_mat, seed_label="t_br")["full"]
        reg = classify_haplotype_regime(
            win_f4=win_m["f_4gam"], n_br_int=len(br_ix),
            br_int_f4=br_m["f_4gam"], br_int_dprime=br_m["mean_dprime"],
            recomb_frac_int=0.0, ab_frac=0.0, n_internal_crossover_clusters=0,
        )
        self.assertEqual(reg["regime"], "mini_y_near_limit")
        self.assertTrue(reg["passes_mini_y_near_limit"])

    def test_yinyang_two_haplotype_block_excluded_by_pi_bg_gate(self):
        rng = np.random.default_rng(20270103)
        m = 10
        bps = np.linspace(200_000, 236_000, m, dtype=np.int64)
        # Pure 2-haplotype Yin-Yang split (50% h1, 50% h2, 0% external background)
        # Even if 2 markers are shared on a 30/70 split, a 0%-bg partition has pi_bg < 0.30
        p_bg = np.full(m, 0.002)
        h1 = np.array([1, 1, 1, 1, 1, 1, 0, 0, 0, 0], dtype=np.int8)
        h2 = np.array([1, 1, 0, 0, 0, 0, 1, 1, 1, 1], dtype=np.int8)
        draws_all, _ = _sim_diploid_to_pseudohaploid(rng, [(0.48, h1), (0.48, h2)], p_bg, 1200)
        win = [{
            "win_id": "yy_w0", "trough_id": "yy", "chrom": 21,
            "start_bp": int(bps[0]), "end_bp": int(bps[-1]), "i0": 0, "i1": m - 1,
            "span_bp": int(bps[-1] - bps[0]), "rate_native": 0.02, "rate_atlas": 0.03,
            "rate_band": "ultra_deep_lt005", "trough_class": "compact_10_80kb",
            "catalog_overlap": "novel_trough", "overlap_loci": [],
        }]
        disc = discover_trough_candidates(21, draws_all[:, :600], draws_all[:, 600:], bps, win)
        # Core markers have MAF ~0.96 -> excluded by max_maf=0.35 or pi_bg < 0.30 -> 0 branched admissions
        self.assertEqual(len(disc["branched"]), 0)

    def test_planted_nested_k2_and_null_shuffle_zero_admissions(self):
        rng = np.random.default_rng(20270104)
        m = 10
        bps = np.linspace(300_000, 345_000, m, dtype=np.int64)
        p_bg = np.full(m, 0.005)
        # Core (4 markers, total pi=0.22): 0.12 unbranched core + 0.10 nested core+D (3 derived markers)
        h_core = np.array([1, 1, 1, 1, 0, 0, 0, 0, 0, 0], dtype=np.int8)
        h_sub = np.array([1, 1, 1, 1, 1, 1, 1, 0, 0, 0], dtype=np.int8)
        draws_all, _ = _sim_diploid_to_pseudohaploid(rng, [(0.12, h_core), (0.10, h_sub)], p_bg, 2100)
        d0, d1, d2 = draws_all[:, :700], draws_all[:, 700:1400], draws_all[:, 1400:]
        win = [{
            "win_id": "nst_w0", "trough_id": "nst", "chrom": 21,
            "start_bp": int(bps[0]), "end_bp": int(bps[-1]), "i0": 0, "i1": m - 1,
            "span_bp": int(bps[-1] - bps[0]), "rate_native": 0.04, "rate_atlas": 0.05,
            "rate_band": "ultra_deep_lt005", "trough_class": "compact_10_80kb",
            "catalog_overlap": "novel_trough", "overlap_loci": [],
        }]
        disc = discover_trough_candidates(21, d0, d1, bps, win)
        self.assertEqual(len(disc["nested"]), 1)
        cand = disc["nested"][0]
        m1_col = disc["minor_is_1"][:, None]
        o2 = np.where(d2 < 0, -1, np.where(m1_col, d2, 1 - d2)).astype(np.int8)
        p_m0_tr = np.repeat(disc["maf01"][:, None], 1400, axis=1)
        p_m0_ev = np.repeat(disc["maf01"][:, None], 700, axis=1)
        strata_r2 = np.arange(700) % 16
        sites_r2 = np.array([f"c_{i}" for i in range(700)])
        ev = evaluate_nested_k2_candidate(
            disc["o01"], o2, cand["core_ix"], cand["ext_d_ix"], cand["core_st"], cand["ext_d_st"],
            p_m0_tr, p_m0_ev, disc["maf01"], strata_r2, sites_r2, n_boot=200, boot_seed="t_nst",
        )
        self.assertTrue(ev["sufficient"])
        self.assertLess(ev["max_p"], 1e-4)

        # Shuffled null check: permuting each marker independently across individuals produces 0 nominations
        sh0 = np.array([rng.permutation(d0[j]) for j in range(m)], dtype=np.int8)
        sh1 = np.array([rng.permutation(d1[j]) for j in range(m)], dtype=np.int8)
        disc_null = discover_trough_candidates(21, sh0, sh1, bps, win)
        self.assertEqual(len(disc_null["branched"]), 0)
        self.assertEqual(len(disc_null["nested"]), 0)

    def test_unlinked_ancestry_cline_null_rejected_by_m0_and_strata(self):
        rng = np.random.default_rng(20270106)
        m = 10
        bps = np.linspace(400_000, 445_000, m, dtype=np.int64)
        n_r0, n_r1, n_r2 = 700, 700, 700
        n_tot = n_r0 + n_r1 + n_r2
        pc = rng.normal(0.0, 1.0, size=n_tot)
        logits = -2.2 + 1.3 * pc[None, :]
        p_ind = 1.0 / (1.0 + np.exp(-logits))
        c1 = (rng.random((m, n_tot)) < p_ind).astype(np.int8)
        c2 = (rng.random((m, n_tot)) < p_ind).astype(np.int8)
        raw = np.where(rng.random((m, n_tot)) < 0.5, c1, c2).astype(np.int8)
        draws = np.where(rng.random((m, n_tot)) >= 0.78, -1, raw).astype(np.int8)
        d0, d1, d2 = draws[:, :n_r0], draws[:, n_r0:n_r0 + n_r1], draws[:, n_r0 + n_r1:]
        win = [{
            "win_id": "anc_w0", "trough_id": "anc", "chrom": 21,
            "start_bp": int(bps[0]), "end_bp": int(bps[-1]), "i0": 0, "i1": m - 1,
            "span_bp": int(bps[-1] - bps[0]), "rate_native": 0.03, "rate_atlas": 0.04,
            "rate_band": "ultra_deep_lt005", "trough_class": "compact_10_80kb",
            "catalog_overlap": "novel_trough", "overlap_loci": [],
        }]
        disc = discover_trough_candidates(21, d0, d1, bps, win)
        # Even if any nomination survives Roles 0+1 discovery under a steep ancestry cline,
        # Role 2 evaluation conditioning on M0 + PC strata must reject it (0 passes).
        m1_col = disc["minor_is_1"][:, None]
        o2 = np.where(d2 < 0, -1, np.where(m1_col, d2, 1 - d2)).astype(np.int8)
        p_m0_oriented = np.where(m1_col, p_ind, 1.0 - p_ind)
        p_m0_tr = p_m0_oriented[:, :n_r0 + n_r1]
        p_m0_ev = p_m0_oriented[:, n_r0 + n_r1:]
        strata_r2 = np.digitize(pc[n_r0 + n_r1:], np.quantile(pc[n_r0 + n_r1:], np.linspace(0, 1, 17)[1:-1]))
        sites_r2 = np.array([f"a_{i}" for i in range(n_r2)])
        br_passes = 0
        for cand in disc["branched"]:
            ev = evaluate_branched_family(
                disc["o01"], o2, cand["core_ix"], cand["ext_a_ix"], cand["ext_b_ix"],
                cand["core_st"], cand["ext_a_st"], cand["ext_b_st"],
                p_m0_tr, p_m0_ev, disc["maf01"], strata_r2, sites_r2, n_boot=200, boot_seed="anc_br",
            )
            if ev["sufficient"] and ev["max_p"] <= 0.04:
                br_passes += 1
        nst_passes = 0
        for cand in disc["nested"]:
            ev = evaluate_nested_k2_candidate(
                disc["o01"], o2, cand["core_ix"], cand["ext_d_ix"], cand["core_st"], cand["ext_d_st"],
                p_m0_tr, p_m0_ev, disc["maf01"], strata_r2, sites_r2, n_boot=200, boot_seed="anc_nst",
            )
            if ev["sufficient"] and ev["max_p"] <= 0.01:
                nst_passes += 1
        self.assertEqual(br_passes, 0)
        self.assertEqual(nst_passes, 0)

    def test_hwe_paralog_audit_flags_excess_het_and_clears_clean_locus(self):
        # Exact HWE sanity check
        self.assertAlmostEqual(exact_hwe_two_sided_p(25, 50, 25), 1.0, places=3)
        self.assertLess(exact_hwe_two_sided_p(0, 100, 0), 1e-20)

        rng = np.random.default_rng(20270105)
        n_per = 150
        sps = ["AFR"] * n_per + ["EAS"] * n_per + ["EUR"] * n_per + ["SAS"] * n_per
        N = len(sps)
        L = 8
        # Clean HWE locus
        gt_clean = (rng.random((L, N, 2)) < 0.20).astype(np.int8)
        res_clean = hwe_paralog_audit(gt_clean, sps)
        self.assertFalse(res_clean["paralog_hwe_flag"])
        self.assertEqual(res_clean["n_flagged_markers"], 0)

        # Paralog locus: 3 markers with strong excess heterozygosity (fixed het on 80% of EUR)
        gt_para = gt_clean.copy()
        eur_lo, eur_hi = 2 * n_per, 3 * n_per
        for j in (1, 3, 5):
            gt_para[j, eur_lo:eur_lo + 120, 0] = 0
            gt_para[j, eur_lo:eur_lo + 120, 1] = 1
            gt_para[j, eur_lo + 120:eur_hi, :] = 0
        res_para = hwe_paralog_audit(gt_para, sps)
        self.assertTrue(res_para["paralog_hwe_flag"])
        self.assertGreaterEqual(res_para["n_flagged_markers"], 3)
        self.assertLess(res_para["min_fis"], -0.40)

    def test_spacing_and_udg_audit(self):
        bps = [10_000, 10_100, 12_000, 18_000, 25_000]
        alleles = [("A", "C"), ("C", "T"), ("G", "A"), ("G", "T"), ("T", "C")]
        self.assertEqual(count_spaced_positions(bps, 500), 4)
        au = spacing_and_udg_audit(bps, alleles, living_concordant=[True, True, True, True, True])
        self.assertEqual(au["n_spaced_500bp"], 4)
        self.assertEqual(au["n_tv"], 2)
        self.assertEqual(au["n_ti"], 3)
        self.assertEqual(au["n_living_concordant"], 5)
        self.assertEqual(au["n_living_discordant"], 0)


if __name__ == "__main__":
    unittest.main()
