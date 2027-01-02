"""Planted-truth synthetic unit tests for historical biography models."""
from __future__ import annotations

import unittest
import numpy as np

from pattern_atlas.models.historical_biographies import (
    classify_haplotype_regime,
    match_ancient_to_modern_haplotypes,
    stratified_geographic_divergence_test,
    stratified_temporal_shift_test,
    summarize_epoch_trajectory,
)


class HistoricalBiographiesTests(unittest.TestCase):
    def test_regime_classifier_matches_definitions_boundaries(self) -> None:
        # Near-clonal mini-Y passes when all 4 interior criteria hold
        r_my = classify_haplotype_regime(
            win_f4=0.12, n_br_int=12, br_int_f4=0.06, br_int_dprime=0.98,
            recomb_frac_int=0.005, ab_frac=0.0, n_internal_crossover_clusters=0,
        )
        self.assertEqual(r_my["regime"], "mini_y_near_limit")
        self.assertTrue(r_my["passes_mini_y_near_limit"])

        # Just outside br_int_f4 <= 0.10 -> mini_x
        r_mx = classify_haplotype_regime(
            win_f4=0.40, n_br_int=9, br_int_f4=0.111, br_int_dprime=0.975,
            recomb_frac_int=0.002, ab_frac=0.0, n_internal_crossover_clusters=0,
        )
        self.assertEqual(r_mx["regime"], "mini_x")
        self.assertFalse(r_mx["passes_mini_y_near_limit"])

        # Broad window with tight interior sub-block -> broad_window + local_branch_island
        r_bw = classify_haplotype_regime(
            win_f4=0.879, n_br_int=12, br_int_f4=0.348, br_int_dprime=0.918,
            recomb_frac_int=0.0048, ab_frac=0.0, n_internal_crossover_clusters=0,
        )
        self.assertEqual(r_bw["regime"], "broad_window")
        self.assertTrue(r_bw["local_branch_island"])

    def test_stratified_geographic_divergence_detects_signal_and_is_null_calibrated(self) -> None:
        # Strong within-epoch geographic split: A in West, B in East within same epochs
        is_a = [True] * 25 + [False] * 5 + [True] * 5 + [False] * 25
        regs = ["West"] * 30 + ["East"] * 30
        eps = (["E1"] * 15 + ["E2"] * 15) * 2
        res = stratified_geographic_divergence_test(is_a, regs, eps, n_perm=500, seed_label="geo-sig")
        self.assertTrue(res["testable"])
        self.assertLess(res["perm_p"], 0.005)
        self.assertEqual(res["top_a_region"]["region"], "West")
        self.assertEqual(res["top_b_region"]["region"], "East")

        # Pure temporal confounding (E1 is West & mostly A, E2 is East & mostly B; zero within-epoch split!)
        is_a_conf = [True] * 20 + [False] * 10 + [True] * 10 + [False] * 20
        regs_conf = ["West", "East"] * 15 + ["West", "East"] * 15
        eps_conf = ["E1"] * 30 + ["E2"] * 30
        res_null = stratified_geographic_divergence_test(is_a_conf, regs_conf, eps_conf, n_perm=500, seed_label="geo-null")
        self.assertTrue(res_null["testable"])
        self.assertGreater(res_null["perm_p"], 0.20)

    def test_stratified_temporal_shift_detects_within_region_replacement(self) -> None:
        # Within both West and East, Branch A is ~1500 years later than Branch B
        dates = [-3500.0] * 15 + [-2000.0] * 15 + [-1800.0] * 15 + [-400.0] * 15
        is_a = [False] * 15 + [True] * 15 + [False] * 15 + [True] * 15
        regs = ["West"] * 30 + ["East"] * 30
        res = stratified_temporal_shift_test(dates, is_a, regs, n_perm=500, seed_label="ts-sig")
        self.assertTrue(res["testable"])
        self.assertLess(res["perm_p_two_sided"], 0.005)
        self.assertGreater(res["delta_ce_a_minus_b"], 1000.0)
        self.assertEqual(res["direction"], "A_later_within_region")

        # Pure regional date confounding: West is older (-3500) and mostly B; East is younger (-500) and mostly A,
        # but within each region A and B have identical dates -> must NOT fire!
        dates_c = [-3500.0] * 25 + [-500.0] * 25
        is_a_c = [False] * 20 + [True] * 5 + [False] * 5 + [True] * 20
        regs_c = ["West"] * 25 + ["East"] * 25
        res_c = stratified_temporal_shift_test(dates_c, is_a_c, regs_c, n_perm=500, seed_label="ts-conf")
        self.assertTrue(res_c["testable"])
        self.assertAlmostEqual(res_c["delta_ce_a_minus_b"], 0.0, places=4)
        self.assertGreater(res_c["perm_p_two_sided"], 0.50)

    def test_ancient_to_modern_exact_haplotype_survival_matching(self) -> None:
        L = 12
        # Living haplotypes: 30 A_intact (all 1), 30 B_intact (all 0), 10 single_crossover (first 6 = 1, last 6 = 0)
        h_a = np.ones((L, 30), dtype=np.int8)
        h_b = np.zeros((L, 30), dtype=np.int8)
        h_rec = np.zeros((L, 10), dtype=np.int8)
        h_rec[:6, :] = 1
        p3 = np.hstack((h_a, h_b, h_rec))
        p3_cls = ["A_intact"] * 30 + ["B_intact"] * 30 + ["single_crossover_recombinant"] * 10
        p3_sp = ["EUR"] * 70

        # Ancient samples:
        # 0: exact A_intact with 1 missing site (11/12 observed) at -4500 CE
        # 1: exact single_crossover_recombinant with 12/12 observed at -2200 CE
        # 2: mismatched noise haplotype (should NOT match!)
        # 3: too sparse (5/12 observed < min_obs=10, should be ineligible!)
        anc = np.full((L, 4), -1, dtype=np.int8)
        anc[:, 0] = 1
        anc[3, 0] = -1
        anc[:6, 1] = 1
        anc[6:, 1] = 0
        anc[:, 2] = 0
        anc[[0, 2, 5, 9], 2] = 1
        anc[:5, 3] = 1

        meta = [
            {"genetic_id": "ANC_A", "country": "Germany", "region": "W", "mean_ce": -4500.0},
            {"genetic_id": "ANC_REC", "country": "Hungary", "region": "C", "mean_ce": -2200.0},
            {"genetic_id": "ANC_NOISE", "country": "Poland", "region": "C", "mean_ce": -1500.0},
            {"genetic_id": "ANC_SPARSE", "country": "Italy", "region": "S", "mean_ce": -3000.0},
        ]
        res = match_ancient_to_modern_haplotypes(anc, meta, p3, p3_cls, p3_sp, min_obs=10, min_living_copies=2)
        self.assertEqual(res["n_eligible_ancient"], 3)
        self.assertEqual(res["n_matched_unique"], 2)
        self.assertIn("A_intact", res["by_class"])
        self.assertIn("single_crossover_recombinant", res["by_class"])
        self.assertEqual(res["by_class"]["A_intact"]["earliest_ce"], -4500.0)
        self.assertEqual(res["by_class"]["single_crossover_recombinant"]["earliest_ce"], -2200.0)

        traj = summarize_epoch_trajectory([-4500.0, -1000.0], [True, False], [False, True], ["W", "E"], ("old", "new"), lambda c: "old" if c < -2000 else "new")
        self.assertEqual(traj["by_epoch"]["old"]["n_a"], 1)
        self.assertEqual(traj["by_epoch"]["new"]["n_b"], 1)


if __name__ == "__main__":
    unittest.main()
