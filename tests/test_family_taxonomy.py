"""Planted-truth unit tests for pattern-family unification and phased-haplotype anatomy."""
from __future__ import annotations

import unittest

import numpy as np

from pattern_atlas.models.family_taxonomy import (
    classify_core_in_branch_family,
    score_phased_densified_locus,
    summarize_locus_unification,
)


class FamilyTaxonomyTests(unittest.TestCase):
    def test_exact_allele_level_unification_separates_branches_and_composites(self):
        bdef = {
            "id": "br_test",
            "core_map": {10: 1, 20: 1},
            "ext_a_map": {30: 1, 40: 0},
            "ext_b_map": {50: 1, 60: 1},
        }
        cores = [
            {"id": "c_branch_a", "chrom": 1, "start_bp": 10, "end_bp": 40, "allele_map": {10: 1, 30: 1, 40: 0}},
            {"id": "c_branch_b", "chrom": 1, "start_bp": 20, "end_bp": 60, "allele_map": {20: 1, 50: 1, 60: 1}},
            {"id": "c_core_only", "chrom": 1, "start_bp": 10, "end_bp": 20, "allele_map": {10: 1, 20: 1}},
            {"id": "c_composite", "chrom": 1, "start_bp": 30, "end_bp": 50, "allele_map": {10: 1, 30: 1, 50: 1}},
            # Same positions as Branch A, but OPPOSITE core allele -> must NOT match Branch A
            {"id": "c_conflict", "chrom": 1, "start_bp": 10, "end_bp": 40, "allele_map": {10: 0, 30: 1, 40: 0}},
        ]
        c_conf = classify_core_in_branch_family(cores[4]["allele_map"], bdef["core_map"], bdef["ext_a_map"], bdef["ext_b_map"])
        self.assertEqual(c_conf["relation"], "core_conflict")

        summ = summarize_locus_unification([bdef], cores)
        self.assertTrue(summ["any_both_branches_exact"])
        self.assertTrue(summ["any_both_share_core"])
        self.assertTrue(summ["any_all_ext_covered_exact"])
        bd = summ["best_def"]
        self.assertEqual(bd["exact_a_ids"], ["c_branch_a"])
        self.assertEqual(bd["exact_b_ids"], ["c_branch_b"])
        self.assertEqual(bd["core_ids"], ["c_core_only"])
        self.assertEqual(bd["composite_ab_ids"], ["c_composite"])

    def test_phased_densified_locus_separates_branches_recombinants_and_third_branch(self):
        # 12 ordered markers (3 left flank, 6 interior, 3 right flank); 200 phased haplotypes:
        # 70 pure Branch A (all 1), 60 pure Branch B (all 0),
        # 20 A->B recombinants switching between marker 5 and 6,
        # 50 conserved third/ancestral branch (alternating 101010101010).
        L = 12
        pos = [1000 + 100 * i for i in range(L)]
        is_flank = [i < 3 or i >= 9 for i in range(L)]
        is_tv = [i % 3 == 0 for i in range(L)]

        hap_a = np.ones((L, 70), dtype=np.int8)
        hap_b = np.zeros((L, 60), dtype=np.int8)
        hap_rec = np.zeros((L, 20), dtype=np.int8)
        hap_rec[:6, :] = 1
        hap_third = np.tile(np.array([1, 0] * 6, dtype=np.int8)[:, None], (1, 50))
        mat = np.concatenate([hap_a, hap_b, hap_rec, hap_third], axis=1)
        sps = ["EUR"] * 100 + ["AFR"] * 100

        res = score_phased_densified_locus(
            mat, pos, is_flank, is_tv, superpops=sps, n_sign_flips=200, seed_label="unit-test-phased",
        )
        self.assertEqual(res["branch_a_intact"], 70)
        self.assertEqual(res["branch_b_intact"], 60)
        self.assertTrue(res["both_branches_intact"])
        self.assertEqual(res["recombinant_ab"], 20)
        self.assertEqual(res["intermediate_other"], 50)
        self.assertEqual(res["max_conserved_other_copies"], 50)
        self.assertEqual(res["top_recomb_breakpoints"][0]["left_bp"], pos[5])
        self.assertEqual(res["top_recomb_breakpoints"][0]["right_bp"], pos[6])
        self.assertEqual(res["top_recomb_breakpoints"][0]["copies"], 20)
        self.assertGreater(res["mean_signed_r"], 0.40)
        self.assertGreater(res["int_flank_mean_r"], 0.30)
        self.assertLess(res["sign_flip_p"], 0.01)

    def test_random_unlinked_markers_fail_sign_flip_and_intact_separation(self):
        rng = np.random.default_rng(1234)
        L, H = 20, 400
        mat = (rng.random((L, H)) < 0.5).astype(np.int8)
        res = score_phased_densified_locus(
            mat, list(range(L)), [False] * L, [True] * L, n_sign_flips=200, seed_label="unit-test-null",
        )
        self.assertEqual(res["branch_a_intact"], 0)
        self.assertEqual(res["branch_b_intact"], 0)
        self.assertLess(abs(res["mean_signed_r"]), 0.05)
        self.assertGreater(res["sign_flip_p"], 0.05)


if __name__ == "__main__":
    unittest.main()
