"""Planted-truth synthetic tests for evolutionary-order rooting and closed biography models."""
from __future__ import annotations

import unittest
import numpy as np

from pattern_atlas.models.evolutionary_order import (
    classify_intermediate_haplotype,
    compound_het_pseudohaploid_baseline,
    exact_binary_runs_pvalue,
    holm_adjust,
    score_evolutionary_polarity,
    stratified_flank_decay_test,
    stratified_subclade_date_test,
    synthesize_family_closure,
)


class EvolutionaryOrderTests(unittest.TestCase):
    def test_exact_runs_test_separates_contiguous_prefix_from_interspersed(self) -> None:
        # 12 sites: 6 ones followed by 6 zeros -> 2 runs, exact p = 2 / C(12, 6) = 2 / 924
        contig = exact_binary_runs_pvalue([1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0])
        self.assertEqual(contig["n_runs"], 2)
        self.assertTrue(contig["is_prefix_or_suffix"])
        self.assertAlmostEqual(contig["p_clustered"], 2.0 / 924.0, places=5)

        # Interspersed alternating pattern -> 12 runs, p = 1.0
        intersp = exact_binary_runs_pvalue([1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0])
        self.assertEqual(intersp["n_runs"], 12)
        self.assertFalse(intersp["is_prefix_or_suffix"])
        self.assertAlmostEqual(intersp["p_clustered"], 1.0, places=6)

    def test_nested_clonal_expansion_polarity_recovered(self) -> None:
        # Planted truth: Branch A is ancestral (African-rooted, diverse, 0 private derived);
        # Branch B is a younger clonal out-of-Africa derived expansion (10 private derived, monomorphic).
        rng = np.random.default_rng(20270102)
        L = 12  # 2 shared derived trunk + 10 B-private derived
        n_a, n_b, n_bg = 60, 60, 80
        H = n_a + n_b + n_bg
        # anc_is_a: trunk (0,1) have A-favored=1 as derived (anc=0); sites 2..11 have A-favored=1 as ancestral (anc=1)
        anc_is_a = np.array([0, 0] + [1] * 10, dtype=np.int8)
        mat = np.zeros((L, H), dtype=np.int8)
        # Branch A: carries trunk=1, sites 2..11 mostly ancestral (1) with 6% internal variation
        mat[:2, :n_a] = 1
        mat[2:, :n_a] = (rng.random((10, n_a)) > 0.06).astype(np.int8)
        # Branch B: clonal monomorphic derived (trunk=1, sites 2..11 = 0 -> derived!)
        mat[:2, n_a:n_a + n_b] = 1
        mat[2:, n_a:n_a + n_b] = 0
        # Background: mostly ancestral
        mat[:2, n_a + n_b:] = 0
        mat[2:, n_a + n_b:] = 1

        ma = np.zeros(H, dtype=bool)
        ma[:n_a] = True
        mb = np.zeros(H, dtype=bool)
        mb[n_a:n_a + n_b] = True
        superpops = ["AFR"] * 20 + ["EUR"] * (n_a - 20) + ["AFR"] * 1 + ["EUR"] * (n_b - 1) + ["EUR"] * n_bg
        donor_ids = [i // 2 for i in range(H)]

        res = score_evolutionary_polarity(
            mat, anc_is_a, [False] * L, ma, mb, superpops, donor_ids, n_perm=300, seed_label="test-nested"
        )
        self.assertEqual(res["split_topology"], "nested_B_from_A")
        self.assertEqual(res["age_polarity"], "B_younger_expansion")
        self.assertEqual(res["n_priv_der_a"], 0)
        self.assertEqual(res["n_priv_der_b"], 10)
        self.assertEqual(res["n_shared_der_trunk"], 2)
        self.assertEqual(sorted(res["clocks_b_younger"]), ["african_root", "clonal_diversity", "derived_burden"])

    def test_bifurcating_sisters_and_archaic_branch(self) -> None:
        # Both branches carry 5 private derived markers; Branch A carries 3 low-AFR Neanderthal markers.
        L = 10
        n_a, n_b, n_bg = 40, 40, 40
        H = n_a + n_b + n_bg
        # Sites 0..4: A-private derived (anc_is_a=0 -> 1 is derived); sites 5..9: B-private derived (anc_is_a=1 -> 0 is derived)
        anc_is_a = np.array([0] * 5 + [1] * 5, dtype=np.int8)
        mat = np.zeros((L, H), dtype=np.int8)
        # Branch A: 1 at 0..4 (derived) and 1 at 5..9 (ancestral)
        mat[:, :n_a] = 1
        # Branch B: 0 at 0..4 (ancestral) and 0 at 5..9 (derived)
        mat[:, n_a:n_a + n_b] = 0
        # Background: ancestral everywhere (0 at 0..4, 1 at 5..9)
        mat[:5, n_a + n_b:] = 0
        mat[5:, n_a + n_b:] = 1

        ma = np.arange(H) < n_a
        mb = (np.arange(H) >= n_a) & (np.arange(H) < n_a + n_b)
        superpops = ["EUR"] * H
        donor_ids = [i // 2 for i in range(H)]
        arch_low_afr = [True, True, True, False, False, False, False, False, False, False]
        arch_lin = [1, 1, 1, 0, 0, 0, 0, 0, 0, 0]

        res = score_evolutionary_polarity(
            mat, anc_is_a, [False] * L, ma, mb, superpops, donor_ids,
            archaic_der_low_afr=arch_low_afr, archaic_lineage=arch_lin, n_perm=200, seed_label="test-bifurc",
        )
        self.assertEqual(res["split_topology"], "bifurcating_sisters")
        self.assertEqual(res["age_polarity"], "both_deep_or_symmetric")
        self.assertEqual(res["archaic_status"], "archaic_A")
        self.assertEqual(res["n_arch_der_low_afr_a"], 3)
        self.assertEqual(res["n_arch_der_low_afr_b"], 0)

    def test_intermediate_classification_four_mechanisms(self) -> None:
        # 12 markers: 0..5 A-private derived (anc_is_a=0), 6..11 B-private derived (anc_is_a=1)
        anc_is_a = np.array([0] * 6 + [1] * 6, dtype=np.int8)
        pa = list(range(6))
        pb = list(range(6, 12))
        pos = [1000 * (i + 1) for i in range(12)]

        # 1. Ancestral trunk precursor: 0 at 0..5 (ancestral), 1 at 6..11 (ancestral)
        h_anc = np.array([0] * 6 + [1] * 6, dtype=np.int8)
        r_anc = classify_intermediate_haplotype(h_anc, anc_is_a, pa, pb, [], pos)
        self.assertEqual(r_anc["classification"], "ancestral_trunk_precursor")

        # 2. Single-crossover A->B recombinant: 1 at 0..5 (A derived) and 0 at 6..11 (B derived) -> f_a = 1 left, 0 right
        h_rec = np.array([1] * 6 + [0] * 6, dtype=np.int8)
        r_rec = classify_intermediate_haplotype(h_rec, anc_is_a, pa, pb, [], pos)
        self.assertEqual(r_rec["classification"], "single_crossover_recombinant")
        self.assertEqual(r_rec["xover"]["direction"], "A_to_B")

        # 3. Spatially clipped partial A: first 3 A-private derived (1,1,1,0,0,0) + ancestral on B (1..1)
        h_clip = np.array([1, 1, 1, 0, 0, 0] + [1] * 6, dtype=np.int8)
        r_clip = classify_intermediate_haplotype(h_clip, anc_is_a, pa, pb, [], pos)
        self.assertEqual(r_clip["classification"], "spatial_partial_or_clipped_A")

        # 4. Mutational nested precursor A: alternating derived on A (1,0,1,0,1,0) + ancestral on B (1..1)
        h_mut = np.array([1, 0, 1, 0, 1, 0] + [1] * 6, dtype=np.int8)
        r_mut = classify_intermediate_haplotype(h_mut, anc_is_a, pa, pb, [], pos)
        self.assertEqual(r_mut["classification"], "mutational_nested_precursor_A")

    def test_compound_het_baseline_and_holocene_tests(self) -> None:
        ch = compound_het_pseudohaploid_baseline(
            n_complete=4000, obs_ab=4, obs_c_only=20, q_a_ref=0.08, q_b_ref=0.10, ma=2, mb=2
        )
        # 4000 * 2 * 0.08 * 0.10 * (0.5**4) = 4.0
        self.assertAlmostEqual(ch["expected_ab_from_het"], 4.0, places=3)
        self.assertTrue(ch["ab_consistent_with_het"])
        self.assertAlmostEqual(ch["c_only_excess_above_ab_het"], 16.0, places=2)

        # Planted Holocene sub-clade shift inside two strata
        dates = [-3000, -2800, -2500, -2200, -2000, -1800, 200, 400, 600, 800, 1000, 1200] * 2
        groups = [False] * 6 + [True] * 6 + [False] * 6 + [True] * 6
        strata = ["C"] * 12 + ["W"] * 12
        sc = stratified_subclade_date_test(dates, groups, strata, n_perm=500, seed_label="test-sc")
        self.assertTrue(sc["testable"])
        self.assertLess(sc["perm_p_two_sided"], 0.01)

        # Planted Holocene flanking decay (match falls from 1.0 to 0.3 as date rises)
        d_flk = np.linspace(-4000, 1500, 30)
        y_flk = np.linspace(1.0, 0.3, 30)
        st_flk = ["C"] * 15 + ["W"] * 15
        fd = stratified_flank_decay_test(d_flk, y_flk, st_flk, n_perm=500, seed_label="test-fd")
        self.assertTrue(fd["testable"])
        self.assertLess(fd["strat_spearman_rho"], -0.9)
        self.assertLess(fd["perm_p_one_sided_decay"], 0.01)

        # Null check: randomized dates should not falsely trigger decay
        rng = np.random.default_rng(12345)
        y_null = rng.random(40)
        d_null = np.linspace(-4000, 1500, 40)
        st_null = ["C"] * 20 + ["W"] * 20
        fd_null = stratified_flank_decay_test(d_null, y_null, st_null, n_perm=500, seed_label="test-fd-null")
        self.assertTrue(fd_null["testable"])
        self.assertGreater(fd_null["perm_p_one_sided_decay"], 0.05)

        # Holm adjustment
        adj = holm_adjust([0.04, 0.005, 0.02])
        self.assertAlmostEqual(adj[1], 0.015, places=6)
        self.assertAlmostEqual(adj[2], 0.04, places=6)
        self.assertAlmostEqual(adj[0], 0.04, places=6)

        # Closure synthesis sanity check
        cl = synthesize_family_closure(
            locus_id="loc_test",
            primary_def_id="br_test",
            diploid_a_certain=2,
            diploid_b_certain=2,
            diploid_a_earliest_ce=-5000.0,
            diploid_b_earliest_ce=-5500.0,
            atlas_a_complete_min_ce=-5000.0,
            atlas_b_complete_min_ce=-6000.0,
            atlas_a_attr_min_ce=-5500.0,
            atlas_b_attr_min_ce=-7000.0,
            p3_a_copies=100,
            p3_b_copies=150,
            p3_ab_copies=0,
            tax_exact_any=True,
            tax_both_exact=True,
            core_der_frac=1.0,
            polarity={"split_topology": "bifurcating_sisters", "age_polarity": "B_younger_expansion", "clocks_b_younger": ["derived_burden", "clonal_diversity"], "archaic_status": "modern_human_derived", "n_polarized": 20, "n_priv_der_a": 6, "n_priv_der_b": 8},
            intermediates=[{"classification": "ancestral_trunk_precursor"}],
            compound_het=ch,
            holocene_subclade_holm_pass=False,
            holocene_decay_holm_pass=False,
        )
        self.assertGreaterEqual(cl["n_closed_core_questions"], 5)
        self.assertFalse(cl["reserve_candidate"])

    def test_empty_branch_early_return_preserves_full_schema(self) -> None:
        mat = np.ones((4, 10), dtype=np.int8)
        anc = np.array([0, 0, 1, 1], dtype=np.int8)
        ma = np.ones(10, dtype=bool)
        mb = np.zeros(10, dtype=bool)
        res = score_evolutionary_polarity(mat, anc, [False] * 4, ma, mb, ["EUR"] * 10, [i // 2 for i in range(10)])
        self.assertEqual(res["split_topology"], "undifferentiated_or_unpolarized")
        self.assertEqual(res["priv_a_indices"], [])
        self.assertEqual(res["priv_b_indices"], [])
        self.assertEqual(len(res["p_der_a"]), 4)


if __name__ == "__main__":
    unittest.main()
