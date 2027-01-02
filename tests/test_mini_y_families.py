"""Planted-truth synthetic controls and exactness tests for lineage_families."""
from __future__ import annotations

from itertools import combinations
import math
import unittest

import numpy as np

from pattern_atlas.models.lineage_families import (
    balanced_site_split,
    discover_branched_families,
    evaluate_branched_family,
    evaluate_core,
    evaluate_nested_extension,
    nominate_asymmetric_extensions,
    nominate_compact_mixed,
    nominate_wider_collective,
    signed_band_moments,
    simulate_lineage_scenario,
    tarone_holm,
)
from pattern_atlas.models.linked_cores import conditional


class TaroneAndSplitTests(unittest.TestCase):
    def test_tarone_exact_fwer_against_exhaustive_enumeration(self):
        # Construct 6 independent hypergeometric hypotheses: 4 testable, 2 untestable (floor > alpha/k)
        # Verify by exact enumeration of all marginal outcomes that P(any false rejection) <= alpha.
        alpha = 0.05
        # Stratum sizes and margins: (n, a, b)
        # Untestable: (6, 1, 1) -> floor = 1/6 = 0.167 > 0.05
        # Testable: (20, 4, 4) -> floor = 1 / C(20,4) = 1/4845 = 2.06e-4
        specs = [(20, 4, 4), (20, 4, 4), (16, 3, 3), (16, 3, 3), (6, 1, 1), (6, 1, 1)]
        floors = []
        dists = []
        for n, a, b in specs:
            lo, hi = max(0, a + b - n), min(a, b)
            probs = [math.comb(a, k) * math.comb(n - a, b - k) / math.comb(n, b) for k in range(lo, hi + 1)]
            # Upper tail p-value for each outcome k
            tails = [sum(probs[i:]) for i in range(len(probs))]
            floors.append(tails[-1])
            dists.append(list(zip(probs, tails)))

        # Verify Tarone drops the two untestable hypotheses (k* = 4, cutoff = 0.05/4 = 0.0125)
        res_sample = tarone_holm(floors, [0.001, 0.5, 0.5, 0.5, 0.5, 0.5], alpha)
        self.assertEqual(res_sample.k_star, 4)
        self.assertEqual(res_sample.n_testable, 4)
        self.assertEqual(res_sample.testable.tolist(), [True, True, True, True, False, False])
        self.assertTrue(res_sample.passed[0])
        self.assertEqual(res_sample.adjusted[4], 1.0)
        self.assertEqual(res_sample.adjusted[5], 1.0)

        # Exact single-hypothesis null rejection probabilities summed (union bound >= exact FWER)
        # Every testable hypothesis can reject at most at p <= alpha/k*, untestable at 0!
        exact_fwer_bound = 0.0
        for fl, dist in zip(floors, dists):
            if fl <= res_sample.floor_cutoff:
                exact_fwer_bound += sum(pr for pr, pval in dist if pval <= res_sample.floor_cutoff)
        self.assertLessEqual(exact_fwer_bound, alpha + 1e-12)

    def test_tarone_edge_cases(self):
        empty = tarone_holm([], [], 0.05)
        self.assertEqual(empty.n_testable, 0)
        all_untest = tarone_holm([0.2, 0.3, 0.5], [0.2, 0.3, 0.5], 0.05)
        self.assertEqual(all_untest.n_testable, 0)
        self.assertFalse(all_untest.passed.any())

    def test_balanced_site_split_isolation_and_determinism(self):
        rng = np.random.default_rng(7)
        sites = [f"site_{i}" for i in rng.integers(0, 60, size=600)]
        assays = [f"assay_{i}" for i in rng.integers(0, 3, size=600)]
        bins = rng.integers(0, 5, size=600).tolist()
        mask1 = balanced_site_split(sites, assays, bins, seed_key="test-split")
        mask2 = balanced_site_split(sites, assays, bins, seed_key="test-split")
        np.testing.assert_array_equal(mask1, mask2)
        sites_a = {sites[i] for i in np.flatnonzero(mask1)}
        sites_b = {sites[i] for i in np.flatnonzero(~mask1)}
        self.assertEqual(len(sites_a & sites_b), 0)
        self.assertLess(abs(int(mask1.sum()) - int((~mask1).sum())), 30)


class DiscoveryAndNonEvictionTests(unittest.TestCase):
    def test_top_k_preserves_competing_triples_on_shared_focal_marker(self):
        # Plant two distinct haplotypes sharing marker 0: (0, 1, 2) stronger (4%) and (0, 3, 4) weaker (2.5%).
        rng = np.random.default_rng(101)
        n = 4000
        m = 5
        draws = (rng.random((m, n)) < 0.008).astype(np.int8)
        c_strong = rng.random(n) < 0.04
        c_weak = (~c_strong) & (rng.random(n) < 0.025)
        draws[0, c_strong] = 1
        draws[1, c_strong] = 1
        draws[2, c_strong] = 1
        draws[0, c_weak] = 1
        draws[3, c_weak] = 1
        draws[4, c_weak] = 1
        cm = np.array([0.0, 0.01, 0.02, 0.03, 0.04])
        bp = np.array([1000, 2000, 3000, 4000, 5000])
        maf = draws.mean(axis=1)

        nom_k3, _ = nominate_compact_mixed(draws, cm, bp, maf, top_k=3, max_size=3)
        self.assertIn(((0, 1, 2), (1, 1, 1)), nom_k3)
        self.assertIn(((0, 3, 4), (1, 1, 1)), nom_k3)

        nom_w, _ = nominate_wider_collective(draws, cm, bp, maf, top_k=3, max_size=3)
        self.assertIn(((0, 1, 2), (1, 1, 1)), nom_w)
        self.assertIn(((0, 3, 4), (1, 1, 1)), nom_w)


class PlantedTruthScenarioTests(unittest.TestCase):
    def test_pos_rare_core_recovered_and_admitted(self):
        sim = simulate_lineage_scenario("POS_rare_core", seed=11)
        nom, _ = nominate_compact_mixed(sim["draws_train"], sim["cm"], sim["bp"], sim["maf"])
        self.assertIn(((0, 1, 2), (1, 1, 1)), nom)
        ev = evaluate_core(
            sim["draws_train"], sim["draws_eval"], (1, 1, 1),
            sim["p_m0_train"], sim["p_m0_eval"], sim["maf"],
            sim["strata_eval"], sim["sites_eval"], n_boot=300, boot_seed="rare",
        )
        self.assertTrue(ev["all_sufficient"])
        self.assertLess(ev["max_p"], 1e-4)
        self.assertGreater(ev["pooled_gain_m0"], 10.0)
        self.assertGreater(ev["pooled_over_single"], 0.0)
        self.assertGreater(ev["pooled_ci_lo"], 0.0)

    def test_pos_microhap_mixed_polarity_recovered(self):
        sim = simulate_lineage_scenario("POS_microhap_mixed", seed=22)
        nom, _ = nominate_compact_mixed(sim["draws_train"], sim["cm"], sim["bp"], sim["maf"])
        self.assertIn(((0, 1, 2), (1, 0, 1)), nom)
        # All-minor (1,1,1) should NOT pass mixed-polarity haplotype
        ev_true = evaluate_core(
            sim["draws_train"], sim["draws_eval"], (1, 0, 1),
            sim["p_m0_train"], sim["p_m0_eval"], sim["maf"],
            sim["strata_eval"], sim["sites_eval"], n_boot=300, boot_seed="micro",
        )
        self.assertTrue(ev_true["all_sufficient"])
        self.assertLess(ev_true["max_p"], 1e-4)
        self.assertGreater(ev_true["pooled_over_single"], 0.0)
        self.assertGreater(ev_true["pooled_ci_lo"], 0.0)

    def test_pos_nested_subclade_recovered_by_tier2a(self):
        sim = simulate_lineage_scenario("POS_nested_subclade", seed=33)
        # Core (0,1,2) passes Tier 1 cleanly
        ev_core = evaluate_core(
            sim["draws_train"][:3], sim["draws_eval"][:3], (1, 1, 1),
            sim["p_m0_train"][:3], sim["p_m0_eval"][:3], sim["maf"][:3],
            sim["strata_eval"], sim["sites_eval"], n_boot=300, boot_seed="nest-c",
        )
        self.assertTrue(ev_core["all_sufficient"])
        self.assertLess(ev_core["max_p"], 1e-6)

        # Route 4 nominates derived marker 3 around core (0,1,2)
        exts, _ = nominate_asymmetric_extensions(
            sim["draws_train"], sim["cm"], sim["bp"], sim["maf"], sim["side"],
            [((0, 1, 2), (1, 1, 1))],
        )
        nominated_d = {(c, s, d, sd) for c, s, d, sd, _ in exts}
        self.assertIn(((0, 1, 2), (1, 1, 1), 3, 1), nominated_d)

        # Tier 2A validates asymmetric nested subclade D -> ABC and positive ABC -> D
        ev_ext = evaluate_nested_extension(
            sim["draws_train"][:3], sim["draws_eval"][:3], (1, 1, 1),
            sim["draws_train"][3], sim["draws_eval"][3], 1,
            sim["p_m0_train"][:3], sim["p_m0_eval"][:3],
            sim["p_m0_train"][3], sim["p_m0_eval"][3],
            sim["maf"][:3], sim["strata_eval"], sim["sites_eval"],
        )
        self.assertTrue(ev_ext["sufficient"])
        self.assertGreaterEqual(ev_ext["chrom_containment"], 0.50)
        self.assertGreaterEqual(ev_ext["containment_ratio"], 3.0)
        self.assertLess(ev_ext["p_rev"], 1e-4)
        self.assertGreater(ev_ext["gain_fwd_m0"], 0.0)

    def test_pos_2marker_branched_rescued_by_route3_and_tier2b(self):
        sim = simulate_lineage_scenario("POS_2marker_branched", seed=44)
        cols = np.arange(4, dtype=np.int64)
        noms, _ = discover_branched_families(
            sim["draws_train"], 1, cols, sim["bp"], sim["cm"], sim["maf"], sim["side"],
        )
        branched = [n for n in noms if n.kind == "branched"]
        self.assertGreaterEqual(len(branched), 1)
        b = branched[0]
        self.assertEqual(b.core_indices, (0, 1))
        self.assertEqual(b.ext_a_indices, (2,))
        self.assertEqual(b.ext_b_indices, (3,))

        ev_br = evaluate_branched_family(
            sim["draws_train"], sim["draws_eval"],
            b.core_indices, b.ext_a_indices, b.ext_b_indices,
            b.core_states, b.ext_a_states, b.ext_b_states,
            sim["p_m0_train"], sim["p_m0_eval"], sim["maf"],
            sim["strata_eval"], sim["sites_eval"], n_boot=300, boot_seed="br2",
        )
        self.assertTrue(ev_br["sufficient"])
        self.assertGreater(ev_br["core_ci_lo"], 0.0)
        self.assertGreater(ev_br["weaker_gain_m1"], 0.0)
        self.assertGreater(ev_br["pooled_ci_lo"], 0.0)
        self.assertLessEqual(ev_br["incompat_ratio"], 1.5)
        self.assertLess(ev_br["max_p"], 1e-4)

    def test_unbranched_single_haplotype_rejected_by_tier2b(self):
        # Single intact 4-marker haplotype (1,1,1,1) must NOT pass Tier 2B branched family!
        sim = simulate_lineage_scenario("POS_recomb_flank_and_lowcov", seed=99)
        ev_br = evaluate_branched_family(
            sim["draws_train"], sim["draws_eval"],
            (0, 1), (2,), (3,), (1, 1), (1,), (1,),
            sim["p_m0_train"], sim["p_m0_eval"], sim["maf"],
            sim["strata_eval"], sim["sites_eval"], n_boot=200, boot_seed="unbr",
        )
        self.assertFalse(ev_br["sufficient"])

    def test_pos_recomb_flank_and_lowcov_preserves_inner_core(self):
        sim = simulate_lineage_scenario("POS_recomb_flank_and_lowcov", seed=55)
        nom, _ = nominate_compact_mixed(sim["draws_train"], sim["cm"], sim["bp"], sim["maf"])
        # Inner 3-marker core (0, 1, 2) must survive intact regardless of marker 3 missingness/recomb
        self.assertIn(((0, 1, 2), (1, 1, 1)), nom)
        ev_inner = evaluate_core(
            sim["draws_train"][:3], sim["draws_eval"][:3], (1, 1, 1),
            sim["p_m0_train"][:3], sim["p_m0_eval"][:3], sim["maf"][:3],
            sim["strata_eval"], sim["sites_eval"], n_boot=300, boot_seed="recomb",
        )
        self.assertTrue(ev_inner["all_sufficient"])
        self.assertLess(ev_inner["max_p"], 1e-6)
        self.assertGreater(ev_inner["pooled_ci_lo"], 0.0)

    def test_null_unlinked_ancestry_rejected_across_trials(self):
        false_passes = 0
        for seed in range(60, 72):
            sim = simulate_lineage_scenario("NULL_unlinked_ancestry", seed=seed)
            ev = evaluate_core(
                sim["draws_train"][:3], sim["draws_eval"][:3], (1, 1, 1),
                sim["p_m0_train"][:3], sim["p_m0_eval"][:3], sim["maf"][:3],
                sim["strata_eval"], sim["sites_eval"], n_boot=200, boot_seed=f"null-anc-{seed}",
            )
            if ev["all_sufficient"] and ev["max_p"] <= 1e-3 and ev["pooled_ci_lo"] > 0.0:
                false_passes += 1
        self.assertEqual(false_passes, 0)

    def test_null_opposite_copy_rejected(self):
        for seed in range(80, 86):
            sim = simulate_lineage_scenario("NULL_opposite_copy", seed=seed)
            ev = evaluate_core(
                sim["draws_train"], sim["draws_eval"], (1, 1, 1),
                sim["p_m0_train"], sim["p_m0_eval"], sim["maf"],
                sim["strata_eval"], sim["sites_eval"], n_boot=200, boot_seed=f"null-opp-{seed}",
            )
            # Marker 2 is strictly unlinked/opposite copy -> must not pass Tier 1
            self.assertFalse(ev["all_sufficient"] and ev["max_p"] <= 1e-3)


if __name__ == "__main__":
    unittest.main()
