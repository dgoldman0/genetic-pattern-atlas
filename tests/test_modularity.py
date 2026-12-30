"""Unit tests for modularity, retrodiction, and identity-horizon primitives."""
from __future__ import annotations

import unittest

try:
    import numpy as np
except ImportError:  # pragma: no cover - stdlib-only check environment
    np = None


@unittest.skipIf(np is None, "NumPy required for modularity model tests")
class ModularityModelTests(unittest.TestCase):
    def test_spearman_and_auroc_exact(self):
        from pattern_atlas.models.modularity import auroc_score, spearman_corr

        x = np.array([1.0, 2.0, 2.0, 4.0, 5.0])
        y = np.array([10.0, 20.0, 25.0, 40.0, 50.0])
        rho = spearman_corr(x, y)
        self.assertIsNotNone(rho)
        self.assertGreater(rho, 0.95)
        self.assertAlmostEqual(auroc_score(np.array([0, 0, 1, 1]), np.array([0.1, 0.2, 0.8, 0.9])), 1.0)
        self.assertAlmostEqual(auroc_score(np.array([0, 1, 0, 1]), np.array([0.5, 0.5, 0.5, 0.5])), 0.5)

    def test_partial_prediction_separates_true_signal_from_distance_confound(self):
        from pattern_atlas.models.modularity import partial_prediction_summary

        rng = np.random.default_rng(12345)
        n = 300
        dist = rng.uniform(0.2, 4.0, size=n)
        # Pure distance confound: x and y both depend only on dist + independent noise
        x_null = -0.8 * dist + rng.normal(0, 0.3, size=n)
        y_null = -0.7 * dist + rng.normal(0, 0.3, size=n)
        res_null = partial_prediction_summary(x_null, y_null, dist[:, None], n_perm=199, seed=7)
        self.assertGreater(res_null["raw_spearman"], 0.65)
        self.assertLess(abs(res_null["partial_spearman"]), 0.15)
        self.assertGreater(res_null["perm_p_two_sided"], 0.10)

        # Genuine residual modularity beyond distance
        latent = rng.normal(0, 1.0, size=n)
        x_sig = -0.6 * dist + 0.7 * latent + rng.normal(0, 0.2, size=n)
        y_sig = -0.5 * dist + 0.7 * latent + rng.normal(0, 0.2, size=n)
        res_sig = partial_prediction_summary(x_sig, y_sig, dist[:, None], n_perm=199, seed=7)
        self.assertGreater(res_sig["partial_spearman"], 0.50)
        self.assertGreater(res_sig["delta_r2"], 0.10)
        self.assertLessEqual(res_sig["perm_p_one_sided_pos"], 0.01)

    def test_spectral_bipartition_and_ari_recover_planted_two_blocks(self):
        from pattern_atlas.models.modularity import (
            adjusted_rand_index,
            random_partition_contrast_test,
            spectral_bipartition,
            triangle_support,
        )

        truth = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1, 1], dtype=np.int8)
        z = np.full((10, 10), 0.10, dtype=np.float64)
        for i in range(10):
            for j in range(10):
                if i == j:
                    z[i, j] = np.nan
                elif truth[i] == truth[j]:
                    z[i, j] = 0.65
        w = np.full((10, 10), 100.0, dtype=np.float64)
        np.fill_diagonal(w, 0.0)
        pred = spectral_bipartition(z, w, min_side=2)
        self.assertIsNotNone(pred)
        self.assertAlmostEqual(adjusted_rand_index(truth, pred), 1.0)

        tri = triangle_support(z, w)
        self.assertGreater(tri[0, 1], tri[0, 5])

        ctest = random_partition_contrast_test(z, pred, w_mat=w, n_perm=199, seed=9)
        self.assertAlmostEqual(ctest["contrast"], 0.55, places=4)
        self.assertLessEqual(ctest["perm_p_one_sided"], 0.02)

    def test_best_2x2_partition_and_paired_bootstrap_asymmetry(self):
        from pattern_atlas.models.modularity import best_2x2_partition, paired_bootstrap_asymmetry

        # Pairs: (01, 02, 03, 12, 13, 23) -> plant 02|13 winning
        res = best_2x2_partition(np.array([0.1, 0.7, 0.1, 0.1, 0.6, 0.1]))
        self.assertIsNotNone(res)
        self.assertEqual(res["code"], 1)
        self.assertGreater(res["contrast"], 0.5)

        rng = np.random.default_rng(42)
        a = rng.normal(0.5, 0.1, size=80)
        b_same = a + rng.normal(0.0, 0.05, size=80)
        asym_null = paired_bootstrap_asymmetry(a, b_same, n_boot=300, n_perm=199, seed=1)
        self.assertGreater(asym_null["sign_flip_p"], 0.05)

        b_lower = a - 0.15 + rng.normal(0.0, 0.05, size=80)
        asym_sig = paired_bootstrap_asymmetry(a, b_lower, n_boot=300, n_perm=199, seed=1)
        self.assertGreater(asym_sig["diff_mean"], 0.10)
        self.assertGreater(asym_sig["ci95"][0], 0.05)
        self.assertLessEqual(asym_sig["sign_flip_p"], 0.01)

    def test_degradation_curve_core_vs_periphery_and_replacement(self):
        from pattern_atlas.models.modularity import evaluate_degradation_curve

        rng = np.random.default_rng(2026)
        n = 600
        train = np.arange(n) < 400
        strata = np.where(train, 0, 1)
        latent = rng.normal(0.0, 1.0, size=n)
        # First 4 predictors carry strong signal (core), last 4 are noise (periphery)
        x_pred = np.column_stack([
            *[0.9 * latent + rng.normal(0, 0.3, size=n) for _ in range(4)],
            *[rng.normal(0, 1.0, size=n) for _ in range(4)],
        ])
        y_tgt = np.column_stack([
            0.85 * latent + rng.normal(0, 0.4, size=n),
            0.80 * latent + rng.normal(0, 0.4, size=n),
        ])
        subs = rng.normal(0.0, 1.0, size=x_pred.shape)
        res = evaluate_degradation_curve(
            x_pred, y_tgt, train, strata,
            core_order=list(range(8)),
            fractions=(0.0, 0.25, 0.5, 0.75),
            substitute_pool=subs,
            n_random=8,
            n_controls=19,
            min_n=80,
            seed=5,
        )
        # At 50% dropout, removing periphery leaves pure core (gain rises), removing core drops gain to ~0!
        p50 = next(r for r in res["dropout"]["periphery_first"] if r["k_removed"] == 4)
        c50 = next(r for r in res["dropout"]["core_first"] if r["k_removed"] == 4)
        self.assertGreater(p50["gain"], c50["gain"] + 20.0)
        self.assertTrue(p50["exceeds_null"])
        self.assertFalse(c50["exceeds_null"])
        # At 100% replacement by independent noise, gain fails null
        r100 = res["replacement"]["random"][-1]
        self.assertEqual(r100["fraction"], 1.0)
        self.assertFalse(r100["exceeds_null"])

    def test_turnover_schedules_and_bridge_controls(self):
        from pattern_atlas.models.modularity import (
            bridge_control_groups,
            bridge_linked,
            chain_spans_horizon,
            parameterized_transitions,
            turnover_groups,
        )

        # k=2 swap on size 6 => consecutive overlap = 4/6 = 0.667
        g_turn = turnover_groups(12, 6, 2, n_periods=5)
        self.assertEqual(len(set(g_turn[0][0]) & set(g_turn[1][0])), 4)
        self.assertEqual(len(set(g_turn[0][0]) & set(g_turn[3][0])), 0)  # 100% replaced by t=3!
        ev_strict = parameterized_transitions(g_turn, min_shared_frac=0.67, min_shared=2)
        ev_half = parameterized_transitions(g_turn, min_shared_frac=0.50, min_shared=2)
        self.assertFalse(chain_spans_horizon(g_turn, ev_strict))
        self.assertTrue(chain_spans_horizon(g_turn, ev_half))

        # bridge_2 shares 2/6 = 0.333: blocked at 0.50, falsely bridged at 0.33
        g_br = bridge_control_groups(12, 6, overlap=2, n_periods=5)
        self.assertFalse(bridge_linked(parameterized_transitions(g_br, min_shared_frac=0.50)))
        self.assertTrue(bridge_linked(parameterized_transitions(g_br, min_shared_frac=0.33)))

    def test_mann_whitney_permutation(self):
        from pattern_atlas.models.modularity import mann_whitney_permutation

        rng = np.random.default_rng(11)
        a = rng.normal(1.2, 0.4, size=40)
        b = rng.normal(0.0, 0.4, size=40)
        res = mann_whitney_permutation(a, b, n_perm=199, seed=3)
        self.assertGreater(res["auc_a_gt_b"], 0.90)
        self.assertLessEqual(res["perm_p_one_sided"], 0.01)

    def test_vectorized_pair_matrices_matches_scalar_weighted(self):
        from pattern_atlas.models.correlations import pool_correlations
        from pattern_atlas.models.modularity import vectorized_pair_matrices, weighted_pair_stats

        rng = np.random.default_rng(77)
        std_h = [rng.normal(0.0, 1.0, size=(60, 6)), rng.normal(0.0, 1.0, size=(50, 6))]
        obs_h = [rng.random((60, 6)) > 0.2, rng.random((50, 6)) > 0.2]
        w_h = [rng.uniform(0.2, 2.0, size=60), rng.uniform(0.2, 2.0, size=50)]
        for wt in (None, w_h):
            zv, wv, _ = vectorized_pair_matrices(std_h, obs_h, (0, 1), weights_by_h=wt, min_n=12)
            for i in range(6):
                for j in range(i + 1, 6):
                    per = [
                        weighted_pair_stats(std_h[t][:, i], std_h[t][:, j], obs_h[t][:, i] & obs_h[t][:, j], None if wt is None else wt[t], min_n=12)
                        for t in (0, 1)
                    ]
                    ref = pool_correlations(per)
                    if ref is None:
                        self.assertEqual(wv[i, j], 0.0)
                    else:
                        self.assertAlmostEqual(zv[i, j], ref.zeta, places=10)
                        self.assertAlmostEqual(wv[i, j], ref.w, places=10)


if __name__ == "__main__":
    unittest.main()
