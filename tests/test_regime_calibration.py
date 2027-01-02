"""Planted-truth synthetic unit tests for `mini-Y` vs. `mini-X` regime calibration models."""
from __future__ import annotations

import unittest
import numpy as np

from pattern_atlas.models.regime_calibration import (
    compute_haplotype_regime_metrics,
    discover_hemizygous_branched_families,
    match_control_window,
    summarize_quantiles,
)


class RegimeCalibrationTests(unittest.TestCase):
    def test_infinite_sites_clonal_tree_has_zero_four_gamete_violations(self) -> None:
        # Strict Y-like non-recombining tree: root -> Trunk(0,1) -> Branch A(2,3,4) vs Branch B(5,6,7)
        L = 8
        H = 120
        mat = np.zeros((L, H), dtype=np.int8)
        # 40 background (all 0), 40 Branch A (0,1,2,3,4 = 1), 40 Branch B (0,1,5,6,7 = 1)
        mat[:5, 40:80] = 1
        mat[[0, 1, 5, 6, 7], 80:120] = 1
        sps = ["EUR"] * 60 + ["AFR"] * 60

        res = compute_haplotype_regime_metrics(
            mat, superpops=sps, target_sp_counts={"EUR": 30, "AFR": 30}, min_maf=0.02, min_gamete=2, seed_label="t1"
        )
        self.assertEqual(res["full"]["f_4gam"], 0.0)
        self.assertEqual(res["full"]["mean_dprime"], 1.0)
        self.assertEqual(res["full"]["n_distinct_haps"], 3)
        self.assertEqual(res["matched_n"]["n_haps"], 60)
        self.assertEqual(res["matched_n"]["f_4gam"], 0.0)

        # Now inject 10 single-crossover A<->B recombinants (sites 0..3 from A, 4..7 from B)
        rec = np.zeros((L, 10), dtype=np.int8)
        rec[[0, 1, 2, 3, 5, 6, 7], :] = 1
        mat2 = np.hstack((mat, rec))
        res2 = compute_haplotype_regime_metrics(mat2, min_maf=0.02, min_gamete=2)
        self.assertGreater(res2["full"]["f_4gam"], 0.0)
        self.assertLess(res2["full"]["mean_dprime"], 1.0)

    def test_control_window_matcher_respects_span_and_exclusions(self) -> None:
        pos = np.arange(1_000_000, 10_000_000, 20_000, dtype=np.int64)
        mafs = np.full(len(pos), 0.15, dtype=np.float64)
        # Target: 10 markers spanning 180 kb, excluding [1_000_000, 3_000_000]
        w = match_control_window(
            180_000, 10, 0.15, pos, mafs,
            exclude_intervals=[(1_000_000, 3_000_000)],
            used_intervals=[],
        )
        self.assertIsNotNone(w)
        assert w is not None
        self.assertEqual(w["n_markers"], 10)
        self.assertEqual(w["span_bp"], 180_000)
        self.assertGreater(w["start_bp"], 3_000_000)

    def test_hemizygous_chrx_discovery_recovers_planted_split_and_rejects_shuffled_null(self) -> None:
        rng = np.random.default_rng(20270102)
        M = 20
        N0, N1, N2 = 300, 300, 300
        pos = np.arange(10_000_000, 10_000_000 + M * 10_000, 10_000, dtype=np.int64)
        cm = np.linspace(10.0, 10.2, M)

        def _sim_role(n: int) -> np.ndarray:
            # Background independent 2% alleles
            arr = (rng.random((M, n)) < 0.02).astype(np.int8)
            # Planted competing family on sites 4..9: core=(4,5), A=(6,7), B=(8,9)
            # 22 Branch A males, 22 Branch B males, 6 C-only males -> core MAF ~18%, branch MAF ~9%
            arr[4:10, :50] = 0
            arr[4:6, :50] = 1
            arr[6:8, :22] = 1
            arr[8:10, 22:44] = 1
            # 5% random missingness
            arr[rng.random((M, n)) < 0.05] = -1
            return arr

        d0, d1, d2 = _sim_role(N0), _sim_role(N1), _sim_role(N2)
        res = discover_hemizygous_branched_families(d0, d1, d2, pos, cm)
        self.assertEqual(res["n_nominated"], 1)
        self.assertEqual(res["n_replicated"], 1)
        loc = res["loci"][0]
        self.assertTrue(loc["replicated_r2"])
        self.assertGreaterEqual(loc["eval_r2"]["a_only_strict"], 12)
        self.assertGreaterEqual(loc["eval_r2"]["b_only_strict"], 12)

        # Shuffled negative control: permute each marker independently across individuals
        s0 = np.stack([rng.permutation(d0[i]) for i in range(M)], axis=0)
        s1 = np.stack([rng.permutation(d1[i]) for i in range(M)], axis=0)
        s2 = np.stack([rng.permutation(d2[i]) for i in range(M)], axis=0)
        res_null = discover_hemizygous_branched_families(s0, s1, s2, pos, cm)
        self.assertEqual(res_null["n_replicated"], 0)

        q = summarize_quantiles([0.0, 0.1, 0.2, 0.3, 0.4, None])
        self.assertEqual(q["n"], 5)
        self.assertAlmostEqual(q["median"], 0.2, places=4)

    def test_superpop_subsample_and_male_female_parity(self) -> None:
        rng = np.random.default_rng(20270103)
        # 5 superpops matching 1000G-like structure; construct identical haplotype distribution in males vs females
        sp_counts = {"AFR": 20, "AMR": 12, "EAS": 16, "EUR": 18, "SAS": 14}
        male_sps = [sp for sp, c in sp_counts.items() for _ in range(c)]
        female_sps = [sp for sp, c in sp_counts.items() for _ in range(c * 2)]
        # Build a shared 12-marker haplotype pool with 4 recurring haplotypes + 2% recombination
        L = 12
        base_haps = np.array([
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0],
            [1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 0],
            [0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1],
        ], dtype=np.int8)

        def _draw_mat(n_haps: int) -> np.ndarray:
            idx = rng.integers(0, 4, size=n_haps)
            return base_haps[idx].T.copy()

        m_mat = _draw_mat(len(male_sps))
        f_mat = _draw_mat(len(female_sps))
        m_res = compute_haplotype_regime_metrics(m_mat, superpops=male_sps, target_sp_counts=sp_counts, seed_label="m")
        f_res = compute_haplotype_regime_metrics(f_mat, superpops=female_sps, target_sp_counts=sp_counts, seed_label="f")
        self.assertEqual(m_res["matched_n"]["n_haps"], sum(sp_counts.values()))
        self.assertEqual(f_res["matched_n"]["n_haps"], sum(sp_counts.values()))
        # Zero phasing error and identical pool -> identical f_4gam parity (both 0 or close)
        self.assertAlmostEqual(m_res["matched_n"]["mean_dprime"], f_res["matched_n"]["mean_dprime"], delta=0.15)


if __name__ == "__main__":
    unittest.main()
