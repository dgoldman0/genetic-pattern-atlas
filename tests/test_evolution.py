"""Unit tests for pattern_atlas.models.evolution (multi-chromosome pattern evolution)."""
from __future__ import annotations

import unittest

try:
    import numpy as np
    from pattern_atlas.models import evolution as evo
    from pattern_atlas.models import recognition as rec
    HAS_NUMPY = True
except ImportError:
    HAS_NUMPY = False


@unittest.skipUnless(HAS_NUMPY, "NumPy/SciPy required for evolution model tests")
class EvolutionModelTests(unittest.TestCase):
    def test_exact_bayes_ratio_factor_and_missing_marginalization(self):
        # Verify q1^T R q2 == P(x | c1~q1, c2~q2) / P_global(x) identically against direct enumeration
        theta = np.array([
            [0.05, 0.10, 0.05, 0.10],
            [0.90, 0.85, 0.10, 0.10],
            [0.10, 0.10, 0.90, 0.85],
        ], dtype=np.float64)
        pi_glob = np.array([0.70, 0.15, 0.15], dtype=np.float64)
        mod = rec.TwoCopyModel(theta=theta, pi=pi_glob)
        obs = np.array([
            [-1, -1, -1, -1],
            [1, 1, 0, 0],
            [0, 0, 1, -1],
            [0, 0, 0, 0],
        ], dtype=np.int8)
        loc = evo.locus_obs_from_two_copy(obs, mod, locus_id="loc0", chrom=1, tier="short_ld")
        self.assertFalse(bool(loc.observed_mask[0]))
        self.assertTrue(np.allclose(loc.ratio_mat[0], 1.0))

        # Arbitrary new copy distributions q1, q2
        q1 = np.array([0.2, 0.7, 0.1], dtype=np.float64)
        q2 = np.array([0.8, 0.1, 0.1], dtype=np.float64)
        lm_glob = rec.two_copy_log_marginal(obs, mod, mod)
        lm_new = rec.two_copy_log_marginal(
            obs,
            rec.TwoCopyModel(theta=theta, pi=q1),
            rec.TwoCopyModel(theta=theta, pi=q2),
        )
        expected_ratio = np.exp(lm_new - lm_glob)
        got_ratio = np.einsum("i,nij,j->n", q1, loc.ratio_mat, q2)
        self.assertTrue(np.allclose(got_ratio, expected_ratio, atol=1e-10))

        # Binary posterior wrapper matches exact scalar Bayes factor
        p_carry = np.array([np.nan, 0.85, 0.02, 0.40], dtype=np.float64)
        pi_c = 0.08
        bloc = evo.locus_obs_from_binary_posterior(p_carry, pi_c, locus_id="lc0", chrom=2, tier="local_combination")
        gamma = 0.72
        got_b = bloc.ratio_mat[:, 0, 0] * (1.0 - gamma) + bloc.ratio_mat[:, 1, 0] * gamma
        self.assertAlmostEqual(float(got_b[0]), 1.0, places=12)
        for idx in (1, 2, 3):
            exp_b = (p_carry[idx] / pi_c) * gamma + ((1.0 - p_carry[idx]) / (1.0 - pi_c)) * (1.0 - gamma)
            self.assertAlmostEqual(float(got_b[idx]), float(exp_b), places=12)

    def test_baseline_pc_adjustment_eliminates_smooth_pc_confounding(self):
        # Generate 6 chromosomes conditionally independent given PC1 -> raw K=1 > 0, adj K=1 ~ 0
        rng = np.random.default_rng(42)
        n_d, n_r = 900, 600
        pc_d = rng.normal(0.0, 1.0, size=(n_d, 2))
        pc_r = rng.normal(0.0, 1.0, size=(n_r, 2))
        loci_d, loci_r = [], []
        for c in range(6):
            p_d = 1.0 / (1.0 + np.exp(-( -1.5 + 1.4 * pc_d[:, 0])))
            p_r = 1.0 / (1.0 + np.exp(-( -1.5 + 1.4 * pc_r[:, 0])))
            y_d = (rng.random(n_d) < p_d).astype(np.float64)
            y_r = (rng.random(n_r) < p_r).astype(np.float64)
            # Soft posteriors (0.95 / 0.02)
            pd_soft = np.where(y_d > 0.5, 0.95, 0.02)
            pr_soft = np.where(y_r > 0.5, 0.95, 0.02)
            loci_d.append(evo.locus_obs_from_binary_posterior(pd_soft, 0.22, locus_id=f"c{c}", chrom=c + 1, tier="short_ld"))
            loci_r.append(evo.locus_obs_from_binary_posterior(pr_soft, 0.22, locus_id=f"c{c}", chrom=c + 1, tier="short_ld"))
        ep = evo.EpochData(epoch=0, loci_disc=tuple(loci_d), loci_rep=tuple(loci_r), cov_disc=pc_d, cov_rep=pc_r)
        s = evo.summarize_epoch(ep, evo.TrackerThresholds())
        self.assertGreater(s.total_dll_raw_k1, 50.0)
        self.assertLess(s.total_dll_adj_k1, 5.0)
        self.assertEqual(s.k_selected, 0)

    def test_structural_isomorphism_and_jaccard_invariance(self):
        # Two disjoint 4-node cliques with identical coupling structure must yield Phi_struct ~ 1
        m1 = np.array([
            [0.0, 0.4, 0.4, 0.2],
            [0.4, 0.0, 0.4, 0.2],
            [0.4, 0.4, 0.0, 0.2],
            [0.2, 0.2, 0.2, 0.0],
        ])
        perm = [3, 1, 0, 2]
        m2 = m1[np.ix_(perm, perm)]
        self.assertAlmostEqual(evo.structural_isomorphism(m1, m2), 1.0, places=10)

        # Locus Jaccard = 1 while State Jaccard = 0 under complete allele replacement at fixed loci
        w_s1 = (np.array([0.7, 0.0]), np.array([0.6, 0.0]))
        w_s2 = (np.array([0.0, 0.7]), np.array([0.0, 0.6]))
        self.assertAlmostEqual(evo.weighted_jaccard_state(w_s1, w_s2), 0.0, places=12)
        w_l1 = np.array([0.7, 0.6])
        w_l2 = np.array([0.7, 0.6])
        self.assertAlmostEqual(evo.weighted_jaccard_locus(w_l1, w_l2), 1.0, places=12)

    def test_tier_s2_detects_sign_inversion_with_constant_marginals(self):
        rng = np.random.default_rng(7)
        epochs = []
        for t in range(5):
            # H0-H1: +0.6 contrast; H2: 0; H3-H4: -0.6 contrast (exact marginal invariance!)
            p_diag = 0.8 if t < 2 else (0.5 if t == 2 else 0.2)
            p_anti = 1.0 - p_diag
            def _make_s2(n: int) -> evo.TierS2Observation:
                cells = rng.integers(0, 4, size=n)
                c_post = np.full((n, 4), 0.01, dtype=np.float64)
                c_post[np.arange(n), cells] = 0.97
                prob_y = np.where((cells == 0) | (cells == 3), p_diag, p_anti)
                y = (rng.random(n) < prob_y).astype(np.float64)
                y_post = np.where(y > 0.5, 0.96, 0.04)
                return evo.TierS2Observation("p0", 1, 2, c_post, y_post)

            # Dummy minimal loci + zero PCs
            d_loc = (
                evo.locus_obs_from_binary_posterior(np.full(300, 0.1), 0.1, locus_id="d0", chrom=1, tier="short_ld"),
                evo.locus_obs_from_binary_posterior(np.full(300, 0.1), 0.1, locus_id="d1", chrom=2, tier="short_ld"),
            )
            r_loc = (
                evo.locus_obs_from_binary_posterior(np.full(240, 0.1), 0.1, locus_id="d0", chrom=1, tier="short_ld"),
                evo.locus_obs_from_binary_posterior(np.full(240, 0.1), 0.1, locus_id="d1", chrom=2, tier="short_ld"),
            )
            epochs.append(evo.EpochData(
                epoch=t,
                loci_disc=d_loc,
                loci_rep=r_loc,
                cov_disc=np.zeros((300, 1)),
                cov_rep=np.zeros((240, 1)),
                s2_disc=(_make_s2(300),),
                s2_rep=(_make_s2(240),),
            ))
        call = evo.classify_evolution(epochs, evo.TrackerThresholds())
        self.assertEqual(call.label, "H2")
        self.assertEqual(call.subtype, "H2b")

    def test_synthetic_h1b_h2a_h3_h4_h5a_n2a_classification(self):
        # Quick end-to-end synthetic check across core Tier S1 topologies
        def _build_epochs(mode: str, seed: int) -> list[evo.EpochData]:
            rng = np.random.default_rng(seed)
            n_c = 10
            epochs: list[evo.EpochData] = []
            for t in range(5):
                def _gen(n: int) -> tuple[tuple[evo.LocusObservation, ...], np.ndarray]:
                    cov = rng.normal(0.0, 1.0, size=(n, 2))
                    # Base independent rates
                    z = (rng.random((n, n_c)) < 0.03).astype(np.int8)
                    flanks = np.full((n, n_c, 4), 0.25, dtype=np.float64)
                    bg_fl = rng.integers(0, 4, size=(n, n_c))
                    for c in range(n_c):
                        flanks[np.arange(n), c, :] = 0.03
                        flanks[np.arange(n), c, bg_fl[:, c]] = 0.91

                    if mode == "H1b_loc":
                        active = [t, t + 1, t + 2, t + 3]
                        car = rng.random(n) < 0.12
                        for c in active:
                            z[car, c] = (rng.random(int(car.sum())) < 0.80).astype(np.int8)
                    elif mode == "H2a":
                        if t < 2:
                            car = rng.random(n) < 0.14
                            for c in (0, 1, 2, 3):
                                z[car, c] = (rng.random(int(car.sum())) < 0.80).astype(np.int8)
                        else:
                            u = rng.random(n)
                            c1 = u < 0.09
                            c2 = (u >= 0.09) & (u < 0.18)
                            for c in (0, 1, 4, 5):
                                z[c1, c] = (rng.random(int(c1.sum())) < 0.82).astype(np.int8)
                            for c in (0, 1, 6, 7):
                                z[c2, c] = (rng.random(int(c2.sum())) < 0.82).astype(np.int8)
                    elif mode == "H3":
                        if t < 2:
                            u = rng.random(n)
                            c1 = u < 0.10
                            c2 = (u >= 0.10) & (u < 0.20)
                            for c in (0, 1, 2):
                                z[c1, c] = (rng.random(int(c1.sum())) < 0.82).astype(np.int8)
                            for c in (3, 4, 5):
                                z[c2, c] = (rng.random(int(c2.sum())) < 0.82).astype(np.int8)
                        else:
                            car = rng.random(n) < 0.12
                            for c in (0, 1, 2, 3, 4, 5):
                                z[car, c] = (rng.random(int(car.sum())) < 0.80).astype(np.int8)
                    elif mode == "H4":
                        if t in (0, 3, 4):
                            car = rng.random(n) < 0.12
                            for c in (0, 1, 2, 3):
                                z[car, c] = (rng.random(int(car.sum())) < 0.80).astype(np.int8)
                        else:
                            # Decoupled yet circulating at >= 0.09
                            for c in (0, 1, 2, 3):
                                z[:, c] = (rng.random(n) < 0.10).astype(np.int8)
                    elif mode == "H5a":
                        if t in (0, 1):
                            car = rng.random(n) < 0.12
                            for c in (0, 1, 2, 3):
                                z[car, c] = (rng.random(int(car.sum())) < 0.80).astype(np.int8)
                        elif t in (3, 4):
                            car = rng.random(n) < 0.12
                            for c in (4, 5, 6, 7):
                                z[car, c] = (rng.random(int(car.sum())) < 0.80).astype(np.int8)
                    elif mode == "N2a":
                        if t in (0, 3, 4):
                            car = rng.random(n) < 0.12
                            for c in (0, 1, 2, 3):
                                z[car, c] = (rng.random(int(car.sum())) < 0.80).astype(np.int8)
                        else:
                            # Absent in sampled H1-H2
                            for c in (0, 1, 2, 3):
                                z[:, c] = (rng.random(n) < 0.002).astype(np.int8)

                    locs = []
                    for c in range(n_c):
                        p = np.where(z[:, c] == 1, 0.94, 0.02)
                        locs.append(evo.locus_obs_from_binary_posterior(
                            p, 0.08, locus_id=f"c{c}", chrom=c + 1, tier="rare_pair",
                            flank_post=flanks[:, c, :] if mode != "N2a" else None,
                        ))
                    return tuple(locs), cov

                ld, cd = _gen(800)
                lr, cr = _gen(500)
                epochs.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr, cov_disc=cd, cov_rep=cr))
            return epochs

        th = evo.TrackerThresholds()
        c_h1b = evo.classify_evolution(_build_epochs("H1b_loc", 11), th, seed_token="h1b")
        self.assertEqual(c_h1b.label, "H1")
        self.assertEqual(c_h1b.subtype, "H1b_loc")
        self.assertLess(c_h1b.endpoint_j_locus, 0.1)
        # AnchoredCore baseline must miss H1b_loc
        c_h1b_anc = evo.classify_evolution(_build_epochs("H1b_loc", 11), th, anchored_core_only=True)
        self.assertNotEqual(c_h1b_anc.label, "H1")

        c_h2a = evo.classify_evolution(_build_epochs("H2a", 12), th, seed_token="h2a")
        self.assertEqual(c_h2a.label, "H2")
        self.assertEqual(c_h2a.subtype, "H2a")

        c_h3 = evo.classify_evolution(_build_epochs("H3", 13), th, seed_token="h3")
        self.assertEqual(c_h3.label, "H3")

        c_h4 = evo.classify_evolution(_build_epochs("H4", 14), th, seed_token="h4")
        self.assertEqual(c_h4.label, "H4")

        c_h5a = evo.classify_evolution(_build_epochs("H5a", 15), th, seed_token="h5a")
        self.assertEqual(c_h5a.label, "H5")
        self.assertEqual(c_h5a.subtype, "H5a")

        c_n2a = evo.classify_evolution(_build_epochs("N2a", 16), th, seed_token="n2a")
        self.assertEqual(c_n2a.label, "ABSTAIN")
        self.assertEqual(c_n2a.subtype, "ABSTAIN_GAP")

    def test_allele_turnover_h1b_all_and_cis_flank_h5b_vs_n2b(self):
        # 1. H1b-all: fixed 4 chromosomes, each has 2 non-bg states (S=3); one locus flips s=1 -> s=2 per epoch
        rng = np.random.default_rng(101)
        theta3 = np.array([
            [0.05, 0.05, 0.05, 0.05, 0.05, 0.05],
            [0.92, 0.92, 0.92, 0.05, 0.05, 0.05],
            [0.05, 0.05, 0.05, 0.92, 0.92, 0.92],
        ], dtype=np.float64)
        mod3 = rec.TwoCopyModel(theta=theta3, pi=np.array([0.84, 0.08, 0.08]))
        epochs_all = []
        for t in range(5):
            # Active state at locus c in {0,1,2,3}: state 2 if c < t else state 1 (so t=0 is [1,1,1,1], t=4 is [2,2,2,2]!)
            def _gen_all(n: int):
                cov = rng.normal(0.0, 1.0, size=(n, 2))
                car = rng.random(n) < 0.14
                locs = []
                for c in range(8):
                    c1 = rng.choice(3, size=n, p=[0.90, 0.05, 0.05])
                    c2 = rng.choice(3, size=n, p=[0.90, 0.05, 0.05])
                    if c < 4:
                        st = 2 if c < t else 1
                        hit = car & (rng.random(n) < 0.82)
                        c1[hit] = st
                    # Generate complete pseudohaploid draws
                    p_draw = 0.5 * (mod3.mu()[c1] + mod3.mu()[c2])
                    obs = (rng.random((n, 6)) < p_draw).astype(np.int8)
                    locs.append(evo.locus_obs_from_two_copy(obs, mod3, locus_id=f"c{c}", chrom=c + 1, tier="short_ld"))
                return tuple(locs), cov
            ld, cd = _gen_all(700)
            lr, cr = _gen_all(450)
            epochs_all.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr, cov_disc=cd, cov_rep=cr))
        c_all = evo.classify_evolution(epochs_all, evo.TrackerThresholds(), seed_token="h1b_all")
        self.assertEqual(c_all.label, "H1")
        self.assertEqual(c_all.subtype, "H1b_all")
        self.assertGreater(c_all.endpoint_j_locus, 0.7)
        self.assertLess(c_all.endpoint_j_state, 0.1)

        # 2. H5b (orthogonal cis flanks across gap) vs N2b (preserved decayed cis flanks across gap)
        def _build_flank_gap(orthogonal: bool, seed: int):
            r = np.random.default_rng(seed)
            eps = []
            for t in range(5):
                def _gen_g(n: int):
                    cov = r.normal(0.0, 1.0, size=(n, 2))
                    z = (r.random((n, 8)) < 0.004).astype(np.int8)
                    flanks = np.full((n, 8, 4), 0.03, dtype=np.float64)
                    bg = r.integers(0, 4, size=(n, 8))
                    for c in range(8):
                        flanks[np.arange(n), c, bg[:, c]] = 0.91
                    if t in (0, 3, 4):
                        car = r.random(n) < 0.12
                        for c in range(4):
                            hit = car & (r.random(n) < 0.82)
                            z[hit, c] = 1
                            if t == 0:
                                flanks[hit, c, :] = 0.02
                                flanks[hit, c, 0] = 0.94
                            else:
                                if orthogonal:
                                    # Independent recurrent origin on orthogonal flank 2
                                    flanks[hit, c, :] = 0.02
                                    flanks[hit, c, 2] = 0.94
                                else:
                                    # Preserved decayed flank 0 (70% intact)
                                    keep = hit & (r.random(n) < 0.70)
                                    flanks[keep, c, :] = 0.02
                                    flanks[keep, c, 0] = 0.94
                    locs = [
                        evo.locus_obs_from_binary_posterior(
                            np.where(z[:, c] == 1, 0.94, 0.01), 0.05,
                            locus_id=f"c{c}", chrom=c + 1, tier="rare_pair",
                            flank_post=flanks[:, c, :], flank_cm=0.3,
                        )
                        for c in range(8)
                    ]
                    return tuple(locs), cov
                ld, cd = _gen_g(700)
                lr, cr = _gen_g(450)
                eps.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr, cov_disc=cd, cov_rep=cr))
            return eps

        c_h5b = evo.classify_evolution(_build_flank_gap(True, 201), evo.TrackerThresholds())
        self.assertEqual(c_h5b.label, "H5")
        self.assertEqual(c_h5b.subtype, "H5b")
        c_n2b = evo.classify_evolution(_build_flank_gap(False, 202), evo.TrackerThresholds())
        self.assertEqual(c_n2b.label, "H1")
        self.assertEqual(c_n2b.subtype, "H1_flank")


if __name__ == "__main__":
    unittest.main()
