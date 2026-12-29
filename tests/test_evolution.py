"""Unit tests for pattern_atlas.models.evolution (multi-chromosome pattern evolution)."""
from __future__ import annotations

import unittest

try:
    import numpy as np
    from pattern_atlas.models import correlations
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

    def test_cross_epoch_pairwise_patch_rescues_h2a_and_h3_without_k2_em(self):
        # Force single-epoch K=2 EM completely off (theta_k2 = 1e6) and verify cross-epoch
        # pairwise coupling rescues weak/sparse H2a (Branching) and H3 (Fusion) without hurting H1b/N1
        th_no_k2 = evo.TrackerThresholds(theta_adj=4.0, theta_k2=1e6)

        def _make_sparse(mode: str, seed: int) -> list[evo.EpochData]:
            rng = np.random.default_rng(seed)
            n_c = 10
            eps = []
            for t in range(5):
                def _g(n: int):
                    cov = rng.normal(0.0, 1.0, size=(n, 2))
                    z = (rng.random((n, n_c)) < 0.03).astype(np.int8)
                    if mode == "H3":
                        if t < 2:
                            u = rng.random(n)
                            c1 = u < 0.08
                            c2 = (u >= 0.08) & (u < 0.16)
                            for c in (0, 1):
                                z[c1, c] = (rng.random(int(c1.sum())) < 0.72).astype(np.int8)
                            for c in (2, 3):
                                z[c2, c] = (rng.random(int(c2.sum())) < 0.72).astype(np.int8)
                        else:
                            car = rng.random(n) < 0.10
                            for c in (0, 1, 2, 3):
                                z[car, c] = (rng.random(int(car.sum())) < 0.72).astype(np.int8)
                    elif mode == "H2a":
                        if t < 2:
                            car = rng.random(n) < 0.12
                            for c in (0, 1, 2, 3):
                                z[car, c] = (rng.random(int(car.sum())) < 0.75).astype(np.int8)
                        else:
                            u = rng.random(n)
                            c1 = u < 0.09
                            c2 = (u >= 0.09) & (u < 0.18)
                            for c in (0, 1, 4, 5):
                                z[c1, c] = (rng.random(int(c1.sum())) < 0.78).astype(np.int8)
                            for c in (0, 1, 6, 7):
                                z[c2, c] = (rng.random(int(c2.sum())) < 0.78).astype(np.int8)
                    elif mode == "H1b_loc":
                        car = rng.random(n) < 0.10
                        for c in (t, t + 1, t + 2, t + 3):
                            z[car, c] = (rng.random(int(car.sum())) < 0.75).astype(np.int8)
                    locs = []
                    for c in range(n_c):
                        # Simulate ~40% missingness and soft partial posteriors
                        p = np.where(z[:, c] == 1, 0.78, 0.03)
                        p[rng.random(n) < 0.40] = np.nan
                        locs.append(evo.locus_obs_from_binary_posterior(
                            p, 0.08, locus_id=f"c{c}", chrom=c + 1, tier="rare_pair",
                        ))
                    return tuple(locs), cov
                ld, cd = _g(1200)
                lr, cr = _g(700)
                eps.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr, cov_disc=cd, cov_rep=cr))
            return eps

        c_h3 = evo.classify_evolution(_make_sparse("H3", 301), th_no_k2, seed_token="p_h3")
        self.assertEqual(c_h3.label, "H3")
        self.assertTrue(all(k <= 1 for k in c_h3.epoch_k))
        self.assertTrue(c_h3.diagnostics.get("fuse", {}).get("pair_fusion", False))

        c_h2 = evo.classify_evolution(_make_sparse("H2a", 302), th_no_k2, seed_token="p_h2")
        self.assertEqual(c_h2.label, "H2")
        self.assertTrue(all(k <= 1 for k in c_h2.epoch_k))
        self.assertTrue(c_h2.diagnostics.get("branch", {}).get("pair_branching", False))

        c_h1 = evo.classify_evolution(_make_sparse("H1b_loc", 303), th_no_k2, seed_token="p_h1")
        self.assertEqual(c_h1.label, "H1")
        self.assertEqual(c_h1.subtype, "H1b_loc")

    def test_vectorized_exact_mask_pair_corr_matches_scalar_and_cache(self):
        rng = np.random.default_rng(401)
        n, u = 320, 14
        raw = rng.normal(0.0, 1.0, size=(n, u))
        # Inject correlated pairs + heterogeneous missingness including zero-overlap pair (0, 1)
        raw[:, 2] = 0.6 * raw[:, 0] + rng.normal(0.0, 0.8, size=n)
        raw[:, 5] = -0.5 * raw[:, 3] + rng.normal(0.0, 0.9, size=n)
        obs = rng.random((n, u)) > rng.uniform(0.25, 0.65, size=(1, u))
        obs[:160, 0] = True
        obs[160:, 0] = False
        obs[:160, 1] = False
        obs[160:, 1] = True  # exact zero joint observation between 0 and 1
        chroms = np.array([1, 2, 3, 4, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13], dtype=np.int64)

        std_r = correlations.standardize_residuals(raw, obs)
        zeta_m, w_m, z_m = correlations.epoch_pair_correlations(std_r, obs, chroms)
        for i in range(u):
            for j in range(u):
                if i == j or chroms[i] == chroms[j]:
                    self.assertEqual(zeta_m[i, j], 0.0)
                    self.assertEqual(w_m[i, j], 0.0)
                    self.assertEqual(z_m[i, j], 0.0)
                    continue
                cs = correlations.correlation_stats(std_r[:, i], std_r[:, j], obs[:, i] & obs[:, j])
                if cs is None:
                    self.assertEqual(w_m[i, j], 0.0)
                    self.assertEqual(z_m[i, j], 0.0)
                else:
                    self.assertAlmostEqual(zeta_m[i, j], cs.zeta, places=12)
                    self.assertAlmostEqual(w_m[i, j], cs.w, places=12)
                    self.assertAlmostEqual(z_m[i, j], cs.z, places=12)
        # Zero-overlap pair (0, 1) must have weight 0 (unobserved, not treated as powered r=0)
        self.assertEqual(w_m[0, 1], 0.0)

    def test_negative_controls_never_invent_fusion_or_branching(self):
        # Verify all 4 negative controls cannot trigger false Fusion (H3) or Branching (H2):
        # 1) Static two branches across all 5 epochs with growing late N (300 -> 1024)
        # 2a) Constant 4-locus association with small early N (32) vs large late N (1024)
        # 2b) Constant 4-locus association with powered early N (96, W>80) vs large late N (1500)
        # 3) Continuous 4-locus pattern with zero early joint observation across halves ({0,1} vs {2,3})
        # 4) Constant 4-locus association with uneven early (55%) vs late (0%) SNP missingness
        th_std = evo.TrackerThresholds(theta_adj=4.0, theta_k2=3.0)
        th_no_k2 = evo.TrackerThresholds(theta_adj=4.0, theta_k2=1e6)

        def _make_const_epochs(
            *,
            n_early: int,
            n_late: int,
            miss_early: float,
            miss_late: float,
            disjoint_early_halves: bool = False,
            static_two_branches: bool = False,
            seed: int = 500,
        ) -> list[evo.EpochData]:
            rng = np.random.default_rng(seed)
            n_c = 10
            eps = []
            for t in range(5):
                n_d = n_early if t < 2 else n_late
                n_r = n_early if t < 2 else n_late
                miss = miss_early if t < 2 else miss_late

                def _g(n: int):
                    cov = rng.normal(0.0, 1.0, size=(n, 2))
                    z = (rng.random((n, n_c)) < 0.025).astype(np.int8)
                    if static_two_branches:
                        u = rng.random(n)
                        c1 = u < 0.10
                        c2 = (u >= 0.10) & (u < 0.20)
                        for c in (0, 1, 4, 5):
                            z[c1, c] = (rng.random(int(c1.sum())) < 0.78).astype(np.int8)
                        for c in (0, 1, 6, 7):
                            z[c2, c] = (rng.random(int(c2.sum())) < 0.78).astype(np.int8)
                    else:
                        car = rng.random(n) < 0.12
                        for c in (0, 1, 2, 3):
                            z[car, c] = (rng.random(int(car.sum())) < 0.76).astype(np.int8)
                    locs = []
                    half = n // 2
                    for c in range(n_c):
                        p = np.where(z[:, c] == 1, 0.80, 0.025)
                        if miss > 0.0:
                            p[rng.random(n) < miss] = np.nan
                        if disjoint_early_halves and t < 2:
                            if c in (0, 1):
                                p[half:] = np.nan
                            elif c in (2, 3):
                                p[:half] = np.nan
                        locs.append(evo.locus_obs_from_binary_posterior(
                            p, 0.08, locus_id=f"c{c}", chrom=c + 1, tier="rare_pair",
                        ))
                    return tuple(locs), cov

                ld, cd = _g(n_d)
                lr, cr = _g(n_r)
                eps.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr, cov_disc=cd, cov_rep=cr))
            return eps

        # Control 1: Static two branches across all 5 epochs with 3x sample growth
        eps_static_br = _make_const_epochs(
            n_early=320, n_late=1024, miss_early=0.25, miss_late=0.25,
            static_two_branches=True, seed=501,
        )
        for th_cur in (th_std, th_no_k2):
            c1 = evo.classify_evolution(eps_static_br, th_cur, seed_token="neg1")
            self.assertNotEqual(c1.label, "H2", f"Static two branches falsely called H2: {c1}")
            self.assertNotEqual(c1.label, "H3", f"Static two branches falsely called H3: {c1}")

        # Control 2a: Constant association with N_early=32 vs N_late=1024
        eps_small_early = _make_const_epochs(
            n_early=32, n_late=1024, miss_early=0.0, miss_late=0.0, seed=502,
        )
        for th_cur in (th_std, th_no_k2):
            c2a = evo.classify_evolution(eps_small_early, th_cur, seed_token="neg2a")
            self.assertNotEqual(c2a.label, "H3", f"Low-N early constant falsely called H3: {c2a}")
            self.assertNotEqual(c2a.label, "H2", f"Low-N early constant falsely called H2: {c2a}")

        # Control 2b: Constant association with powered N_early=96 (W>80) vs N_late=1500
        eps_asym_n = _make_const_epochs(
            n_early=96, n_late=1500, miss_early=0.0, miss_late=0.0, seed=503,
        )
        for th_cur in (th_std, th_no_k2):
            c2b = evo.classify_evolution(eps_asym_n, th_cur, seed_token="neg2b")
            self.assertNotEqual(c2b.label, "H3", f"Asymmetric-N constant falsely called H3: {c2b}")
            self.assertNotEqual(c2b.label, "H2", f"Asymmetric-N constant falsely called H2: {c2b}")

        # Control 3: Continuous pattern whose halves {0,1} and {2,3} are never jointly observed in H0-H1
        eps_disjoint_obs = _make_const_epochs(
            n_early=800, n_late=800, miss_early=0.0, miss_late=0.0,
            disjoint_early_halves=True, seed=504,
        )
        for th_cur in (th_std, th_no_k2):
            c3 = evo.classify_evolution(eps_disjoint_obs, th_cur, seed_token="neg3")
            self.assertNotEqual(c3.label, "H3", f"Unobserved early overlap falsely called H3: {c3}")
            self.assertNotEqual(c3.label, "H2", f"Unobserved early overlap falsely called H2: {c3}")

        # Control 4: Constant association under uneven early (55%) vs late (0%) missingness
        eps_uneven_miss = _make_const_epochs(
            n_early=600, n_late=600, miss_early=0.55, miss_late=0.0, seed=505,
        )
        for th_cur in (th_std, th_no_k2):
            c4 = evo.classify_evolution(eps_uneven_miss, th_cur, seed_token="neg4")
            self.assertNotEqual(c4.label, "H3", f"Uneven-missingness constant falsely called H3: {c4}")
            self.assertNotEqual(c4.label, "H2", f"Uneven-missingness constant falsely called H2: {c4}")

        # Also verify prepare_cross_epoch_cache reproduces uncached classification identically
        sums_c = [evo.summarize_epoch(ep, th_std) for ep in eps_uneven_miss]
        cache_c = evo.prepare_cross_epoch_cache(sums_c)
        a = evo.classify_evolution(eps_uneven_miss, th_std, precomputed_summaries=sums_c, seed_token="eq")
        b = evo.classify_evolution(
            eps_uneven_miss, th_std, precomputed_summaries=sums_c, cross_epoch_cache=cache_c, seed_token="eq"
        )
        self.assertEqual(a.label, b.label)
        self.assertEqual(a.subtype, b.subtype)
        self.assertEqual(a.scores, b.scores)
        self.assertEqual(a.diagnostics, b.diagnostics)

    def test_zero_carrier_depth_shrinkage_produces_zero_pair_corr(self):
        # Two 0-carrier rare loci whose tiny residuals (~0.001..0.009) correlate purely
        # through genome-wide sequencing depth must stay 0.0 after standardizing residuals
        rng = np.random.default_rng(601)
        n = 800
        depth = rng.uniform(0.1, 1.0, size=n)
        # Non-carrier prior shrinkage proportional to 0.5^(4 * depth)
        p_a = 0.012 * (0.5 ** (4.0 * depth)) + rng.normal(0.0, 2e-4, size=n)
        p_b = 0.012 * (0.5 ** (4.0 * depth)) + rng.normal(0.0, 2e-4, size=n)
        resid = np.column_stack([p_a - p_a.mean(), p_b - p_b.mean()])
        obs = np.ones((n, 2), dtype=bool)
        chroms = np.array([1, 2], dtype=np.int64)
        std_r = correlations.standardize_residuals(resid, obs)
        self.assertTrue(np.all(std_r == 0.0))
        zeta_m, w_m, z_m = correlations.epoch_pair_correlations(std_r, obs, chroms)
        self.assertEqual(float(z_m[0, 1]), 0.0)
        self.assertEqual(float(w_m[0, 1]), 0.0)

    def test_evidential_plausible_histories_and_four_epistemic_states(self):
        # 1. Verify legacy static table competitor shifts remain intact for baseline comparison
        env_m4, post_m4 = evo.calibrate_plausible_histories("H1", breadth_l=4, tier_mix="Mixed")
        env_r4, post_r4 = evo.calibrate_plausible_histories("H1", breadth_l=4, tier_mix="Rare")
        env_m6, post_m6 = evo.calibrate_plausible_histories("H1", breadth_l=6, tier_mix="Mixed")
        self.assertEqual((env_m4, env_r4, env_m6), ("Mixed_L4", "Rare_L4", "Mixed_L6"))
        self.assertGreater(post_m4["H3"], post_m4["H2"])
        self.assertGreater(post_r4["H2"], post_r4["H3"])
        self.assertGreater(post_m6["H1"], post_m4["H1"])

        # 2. Verify decoupled Axis 1 (Existence) and Axis 2 (History) across H1a, H3, single-epoch pulse, and empty null
        self.assertIsNotNone(evo.DEFAULT_EVIDENCE_CALIBRATOR)
        rng = np.random.default_rng(602)
        n_c = 8

        def _mk(active_mode: str):
            eps = []
            for t in range(5):
                def _g(n: int):
                    cov = rng.normal(0.0, 1.0, size=(n, 2))
                    z = (rng.random((n, n_c)) < 0.015).astype(np.int8)
                    if active_mode == "H1a":
                        car = rng.random(n) < 0.14
                        for c in range(6):
                            z[car, c] = (rng.random(int(car.sum())) < 0.85).astype(np.int8)
                    elif active_mode == "H3":
                        if t < 2:
                            u = rng.random(n)
                            c1 = u < 0.10
                            c2 = (u >= 0.10) & (u < 0.20)
                            for c in (0, 1):
                                z[c1, c] = (rng.random(int(c1.sum())) < 0.82).astype(np.int8)
                            for c in (2, 3):
                                z[c2, c] = (rng.random(int(c2.sum())) < 0.82).astype(np.int8)
                        else:
                            car = rng.random(n) < 0.12
                            for c in (0, 1, 2, 3):
                                z[car, c] = (rng.random(int(car.sum())) < 0.82).astype(np.int8)
                    elif active_mode == "SINGLE_EPOCH_H3":
                        if t == 3:
                            car = rng.random(n) < 0.14
                            for c in range(6):
                                z[car, c] = (rng.random(int(car.sum())) < 0.85).astype(np.int8)
                    locs = [
                        evo.locus_obs_from_binary_posterior(
                            np.where(z[:, c] == 1, 0.90, 0.015), 0.06,
                            locus_id=f"c{c}", chrom=c + 1, tier="rare_pair",
                        )
                        for c in range(n_c)
                    ]
                    return tuple(locs), cov
                ld, cd = _g(800)
                lr, cr = _g(500)
                eps.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr, cov_disc=cd, cov_rep=cr))
            return eps

        th = evo.TrackerThresholds(theta_adj=4.0, theta_k2=3.0)

        # Strongly continuous intact H1a: active H2/H3 refutation + continuous calibrator clears >= 0.85 STRONG_EVIDENCE
        c_h1 = evo.classify_evolution(_mk("H1a"), th, seed_token="ev_h1")
        self.assertIsNotNone(c_h1.evidence)
        assert c_h1.evidence is not None
        self.assertEqual(c_h1.label, "H1")
        self.assertEqual(c_h1.evidence.existence.call, "PRESENT")
        self.assertEqual(c_h1.evidence.existence.epistemic_state, "STRONG_EVIDENCE")
        self.assertEqual(c_h1.evidence.existence.temporal_span, "all_epochs")
        self.assertEqual(set(c_h1.evidence.history.histories.keys()), {"H1", "H2", "H3", "H4", "H5"})
        self.assertTrue(c_h1.evidence.history.competitor_refutation["h3_actively_refuted"])
        self.assertTrue(c_h1.evidence.history.competitor_refutation["h2_actively_refuted"])
        self.assertEqual(c_h1.evidence.history.epistemic_state, "STRONG_EVIDENCE")
        self.assertGreater(c_h1.evidence.history.calibrated_posteriors["H1"], 0.85)
        self.assertIn("Existence:", c_h1.evidence.narrative)
        self.assertIn("History:", c_h1.evidence.narrative)

        # Single-epoch pulse (Carpathian pattern): STRONG_EVIDENCE for Existence, INSUFFICIENT_EVIDENCE for History
        c_pulse = evo.classify_evolution(_mk("SINGLE_EPOCH_H3"), th, seed_token="ev_pulse")
        assert c_pulse.evidence is not None
        self.assertEqual(c_pulse.label, "ABSTAIN")
        self.assertEqual(c_pulse.evidence.existence.call, "PRESENT")
        self.assertEqual(c_pulse.evidence.existence.temporal_span, "single_epoch")
        self.assertEqual(c_pulse.evidence.existence.active_epochs, (3,))
        self.assertEqual(c_pulse.evidence.existence.epistemic_state, "STRONG_EVIDENCE")
        self.assertGreater(c_pulse.evidence.existence.p_present, 0.85)
        self.assertEqual(c_pulse.evidence.history.call, "UNRESOLVED")
        self.assertEqual(c_pulse.evidence.history.epistemic_state, "INSUFFICIENT_EVIDENCE")
        self.assertFalse(c_pulse.evidence.history.evaluable)
        self.assertEqual(c_pulse.evidence.history.unresolved_reason, "single_epoch_manifestation")
        self.assertEqual(c_pulse.evidence.history.calibrated_posteriors, {})

        # Fusion H3: STRONG_EVIDENCE on both Existence and History
        c_h3 = evo.classify_evolution(_mk("H3"), th, seed_token="ev_h3")
        assert c_h3.evidence is not None
        self.assertEqual(c_h3.label, "H3")
        self.assertEqual(c_h3.evidence.existence.epistemic_state, "STRONG_EVIDENCE")
        self.assertEqual(c_h3.evidence.history.epistemic_state, "STRONG_EVIDENCE")

        # Empty / low-power noise: INSUFFICIENT_EVIDENCE on both Existence and History
        c_low = evo.classify_evolution(_mk("EMPTY"), th, seed_token="ev_empty")
        assert c_low.evidence is not None
        self.assertEqual(c_low.label, "ABSTAIN")
        self.assertEqual(c_low.evidence.existence.call, "UNRESOLVED")
        self.assertEqual(c_low.evidence.existence.epistemic_state, "INSUFFICIENT_EVIDENCE")
        self.assertEqual(c_low.evidence.history.epistemic_state, "INSUFFICIENT_EVIDENCE")
        self.assertEqual(c_low.evidence.history.unresolved_reason, "no_active_pattern")

        # 3. Direct check of CONFLICTING_EVIDENCE (powered H4 decoupling + preserved cis flanks)
        eps_h1 = _mk("H1a")
        sums_h1 = [evo.summarize_epoch(ep, th) for ep in eps_h1]
        ev_conf = evo._build_evolution_evidence(
            label="H1", subtype="H1_flank", baseline_mode="pc_adjusted",
            epochs=eps_h1, sums=sums_h1, thresholds=th,
            active_epochs=[0, 3, 4], mid_epochs_inactive=[1, 2], max_raw=20.0,
            h1_score=0.0, h1_subtype="H1a", branch_score=0.0, fuse_score=0.0,
            ep_js=0.7, ep_jl=0.7, ep_iso=0.8, max_bridge_jl=0.7, step_jl=[0.0, 0.0, 0.0, 0.7],
            mid_pres=0.80, mid_eff=25.0, max_mid_dll=0.5, flank_llr=4.5, spec_loci_gap=(0, 1, 2, 3),
            fuse_diag={}, branch_diag={}, ce_cache=evo.CrossEpochCache(),
            calibrator=evo.DEFAULT_EVIDENCE_CALIBRATOR,
        )
        self.assertEqual(ev_conf.history.epistemic_state, "CONFLICTING_EVIDENCE")
        self.assertGreaterEqual(ev_conf.history.histories["H4"].support, 1.0)
        self.assertGreaterEqual(ev_conf.history.histories["H1"].support, 1.0)

        # 4. Phase 1 H5b gate preserves Axis 1 Existence while setting Axis 2 History to phase_limited_h5b
        c_fake_h5b = evo.EvolutionCall(
            label="H5", subtype="H5b", scores={"H5": 2.0},
            epoch_k=c_h1.epoch_k, epoch_dll_raw=c_h1.epoch_dll_raw, epoch_dll_adj=c_h1.epoch_dll_adj,
            step_j_state=c_h1.step_j_state, step_j_locus=c_h1.step_j_locus,
            endpoint_j_state=0.7, endpoint_j_locus=0.7, endpoint_iso=0.8,
            perm_p_chain=None, flank_llr=-3.5, mid_presence_ratio=0.1, mid_eff_carriers=2.0,
            diagnostics={}, evidence=c_h1.evidence,
        )
        g_lab, g_sub, g_ev = evo.apply_phase1_empirical_gate(c_fake_h5b, min_breadth=4)
        self.assertEqual((g_lab, g_sub), ("ABSTAIN", "ABSTAIN_PHASE_LIMITED_H5B"))
        assert g_ev is not None
        self.assertEqual(g_ev.existence.epistemic_state, "STRONG_EVIDENCE")
        self.assertEqual(g_ev.history.epistemic_state, "INSUFFICIENT_EVIDENCE")
        self.assertEqual(g_ev.history.unresolved_reason, "phase_limited_h5b")
        self.assertFalse(g_ev.history.evaluable)

        # 5. Calibrator serialization round-trip preserves predictions bit-for-bit
        assert evo.DEFAULT_EVIDENCE_CALIBRATOR is not None
        rt = evo.EvidenceCalibrator.from_dict(evo.DEFAULT_EVIDENCE_CALIBRATOR.to_dict())
        self.assertEqual(
            evo.DEFAULT_EVIDENCE_CALIBRATOR.predict_existence(c_h1.evidence.existence_features),
            rt.predict_existence(c_h1.evidence.existence_features),
        )
        self.assertEqual(
            evo.DEFAULT_EVIDENCE_CALIBRATOR.predict_history(c_h1.evidence.history_features),
            rt.predict_history(c_h1.evidence.history_features),
        )

    def test_sparse_early_rare_carriers_cannot_fabricate_powered_zero_cut(self):
        # Reproduces the Global_PoolR[8] failure mode: 12 coupled rare clusters across H0..H4
        # where discovery has ~14 early carriers per epoch, but held-out replication has only
        # 2 early carriers per epoch (below min_pos_count=3) alongside ~600 observed non-carriers.
        # Must mark early_cut_powered=False instead of fabricating W~540, early_cut_z~0, dz>>0.
        rng = np.random.default_rng(701)
        n_c = 12
        eps = []
        for t in range(5):
            def _g(n: int, n_car: int):
                cov = rng.normal(0.0, 1.0, size=(n, 2))
                z = np.zeros((n, n_c), dtype=np.int8)
                if n_car > 0:
                    z[:n_car, :] = (rng.random((n_car, n_c)) < 0.90).astype(np.int8)
                # Tiny non-carrier noise on one locus to mimic partial-call leak
                z[n_car:n_car + 3, 0] = 1
                locs = []
                for c in range(n_c):
                    p = np.where(z[:, c] == 1, 0.90, 0.005)
                    locs.append(evo.locus_obs_from_binary_posterior(
                        p, 0.02, locus_id=f"r{c}", chrom=c + 1, tier="rare_pair",
                    ))
                return tuple(locs), cov
            n_car_d = 14 if t < 2 else 30
            n_car_r = 2 if t < 2 else 22
            ld, cd = _g(1200, n_car_d)
            lr, cr = _g(600, n_car_r)
            eps.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr, cov_disc=cd, cov_rep=cr))
        th = evo.TrackerThresholds(theta_adj=4.0, theta_k2=3.0)
        call = evo.classify_evolution(eps, th, use_covariates=False, seed_token="sparse_rare_guard")
        assert call.evidence is not None
        cr_diag = call.evidence.history.competitor_refutation
        self.assertFalse(cr_diag["early_cut_powered"])
        self.assertNotEqual(call.label, "H3")
        self.assertTrue(
            any("Fusion refutation" in m for m in call.evidence.history.missing_discriminators),
            f"Expected missing discriminator for unpowered early cut, got {call.evidence.history.missing_discriminators}",
        )

    def test_full_constellation_fusion_probe_removes_max_m8_blind_spot(self):
        # 12-chromosome constellation where chromosomes 0..7 are strongly coupled early & late,
        # while chromosomes 8..11 (lower late degree, ranking #9..#12) are an uncoupled early
        # sub-block that fuses with 0..7 in H2-H4. Full-constellation search must include all 12.
        rng = np.random.default_rng(702)
        n_c = 12
        eps = []
        for t in range(5):
            def _g(n: int):
                cov = rng.normal(0.0, 1.0, size=(n, 2))
                z = (rng.random((n, n_c)) < 0.015).astype(np.int8)
                if t < 2:
                    u = rng.random(n)
                    c1 = u < 0.12
                    c2 = (u >= 0.12) & (u < 0.22)
                    for c in range(8):
                        z[c1, c] = (rng.random(int(c1.sum())) < 0.85).astype(np.int8)
                    for c in range(8, 12):
                        z[c2, c] = (rng.random(int(c2.sum())) < 0.78).astype(np.int8)
                else:
                    car = rng.random(n) < 0.14
                    for c in range(8):
                        z[car, c] = (rng.random(int(car.sum())) < 0.88).astype(np.int8)
                    for c in range(8, 12):
                        z[car, c] = (rng.random(int(car.sum())) < 0.62).astype(np.int8)
                locs = [
                    evo.locus_obs_from_binary_posterior(
                        np.where(z[:, c] == 1, 0.90, 0.015), 0.08,
                        locus_id=f"c{c}", chrom=c + 1, tier="rare_pair",
                    )
                    for c in range(n_c)
                ]
                return tuple(locs), cov
            ld, cd = _g(1000)
            lr, cr = _g(650)
            eps.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr, cov_disc=cd, cov_rep=cr))
        th = evo.TrackerThresholds(theta_adj=4.0, theta_k2=3.0)
        sums = [evo.summarize_epoch(ep, th, use_covariates=False) for ep in eps]
        views = evo._extract_cached_pair_views(sums)
        assert views is not None
        probe = evo._probe_fusion_refutation(views)
        assert probe is not None
        self.assertEqual(probe["s1_size"] + probe["s2_size"], 12)
        self.assertEqual(len(probe["s1_chroms"]) + len(probe["s2_chroms"]), 12)
        self.assertIsNotNone(probe["be_r"])
        self.assertIsNotNone(probe["bl_r"])
        self.assertGreater(probe["z_diff_r"], 2.0)

    def test_narrative_never_favors_lower_probability_history(self):
        # Reproduce WestEurasia_PoolR[5] (rule-tree H4a with positive flank_llr=+1.8 pushing P(H1) > 0.80)
        rng = np.random.default_rng(703)
        eps = []
        for t in range(5):
            def _g(n: int):
                cov = rng.normal(0.0, 1.0, size=(n, 2))
                z = (rng.random((n, 8)) < 0.02).astype(np.int8)
                if t in (0, 3):
                    car = rng.random(n) < 0.10
                    for c in range(6):
                        z[car, c] = (rng.random(int(car.sum())) < 0.80).astype(np.int8)
                locs = [
                    evo.locus_obs_from_binary_posterior(
                        np.where(z[:, c] == 1, 0.90, 0.02), 0.06,
                        locus_id=f"c{c}", chrom=c + 1, tier="rare_pair",
                    )
                    for c in range(8)
                ]
                return tuple(locs), cov
            ld, cd = _g(700)
            lr, cr = _g(450)
            eps.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr, cov_disc=cd, cov_rep=cr))
        th = evo.TrackerThresholds(theta_adj=4.0, theta_k2=3.0)
        sums = [evo.summarize_epoch(ep, th, use_covariates=False) for ep in eps]
        ev = evo._build_evolution_evidence(
            label="H4", subtype="H4a", baseline_mode="ancestry_inclusive",
            epochs=eps, sums=sums, thresholds=th,
            active_epochs=[0, 3], mid_epochs_inactive=[1, 2], max_raw=95.0,
            h1_score=0.0, h1_subtype="H1a", branch_score=0.0, fuse_score=0.0,
            ep_js=0.26, ep_jl=0.26, ep_iso=0.89, max_bridge_jl=0.26, step_jl=[0.0, 0.0, 0.0, 0.0],
            mid_pres=0.50, mid_eff=18.0, max_mid_dll=1.1, flank_llr=1.80, spec_loci_gap=(0, 1, 2, 3, 4, 5),
            fuse_diag={}, branch_diag={}, ce_cache=evo.CrossEpochCache(),
            calibrator=evo.DEFAULT_EVIDENCE_CALIBRATOR,
        )
        h = ev.history
        self.assertGreater(h.calibrated_posteriors["H1"], h.calibrated_posteriors["H4"])
        self.assertEqual(h.epistemic_state, "CONFLICTING_EVIDENCE")
        self.assertNotIn("favoring H4", h.narrative)
        self.assertNotIn("leaning toward H4", h.narrative)
        self.assertIn("outweighed by calibrated posterior leader H1", h.narrative)

    def test_mixed_l10_h1b_zero_endpoint_overlap(self):
        # Verify H1b_loc and H1b_all schedules yield exact 0/L endpoint overlap across all tested breadths
        n_horizons = 5
        for breadth_l, n_cand in ((2, 8), (4, 12), (6, 16), (10, 20)):
            ep_sets = []
            for t in range(n_horizons):
                if breadth_l <= 4:
                    start_l = t
                elif breadth_l <= 8:
                    start_l = 2 * t
                else:
                    start_l = int(round(t * breadth_l / (n_horizons - 1)))
                self.assertLess(start_l + breadth_l - 1, n_cand)
                ep_sets.append(set(range(start_l, start_l + breadth_l)))
            # Exact 0/L overlap between H0 and H4
            self.assertEqual(len(ep_sets[0] & ep_sets[-1]), 0, f"H1b_loc L={breadth_l} retained endpoint overlap")
            # Non-empty adjacent-step overlap
            for t in range(n_horizons - 1):
                self.assertGreater(len(ep_sets[t] & ep_sets[t + 1]), 0)
            # H1b_all state turnover: t=0 must be all state 1, t=4 must be all state 2
            thresh = [max(1, int(round((k + 1) * 4.0 / breadth_l))) for k in range(breadth_l)]
            self.assertTrue(all(th_t >= 1 for th_t in thresh))
            self.assertTrue(all(th_t <= 4 for th_t in thresh))

    def test_summarize_epoch_baseline_cache_is_bit_identical(self):
        # Verify reusing BaselineFit across overlapping constellations and held_all/fit_only splits
        # produces bit-for-bit identical EpochSummary values while separating rep_cache_tag & cov_dim.
        rng = np.random.default_rng(912)
        n_d, n_r1, n_r2 = 500, 320, 210
        cov_d = rng.normal(0.0, 1.0, size=(n_d, 4))
        cov_r1 = rng.normal(0.0, 1.0, size=(n_r1, 4))
        cov_r2 = rng.normal(0.0, 1.0, size=(n_r2, 4))

        def _make_loci(cov: np.ndarray, seed: int) -> tuple[evo.LocusObservation, ...]:
            r = np.random.default_rng(seed)
            n = cov.shape[0]
            car = r.random(n) < 0.14
            out = []
            for c in range(8):
                # Mix covariate-driven and module-driven signals across 8 chroms
                p_bg = 1.0 / (1.0 + np.exp(-(-2.2 + 0.6 * cov[:, c % 4])))
                hit = (r.random(n) < p_bg) | (car & (c < 5) & (r.random(n) < 0.72))
                p = np.where(hit, 0.91, 0.02)
                p[r.random(n) < 0.15] = np.nan
                out.append(evo.locus_obs_from_binary_posterior(
                    p, 0.12, locus_id=f"loc_{c}", chrom=c + 1, tier="local_combination",
                ))
            return tuple(out)

        l_d = _make_loci(cov_d, 913)
        l_r1 = _make_loci(cov_r1, 914)
        l_r2 = _make_loci(cov_r2, 915)
        th = evo.TrackerThresholds(theta_adj=4.0, theta_k2=3.0)

        # Overlapping constellations A=(0..5), B=(2..7) evaluated on both r1 and r2, raw and cov
        cache: dict = {}
        for subset in ((0, 1, 2, 3, 4, 5), (2, 3, 4, 5, 6, 7)):
            for rep_tag, l_r, cov_r in (("held_all", l_r1, cov_r1), ("fit_only", l_r2, cov_r2)):
                ep = evo.EpochData(
                    epoch=2,
                    loci_disc=tuple(l_d[i] for i in subset),
                    loci_rep=tuple(l_r[i] for i in subset),
                    cov_disc=cov_d,
                    cov_rep=cov_r,
                )
                for use_cov in (True, False):
                    s_uncached = evo.summarize_epoch(ep, th, use_covariates=use_cov)
                    s_cached = evo.summarize_epoch(
                        ep, th, use_covariates=use_cov,
                        baseline_cache=cache, disc_cache_tag="cat", rep_cache_tag=rep_tag,
                    )
                    self.assertEqual(s_cached.total_dll_raw_k1, s_uncached.total_dll_raw_k1)
                    self.assertEqual(s_cached.total_dll_adj_k1, s_uncached.total_dll_adj_k1)
                    self.assertEqual(s_cached.total_dll_adj_k2_vs_k1, s_uncached.total_dll_adj_k2_vs_k1)
                    self.assertEqual(s_cached.k_selected, s_uncached.k_selected)
                    self.assertTrue(np.array_equal(s_cached.resid_rep, s_uncached.resid_rep))
                    self.assertTrue(np.array_equal(s_cached.eff_carriers_rep, s_uncached.eff_carriers_rep))
        # Confirm cache actually populated distinct keys for cat (cov=4, cov=0), held_all (cov=0), fit_only (cov=0)
        self.assertIn(("cat", 2, "loc_2", 4, False), cache)
        self.assertIn(("cat", 2, "loc_2", 0, False), cache)
        self.assertIn(("held_all", 2, "loc_2", 0, False), cache)
        self.assertIn(("fit_only", 2, "loc_2", 0, False), cache)
        # Ensure rep_cache_tag kept held_all and fit_only baselines distinct
        self.assertFalse(np.array_equal(
            cache[("held_all", 2, "loc_2", 0, False)].mean_beta,
            cache[("fit_only", 2, "loc_2", 0, False)].mean_beta,
        ))

    def test_disc_em_and_cross_epoch_caches_are_bit_identical(self):
        # Verify discovery EM/bundle caching in summarize_epoch and discovery-nomination
        # caching in prepare_cross_epoch_cache (including m=12 1-swap cut search and
        # raw/cov mixed fallback) match uncached evaluation bit-for-bit across rep splits.
        rng = np.random.default_rng(941)
        n_c = 12
        eps_r1: list[evo.EpochData] = []
        eps_r2: list[evo.EpochData] = []
        for t in range(5):
            def _make(n: int):
                cov = rng.normal(0.0, 1.0, size=(n, 3))
                z = (rng.random((n, n_c)) < 0.015).astype(np.int8)
                if t in (0, 1):
                    c1 = rng.random(n) < 0.12
                    c2 = (rng.random(n) < 0.12) & (~c1)
                    for c in range(6):
                        z[c1, c] = (rng.random(int(c1.sum())) < 0.80).astype(np.int8)
                    for c in range(6, 12):
                        z[c2, c] = (rng.random(int(c2.sum())) < 0.78).astype(np.int8)
                else:
                    car = rng.random(n) < 0.14
                    for c in range(12):
                        z[car, c] = (rng.random(int(car.sum())) < 0.76).astype(np.int8)
                locs = []
                for c in range(n_c):
                    p = np.where(z[:, c] == 1, 0.90, 0.018)
                    p[rng.random(n) < 0.12] = np.nan
                    locs.append(evo.locus_obs_from_binary_posterior(
                        p, 0.08, locus_id=f"c{c}", chrom=c + 1, tier="rare_pair",
                    ))
                return tuple(locs), cov

            ld, cd = _make(720)
            lr1, cr1 = _make(460)
            lr2, cr2 = _make(260)
            eps_r1.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr1, cov_disc=cd, cov_rep=cr1))
            eps_r2.append(evo.EpochData(epoch=t, loci_disc=ld, loci_rep=lr2, cov_disc=cd, cov_rep=cr2))

        th = evo.TrackerThresholds(theta_adj=4.0, theta_k2=3.0)
        bcache: dict = {}
        disc_em_cache: dict = {}
        disc_ce_cache: dict = {}

        # 1. Raw (use_covariates=False) on r1 populates both disc_em_cache and disc_ce_cache
        sums_r1_c = [
            evo.summarize_epoch(
                ep, th, use_covariates=False,
                baseline_cache=bcache, disc_cache_tag="cat", rep_cache_tag="held_all",
                disc_cache=disc_em_cache,
            )
            for ep in eps_r1
        ]
        ce_r1_c = evo.prepare_cross_epoch_cache(sums_r1_c, disc_cache=disc_ce_cache)
        call_r1_c = evo.classify_evolution(
            eps_r1, th, use_covariates=False, seed_token="cache-test",
            precomputed_summaries=sums_r1_c, cross_epoch_cache=ce_r1_c,
        )

        # 2. Second rep split (r2) reuses disc_em_cache + disc_ce_cache
        sums_r2_c = [
            evo.summarize_epoch(
                ep, th, use_covariates=False,
                baseline_cache=bcache, disc_cache_tag="cat", rep_cache_tag="fit_only",
                disc_cache=disc_em_cache,
            )
            for ep in eps_r2
        ]
        ce_r2_c = evo.prepare_cross_epoch_cache(sums_r2_c, disc_cache=disc_ce_cache)
        call_r2_c = evo.classify_evolution(
            eps_r2, th, use_covariates=False, seed_token="cache-test|fit",
            precomputed_summaries=sums_r2_c, cross_epoch_cache=ce_r2_c,
        )

        # Compare both against completely uncached baseline runs
        sums_r1_u = [evo.summarize_epoch(ep, th, use_covariates=False) for ep in eps_r1]
        ce_r1_u = evo.prepare_cross_epoch_cache(sums_r1_u)
        call_r1_u = evo.classify_evolution(
            eps_r1, th, use_covariates=False, seed_token="cache-test",
            precomputed_summaries=sums_r1_u, cross_epoch_cache=ce_r1_u,
        )

        sums_r2_u = [evo.summarize_epoch(ep, th, use_covariates=False) for ep in eps_r2]
        ce_r2_u = evo.prepare_cross_epoch_cache(sums_r2_u)
        call_r2_u = evo.classify_evolution(
            eps_r2, th, use_covariates=False, seed_token="cache-test|fit",
            precomputed_summaries=sums_r2_u, cross_epoch_cache=ce_r2_u,
        )

        self.assertEqual(ce_r1_c, ce_r1_u)
        self.assertEqual(ce_r2_c, ce_r2_u)
        self.assertEqual(call_r1_c, call_r1_u)
        self.assertEqual(call_r2_c, call_r2_u)

        # 3. Also test use_covariates=True sharing the same disc_em_cache (separates cov_dim & raw fallback)
        sums_cov_c = [
            evo.summarize_epoch(
                ep, th, use_covariates=True,
                baseline_cache=bcache, disc_cache_tag="cat", rep_cache_tag="held_all",
                disc_cache=disc_em_cache,
            )
            for ep in eps_r1
        ]
        sums_cov_u = [evo.summarize_epoch(ep, th, use_covariates=True) for ep in eps_r1]
        for sc, su in zip(sums_cov_c, sums_cov_u, strict=True):
            self.assertEqual(sc.total_dll_raw_k1, su.total_dll_raw_k1)
            self.assertEqual(sc.total_dll_adj_k1, su.total_dll_adj_k1)
            self.assertEqual(sc.total_dll_adj_k2_vs_k1, su.total_dll_adj_k2_vs_k1)
            self.assertEqual(sc.k_selected, su.k_selected)
            self.assertTrue(np.array_equal(sc.std_resid_disc, su.std_resid_disc))
            self.assertTrue(np.array_equal(sc.pair_zeta_rep, su.pair_zeta_rep))

        # Verify disc_ce_cache actually cached all 4 discovery slots
        self.assertEqual(len(disc_ce_cache), 1)
        sub = next(iter(disc_ce_cache.values()))
        self.assertEqual(set(sub.keys()), {"fusion", "branching", "fusion_refute", "branching_refute"})


if __name__ == "__main__":
    unittest.main()
