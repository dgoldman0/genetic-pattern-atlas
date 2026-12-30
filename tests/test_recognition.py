"""Unit tests for probabilistic copy-aware pattern recognition."""
from __future__ import annotations

from hashlib import sha256
from importlib.util import find_spec
import subprocess
import sys
import unittest

from pattern_atlas import AtlasStore, EvidenceBlock, PatternVertex, canonical_json


class RecognitionIsolationTest(unittest.TestCase):
    def test_core_remains_stdlib_only(self):
        proc = subprocess.run(
            [sys.executable, "-BS", "-c", "import pattern_atlas, pattern_atlas.cli, sys; assert 'numpy' not in sys.modules"],
            check=True,
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0)


@unittest.skipUnless(find_spec("numpy") is not None, "Install NumPy to test probabilistic recognition")
class RecognitionModelTests(unittest.TestCase):
    def setUp(self):
        import numpy as np
        from pattern_atlas.models import recognition as rec
        self.np = np
        self.rec = rec

    def test_shared_two_copy_fit_recomputes_exact_posterior_after_updates(self):
        np, rec = self.np, self.rec
        rng = np.random.default_rng(23)
        draws = rng.integers(-1, 2, (17, 7), dtype=np.int8)
        draws[0] = -1
        for states in (2, 3, 5):
            theta = rng.random((states, 7))
            prior = rng.random(states)
            prior /= prior.sum()
            for update_bg, update_theta in ((True, True), (False, True), (True, False), (False, False)):
                model, ll, mass = rec.fit_two_copy_em(
                    draws, theta, prior, theta[0], n_iter=4, update_bg=update_bg,
                    update_theta=update_theta, pi_prior=prior, error=0.01,
                )
                gamma, lm = rec.two_copy_posterior(draws[1:], model)
                self.assertEqual(ll, float(lm.sum()))
                np.testing.assert_array_equal(mass, gamma.sum(axis=(0, 2)) + gamma.sum(axis=(0, 1)))
                self.assertAlmostEqual(mass.sum(), 32.0)
                if not update_bg:
                    np.testing.assert_array_equal(model.theta[0], theta[0])
                if not update_theta:
                    np.testing.assert_array_equal(model.theta[1:], theta[1:])
        model, ll, mass = rec.fit_two_copy_em(draws[:1], theta, prior, theta[0])
        self.assertEqual(ll, 0.0)
        np.testing.assert_array_equal(mass, 0.0)
        with self.assertRaisesRegex(ValueError, "Shape mismatch"):
            rec.fit_two_copy_em(draws, theta[:, :-1], prior, theta[0])

    def test_hidden_profiles_respect_asymmetric_pairs_and_missing_calls(self):
        np, rec = self.np, self.rec
        gamma = np.zeros((3, 3, 3))
        gamma[0, 0, 1] = gamma[1, 2, 0] = gamma[2, 1, 1] = 1.0
        background = np.array([[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]])
        phi = np.array([[0.8, 0.2], [0.1, 0.9]])
        expected = [(background[0] + phi[0]) / 2, (phi[1] + background[1]) / 2, phi[0]]
        np.testing.assert_allclose(rec.two_copy_hidden_probs(gamma, background, phi, error=0), expected)
        hidden = np.array([[1, -1], [0, -1], [1, -1]], dtype=np.int8)
        fitted = rec.fit_hidden_profiles_two_copy(hidden, gamma, background, phi, error=0)
        self.assertGreater(fitted[0, 0], phi[0, 0])
        self.assertLess(fitted[1, 0], phi[1, 0])
        np.testing.assert_allclose(fitted[:, 1], phi[:, 1])

    def test_marker_pair_counts_reproduce_joint_call_masks(self):
        from pattern_atlas.models.markers import marker_pair_counts

        np = self.np
        draws = np.random.default_rng(31).integers(-1, 2, (310, 8), dtype=np.int8)
        draws[:, 0] = -1
        obs, both, first = marker_pair_counts(draws)
        for i, x in enumerate(draws.T):
            for j, y in enumerate(draws.T):
                self.assertEqual(obs[i, j], ((x >= 0) & (y >= 0)).sum())
                self.assertEqual(both[i, j], ((x == 1) & (y == 1)).sum())
                self.assertEqual(first[i, j] - both[i, j], ((x == 1) & (y == 0)).sum())

    def test_site_equalized_gain_treats_repeated_site_as_one_unit(self):
        from pattern_atlas.models.sampling import site_equalized_gain

        np = self.np
        sites = np.array([10, 10, 20, 30])
        weights = np.array([1.0, 0.5, 0.25, 1.0])
        diff = np.array([0.2, 0.4, -0.4, np.nan])
        self.assertAlmostEqual(site_equalized_gain(sites, weights, diff), 0.1)
        self.assertTrue(np.isnan(site_equalized_gain(sites, np.zeros_like(weights), diff)))

    def _make_rare_store(self):
        store = AtlasStore(name="test-atlas")
        pairs = [
            ("v1", 1, [(10, 1000, 0.01, 1, 0.01), (11, 2000, 0.02, 0, 0.99)]),
            ("v2", 1, [(11, 2000, 0.02, 0, 0.99), (12, 3000, 0.03, 1, 0.015)]),
            ("v3", 2, [(50, 5000, 0.05, 1, 0.02), (51, 6000, 0.06, 1, 0.01)]),
        ]
        for vid, chrom, markers in pairs:
            bids = []
            mrec = []
            for col, bp, cm, draw, p_ref in markers:
                bid = f"blk_{col}"
                if bid not in store.blocks:
                    store.add_block(EvidenceBlock(
                        bid, "GRCh37", "grch37_1240k_std", chrom, cm, cm, 1, f"{col:064x}",
                        "rel", "panel", "non_ibd_catalog", "catalog",
                    ))
                bids.append(bid)
                mrec.append({"col": col, "bp": bp, "cm": cm, "draw": draw, "p_ref": p_ref})
            digest = sha256(canonical_json(mrec).encode()).hexdigest()
            store.add_vertex(PatternVertex(
                vid, 1, "rare_pair", "observed_pair", "non_ibd_catalog", chrom, (chrom,),
                markers[0][2], markers[1][2], None, None, tuple(bids), f"cset_{vid}",
                "unresolved_pseudohaploid", digest, 10, 10.0, 0.0,
                metadata={"markers": mrec},
            ))
        return store

    def test_extract_rare_clusters_merges_connected_pairs_and_detects_conflict(self):
        store = self._make_rare_store()
        clusters = self.rec.extract_rare_clusters(store)
        self.assertEqual(len(clusters), 2)
        c1, c2 = clusters
        self.assertEqual(c1.chrom, 1)
        self.assertEqual(c1.cols.tolist(), [10, 11, 12])
        self.assertEqual(c1.minor_draws.tolist(), [1, 0, 1])
        self.assertAlmostEqual(float(c1.p_ref_minor[1]), 0.01, places=6)
        self.assertEqual(c1.vertex_ids, ("v1", "v2"))
        self.assertEqual(c2.chrom, 2)
        self.assertEqual(c2.cols.tolist(), [50, 51])

        # Introduce a polarity conflict on column 11 and ensure extraction rejects it
        store.vertices["v2"].metadata["markers"][0]["draw"] = 1
        with self.assertRaisesRegex(ValueError, "Conflicting marker metadata"):
            self.rec.extract_rare_clusters(store)

    def test_partial_evidence_and_superadditive_coherent_hit(self):
        np = self.np
        rec = self.rec
        # Cohort A carries a coupled 2-SNP rare haplotype at 15% frequency;
        # Cohort B lacks the haplotype (uncoupled background minor rate 1% each).
        theta_a = np.array([[0.005, 0.005], [0.98, 0.98]])
        theta_b = np.array([[0.01, 0.01], [0.98, 0.98]])
        mod_a = rec.TwoCopyModel(theta=theta_a, pi=np.array([0.85, 0.15]))
        mod_b = rec.TwoCopyModel(theta=theta_b, pi=np.array([0.9999, 0.0001]))

        # Pseudohaploid observations: missing, (1, -1), (1, 0), (1, 1), (0, 0)
        obs = np.array([[-1, -1], [1, -1], [1, 0], [1, 1], [0, 0]], dtype=np.int8)
        llr_het = (
            rec.two_copy_log_marginal(obs, mod_a, mod_b, mode="pseudohaploid")
            - rec.two_copy_log_marginal(obs, mod_b, mod_b, mode="pseudohaploid")
        )
        # Missing gives exact 0
        self.assertAlmostEqual(float(llr_het[0]), 0.0, places=10)
        # Single rare allele with missing partner preserves positive evidence
        self.assertGreater(float(llr_het[1]), 1.5)
        # Partial draw (1, 0) preserves positive evidence (unlike binary AND non-match)
        self.assertGreater(float(llr_het[2]), 1.0)
        # Coherent pair (1, 1) exceeds 2x single-SNP LLR (super-additive boost against uncoupled B)
        p_a_marg = 0.85 * 0.005 + 0.15 * 0.98
        p_b_marg = 0.01
        snp_llr = rec.single_snp_llr_matrix(obs, np.array([p_a_marg, p_a_marg]), np.array([p_b_marg, p_b_marg]), copy_mode="het").sum(axis=1)
        self.assertGreater(float(llr_het[3]), float(snp_llr[3]) + 1.0)
        # Double major draw (0, 0) is mildly negative
        self.assertLess(float(llr_het[4]), 0.0)

    def test_shared_ld_cluster_prevents_double_counting(self):
        np = self.np
        rec = self.rec
        # 8-SNP rare haplotype present at 4% in A and 2% in B (true LLR ~ log(2) = 0.69)
        m = 8
        theta = np.vstack([np.full(m, 0.001), np.full(m, 0.98)])
        mod_a = rec.TwoCopyModel(theta=theta, pi=np.array([0.96, 0.04]))
        mod_b = rec.TwoCopyModel(theta=theta, pi=np.array([0.98, 0.02]))
        obs = np.ones((1, m), dtype=np.int8)
        llr_cluster = float(
            (rec.two_copy_log_marginal(obs, mod_a, mod_b) - rec.two_copy_log_marginal(obs, mod_b, mod_b))[0]
        )
        p_a = np.full(m, 0.96 * 0.001 + 0.04 * 0.98)
        p_b = np.full(m, 0.98 * 0.001 + 0.02 * 0.98)
        llr_naive_snp = float(rec.single_snp_llr_matrix(obs, p_a, p_b, copy_mode="het").sum())
        # Independent single SNPs multiply 8 correlated sites (> 3.0 nats); cluster caps near log(1.5)
        self.assertGreater(llr_naive_snp, 2.5)
        self.assertLess(llr_cluster, 1.0)
        self.assertGreater(llr_cluster, 0.2)

    def test_diploid_heterozygous_scoring_recovers_carrier(self):
        np = self.np
        rec = self.rec
        theta_a = np.array([[0.005, 0.005], [0.99, 0.99]])
        theta_b = np.array([[0.01, 0.01], [0.99, 0.99]])
        mod_a = rec.TwoCopyModel(theta=theta_a, pi=np.array([0.80, 0.20]))
        mod_b = rec.TwoCopyModel(theta=theta_b, pi=np.array([0.999, 0.001]))
        # Diploid heterozygous carrier (g=1, g=1), partial missing (g=1, -1), homozygous major (0, 0)
        dos = np.array([[1, 1], [1, -1], [0, 0], [-1, -1]], dtype=np.int8)
        llr = (
            rec.two_copy_log_marginal(dos, mod_a, mod_b, mode="diploid")
            - rec.two_copy_log_marginal(dos, mod_b, mod_b, mode="diploid")
        )
        self.assertGreater(float(llr[0]), float(llr[1]))
        self.assertGreater(float(llr[1]), 1.5)
        self.assertLess(float(llr[2]), 0.0)
        self.assertAlmostEqual(float(llr[3]), 0.0, places=10)

    def test_fit_rare_cluster_em_splits_bridged_subhaplotypes_and_improves_loo(self):
        np = self.np
        rec = self.rec
        rng = np.random.default_rng(12345)
        n, m = 800, 6
        # Haplotype 1: SNPs 0,1,2,3 (4% chrom freq); Haplotype 2: SNPs 2,3,4,5 (4% chrom freq)
        h1 = np.array([0.98, 0.98, 0.98, 0.98, 0.01, 0.01])
        h2 = np.array([0.01, 0.01, 0.98, 0.98, 0.98, 0.98])
        bg = np.full(m, 0.005)
        thetas = np.vstack([bg, h1, h2])
        pi_true = np.array([0.92, 0.04, 0.04])
        c1 = rng.choice(3, size=n, p=pi_true)
        c2 = rng.choice(3, size=n, p=pi_true)
        q = 0.5 * (thetas[c1] + thetas[c2])
        draws = (rng.random((n, m)) < q).astype(np.int8)
        draws[rng.random((n, m)) < 0.25] = -1

        fitted = rec.fit_rare_cluster(draws, np.full(m, 0.02), max_k=2)
        self.assertEqual(fitted.n_states, 3)  # bg + 2 bridged sub-haplotypes
        # Check a true single-haplotype 6-SNP cluster does not over-split
        c1_s = rng.choice(2, size=n, p=[0.92, 0.08])
        c2_s = rng.choice(2, size=n, p=[0.92, 0.08])
        th_s = np.vstack([bg, np.full(m, 0.98)])
        d_single = (rng.random((n, m)) < 0.5 * (th_s[c1_s] + th_s[c2_s])).astype(np.int8)
        d_single[rng.random((n, m)) < 0.25] = -1
        fitted_single = rec.fit_rare_cluster(d_single, np.full(m, 0.02), max_k=2)
        self.assertEqual(fitted_single.n_states, 2)

        # Check unsupervised LOO Brier beats reference frequency
        pred, valid = rec.leave_one_marker_out_predictions(draws, fitted)
        y = draws[valid].astype(np.float64)
        brier_model = float(((pred[valid] - y) ** 2).mean())
        p_emp = np.broadcast_to(y.mean(), y.shape)
        brier_null = float(((p_emp - y) ** 2).mean())
        self.assertLess(brier_model, brier_null)

    def test_contrast_pooling_gives_zero_bias_for_unequal_sample_sizes(self):
        np = self.np
        rec = self.rec
        draws_a = np.zeros((30, 4), dtype=np.int8)
        draws_b = np.zeros((500, 4), dtype=np.int8)
        pa, pb = rec.estimate_contrast_frequencies(draws_a, draws_b)
        self.assertTrue(np.allclose(pa, pb))

        base = rec.TwoCopyModel(theta=np.vstack([np.full(4, 0.01), np.full(4, 0.95)]), pi=np.array([0.95, 0.05]))
        ma, mb = rec.fit_contrast_two_copy(draws_a, draws_b, base, update_bg=True)
        obs = np.array([[1, 0, 0, 0], [0, 0, 0, 0]], dtype=np.int8)
        llr = rec.two_copy_log_marginal(obs, ma, mb) - rec.two_copy_log_marginal(obs, mb, mb)
        self.assertTrue(np.allclose(llr, 0.0, atol=1e-12))

    def test_chain_hmm_bridges_missing_part_and_rewards_coupling(self):
        np = self.np
        rec = self.rec
        rng = np.random.default_rng(77)
        # Two windows, each with K=1 template + background
        p_ref = np.full(8, 0.5)
        seq0 = np.array([[0.95, 0.95, 0.95, 0.95, 0.05, 0.05, 0.05, 0.05]])
        seq1 = np.array([[0.05, 0.05, 0.05, 0.05, 0.95, 0.95, 0.95, 0.95]])
        m0 = rec.TwoCopyModel(theta=np.vstack([p_ref, seq0]), pi=np.array([0.7, 0.3]))
        m1 = rec.TwoCopyModel(theta=np.vstack([p_ref, seq1]), pi=np.array([0.7, 0.3]))

        # Simulate Cohort A where template 1 in window 0 strongly couples with template 1 in window 1
        def sim_cohort(n_sim, coupled):
            c1_0 = (rng.random(n_sim) < 0.3).astype(int)
            c2_0 = (rng.random(n_sim) < 0.3).astype(int)
            if coupled:
                c1_1 = np.where(rng.random(n_sim) < 0.95, c1_0, (rng.random(n_sim) < 0.3).astype(int))
                c2_1 = np.where(rng.random(n_sim) < 0.95, c2_0, (rng.random(n_sim) < 0.3).astype(int))
            else:
                c1_1 = (rng.random(n_sim) < 0.3).astype(int)
                c2_1 = (rng.random(n_sim) < 0.3).astype(int)
            d0 = (rng.random((n_sim, 8)) < 0.5 * (m0.mu()[c1_0] + m0.mu()[c2_0])).astype(np.int8)
            d1 = (rng.random((n_sim, 8)) < 0.5 * (m1.mu()[c1_1] + m1.mu()[c2_1])).astype(np.int8)
            return [d0, d1]

        train_a = sim_cohort(400, coupled=True)
        train_b = sim_cohort(400, coupled=False)
        chain_a = rec.fit_chain_model(train_a, [m0, m1], [0.5], n_iter=15)
        chain_b = rec.fit_chain_model(train_b, [m0, m1], [0.5], n_iter=15)
        # Transition T[1, 1] should be higher in coupled Cohort A than uncoupled Cohort B
        self.assertGreater(float(chain_a.transitions[0][1, 1]), float(chain_b.transitions[0][1, 1]) + 0.2)

        # Missing second window should not crash and all-missing returns exact 0.0
        x_miss_all = [np.full((1, 8), -1, dtype=np.int8), np.full((1, 8), -1, dtype=np.int8)]
        self.assertAlmostEqual(float(rec.chain_log_marginal(x_miss_all, chain_a, chain_b)[0]), 0.0, places=10)

        # Coherent test individual carrying (1, 1) scores higher under coupled A than uncoupled B
        x_coh = [np.array([[1, 1, 1, 1, 0, 0, 0, 0]], dtype=np.int8),
                 np.array([[0, 0, 0, 0, 1, 1, 1, 1]], dtype=np.int8)]
        llr_coh = float(
            rec.chain_log_marginal(x_coh, chain_a, chain_a)[0]
            - rec.chain_log_marginal(x_coh, chain_b, chain_b)[0]
        )
        self.assertGreater(llr_coh, 0.3)

        # Partial missing second window still returns finite score matching window 0
        x_part = [x_coh[0], np.full((1, 8), -1, dtype=np.int8)]
        lm_part = float(rec.chain_log_marginal(x_part, chain_a, chain_a)[0])
        lm_w0 = float(rec.two_copy_log_marginal(x_coh[0], m0, m0)[0])
        self.assertAlmostEqual(lm_part, lm_w0, places=8)

    def test_chain_target_posterior_matches_bruteforce_and_handles_missing(self):
        np = self.np
        rec = self.rec
        # 3-part chain with S=2 states per part; verify exact inclusion-exclusion vs brute-force 8x8 paths
        p = np.array([0.2, 0.5, 0.8])
        h = np.array([[0.9, 0.1, 0.9]])
        parts = tuple(rec.TwoCopyModel(theta=np.vstack([p, h]), pi=np.array([0.8, 0.2])) for _ in range(3))
        t_mat = np.array([[0.85, 0.15], [0.20, 0.80]])
        chain = rec.ChainModel(part_models=parts, transitions=(t_mat, t_mat), gaps_cm=(0.5, 0.5))
        obs = [
            np.array([[1, 0, 1], [-1, -1, -1], [0, 1, 0]], dtype=np.int8),
            np.array([[-1, -1, -1], [-1, -1, -1], [0, 1, 0]], dtype=np.int8),
            np.array([[1, 0, 1], [-1, -1, -1], [0, 1, 0]], dtype=np.int8),
        ]
        target = (1, 1, 1)
        got = rec.chain_target_posterior(obs, chain, target)
        self.assertTrue(np.isnan(got[1]))
        # Brute force enumeration of all 8 single-copy paths x 8 single-copy paths for row 0 and row 2
        from itertools import product
        all_paths = list(product([0, 1], repeat=3))
        prior_p = []
        for path in all_paths:
            pr = parts[0].pi[path[0]] * t_mat[path[0], path[1]] * t_mat[path[1], path[2]]
            prior_p.append(pr)
        em = [rec.two_copy_emission_ll(o, m.mu(), m.mu()) for o, m in zip(obs, parts)]
        for row in (0, 2):
            tot = 0.0
            hit = 0.0
            for i1, p1 in enumerate(all_paths):
                for i2, p2 in enumerate(all_paths):
                    ll = em[0][row, p1[0], p2[0]] + em[1][row, p1[1], p2[1]] + em[2][row, p1[2], p2[2]]
                    w = prior_p[i1] * prior_p[i2] * float(np.exp(ll))
                    tot += w
                    if p1 == target or p2 == target:
                        hit += w
            self.assertAlmostEqual(float(got[row]), hit / tot, places=10)
        # Missing middle window in row 0 still strongly supports (1, 1, 1) via coupled flanks
        self.assertGreater(float(got[0]), 0.7)
        self.assertLess(float(got[2]), 0.1)

    def test_two_copy_carrier_posterior_masks_unobserved(self):
        np = self.np
        rec = self.rec
        mod = rec.TwoCopyModel(theta=np.array([[0.01, 0.01], [0.95, 0.95]]), pi=np.array([0.95, 0.05]))
        obs = np.array([[-1, -1], [1, 1], [1, 0], [0, 0]], dtype=np.int8)
        post = rec.two_copy_carrier_posterior(obs, mod)
        self.assertTrue(np.isnan(post[0, 0]))
        self.assertGreater(float(post[1, 0]), 0.95)
        self.assertGreater(float(post[2, 0]), 0.5)
        self.assertLess(float(post[3, 0]), 0.05)

    def test_em_frequency_subset_handles_missing_and_recovers_frequency(self):
        np = self.np
        rec = self.rec
        rng = np.random.default_rng(109)
        theta = np.array([[0.01, 0.01, 0.01, 0.01], [0.95, 0.95, 0.95, 0.95]])
        mod = rec.TwoCopyModel(theta=theta, pi=np.array([0.95, 0.05]))
        # Empty and all-missing subsets return zeros cleanly
        np.testing.assert_array_equal(rec.em_frequency_subset(np.empty((0, 4), np.int8), mod), [0.0])
        np.testing.assert_array_equal(rec.em_frequency_subset(np.full((8, 4), -1, np.int8), mod), [0.0])
        # Simulate 400 individuals with 20% chromosome frequency (36% diploid carriers) under 50% missingness
        n = 400
        z1 = rng.random(n) < 0.20
        z2 = rng.random(n) < 0.20
        p_draw = 0.5 * (theta[z1.astype(int)] + theta[z2.astype(int)])
        draws = (rng.random((n, 4)) < p_draw).astype(np.int8)
        draws[rng.random((n, 4)) < 0.50] = -1
        pi_hat = rec.em_frequency_subset(draws, mod)
        self.assertAlmostEqual(float(pi_hat[0]), 0.20, delta=0.05)


if __name__ == "__main__":
    unittest.main()
