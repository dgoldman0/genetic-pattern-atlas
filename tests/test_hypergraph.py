"""Planted-truth unit tests for exact 8-state weighted hypergraph models and morphology metrics."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import unittest

import numpy as np

from pattern_atlas.models.hypergraph import (
    PHI_3,
    STATES_3,
    clustered_sign_flip_test,
    fit_single_locus_marginal_logistic,
    fit_triple_loglinear,
    heldout_triple_score_test,
    naive_standardized_coskewness,
    posterior_to_llr,
    predict_single_locus_eta,
    score_triple_loglinear,
    weighted_hypergraph_morphology,
)


def _simulate_ancient_reads_from_binary(
    rng: np.random.Generator,
    g: np.ndarray,
    *,
    cf_range: tuple[float, float] = (0.15, 1.0),
    n_markers: int = 16,
    p_alt_carrier: float = 0.45,
    p_alt_bg: float = 0.04,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Simulate pseudohaploid noisy reads + exact Bayes two-copy-like posteriors under variable coverage."""
    n = len(g)
    cf = rng.uniform(cf_range[0], cf_range[1], size=n)
    n_obs = np.maximum(1, np.round(cf * n_markers).astype(int))
    # True carrier draw probability vs background
    prob = np.where(g > 0.5, p_alt_carrier, p_alt_bg)
    k_alt = rng.binomial(n_obs, prob)
    # Exact log-likelihood ratio of the simulated reads
    llr_true = (
        k_alt * math.log(p_alt_carrier / p_alt_bg)
        + (n_obs - k_alt) * math.log((1.0 - p_alt_carrier) / (1.0 - p_alt_bg))
    )
    pi_uncond = float(np.clip(g.mean(), 1e-3, 1.0 - 1e-3))
    logit_pi = math.log(pi_uncond / (1.0 - pi_uncond))
    post = 1.0 / (1.0 + np.exp(-np.clip(logit_pi + llr_true, -25.0, 25.0)))
    obs = np.ones(n, dtype=bool)
    return post, obs, pi_uncond


def _sample_triple_ising(
    rng: np.random.Generator,
    eta_3: np.ndarray,
    j_vec: tuple[float, float, float],
    k_val: float,
) -> np.ndarray:
    """Sample exact binary genotypes (N, 3) from the 8-state Ising + 3-body model."""
    theta = np.array([0.0, 0.0, 0.0, j_vec[0], j_vec[1], j_vec[2], k_val], dtype=np.float64)
    u = eta_3 @ STATES_3.T + (PHI_3 @ theta)[None, :]
    u -= np.max(u, axis=1, keepdims=True)
    probs = np.exp(u)
    probs /= probs.sum(axis=1, keepdims=True)
    cdf = np.cumsum(probs, axis=1)
    r = rng.random(len(eta_3))[:, None]
    idx = np.clip((r > cdf).sum(axis=1), 0, 7)
    return STATES_3[idx]


class HypergraphModelTests(unittest.TestCase):
    def test_null_pure_pairwise_skewed_variable_coverage_no_false_positive(self):
        """Pure pairwise Ising (K=0) with rare carriers and variable coverage must NOT fire M_tri,
        even though naive raw coskewness is strongly positive."""
        rng = np.random.default_rng(202601)
        n_trials = 40
        n_cat = 2000
        n_held = 1200
        delta_lls = []
        z_ks = []
        naive_coskews = []

        for _ in range(n_trials):
            n_tot = n_cat + n_held
            # Rare marginal frequency (~10%) + strong pairwise LD (J = +1.8), ZERO 3-way interaction
            eta_true = np.full((n_tot, 3), -2.5, dtype=np.float64)
            g = _sample_triple_ising(rng, eta_true, (1.8, 1.8, 1.2), k_val=0.0)
            posts = np.zeros((n_tot, 3), dtype=np.float64)
            llrs = np.zeros((n_tot, 3), dtype=np.float64)
            for k in range(3):
                p_k, obs_k, pi_k = _simulate_ancient_reads_from_binary(rng, g[:, k], cf_range=(0.15, 1.0))
                posts[:, k] = p_k
                llrs[:, k] = posterior_to_llr(p_k, obs_k, pi_k)

            # Demonstrate naive coskewness falsely fires strongly > 0 on pure pairwise rare data
            ck = naive_standardized_coskewness(posts[n_cat:, 0], posts[n_cat:, 1], posts[n_cat:, 2])
            assert ck is not None
            naive_coskews.append(ck)

            # Fit 1-locus baselines strictly on catalog
            eta_hat = np.zeros((n_tot, 3), dtype=np.float64)
            for k in range(3):
                b = fit_single_locus_marginal_logistic(llrs[:n_cat, k], None)
                eta_hat[:, k] = predict_single_locus_eta(b, None, n_tot)

            fit = fit_triple_loglinear(llrs[:n_cat], eta_hat[:n_cat], lam=1.0)
            scored = score_triple_loglinear(llrs[n_cat:], eta_hat[n_cat:], fit)
            ht = heldout_triple_score_test(llrs[n_cat:], eta_hat[n_cat:], lam=1.0)
            self.assertTrue(fit["converged"])
            self.assertGreater(scored["delta_ll_pair"], 20.0)
            delta_lls.append(scored["delta_ll_tri"])
            z_ks.append(ht["z_k"])

        # Naive coskewness is strongly positive (> +0.25) under pure pairwise rare LD!
        self.assertGreater(float(np.mean(naive_coskews)), 0.25)
        # Our exact 8-state held-out delta_LL_tri stays <= 0 on average (no spurious gain)
        self.assertLessEqual(float(np.mean(delta_lls)), 0.15)
        # Sandwich z_K false positive rate at |z| >= 2.5 is well-controlled (<= 5% expected; allow small Monte Carlo margin)
        fpr = float(np.mean(np.abs(np.array(z_ks)) >= 2.5))
        self.assertLessEqual(fpr, 0.08)

    def test_null_smooth_pc_ancestry_plus_pairwise_absorbed_by_m0_and_mpair(self):
        """Smooth PC1..PC5 ancestry plus pairwise LD (K=0) yields zero 3-way gain."""
        rng = np.random.default_rng(202602)
        n_cat, n_held = 2500, 1500
        n_tot = n_cat + n_held
        pcs = rng.normal(0.0, 1.0, size=(n_tot, 5))
        betas = np.array([
            [1.1, -0.6, 0.3, 0.0, 0.0],
            [0.9, 0.5, -0.4, 0.2, 0.0],
            [1.0, -0.2, 0.5, -0.3, 0.2],
        ])
        eta_true = -1.6 + pcs @ betas.T
        g = _sample_triple_ising(rng, eta_true, (1.2, 1.0, 0.8), k_val=0.0)
        llrs = np.zeros((n_tot, 3), dtype=np.float64)
        eta_hat = np.zeros((n_tot, 3), dtype=np.float64)
        for k in range(3):
            p_k, obs_k, pi_k = _simulate_ancient_reads_from_binary(rng, g[:, k], cf_range=(0.25, 1.0))
            llrs[:, k] = posterior_to_llr(p_k, obs_k, pi_k)
            b = fit_single_locus_marginal_logistic(llrs[:n_cat, k], pcs[:n_cat], lam=1.0)
            eta_hat[:, k] = predict_single_locus_eta(b, pcs, n_tot)

        fit = fit_triple_loglinear(llrs[:n_cat], eta_hat[:n_cat], lam=1.0)
        scored = score_triple_loglinear(llrs[n_cat:], eta_hat[n_cat:], fit)
        ht = heldout_triple_score_test(llrs[n_cat:], eta_hat[n_cat:], lam=1.0)
        self.assertGreater(scored["delta_ll_pair"], 15.0)
        self.assertLess(scored["delta_ll_tri"], 1.0)
        self.assertLess(abs(ht["z_k"]), 2.5)

    def test_positive_synergistic_and_exclusive_hollow_triangle_recovery(self):
        """Planted synergistic (K=+2.4) and hollow-triangle exclusive (K=-2.4) hyperedges
        both beat M_pair on held-out LL with exact recovered signs and strong z_K."""
        for k_true, expected_sign in ((2.4, 1.0), (-2.4, -1.0)):
            with self.subTest(k_true=k_true):
                rng = np.random.default_rng(202603 if k_true > 0 else 202604)
                n_cat, n_held = 2500, 1500
                n_tot = n_cat + n_held
                # Moderate frequencies so both positive and negative 3-way shifts are powered
                eta_true = np.full((n_tot, 3), -1.0 if k_true > 0 else -0.4, dtype=np.float64)
                g = _sample_triple_ising(rng, eta_true, (0.9, 0.9, 0.9), k_val=k_true)
                llrs = np.zeros((n_tot, 3), dtype=np.float64)
                eta_hat = np.zeros((n_tot, 3), dtype=np.float64)
                for k in range(3):
                    p_k, obs_k, pi_k = _simulate_ancient_reads_from_binary(rng, g[:, k], cf_range=(0.35, 1.0))
                    llrs[:, k] = posterior_to_llr(p_k, obs_k, pi_k)
                    b = fit_single_locus_marginal_logistic(llrs[:n_cat, k], None)
                    eta_hat[:, k] = predict_single_locus_eta(b, None, n_tot)

                fit = fit_triple_loglinear(llrs[:n_cat], eta_hat[:n_cat], lam=1.0)
                scored = score_triple_loglinear(llrs[n_cat:], eta_hat[n_cat:], fit)
                ht = heldout_triple_score_test(llrs[n_cat:], eta_hat[n_cat:], lam=1.0)
                self.assertGreater(scored["delta_ll_tri"], 5.0)
                self.assertGreater(fit["k_tri"] * expected_sign, 0.8)
                self.assertGreater(ht["k_held"] * expected_sign, 0.8)
                self.assertGreater(ht["z_k"] * expected_sign, 3.0)

    def test_positive_discrete_endogamous_subcluster_beyond_smooth_pcs(self):
        """A discrete 10% sub-population carrying all 3 unlinked alleles on top of smooth PCs
        creates positive 3-way excess beyond M_pair + PCs."""
        rng = np.random.default_rng(202605)
        n_cat, n_held = 3000, 1800
        n_tot = n_cat + n_held
        pcs = rng.normal(0.0, 1.0, size=(n_tot, 4))
        sub = rng.random(n_tot) < 0.10
        g = np.zeros((n_tot, 3), dtype=np.float64)
        for k in range(3):
            p_bg = 1.0 / (1.0 + np.exp(-(-2.2 + 0.5 * pcs[:, k])))
            p_eff = np.where(sub, 0.85, p_bg)
            g[:, k] = (rng.random(n_tot) < p_eff).astype(np.float64)

        llrs = np.zeros((n_tot, 3), dtype=np.float64)
        eta_hat = np.zeros((n_tot, 3), dtype=np.float64)
        for k in range(3):
            p_k, obs_k, pi_k = _simulate_ancient_reads_from_binary(rng, g[:, k], cf_range=(0.4, 1.0))
            llrs[:, k] = posterior_to_llr(p_k, obs_k, pi_k)
            b = fit_single_locus_marginal_logistic(llrs[:n_cat, k], pcs[:n_cat], lam=1.0)
            eta_hat[:, k] = predict_single_locus_eta(b, pcs, n_tot)

        fit = fit_triple_loglinear(llrs[:n_cat], eta_hat[:n_cat], lam=1.0)
        scored = score_triple_loglinear(llrs[n_cat:], eta_hat[n_cat:], fit)
        ht = heldout_triple_score_test(llrs[n_cat:], eta_hat[n_cat:], lam=1.0)
        self.assertGreater(scored["delta_ll_tri"], 5.0)
        self.assertGreater(fit["k_tri"], 0.5)
        self.assertGreater(ht["z_k"], 3.0)

    def test_morphology_invariants_and_bounds(self):
        """Verify scale invariance of centralization, high modularity on 2-block graph,
        low effective rank on monolithic block, and exact zero-weight stability."""
        # 6-node 2-block modular graph
        w_mod = np.array([
            [0.0, 0.8, 0.8, 0.05, 0.05, 0.05],
            [0.8, 0.0, 0.8, 0.05, 0.05, 0.05],
            [0.8, 0.8, 0.0, 0.05, 0.05, 0.05],
            [0.05, 0.05, 0.05, 0.0, 0.8, 0.8],
            [0.05, 0.05, 0.05, 0.8, 0.0, 0.8],
            [0.05, 0.05, 0.05, 0.8, 0.8, 0.0],
        ])
        m1 = weighted_hypergraph_morphology(w_mod, is_zeta=True, k_values=np.array([1.2, -0.4, 0.6]))
        m2 = weighted_hypergraph_morphology(3.0 * w_mod, is_zeta=True)
        self.assertGreater(m1["modularity_q"], 0.35)
        self.assertAlmostEqual(m1["centralization"], 0.0, places=6)
        self.assertAlmostEqual(m1["centralization"], m2["centralization"], places=6)
        self.assertAlmostEqual(m1["synergy_k_pos"], 0.6, places=6)
        self.assertAlmostEqual(m1["hollow_k_neg"], 0.4 / 3.0, places=6)

        # Star graph has high centralization; monolithic strong clique has low effective rank
        w_star = np.zeros((6, 6), dtype=np.float64)
        w_star[0, 1:] = w_star[1:, 0] = 0.7
        ms1 = weighted_hypergraph_morphology(w_star, is_zeta=True)
        ms2 = weighted_hypergraph_morphology(2.5 * w_star, is_zeta=True)
        self.assertAlmostEqual(ms1["centralization"], 0.4, places=6)
        self.assertAlmostEqual(ms1["centralization"], ms2["centralization"], places=6)

        w_mono = np.full((6, 6), 3.0, dtype=np.float64)
        np.fill_diagonal(w_mono, 0.0)
        w_zero = np.zeros((6, 6), dtype=np.float64)
        m_mono = weighted_hypergraph_morphology(w_mono, is_zeta=True)
        m_zero = weighted_hypergraph_morphology(w_zero, is_zeta=True)
        self.assertLess(m_mono["effective_rank"], 0.25)
        self.assertAlmostEqual(m_zero["effective_rank"], 1.0, places=6)

    def test_clustered_sign_flip_detects_signal_and_respects_null(self):
        rng = np.random.default_rng(202606)
        clusters = np.repeat(np.arange(80), 4)
        pos = rng.normal(0.5, 0.4, size=320)
        res_pos = clustered_sign_flip_test(pos, clusters, n_perm=399, seed_token="pos")
        self.assertGreater(res_pos["total"], 0.0)
        self.assertLessEqual(res_pos["p_one_sided_pos"], 0.01)

        p_nulls = []
        for rep in range(30):
            null = rng.normal(0.0, 1.0, size=320)
            res_null = clustered_sign_flip_test(null, clusters, n_perm=199, seed_token=f"null-{rep}")
            self.assertEqual(res_null["n_clusters"], 80)
            p_nulls.append(res_null["p_two_sided"])
        self.assertGreater(float(np.mean(p_nulls)), 0.30)
        self.assertLessEqual(float(np.mean(np.array(p_nulls) <= 0.05)), 0.15)

    def test_archived_hypergraph_pins_and_decisions(self):
        root = Path(__file__).resolve().parents[1]
        design = root / "audits" / "HYPERGRAPH_DESIGN.md"
        report_json = root / "audits" / "hypergraph.json"
        self.assertTrue(design.exists() and report_json.exists())
        design_sha = hashlib.sha256(design.read_bytes()).hexdigest()
        payload = json.loads(report_json.read_text(encoding="utf-8"))
        self.assertEqual(payload["pins"]["design_sha256"], design_sha)
        self.assertEqual(
            payload["pins"]["store_manifest"],
            "91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41",
        )
        self.assertEqual(
            payload["pins"]["hierarchical_json_sha256"],
            "c1932ca844d86460759d95fad50d5dc6f0454023b3ccef6d39896755735c4168",
        )
        for scope in ("WestEurasia", "Global"):
            h1a = payload["module_h1_cis"][scope]["h1a_cis_higher_order"]
            self.assertEqual(h1a["n_eligible"], 3460)
            self.assertEqual(h1a["decision"], "NOT_MET")
            h2 = payload["module_h2_trans"][scope]
            self.assertIn(h2["h2b_tier3_decision"], ("PASS", "NOT_MET"))
            t4 = h2["h2b_tier4_escalation"]
            self.assertEqual(t4["n_escalated_from_tier3"], t4["n_evaluated_tier4"])
            self.assertLessEqual(t4["n_retained_tier4_z25"], t4["n_retained_tier4_z20"])
            self.assertLessEqual(t4["n_retained_tier4_z20"], t4["n_escalated_from_tier3"])


if __name__ == "__main__":
    unittest.main()
