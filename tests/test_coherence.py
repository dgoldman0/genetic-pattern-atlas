"""Planted-truth unit tests for autosomal pattern-coherence forensics."""
from __future__ import annotations

import unittest

import numpy as np

from pattern_atlas.models.coherence import (
    LooAccumulator,
    accumulate_loo,
    apply_ridge_residualizer,
    bh_fdr,
    fit_ridge_residualizer,
    project_model,
    robust_stratum_z,
    summarize_loo,
    three_vs_two_copy_llr,
    two_copy_loo_probs,
)
from pattern_atlas.models.recognition import TwoCopyModel, two_copy_hidden_probs, two_copy_posterior


def _simulate_draws(rng, model: TwoCopyModel, n: int, *, missing_rate: float = 0.15, extra_error: float = 0.0):
    """Simulate clean 2-copy pseudohaploid draws with optional extra symmetric error."""
    s, m = model.theta.shape
    c1 = rng.choice(s, size=n, p=model.pi)
    c2 = rng.choice(s, size=n, p=model.pi)
    mu = model.mu()
    p = 0.5 * (mu[c1] + mu[c2])
    if extra_error > 0.0:
        p = (1.0 - extra_error) * p + extra_error * (1.0 - p)
    draws = (rng.random((n, m)) < p).astype(np.int8)
    if missing_rate > 0.0:
        draws[rng.random((n, m)) < missing_rate] = -1
    return draws


def _simulate_contaminated(rng, model: TwoCopyModel, n: int, *, alpha: float = 0.25, missing_rate: float = 0.15):
    """Simulate pseudohaploid draws from a mixture of two independent diploids (4 copies)."""
    s, m = model.theta.shape
    mu = model.mu()
    c1 = rng.choice(s, size=n, p=model.pi)
    c2 = rng.choice(s, size=n, p=model.pi)
    c3 = rng.choice(s, size=n, p=model.pi)
    c4 = rng.choice(s, size=n, p=model.pi)
    p_host = 0.5 * (mu[c1] + mu[c2])
    p_cont = 0.5 * (mu[c3] + mu[c4])
    p = (1.0 - alpha) * p_host + alpha * p_cont
    draws = (rng.random((n, m)) < p).astype(np.int8)
    if missing_rate > 0.0:
        draws[rng.random((n, m)) < missing_rate] = -1
    return draws


class CoherenceModelTests(unittest.TestCase):
    def test_fast_loo_matches_brute_force_two_copy_posterior(self):
        rng = np.random.default_rng(101)
        theta = np.array([
            [0.03, 0.04, 0.02, 0.05, 0.03],
            [0.95, 0.92, 0.94, 0.91, 0.96],
            [0.05, 0.90, 0.04, 0.93, 0.88],
        ])
        pi = np.array([0.82, 0.11, 0.07])
        model = TwoCopyModel(theta=theta, pi=pi, error=0.005)
        draws = _simulate_draws(rng, model, 60, missing_rate=0.25)

        p_fast, car_fast = two_copy_loo_probs(draws, model)
        n, m = draws.shape
        for j in range(m):
            vis = [k for k in range(m) if k != j]
            sub_mod = project_model(model, np.array(vis))
            post, _ = two_copy_posterior(draws[:, vis], sub_mod)
            p_bg = np.full((n, 1), model.mu()[0, j], dtype=np.float64)
            p_ref = two_copy_hidden_probs(post, p_bg, model.theta[1:, [j]], error=model.error)[:, 0]
            car_ref = 1.0 - post[:, 0, 0]
            valid = (draws[:, j] >= 0) & ((draws >= 0).sum(axis=1) >= 2)
            np.testing.assert_allclose(p_fast[valid, j], p_ref[valid], atol=1e-10, rtol=1e-10)
            np.testing.assert_allclose(car_fast[valid, j], car_ref[valid], atol=1e-10, rtol=1e-10)
            self.assertTrue(np.isnan(p_fast[~valid, j]).all())

    def test_error_and_contamination_separate_from_clean_and_two_copy_admixture(self):
        rng = np.random.default_rng(202)
        n = 80
        acc_clean = LooAccumulator.zeros(n)
        acc_admix = LooAccumulator.zeros(n)
        acc_err = LooAccumulator.zeros(n)
        acc_cont = LooAccumulator.zeros(n)
        tri_clean = np.zeros(n)
        tri_admix = np.zeros(n)
        tri_cont = np.zeros(n)
        n_win = 200

        for _ in range(n_win):
            bg = rng.uniform(0.15, 0.35, size=10)
            h1 = np.array([0.96, 0.96, 0.96, 0.04, 0.04, 0.04, 0.04, 0.04, 0.04, 0.04])
            h2 = np.array([0.04, 0.04, 0.04, 0.96, 0.96, 0.96, 0.04, 0.04, 0.04, 0.04])
            h3 = np.array([0.04, 0.04, 0.04, 0.04, 0.04, 0.04, 0.96, 0.96, 0.96, 0.96])
            model = TwoCopyModel(theta=np.vstack([bg, h1, h2, h3]), pi=np.array([0.16, 0.28, 0.28, 0.28]), error=0.005)

            d_clean = _simulate_draws(rng, model, n, missing_rate=0.10)
            c1 = np.ones(n, dtype=int)
            c2 = rng.choice([2, 3], size=n)
            mu = model.mu()
            d_admix = (rng.random((n, 10)) < 0.5 * (mu[c1] + mu[c2])).astype(np.int8)
            d_admix[rng.random((n, 10)) < 0.10] = -1
            d_err = _simulate_draws(rng, model, n, missing_rate=0.10, extra_error=0.04)
            d_cont = _simulate_contaminated(rng, model, n, alpha=0.30, missing_rate=0.10)

            accumulate_loo(acc_clean, d_clean, model)
            accumulate_loo(acc_admix, d_admix, model)
            accumulate_loo(acc_err, d_err, model)
            accumulate_loo(acc_cont, d_cont, model)
            tri_clean += np.nan_to_num(np.maximum(0.0, three_vs_two_copy_llr(d_clean, model)), nan=0.0)
            tri_admix += np.nan_to_num(np.maximum(0.0, three_vs_two_copy_llr(d_admix, model)), nan=0.0)
            tri_cont += np.nan_to_num(np.maximum(0.0, three_vs_two_copy_llr(d_cont, model)), nan=0.0)

        s_clean = summarize_loo(acc_clean)
        s_admix = summarize_loo(acc_admix)
        s_err = summarize_loo(acc_err)
        s_cont = summarize_loo(acc_cont)

        # Clean samples stay centered near zero standardized excess
        self.assertLess(abs(float(np.mean(s_clean["z"]))), 0.6)
        # Base error and contamination elevate LOO excess surprise and high-confidence mismatch rate
        self.assertGreater(float(np.mean(s_err["z"])), float(np.mean(s_clean["z"])) + 2.5)
        self.assertGreater(float(np.mean(s_cont["z"])), float(np.mean(s_clean["z"])) + 4.5)
        self.assertGreater(float(np.mean(s_err["hi_err"])), float(np.mean(s_admix["hi_err"])) + 0.025)
        self.assertGreater(float(np.mean(s_cont["hi_err"])), float(np.mean(s_admix["hi_err"])) + 0.05)
        # Positive-part 3-distinct-template profile LLR separates contamination from BOTH clean AND 2-copy admixture
        self.assertGreater(float(np.mean(tri_cont)), float(np.mean(tri_clean)) * 1.8)
        self.assertGreater(float(np.mean(tri_cont)), float(np.mean(tri_admix)) * 1.6)
        # LOO lift degrades under contamination relative to clean
        self.assertLess(float(np.mean(s_cont["lift"])), float(np.mean(s_clean["lift"])) - 0.05)

    def test_residualization_stratum_z_and_bh_fdr(self):
        rng = np.random.default_rng(303)
        x = rng.normal(size=(200, 3))
        y = 0.5 + 1.2 * x[:, 0] - 0.8 * x[:, 1] + rng.normal(scale=0.3, size=200)
        beta, med, scale = fit_ridge_residualizer(x, y, ridge=1.0)
        resid, rz = apply_ridge_residualizer(x, y, beta, med, scale)
        self.assertLess(abs(float(np.median(rz))), 0.05)
        self.assertLess(float(np.std(resid)), 0.4)

        strata = np.array(["A"] * 60 + ["B"] * 60 + ["C"] * 10)
        vals = np.concatenate([
            rng.normal(0.0, 1.0, 60),
            rng.normal(5.0, 2.0, 60),
            rng.normal(0.0, 1.0, 10),
        ])
        vals[0] = 8.0
        sz = robust_stratum_z(vals, strata, min_stratum=25)
        self.assertGreater(sz[0], 5.0)
        self.assertLess(abs(float(np.median(sz[60:120]))), 0.1)

        q = bh_fdr(np.array([1e-5, 0.01, 0.5, np.nan]))
        self.assertLess(q[0], 1e-4)
        self.assertAlmostEqual(q[3], 1.0)

        a = LooAccumulator.zeros(4)
        b = LooAccumulator.zeros(4)
        b.calls[:] = 3
        a.add_inplace(b)
        self.assertEqual(int(a.calls.sum()), 12)


if __name__ == "__main__":
    unittest.main()
