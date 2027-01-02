"""Planted-truth unit tests for three-layer densified + kin-assisted pattern recognition."""
from __future__ import annotations

import unittest

import numpy as np

from pattern_atlas.models.integrated_recognition import (
    binary_roc_auc,
    branch_posterior_from_ll,
    calibrate_ld_temperature,
    fit_branch_marker_probs,
    kin_assisted_branch_posterior,
    multiclass_brier_and_logloss,
    raw_branch_logliks,
    recall_at_max_fpr,
)


class IntegratedRecognitionTests(unittest.TestCase):
    def test_densification_and_copy_gated_kin_lift_sparse_recognition(self):
        rng = np.random.default_rng(301)
        M = 40
        # Planted Branch A = 1s (p=0.90), Branch B = 0s (p=0.10), Neither = mixed (p=0.50)
        p_true_a = np.full(M, 0.90)
        p_true_b = np.full(M, 0.10)
        p_true_n = np.full(M, 0.50)

        def sim_draws(p, n, miss=0.1):
            d = (rng.random((M, n)) < p[:, None]).astype(np.int8)
            d[rng.random((M, n)) < miss] = -1
            return d

        tr_a = sim_draws(p_true_a, 120)
        tr_b = sim_draws(p_true_b, 120)
        tr_n = sim_draws(p_true_n, 240)
        fit = fit_branch_marker_probs(tr_a, tr_b, tr_n)

        # Calibrate LD temperature on independent validation draws
        val_d = np.concatenate([sim_draws(p_true_a, 40), sim_draws(p_true_b, 40), sim_draws(p_true_n, 80)], axis=1)
        val_y = np.array([0] * 40 + [1] * 40 + [2] * 80, dtype=np.int64)
        tau = calibrate_ld_temperature(raw_branch_logliks(val_d, fit["p_a"], fit["p_b"], fit["p_n"]), val_y, fit["priors"])
        self.assertGreater(tau, 0.0)

        # Ultra-sparse focal (95% missing -> ~2 markers observed) with a compatible relative sharing truth
        n_test = 150
        y_test = np.array([0] * 50 + [1] * 50 + [2] * 50, dtype=np.int64)
        focal_d = np.concatenate([
            sim_draws(p_true_a, 50, miss=0.95),
            sim_draws(p_true_b, 50, miss=0.95),
            sim_draws(p_true_n, 50, miss=0.95),
        ], axis=1)
        # Compatible relative shares branch 50% of the time, background 50% of the time (exact Mendelian single copy)
        rel_compat_d = np.empty_like(focal_d)
        rel_opp_d = np.empty_like(focal_d)
        for i in range(n_test):
            shared = rng.random() < 0.5
            p_f = p_true_a if y_test[i] == 0 else (p_true_b if y_test[i] == 1 else p_true_n)
            p_rel = p_f if shared else p_true_n
            rel_compat_d[:, i] = sim_draws(p_rel, 1, miss=0.2)[:, 0]
            # Opposite-copy relative carries opposite branch (adversarial mis-transfer test!)
            p_opp = p_true_b if y_test[i] == 0 else (p_true_a if y_test[i] == 1 else p_true_a)
            rel_opp_d[:, i] = sim_draws(p_opp, 1, miss=0.2)[:, 0]

        ll_f = raw_branch_logliks(focal_d, fit["p_a"], fit["p_b"], fit["p_n"])
        ll_rc = raw_branch_logliks(rel_compat_d, fit["p_a"], fit["p_b"], fit["p_n"])
        ll_ro = raw_branch_logliks(rel_opp_d, fit["p_a"], fit["p_b"], fit["p_n"])

        p_meas = branch_posterior_from_ll(ll_f, fit["priors"], tau)
        p_kin_compat = np.stack([
            kin_assisted_branch_posterior(ll_f[:, i], [ll_rc[:, i]], [0.5], fit["priors"], tau)
            for i in range(n_test)
        ], axis=1)
        p_kin_ungated_opp = np.stack([
            kin_assisted_branch_posterior(ll_f[:, i], [ll_ro[:, i]], [0.5], fit["priors"], tau)
            for i in range(n_test)
        ], axis=1)
        p_kin_gated_opp = np.stack([
            kin_assisted_branch_posterior(ll_f[:, i], [ll_ro[:, i]], [0.0], fit["priors"], tau)
            for i in range(n_test)
        ], axis=1)

        b_meas, l_meas = multiclass_brier_and_logloss(p_meas, y_test)
        b_compat, l_compat = multiclass_brier_and_logloss(p_kin_compat, y_test)
        b_ung_opp, _ = multiclass_brier_and_logloss(p_kin_ungated_opp, y_test)
        b_gat_opp, _ = multiclass_brier_and_logloss(p_kin_gated_opp, y_test)

        # Compatible kin improves sparse focal Brier & log-loss; ungated opposite-copy kin hurts; gating protects focal
        self.assertLess(b_compat, b_meas)
        self.assertLess(l_compat, l_meas)
        self.assertGreater(b_ung_opp, b_meas)
        self.assertAlmostEqual(b_gat_opp, b_meas, places=10)

        # AUC and FPR-controlled recall improve with compatible kin
        auc_meas = binary_roc_auc(p_meas[0], (y_test == 0).astype(np.int8))
        auc_compat = binary_roc_auc(p_kin_compat[0], (y_test == 0).astype(np.int8))
        self.assertGreater(auc_compat, auc_meas)
        rec, fpr = recall_at_max_fpr(p_kin_compat[0], (y_test == 0).astype(np.int8), max_fpr=0.05)
        self.assertLessEqual(fpr, 0.05 + 1e-12)
        self.assertGreater(rec, 0.3)


if __name__ == "__main__":
    unittest.main()
