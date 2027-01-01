"""Synthetic planted-truth unit tests for `pattern_atlas.models.kin_repair` (Module C)."""
from __future__ import annotations

import unittest

import numpy as np

from pattern_atlas.models.kin_repair import (
    bernoulli_brier,
    bernoulli_logloss,
    block_het_pair_phase_concordance,
    classify_sibling_copy_groups,
    combine_focal_em_and_kin,
    component_cluster_bootstrap_diff,
    coparent_conditioned_parent_posterior,
    copy_state_parent_posterior,
    diploid_genotype_brier_3state,
    diploid_het_brier,
    exchangeable_parent_posterior,
    flank_opposite_copy_check,
    ordered_two_copy_parent_posterior,
)


class KinRepairModelTests(unittest.TestCase):
    def test_mendelian_parental_block_recovery_beats_best_child_and_unrelated(self):
        rng = np.random.default_rng(101)
        n_fam, m, k = 120, 80, 4
        brier_ref = brier_unrel = brier_best = brier_pool = 0.0
        brier_gap_ref = brier_gap_pool = 0.0
        n_sites = n_gap = 0

        for _ in range(n_fam):
            p = rng.uniform(0.05, 0.45, size=m)
            # Diploid parent (gA, gB) + random co-parent per child
            gA = rng.binomial(1, p)
            gB = rng.binomial(1, p)
            y_parent = np.where(rng.random(m) < 0.5, gA, gB).astype(np.float64)

            child_draws = np.full((k, m), -1, dtype=np.int8)
            unrel_draws = np.full((k, m), -1, dtype=np.int8)
            for c in range(k):
                par_copy = gA if (c % 2 == 0) else gB
                other_copy = rng.binomial(1, p)
                raw_c = np.where(rng.random(m) < 0.5, par_copy, other_copy)
                obs_c = rng.random(m) < 0.65
                child_draws[c, obs_c] = raw_c[obs_c]
                raw_u = rng.binomial(1, p)
                obs_u = rng.random(m) < 0.65
                unrel_draws[c, obs_u] = raw_u[obs_u]

            best_k = int(np.argmax((child_draws >= 0).sum(axis=1)))
            pred_best, _ = exchangeable_parent_posterior(child_draws[best_k : best_k + 1], p)
            pred_pool, _ = exchangeable_parent_posterior(child_draws, p)
            pred_unrel, _ = exchangeable_parent_posterior(unrel_draws, p)

            brier_ref += float(bernoulli_brier(p, y_parent).sum())
            brier_unrel += float(bernoulli_brier(pred_unrel, y_parent).sum())
            brier_best += float(bernoulli_brier(pred_best, y_parent).sum())
            brier_pool += float(bernoulli_brier(pred_pool, y_parent).sum())
            n_sites += m

            gap = (child_draws[best_k] < 0) & (child_draws >= 0).any(axis=0)
            if gap.any():
                brier_gap_ref += float(bernoulli_brier(p[gap], y_parent[gap]).sum())
                brier_gap_pool += float(bernoulli_brier(pred_pool[gap], y_parent[gap]).sum())
                n_gap += int(gap.sum())

        self.assertLess(brier_pool / n_sites, brier_best / n_sites)
        self.assertLess(brier_best / n_sites, brier_ref / n_sites)
        self.assertGreater(brier_unrel / n_sites, brier_ref / n_sites)
        self.assertLess(brier_gap_pool / n_gap, brier_gap_ref / n_gap)

    def test_coparent_conditioning_improves_over_unconditioned_pooling(self):
        rng = np.random.default_rng(202)
        n_fam, m, k = 150, 60, 4
        b_uncond = b_cond = b_cond_copy = 0.0
        ll_uncond = ll_cond = 0.0

        for _ in range(n_fam):
            p = rng.uniform(0.10, 0.45, size=m)
            uA, uB = rng.binomial(1, p), rng.binomial(1, p)
            vA, vB = rng.binomial(1, p), rng.binomial(1, p)
            y_u = np.where(rng.random(m) < 0.5, uA, uB).astype(np.float64)
            cp_draw = np.where(rng.random(m) < 0.5, vA, vB).astype(np.int8)

            child_draws = np.full((k, m), -1, dtype=np.int8)
            true_groups = []
            for c in range(k):
                u_copy = uA if c < 2 else uB
                v_copy = vA if (c % 2 == 0) else vB
                true_groups.append("best" if c == 0 else ("same_copy" if c < 2 else "opp_copy"))
                raw_c = np.where(rng.random(m) < 0.5, u_copy, v_copy)
                obs_c = rng.random(m) < 0.80
                child_draws[c, obs_c] = raw_c[obs_c]

            p_uncond, _ = exchangeable_parent_posterior(child_draws, p)
            p_cond, _ = coparent_conditioned_parent_posterior(child_draws, cp_draw, p, copy_groups=None)
            p_cond_cp, _ = coparent_conditioned_parent_posterior(child_draws, cp_draw, p, copy_groups=true_groups, switch_prob=0.05)

            b_uncond += float(bernoulli_brier(p_uncond, y_u).sum())
            b_cond += float(bernoulli_brier(p_cond, y_u).sum())
            b_cond_copy += float(bernoulli_brier(p_cond_cp, y_u).sum())
            ll_uncond += float(bernoulli_logloss(p_uncond, y_u).sum())
            ll_cond += float(bernoulli_logloss(p_cond, y_u).sum())

        self.assertLess(b_cond, b_uncond)
        self.assertLess(ll_cond, ll_uncond)
        self.assertLessEqual(b_cond_copy, b_cond + 1e-3)

    def test_sibling_copy_classification_and_flank_opposite_copy_abstention(self):
        rng = np.random.default_rng(303)
        m = 120
        p = np.full(m, 0.35)
        # Same-copy pair (IBD=1, 1 shared copy + 1 independent copy) vs opposite-copy unrelated pair (IBD=0)
        shared = rng.binomial(1, p)
        focal = np.where(rng.random(m) < 0.5, shared, rng.binomial(1, p)).astype(np.int8)
        same_rel = np.where(rng.random(m) < 0.5, shared, rng.binomial(1, p)).astype(np.int8)
        opp_rel = rng.binomial(1, p).astype(np.int8)

        chk_same = flank_opposite_copy_check(focal, same_rel, p, min_shared=20, max_mismatch_ratio=0.75)
        chk_opp = flank_opposite_copy_check(focal, opp_rel, p, min_shared=20, max_mismatch_ratio=0.75)
        self.assertTrue(chk_same["compatible"])
        self.assertFalse(chk_same["abstained"])
        self.assertFalse(chk_opp["compatible"])
        self.assertTrue(chk_opp["abstained"])

        groups = classify_sibling_copy_groups(np.stack([focal, same_rel, opp_rel], axis=0), p, best_idx=0)
        self.assertEqual(groups[0], "best")
        self.assertEqual(groups[1], "same_copy")
        self.assertEqual(groups[2], "opp_copy")

        # Verify copy_state_parent_posterior returns well-formed probabilities
        pred, post_z = copy_state_parent_posterior(np.stack([focal, same_rel, opp_rel], axis=0), groups, p)
        self.assertEqual(pred.shape, (m,))
        np.testing.assert_allclose(post_z.sum(axis=0), 1.0, atol=1e-9)

    def test_ibd_kin_fusion_improves_masked_core_while_unrelated_does_not(self):
        rng = np.random.default_rng(404)
        n_trials = 1000
        p_site = 0.04
        b_em = b_ibd = b_unrel = 0.0
        # Calibrated mixture: 50% carriers (shared copy = 1) and 50% non-carriers (shared copy = 0),
        # so calibrated focal_em before seeing relative is 0.5*(0.5 + 0.5*p_site) + 0.5*p_site = 0.28.
        focal_em_prob = 0.5 * (0.5 + 0.5 * p_site) + 0.5 * p_site
        for i in range(n_trials):
            shared_copy = 1 if (i % 2 == 0) else 0
            focal_other = rng.binomial(1, p_site)
            y_focal = float(shared_copy if rng.random() < 0.5 else focal_other)
            rel_draw = int(shared_copy if rng.random() < 0.5 else rng.binomial(1, p_site))
            unrel_draw = int(rng.binomial(1, p_site))
            p_ibd = combine_focal_em_and_kin(focal_em_prob, [rel_draw], p_site, sharing_prob=1.0)
            p_unrel = combine_focal_em_and_kin(focal_em_prob, [unrel_draw], p_site, sharing_prob=1.0)
            b_em += (focal_em_prob - y_focal) ** 2
            b_ibd += (p_ibd - y_focal) ** 2
            b_unrel += (p_unrel - y_focal) ** 2
        self.assertLess(b_ibd, b_em)
        self.assertGreater(b_unrel, b_em)

    def test_component_cluster_bootstrap_detects_gain_and_null(self):
        # 20 independent components where model A consistently beats model B
        comp_gain = {i: (0.060 * 100, 0.066 * 100, 100) for i in range(20)}
        res = component_cluster_bootstrap_diff(comp_gain, n_boot=500, seed_label="gain")
        self.assertEqual(res["n_components"], 20)
        self.assertEqual(res["comp_wins_a"], 20)
        self.assertLess(res["p_a_lt_b"], 0.01)
        self.assertLess(res["comp_eq_diff"], 0.0)

        # Balanced null: 10 win, 10 lose symmetrically
        comp_null = {i: ((0.060 if i < 10 else 0.066) * 100, 0.063 * 100, 100) for i in range(20)}
        res_null = component_cluster_bootstrap_diff(comp_null, n_boot=500, seed_label="null")
        self.assertGreater(res_null["p_a_lt_b"], 0.20)

    def test_diploid_two_copy_phasing_breaks_marginal_symmetry_tie(self):
        rng = np.random.default_rng(606)
        n_blocks, m = 120, 80
        b3_exch = b3_copy = bhet_exch = bhet_copy = 0.0
        conc_copy = tot_copy = conc_exch = tot_exch = 0
        for _ in range(n_blocks):
            p = rng.uniform(0.15, 0.45, size=m)
            uA, uB = rng.binomial(1, p).astype(np.int8), rng.binomial(1, p).astype(np.int8)
            vA, vB = rng.binomial(1, p).astype(np.int8), rng.binomial(1, p).astype(np.int8)
            z_true = uA + uB
            cp_draw = np.where(rng.random(m) < 0.5, vA, vB).astype(np.int8)
            # Two opposite-copy children (child 0 gets uA, child 1 gets uB)
            c0 = np.where(rng.random(m) < 0.5, uA, vA).astype(np.int8)
            c1 = np.where(rng.random(m) < 0.5, uB, vB).astype(np.int8)
            ch = np.stack([c0, c1], axis=0)

            _, pz_exch, po_exch = ordered_two_copy_parent_posterior(ch, None, p, coparent_draw=cp_draw)
            _, pz_copy, po_copy = ordered_two_copy_parent_posterior(
                ch, ["best", "opp_copy"], p, coparent_draw=cp_draw, switch_prob=0.05
            )
            b3_exch += float(diploid_genotype_brier_3state(pz_exch, z_true).sum())
            b3_copy += float(diploid_genotype_brier_3state(pz_copy, z_true).sum())
            bhet_exch += float(diploid_het_brier(pz_exch, z_true).sum())
            bhet_copy += float(diploid_het_brier(pz_copy, z_true).sum())

            het = z_true == 1
            if int(het.sum()) >= 2:
                cc, tt = block_het_pair_phase_concordance(po_copy[:, het], uA[het], min_conf=0.05)
                conc_copy += cc
                tot_copy += tt
                ce, te = block_het_pair_phase_concordance(po_exch[:, het], uA[het], min_conf=0.05)
                conc_exch += ce
                tot_exch += te

        self.assertLess(b3_copy, b3_exch)
        self.assertLess(bhet_copy, bhet_exch)
        self.assertEqual(tot_exch, 0)  # Exchangeable is identically symmetric (phi == 0.5 -> zero phased pairs)
        self.assertGreater(tot_copy, 500)
        self.assertGreater(conc_copy / tot_copy, 0.78)


if __name__ == "__main__":
    unittest.main()
