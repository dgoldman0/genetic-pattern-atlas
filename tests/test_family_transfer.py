"""Planted-truth unit tests for Tier 1 intact-core and Tier 2A nested external transfer."""
from __future__ import annotations

import unittest

import numpy as np

from pattern_atlas.models.family_transfer import (
    fit_core_transfer,
    fit_nested_transfer,
    score_core_transfer,
    score_nested_transfer,
)


def _sim_haplotype_draws(rng, n: int, m: int, p_bg: np.ndarray, carrier_prob: float, hap: np.ndarray, miss: float = 0.15):
    c1 = rng.random(n) < carrier_prob
    c2 = rng.random(n) < carrier_prob
    p1 = np.where(c1[:, None], hap[None, :], p_bg[None, :])
    p2 = np.where(c2[:, None], hap[None, :], p_bg[None, :])
    p = 0.5 * (p1 + p2)
    p = 0.005 + 0.99 * p
    d = (rng.random((n, m)) < p).astype(np.int8).T
    d[rng.random((m, n)) < miss] = -1
    return d


class FamilyTransferTests(unittest.TestCase):
    def test_tier1_core_recovers_planted_signal_and_rejects_null(self):
        rng = np.random.default_rng(701)
        m_full = 5
        keep = [0, 1, 3, 4]  # simulate 1 missing marker on external map
        p_bg = np.array([0.04, 0.05, 0.03, 0.04, 0.05])
        hap = np.full(m_full, 0.97)

        o_tr = _sim_haplotype_draws(rng, 1200, m_full, p_bg, 0.06, hap)
        o_val = _sim_haplotype_draws(rng, 1200, m_full, p_bg, 0.06, hap)
        o_ext = _sim_haplotype_draws(rng, 1500, m_full, p_bg, 0.06, hap)[keep]
        # Independent null external cohort (unlinked markers at same marginal frequencies)
        p_marg = 0.06 * hap + 0.94 * p_bg
        o_null = (rng.random((len(keep), 1500)) < p_marg[keep, None]).astype(np.int8)
        o_null[rng.random(o_null.shape) < 0.15] = -1

        bg_val = np.broadcast_to(p_marg[keep, None], (len(keep), 1200)).copy()
        bg_ext = np.broadcast_to(p_marg[keep, None], (len(keep), 1500)).copy()
        strata = np.arange(1500) % 30

        fit = fit_core_transfer(o_tr, o_val, bg_val, p_bg, keep, keep)
        res_real = score_core_transfer(o_ext, bg_ext, fit, strata)
        res_null = score_core_transfer(o_null, bg_ext, fit, strata)

        self.assertTrue(res_real["sufficient"])
        self.assertTrue(res_real["all_cuts_pos"])
        self.assertGreater(res_real["vs_background"]["nats"], 100.0)
        self.assertGreater(res_real["vs_single"]["nats"], 20.0)
        self.assertLess(res_real["p"], 1e-4)
        self.assertGreater(res_null["p"], 0.05)

    def test_tier2a_nested_subclade_recovers_asymmetry_and_rival_branch_flag(self):
        rng = np.random.default_rng(702)
        p_c = np.array([0.05, 0.05, 0.05])
        p_d = 0.005

        def sim_nested(n):
            # 12% chromosomes carry ancestral core C; 40% of C chromosomes also carry derived D
            def draw_copy():
                has_c = rng.random(n) < 0.12
                has_d = has_c & (rng.random(n) < 0.40)
                x_c = np.where(has_c[:, None], 0.97, p_c[None, :])
                x_d = np.where(has_d, 0.97, p_d)
                return x_c, x_d

            c1, d1 = draw_copy()
            c2, d2 = draw_copy()
            oc = (rng.random((n, 3)) < 0.5 * (c1 + c2)).astype(np.int8).T
            od = (rng.random(n) < 0.5 * (d1 + d2)).astype(np.int8)
            oc[rng.random(oc.shape) < 0.12] = -1
            od[rng.random(od.shape) < 0.12] = -1
            return oc, od

        oc_tr, od_tr = sim_nested(1500)
        oc_ext, od_ext = sim_nested(2000)
        bgc_tr = np.full((3, 1500), 0.16)
        bgc_ext = np.full((3, 2000), 0.16)
        bgd_ext = np.full(2000, 0.05)
        strata = np.arange(2000) % 35

        fit = fit_nested_transfer(oc_tr, od_tr, bgc_tr, p_c, [0, 1, 2])
        res = score_nested_transfer(oc_ext, od_ext, bgc_ext, bgd_ext, fit, strata)

        self.assertTrue(res["sufficient"])
        self.assertGreater(res["chrom_containment"], 0.70)
        self.assertGreater(res["fwd_vs_bg"]["nats"], 15.0)
        self.assertGreater(res["rev_vs_bg"]["nats"], 40.0)
        self.assertLess(res["p"], 1e-4)
        self.assertTrue(res["rival_branch_candidate"])

        # Shuffled extension D fails completely
        od_shuf = od_ext.copy()
        rng.shuffle(od_shuf)
        res_null = score_nested_transfer(oc_ext, od_shuf, bgc_ext, bgd_ext, fit, strata)
        self.assertGreater(res_null["p"], 0.05)


if __name__ == "__main__":
    unittest.main()
