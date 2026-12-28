"""Numerical and identifiability checks before testing with held-out historical draws."""
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from measure import draw_trial, require_pins
from connect import core, combine, classify, evidence, predictions, overlap, brier
from results import decisions


class TestExtent(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(901)
        self.c = rng.integers(0, 2, size=(4, 80))*2
        self.t = self.c[0:2]
        self.args = np.arange(80)//10, 8, np.linspace(.08, .89, 80), np.full(80, .004), np.zeros(80, bool)
        _, self.q = core(self.c, self.t, self.args)

    def test_sources(self):
        require_pins()

    def test_swapping_one_end(self):
        a, b = evidence(self.q, self.c, self.t, self.args)
        same, other = evidence(self.q[:, :, ::-1], self.c, self.t, self.args)
        assert_allclose(same, b)
        assert_allclose(other, a)
        self.assertGreater(abs(a[0]-b[0]), 1e-8)

    def test_all_contributors_reordered(self):
        _, p = core(self.c[::-1], self.t, self.args)
        assert_allclose(evidence(p, self.c[::-1], self.t, self.args),
                        evidence(self.q, self.c, self.t, self.args))
        assert_allclose(predictions(p[0], self.c[::-1], self.args),
                        predictions(self.q[0], self.c, self.args))

    def test_disconnected(self):
        q = (self.q+self.q[:, :, ::-1])/2
        a, b = evidence(q, self.c, self.t, self.args)
        assert_allclose(a, b)
        linked, reset, _ = predictions(q[0], self.c, self.args)
        assert_allclose(linked, reset)

    def test_independent_sum(self):
        ratios = np.arange(32).reshape(2, 8, 2)
        same, other = combine(self.q, ratios)
        for j in (0, 1):
            for i in range(2):
                expected = sum(self.q[i, k, t]*ratios[i, k, t^j] for k in range(8) for t in range(2))
                self.assertAlmostEqual([same, other][j][i], expected)

    def test_support(self):
        for code in [1, 3]:
            blank = np.full_like(self.t, code)
            assert_allclose(evidence(self.q, self.c, blank, self.args), 1)
            self.assertFalse(overlap(self.c, blank).any())
            self.assertEqual(brier(self.q[0], self.c, blank[0], self.args), ['.']*3)

    def test_no_orientation_without_sharing(self):
        out = classify(np.array([9., 22., 20., 1.]), np.array([.01, 1., 20., 22.]))
        assert_array_equal(out, [[False, True, True, True], [False, True, False, False],
                                 [False, False, False, True]])

    def test_predict_before_observing_query(self):
        p = predictions(self.q[0], self.c, self.args)
        for t in [np.zeros(80), 2*np.ones(80)]:
            sums = brier(self.q[0], self.c, t, self.args)
            assert_allclose(np.array(sums, float), ((p-t/2)**2).sum(1))

    def test_matched_masks_and_halves(self):
        rng = np.random.default_rng(98)
        blocks = np.arange(320)//10
        mask = rng.random((5, len(blocks))) < .8
        hap = rng.integers(2, size=(len(blocks), 30, 2))
        same, other, absent, half, replacement = draw_trial(hap, mask, blocks, rng)
        for a in [same, other, absent, half, replacement]:
            assert_array_equal(a != 3, mask)
        for a in [other, absent, half]:
            assert_array_equal(a[:-1], same[:-1])
        middle = (blocks >= 4) & (blocks < 28)
        assert_array_equal(half[:, middle], same[:, middle])
        assert_array_equal(half[:, ~middle], absent[:, ~middle])
        assert_array_equal(replacement[2:4], same[2:4])

    def test_decisions_include_failed_controls(self):
        sim = [dict(side='both', condition=k, trials=100, any_copy=n, same=x, other=y) for k,n,x,y in
               [('same',40,20,1), ('other',40,1,20), ('absent',2,1,0), ('replacement',38,17,0)]]
        self.assertEqual([d['status'] for d in decisions(sim, [])],
                         ['pass','pass','short','unresolved','unresolved'])


if __name__ == '__main__':
    unittest.main()
