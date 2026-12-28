"""Check the finite mixture against direct enumeration and transformations of toy data."""
from itertools import product
import unittest

import numpy as np
from numpy.testing import assert_allclose

from summary import thresholds
from model import ERROR, beta_quadrature
from partition import fit, integrate, scores, splits
from search import simulate


class CopyTest(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(47)
        self.c = rng.integers(4, size=(5, 50))
        self.t = rng.integers(4, size=(6, 50))
        self.args = np.arange(50)//5, 10, np.linspace(.1, .8, 50), np.full(50, .003), np.arange(50)%3 == 0

    def search(self, c, t):
        w = fit(c, *self.args)
        return scores(w, t, *self.args[:2])

    def test_split_count(self):
        z = splits(10)
        self.assertEqual(z.shape, (512, 10))
        self.assertEqual(len({tuple(r) for r in z}), 512)
        self.assertFalse(z[:, 0].any())

    def test_direct_sum(self):
        mu, var = np.array([.16]), np.array([.006])
        c = np.array([[2], [2], [0], [3], [1]])
        ev, bg, shared = integrate(c, mu, var)
        grid, pi = beta_quadrature(mu, var)
        def q(a):
            return ERROR + (1-2*ERROR)*a
        null = pi[0] @ (q(grid)**2 * (1-q(grid)))
        for i, split in enumerate(splits(len(c))):
            total, b, x = 0., 0., np.zeros(2)
            for p, m in zip(grid, pi[0]):
                for z in product((0, 1), repeat=2):
                    mass = m * p**sum(z) * (1-p)**(2-sum(z))
                    pred = q((np.array(z)+p)/2)
                    mass *= pred[split[0]] * pred[split[1]] * (1-pred[split[2]])
                    total += mass
                    b += mass*q(p)
                    x += mass*pred
            assert_allclose(ev[i, 0], np.log(total/null), atol=1e-13)
            assert_allclose(bg[i, 0], b/total)
            assert_allclose(shared[i, :, 0], x/total)

    def test_exchange_labels(self):
        for a, b in zip(self.search(self.c, self.t)[:2], self.search(self.c[::-1], self.t)[:2]):
            assert_allclose(a, b, atol=1e-12)

    def test_candidates_independent(self):
        base = self.search(self.c, self.t)[0]
        for i in range(len(self.t)):
            assert_allclose(self.search(self.c, self.t[i:i+1])[0], base[i], atol=1e-13)

    def test_unobserved_copy(self):
        _, single, mixture = self.search(self.c, self.t)
        assert_allclose(mixture[:, 0, 1], mixture[0, 0, 1])
        assert_allclose(np.log(mixture[:, 0, 0]/mixture[:, 0, 1]), single, atol=1e-13)

    def test_missing(self):
        for v in (1, 3):
            assert_allclose(self.search(self.c, np.full_like(self.t, v))[0], 0, atol=1e-12)
            assert_allclose(self.search(np.full_like(self.c, v), self.t)[0], 0, atol=1e-12)

    def test_switch_cannot_pick_both(self):
        a = np.array([[[1., -1.], [-1., 1.]]])
        result, _, _ = scores((np.ones(1), -a, a), np.array([[2, 2]]), np.array([0, 1]), 2)
        assert_allclose(result, 0)

    def test_control_masks(self):
        c, d, *ts = simulate(self.c, self.t[0], self.t[1:], self.args[2], self.args[0], [4])
        for a, b in [(self.c, c), (self.t[1:], d)] + [(self.t[0], t) for t in ts]:
            np.testing.assert_array_equal(a == 3, b == 3)

    def test_excludes_group(self):
        actual = thresholds(np.array([100, 10, 2, 3]), np.array([0, 0, 1, 2]))
        assert_allclose(actual[:2], 2.95)


if __name__ == '__main__':
    unittest.main()
