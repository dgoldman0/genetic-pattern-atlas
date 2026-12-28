"""Numerical and separation checks on artificial observations only."""
from itertools import product
import os
from pathlib import Path
import unittest

import numpy as np

import metrics
import model
import prepare
import search


def synthetic():
    rng = np.random.default_rng(192)
    n = 800
    count = rng.integers(2, 79, n)
    hap = (rng.random((n, 60, 2)) < count[:, None, None] / 80).astype(np.uint8)
    return (np.arange(1, n+1)*10_000, np.repeat(np.arange(8), 100),
            rng.random(n) < .35, count, hap)


class Numerical(unittest.TestCase):
    def test_diploid_enumeration(self):
        # Enumerate the four independent sequencing errors and all three founder alleles.
        q, e = .28, .02
        for first, second in product((-1, 0, 1, 2), repeat=2):
            w = np.zeros(4)
            null = 0.
            for a, b, c, d in product((0, 1), repeat=4):
                n = a+b+c+d
                prior = q**n * (1-q)**(4-n)
                for i, j, k, l in product((0, 1), repeat=4):
                    if first >= 0 and first != (a ^ i) + (b ^ j):
                        continue
                    m = i+j+k+l
                    mass = prior * e**m * (1-e)**(4-m)
                    if second < 0 or second == (a ^ k) + (c ^ l):
                        w[2*a+b] += mass
                    if second < 0 or second == (d ^ k) + (c ^ l):
                        null += mass
            actual, log = model.anchors(np.array([[first], [second]]), np.array([q]), e)
            np.testing.assert_allclose(actual[:, 0], w / w.sum(), atol=1e-13)
            self.assertAlmostEqual(log[0], np.log(w.sum()/null), places=12)

    def test_no_observations(self):
        q = np.linspace(.01, .99, 8)
        dip = np.full((2, 8), -1)
        base, log = model.anchors(dip, q, .02)
        np.testing.assert_allclose(log, 0., atol=1e-14)
        joint, pooled = model.update(dip, base, q, .02, np.arange(8), np.ones(8, bool))
        for state in (base, joint, pooled):
            for copy in model.copies(state):
                np.testing.assert_allclose(copy, q, atol=1e-14)

    def test_neighbor_mixture(self):
        # With no discovery markers the probabilities must use the five specified priors.
        q = np.full(8, .31)
        obs = np.array([[0, 1, 0, 1] * 2])
        base, _ = model.anchors(np.full((2, 8), -1), q, .01)
        joint, _ = model.update(obs, base, q, .01, np.arange(8), np.zeros(8, bool))
        expected = np.zeros_like(base)
        for i in range(8):
            for a, b in product((0, 1), repeat=2):
                z = a*2+b
                for weight, founder in zip([.5]+[.125]*4, [a, b, a if i<4 else q[i],
                                                         a if i>=4 else q[i], q[i]]):
                    p = .01 + .98*(founder+q[i])/2
                    expected[z, i] += weight * base[z, i] * (p if obs[0, i] else 1-p)
        np.testing.assert_allclose(joint, expected / expected.sum(axis=0), atol=1e-13)

    def test_history_exclusion(self):
        q = np.full(8, .4)
        block = np.arange(8)
        base, _ = model.anchors(np.zeros((2, 8)), q, .01)
        def weights(x):
            return model.history_weights(x, base, q, .01, block, block != 5)
        original = np.zeros((3, 8))
        for i in range(8):
            obs = original.copy()
            obs[:, i] = 1
            np.testing.assert_array_equal(weights(obs)[:, :, i], weights(original)[:, :, i])
            if i == 5:
                np.testing.assert_array_equal(weights(obs), weights(original))

    def test_no_full_credit_on_half_or_opposite(self):
        q = np.full(8, .5)
        test = np.array([[1]*8, [1]*4+[0]*4, [0]*8])
        s = model.scores(np.ones(8), np.zeros(8), test, q, .01, np.arange(8), np.ones(8, bool))[0]
        self.assertTrue(s[0] > 0 > s[1] > s[2])
        self.assertEqual(search.top(np.array([1., 1., 0.])), -1)
        self.assertEqual(search.top(np.full(20, -np.inf)), -1)

    def test_grid(self):
        bp = np.arange(1, 7)
        cm = np.array([0., .001, .006, .0061, 2., 8.1])
        ac = np.array([4, 2, 78, 65, 79, 4])
        np.testing.assert_array_equal(prepare.grid(bp, cm, ac), [1, 3])

    def test_tied_cutoff(self):
        rows = [dict(x_score="4", x_label="true")]*49
        self.assertEqual(metrics.curve(rows, "x", True), ("4", 49, 49))
        rows += [dict(x_score="3", x_label="opposite")]*3
        self.assertEqual(metrics.curve(rows, "x"), ("4", 49, 49))
        self.assertEqual(metrics.curve(rows, "x", True), ("4", 49, 49))
        self.assertEqual(metrics.curve(rows[:39], "x", True), (".", 0, 0))


class Blinding(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tool = model.scanner(Path(os.environ["DISCOVERY_TOOLS"]))
        cls.data = synthetic()

    def setUp(self):
        self.s = search.simulate(self.data, 5, 0, "full", np.random.default_rng(189), self.tool)

    def test_masks_and_labels(self):
        for size, scenario in product(search.SIZES, set(search.SCENARIOS)):
            s = search.simulate(self.data, size, 1, scenario, np.random.default_rng(12), self.tool)
            self.assertEqual(len(s.labels), 20)
            self.assertEqual(sum(s.labels == "true"), int(scenario == "full"))
            self.assertEqual(len(s.args["sparse"]), 2*(size-2))
            self.assertTrue((s.args["target"][:, ~s.args["visible"]] == -1).all())
            self.assertEqual(len(set(s.args["block"][~s.args["visible"]])), 2)
            out = search.evaluate(s)
            self.assertEqual(out["joint_loss"] == ".", scenario != "full")

    def test_mutating_all_reserved_alleles_keeps_rank(self):
        args = self.s.args
        pred, ranks = model.compare(**args)
        for field in ("dip", "sparse", "shuffled", "target"):
            args[field][:, ~args["visible"]] = 0
        changed, after = model.compare(**args)
        for name in ranks:
            np.testing.assert_allclose(after[name], ranks[name], atol=1e-12)
        self.assertFalse(np.array_equal(pred["joint"], changed["joint"]))

    def test_target_independence_and_order(self):
        args = self.s.args
        pred, ranks = model.compare(**args)
        args["target"] = args["target"][::-1].copy()
        before, after = model.compare(**args)
        for name in ranks:
            np.testing.assert_allclose(ranks[name], after[name][::-1], atol=1e-12)
        args["target"][:] = -1
        empty, _ = model.compare(**args)
        for name in pred:
            np.testing.assert_array_equal(pred[name], before[name])
            np.testing.assert_array_equal(pred[name], empty[name])

    def test_neighbors_permute_without_changing_evidence(self):
        args = self.s.args
        pred, ranks = model.compare(**args)
        args["sparse"] = args["sparse"][::-1]
        other, after = model.compare(**args)
        for name in ranks:
            np.testing.assert_allclose(ranks[name], after[name], atol=1e-11)
        np.testing.assert_allclose(pred["joint"], other["joint"], atol=1e-13)


if __name__ == "__main__":
    unittest.main()
