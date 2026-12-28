"""Synthetic tests, independent of panel access."""
from itertools import product
import unittest

import numpy as np

import paths as p
import simulate as sim


def example():
    rng = np.random.default_rng(522)
    n = 480
    z = dict(hap=rng.integers(2, size=(n, 50, 2), dtype=np.int8), idx=np.arange(n),
             cm=np.linspace(0, 23.99, n), ac=rng.integers(2, 79, size=n))
    masks = rng.integers(256, size=(35, n//8), dtype=np.uint8)
    roles = np.vstack((sim.layout(rng, 15, 2), sim.layout(rng, 20, 1)))
    return list(zip(*(sim.generate(rng, z, masks, np.arange(35), np.arange(41),
                                   0, roles, "recurrent") for _ in range(3))))


class Paths(unittest.TestCase):
    def test_states(self):
        design, move, active, prior, activation = p.space(3)
        self.assertEqual(design.shape, (19, 6))
        self.assertLessEqual(design.sum(axis=1).max(), 2)
        self.assertTrue((design.reshape(-1, 3, 2).sum(axis=2) <= 1).all())
        np.testing.assert_allclose(move.sum(axis=1), 1)
        np.testing.assert_allclose(move @ active, active)
        np.testing.assert_allclose(activation.sum(axis=1), 1)
        self.assertAlmostEqual(prior.sum(), 1.)

    def test_single_draw_two_groups(self):
        x = np.array([1., 0., 0., 1., .1, .7])[:, None]
        q = np.array([.27])
        e = p.emissions(np.array([[1], [0], [-1]]), x, q, np.array([0]), np.array([True]), 8)
        # The first two A copies are 1 and 0. A single draw from them is fair.
        ratio = e[0, :, 7]**4
        bg = p.local.flip(q, p.ERROR)[0]
        np.testing.assert_allclose(ratio, [.5/bg, .5/(1-bg), 1])
        np.testing.assert_array_equal(e[1:], 1.)

    def test_enumerated_path_and_cavity(self):
        design, move, active, prior, activation = p.space(1)
        e = np.random.default_rng(42).uniform(.1, 3., size=(8, 1, 3))
        for omit in (True, False):
            out = p.infer([e], 1, ["window"], omit=omit)["window"][0]
            start = (prior @ activation @ active.T)/(active @ active.sum(axis=0))
            mass = np.zeros(3)
            for path in [(0,)*8, *product((1, 2), repeat=8)]:
                w = start[path[0]]
                for j, x in enumerate(path):
                    if j:
                        w *= move[path[j-1], x]
                    if not omit or j != 3:
                        w *= e[j, 0, x]
                mass[path[3]] += w
            np.testing.assert_allclose(out[3, 0], p.norm(mass) @ design)

    def test_phase_reset_and_history(self):
        e = np.ones((8, 2, 3))
        other = e.copy()
        other[:, 0, 1] = 5
        result = p.infer([e, other], 1, ["tracked", "chromosome", "scrambled"], omit=True)
        a, b = result["tracked"][0][2, 0]
        self.assertAlmostEqual(a, b)
        self.assertGreater(a, result["chromosome"][0][2, 0, 0])
        self.assertAlmostEqual(a, result["scrambled"][0][2, 1, 0])

    def test_current_block_excluded_on_all_paths(self):
        e = np.ones((24, 2, 19))
        before = p.assignments([e.copy(), e], 3, omit=True)
        changed = e.copy()
        changed[1, 0, 1] = 42.
        after = p.assignments([changed, e], 3, omit=True)
        for k in before:
            np.testing.assert_allclose(before[k][0][1], after[k][0][1])
        np.testing.assert_allclose(before["window"][0][8], after["window"][0][8])
        self.assertGreater(after["chromosome"][0][8, 0, 0], before["chromosome"][0][8, 0, 0])

    def test_uninformative(self):
        data, _ = example()
        d = data[0]
        base, _, copies = p.anchors(d.dip, d.q)
        obs = np.full_like(d.neighbors, -1)
        weights = np.zeros((24, len(obs), 6))
        np.testing.assert_allclose(p.reconstruct(base, copies, obs, d.q, d.block, weights), copies)

    def test_simulation_and_candidate_isolation(self):
        data, truth = example()
        for d, y in zip(data, truth):
            self.assertTrue((d.candidates[:, ~d.visible] == -1).all())
            self.assertTrue((d.dip[:, 1, ~d.visible] == -1).all())
            self.assertFalse(y.target[y.replace].any())
            np.testing.assert_array_equal(y.target[20:].reshape(3, 3, 3, 8).sum(axis=(1, 3)), 7)
        first, ranks, roles = sim.fit(data)
        self.assertEqual(set(ranks), set(sim.METHODS))
        for vals in first.values():
            self.assertTrue(np.isfinite(vals).all())
            self.assertTrue(((np.array(vals) >= 0) & (np.array(vals) <= 1)).all())
        for d in data:
            d.candidates[:] = -1
        second, empty, _ = sim.fit(data)
        for k in first:
            np.testing.assert_array_equal(first[k], second[k])
        self.assertTrue(all(np.isneginf(v).all() for v in empty.values()))
        self.assertTrue((np.asarray(roles["tracked"]).sum(axis=-1) <= 2+1e-12).all())

    def test_other_groups_do_not_enter_independent_reconstruction(self):
        data, _ = example()
        d = data[0]
        base, _, x = p.anchors(d.dip, d.q)
        weights = np.full((24, 15, 6), .4)
        separate = p.reconstruct(base, x, d.neighbors, d.q, d.block, weights, independent=True)
        for g in range(3):
            ix = slice(2*g, 2*g+2)
            expected = p.reconstruct(base[g:g+1], x[ix], d.neighbors, d.q, d.block, weights[..., ix])
            np.testing.assert_allclose(separate[ix], expected)


if __name__ == "__main__":
    np.seterr(invalid="raise", divide="raise")
    unittest.main()
