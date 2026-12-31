"""Logical controls for diploid observations and representation changes."""
from itertools import product
import unittest

try:
    import numpy as np
except ImportError as exc:
    raise unittest.SkipTest("NumPy required") from exc

from pattern_atlas.models import diploid_patterns as d
from pattern_atlas.models.local_trees import branch_test


class Evidence(unittest.TestCase):
    def test_phase_bounds_exhaustive(self):
        for n in range(1, 6):
            possible = {}
            for gt in product(((0, 0), (0, 1), (1, 0), (1, 1)), repeat=n):
                dose = tuple(map(sum, gt))
                possible.setdefault(dose, set()).add(any(map(all, zip(*gt))))
            for dose, states in possible.items():
                self.assertEqual(d.bounds(np.array(dose)), int(any(states))+int(all(states)))
        self.assertEqual(d.bounds(np.array([2, 1, -1])), -1)
        self.assertEqual(d.bounds(np.array([0, -1, 1])), -1)

    def test_inference_and_reversals(self):
        x = np.array([[[1, 0], [1, 0]], [[1, 0], [0, 1]], [[0, 0], [0, 0]]])
        np.testing.assert_array_equal(d.copies(x, [1, 1, 0]), [[1, 0], [0, 0]])
        np.testing.assert_array_equal(d.orient(np.array([-1, 0, 1, 2]), False), [-1, 2, 1, 0])
        for a, b, same in product((0, 1), repeat=3):
            self.assertEqual(d.first_agreement(same, a, b, True), same)
            self.assertEqual(d.first_agreement(same, a, b, False), same ^ a ^ b)

    def test_family_and_depth(self):
        gt, error = d.transmissions(np.array([2, 0, 1, 0, -1]), np.array([1, 1, 1, 0, 1]),
                                    np.array([1, 1, 1, 1, 1]))
        np.testing.assert_array_equal(gt, [[1, 0], [0, 1], [-1, -1], [-1, -1], [-1, -1]])
        np.testing.assert_array_equal(error, [False, False, False, True, False])
        np.testing.assert_array_equal(d.read_dosage(np.array([7, 8, 4, 0, 1, 0], np.uint8),
                                                    np.array([0, 0, 4, 8, 7, 256])),
                                      [-1, 0, 1, 2, -1, 2])

    def test_branch(self):
        a = np.arange(24) % 2
        core = np.ones((3, 24), np.int8)*2
        core[0] = 1
        states = d.joint_bounds(core, 2*a, 2*a)
        np.testing.assert_array_equal((states == 2).sum(axis=1), [12, 0, 0, 12])
        self.assertLess(branch_test(states[3] == 2, a == 1, a*0)['p'], 1e-5)
        core[1] = 1
        self.assertFalse((d.joint_bounds(core, 2*a, 2*a) == 2).any())
        idx = d.permute_sites(np.random.default_rng(40), np.tile(a, (10, 1)))
        np.testing.assert_array_equal(a[idx], np.tile(a, (10, 1)))
        self.assertEqual(len(np.unique(idx, axis=0)), 10)
