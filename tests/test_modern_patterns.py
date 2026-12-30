"""Check the phased modern search and transfer on supplied small arrays."""
from importlib.util import find_spec
import unittest


@unittest.skipUnless(find_spec("numpy"), "Numerical comparisons")
class ModernTests(unittest.TestCase):
    def test_polarity_duplicate_and_phase(self):
        import numpy as np
        from pattern_atlas.adapters.phase3 import align
        from pattern_atlas.models.constellations import modal_state
        grid = {10: (5, "A", "C"), 20: (7, "C", "A"), 30: (8, "A", "C")}
        bp = np.array([10, 20, 30, 30])
        _, cols, flip = align(grid, bp, np.arange(4), np.array(["A"]*4), np.array([["C", ""]]*4))
        self.assertEqual(cols.tolist(), [5, 7])
        self.assertEqual(flip.tolist(), [True, False])
        x = np.array([[[1, 1], [0, 1]], [[1, 0], [0, 1]]])
        state, codes = modal_state(x)
        self.assertEqual(state.tolist(), [1, 1])
        self.assertEqual(codes.tolist(), [[True, False], [False, True]])
        with self.assertRaises(ValueError):
            modal_state(x - 1)

    def test_groups_preserve_chromosome_and_stratum(self):
        import numpy as np
        from pattern_atlas.models.constellations import exchange, select_groups, mean_links, control_range
        v = np.arange(36)
        data = np.column_stack([v, v, v, v, v, np.ones(36)])
        chroms = np.array([1, 1, 2, 3, 4, 5])
        groups = select_groups(data, chroms, 3)
        self.assertEqual(groups, [[0, 2, 3, 4]])
        self.assertAlmostEqual(mean_links(data, groups[0]), 1.)
        out = exchange(data, chroms, v // 12, np.random.default_rng(9))
        np.testing.assert_array_equal(out[:, 0], out[:, 1])
        np.testing.assert_array_equal(out[:, 0]//12, v//12)
        self.assertFalse(control_range(.3, [.2, None])["exceeds"])
        self.assertFalse(control_range(-.1, [-.2])["exceeds"])

    def test_population_roles_and_marker_halves(self):
        import numpy as np
        from audits.modern_patterns import partition, templates
        labels = {str(i): str(i // 10) for i in range(50)}
        _, fit, train, test = partition(labels, sorted(labels))
        np.testing.assert_array_equal(fit.astype(int) + train + test, np.ones(50))
        self.assertEqual([sum(v) for v in [fit, train, test]], [10, 20, 20])
        phased = np.tile(np.array([0, 1]), (8, 50, 1))
        earlier = templates(np.arange(8)/16, phased, fit, False)[0][0]
        phased[:, ~fit] = 1
        later = templates(np.arange(8)/16, phased, fit, False)[0][0]
        self.assertEqual(earlier[0], 1.)
        np.testing.assert_array_equal(earlier[1], np.arange(8))
        np.testing.assert_array_equal(earlier[2], later[2])
        expanded = np.tile(np.array([0, 1]), (16, 50, 1))
        adjacent, counts = templates(np.arange(16)/32, expanded, fit, True)
        self.assertEqual(counts["eligible"], 1)
        np.testing.assert_array_equal(adjacent[0][1], np.arange(4, 12))
        first, _ = templates(np.arange(16)/32, expanded, fit, False)
        np.testing.assert_array_equal(first[0][1], [0, 1, 2, 3, 8, 9, 10, 11])
