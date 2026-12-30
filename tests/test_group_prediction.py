"""Known signals, missing observations and fixed support gates."""
from importlib.util import find_spec
import unittest


@unittest.skipUnless(find_spec("numpy"), "Numerical models")
class GroupPredictionTests(unittest.TestCase):
    def test_opposite_period_slopes_and_separate_roles(self):
        import numpy as np
        from pattern_atlas.models.group_prediction import compare_slopes, summarize_cells
        x = np.array([-1., 1.] * 8)
        train = np.arange(16) < 8
        blocks = [(x, np.column_stack([s*x + 1, x, x*0]), train) for s in (2., -2.)]
        cells = compare_slopes(blocks, minimum=8, min_variance=1e-10)
        self.assertEqual(cells[0]["pooled_slope"], 0)
        self.assertEqual(cells[0]["slope"], 2)
        self.assertEqual(cells[3]["slope"], -2)
        self.assertEqual(cells[2]["status"], "constant")
        summary = summarize_cells(cells)
        self.assertEqual(summary["tested"], 4)
        self.assertEqual(summary["predictions"], 32)
        self.assertEqual(summary["gains"]["over_constant"], 100.)
        self.assertAlmostEqual(summary["gains"]["constant"], 20.)
        for _, y, _ in blocks:
            y[~train, :] *= -4
        new = compare_slopes(blocks, minimum=8, min_variance=1e-10)
        self.assertEqual([c.get("slope") for c in cells], [c.get("slope") for c in new])
        self.assertLess(summarize_cells(new)["gains"]["varying"], 0)

    def test_missing_masks_and_single_period(self):
        import numpy as np
        from pattern_atlas.models.group_prediction import compare_slopes, member_mean, summarize_cells
        values = np.array([[1., 2.], [0., np.nan], [3., 4.], [4., 5.], [5., 6.], [6., 7.]])
        x = member_mean(values)
        self.assertTrue(np.isnan(x[1]))
        blocks = [(x, values, np.arange(6) < 3)]
        cells = compare_slopes(blocks, minimum=3, min_variance=1e-10)
        self.assertEqual(cells[0]["discovery"], 2)
        self.assertEqual(cells[0]["status"], "insufficient")
        self.assertIsNone(summarize_cells(cells)["gains"]["varying"])
        tested = compare_slopes(blocks, minimum=2, min_variance=1e-10)
        self.assertIsNone(summarize_cells(tested)["gains"]["over_constant"])

    def test_group_assignment_and_controls(self):
        import numpy as np
        from audits.internal_patterns import analyze
        rng = np.random.default_rng(1105)
        train = np.arange(200) < 100
        x = rng.normal(size=(200, 4))
        x[:, 2:] = x[:, :2].mean(axis=1)[:, None]
        flags = np.zeros_like(x, dtype=bool)
        flags[100:130, 1:3] = True
        flags[130:140, 2:] = True
        block = (x, train, train.astype(int), 100, flags[~train], np.ones_like(flags[~train]))
        data = analyze([block], [5, 6, 7, 12], [5, 6], [7, 12], "example")
        self.assertTrue(data["all"]["controls"]["varying"]["exceeds"])
        self.assertFalse(data["all"]["controls"]["over_constant"]["exceeds"])
        self.assertEqual(data["observations"][0]["both_sides"], 30)
        self.assertEqual(data["observations"][0]["lost_if_removed"], [0, 30, 40, 10])
        self.assertEqual(data["observations"][0]["predictor_flags_among_flagged"], [10, 30, 0])
