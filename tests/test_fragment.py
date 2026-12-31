"""Known completions and controls independent of the historical archive."""
import unittest

try:
    import numpy as np
except ImportError:
    np = None


@unittest.skipIf(np is None, "numerical extra absent")
class FragmentTests(unittest.TestCase):
    def setUp(self):
        from pattern_atlas.models import fragment
        self.f = fragment
        # Two equally frequent triples, one within each of two subgroups.
        self.p = np.full((40, 6), .01)
        self.p[:10, :3] = .91
        self.p[10:20, 3:] = .91
        self.chrom = np.arange(6)
        self.regions = np.array([0, 1, 2, 2, 1, 0])
        self.pairs = np.arange(40).reshape(2, 20).T
        self.sites = np.arange(40) % 5
        self.pred, self.counts = self.f.nominate(self.p, self.p > .1, self.chrom, self.regions)

    def compare(self, p):
        rows = self.f.evaluate(self.pred, p, p > .1, self.pairs, self.sites)
        return self.f.summarize(self.pred, rows)

    def test_recovery_and_replacement(self):
        self.assertEqual(self.counts["nominated"], 6)
        self.assertEqual(self.counts["distinct"], 2)
        self.assertEqual(self.pred[0]["members"], [0, 1, 2, 3])
        result = self.compare(self.p)
        self.assertAlmostEqual(result["advantage"], .90)
        self.assertEqual((result["wins"], result["losses"], result["pairs"]), (60, 0, 20))
        changed = self.p[:, [0, 1, 3, 2, 4, 5]]
        self.assertLess(self.compare(changed)["advantage"], 0.)
        self.assertEqual(self.compare(changed)["losses"], 20)

    def test_unobserved_and_tied(self):
        self.pred = self.pred[:1]
        tied = self.p.copy()
        tied[:, 3] = tied[:, 2]
        self.assertEqual(self.compare(tied)["ties"], 10)
        for col in (0, 1, 2, 3):
            partial = self.p.copy()
            partial[20:, col] = np.nan
            self.assertIsNone(self.compare(partial)["advantage"])
        self.assertEqual(self.f.upper_tail(.2, [None, .2, .1]), .75)
        self.assertEqual(self.f.upper_tail(.2, [0]*199), .005)

    def test_rivals_must_match_and_be_on_different_chromosomes(self):
        for ch, labels in [(self.chrom, self.chrom), (self.regions, self.regions)]:
            predictions, counts = self.f.nominate(self.p, self.p > .1, ch, labels)
            self.assertEqual((predictions, counts["rival"]), ([], 0))
        x = self.p.copy()
        x[13:20, 3:] = .01
        self.assertFalse(self.f.nominate(x, x > .1, self.chrom, self.regions)[0])

    def test_mask_and_chromosome_travel_together(self):
        p = np.repeat(np.arange(40.)[:, None], 6, axis=1)
        p[:20, :2] = np.nan
        blocks = np.repeat(np.arange(3), 2)
        q, h = self.f.swap_blocks(p, p > 10, blocks, self.pairs, np.random.default_rng(74))
        np.testing.assert_array_equal(q[:, ::2], q[:, 1::2])
        np.testing.assert_array_equal(h, q > 10)
        np.testing.assert_array_equal(np.sort(p[self.pairs], axis=1), np.sort(q[self.pairs], axis=1))
        self.assertTrue(np.any(q[:, 2] != q[:, 4]))

    def test_nearest_disjoint_control_in_stratum(self):
        matched = self.f.matched_pairs(np.array([[0], [2], [5], [0], [2.1]]), [0, 0, 0, 1, 0])
        self.assertEqual(matched.tolist(), [[1, 4], [0, 2]])

    def test_known_signal_against_complete_shuffled_searches(self):
        # With only ten joint witnesses per triple the conservative tail is
        # dominated by searches with no candidate, even under perfect recovery.
        for scale in (1, 4):
            p = np.repeat(self.p, scale, axis=0)
            sites = np.arange(len(p)) % 5
            pairs = np.arange(len(p)).reshape(2, -1).T
            rng = np.random.default_rng(712)
            scores = []
            for _ in range(199):
                train, t = self.f.swap_blocks(p, p > .1, self.chrom, pairs, rng)
                test, h = self.f.swap_blocks(p, p > .1, self.chrom, pairs, rng)
                pred, _ = self.f.nominate(train, t, self.chrom, self.regions)
                outcomes = self.f.evaluate(pred, test, h, pairs, sites)
                scores.append(self.f.summarize(pred, outcomes)["advantage"])
            self.assertTrue(all(x is None or x < .90 for x in scores))
            self.assertEqual(scores.count(None), 23 if scale == 1 else 0)
            self.assertEqual(self.f.upper_tail(.90, scores), .12 if scale == 1 else .005)
