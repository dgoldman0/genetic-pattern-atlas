"""Controls for candidate accounting and blind graph retrieval."""
import unittest
import numpy as np

import blind
import diagnostics
import registry
import retrieval
import summarize


class Controls(unittest.TestCase):
    def test_frozen_threshold_respects_ties(self):
        scores = np.r_[np.ones(100), np.zeros(10)]
        labels = np.r_[np.ones(104, bool), np.zeros(6, bool)]
        self.assertEqual(summarize.cutoff(scores, labels), (1, 100, 0))
        self.assertEqual(summarize.cutoff(scores*0, labels), (np.inf, 0, 0))
        self.assertAlmostEqual(diagnostics.fixed_budget(scores, labels, 105), 102.)

    def test_held_chromosome_and_map(self):
        # Links elsewhere on the same chromosome must not reconstruct a triangle.
        rows = list(registry.retrieve({(1,"a","b"), (1,"a","c"), (1,"b","c")}))
        self.assertEqual(len(rows), 6)
        self.assertFalse(any(any(x[2:]) for x in rows))
        rows = list(registry.retrieve({(1,"a","b"), (2,"a","c"), (3,"b","c")}))
        self.assertEqual(rows[0], ("a","b",False,True,1.,1.))

    def test_direct_pair_removed_from_indirect(self):
        rows = list(registry.retrieve({(1,"a","b"), (2,"a","b"), (2,"b","c")}))
        self.assertEqual(rows[0], ("a","b",True,False,1.,0.))

    def test_no_identity_bonus_for_a_missing_score(self):
        z = np.array([-np.inf, -np.inf, 2.])
        names = ["a","b","c"]
        graph = {"a":{"c":1,"b":5}, "b":{"a":5,"c":1}, "c":{"a":1,"b":1}}
        row = retrieval.comparisons(z, 0, 1, names, graph, 42)
        self.assertEqual(row["mutual"], 1)
        self.assertEqual(row["scorable"], 0)
        for method in retrieval.ARMS:
            self.assertEqual(float(row[method+"10"]), 0.)

    def test_bonus_does_not_create_an_edge(self):
        # Put a single-chromosome target just outside tenth place.
        names = [str(i) for i in range(12)]
        scores = np.r_[-np.inf, 0., np.full(10, .5)]
        edges = {"0":{"a":1}, "1":{"a":2}, "a":{"0":1,"1":2}}
        row = retrieval.comparisons(scores, 0, 1, names, edges, 42)
        self.assertEqual(row["history"], "single")
        self.assertEqual((row["local10"], row["shared10"]), ("0","1"))
        self.assertNotIn("1", edges["0"])

    def test_location_scan_and_missing_candidate(self):
        rng = np.random.default_rng(4)
        raw = rng.integers(0, 3, size=(24, 480), dtype=np.int8)
        raw[1, 160:320] = raw[0, 160:320]
        raw[-1] = 3
        z, pos, _, _, checks = blind.scan(raw, np.arange(480)/20, [0, 3])
        self.assertEqual((z[0].argmax(), pos[0, 1]), (1, 8))
        self.assertEqual(checks, 48)
        self.assertTrue(np.isneginf(z[:, -1]).all())
        self.assertTrue((pos[:, -1] == -1).all())
        self.assertTrue(np.isneginf(z[[0, 1], [0, 3]]).all())

    def test_window_ties_use_first_and_empty_map_abstains(self):
        raw = np.tile(np.arange(30)[:, None] % 2 * 2, (1, 120))
        _, pos, _, _, _ = blind.scan(raw, np.arange(120)/5, [0])
        self.assertEqual(pos[0, 2], 0)
        z, pos, _, n, checks = blind.scan(raw[:, :0], np.array([]), [0])
        self.assertTrue(np.isneginf(z).all())
        self.assertTrue((pos == -1).all())
        self.assertEqual(n+checks, 0)

    def test_fractional_ties(self):
        row = np.ones((1, 20))
        np.testing.assert_allclose(retrieval.credit(row, 2).ravel(), [.05,.5])
        self.assertEqual(registry.top_ten(dict.fromkeys(range(20), (2,3)), 1), .5)


if __name__ == "__main__":
    unittest.main()
