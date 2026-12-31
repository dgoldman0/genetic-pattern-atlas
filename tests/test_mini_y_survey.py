"""Positive, null and failure controls for linked cores and local trees."""
import itertools
import math
import unittest

try:
    import numpy as np
except ModuleNotFoundError as exc:
    raise unittest.SkipTest("Numerical dependencies required") from exc

from pattern_atlas.models import linked_cores as cores
from pattern_atlas.models import local_trees as trees


class CoreTests(unittest.TestCase):
    def test_collective(self):
        # Different people support each edge, nobody observes the triple.
        x = np.zeros((4, 512), dtype=np.int8)
        for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2))):
            x[[i, j], 3*k:3*k+3] = 1
        self.assertEqual(int((x @ x.T).max()), 6)
        cm = np.arange(4)*.06
        picked, counts = cores.nominate(x, cm, np.arange(4), np.ones(4, bool))
        self.assertEqual(counts["triples"], 4)
        self.assertEqual(picked, {(0, 1, 2)})
        size, best = cores.extend_pair(x, cm, np.arange(4), np.full(4, .01),
                                        np.ones(4, bool), (0, 1))
        self.assertEqual((size, best), (2, {"Rr": 2, "Rra": 2}))
        self.assertFalse(cores.nominate(x, cm*20, np.arange(4), np.ones(4, bool))[0])

    def test_group_without_passing_triple(self):
        x = np.zeros((5, 500), np.int8)
        for k, (i, j) in enumerate(itertools.combinations(range(5), 2)):
            x[[i, j], k] = 1
        groups, counts = cores.nominate(x, np.arange(5)/100, np.arange(5), np.ones(5, bool))
        self.assertEqual(counts["qualifying_triples"], 0)
        self.assertIn(tuple(range(5)), groups)

    def test_band(self):
        rng = np.random.default_rng(1)
        d = rng.integers(-1, 2, (173, 97))
        cm = np.arange(len(d))*.004
        e, x, end = cores.band_moments(d, cm, .28)
        for i, j in ((0, 65), (35, 104), (114, 150)):
            self.assertGreater(end[i], j)
            valid = (d[i] >= 0) & (d[j] >= 0)
            a, b = d[i, valid], d[j, valid]
            self.assertAlmostEqual(e[i, j-i], a.sum()*b.sum()/len(a))
            self.assertAlmostEqual(x[i, j-i]+e[i, j-i], a @ b)

    def test_exact(self):
        x = np.array([1, 0, 1, 1, 0, 1, 0], bool)
        y = np.array([1, 0, 0, 1, 0, 1, 0], bool)
        labels = np.arange(7)//4
        hits = [(x & np.array(a+b)).sum() for a in itertools.permutations(y[:4])
                for b in itertools.permutations(y[4:])]
        p, floor = cores.conditional(x, y, labels)
        self.assertAlmostEqual(p, np.mean(hits >= (x & y).sum()))
        self.assertAlmostEqual(floor, np.mean(np.array(hits) == max(hits)))
        self.assertEqual(cores.holm([.2, .001, 1., .002]), [.4, .004, 1., .006])

    def test_single_copy_and_strata(self):
        x = np.arange(100) < 10
        pop = np.zeros(100, int)
        data = np.tile(x, (3, 1))
        r = cores.phased(data, ~data, pop)
        self.assertAlmostEqual(r["p"], 1/math.comb(100, 10), places=16)
        self.assertEqual(cores.phased(data, ~data, x.astype(int))["p"], 1)
        data[0] = ~x
        self.assertEqual(cores.phased(data, ~data, pop)["copies"], 0)

    def test_hidden(self):
        x = np.tile((np.arange(300) % 10 == 0).astype(np.int8), (3, 1))
        x[0:2, -3:] = -1
        args = (np.full(3, .02), 2, 200, np.zeros(100, int), np.arange(100))
        a = cores.predict(x, *args)
        x[2, 200:] = 1-x[2, 200:]
        b = cores.predict(x, *args)
        self.assertEqual((a["measured"], a["hits"]), (97, 10))
        for k in ("visible_pi", "exposed", "single"):
            self.assertEqual(a[k], b[k])
        self.assertTrue(a["gain"] > 0 > b["gain"])
        self.assertEqual(b["p"], 1)
        x[:2] = -1
        self.assertEqual(cores.predict(x, *args)["measured"], 0)

    def test_conflicting_trees(self):
        x = np.array([[0,0,1,1,1,1,0,0], [0,0,1,1,0,0,0,0],
                      [1,1,0,0,1,1,1,1], [0,0,1,1,0,0,1,1]])
        runs, conflicts = trees.compatible_runs(x, [4, 5, 8, 12])
        self.assertEqual(conflicts, [[4, 12]])
        self.assertEqual([(r["first"], r["last"]) for r in runs], [(4, 8), (5, 12)])
        self.assertEqual(runs[0]["edges"][1]["parent"], 0)
        self.assertEqual(trees.predictions(runs), [(5, 1, 8, 0)])
        self.assertEqual(trees.compatible_runs(x[:, :3], [4, 5, 8, 12]), ([], []))

    def test_resolution(self):
        for n in (4, 10, 20):
            x = np.arange(n) < n//2
            r = trees.branch_test(x, x, np.zeros(n, int))
            self.assertAlmostEqual(r["floor"], 1/math.comb(n, n//2))
            self.assertEqual(r["p"], r["floor"])
            self.assertEqual(trees.branch_test(x, ~x, np.zeros(n, int))["p"], 1)

    def test_outward_predictions(self):
        dose = np.tile(np.repeat(np.arange(3), 30), 2)
        x = np.tile((dose > 0).astype(np.int8), (6, 1))
        x[2] = 0
        self.assertEqual(cores.outward(dose[:90], x[:, :90], np.arange(6) < 3),
                         [[3, 4, 5], [0, 1, 3, 4, 5]])
        a = cores.dose_prediction(dose, x, 90, np.zeros(90, int), np.arange(90))
        self.assertTrue(a[0]["gain"] > 0 and a[0]["p"] < .000001)
        self.assertEqual(a[0]["yes"], [0, 30, 30])
        self.assertEqual(a[2]["p"], 1.)
        g = np.zeros((5, 3, 3))
        g[:3, 0, 0], g[1, 2, 1], g[2, 1, 1] = [1., 0., 0.], 1., 1.
        g[3, 0, 0], g[3, 1, 1], g[4, 1, 1] = .5, .5, 1.
        self.assertEqual(cores.dosage_calls(g, np.array([6, 6, 6, 6, 5]), 1).tolist(), [0, 1, 2, -1, -1])

    def test_ancient_windows(self):
        rows = np.tile([0, 0, 1, 1, -1], (5, 1))
        data = trees.ancient_runs(rows, [1, 2, 3, 4, 5])
        self.assertEqual([r["n"] for r in data], [4, 4])
        self.assertEqual(trees.oriented_pairs(data[1]["runs"]), [(2, 5, 1)])
        rows[3, 0] = -1
        self.assertFalse(trees.ancient_runs(rows, range(5))[0]["runs"])

    def test_permutations(self):
        rows = np.tile(np.arange(17), (5, 1))
        labels = np.arange(17) % 3
        out = cores.shuffle_rows(np.random.default_rng(41), rows, labels)
        self.assertFalse(np.array_equal(out[1], out[0]))
        for g in range(3):
            np.testing.assert_array_equal(np.sort(out[:, labels == g], axis=1), rows[:, labels == g])

    def test_planted_branches(self):
        outcomes = trees.branch_controls()
        self.assertEqual(len(outcomes), 10)
        self.assertEqual(sum(outcomes[1][2] <= .05), 0)
        self.assertEqual(sum(outcomes[-1][2] <= .05), 200)
