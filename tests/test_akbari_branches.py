"""Synthetic and arithmetic checks for the disjoint Akbari transfer test."""
from itertools import combinations
import json
import unittest

import numpy as np
from scipy.stats import t

from audits.akbari_branches import decide, orient, partition
from audits.verify_akbari_branches import RESULT, verify
from pattern_atlas.models.branch_transfer import (
    blocks, choose_single, competition, paired_gain, predict, score_masks,
)
from pattern_atlas.models.lineage_families import fit_branch_templates
from pattern_atlas.models.linked_cores import shuffle_rows


class TransferTests(unittest.TestCase):
    def test_recorded_results(self):
        verify()
        for row in json.loads(RESULT.read_bytes())["rows"]:
            for arm in ("observed", "shuffled"):
                for mask in ("single", "block"):
                    entry = row[arm][mask]
                    scores = [entry["vs_single"]] + [
                        entry[j][key] for j in "ab" for key in ("vs_one", "vs_background")
                    ]
                    for score in scores:
                        statistic = score["nats"] / score["se"]
                        p = t.sf(statistic, row["strata"] - 1)
                        np.testing.assert_allclose(p, score["p"], rtol=1e-10, atol=1e-304)

    def test_quarantine_and_reservation_by_component(self):
        people = {i: i != "d" for i in "abcdefghij"}
        links = [("b", "c"), ("a", "b"), ("e", "d"), ("f", "g")]
        p = partition(people, links, {"c"})
        self.assertEqual(p, partition(dict(reversed(people.items())), reversed(links), {"c"}))
        self.assertEqual([p[x][1] for x in "abc"], ["excluded"] * 3)
        self.assertEqual(p["e"][0], p["d"][0])
        self.assertNotEqual(p["d"][1], "test")
        self.assertEqual(sum(z == "test" for _, z in p.values()), 3)
        self.assertEqual(len({g for g, z in p.values() if z == "reserve"}), 2)
        for i, j in links:
            self.assertEqual(p[i][1] == "reserve", p[j][1] == "reserve")

    def test_orientation_and_contiguous_mask(self):
        y = np.array([[0, 1, -1], [0, 1, -1]])
        np.testing.assert_array_equal(orient(y, np.array([0, 1])), [[1, 0, -1], [0, 1, -1]])
        cuts = blocks([20, 60, 40, 10], 2, True)
        self.assertEqual([c.neighbor for c in cuts], [0, 0])
        self.assertEqual(cuts[0].visible, (1, 3))
        with self.assertRaises(ValueError):
            blocks([20, 20, 40, 10], 2, True)

    def test_conditioning_and_no_calls(self):
        # Fixed core count, one group. P(two disjoint sets of size 2 among 6).
        d = np.array([[1]*6, [0]*6, [1, 1, 0, 0, 0, 0], [0, 0, 1, 1, 0, 0]])
        groups = np.zeros(6, int)
        result = competition(d, 2, 3, groups)
        expected = np.mean([not set(x).intersection({0, 1}) for x in combinations(range(6), 2)])
        self.assertAlmostEqual(result["p_deficit"], expected)
        self.assertAlmostEqual(result["expected"], 2/3)
        self.assertFalse(result["sufficient"])
        self.assertEqual(result["p"], 1.)
        self.assertEqual(competition(-np.ones_like(d), 2, 3, groups)["complete"], 0)
        d[1, :2] = 1
        self.assertEqual(competition(d, 2, 3, groups)["expected"], 0.)

    def test_cluster_totals_and_multiplicity(self):
        r = paired_gain(np.array([1., 2., 3., 4.]), np.array([0, 0, 1, 1]))
        self.assertAlmostEqual(r["se"], 4.)
        self.assertEqual(r["nats"], 10.)
        rows = [{arm: {test: dict(p=p) for test in ("competition", "block")}
                 for arm in ("observed", "shuffled")} for p in [.001, .02, .03]]
        self.assertEqual(decide(rows), ["block", "competition"])
        self.assertEqual([r["observed"]["block"]["passed"] for r in rows], [True, False, False])

    def test_frozen_prediction_and_independent_shuffle(self):
        rng = np.random.default_rng(76119)
        # A second diploid copy is drawn independently. Marker reads can switch copies.
        arr = np.array([[0]*8, [1,1,1,1,1,0,0,0], [1,1,0,0,0,1,1,1]])
        copies = arr[rng.choice(3, (12000, 2), p=[.76, .12, .12])]
        d = np.where(rng.random((12000, 8)) < .5, copies[:, 0], copies[:, 1]).T
        d ^= rng.random(d.shape) < .007
        d[rng.random(d.shape) < .04] = -1
        train, valid, test = np.split(d, 3, axis=1)
        bg = np.broadcast_to(np.array([.24]*2 + [.12]*6)[:, None], test.shape)
        groups = np.arange(4000) // 40
        models = fit_branch_templates(train, bg[:, 0], 2, 3)
        cuts = blocks([10, 55, 20, 40, 65, 30, 50, 80], 2, True)
        singles = [choose_single(c, list(range(8)), train, valid, bg) for c in cuts]
        for cut, single in zip(cuts, singles):
            self.assertIn(single.index, cut.visible)
            altered = test.copy()
            altered[[cut.target, cut.neighbor]] = 1
            np.testing.assert_array_equal(predict(models[1], test, bg, cut),
                                          predict(models[1], altered, bg, cut))
        scored = score_masks(test, bg, models, cuts, singles, 5, groups)
        self.assertLess(scored["p"], .0005)
        self.assertLess(competition(test, 2, 5, groups)["p"], .0005)
        null = shuffle_rows(rng, test, groups)
        self.assertGreater(score_masks(null, bg, models, cuts, singles, 5, groups)["p"], .025)
        self.assertGreater(competition(null, 2, 5, groups)["p"], .025)
        empty = -np.ones_like(test)
        empty[2, 0] = 1
        abstain = score_masks(empty, bg, models, cuts, singles, 5, groups)
        self.assertEqual(abstain["a"]["no_visible"], 1)
        self.assertEqual(abstain["scored_people"], 0)
        self.assertFalse(abstain["sufficient"])
