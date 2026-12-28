"""Synthetic paired-mask, held-out comparison and decision checks."""
import os
from pathlib import Path
import unittest

import numpy as np

import analysis
import panel
import trials
from trials import model, search
from test_benchmark import synthetic


class Masks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tools = model.scanner(Path(os.environ["DISCOVERY_TOOLS"]))
        cls.data = synthetic()

    def sample(self, scenario="full", k=5):
        rng = np.random.default_rng([21122026, 0, k, 0])
        base = search.simulate(self.data, k, 1, scenario, rng, self.tools)
        return base, list(trials.views(base, rng))

    def test_nested(self):
        for k in search.SIZES:
            for scenario in set(search.SCENARIOS):
                base, paired = self.sample(scenario, k)
                prev = np.zeros_like(base.args["dip"], bool)
                self.assertEqual([pct for pct, s in paired], [10, 20, 30, 65])
                for pct, s in paired:
                    keep = s.args["dip"] >= 0
                    self.assertLess(abs(keep.mean() - pct / 100), .05)
                    self.assertTrue(keep[prev].all())
                    np.testing.assert_array_equal(s.args["dip"][keep], base.args["dip"][keep])
                    prev = keep
                    self.assertIs(s.truth, base.truth)
                    self.assertIs(s.labels, base.labels)
                    for name in set(base.args) - {"dip"}:
                        self.assertIs(s.args[name], base.args[name])
                self.assertEqual(search.evaluate(paired[-1][1]), search.evaluate(base))

    def test_reserved_observations_and_target_independence(self):
        _, paired = self.sample()
        for _, s in paired:
            obs = dict(s.args)
            withheld = ~obs["visible"]
            self.assertTrue((obs["target"][:, withheld] == -1).all())
            predictions, ranks = model.compare(**obs)
            obs["target"] = np.full_like(obs["target"], -1)
            hidden, _ = model.compare(**obs)
            for m in predictions:
                np.testing.assert_array_equal(predictions[m], hidden[m])
            obs = dict(s.args)
            for name in ("dip", "sparse", "shuffled", "target"):
                obs[name] = obs[name].copy()
                obs[name][:, withheld] = 0
            _, changed = model.compare(**obs)
            for m in ranks:
                np.testing.assert_allclose(ranks[m], changed[m], atol=1e-12)


class Decisions(unittest.TestCase):
    def test_calibration_is_specific_to_coverage(self):
        rows = []
        for pct, count in zip(trials.COVERAGES, (40, 45, 39, 50)):
            row = dict(anchor_pct=str(pct))
            for m in model.SEARCH:
                row[m + "_score"] = str(pct)
                row[m + "_label"] = "true"
            rows.extend([row] * count)
        cuts = trials.calibrate(rows)
        self.assertEqual([r["threshold"] for r in cuts if r["method"] == "joint"],
                         ["10", "20", ".", "65"])
        analysis.endpoints(rows, cuts)
        for r in rows:
            self.assertEqual(r["joint"], "abstain" if r["anchor_pct"] == "30" else "true")

    def test_gains_losses_and_error_ceiling(self):
        pos = [dict(joint="true" if i < 19 else "abstain",
                    seed="true" if 3 <= i < 20 else "abstain",
                    joint_label="true", seed_label="true") for i in range(20)]
        negative = dict(joint="partial", seed="abstain")
        def summarize(extra):
            p = {m: analysis.score(pos + extra, pos, m) for m in ("seed", "joint")}
            return analysis.contrast(pos, p, "network", "joint", "seed")
        result = summarize([negative])
        self.assertEqual((result["gained"], result["lost"], result["result"]), (3, 1, "met"))
        self.assertEqual(summarize([negative]*2)["result"], "over_error_limit")
        for r in pos:
            r["seed"] = "abstain"
        self.assertEqual(summarize([])["result"], "unsupported")

    def test_mixtures(self):
        rows = [dict(scenario=s, joint=v) for s, v in
                zip(search.SCENARIOS, ("true", "partial", "true", "abstain"))]
        tables = dict(mixtures=[], errors=[])
        analysis.controls(rows, "joint", tables)
        for r, expected in zip(tables["mixtures"], (1/3, 9/11, 19/21)):
            self.assertAlmostEqual(r["false_fraction"], expected)

    def test_reader_and_split(self):
        self.assertIn(b"chr21.vcf.gz", panel.reader())
        fit, test = set(trials.tasks(False)), set(trials.tasks(True))
        self.assertTrue(fit.isdisjoint(test))
        self.assertEqual((len(fit), len(test)), (4800, 14400))
        self.assertNotIn(3, {k for p, k, t in fit})


if __name__ == "__main__":
    unittest.main()
