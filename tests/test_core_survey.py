"""Run coupled catalog, phase, controls and tree code against a tiny planted example."""
import unittest

try:
    import numpy as np
except ModuleNotFoundError as exc:
    raise unittest.SkipTest("Numerical dependencies required") from exc

try:
    from pattern_atlas.research.core_survey import branches, candidates, evaluate
    from audits import mini_y_survey as study
except ModuleNotFoundError as exc:
    if exc.name not in {"adaptive_kinship", "genetic_network", "genetic_kinship"}:
        raise
    study = None


@unittest.skipIf(study is None, "Numerical dependencies required")
class Integration(unittest.TestCase):
    def test_disjoint(self):
        cols = np.arange(31, 36)
        n = 180
        core = (np.arange(2*n) % 5 == 0).astype(np.int8)
        tag = (np.arange(2*n) % 2).astype(np.int8)
        x = np.array([tag, core, core, core, tag])
        data = dict(cols=cols, cm=np.arange(5)*.01, bp=np.arange(5)*10000+100000,
                    minor=np.ones(5, np.int8), maf=np.array([.3, .02, .02, .02, .3]),
                    labels=np.zeros(n*2, int), n=n, side=np.zeros(5), sites=np.arange(n),
                    dates=np.arange(2*n)*30-9000,
                    clusters=[dict(cols=[32, 34], name="pair", edges=[[0, 1]])])
        left = np.arange(5)
        aligned = left >= 0
        alt = [dict(cols="32,33,34", key="alt")]
        with self.assertRaises(ValueError):
            candidates(data, x, aligned, alt, [])
        groups, pairs, _ = candidates(data, x[:, :n], aligned, alt, [dict(cols=[32, 33, 34])])
        self.assertEqual(pairs["pair"]["tried"], 3)
        proposal = groups[1, 2, 3]
        self.assertEqual(proposal["hidden"], 1)
        self.assertEqual(proposal["routes"], ["archived", "collective", "extended", "outward"])
        phase = dict(first=x, opposite=1-x, train=np.arange(2*n) < n, pop=data["labels"])
        row = evaluate(1, proposal, data, x, phase, [1, 2, 3], left)
        self.assertLess(row["full_p"], 1e-6)
        self.assertEqual(row["modern"]["copies"], 72)
        self.assertFalse(study.structural(row))
        result = branches(row, data, x, phase, left, {v: i for i, v in enumerate(cols)}, True)
        self.assertEqual(len(result["tests"]), 2)
        for test in result["tests"]:
            self.assertEqual(test["tags"], (31, 35, 1))
            self.assertLess(test["ancient"]["p"], .00001)
        partial = evaluate(1, proposal, data, x, phase, [1, 2, 3], np.full(5, -1))
        self.assertIsNone(partial["modern"])
        self.assertEqual(partial["full_p"], row["full_p"])
        self.assertEqual(len(branches(row, data, x, {}, None,
                                      {v: i for i, v in enumerate(cols)}, False)["tests"]), 1)
        # Phased donors are encoded by first assay allele. In the ancient
        # minor-indicator matrix, only the right tag has reversed polarity.
        data["minor"][-1] = 0
        minor_calls = x.copy()
        minor_calls[-1] = 1-x[-1]
        args = (row, data, minor_calls, phase, left, {v: i for i, v in enumerate(cols)}, True)
        corrected = branches(*args)["tests"]
        legacy = branches(*args, replay_minor_tags=True)["tests"]
        for t in corrected:
            self.assertLess(t["ancient"]["p"], .00001)
        self.assertEqual(next(t for t in legacy if t["route"] == "phased")["ancient"]["p"], 1.)
