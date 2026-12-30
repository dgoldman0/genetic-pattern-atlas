"""Separate structural recovery, held-out decisions and calibration safety."""
from __future__ import annotations

from hashlib import sha256
from importlib.util import find_spec
import json
from pathlib import Path
import unittest

from pattern_atlas.models import overlap
from pattern_atlas.research import overlap as study


class OverlapTest(unittest.TestCase):
    def setUp(self):
        self.choice = (0, 1, 2, 3, 4, 5)
        self.scores = [0]*66
        for i, weight in zip(overlap.pair_indices(self.choice), [10, 5, 5]+[3]*8+[0]*4, strict=True):
            self.scores[i] = weight*overlap.UNIT

    def test_support_and_separation(self):
        d, h = self.scores, self.scores.copy()
        score, _ = overlap.evaluate((d, h), self.choice)
        self.assertAlmostEqual(score, 3*12/30**.5, places=6)  # The separation contrast limits this example.
        for i in overlap.pair_indices(self.choice):
            missing = h.copy()
            missing[i] = None
            self.assertEqual(overlap.evaluate((d, missing), self.choice), (None, "unsupported"))
        for i in overlap.pair_indices(self.choice)[11:]:
            h[i] = 3*overlap.UNIT
        self.assertEqual(overlap.evaluate((d, h), self.choice), (None, "nonpositive"))
        with self.assertRaisesRegex(ValueError, "Unsupported"):
            overlap.evaluate((missing, d), self.choice)

    def test_overlay_preserves_baseline_and_strict_cutoff(self):
        result = dict(score=2.1, choice=self.choice)
        groups = ((0, 1, 2, 3), (6, 7, 8, 9))
        self.assertEqual(overlap.supplement(groups, result, 2.1), groups)
        self.assertEqual(overlap.supplement(groups, result, 2.099999),
                         ((0, 1, 2, 3), (0, 1, 4, 5), (6, 7, 8, 9)))

    def test_independent_participation_and_holdout(self):
        self.scores = [value*3 for value in self.scores]
        result = dict(scores=[self.scores, self.scores.copy()], choice=self.choice)
        result["score"], _ = overlap.evaluate(result["scores"], self.choice)
        self.assertTrue(overlap.separated(result, 4.772168))
        for role in reversed(result["scores"]):
            for i in overlap.pair_indices(self.choice)[11:]:
                role[i] = 4500000
            result["score"], _ = overlap.evaluate(result["scores"], self.choice)
            self.assertGreater(result["score"], 4.772168)
            self.assertFalse(overlap.separated(result, 4.772168))

    def test_separation_counts_only_confirmed_endpoints(self):
        from audits.verify_overlap import assess_separation, target
        from collections import Counter
        choice = self.choice
        draw = dict(scores=[self.scores]*2, choice=choice, score=6.572671)
        missed = dict(choice=None, score=None)
        for direction in study.DIRECTIONS:
            t = 2 if direction == "branching" else 1
            _, edges = target(direction, choice)
            block = dict(trials=[missed]*5, separated=[False]*5, joint=dict(events=edges))
            block["trials"][t] = draw
            block["separated"][t] = True
            c = Counter()
            assess_separation(block, direction, choice, 4.772168, c)
            self.assertEqual(c["strict_supported_event"], 1)
            self.assertEqual(c["strict_wrong"], 0)
            c = Counter()
            assess_separation(block, "graded", choice, 4.772168, c)
            self.assertEqual(c["strict_supported_extra"], 1)
            self.assertEqual(c["strict_wrong"], 1)

    def test_holdout_calibration_and_decision(self):
        m = {c: [0]*128 for c in study.CONTROLS}
        m["pairs"][:3] = [5, 7, 3]
        m["whole"][:2] = [20, 4]
        self.assertEqual(study.cutoff(m)[0], 5)
        with self.assertRaises(ValueError):
            study.cutoff({"graded": [2]*128, **m})
        e = dict.fromkeys((*study.CONTROLS, *study.DIRECTIONS, "graded"), 0)
        rows = [(1, 0)]*256
        self.assertEqual(study.decision(rows, e)["interval"], [.5, .5])
        e["graded"] = 13
        self.assertEqual(study.decision(rows, e)["decision"], "restricted")
        e["pairs"] = 13
        self.assertEqual(study.decision(rows, e)["decision"], "unsafe")

    @unittest.skipUnless(find_spec("numpy"), "Numerical nomination")
    def test_exhaustive_blind_search(self):
        choices, ids = overlap.candidates()
        self.assertEqual(len(set(map(overlap.proposals, choices))), 41580)
        self.assertEqual(ids.shape, (15, 41580))
        self.assertEqual(overlap.nominate(self.scores), (self.choice, 41580))
        self.assertEqual(overlap.nominate([1]*66), (None, 41580))
        self.assertEqual(overlap.nominate([None]*66), (None, 0))
        s = [None]*66
        for k in ids[:, 0]:
            s[k] = self.scores[k]
        self.assertEqual(overlap.nominate(s), (self.choice, 45))
        s[overlap.index(3, 5)] = None
        self.assertEqual(overlap.nominate(s), (None, 0))


@unittest.skipUnless(find_spec("numpy"), "Numerical simulation")
class GeneratorTest(unittest.TestCase):
    def test_association_laws(self):
        import numpy as np
        from audits.overlap import latent
        from pattern_atlas.research import simulation
        rng = np.random.default_rng(5441)
        n = 70000
        h, classes = np.full(n, 2), np.zeros(n)
        u, e = rng.random((n, 20)), rng.random((n, 9))
        # Internal core, first and second private pair, both attachments, separation.
        target = {
            "branching": (.84, .42, .42, .24, .24, 0),
            "graded": (.84, .42, .42, .24, .24, .12),
            "intermediate": (.84, .42, .42, .24, .24, .06),
            "whole": (.84, .84, .84, .48, .48, .48),
            "diffuse": (.42, .42, .42, .24, .24, .24),
            "quartet": (.84, .84, 0, .48, 0, 0),
            "quartet_pair": (.84, .84, .42, .48, 0, 0),
            "disjoint": (.84, .84, .84, .48, 0, 0),
            "pairs": (.84, .42, .42, 0, 0, 0),
            "succession": (.84, 0, .84, 0, .48, 0),
            "branching_uneven": (.84, .672, .168, .384, .096, 0),
            "branching_equal": (.84, .42, .42, .42, .42, 0),
        }
        for case, expected in target.items():
            with self.subTest(case=case):
                x = latent(case, h, classes, u, e)
                np.testing.assert_allclose(x.mean(axis=0), .25, atol=.009)
                corr = np.corrcoef(x.T)
                np.testing.assert_allclose(corr[[0,2,4,0,0,2],[1,3,5,2,4,4]], expected, atol=.019)
        h = np.arange(n) % 5
        for case in (*study.DIRECTIONS, "replacement"):
            np.testing.assert_array_equal(latent(case, h, classes, u, e),
                                          simulation.latent(case, h, classes, u))

    def test_transition_when_two_groups_are_replicated(self):
        import numpy as np
        from audits.overlap import analyze, latent
        from pattern_atlas.components import CatalogMember
        from pattern_atlas.history import Catalog
        from pattern_atlas.research import simulation
        names = [str(i) for i in range(12)]
        catalog = Catalog("0"*64, {m: CatalogMember(i%6+1, (m,)) for i, m in enumerate(names)})
        rng = np.random.default_rng(900)
        perm = rng.permutation(12)
        n = 6000
        for direction in study.DIRECTIONS:
            blocks = []
            for t in range(5):
                x = latent(direction, np.full(n, t), np.zeros(n), rng.random((n, 20)), None)
                x = x[:, np.argsort(perm)].astype(float)
                blocks.append((x[:4500], x[4500:]))
            # The uncalibrated floor alone permits false overlays on the single whole.
            # Keep those errors visible while checking the high-support transition.
            floor = analyze(blocks, 2., catalog, names)
            if direction == "branching":
                self.assertEqual(len(floor["joint"]["groups"][0]), 3)
            result = analyze(blocks, 10., catalog, names)
            truth, events = simulation.mapped_history(direction, perm)
            self.assertEqual(result["joint"]["groups"], truth)
            self.assertEqual(result["joint"]["events"], events)


class EvidenceTests(unittest.TestCase):
    def test_archived_decisions_and_failures(self):
        root = Path(__file__).resolve().parents[1]/"audits"
        initial = json.loads((root/"overlap.json").read_bytes())
        fresh = json.loads((root/"separation.json").read_bytes())
        self.assertEqual(initial["inputs"], fresh["inputs"])
        self.assertEqual(fresh["followup_design_sha256"], sha256((root/"SEPARATION_DESIGN.md").read_bytes()).hexdigest())
        self.assertEqual(initial["inputs"]["design_sha256"], sha256((root/"OVERLAP_DESIGN.md").read_bytes()).hexdigest())
        self.assertEqual(initial["primary"]["failed"], ["graded"])
        self.assertEqual(initial["primary"]["decision"], "restricted")
        self.assertEqual(fresh["primary"]["decision"], "passes")
        for report, cases in ((initial, study.EVALUATION), (fresh, study.SEPARATION)):
            self.assertEqual(tuple(report["cases"]), cases)
            self.assertEqual(report["calibration_sha256"], study.CALIBRATION_SHA256)
            self.assertEqual(report["threshold"], 4.772168)
            for case in cases:
                for level in study.levels(case, report["stage"]):
                    c = report["results"][case][level]
                    self.assertEqual(c["no_nomination"]+c["accepted"]+c["rejected"], 5*256)
                    if "joint_boundary" in c:
                        self.assertEqual(c["joint_boundary"]-c["original_boundary"], c["gained"]-c["lost"])
                        for name, size in (("core", 1), ("private", 2), ("attachment", 8)):
                            stages = ("discovery_support", "discovery_score", "held_support", "held_score", "pass")
                            self.assertEqual(sum(c.get(name+"_"+s, 0) for s in stages), size*256)
                    if report is fresh:
                        self.assertEqual(c["removed"]+c["retained"], c["accepted"])
                        self.assertLessEqual(c["strict_wrong"], c["wrong_histories"])
                        self.assertLessEqual(c["strict_supported_event"], c["initial_supported_event"])
        self.assertEqual(fresh["results"]["graded"]["dated"]["strict_wrong"], 11)
        self.assertEqual(fresh["results"]["intermediate"]["dated"]["strict_wrong"], 176)
