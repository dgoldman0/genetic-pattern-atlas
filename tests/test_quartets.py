"""Numerical controls for tree distance, discordance and family/site accounting."""
from importlib.util import find_spec
import unittest


@unittest.skipUnless(find_spec("numpy"), "Install NumPy for quartet controls")
class QuartetTests(unittest.TestCase):
    def setUp(self):
        import numpy as np
        from pattern_atlas.models import quartets
        self.np = np
        self.q = quartets

    def test_tree_incompatible_and_star(self):
        # A tree with unit pendant and unit internal lengths. The second row
        # is a square with two incompatible splits. A star has no resolution.
        d = self.np.array([[2, 2, 3, 3, 3, 3], [1, 1, 1, 1, 2, 2], [2] * 6])
        result = self.q.quartet_delta(d)
        self.np.testing.assert_allclose(result[:2], [0., 1.])
        self.assertTrue(self.np.isnan(result[2]))

    def test_window_intersection_and_rotations(self):
        from audits.concordance import template_quartets
        windows = [(chrom, {"start_cm": start, "end_cm": start + .5})
                   for chrom in range(1, 5) for group in range(4)
                   for start in [12*group + i*.5 for i in range(4)]]
        plans, common = template_quartets(windows)
        self.assertEqual(len(common), 64)
        for scale in ("local", "linked", "distant", "unlinked"):
            self.np.testing.assert_array_equal(plans[scale], plans[scale + "_common"])
            self.assertEqual(sorted(plans[scale].ravel()), list(range(256)))
        _, common = template_quartets(windows[:16])
        self.assertEqual(len(common), 0)

    def test_known_change_and_abstentions(self):
        np = self.np
        a, b = np.tile([[1., -1., 1., -1.], [1., 1., -1., -1.]], 25)
        data = np.array([[a, a, b, b], [a, b, a, b], [a, b, b, a], [a]*4,
                         [a, b, b, a], [a, b, a, a*0]])
        data[4, 0, :30] = np.nan
        stats = self.q.measure(data, min_rows=80, min_effective=8, gap=0.02)
        self.assertEqual(stats.complete.tolist(), [100]*4 + [70, 100])
        self.assertEqual(stats.winner.tolist(), [0, 1, 2, -1, -1, -1])
        np.testing.assert_allclose(stats.delta[:3], 0., atol=1e-6)
        self.assertFalse(stats.variable[5])
        score = self.q.preferred_gain(data[:3], np.array([0, 0, 0]))
        np.testing.assert_allclose(score.mean(axis=1), [1., -0.5, -0.5])

    def test_equal_site_weight_and_signs(self):
        np = self.np
        means = self.q.site_means(np.array([2, 9, -1, 0]), np.array([2, 9, 1, 0]), np.array([3, 3, 4, 5]))
        np.testing.assert_array_equal(means, [1., -1.])
        self.assertEqual(self.q.sign_reference(np.ones(100), seed=42, draws=9999), 0.0001)
        self.assertEqual(self.q.sign_reference(np.zeros(100), seed=42, draws=9999), 1.0)

    def test_regrouping_masks_is_deterministic_and_independent(self):
        np = self.np
        data = np.tile(np.arange(50., dtype=float), (4, 1))
        data[:, 2] = np.nan
        groups = np.arange(50) // 25
        a = self.q.permute_features(data, groups, seed=55)
        b = self.q.permute_features(data, groups, seed=55)
        np.testing.assert_array_equal(a, b)
        for g in (0, 1):
            np.testing.assert_array_equal(np.sort(a[:, groups == g]), np.sort(data[:, groups == g]))
        self.assertFalse(np.array_equal(a[0], a[1], equal_nan=True))

    def test_recurrence_conflict_and_chance(self):
        np = self.np
        rng = np.random.default_rng(63)
        def discover(x):
            return self.q.measure(x, min_rows=80, min_effective=8, gap=0.02).winner
        # No fitted threshold. These are independent batches in disjoint families.
        n = 1024
        def make():
            return rng.normal(size=(n, 4, 160))
        a, b = discover(make()), discover(make())
        valid = (a >= 0) & (b >= 0)
        self.assertGreater(valid.sum(), 400)
        self.assertLess(abs((a[valid] == b[valid]).mean() - 1/3), 0.07)
        def paired():
            signal = rng.normal(size=(n, 2, 160))
            return np.repeat(signal, 2, axis=1) + 0.6*make()
        early, late = paired(), paired()
        self.assertTrue((discover(early) == discover(late)).all())
        self.assertTrue((discover(early) != discover(late[:, [0, 2, 1, 3]])).all())

    def test_held_out_transfer_and_independent_recount(self):
        from contextlib import redirect_stdout
        from io import BytesIO, StringIO
        import json
        from types import SimpleNamespace
        from audits.concordance import analyze
        from audits.verify_concordance import recount

        np = self.np
        rng = np.random.default_rng(370)
        n = 160
        # Four disjoint panels in order: early catalog, early fit, late catalog, late fit.
        site = [SimpleNamespace(site_id=i % 40) for i in range(4*n)]
        cohort = SimpleNamespace(cohort=SimpleNamespace(members=site))
        early = np.arange(4*n) < 2*n
        catalog = np.arange(4*n) % (2*n) < n
        noise = rng.normal(size=(4*n, 2))
        st = SimpleNamespace(mean_ce=np.where(early, -100, 100), is_cat=catalog,
                             horizon_id=(~early).astype(int), region_id=np.zeros(4*n, dtype=int),
                             assay_cat=np.zeros(4*n, dtype=int), cov10_by_chrom={1: noise})
        # Plant the same pair structure independently on both sides of the marker split.
        x = np.repeat(rng.normal(size=(2, 50, 4*n)), 2, axis=1)
        x += .4*rng.normal(size=x.shape) + 2*noise[:, 0]
        plan = {"local": np.arange(100).reshape(-1, 4)}
        def score(values):
            ledger = BytesIO()
            with redirect_stdout(StringIO()):
                result = analyze(cohort, st, np.arange(4*n), plan, list(map(str, range(100))),
                                 [1]*100, values, np.ones_like(values), 2, ledger)
            return result["local"], [json.loads(line) for line in ledger.getvalue().splitlines()]
        results, records = score(x)
        self.assertEqual(results["adjusted"]["late"]["agree"], 25)
        self.assertEqual(results["adjusted"]["late"]["site_score"]["sites"], 40)
        self.assertEqual(results["adjusted"]["late"]["site_score"]["p_site"], .0001)
        self.assertLess(results["shuffled"]["late"]["agree"], 20)
        recount(records, results["adjusted"])
        records[0]["measurements"]["late"][0] = 1
        with self.assertRaises(ValueError):
            recount(records, results["adjusted"])
        # Only the unused early marker half in late fit changes.
        x[0, :, 3*n:] = np.nan
        check, _ = score(x)
        self.assertEqual(results["adjusted"], check["adjusted"])
        self.assertEqual(check["same_markers"]["late"]["low_rows"], 25)


class ConcordanceReportTests(unittest.TestCase):
    def test_report_census_and_gates(self):
        from pathlib import Path
        import json
        from math import comb
        report = json.loads((Path(__file__).parents[1]/"audits/concordance.json").read_bytes())
        for context, values in report["graph"]["nesting"].items():
            self.assertEqual(sum(values.get(key, 0) for key in ("crossing", "nested", "disjoint")),
                             comb(values["definitions"], 2), context)
        for group, modes in report["comparison"].items():
            for mode, phases in modes.items():
                for key, record in phases.items():
                    self.assertEqual(sum(record[k] for k in ("decisive", "unresolved", "low_variation", "low_rows")),
                                     record["n"], (group, mode, key))
                    if key != "discovery":
                        self.assertEqual(record["n"], phases["discovery"]["decisive"])
                        self.assertEqual(record["agree"] + record["disagree"], record["decisive"])
        for key, decision in report["primary"].items():
            modes = report["comparison"][key]
            score = modes["adjusted"]["late"]["site_score"]
            control = modes["shuffled"]["late"]["site_score"]
            passed = score["sites"] >= 30 and score["p_site"] <= .01 and score["gain"] > max(0, control["gain"])
            self.assertEqual(passed, decision == "transfer", key)
        self.assertEqual(report["comparison"]["diagnostics"]["adjusted"]["discovery"]["unresolved"], 15)
