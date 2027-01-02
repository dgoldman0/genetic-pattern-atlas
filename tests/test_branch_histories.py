"""Known histories, full enumeration of masked predictions, and data isolation."""
import unittest
import numpy as np

from audits.branch_histories import assign_strata, decide, marker_test, nominate, physical_observations, role
from audits.verify_branch_histories import verify
from pattern_atlas.models.branch_history import (
    Predictor, correlate, hypotheses, match, mixture_margin, plan, windows,
)
from pattern_atlas.models.history_calibration import simulate
from pattern_atlas.models.short_ld import ERROR_RATE


class HistoryTests(unittest.TestCase):
    def test_compact_evidence(self):
        verify()

    def setUp(self):
        self.rng = np.random.default_rng(17)
        self.names, self.states = hypotheses(2, 2, 2)
        self.positions = [30, 35, 10, 15, 40, 51]
        self.bg = np.array([.17, .06, .1, .15, .07, .2])
        self.model = Predictor(self.positions, 2, self.states, self.bg)

    def test_direct_sum_over_copies(self):
        d = np.array([[1], [1], [0], [1], [-1], [1]])
        eligible = self.model.eligible(d)
        scores, gains = self.model.scores(d, eligible, details=True)
        self.assertTrue(np.allclose(gains.sum(axis=0)/3, scores))
        for i, mask in enumerate(self.model.cuts):
            j = mask.target
            if not eligible[i, 0]:
                self.assertEqual(gains[i].max(), 0.)
                continue
            for k, template in enumerate(self.states):
                def likelihood(sites):
                    value = 0.
                    for a, p in [(self.bg, .8), (template, .2)]:
                        for b, q in [(self.bg, .8), (template, .2)]:
                            prob = p*q
                            for t in sites:
                                if d[t, 0] >= 0:
                                    v = ERROR_RATE + (.5-ERROR_RATE)*(a[t]+b[t])
                                    prob *= v if d[t, 0] else 1-v
                            value += prob
                    return value
                prob = likelihood((*mask.visible, j))/likelihood(mask.visible)
                base = self.model.base[j]
                expected = np.log(prob / (base if d[j, 0] else 1-base))
                self.assertAlmostEqual(gains[i, 0, k], expected, places=12)
            other = d.copy()
            other[mask.neighbor] = 1
            _, revised = self.model.scores(other, self.model.eligible(other), details=True)
            np.testing.assert_allclose(gains[i], revised[i], atol=1e-12)

    def test_frozen_windows_and_agreement(self):
        self.assertEqual(len(list(windows())), 63)
        n = 1440
        ages = np.repeat([-750., -250., 250., 750.], n//4)
        groups = np.arange(n)%8
        roles = np.arange(n)%3
        ok = np.ones(n, bool)
        scan = plan(ages, roles, groups, ok, ["left", "right"])
        x = np.where(ages < 0, 1., -1.)
        s = np.stack([x, -x], axis=1)
        value, top, rows = scan.evaluate(s, ledger=True)
        self.assertGreater(value, 1)
        self.assertEqual(rows[top[0]]["forward"], ["left", "right"])
        self.assertEqual(rows[top[0]]["backward"], ["right", "left"])
        self.assertGreater(mixture_margin(scan, top, s[None], ok[None]), 0.)
        # Changing outcomes in the validation families cannot change discovery.
        s[roles == 2] *= -1
        self.assertEqual(scan.evaluate(s)[:2], (0., None))
        s[roles == 2] *= -1
        s[roles == 1] *= -1
        self.assertIsNone(scan.evaluate(s)[1])
        missing = plan(ages, roles, groups, ~ok, ["left", "right"])
        self.assertIsNone(missing.evaluate(s)[1])

    def test_matched_and_missing(self):
        labels, missing = assign_strata(np.zeros((3, 4)), np.array([1., 0., .8]), np.zeros(3, int))
        np.testing.assert_array_equal(missing, [False, True, False])
        self.assertNotIn(labels[1], labels[~missing])
        with self.assertRaises(ValueError):
            assign_strata(np.zeros((3, 4)), np.array([1., np.nan, .8]), np.zeros(3, int))
        groups = np.repeat([0, 1, 2], [5, 4, 3])
        left = np.array([True, False, False, False, False, True, True, False, False, True, True, True])
        (a, b), result = match(groups, left, ~left)
        self.assertEqual(result["matched"], [3, 6])
        self.assertAlmostEqual(a @ groups, b @ groups)
        self.assertFalse(result["supported"])
        self.assertIsNone(correlate(groups, groups, groups))
        self.assertEqual(role("atlas", 66), role("atlas", 66))
        self.assertEqual(set(role("akbari", i) for i in range(40)), {0, 1, 2})

    def test_simulated_calls_and_markers(self):
        n = 1200
        years = np.arange(n)*5-4000.
        groups = np.arange(n) % 9
        mask = self.rng.random((6, n)) < .1
        for mode in ("change", "stable", "turnover", "breakup"):
            d = simulate(self.rng, self.model, years, groups, mask, mode, span_cm=.8,
                         positions=self.positions, change=(0., 1, 2))
            np.testing.assert_array_equal(d < 0, mask)
            self.assertTrue(np.all((d >= -1) & (d <= 1)))
        d = self.states[self.rng.integers(1, 3, size=n)].T
        record = dict(cols=list(range(6)), bp=self.positions, core=2)
        obs = dict(enumerate(d))
        obs[6] = d[2].copy()
        markers = {6: {"bp": 11}}
        roles = np.arange(n)%3
        r = nominate(record, self.model, d, markers, obs, groups, roles)
        self.assertEqual(r["winner"], dict(col=6, sign=1))
        obs[6][roles == 2] ^= 1
        self.assertEqual(r, nominate(record, self.model, d, markers, obs, groups, roles))
        res, _ = marker_test(record, self.model, d, markers, 6, obs[6], groups, roles == 1)
        self.assertEqual(res["hidden"], 2)

    def test_abstain_if_uncalibrated(self):
        r = dict(p=.001, shuffle=0., statistic=5.,
                 selection=dict(date_stable=11, width=500, vs_mixture=.1),
                 calibration=dict(recovery={"500": {"powered": False}}, cutoff=1.,
                                  negative={"breakup": dict(n=60, above=4)}))
        decide([r])
        self.assertEqual(r["failed"], ["breakup", "resolution"])
        self.assertFalse(r["passed"])

    def test_exact_and_compatible_copy_dates(self):
        markers = {10: {"minor": 1}, 20: {"minor": 0}}
        direct = {10: [2, 1, 2, -1], 20: [0, 1, 2, 0]}
        modern = {10: [1, 0], 20: [1, 1]}
        r = physical_observations([10, 20], [1, 1], direct, np.array([-1500, -2000, -500, -100]),
                                  modern, markers)
        self.assertEqual(r, dict(living=1, missing=1, possible=1, forced=1, dates=[-1500., -1500.]))
