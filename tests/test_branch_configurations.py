"""Synthetic phased copies, missing cells and independent two-copy likelihood checks."""
from itertools import product
import unittest

import numpy as np

from pattern_atlas.models import branch_configurations as bc


def phased(*rows):
    return np.array([list(map(int, s)) for s in rows], np.int8).T.reshape(len(rows[0]), -1, 2)


class ConfigurationTests(unittest.TestCase):
    def setUp(self):
        self.d = bc.Definition("long", (0, 1, 2, 3, 4), (1, 1, 1, 1, 1), 1, 3)
        self.train = phased("10100", "10100", "00000", "10100", "11110", "10001")

    def test_nonprefix_mixed_and_nested(self):
        s = "10100"
        self.assertEqual(self.d.classify(s), dict(kind="partial_A", a="010", b="0"))
        self.assertTrue(bc.interpret(s, [self.d])[1])
        self.assertEqual(self.d.classify("10101")["kind"], "mixed")
        self.assertFalse(bc.interpret("10101", [self.d])[1])
        alt = bc.Definition("short", (0, 1, 4, 2), (1, 0, 1, 1), 2, 1)
        self.assertEqual(alt.classify(s)["kind"], "B")
        self.assertFalse(bc.interpret(s, [self.d, alt])[1])
        self.assertIsNone(alt.classify("11100"))

    def test_observed_and_required(self):
        dose = np.array([[2, 0, 2, 0, 0], [2, 1, 1, 0, 0], [2, 0, -1, 0, 0],
                         [2, 2, 2, 2, 1]]).T
        self.assertEqual(bc.required(dose), {"10100", "11111", "11110"})
        result = bc.census([self.d], self.train, np.array([True, False, False]),
                           dose, np.array([-500, -800, -900, -1200]), np.array([1, 1, 1, 0], bool))
        self.assertEqual(result["complete"], 3)
        rows = {r["string"]: r for r in result["rows"]}
        s = rows["10100"]
        self.assertEqual([s[k] for k in ("copies", "train", "held", "forced", "possible", "outside")],
                         [3, 1, 1, 1, 1, 1])
        self.assertEqual(s["dates"], [-500., -500.])
        self.assertTrue(s["recurrent"])
        self.assertFalse(rows["11111"]["recurrent"])
        self.assertNotIn("00000", rows)
        self.assertEqual(bc.removal_sets(self.train[:, :1], [self.d]), [])
        self.assertEqual(bc.removal_sets(self.train, [self.d]), [["10100"]])
        with self.assertRaises(ValueError):
            bc.sequence_counts(-self.train, np.ones(3, bool))

    def test_shuffle_keeps_two_copies_and_missingness(self):
        x = phased("10100", "10100", "10100", "10100")
        dose = np.array([[2, 0, 2, 0, -1]]).T
        self.assertEqual(bc.shuffled_recurrence([self.d], x, np.array([True, False]), np.zeros(2, int),
                                                dose, np.zeros(1, int), np.random.default_rng(4), 5),
                         [[1, 1]]*5)

    def test_pairs_against_full_ordered_enumeration(self):
        donors = self.train.reshape(5, -1).T
        positions = [10, 20, 30, 40, 80]
        y = np.array([[1, 0, 1, 0, 0], [1, 1, 1, 0, -1], [-1, 0, 1, -1, -1],
                      [0, 0, -1, -1, 1]], np.int8).T
        model = bc.DonorPairs(self.train, [["10100"]])
        gain, count, info = model.scores(y, positions, [2])
        self.assertEqual(count.tolist(), [1, 1, 0, 0])
        self.assertEqual(info, dict(scored=2, missing=1, invisible=1, n=2))
        for sample in (0, 1):
            vals = []
            for subset in (donors, [row for row in donors if bc.bits(row) != "10100"]):
                def joint(sites):
                    answer = 0.
                    for left, right in product(subset, repeat=2):
                        p = .005+.495*(left+right)
                        answer += np.prod([p[j] if y[j, sample] else 1-p[j] for j in sites if y[j, sample] >= 0])
                    return answer
                vals.append(np.log(joint([0, 2, 3, 4])/joint([0, 3, 4])))
            self.assertAlmostEqual(gain[sample, 0], vals[0]-vals[1], places=12)
        other = y.copy()
        other[1] = 1-other[1]
        np.testing.assert_allclose(model.scores(other, positions, [2])[0], gain, atol=1e-12)

    def test_matched_association(self):
        data = np.tile([0, 1], 100)
        groups = np.repeat(np.arange(4), 50)
        record, sample = bc.association(data.astype(float), data, groups)
        self.assertGreater(record["z"], 10.)
        self.assertEqual(bc.permutation_p(sample, 1, np.random.default_rng(8), 99), 0)
        self.assertEqual(bc.permutation_p(sample, -1, np.random.default_rng(8), 99), 99)
        p_pos, z_pos = bc.skovgaard_permutation_p(sample, 1)
        p_neg, z_neg = bc.skovgaard_permutation_p(sample, -1)
        self.assertLess(p_pos, 1e-30)
        self.assertGreater(z_pos, 10.0)
        self.assertGreater(p_neg, 0.99)
        self.assertLess(z_neg, -10.0)
        self.assertIsNone(bc.association(data, groups % 2, groups)[0]["z"])
        self.assertIsNone(bc.association(data, np.ones(200), groups)[0]["z"])

    def test_skovgaard_matches_exact_stratified_permutations_on_skewed_rare_data(self):
        from scipy.special import expit
        rng = np.random.default_rng(77)
        n = 600
        g = np.repeat(np.arange(6), 100)
        # Skewed contrast like P(A|vis) - P(B|vis)
        x = np.where(rng.random(n) < 0.12, rng.uniform(0.6, 1.0, n), rng.normal(0.0, 0.05, n))
        # Moderate signal landing around p ~ 1e-3 so 20k direct perms resolve accurately
        y = (rng.random(n) < expit(-3.3 + 2.4 * x)).astype(np.int8)
        sample = (x, y, g)
        p_sp, z_ex = bc.skovgaard_permutation_p(sample, 1)
        hits = bc.permutation_p(sample, 1, np.random.default_rng(78), trials=19999)
        p_mc = (hits + 1) / 20000.0
        self.assertGreater(z_ex, 2.0)
        # Skovgaard double-saddlepoint stays within a factor of 2 of exact Monte Carlo even on skewed rare draws
        self.assertLess(abs(np.log(p_sp / p_mc)), np.log(2.0))
        # Null calibration: under shuffled y, p_sp stays super-uniform / calibrated (no extreme false positive)
        y_null = rng.permutation(y)
        p_null, _ = bc.skovgaard_permutation_p((x, y_null, g), 1)
        self.assertGreater(p_null, 1e-3)


class DesignTests(unittest.TestCase):
    def test_discovery_excludes_evaluation_and_masks_nearest_marker(self):
        from audits.branch_configurations import nominate, evaluate_targets
        from pattern_atlas.models.branch_history import Predictor, hypotheses
        _, hypotheses_matrix = hypotheses(2, 2, 1)
        sites = [100, 120, 200, 240, 300]
        case = dict(bp=sites, name="case", first=[1, 1, 1, 1, 1],
                    model=Predictor(sites, 2, hypotheses_matrix, np.full(5, .1)))
        n = 1800
        labels = np.arange(n) % 3
        y = np.arange(n) % 2
        ak = {100: np.ones(n, int), 120: np.ones(n, int), 200: y.copy(), 240: y.copy(),
              300: 1-y, 210: y.copy()}
        groups = np.arange(n)//120
        d = dict(cases=[case], ak=ak, roles=labels, ak_g=groups, chrom=1,
                 markers={p: dict(prior=p in sites) for p in ak}, old=ak, atlas_g=groups)
        rows = nominate(d, 0)
        self.assertEqual(rows[0]["selected"]["sign"], 1)
        self.assertEqual(rows[0]["choices"][0]["hidden"], 200)
        ak[200][:] = 1-ak[200]
        ak[210][labels == 2] = 1-ak[210][labels == 2]
        self.assertEqual(nominate(d, 0), rows)
        evaluation = {k: v[labels == 2] for k, v in ak.items()}
        test = evaluate_targets(d, 0, rows, evaluation, groups[labels == 2])[0]
        self.assertLess(test["evaluation"]["z"], 0.)
        self.assertEqual(test["p"], 1.)

    def test_native_row_order_and_missingness(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from audits.branch_configurations import native_rows
        with TemporaryDirectory() as root:
            path = Path(root)/"fixture"
            with path.open("wb") as f:
                f.write(bytes(48))
                for first in (0b00101100, 0b11110010):
                    f.write(bytes([first])+bytes(308253))
            x = native_rows(path, [1, 0], [3, 2, 0, 1], 2)
            self.assertEqual(x.tolist(), [[1, 0], [0, -1], [-1, 0], [-1, 1]])


class PairTests(unittest.TestCase):
    def test_all_phases_without_copy_label_duplicates(self):
        from audits.configuration_pairs import phase_pairs
        for heterozygotes in range(7):
            dose = np.array([2, 0]+[1]*heterozygotes)
            options = list(phase_pairs(dose))
            self.assertEqual(len(set(tuple(sorted(p)) for p in options)), 2**max(0, heterozygotes-1))
            for a, b in options:
                np.testing.assert_array_equal(np.array(list(a), int)+np.array(list(b), int), dose)
        self.assertFalse(list(phase_pairs(np.array([2, -1]))))

    def test_shared_date_does_not_imply_same_person(self):
        from audits.configuration_pairs import pairs
        records = dict(rows=[dict(string="11", forced=2), dict(string="10", forced=2)])
        dose = np.array([[2, 2, 2, 2], [0, 2, 1, -1]])
        self.assertEqual(pairs(records, dose, np.array([-2000, -2000, -500, -500])),
                         [dict(strings=["10", "11"], n=1, dates=[-500., -500.])])


class ConfigurationEvidence(unittest.TestCase):
    def test_compact_configuration_record(self):
        from audits.verify_branch_configurations import verify
        result = verify()
        regions = result["regions"]
        self.assertEqual(sum(g["counts"]["extended"]["repeat_strict"] for g in regions), 52)
        self.assertTrue(all(not t["passed"] for g in regions for t in g["controls"]))
        self.assertTrue(all(sum(g["controls"][j]["removal_passes"] for g in regions) > 0 for j in range(20)))
