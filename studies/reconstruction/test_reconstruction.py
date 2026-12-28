"""Small checks with no public genomes or scored outcomes."""
from itertools import combinations, product
import unittest

import numpy as np

import copies as m
import nominate
import panel
import score
import summarize


class CopyTests(unittest.TestCase):
    def test_all_configurations_once(self):
        # Pairwise intersection sizes plus triple intersection identify a configuration.
        def signature(labels):
            a, b, c = map(set, np.reshape(labels, (3, 2)))
            return tuple(map(len, (a & b, a & c, b & c, a & b & c)))

        possible = {signature(p) for p in product(list(combinations(range(6), 2)), repeat=3)}
        observed = {signature(p) for p in m.LABELS.values()}
        self.assertEqual(possible, observed)
        self.assertEqual(len(observed), len(m.STATES))
        self.assertAlmostEqual(m.PRIOR.sum(), 1.)
        self.assertAlmostEqual(m.PAIR_PRIOR.sum(), 1.)

    def test_site_calculation_by_explicit_copy_draws(self):
        calls = np.array([[0, 3, 1], [2, 2, 0], [0, 2, 1]])
        q = np.array([.32, .19, .68])
        prob, parental = m.sites(calls, q)
        for j, pattern in enumerate(calls.T):
            for k, state in enumerate(m.LABELS.values()):
                total = np.zeros(3)
                for values in product((0, 1), repeat=max(state)+1):
                    weight = np.prod([q[j] if x else 1-q[j] for x in values])
                    for choice in product((0, 1), repeat=3):
                        v = weight/8
                        for i, d in enumerate(pattern):
                            allele = values[state[2*i+choice[i]]]
                            v *= (1-m.ERROR if d == 2*allele else
                                  1 if d == 3 else .5 if d == 1 else m.ERROR)
                        total += v*np.array((1, *values[:2]))
                self.assertAlmostEqual(prob[j, k], total[0])
                np.testing.assert_allclose(parental[j, k], total[1:]/total[0])

    def test_paths_match_explicit_enumeration(self):
        prior = np.array([.3, .7])
        likelihood = np.array([[1., 3.], [.5, 1.], [1., 2.], [1., .01]])
        path = m.smooth(np.log(likelihood), prior)
        sums = np.zeros((3, *likelihood.shape))
        for states in product((0, 1), repeat=4):
            w = prior[states[0]]
            for i, s in enumerate(states):
                w *= likelihood[i, s]
                if i:
                    w *= .96*(s == states[i-1]) + .04*prior[s]
            for i, s in enumerate(states):
                sums[0, i, s] += w
                if i and states[i-1] == s:
                    sums[1, i, s] += w
                if i < 3 and states[i+1] == s:
                    sums[2, i, s] += w
        np.testing.assert_allclose(path.probability, sums[0]/sums[0].sum(axis=1, keepdims=True))
        np.testing.assert_allclose(path.left, sums[1]/sums[0])
        np.testing.assert_allclose(path.right, sums[2]/sums[0])

    def test_flanks_and_reset(self):
        # Single continuous run. The only visible evidence is on block 7.
        p = m.smooth(np.zeros((24, 1)), np.ones(1))
        e = np.zeros((24, 1))
        e[7] = np.log(3.)
        expected = .5 + .25*m.DECAY**np.arange(1, 9)
        np.testing.assert_allclose(m.orient(p, e)[:, 0], expected)
        np.testing.assert_allclose(m.orient(p, e[::-1])[:, 0], expected[::-1])
        p.left[8] = 0
        np.testing.assert_allclose(m.orient(p, e), .5)

    def test_frozen_orientation_marginalizes_over_run_endpoints(self):
        prior = np.array([.4, .6])
        path = m.smooth(np.zeros((24, 2)), prior)
        evidence = np.zeros((24, 2))
        evidence[[6, 17]] = np.log([[3, .5], [.25, 2.]])
        expected = np.zeros((8, 2))
        for j, t in enumerate(m.HIDDEN):
            left, right = t-6, 17-t
            stay = .96 + .04*prior
            for l, r in product((0, 1), repeat=2):
                mass = ((stay**left if l else 1-stay**left) *
                        (stay**right if r else 1-stay**right))
                a = .5 + l*m.DECAY**left*(np.array([.75, 1/3])-.5)
                b = .5 + r*m.DECAY**right*(np.array([.2, 2/3])-.5)
                expected[j] += mass*a*b/(a*b+(1-a)*(1-b))
        np.testing.assert_allclose(m.orient(path, evidence), expected)

    def test_symmetry_and_masking(self):
        rng = np.random.default_rng(38)
        b = np.repeat(np.arange(24), 12)
        f = rng.uniform(.05, .95, len(b))
        x = rng.integers(0, 4, (4, len(b)))
        hidden = (b >= 8) & (b < 16)
        x[0, hidden], x[1, hidden] = 0, 3
        best, take, _ = score.masks(x, b)
        observed, path = score.infer(x, b, f, best, take)
        x[0, hidden] = 2
        new, new_path = score.infer(x, b, f, best, take)
        np.testing.assert_array_equal(observed, new)
        np.testing.assert_array_equal(path, new_path)
        x[0, ~hidden] = 2
        _, different = score.infer(x, b, f, best, take)
        np.testing.assert_array_equal(path, different)
        swapped, _ = score.infer(x[[0, 1, 3, 2]], b, f, 1-best, take)
        normal, _ = score.infer(x, b, f, best, take)
        np.testing.assert_allclose(swapped, normal)
        with self.assertRaisesRegex(ValueError, "visible"):
            m.predict(x[1:], x[0], b, f, best, take)

    def test_hidden_genotype_does_not_choose_contributor(self):
        b = np.array([8, 9, 10, 11])
        calls = np.array([[3, 3, 3, 2], [3, 3, 3, 3], [2, 2, 2, 3], [3, 3, 3, 2]])
        best, _, info = score.masks(calls, b)
        self.assertEqual((best, info["n"], info["extra"], info["supported"]), (0, 1, 1, 0))
        np.testing.assert_allclose(score.losses(np.array([.8, .2]), .5), [.34, .34])

    def test_fixed_scenarios_preserve_missingness(self):
        b = np.repeat(np.arange(24), 20)
        f = np.full(len(b), .45)
        missing = np.zeros((4, len(b)), bool)
        missing[1, (b >= 8) & (b < 16)] = True
        for scenario in score.SCENARIOS:
            x, tx, states = score.simulate(0, scenario, 0, b, f, missing)
            np.testing.assert_array_equal(x == 3, missing)
            self.assertEqual(len(tx), len(b))
            self.assertEqual(score.masks(x, b)[2]["supported"], 1)
            if scenario == "partial":
                self.assertEqual([m.STATES[k] for k in states[14:16]], ["star", "pa"])


class SelectionTests(unittest.TestCase):
    def test_must_overlap_all_pairs_on_one_chromosome(self):
        def pair(c, a, b):
            return {"intervals": [dict(chrom=c, start_cm=str(a), end_cm=str(b))]}

        edges = {(0, 1): pair(1, 0, 12), (0, 2): pair(1, 4, 22), (1, 2): pair(2, 4, 16)}
        self.assertFalse(nominate.overlaps(edges, False, 3))
        edges[1, 2] = pair(1, 4, 16)
        self.assertEqual(nominate.overlaps(edges, False, 3), {(0, 1, 2): [(1, 4, 12)]})
        edges[1, 2] = pair(1, 4.01, 16)
        self.assertFalse(nominate.overlaps(edges, False, 3))

    def test_byte_order(self):
        packed = np.array([[27, 228], [0, 255]], np.uint8)
        np.testing.assert_array_equal(panel.unpack(packed, [1, 0], np.arange(8)),
                                      [[0]*4+[3]*4, [0, 1, 2, 3, 3, 2, 1, 0]])

    def test_global_holdout(self):
        roster = [dict(genetic_id=str(i), master_id=str(i), role="PRIMARY", owning_panel="x")
                  for i in range(8)]
        cases = [dict(ids=[(str(i), str(i)) for i in order], cohort="x", family=0, group=0)
                 for order in ((0, 1, 2, 3), (4, 0, 5, 6))]
        plan = dict(cases=cases, excluded=list(map(str, range(7))))
        final, pools, report = panel.bind(plan, roster)
        self.assertEqual(report["reused"], 1)
        self.assertEqual(final[0]["order"][0], 4)
        self.assertEqual(pools["x"], [7])


class DecisionTests(unittest.TestCase):
    def test_clusters_keep_whole_families(self):
        weights = summarize.bootstrap([1, 2, 2, 2])
        np.testing.assert_array_equal(weights[:, 1], weights[:, 2])
        np.testing.assert_array_equal(weights[:, 2], weights[:, 3])
        np.testing.assert_array_equal(weights[:, 0]+weights[:, 1], 2)

    def test_support_and_outside_cohort_gate(self):
        cases = [dict(cohort="other" if i < 10 else summarize.LARGEST, group=i % 12)
                 for i in range(60)]
        rows = [dict(case=i, n=20, joint=.19, **{name: .2 for name in m.METHODS[1:]})
                for i in range(60)]

        def decision():
            return summarize.decide(summarize.compare(cases, rows), [])[0]["result"]

        self.assertEqual(decision(), "pass")
        for r in rows[:10]:
            r["joint"] = .2
        self.assertEqual(decision(), "short")
        cases[0]["cohort"] = summarize.LARGEST
        self.assertEqual(decision(), "unresolved")


if __name__ == "__main__":
    unittest.main()
