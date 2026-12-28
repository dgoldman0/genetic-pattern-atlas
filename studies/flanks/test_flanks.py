"""Small public-data-free controls for copy paths and holdouts."""
from itertools import product
from pathlib import Path
import tempfile
import unittest

import numpy as np

import paths as m
import run
from evidence_io import checked, sha
from summarize import contrast, decide


class CopyTests(unittest.TestCase):
    def test_block_probability_by_enumeration(self):
        # Sum all four founder bits and all random parental draws without the coefficient table.
        p = .31
        calls = np.array(list(product(range(3), repeat=3)))
        actual = m.likelihood(calls, np.full(len(calls), p))
        for a, b in [(0, 0), (0, 3), (1, 2), (3, 3)]:
            expect = np.zeros(len(calls))
            for x in product(range(2), repeat=4):
                w = p**sum(x)*(1-p)**(4-sum(x)) / 8
                for sides in product(range(2), repeat=3):
                    bits = [x[2*k + m.BITS[u, k]] for u, k in zip((0,a,b), sides)]
                    weight = np.where(calls == 2, 1., np.where(calls == bits, 1-m.ERROR, m.ERROR))
                    expect += w * weight.prod(axis=1)
            np.testing.assert_allclose(expect, actual[:, 4*a+b], atol=1e-13)

    def test_transition_includes_shared_query_switches(self):
        np.testing.assert_allclose(m.ACROSS.sum(axis=1), 1)
        np.testing.assert_allclose(np.linalg.matrix_power(m.STEP, 13), m.ACROSS)
        self.assertGreater(m.STEP[0, 15], m.STEP[0, 3] * m.STEP[0, 12])
        np.testing.assert_allclose(m.transitions(0), np.eye(16))

    def test_same_marginals_can_predict_different_answers(self):
        state = np.zeros((4, 4))
        state[0, 0] = state[3, 3] = .5
        prior = state.ravel()
        separate = m.alternatives(prior)[1].reshape(4, 4)
        for axis in (0, 1):
            np.testing.assert_allclose(state.sum(axis), separate.sum(axis))
        pred = m.predict(prior, np.array([[1, 1]]), np.array([.2]), np.array([0]))
        self.assertNotAlmostEqual(pred[0, 0], pred[0, 1])

    def test_held_block_not_used_twice(self):
        rng = np.random.default_rng(81)
        weights = m.norm(rng.random((2,16)))
        emission = rng.random((8,16))
        x = m.leave_block_out(weights, emission)
        emission[3] = rng.random(16)
        y = m.leave_block_out(weights, emission)
        np.testing.assert_allclose(x[3], y[3])
        self.assertFalse(np.allclose(x[2], y[2]))

    def test_no_query_link(self):
        prior = m.left_posterior(np.full((1,3),2), np.array([.18]), np.array([4]))
        np.testing.assert_allclose(prior, 1/16)
        preds = m.predict(prior, np.array([[0,1],[2,2]]), np.array([.3,.4]), np.array([0,2]))
        np.testing.assert_allclose(preds[0, :4], preds[0,0])
        np.testing.assert_allclose(preds[1], .4*(1-2*m.ERROR)+m.ERROR)

    def test_swap_labels_and_single_contributor(self):
        rng = np.random.default_rng(21)
        prior = m.norm(rng.random(16))
        donors = np.array([[0,1],[1,0],[0,2],[2,1]])
        p = np.array([.2,.7,.5,.1])
        pred = m.predict(prior, donors, p, np.zeros(4,int))
        rev = m.predict(prior, donors[:,::-1], p, np.zeros(4,int))
        np.testing.assert_allclose(pred[:, 0], rev[:, 3])
        np.testing.assert_allclose(pred[:, 3], rev[:, 0])
        np.testing.assert_allclose(pred[:, 2], rev[:, 2])
        relabeled = m.predict(prior.reshape(4, 4).T.ravel(), donors[:,::-1], p, np.zeros(4,int))
        np.testing.assert_allclose(pred, relabeled)
        uniform = m.predict(np.full(16,1/16), donors, p, np.zeros(4,int))
        self.assertAlmostEqual(uniform[2, 4], uniform[2, 0])

    def test_phasing_symmetry_and_cut(self):
        left, right = np.array([.9,.05]), np.array([.8,.1])
        p = m.pair_probability(left, right)
        self.assertGreater(p, .5)
        self.assertAlmostEqual(p, 1 - m.pair_probability(left, 1-right))
        self.assertAlmostEqual(p, m.pair_probability(1-left, 1-right))
        self.assertEqual(m.pair_probability(np.array([.5,.9]), np.array([.1,.5])), .5)

    def test_message_direction(self):
        msg = np.array([[.1, 1., -.2]])
        weights = np.zeros(2)
        for path in product(range(2), repeat=3):
            changes = int(path[0]!=path[1]) + int(path[1]!=path[2])
            w = .5*m.switch(1)**changes*(1-m.switch(1))**(2-changes)
            weights[path[-1]] += w*np.exp(msg[0, np.array(path)==0].sum())
        self.assertAlmostEqual(m.local_copy(msg)[0], m.norm(weights)[0])

    def test_synthetic_input_and_empty_flanks(self):
        rng = np.random.default_rng(42)
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for size in [0, 80]:
                bp = np.arange(size)
                file = folder/'CHB1.npz'
                np.savez(file, bp=bp, cm=bp*.5, tv=np.ones(size), ac=np.full(size, 40),
                         hap=rng.integers(2, size=(size,12,2)))
                pins = {file.name: dict(bytes=file.stat().st_size, sha256=sha(file.read_bytes()))}
                trials = list(run.phased(folder, pins, 0, 1, 22, (bp, bp, bp),
                                         np.zeros((6,20), 'uint8'), list(range(6))))
                self.assertEqual(len(trials), 9*run.REPLICATES)
                if size == 0:
                    self.assertTrue(all(float(r['probability']) == .5 for r in trials))

    def test_coverage_and_input_failure(self):
        with self.assertRaises(ValueError):
            checked(b'e', dict(bytes=1, sha256=sha(b'x')))
        c = [dict(order=[0,1,2], family=0, cohort='example', component=0)]
        cm = np.arange(57)
        rows = list(run.historical(c, list(range(3,14)), 1, (cm, cm, cm),
                                  np.full((14,15),255,dtype='uint8')))
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(r['joint']=='.' and r['left']==0 for r in rows))

    def test_historical_hidden_draw_only_changes_loss(self):
        # Ten reference rows of opposite homozygotes in equal numbers.
        n = 29 * 10
        cm = np.arange(n)/10
        packed = np.zeros((13, (n+3)//4), dtype=np.uint8)
        packed[8:] = 170
        cases = [dict(order=[0,1,2], family=0, cohort='test', component=0)]
        def score():
            return list(run.historical(cases, list(range(3,13)), 1,
                                       (cm, cm, np.arange(n)), packed))[0]
        row = score()
        packed[0,50:70] = 170
        other = score()
        self.assertEqual(row['right'], 80)
        self.assertEqual(row['left'], 80)
        self.assertGreater(float(other['joint']), float(row['joint']))
        # At block zero, with an omitted sibling and a fixed prior, compare with a direct ratio.
        prior = m.norm(np.arange(1.,17.))
        p = np.array([.38])
        pred = m.predict(prior, np.array([[0,2]]), p, np.array([0]))
        self.assertAlmostEqual(pred[0,0], (m.likelihood(np.array([[1,0,2]]), p)[0] @ prior) /
                               (m.likelihood(np.array([[2,0,2]]), p)[0] @ prior))

    def test_secondary_gate_requires_continuity(self):
        row = dict(width=16, witnesses=4, pairing='all', called=90, wrong=9, trials=200)
        trial = dict(gain=.2, low=.01)
        hist = [dict(trial, scope=s, comparator=meth, trios=30, components=20)
                for s in ('all','outside') for meth in m.METHODS[1:]]
        self.assertEqual([r['result'] for r in decide([row], [trial,trial], 0, hist)], ['pass']*3)
        next(r for r in hist if r['comparator']=='reset')['low'] = -.01
        self.assertEqual([r['result'] for r in decide([row], [trial,trial], 1, hist)], ['short']*3)
        self.assertEqual(decide([row], [trial,trial], 0, [])[-1]['result'], 'unresolved')
        self.assertEqual(float(contrast(np.array([.2,.2]), np.array([.4,.4]), [0,1], 0)['low']), .5)
