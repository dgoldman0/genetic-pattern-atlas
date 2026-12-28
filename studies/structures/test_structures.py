"""Synthetic unit checks. No study genomes or fitted cutoffs."""
import unittest

import numpy as np

from experiment import simulate, tile
from graph import confirm, discover
from layout import hidden, locations, phase_control, sample, swap_right
from material import draw_roles
from protocol import N, WIDTH, check_source
from results import cutoff
from vertices import learn, transfer


class TestStructures(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(119)
        self.layout = locations(self.rng,{i:(2,74) for i in range(1,23)})
        self.local,self.worlds = hidden(self.rng,self.layout)

    def test_bound_inputs(self):
        check_source()

    def test_all_pairs(self):
        matrix = []
        for name in ('positive','negative','balanced'):
            z = np.vstack([*self.local.values(),self.worlds[name]]).astype(int)
            self.assertEqual(z.shape,(132,48))
            matrix.append(z@z.T)
        for t in matrix[1:]:
            np.testing.assert_array_equal(t,matrix[0])

    def test_contrast(self):
        c,x = self.layout.core
        v = {(c,y):self.local[c,y][...,None].astype(float) for y in (x-WIDTH,x,x+WIDTH)}
        for name,value in zip(('positive','negative','balanced'),(.6,-.6,0)):
            v[self.layout.remote] = self.worlds[name][None,:,None].astype(float)
            short,stats = discover(v)
            self.assertEqual(stats['supported'],1)
            item, = short['joint']
            self.assertAlmostEqual(item.pair,0.)
            self.assertAlmostEqual(item.joint,value)
            self.assertAlmostEqual(confirm(item,v)[0],abs(value))
            if name=='positive':
                initial = item
            if name=='negative':
                self.assertLess(confirm(initial,v)[0],0.)
        v[self.layout.remote][:] = np.nan
        self.assertFalse(discover(v)[0]['joint'])
        self.assertFalse(confirm(initial,v)[1])

    def test_unobservable_phase(self):
        a = self.rng.integers(2,size=(12,2,100))
        choose = self.rng.random((12,100))<.5
        error = self.rng.random((12,100))<.005
        b = swap_right(a)
        self.assertTrue(phase_control(a,b))
        np.testing.assert_array_equal(sample(a,choose,error),sample(b,~choose,error))

    def test_separate_masks(self):
        donors,backgrounds,masks = draw_roles(self.rng,54,np.arange(100))
        self.assertEqual(len(set(np.r_[donors,backgrounds.ravel()])),54)
        self.assertEqual(len(set(masks.ravel())),96)

    def test_missing_and_held_out(self):
        p = np.full(40,.5)
        a = self.rng.integers(2,size=(30,2,40))
        a[:20,1] = 1
        b = a.copy()
        first = tile(a,b,p,30,None,None)
        b[...,30:] = 1-b[...,30:]
        second = tile(a,b,p,30,None,None)
        np.testing.assert_array_equal(first.fresh,second.fresh)
        self.assertNotEqual(first.losses,second.losses)
        self.assertIsNone(learn(a[:,:,:10],p[:10]))
        self.assertIsNone(learn(np.full((30,40),-1),p))
        x = np.repeat(np.arange(2),15)[:,None]*np.ones((1,40),int)
        fit = learn(x,p)
        self.assertIsNotNone(fit)
        self.assertTrue(np.isnan(transfer(fit,np.full_like(x,-1),p)).all())

    def test_cut(self):
        self.assertEqual(cutoff([-1]*(3*N)),.25)
        self.assertEqual(cutoff([i/100 for i in range(96)]),.93)

    def test_toy_search(self):
        # Artificial, fully callable, three chromosomes. Exercise the complete pipeline.
        size = 480
        arrays = {c:(np.arange(size)/8,self.rng.integers(2,size=(size,54,2),dtype=np.int8),
                     np.full(size,.5),np.arange(size)) for c in (1,2,3)}
        source = dict(masks=[np.arange(110),np.arange(110,220)],ranges={c:(0,60) for c in arrays},
                      packed=np.zeros((220,size//4),np.uint8))
        rows = list(simulate('JPT',99,arrays,source))
        self.assertEqual(len(rows),15)
        for i in (0,1):
            match = [r for r in rows[i][1] if r['method']=='joint' and int(r['aligned'])]
            self.assertEqual(len(match),1)
            self.assertAlmostEqual(float(match[0]['strength']),.6)
            self.assertEqual(float(match[0]['f1']),1)
        self.assertEqual(rows[4][0][0]['eligible'],0)
        for start in (5,10):
            for a,b in zip(rows[start],rows[start+4]):
                self.assertEqual([dict(r,world='') for r in a],[dict(r,world='') for r in b])


if __name__=='__main__':
    unittest.main()
