"""Tests on constructed calls only, independent of the scored donor panels."""
import unittest

import numpy as np

from settings import BUDGET, N, bind, roster, WORLDS
from generate import designs, assignment, reference
from layout import hidden,locations
from search import Search, project_group, replicate, shape
from measure import trial
from results import difference


class Guidance(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(34567)
        self.layout = locations(self.rng,{c:(0,64) for c in range(1,23)})
        self.local,self.ys = hidden(self.rng,self.layout)
        self.members = {k:v[...,None].astype(float) for k,v in self.local.items()}
        self.x,self.y = self.layout.core,self.layout.remote
        self.members[self.y] = self.ys['positive'][None,:,None].astype(float)

    def test_dependencies(self):
        bind()

    def test_each_group(self):
        for g in range(1,15):
            obs = assignment(self.rng,self.local,self.x,g)
            self.members[self.y] = obs[None,:,None].astype(float)
            _,_,items = Search(self.members,self.x,self.y).nominate()
            r, = items
            self.assertEqual(r.group,g)
            self.assertAlmostEqual(r.score,.6 if shape(g)!='exception' else .6*np.sqrt(.75))
            self.assertEqual(replicate(r,self.members)[0],r.score)

    def test_orientations(self):
        self.assertEqual(project_group(9,True,False),6)
        self.assertEqual(project_group(1,True,True),8)
        for g in range(1,15):
            self.assertEqual(project_group(project_group(g,True,False),True,False),g)

    def test_discovery_is_frozen(self):
        graph = Search(self.members)
        items = graph.nominate(core=self.x,remote=self.y)[2]
        item, = items
        self.members[self.y] = self.ys['negative'][None,:,None].astype(float)
        self.assertAlmostEqual(replicate(item,self.members)[0],-.6)
        self.assertEqual(graph.nominate(core=self.x,remote=self.y)[2],items)
        reverse = Search(self.members,self.x,self.y)
        self.assertEqual(reverse.nominate()[2][0].group,6)
        self.assertLess(reverse.nominate(rule='claim')[2][0].score,0)

    def test_budget_and_clues(self):
        graph = Search(self.members)
        q = graph.nominate(core=self.x)
        self.assertEqual(len(q[2]),BUDGET)
        self.assertTrue(all(r.branch.core[:2]==self.x for r in q[2]))
        self.assertTrue(all(r.remote[:2]==self.y for r in graph.nominate(remote=self.y)[2]))
        last = graph.keys[-1][:2]
        if last[0]==self.x[0]:
            last = graph.keys[0][:2]
        new = graph.nominate(core=self.x,preference=last)[2]
        self.assertEqual(len(new),BUDGET)
        self.assertEqual(new[0].remote[:2],last)
        self.assertTrue(all(r.remote[0]!=self.y[0] and r.branch==new[0].branch
                            for r in graph.nominate(branch=new[0].branch,exclude=self.y[0])[2]))

    def test_unobserved(self):
        self.members[self.y][:] = np.nan
        self.assertEqual(Search(self.members,self.x,self.y).nominate(),(1,0,[]))
        self.assertEqual(Search({}).nominate(),(0,0,[]))
        a = np.full((48,32),-1)
        fit,fresh = reference(a,a,np.ones((1,32)),np.full(32,.5))
        self.assertTrue(np.isnan(fit.membership).all() and np.isnan(fresh).all())
        self.assertIsNone(reference(a,a,None,np.full(23,.5)))

    def test_balanced_selection(self):
        for w,m in [('axis',4),('exception',8),('extra',8)]:
            choices = [designs(self.rng,self.layout,4,i).groups[w] for i in range(N)]
            self.assertEqual(len(set(choices)),m)
            self.assertEqual({choices.count(k) for k in choices},{N//m})

    def test_paired_blocks(self):
        a = np.ones(4*N*2,dtype=bool)
        a[::2] = False
        d = difference(a,~a)
        self.assertEqual(d['low'],d['high'])
        self.assertEqual(d['wins'],d['losses'])

    def test_end_to_end(self):
        n = 480
        arrays = {c:(np.arange(n)/8,self.rng.integers(2,size=(n,54,2),dtype=np.int8),
                     np.full(n,.5),np.arange(n)) for c in range(1,6)}
        source = dict(masks=[np.arange(110),np.arange(110,220)],ranges={c:(0,60) for c in arrays},
                      packed=np.zeros((220,n//4),np.uint8))
        batches = list(trial('JPT',0,arrays,source))
        self.assertEqual(len(batches),2*sum(len(roster(w)) for w in WORLDS))
        cases = {(q['world'],q['arm']):(q,rows) for q,rows in batches if q['mode']=='phased'}
        for w in ('positive','negative','axis','exception'):
            for h in ('sites','pieces'):
                q,rows = cases[w,h]
                r, = rows
                self.assertEqual(q['truth'],r['aligned'])
                self.assertEqual(float(r['f1']),1.)
            self.assertFalse(any(r['aligned'] for r in cases[w,'decoy'][1]))
        self.assertEqual(cases['negative','claim'][1][0]['aligned'],9)
        q,rows = cases['extra','extend_branch']
        r, = [r for r in rows if r['aligned']]
        self.assertEqual(r['aligned'],q['truth'])
        self.assertTrue(all(r['other']!=q['y_c'] for r in rows))


if __name__=='__main__':
    unittest.main()
