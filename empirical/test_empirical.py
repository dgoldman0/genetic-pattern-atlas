"""Analytical and synthetic controls. No historical alleles."""
import unittest
import numpy as np

from records_io import bind
from catalog import Matrix, calls, observed, direct
from scan import association, confirm, gain, permute, select, strata
from decide_search import decisions, pvalue


class Empirical(unittest.TestCase):
    def setUp(self):
        x = np.repeat(np.eye(4),40,axis=1)
        self.order = np.arange(160)
        self.y = np.ascontiguousarray(np.concatenate([np.arange(40)<n for n in (32,8,8,32)]),float)
        self.m = Matrix([(1,8)],[(2,0),(2,8),(4,0)],x[None,:,:],
                        np.column_stack((self.y,1-self.y,1-self.y)))

    def test_bound_inputs(self):
        bind()

    def test_observation(self):
        np.testing.assert_array_equal(calls(np.arange(4)),[0,-1,1,-1])
        x = observed(np.array([[0,1,1],[1,1,1],[-1,1,0],[1,-1,1]]),[1,1,0])
        np.testing.assert_array_equal(x.sum(0),[1,1,0,0])
        np.testing.assert_array_equal(x.argmax(0)[:2],[1,3])
        y = observed(np.array([[1,1],[0,1],[0,-1]]),[0,1])
        np.testing.assert_equal(y,[1.,0.,np.nan])

    def test_reference_selection(self):
        a = np.array([[0,1,1]]*30+[[1,1,0]]*30+[[0,0,0]]*10)
        result = direct(np.array([1,3,5]),0,a,np.arange(70)//10,True)
        self.assertEqual(result[0],[0,1,2])
        self.assertIsNone(direct(np.array([1,3,5]),0,np.full_like(a,-1),np.arange(70)//10,True))

    def test_two_partners_and_reversal(self):
        rows,info = select(self.m,self.order,'observed')
        self.assertEqual(info['supported'],3)
        self.assertEqual([p['y'] for p in rows],[2,4])
        self.assertEqual([p['group'] for p in rows],[9,6])
        result = confirm(self.m,self.order,rows)
        for r in result:
            self.assertTrue(float(r['joint'])>0 and float(r['baseline'])>0)
            self.assertEqual(r['fresh'],r['group'])
            self.assertAlmostEqual(float(r['test']),.6)
        self.m.y = 1-self.m.y
        reversed_rows = confirm(self.m,self.order,rows)
        self.assertTrue(all(float(r['joint'])==0 for r in reversed_rows))
        self.assertTrue(all(float(r['baseline'])<0 for r in reversed_rows))

    def test_all_groups(self):
        for i in range(1,15):
            counts = np.array([[32 if i & b else 8 for b in (8,4,2,1)]])
            result = association(counts,np.full_like(counts,40))
            self.assertEqual(int(result[0][0]),i)

    def test_loss_and_abstention(self):
        a = np.array([32,32,8,8])
        n = np.full(4,40)
        self.assertEqual(gain(a,n,a,n,12)[1],0.)
        proposals,_ = select(self.m,self.order,'observed')
        self.m.y[:] = np.nan
        self.assertEqual(select(self.m,self.order,'observed')[0],[])
        self.assertFalse(any(r['valid'] for r in confirm(self.m,self.order,proposals)))
        empty = Matrix([],[],np.empty((0,4,160)),np.empty((160,0)))
        self.assertEqual(select(empty,self.order,'template')[1]['supported'],0)

    def test_controls(self):
        rng = np.random.default_rng(43)
        meta = np.column_stack([self.order//8,self.order//48,self.order%2,
                                np.zeros(160),np.ones(160)])
        group = strata(meta,'local')
        order = permute(rng,group)
        np.testing.assert_array_equal(meta[order],meta)
        np.testing.assert_array_equal(np.sort(order),self.order)
        self.assertTrue((order!=self.order).any())
        self.assertEqual(pvalue(2,[2.]*199),1.)
        self.assertEqual(pvalue(3,[2.]*199),.005)

    def test_matched_challenge(self):
        rows,_ = select(self.m,self.order,'observed')
        r = confirm(self.m,self.order,rows)
        nulls = [dict(control=c,joint=0 if c=='technical' else 90,nonadditive=0)
                 for c in ('technical','local') for _ in range(199)]
        for a in decisions(dict(results=r,nulls=nulls)):
            self.assertEqual(a['technical_probability'],'0.005')
            self.assertEqual(a['local_probability'],'1.000')
            self.assertTrue(a['broad'])
            self.assertFalse(a['local'] or a['higher'])


if __name__=='__main__':
    unittest.main()
