import itertools
import unittest
from unittest.mock import patch
import numpy as np

from inference import (CROSS, LOCAL, calibrate, methods, ranking, repeat, scenarios)
from measure import DATA, historical, local, observed
from select_routes import allocate, windows
from results import assignment, paired


def score(values):
    array = np.zeros((1,len(values),4))
    array[0,:,0] = values
    array[0,:,3] = 1
    coef = [dict(intercept=0,slope=1)]*3
    return {k:s[0] for k,s,ok in methods(array,coef)}


class MultiLocus(unittest.TestCase):
    def test_grid(self):
        iv = dict(chrom=3,start_cm='4.01',end_cm='20.00')
        self.assertEqual(windows(iv),[(3,8),(3,12)])
        self.assertEqual(windows(dict(iv,end_cm='11')),[])

    def test_disjoint_loci(self):
        a = {i:(0,('u','v')) for i in range(1,6)}
        b = {i:(0,('w','x')) for i in range(5,9)}
        a[5] = (0,('u','v','z'))
        n, paths = allocate([a,b])
        self.assertEqual(n,16)
        self.assertEqual(len(set(c for path in paths for c,_,_ in path)),8)
        self.assertIsNone(allocate([a,a]))

    def test_neutral(self):
        self.assertAlmostEqual(repeat(np.zeros(4)),0.)
        self.assertTrue(np.isfinite(repeat(np.full(4,8.))))

    def test_ratio(self):
        l = [2,3,5,7]
        alt = sum(np.prod(subset) for k in [2,3,4] for subset in itertools.combinations(l,k))/11
        self.assertAlmostEqual(np.exp(repeat(np.log(l))),alt/(.8+.05*sum(l)))

    def test_permutation(self):
        x = np.log([.1,.6,2,20])
        for values in itertools.permutations(x):
            self.assertAlmostEqual(repeat(x),repeat(np.array(values)))

    def test_identical_amount(self):
        a = score([4]*4+[0]*4)
        b = score([4,4,0,0]*2)
        np.testing.assert_allclose(a['flat'],b['flat'])
        self.assertGreater(min(b['two']), min(a['two']))
        np.testing.assert_allclose(a['cross'],b['two'])
        self.assertEqual(sorted(CROSS),list(range(8)))

    def test_unobserved(self):
        data = np.ones((2,4,4))
        data[0,:3,3] = 0
        coef = [dict(intercept=-1,slope=2)]*len(LOCAL)
        for name,s,ok in methods(data,coef):
            self.assertFalse(ok[0,0])
            self.assertTrue(ok[1,0])
            if name=='two':
                self.assertAlmostEqual(s[0,0], repeat(np.array([0.,0.,0.,1.])))

    def test_dosages(self):
        x = np.array([0,1,0,1])
        obs = observed(x,1-x,[1,1,0,1],[0,0,0,1],[1,1,1,0])
        np.testing.assert_array_equal(obs,[0,2,2,3])

    def test_empty_map_window_keeps_all_candidates(self):
        case = dict(loci=[(8,20,[1,2])], targets=[3], search=[4,5], hidden=[6], cohort='c')
        plan = dict(cases=[case], refs={'c':[7]})
        with patch.dict(DATA, plan=plan, tv={8:(np.array([19.,28.]),np.arange(2))}, clear=True):
            records = historical(0)
        self.assertEqual([r['row'] for r in records], [0,1,2])
        for r in records:
            self.assertEqual((r['supported'],r['markers'],r['draws']), (0,0,0))

    def test_local(self):
        rng = np.random.default_rng(888)
        c = 2*rng.integers(2,size=(4,80))
        t = 2*rng.integers(2,size=(3,80))
        t[2,9:]=3
        params = (np.arange(80)//10,np.full(80,.3),np.full(80,.005),np.zeros(80,bool))
        counts,s,ok = local(c,t,*params)
        self.assertEqual(list(ok),[True,True,False])
        self.assertEqual(counts[-1],9)
        np.testing.assert_allclose(s,local(c[::-1],t,*params)[1],atol=1e-10)
        np.testing.assert_allclose(s[:,:1],local(c,t[:1],*params)[1],atol=1e-10)
        c[1:] = 1
        self.assertFalse(local(c,t,*params)[2].any())

    def test_calibration(self):
        train = np.ones((2,8,4))
        train[0,:,:3]=-1
        for r in calibrate([('fit',train)]):
            self.assertGreater(float(r['slope']),0)
            self.assertAlmostEqual(float(r['intercept']),0)
        train[0,1,3]=0
        with self.assertRaises(ValueError):
            calibrate([('fit',train)])

    def test_scenarios(self):
        data = np.broadcast_to(np.arange(3)[:,None,None],(3,8,4))
        runs = dict(scenarios(data))
        self.assertEqual(runs['balanced'][:,0].tolist(), [1,1,0,0,1,1,0,0])
        self.assertEqual(runs['left'][:,0].tolist(), [1]*4+[0]*4)
        self.assertEqual(runs['extra'][:,0].sum(),5)
        self.assertTrue((runs['partial']==2).all())

    def test_credit(self):
        s = np.array([1,1]+[0]*19)
        valid = np.ones(21,bool)
        self.assertEqual(ranking(s,valid,0,slice(1,None)),(1,0,.75,1))
        valid[9:] = False
        self.assertEqual(ranking(s,valid,0,slice(1,None))[0],0)

    def test_match(self):
        s = np.array([[3,1],[5,4]])
        ok = np.ones_like(s,bool)
        self.assertEqual(assignment(s,ok,2)['correct'],1)
        self.assertEqual(assignment(s[::-1],ok,2)['reversed'],1)
        self.assertEqual(assignment(s,ok,2)['both'],1)
        ok[1,0]=False
        self.assertEqual(assignment(s,ok)['unsupported'],1)
        self.assertEqual(paired([1,1],[0,0]),('.','.'))
        self.assertEqual(paired([1,1],[0,1]),('1.00000000','1.00000000'))
