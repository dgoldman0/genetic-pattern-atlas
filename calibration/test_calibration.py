"""Synthetic checks for the atlas benchmark. Requires the pinned Discovery tools."""
from pathlib import Path
import os
import unittest

import numpy as np

import survey as s
import cutoffs as c
import transmission as t
from test_benchmark import synthetic


class Controls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tool = s.model.scanner(Path(os.environ["DISCOVERY_TOOLS"]))

    def views(self,n,rep):
        bp,blk,tv,count,hap = synthetic()
        data = bp[:n],blk[:n],tv[:n],(count[:n]+.5)/81,hap[:n],np.arange(n)
        masks = np.full((50,100),0b11001001,np.uint8)
        return list(s.observations(np.random.default_rng(22),data,masks,np.arange(50),5,
                                   rep,True,self.tool))

    def test_matched_masks_and_boundary(self):
        for rep in range(4):
            v = self.views(800,rep)
            self.assertEqual(len(v),16)
            for i in range(4):
                a,b = v[i][-1],v[i+12][-1]
                self.assertEqual(int((a.labels=="true").sum()),int(rep%2==0))
                for key in ("dip","sparse","shuffled","visible"):
                    np.testing.assert_array_equal(a.args[key],b.args[key])
                changed = (a.args["target"] != b.args["target"]).any(axis=1)
                self.assertTrue((a.labels[changed]=="partial").all())
                self.assertTrue((a.args["target"][:,~a.args["visible"]]==-1).all())
                want = np.tile([1,1,0,0,1,0,0,1],100)
                np.testing.assert_array_equal(a.args["sparse"][0]>=0,want)
                if i>0:
                    self.assertTrue(((a.args["dip"]>=0) | (v[i-1][-1].args["dip"]<0)).all())

    def test_empty_and_blinding(self):
        empty = s.outcome(self.views(0,0)[0][-1])
        self.assertTrue(all(empty[m+"_label"]=="abstain" for m in s.model.SEARCH))
        obj = self.views(800,0)[3][-1]
        before = s.outcome(obj)
        self.assertEqual(list(before),list(empty))
        for key in ("dip","sparse","shuffled","target"):
            obj.args[key][:,~obj.args["visible"]] = 0
        after = s.outcome(obj)
        for m in s.model.SEARCH:
            self.assertEqual(before[m+"_score"],after[m+"_score"])

    def test_ties_and_margin(self):
        def cuts(n,bad=0):
            return {rule:cut for rule,cut,*_ in c.choices(
                np.ones(n),np.arange(n)>=bad,np.arange(n)<bad)}
        self.assertEqual(cuts(39),dict(pilot=".",margin=".",rare="."))
        self.assertEqual(cuts(40),dict(pilot="1",margin=".",rare="."))
        self.assertEqual(cuts(52)["margin"],"1")
        self.assertEqual(cuts(100,4)["pilot"],".")
        self.assertEqual(cuts(460)["rare"],"1")
        self.assertEqual(cuts(460,1)["rare"],".")

    def test_hidden_parent_and_child(self):
        h = synthetic()[-1][:,:4].sum(axis=2,dtype=np.int8)
        q = np.full(len(h),.4)
        block = np.repeat(np.arange(8),100)
        held = (block % 4 == 1)
        def run():
            return t.predict(h,0,2,q,block,held,np.random.default_rng(71))
        before = run()
        h[:,1] = 2-h[:,1]
        h[held,2] = 2-h[held,2]
        after = run()
        for m in t.METHODS:
            np.testing.assert_array_equal(before[m],after[m])
        # A heterozygous call can arise from either homozygote via errors.
        same = 2*.02*.98
        different = .98**2 + .02**2
        numerator = .4**2 * same + .4*.6 * different
        denom = (.4**2+.6**2)*same + 2*.4*.6*different
        np.testing.assert_allclose(before["seed"][held & (h[:,0]==1)], numerator/denom)

    def test_three_generation_labels(self):
        g = np.tile([1,0,1,0,0,1],(16,1))
        def label():
            return t.lineage(g,0,2,np.arange(16)//2,np.ones(16,bool))["support"]
        self.assertEqual(label(),"supported")
        g[:,5] = 0
        self.assertEqual(label(),"opposite")
        g[:6,5] = 1
        self.assertEqual(label(),"mixed")
        g[:6,4] = 1
        self.assertEqual(label(),"sparse")
        g[-1,5] = 2
        self.assertEqual(label(),"conflict")


if __name__ == "__main__":
    unittest.main()
