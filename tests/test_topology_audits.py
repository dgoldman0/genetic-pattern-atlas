"""Rehearse overlap and ascertainment controls without an external archive."""
from collections import Counter
from importlib.util import find_spec
from itertools import combinations
import unittest

from audits import topology_collection as coll
from pattern_atlas.models import topology


class CollectionTests(unittest.TestCase):
    def test_replaced_witnesses(self):
        old = {"A":set("ab"), "B":set("bc"), "C":set("ca")}
        new = {"A":set("de"), "B":set("ef"), "C":set("fd")}
        result = coll.span(old,new,True)
        self.assertEqual(result["totals"]["through"], [1,0])
        self.assertEqual(result["totals"]["fixed"], [0,0])
        self.assertEqual(coll.span(old,old,False)["fixed"], [1,0])
        del new["A"]
        self.assertEqual(coll.span(old,new,False)["left"], [0,0])

    def test_slot_and_activity_permutations(self):
        entries = [dict(id=str(i),members=s,periods=[
            dict(active=[0,1],state=t) for t in ("strong","absent","weak","unpowered","strong")])
            for i,s in enumerate(("abc","abf","dec"))]
        meta = {m:dict(tier="lc",chrom=i%3) for i,m in enumerate("abcdef")}
        out,moved = coll.exchange_slots(entries,meta,coll.Random(11))
        self.assertEqual(Counter(x for s in out.values() for x in s),Counter("abcabfdec"))
        self.assertTrue(all(len(s)==3 for s in out.values()))
        self.assertGreater(moved,0)
        frames,_ = coll.active_sets(entries,meta,coll.Random(2))
        self.assertEqual(frames[0],frames[4])
        self.assertFalse(frames[1] or frames[3])
        self.assertEqual([x[0] for x in frames[2].values()],["weak"]*3)


@unittest.skipUnless(all(find_spec(m) for m in ("numpy","scipy","adaptive_kinship","genetic_kinship",
                                                "genetic_network")), "requires compute extra")
class WitnessTests(unittest.TestCase):
    def test_joint_measurement(self):
        import numpy as np
        from audits import topology_families as family
        flags = np.array([[1,1,0],[0,1,1],[1,0,1]],dtype=bool)
        ring = family.support(family.columns(flags), range(3), 1)
        self.assertEqual(topology.betti(ring),[1,1,0])
        self.assertEqual(len(family.support(family.columns(flags),range(3),2)),3)
        measured = [family.columns(np.ones((n,3),dtype=bool)) for n in (79,80)]
        self.assertFalse(family.observable(measured,range(3)))
        self.assertEqual(len(family.observable(measured[1:]*2,range(3))),7)

    def test_scramble_measured_only(self):
        import numpy as np
        from audits import topology_families as family
        mask = np.ones((32,5),bool)
        mask[2::3,1:4] = False
        flags = mask & (np.arange(32)[:,None]%3 == 0)
        strata = np.arange(32)//8
        blocks,_ = family.exchanges(mask, flags, strata)
        draw = family.shuffled(flags,blocks,np.random.default_rng(9))
        self.assertFalse((draw & ~mask).any())
        self.assertTrue((draw != flags).any())
        for i in range(4):
            np.testing.assert_array_equal(draw[strata==i].sum(0),flags[strata==i].sum(0))
        eras = np.arange(32)%5
        rows = family.balanced(np.arange(32),eras,strata,np.zeros(32),912)
        self.assertEqual(Counter(eras[rows]),Counter({i:4 for i in range(5)}))

    def test_shape_recovery_from_independent_roles(self):
        import numpy as np
        from audits import topology_families as family
        visible = {f for n in range(1,5) for f in combinations(range(8),n)}
        setup = [("demo",tuple("abcdefgh"),list(range(8)),range(8))]
        periods = []
        for t in range(5):
            hits = np.zeros((100,8),bool)
            base = 4*(t%2)
            for j in range(3):
                hits[j,base+j:base+j+2] = True
            periods.append(([(hits,[]),(hits[::-1],[])],[visible]))
        key = ("test","split")
        family.STATE[key] = (setup,periods)
        try:
            actual = family.trial((*key,0))
            self.assertEqual(actual["disjoint"],4)
            self.assertEqual(actual["same"],0)
            self.assertEqual(actual["connected"],5)
            check, detail = family.repeat_for_support((*key,0))
            self.assertEqual(actual, check)
            self.assertEqual(detail["offered"], [4,0,0,0,0])
            self.assertEqual(detail["repeated"], detail["offered"])
            self.assertEqual(detail["through"], [[0,0]]*4)
        finally:
            del family.STATE[key]
