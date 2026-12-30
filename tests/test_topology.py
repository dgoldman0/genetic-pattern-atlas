"""Small complexes with known homology and blinded member replacements."""
from itertools import combinations, permutations
from random import Random
import unittest

from pattern_atlas.models import topology as top
from pattern_atlas.research import topology as study


def close(*sets):
    return frozenset(face for s in sets for i in range(1,5) for face in combinations(sorted(s), i))


class ComplexTests(unittest.TestCase):
    def test_shell_and_filling(self):
        ring = close("ab", "bc", "ac")
        shell = close("abc", "abd", "acd", "bcd")
        filled = close("abcd", "e")
        self.assertEqual(top.betti(ring), [1,1,0])
        self.assertEqual(top.betti(shell), [1,0,1])
        self.assertEqual(top.betti(filled), [2,0,0])
        cap = close("abd", "acd", "bcd")
        self.assertEqual(top.skeleton(cap)["hollow_triangles"], 1)
        self.assertEqual(top.betti(cap), [1,0,0])
        self.assertEqual(top.through(ring,cap), [0,0])
        self.assertEqual(top.through(shell,shell), [0,1])
        self.assertEqual(top.through(shell,filled), [0,0])
        self.assertRaises(ValueError, top.through, ring, shell, cap)

    def test_equal_counts_distinct_holes(self):
        a = close("ab","bc","ac","def")
        b = close("abc","de","ef","df")
        self.assertEqual(top.betti(a), top.betti(b))
        self.assertEqual(top.through(a,b), [0,0])
        self.assertEqual(top.through(a,a), [1,0])
        self.assertEqual(top.through(a,a,close("ab","ac")), [0,0])

    def test_unknown_faces_preserve_negative_evidence(self):
        f = close("ab","ac","bc","cd")
        self.assertEqual(top.betti(top.possible_fill(f,{tuple("abc")})), [1,0,0])
        self.assertEqual(top.possible_fill(f,{tuple("acd")}), f)
        self.assertEqual(top.possible_fill(f,{tuple("acd"),tuple("ad")}), f | close("acd"))

    def test_separate_branches(self):
        f = close("ab","ac","ad","de","fg","hi","ij","jh")
        self.assertEqual(top.skeleton(f), dict(components=[5,3,2], cuts=2, branches=1,
                                               bridges=5, hollow_triangles=1))

    def test_face_thresholds(self):
        counts = top.common_counts(dict(a="xyzp", b="xyqw", c="xzpqw"))
        self.assertEqual(counts["a","b","c"], 1)
        self.assertEqual(top.betti(top.complex_at(counts,2)), [1,1,0])
        self.assertIn((1,2,2,1), top.bars(counts))
        with self.assertRaises(ValueError):
            top.bars({(0,):1, (1,):2, (0,1):2})

    def test_random_filtrations_and_spans(self):
        rng = Random(108)
        for _ in range(32):
            x = {i:set(rng.sample(range(10),rng.randrange(11))) for i in range(9)}
            counts = top.common_counts(x)
            intervals = top.bars(counts)
            for k in range(1,10):
                f = top.complex_at(counts,k)
                b = top.betti(f)
                self.assertEqual(top.at_level(intervals,k),b)
                self.assertEqual(top.through(f,f), b[1:])
                previous = top.complex_at(counts,k+1)
                self.assertEqual(top.through(f,previous),
                                 [sum(n for i,first,last,n in intervals if i==d and first>k>=last)
                                  for d in (1,2)])

    def test_equal_graph_different_topology(self):
        hollow = close("ab","bc","ac","cd")
        solid = close("abc","cd")
        def signature(f):
            return top.quartets(f,[tuple("abcd")])[tuple("abcd")]
        self.assertNotEqual(signature(hollow),signature(solid))
        for p in permutations("abcd"):
            self.assertEqual(signature(close(p[:3],p[2:])),signature(solid))


class ShapeTests(unittest.TestCase):
    @staticmethod
    def example(t):
        q = tuple(range(t, t+4))
        return study.forms(tuple("abcdefgh"), range(1,9), [q], close(q[:2],q[1:3],q[2:]))

    def test_disjoint_and_shared(self):
        a,b = self.example(0),self.example(4)
        self.assertEqual(study.opportunities(a,b), ([1,0,0,0,0],[1,0,0,0,0]))
        self.assertEqual(study.opportunities(a,self.example(1)), ([0,0,0,1,0],[0,0,0,1,0]))
        step = study.compare([a],[b])
        self.assertEqual(len(step["disjoint"]),1)
        self.assertFalse(step["same"])
        partial = study.compare([a],[self.example(3)])
        self.assertFalse(partial["eligible"])
        self.assertFalse(partial["disjoint"])
        same = study.compare([a,a],[a,a])
        self.assertEqual(sum(same["changes"].values()),1)
        actual = study.trajectory([[x] for x in (a,b,a,b,a)], detail=True)
        self.assertEqual(actual["disjoint"],4)
        self.assertEqual(study.decision(actual, [actual]*99)["status"],"criteria_not_met")
        actual["eligible"] = 0
        self.assertEqual(study.decision(actual, [actual]*99)["status"], "unsupported")
        self.assertRaises(ValueError,study.decision,actual,[])

    def test_different_definitions(self):
        a,b = self.example(0),self.example(4)
        c = study.forms(tuple("pqrs"),range(5,9), [top.FOUR],close((0,1),(1,2),(2,3)))
        self.assertEqual(len(study.compare([a,c],[b,c])["different"]),1)
        self.assertEqual(study.compare([a],[b])["different"],[])


if __name__ == "__main__":
    unittest.main()
