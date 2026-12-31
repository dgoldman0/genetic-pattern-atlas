"""Small exact checks for conditional chromosome exchanges."""
from collections import Counter
from itertools import combinations, product
import unittest

from pattern_atlas.models import formation

try:
    import numpy as np
except ImportError:
    np = None


def exhaustive(pair, chrom, profile):
    """Directly filter all original fair swaps, including identical chromosomes."""
    def counts(row):
        return sorted(Counter(chrom[j] for j in row).values())

    out = Counter()
    for flags in product((0, 1), repeat=max(chrom)+1):
        rows = [[], []]
        for side, row in enumerate(pair):
            for j in row:
                rows[side ^ flags[chrom[j]]].append(j)
        if list(map(len, rows)) != list(map(len, pair)):
            continue
        if profile and list(map(counts, rows)) != list(map(counts, pair)):
            continue
        out[tuple(tuple(sorted(row)) for row in rows)] += 1
    return out


class FormationTests(unittest.TestCase):
    def test_whole_chromosomes_and_margins(self):
        chrom = (0, 0, 1, 2, 3, 3, 4, 5, 5)
        pair = (0, 1, 2, 6, 7), (2, 3, 4, 6, 8)
        for profile in (False, True):
            all_swaps = exhaustive(pair, chrom, profile)
            ways = list(formation.allocations(*pair, chrom, profile=profile))
            self.assertEqual(ways[0], pair)
            self.assertEqual(len(ways), len(all_swaps))
            self.assertEqual(Counter({w: 4 for w in ways}), all_swaps)
            for a, b in ways:
                self.assertEqual(Counter(a+b), Counter(pair[0]+pair[1]))
                self.assertEqual(tuple(map(len, (a, b))), tuple(map(len, pair)))
                self.assertEqual(0 in a, 1 in a)

    def test_profile_preserves_opportunities(self):
        chrom = (0, 0, 1, 2, 3, 4)
        pair = (0, 1, 2, 3), (4, 5)
        sizes = []
        for profile in (False, True):
            ways = formation.allocations(*pair, chrom, profile=profile)
            sizes.append({len(formation.triples(a, chrom)) for a, _ in ways})
        self.assertEqual(sizes, [{2, 4}, {2}])

    def test_exact_expectation_and_planted_overlaps(self):
        chrom = (0, 1, 2, 3, 3) * 6
        x = [((i, i+1, i+2), (i+3,)) for i in range(0, 30, 5)]
        y = [(left, (r+1,)) for left, (r,) in x]
        # Each side retains the one possible shared triple in one of four ways.
        a, b = (exhaustive(pair, chrom, False) for pair in (x[0], y[0]))
        self.assertEqual(sum(p[0] == q[0] for p, q in product(a, b)), 1)
        self.assertEqual(len(a) * len(b), 16)
        for profile in (False, True):
            support, observed, controls = formation.compare(
                x, y, chrom, profile=profile, draws=999, seed=20)
            self.assertEqual((6, 6, 6, 5, 6, 0), observed)
            self.assertEqual(support["expected"], 6/16)
            self.assertEqual(support["forced"], 0)
            self.assertEqual(support["possible"], 6)
            self.assertEqual(support["evaluation_mutable"], 6)
            self.assertEqual(support["discovery_changing_pairs"], 6)
            self.assertLess(max(c[0] for c in controls), 6)
            self.assertAlmostEqual(sum(c[0] for c in controls)/len(controls), 6/16, delta=.06)

    def test_unmatched_rich_representative_is_not_evidence_of_enrichment(self):
        chrom = tuple(range(8))
        rich = (chrom, ())
        support, observed, controls = formation.compare(
            [rich], [rich], chrom, profile=False, draws=99, seed=11)
        self.assertEqual(len(list(combinations(chrom, 3))), 56)
        self.assertEqual(observed, (56, 56, 56, 0, 1, 0))
        self.assertEqual(support["forced"], 56)
        self.assertEqual(support["expected"], 56)
        self.assertEqual(set(controls), {observed})

    def test_row_switch_can_preserve_sample_membership(self):
        pair = ((0, 1, 2), (0, 1, 3))
        chrom = (1, 2, 3, 3)
        support, actual, controls = formation.compare(
            [pair, pair], [pair, pair], chrom, profile=True, draws=9, seed=22)
        self.assertEqual(actual, (2, 2, 2, 2, 4, 2))
        self.assertEqual(support["evaluation_changing_pairs"], 0)
        self.assertEqual(support["forced"], 2)
        self.assertEqual(set(controls), {actual})

    def test_invalid_state(self):
        for bad in [(0, 0), (9,), (-1,)]:
            with self.assertRaises(ValueError):
                list(formation.allocations(bad, (), (0, 1), profile=False))

    def test_removal_checks_both_samples_and_only_counts_sole_support(self):
        a, b = ((0, 1, 2), ()), ((1, 2, 3), ())
        x = [((0, 1, 2, 3), ()), a]
        y = [a, b, b]
        for lhs, rhs, n in ((x, y, 3), (y, x, 2)):
            _, actual, _ = formation.compare(lhs, rhs, (1, 2, 3, 4),
                                             profile=False, draws=1, seed=1)
            self.assertEqual(actual, (2, 2, 2, 1, n, 0))


@unittest.skipIf(np is None, "numerical extra absent")
class FormationAuditTests(unittest.TestCase):
    def test_sparse_rows_and_independence(self):
        from audits.mini_y_formation import expand
        table = dict(observations=[[0, 10, 0, [1]], [1, 9, 1, [2]], [0, 11, 2, [2, 3, 4]]])
        sizes = dict(n=3, pairs=1, unmatched=1)
        self.assertEqual(expand(table, "evaluation", [[-1, 2]], sizes),
                         [((), (2, 3, 4)), ((1,), ())])
        for pair in ([0, 0], [0, 1], [-1, -1]):
            with self.assertRaises(ValueError):
                expand(table, "evaluation", [pair], sizes)

    def test_count_ties_and_unavailable_contrasts(self):
        from audits.mini_y_formation import decision, distribution
        self.assertEqual(decision(distribution(1, [1]*19)), "uninformative")
        self.assertEqual(decision(distribution(2, [0]*18+[1])), "excess_at_fixed_counts")
        self.assertEqual(decision(distribution(2, [0]*18+[2])), "no_detectable_excess")
