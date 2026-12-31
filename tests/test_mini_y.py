"""Offline checks for the result and for independent sampling units."""
import unittest

from audits.verify_mini_y import compact, concentration


class MiniYTests(unittest.TestCase):
    def test_compact(self):
        summary, support = compact()
        self.assertEqual(summary["decision"], "did_not_beat_controls")
        self.assertEqual(summary["census"]["original"]["states"], 123)
        self.assertEqual(summary["arms"][summary["primary"]]["result"]["pairs"], 48)
        self.assertEqual(support["histograms"]["qualified_split"]["1"], 219)

    def test_distinct_chromosomes_contributors_and_periods(self):
        panel = dict(chrom=[1, 1, 4, 5], observations=[
            [1, 1, 0, [0, 1, 2, 3]],
            [0, 2, 1, [0, 1, 2, 3]],
            [0, 1, 2, [0, 2, 3]],
            [0, 3, 0, [1, 2, 3]],
        ])
        self.assertEqual(concentration(panel, False), dict(
            triples=2, witnesses=3, sites=3, largest=2, site=2, without_leader=2, multiple=2))
        self.assertEqual(concentration(panel, True), dict(
            triples=2, witnesses=1, sites=1, largest=2, site=2, without_leader=0, multiple=0))
