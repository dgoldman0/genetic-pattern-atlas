"""Synthetic checks for discovery, placement and temporal inference."""
from __future__ import annotations

from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from audits.archaic_retention import Annotation, cohorts, gene_bin
from pattern_atlas.models.retention import later_links, match_triples, nominate, placements
from pattern_atlas.research.retention import holm, recurrence, retention, spatial


class RetentionTests(unittest.TestCase):
    def test_families_sites_and_period_boundaries(self):
        def sample(key, date, site, nation="Spain", review="none"):
            return SimpleNamespace(master_id=key, genetic_id=key, family=key, mean_ce=date, site_id=site,
                                   registry=dict(review=review), primary_panel="demo",
                                   country=lambda prefer_registry: nation)

        people = [sample("b", -1200, 1), sample("a", -10000, 2), sample("c", -1000, 3),
                  sample("d", 1, 2), sample("e", 0, 9), sample("f", 500, 10, "Kenya"),
                  sample("g", 10, 5, review="flagged"), sample("h", 100, 7)]
        components = {"a": "A", "b": "A", "h": "A"}
        with patch("audits.archaic_retention.related_components", return_value=components):
            split = cohorts(people, None)
        self.assertEqual({key: v.tolist() for key, v in split.items()},
                         {"early": [1], "late": [4], "african": [5]})

    def test_placements_exclude_discoveries_and_structural_masks(self):
        grid = np.arange(6_000_000, 15_000_000, 10_000)
        starts, target, x = placements(8, grid, grid/1e6, 6_400_000, 6_500_000,
                                       [(6_400_000, 6_500_000)])
        self.assertGreater(len(starts), 10)
        self.assertTrue(np.all((starts+100000 < 7000000) | (starts > 13000000)))
        self.assertTrue(np.all((starts+100000 < 6400000) | (starts > 6500000)))
        self.assertTrue(np.all(starts + 100000 <= grid[-1]))
        np.testing.assert_allclose(target, [0.1, 11, 51])
        self.assertTrue((abs(x-target) <= np.maximum(target*.25, [.05, 2, 5])).all())

    def test_nested_genes_and_translated_bases(self):
        a = Annotation({"outer": (5, 110), "inner": (20, 30)}, [(6, 10), (40, 45)])
        self.assertEqual(a.symbols(30, 30), ["inner", "outer"])
        self.assertEqual(a.symbols(31, 35), ["outer"])
        self.assertEqual(a.symbols(111, 120), [])
        coding = a.translated(np.array([5, 6, 10, 11, 40, 45, 46]), [0])
        self.assertEqual(coding.tolist(), [False, True, True, False, True, True, False])
        self.assertEqual([gene_bin(n) for n in (0, 1, 2, 3, 5, 6, 10, 11)], [0, 1, 2, 3, 3, 4, 4, 5])

    def test_two_site_halves_and_matching(self):
        bp = np.array([5000, 7500, 9050])
        half = np.arange(400) < 200
        draws = np.tile((np.arange(400) % 8 == 0).astype(np.int8), (3, 1))

        def triples():
            return nominate(1, bp, bp/1e6, draws, half, np.zeros(3), bp)[1]

        a, = triples()
        self.assertAlmostEqual(a["ld"], 1.0)
        draws[2, ~half] = 0
        self.assertFalse(triples())
        b = dict(a, chrom=2)
        c = dict(a, chrom=3, mean=0.30)
        d = dict(a, chrom=4)
        pairs, missing = match_triples([a, a, b], [a, c, d, d])
        self.assertEqual((len(pairs), len(missing)), (1, 1))
        self.assertEqual(pairs[0]["control"], d)
        self.assertEqual(pairs[0]["scaled_differences"], [0]*8)

    def test_population_structure_and_missingness(self):
        sites = np.arange(300) % 4
        x = (np.arange(300) > 200).astype(np.int8)
        draws = np.tile(x, (3, 1))
        intercept = np.ones((300, 1))
        self.assertEqual(recurrence(later_links(draws, intercept, sites)), 1)
        self.assertEqual(recurrence(later_links(draws, intercept, sites*0)), 0)
        nuisance = np.column_stack([intercept, x])
        self.assertEqual(recurrence(later_links(draws, nuisance, sites)), 0)
        draws[2, :] = 0
        self.assertEqual(recurrence(later_links(draws, intercept, sites)), 0)
        draws[2, :201] = -1
        self.assertIsNone(recurrence(later_links(draws, intercept, sites)))

    def test_search_under_independence(self):
        draws = np.random.default_rng(312).binomial(1, 0.20, (30, 800)).astype(np.int8)
        bp = 5000 * np.arange(1, 31)
        self.assertFalse(nominate(2, bp, bp/1e6, draws, np.arange(800) < 400, np.zeros(30), bp)[1])

    def test_clustered_exchange_and_support(self):
        def obs(ch, win):
            links = [dict(adjusted_r=0.6 if win else 0, n=150, joint=8, sites=4)] * 2
            return dict(chrom=ch, genes=[], path_mask=1 if ch % 2 else 0, all=links, west=links, strict=True)

        pairs = [dict(case=obs(i, True), control=obs(i, False)) for i in range(1, 21)]
        compare = retention(pairs, ["A", "B"])
        self.assertEqual(compare["primary"]["decision"], "excess")
        self.assertEqual(compare["primary"]["bootstrap95"], [1.0, 1.0])
        self.assertEqual(compare["pathways"]["B"]["decision"], "unsupported")
        self.assertEqual(compare["pathways"]["A"]["difference"], 0.0)
        self.assertGreaterEqual(compare["pathways"]["A"]["p"], 0.5)
        self.assertEqual(compare["pathways"]["A"]["decision"], "no_excess_detected")
        self.assertEqual(retention(pairs[:5]*5, [])["primary"]["decision"], "unsupported")
        null = [dict(case=p["case"], control=p["case"]) for p in pairs]
        self.assertEqual(retention(null, [])["primary"]["p"], 1.0)
        self.assertIsNone(retention([], [])["primary"]["p"])

    def test_conditional_randomization_and_adjustment(self):
        self.assertEqual(holm([0.01, None, 0.02]), [0.03, None, 0.04])
        template = dict(location_mask=1, location_hist=[[0, 6]], path_hist=[[3, 5]], path_mask=3,
                        novel=False, ordinary=False)
        result = spatial([template]*40 + [dict(template, location_hist=[[0, 4]], path_hist=[])], ["A", "B"])
        self.assertEqual(result["all"]["gene"]["decision"], "excess")
        self.assertEqual(result["all"]["omitted"], 1)
        self.assertEqual(result["all"]["exon"]["p"], 1.0)
        self.assertEqual(result["pathways"]["tests"]["A"]["holm"], 1.0)
        self.assertEqual(spatial([], [])["all"]["gene"]["decision"], "unsupported")
