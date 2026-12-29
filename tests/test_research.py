"""Regression tests for catalog inputs and the empirical study interfaces."""
from __future__ import annotations

from importlib.util import find_spec
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from pattern_atlas.research.chronology import era_index, horizon_index

COMPUTE = all(find_spec(name) for name in (
    "numpy", "scipy", "genetic_network", "genetic_kinship", "adaptive_kinship",
))


class CalendarTests(unittest.TestCase):
    def test_fixed_eras_and_horizons_keep_different_boundaries(self):
        years = [-7010, -6000, -3000, -1000, 0, 500, 1000, 1500]
        self.assertEqual([era_index(t) for t in years], list(range(8)))
        self.assertEqual([horizon_index(t) for t in years], [0, 0, 1, 2, 3, 3, 4, 4])


@unittest.skipUnless(COMPUTE, "Install the compute extra for catalog tests")
class CatalogTests(unittest.TestCase):
    def setUp(self):
        from pattern_atlas.research.cohorts import assemble_cohort

        self.assemble = assemble_cohort
        self.roster = [
            dict(genetic_id=g, master_id=p, owning_panel="jewish", country="Canada",
                 assay="1240k", mean_ce="-500", early="-600", late="-400")
            for g, p in [("a", "z"), ("b", "y"), ("c", "x"), ("d", "w"), ("e", "u")]
        ]
        self.people = {g: dict(mean_ce="", country="Germany", assay="Twist 1240k",
                               source_networks=["americas"], date="500 BCE")
                       for g in "abcde"}

        def entry(row, unit):
            r = self.roster[row]
            return [row, 0, 0, 0, 0, r["master_id"], r["genetic_id"], 0, unit]

        self.plan = {"roles": {
            "fit": [entry(0, "fam"), entry(1, "fam")], "catalog": [entry(3, "cat")],
            "reference": [entry(2, "ref")],
        }}

    def test_rows_assays_and_family_representatives_are_distinct(self):
        cohort = self.assemble(self.plan, self.roster, self.people)
        self.assertEqual(cohort.panel_rows.tolist(), [3, 2, 0, 1])
        self.assertEqual(cohort.catalog.tolist(), [0])
        self.assertEqual(cohort.reference.tolist(), [1])
        self.assertEqual(cohort.fit.tolist(), [2, 3])
        self.assertEqual(cohort.held_all.tolist(), [1, 3])
        self.assertEqual(cohort.fit_only.tolist(), [3])
        self.assertEqual(cohort.mask(cohort.held_all).tolist(), [False, True, False, True])
        self.assertEqual(cohort.index_by_person, {"w": 0, "x": 1, "z": 2, "y": 3})
        member = cohort.members[0]
        self.assertEqual(member.country(prefer_registry=False), "Canada")
        self.assertEqual(member.country(prefer_registry=True), "Germany")
        self.assertEqual(member.assay, 2)
        self.assertEqual(member.region(prefer_registry=False), 2)
        self.assertEqual(member.mean_ce, -500.0)
        self.assertEqual(member.registry["date"], "500 BCE")
        self.assertEqual(member.roster["early"], "-600")

    def test_wrong_row_repeated_person_and_split_family_fail(self):
        self.roster.reverse()
        with self.assertRaisesRegex(ValueError, "identity"):
            self.assemble(self.plan, self.roster, self.people)
        self.roster.reverse()
        fit = self.plan["roles"]["fit"]
        fit.append(fit[0])
        with self.assertRaisesRegex(ValueError, "Repeated"):
            self.assemble(self.plan, self.roster, self.people)
        fit.pop()
        fit[1][-1] = "ref"
        with self.assertRaisesRegex(ValueError, "Family unit"):
            self.assemble(self.plan, self.roster, self.people)

    def test_catalog_rejects_wrong_pin_before_numerical_loading(self):
        from pattern_atlas.research import inputs

        pins = {"manifest.json": inputs.STORE_MANIFEST_PIN, "checksums.tsv": inputs.COLLECTION,
                "markers.snp": inputs.GRID, **inputs.PINS["catalog"]}
        dirs = Path("store"), Path("panel"), Path("release")
        with patch.object(inputs, "toolkit_versions", return_value=inputs.TOOLKIT_PIN), \
                patch.object(inputs.AtlasStore, "load") as load:
            for name in pins.keys() - {"parent"}:
                with self.subTest(file=name), patch.object(
                    inputs, "file_sha256", side_effect=lambda p: "bad" if p.name == name else pins[p.name],
                ):
                    with self.assertRaises(ValueError):
                        inputs.load_catalog(*dirs)
            load.assert_not_called()

    def test_catalog_uses_the_same_screened_roster_and_release_once(self):
        from pattern_atlas.research import inputs

        source = SimpleNamespace(panel=SimpleNamespace(people=self.people))
        with patch.object(inputs, "verify_catalog_inputs"), \
                patch.object(inputs.AtlasStore, "load") as load, \
                patch.object(inputs, "read_intervals", return_value=source) as read, \
                patch.object(inputs, "load_packed_panel", return_value=(None, self.roster, {})) as packed, \
                patch.object(inputs, "screen_catalog_release") as screen, \
                patch.object(inputs, "partition_catalog_release", return_value=(self.plan, {})), \
                patch.object(inputs, "check_partition") as check, \
                patch.object(inputs, "physical_regions", return_value=({}, {})):
            catalog = inputs.load_catalog(Path("store"), Path("panel"), Path("release"))
            load.assert_called_once_with(Path("store"), load_profiles=True, load_incidences=False)
            read.assert_called_once_with(Path("release"), inputs.COLLECTION)
            packed.assert_called_once_with(Path("panel"))
            self.assertIs(screen.call_args.args[0], source)
            self.assertIs(screen.call_args.args[1], self.roster)
            check.assert_called_once_with(load.return_value, self.plan)
            self.assertEqual(len(catalog.cohort.members), 4)

    def test_masks_include_both_boundaries_and_spanning_intervals(self):
        from pattern_atlas.adapters.discovery import in_masked_region

        for chrom, lo, hi in [(6, 25_000_000, 35_000_000), (8, 7_000_000, 13_000_000)]:
            self.assertTrue(in_masked_region(chrom, lo, lo))
            self.assertTrue(in_masked_region(chrom, hi, hi))
            self.assertTrue(in_masked_region(chrom, lo - 1, hi + 1))
            self.assertFalse(in_masked_region(chrom, hi + 1, hi + 2))
            self.assertFalse(in_masked_region(1, lo, hi))
