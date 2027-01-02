"""Unit tests for 46-panel Akbari catalog ingestion rules (Option A + kinship + provenance)."""
from __future__ import annotations

from importlib.util import find_spec
import unittest


class _FakePanel:
    def __init__(self, people: dict[str, dict]):
        self.people = people


class AkbariCatalogPinTests(unittest.TestCase):
    def test_akbari_catalog_pins_and_benchmark_isolation(self):
        from pattern_atlas.builders.inputs import (
            AKBARI_BUNDLE_PINS, AKBARI_COLLECTION, AKBARI_PARENT, population_pins,
        )
        from pattern_atlas.research.pins import AKBARI_MANIFEST

        pins = population_pins("catalog", AKBARI_COLLECTION)
        self.assertEqual(pins["parent"], AKBARI_PARENT)
        self.assertEqual(pins["merge_manifest.tsv"], AKBARI_BUNDLE_PINS["merge_manifest.tsv"])
        self.assertEqual(len(AKBARI_PARENT), 64)
        self.assertEqual(len(AKBARI_MANIFEST), 64)
        # Benchmark mode must remain frozen and reject Akbari collection
        with self.assertRaisesRegex(ValueError, "Unregistered"):
            population_pins("benchmark", AKBARI_COLLECTION)


@unittest.skipUnless(all(find_spec(name) for name in (
    "numpy", "genetic_network", "genetic_kinship", "adaptive_kinship"
)), "Install the pinned compute extra to test catalog ingestion builders")
class AkbariIngestionTests(unittest.TestCase):
    def test_akbari_research_catalog_pins(self):
        from pattern_atlas.builders.inputs import AKBARI_BUNDLE_PINS, AKBARI_COLLECTION
        from pattern_atlas.research.inputs import catalog_pins
        from pattern_atlas.research.pins import AKBARI_MANIFEST

        cp = catalog_pins(AKBARI_COLLECTION)
        self.assertEqual(cp["store_manifest"], AKBARI_MANIFEST)
        self.assertEqual(cp["collection"], AKBARI_COLLECTION)
        self.assertEqual(cp["merge_manifest"], AKBARI_BUNDLE_PINS["merge_manifest.tsv"])
        self.assertEqual(cp["panel_tsv"], AKBARI_BUNDLE_PINS["panel.tsv"])
        self.assertEqual(cp["panel_npz"], AKBARI_BUNDLE_PINS["panel.npz"])
    def test_component_site_splitting_and_atomic_akbari_kin(self):
        from pattern_atlas.builders.partition import partition_catalog_release
        # 4 Akbari people: ak0 and ak1 are linked via akbari_screen_kin; ak2, ak3 singletons.
        # 2 burial-site people at "SiteAlpha" must stay on one shared site_id.
        people = {
            "ak0": {"source_networks": ["akbari"], "site": "", "assay": "1240K", "mean_ce": -1000},
            "ak1": {"source_networks": ["akbari"], "site": "", "assay": "1240K", "mean_ce": -1000},
            "ak2": {"source_networks": ["akbari"], "site": "", "assay": "1240K", "mean_ce": -2000},
            "ak3": {"source_networks": ["akbari"], "site": "", "assay": "1240K", "mean_ce": -500},
            "h0": {"source_networks": ["jewish"], "site": "SiteAlpha", "assay": "1240K", "mean_ce": 1200},
            "h1": {"source_networks": ["jewish"], "site": "SiteAlpha", "assay": "1240K", "mean_ce": 1200},
        }
        gids = sorted(people)
        roster = [{"master_id": f"m_{g}", "genetic_id": g} for g in gids]
        rel = {
            "collection": "col",
            "release": "rel",
            "panel": _FakePanel(people),
            "roster": roster,
            "index": {g: i for i, g in enumerate(gids)},
            "review_by_gid": {g: "none" for g in gids},
            "review_counts": {"none": len(gids)},
            "relationships": [{"a": "ak0", "b": "ak1", "relationship": "akbari_screen_kin"}],
            "links": [("ak0", "ak1")],
            "catalog_intervals": [],
            "dropped_empty_bp_projections": 0,
            "skipped_duplicate_exploratory": 0,
            "reviews": ("none", "pass", "lineage_unknown", "damage_unknown", "provisional_pass", "damage_recorded"),
            "include_unassessed": True,
            "include_alternate_maps": True,
            "include_jewish_exploratory": True,
            "akbari_excluded_related": 1,
            "akbari_kin_edges": 1,
        }
        plan, census = partition_catalog_release(rel, [22], review_policy="catalog_with_udg_damage")
        role_of = {r[6]: role for role, rows in plan["roles"].items() for r in rows}
        site_of = {r[6]: r[1] for role, rows in plan["roles"].items() for r in rows}
        # ak0 and ak1 cannot split across roles; if catalog, at most 1 representative enters catalog
        if "ak0" in role_of and "ak1" in role_of:
            self.assertEqual(role_of["ak0"], role_of["ak1"])
            self.assertNotEqual(role_of["ak0"], "catalog")
        else:
            self.assertEqual(census["catalog_excluded_peers"], 1)
        # Distinct Akbari components get distinct site_ids, all listed in component_only_sites
        comp_sites = set(plan["component_only_sites"])
        self.assertGreaterEqual(len(comp_sites), 3)
        for g in ("ak0", "ak1", "ak2", "ak3"):
            if g in site_of:
                self.assertIn(site_of[g], comp_sites)
        # Site-dated people share one burial site_id NOT in component_only_sites
        self.assertEqual(site_of["h0"], site_of["h1"])
        self.assertNotIn(site_of["h0"], comp_sites)

    def test_matcher_replication_provenance_classification(self):
        import numpy as np
        from pattern_atlas.builders.local_graph import evidence
        from pattern_atlas.builders.recurrence import Event, Matcher, mask
        # Build 400 catalog people: 200 in half 0 (100 site-dated + 100 component),
        # 200 in half 1 (100 site-dated + 100 component).
        n = 400
        halves = np.array([0] * 200 + [1] * 200, dtype=np.int64)
        labels = np.array([0] * 200 + [1] * 200, dtype=np.int64)
        sd_bool = np.zeros(n, dtype=bool)
        sd_bool[0:100] = True
        sd_bool[200:300] = True
        sd_mask = mask(sd_bool)

        obs_all = mask(np.ones(n, dtype=bool))

        # Case 1: burial_site_replicated — 20 joint carriers in each site-dated half alone
        m1 = np.zeros(n, dtype=bool)
        m1[0:20] = True
        m1[200:220] = True
        e1a = Event("a", 0.0, 0.0, 0, obs_all, mask(m1), 1000)
        e1b = Event("b", 0.1, 0.1, 0, obs_all, mask(m1), 2000)
        matcher1 = Matcher(halves, labels, site_dated_mask=sd_mask)
        h1 = matcher1.select("rare_pair", (e1a, e1b))
        self.assertIsNotNone(h1)
        self.assertEqual(h1["replication_provenance"]["basis"], "burial_site_replicated")
        self.assertEqual(h1["replication_provenance"]["site_dated_joint"], 40)
        ev1 = evidence(h1, [])
        self.assertEqual(ev1["replication_provenance"]["basis"], "burial_site_replicated")

        # Case 2: component_assisted — 2 joint carriers in each site-dated half + 18 in each Akbari half
        m2 = np.zeros(n, dtype=bool)
        m2[0:2] = True
        m2[100:118] = True
        m2[200:202] = True
        m2[300:318] = True
        e2a = Event("a", 0.0, 0.0, 0, obs_all, mask(m2), 1000)
        e2b = Event("b", 0.1, 0.1, 0, obs_all, mask(m2), 2000)
        matcher2 = Matcher(halves, labels, site_dated_mask=sd_mask)
        h2 = matcher2.select("rare_pair", (e2a, e2b))
        self.assertIsNotNone(h2)
        self.assertEqual(h2["replication_provenance"]["basis"], "component_assisted")
        self.assertEqual(h2["replication_provenance"]["site_dated_halves_joint"], [2, 2])

        # Case 3: component_only — 0 joint carriers in site-dated halves, 20 in each Akbari half
        m3 = np.zeros(n, dtype=bool)
        m3[100:120] = True
        m3[300:320] = True
        e3a = Event("a", 0.0, 0.0, 0, obs_all, mask(m3), 1000)
        e3b = Event("b", 0.1, 0.1, 0, obs_all, mask(m3), 2000)
        matcher3 = Matcher(halves, labels, site_dated_mask=sd_mask)
        h3 = matcher3.select("rare_pair", (e3a, e3b))
        self.assertIsNotNone(h3)
        self.assertEqual(h3["replication_provenance"]["basis"], "component_only")
        self.assertEqual(h3["replication_provenance"]["site_dated_joint"], 0)


if __name__ == "__main__":
    unittest.main()
