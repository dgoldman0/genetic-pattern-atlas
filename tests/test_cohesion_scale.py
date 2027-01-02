"""Unit tests for the unified Recombination Cohesion Scale builder and SupplementCatalog sidecar."""
from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from pattern_atlas.supplements import SupplementCatalog

ROOT = Path(__file__).resolve().parents[1]
AUDITS = ROOT / "audits"


class CohesionScaleTests(unittest.TestCase):
    def test_empirical_percentile_bounds_and_ties(self):
        # Load via importlib from audits/ only inside tests (never from pattern_atlas/)
        import importlib.util
        spec = importlib.util.spec_from_file_location("build_cohesion_scale", AUDITS / "build_cohesion_scale.py")
        mod = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(mod)

        ref = [0.10, 0.20, 0.20, 0.50, 0.80]
        self.assertEqual(mod.empirical_percentile(0.0, ref), 0.0)
        self.assertEqual(mod.empirical_percentile(0.95, ref), 1.0)
        # Value 0.20 has 1 strictly smaller + 0.5 * 2 equal = 2 / 5 = 0.4
        self.assertEqual(mod.empirical_percentile(0.20, ref), 0.4)
        self.assertIsNone(mod.empirical_percentile(None, ref))

        self.assertEqual(
            mod.cohesion_tier(
                regime="mini_y_near_limit", n_br_int=8, br_int_f4=0.0,
                recomb_frac_int=0.0, ab_frac=0.0, local_branch_island=False, paralog_hwe_flag=False,
            ),
            "mini_y_triple_zero",
        )
        self.assertEqual(
            mod.cohesion_tier(
                regime="mini_y_near_limit", n_br_int=8, br_int_f4=0.0,
                recomb_frac_int=0.0, ab_frac=0.0, local_branch_island=False, paralog_hwe_flag=True,
            ),
            "mini_y_hwe_flagged",
        )
        self.assertEqual(
            mod.cohesion_tier(
                regime="mini_x", n_br_int=6, br_int_f4=0.15,
                recomb_frac_int=0.01, ab_frac=0.0, local_branch_island=False, paralog_hwe_flag=False,
            ),
            "mini_x_near_miss",
        )
        self.assertEqual(
            mod.cohesion_tier(
                regime="broad_window", n_br_int=10, br_int_f4=0.25,
                recomb_frac_int=0.02, ab_frac=0.0, local_branch_island=True, paralog_hwe_flag=False,
            ),
            "broad_window_island",
        )

    def test_live_recombination_cohesion_supplement_verifies_and_queries(self):
        tsv_path = AUDITS / "recombination_cohesion_scale.tsv"
        supp_path = AUDITS / "recombination_cohesion_supplement.json"
        self.assertTrue(tsv_path.is_file())
        self.assertTrue(supp_path.is_file())

        import importlib.util
        spec = importlib.util.spec_from_file_location("build_cohesion_scale", AUDITS / "build_cohesion_scale.py")
        mod = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(mod)

        census = mod.verify_outputs(AUDITS, tsv_path, supp_path, mod.DEFAULT_STORE_MANIFEST)
        self.assertEqual(census["n_companion_patterns"], 1615)
        self.assertEqual(census["companion_by_category"], {
            "broad_window": 31,
            "clonal_nested": 98,
            "mini_x": 1022,
            "mini_x_nested": 264,
            "mini_y_near_limit": 200,
        })
        self.assertEqual(census["companion_novel_vs_catalog"], 1454)
        self.assertEqual(census["n_annotations"], 2633)
        self.assertEqual(census["annotations_by_target_kind"], {
            "mini_y_core": 1288,
            "rare_cluster": 250,
            "vertex": 1095,
        })

        supp = SupplementCatalog(mod.DEFAULT_STORE_MANIFEST, supp_path)
        chr12_my = supp.find_companion(category="mini_y_near_limit", chrom=12)
        self.assertEqual(len(chr12_my), 15)
        kitlg = [r for r in chr12_my if "KITLG" in r["metrics"]["genes"]]
        self.assertEqual(len(kitlg), 1)
        self.assertLess(kitlg[0]["metrics"]["br_int_f4_pct_chrx"], 0.05)

        wide_rows = [r for r in supp.companion_patterns if r["metrics"]["source_cohort"].startswith("wide_catalog")]
        self.assertEqual(len(wide_rows), 102)
        self.assertEqual(sum(1 for r in wide_rows if r["metrics"]["paralog_hwe_flag"] is None), 0)
        self.assertEqual(sum(1 for r in wide_rows if r["metrics"]["br_full_f4_688"] is not None), 101)

        rcl_anns = supp.find_annotations(target_kind="rare_cluster")
        vtx_anns = supp.find_annotations(target_kind="vertex")
        self.assertEqual(len(rcl_anns), 250)
        self.assertEqual(len(vtx_anns), 1095)
        self.assertTrue(any(a["summary"]["target_builder"] == "rare_pair" for a in vtx_anns))
        self.assertTrue(any(a["summary"]["target_builder"] == "local_combination" for a in vtx_anns))


if __name__ == "__main__":
    unittest.main()
