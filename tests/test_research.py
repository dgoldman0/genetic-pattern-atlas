"""Regression tests for catalog inputs and the empirical study interfaces."""
from __future__ import annotations

from hashlib import sha256
from importlib.util import find_spec
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from pattern_atlas.research.chronology import era_index, horizon_index

AUDITS = Path(__file__).resolve().parents[1] / "audits"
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

    def test_dated_partition_orders_and_report_pins(self):
        from pattern_atlas.research import branch_inputs

        for record in self.people.values():
            record["mean_ce"] = -500
        data = SimpleNamespace(plan=self.plan, cohort=self.assemble(self.plan, self.roster, self.people))
        with patch.object(branch_inputs, "load_catalog", return_value=data) as load, \
                patch.object(branch_inputs, "file_sha256", return_value="wrong"):
            for key in ("biographies_json", "hierarchical_json"):
                with self.assertRaisesRegex(ValueError, "digest mismatch"):
                    branch_inputs.load_branch_inputs(Path("s"), Path("p"), Path("r"), **{key: Path("x")})
            load.assert_not_called()
            _, dated, digests = branch_inputs.load_branch_inputs(Path("s"), Path("p"), Path("r"))
            load.assert_called_once()
            self.assertEqual(dated.panel_rows.tolist(), [0, 1, 2, 3])
            self.assertEqual([r[5] for r in dated.held_reps], ["x", "y"])
            self.assertEqual(dated.country_by_row[3], "Canada")
            self.assertEqual(dated.parse_sources, {"panel_early_late": 4})
            self.assertTrue(dated.dating_by_row[1].is_boundary_uncertain)
            self.assertEqual(set(digests), {
                "catalog_manifest", "collection", "merge_manifest.tsv", "markers.snp", "panel.tsv", "panel.npz",
            })

    def test_projection_reuse_is_scoped_to_the_panel_order_and_fit(self):
        import numpy as np
        from pattern_atlas.research import chromosomes

        rows = np.array([5, 2, 7])
        models = {22: 11.0, 21: 17.0}

        def project(panel, order, model):
            return order[:, None] * model, panel[order]

        panel = np.arange(10)
        with patch.object(chromosomes, "project_pca_ridge", side_effect=project) as fit:
            result = chromosomes.project_chromosomes(panel, rows, models, workers=2)
            for _ in range(3):
                for c, model in models.items():
                    pcs, coverage = result[c]
                    np.testing.assert_array_equal(pcs[:, 0], rows * model)
                    np.testing.assert_array_equal(coverage, panel[rows])
                    self.assertFalse(pcs.flags.writeable or coverage.flags.writeable)
            self.assertEqual(fit.call_count, 2)
            changed = chromosomes.project_chromosomes(panel, rows[::-1], {22: 21.0})
            self.assertEqual(fit.call_count, 3)
            np.testing.assert_array_equal(changed[22][0][:, 0], rows[::-1] * 21.0)

    def test_reference_marker_selection_and_partial_unpack(self):
        import numpy as np
        from pattern_atlas.research import chromosomes
        from pattern_atlas.adapters import discovery

        # Both minor orientations, one unrepresented marker and an unmapped column.
        raw = np.zeros((100, 4), dtype=np.uint8)
        raw[:4, 0] = 2
        raw[4:, 1] = 2
        raw[:, 2] = 3
        raw[:4, 3] = 2
        ref = np.arange(100)
        axis = (np.array([0.0, 0.1, 0.2, 0.3]), np.arange(4))
        with patch.object(chromosomes, "unpack_dosage", return_value=raw) as unpack, \
                patch.object(discovery, "reference_counts", wraps=discovery.reference_counts) as count:
            markers = chromosomes.reference_markers(None, ref, axis, {0: 9, 1: 10, 2: 11}, {1: 1})
            self.assertIs(unpack.call_args.args[1], ref)
            count.assert_called_once()
        self.assertEqual([(m.col, m.minor_draw, m.side) for m in markers], [(0, 1, 0), (1, 0, 1)])
        np.testing.assert_allclose([m.maf for m in markers], 4.5 / 101)
        intervals = chromosomes.tile_reference_markers(1, markers, width_cm=0.9, offset_cm=0.45)
        self.assertTrue(all(len(iv.cols) == 1 for iv in intervals))
        with patch.object(chromosomes, "unpack_dosage", return_value=np.array([[0], [2], [3]])) as unpack:
            index, draws = chromosomes.minor_draw_matrix(None, ref[:3], markers[1:])
            np.testing.assert_array_equal(unpack.call_args.args[2], [1])
            self.assertEqual(index, {1: 0})
            np.testing.assert_array_equal(draws[:, 0], [1, 0, -1])
            _, empty = chromosomes.minor_draw_matrix(None, ref[:3], [])
            self.assertEqual(empty.shape, (3, 0))
            unpack.assert_called_once()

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

    def test_calendar_uses_reviewed_range_without_reusing_old_mean(self):
        from pattern_atlas.adapters.discovery import reviewed_burials
        from pattern_atlas.research.cohorts import Member
        row = (b"release\tperson\tkind\tearly\tlate\tage_min\tage_max\tsource\n"
               b"rel\tassay\tburial\t-1700\t-1600\t0\t100\tcorrected\n")
        original = {"mean_ce": 300}
        source = SimpleNamespace(panel=SimpleNamespace(people={"assay":original}),
                                 registry=SimpleNamespace(release="rel", read_file=lambda path: row))
        bounds = reviewed_burials(source)["assay"]
        self.assertEqual(bounds, (-1700, -1600))
        person = Member(0, 1, "person", "assay", "family", "fit", original, {}, bounds)
        self.assertEqual(person.registry["mean_ce"], 300)
        with self.assertRaisesRegex(ValueError, "reviewed burial"):
            _ = person.mean_ce
        source.registry.release = "other"
        with self.assertRaisesRegex(ValueError, "calendar release"):
            reviewed_burials(source)

    def test_archived_and_refitted_catalogs_cannot_be_mixed(self):
        from pattern_atlas.research import inputs
        for a, b in [(inputs.COLLECTION, inputs.REFIT_COLLECTION),
                     (inputs.REFIT_COLLECTION, inputs.COLLECTION)]:
            pins = {"manifest.json": inputs.catalog_pins(a)["store_manifest"], "checksums.tsv": b,
                    "markers.snp": inputs.GRID, **inputs.PINS["catalog"]}
            with patch.object(inputs, "file_sha256", side_effect=lambda p: pins[p.name]):
                for expected in (a, b):
                    with self.assertRaisesRegex(ValueError, "collection mismatch|manifest digest mismatch"):
                        inputs.verify_catalog_inputs(Path("s"), Path("p"), Path("r"), collection=expected)
        with self.assertRaisesRegex(ValueError, "Unknown"):
            inputs.catalog_pins("not-registered")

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

    def test_strict_toolkit_pin_opt_in_preserves_data_digests(self):
        from pattern_atlas.builders.inputs import VERSIONS as newer
        from pattern_atlas.research import inputs

        pins = {"manifest.json": inputs.STORE_MANIFEST_PIN, "checksums.tsv": inputs.COLLECTION,
                "markers.snp": inputs.GRID, **inputs.PINS["catalog"]}
        self.assertEqual(inputs.TOOLKIT_PIN, {
            "adaptive_kinship": "0.4.1", "genetic_network": "0.8.5", "genetic_kinship": "0.2.5",
        })
        dirs = Path("store"), Path("panel"), Path("release")
        with patch.object(inputs, "toolkit_versions", return_value=newer), \
                patch.object(inputs, "file_sha256", side_effect=lambda p: pins[p.name]):
            # Default accepts newer toolkit while verifying every data SHA-256 and reporting live versions
            self.assertEqual(inputs.verify_catalog_inputs(*dirs), newer)
            with self.assertRaisesRegex(ValueError, "Expected pinned Discovery toolkit"):
                inputs.verify_catalog_inputs(*dirs, strict_toolkit_pin=True)

    @unittest.skipUnless(find_spec("tomllib"), "Reading package metadata requires Python 3.11+")
    def test_compute_extra_matches_builder(self):
        import tomllib
        from pattern_atlas import __version__
        from pattern_atlas.builders.inputs import VERSIONS

        project = tomllib.loads((AUDITS.parent / "pyproject.toml").read_text("utf-8"))["project"]
        self.assertEqual(project["version"], __version__)
        self.assertEqual(project["dependencies"], [])
        requirements = project["optional-dependencies"]["compute"]
        names = {"genetic_network": "genetic-network-discovery",
                 "genetic_kinship": "genetic-kinship", "adaptive_kinship": "adaptive-kinship"}
        self.assertEqual(VERSIONS.keys(), names.keys())
        for key, name in names.items():
            self.assertIn(f"{name}=={VERSIONS[key]}", requirements)

    def test_fit_and_score_chrom_matches_direct_models_and_respects_masks(self):
        import numpy as np
        from pattern_atlas.models.recognition import RareCluster
        from pattern_atlas.research.patterns import fit_and_score_chrom

        rng = np.random.default_rng(17)
        # Synthetic packed panel: 40 individuals x 16 markers (4 packed bytes/row, 2 bits/marker: 0->0, 2->1, 3->miss)
        n_ind = 40
        dos = np.zeros((n_ind, 16), dtype=np.uint8)
        # First 10 people carry a rare cluster on cols 0..2 and coupled windows on cols 4..9 and 10..15
        dos[:10, 0:3] = 2
        dos[:10, 4:10] = 2
        dos[:10, 10:16] = 2
        dos[35:, :] = 3  # 5 completely missing rows
        packed = np.zeros((n_ind, 4), dtype=np.uint8)
        for j in range(16):
            packed[:, j // 4] |= (dos[:, j] << (6 - 2 * (j % 4)))
        positions = {j: 1_000_000 + j * 1000 for j in range(16)}
        clusters = [
            RareCluster(
                "rcl_ok", 1,
                np.array([0, 1, 2], dtype=np.int64),
                np.array([1_000_000, 1_001_000, 1_002_000], dtype=np.int64),
                np.array([0.1, 0.11, 0.12], dtype=np.float64),
                np.array([1, 1, 1], dtype=np.int8),
                np.array([0.02, 0.02, 0.02], dtype=np.float64),
                ("v1", "v2"),
                ((0, 1), (1, 2)),
            ),
        ]
        windows = [
            {"vids": ["w1"], "start_cm": 1.0, "end_cm": 1.5, "cols": np.arange(4, 10),
             "p_ref": np.full(6, 0.25), "seq": np.ones((1, 6), dtype=np.int8)},
            {"vids": ["w2"], "start_cm": 2.0, "end_cm": 2.5, "cols": np.arange(10, 16),
             "p_ref": np.full(6, 0.25), "seq": np.ones((1, 6), dtype=np.int8)},
        ]
        combinations = [{"vid": "lc1", "parts": ["w1", "w2"], "search": {}}]
        rows = np.arange(n_ind, dtype=np.int64)
        train = np.arange(30, dtype=np.int64)
        blk = fit_and_score_chrom(
            packed, rows, train, 1, windows, clusters, combinations, positions,
            min_cluster_called=2, min_window_obs=6, return_specs=True,
        )
        self.assertEqual(blk.pattern_ids, ("rcl_ok:h1", "lc:lc1"))
        self.assertEqual(blk.tiers, ("rare_pair", "local_combination"))
        self.assertEqual(len(blk.specs), 2)
        self.assertTrue(np.all(blk.posterior[:10, 0] > 0.90))
        self.assertTrue(np.all(blk.posterior[10:35, 0] < 0.20))
        self.assertTrue(np.all(blk.posterior[:10, 1] > 0.90))
        self.assertTrue(np.all(blk.posterior[10:35, 1] < 0.20))
        self.assertTrue(np.all(~blk.observed[35:, :]))
        self.assertTrue(np.all(blk.minor_count[:10, 0] == 3))
        self.assertTrue(np.all(blk.minor_count[:, 1] == -1))
        # Exact parity with direct fit_rare_cluster + two_copy_carrier_posterior
        from pattern_atlas.models.recognition import fit_rare_cluster, two_copy_carrier_posterior
        direct_dr = (dos[:, 0:3] == 2).astype(np.int8)
        direct_dr[dos[:, 0:3] == 3] = -1
        direct_mod = fit_rare_cluster(direct_dr[train], clusters[0].p_ref_minor, max_k=2)
        direct_post = two_copy_carrier_posterior(direct_dr, direct_mod, mode="pseudohaploid")[:, 0]
        np.testing.assert_allclose(blk.posterior[:, 0], direct_post.astype(np.float32), equal_nan=True)
        # Masked chr6 MHC region (25-35 Mb) must be excluded cleanly
        mhc_pos = {j: 30_000_000 + j * 1000 for j in range(16)}
        mhc_cl = [
            RareCluster(
                "rcl_mhc", 6,
                np.array([0, 1, 2], dtype=np.int64),
                np.array([30_000_000, 30_001_000, 30_002_000], dtype=np.int64),
                np.array([0.1, 0.11, 0.12], dtype=np.float64),
                np.array([1, 1, 1], dtype=np.int8),
                np.array([0.02, 0.02, 0.02], dtype=np.float64),
                ("vm1",),
                ((0, 1),),
            ),
        ]
        blk_mhc = fit_and_score_chrom(packed, rows, train, 6, [], mhc_cl, [], mhc_pos)
        self.assertEqual(blk_mhc.pattern_ids, ())
        self.assertEqual(blk_mhc.posterior.shape, (n_ind, 0))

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

    def test_template_index_preserves_rank_and_checks_the_entire_window_grid(self):
        import numpy as np
        from pattern_atlas.builders.inputs import CHROMS
        from pattern_atlas.research.patterns import index_patterns, mapped_windows

        store = SimpleNamespace(vertices={}, profiles={})
        for chrom in CHROMS:
            for rank in (2, 1):
                key = f"chr{chrom}-{rank}"
                store.vertices[key] = SimpleNamespace(
                    builder="short_ld", chrom=chrom, start_cm=0.0, end_cm=1.0,
                    vertex_id=key, profile_digest=key, metadata={"template_rank": rank},
                )
                store.profiles[key] = dict(cols=np.array([1, 5]), p_ref=np.array([0.3, 0.4]),
                                           seq=np.array([rank - 1, 1]))
        index = index_patterns(store)
        window, = index.windows[1]
        mapped, = mapped_windows(index, {1: 90, 5: 10}, {})[1]
        self.assertEqual((mapped["start_bp"], mapped["end_bp"], mapped["n_templates"]), (10, 90, 2))
        self.assertEqual(mapped["cols"], [1, 5])
        self.assertEqual(mapped_windows(index, {1: 90, 5: 10}, {5: 1})[1], [])
        self.assertEqual(mapped_windows(index, {}, {})[1], [])
        self.assertEqual(window["vids"], ["chr1-1", "chr1-2"])
        np.testing.assert_array_equal(window["seq"], [[0, 1], [1, 1]])
        for field in ("cols", "p_ref"):
            with self.subTest(field=field), patch.dict(store.profiles["chr1-2"], {field: np.zeros(2)}):
                with self.assertRaisesRegex(ValueError, "Template grid mismatch"):
                    index_patterns(store)


@unittest.skipUnless(COMPUTE, "Install the compute extra for empirical evolution tests")
class EvolutionResearchTests(unittest.TestCase):
    def test_pattern_eligibility_uses_only_observed_catalog_rows_in_scope(self):
        import numpy as np
        from pattern_atlas.research.evolution import eligible_pattern_cols

        # Exactly 25 catalog observations in each of two periods, plus 25 held out.
        state = SimpleNamespace(
            is_cat=np.arange(75) < 50, horizon_id=(np.arange(75) >= 25).astype(int),
            region_id=np.zeros(75, dtype=int), o_mat=np.ones((75, 2), dtype=bool),
            p_mat=np.ones((75, 2)), patterns=[
                SimpleNamespace(idx=0, in_pool_r=True, in_pool_m=True),
                SimpleNamespace(idx=1, in_pool_r=False, in_pool_m=True),
            ],
        )
        self.assertEqual(eligible_pattern_cols(state, "Global", "R").tolist(), [0])
        self.assertEqual(eligible_pattern_cols(state, "Global", "M").tolist(), [0, 1])
        state.region_id[49] = 1
        self.assertFalse(eligible_pattern_cols(state, "WestEurasia", "M").size)
        state.o_mat[49, 0] = False
        state.p_mat[4:50, 1] = 0.0
        self.assertFalse(eligible_pattern_cols(state, "Global", "M").size)

    def test_regularization_and_observed_rows_match_the_empirical_fits(self):
        import numpy as np
        from pattern_atlas.research.controls import compute_horizon_residuals, fit_ridge_logistic_irls

        x = np.column_stack([np.ones(32), np.arange(32) / 31., np.arange(32) % 2])
        y = np.array([0.0, 0.1, 0.7, 1.] * 8)
        # Coefficients from the original two audit penalty schedules.
        for diagonal, expected in (
            ([0., 1., 1.], [-0.5991929344806093, 0.254911639173542, 0.5341804151248187]),
            ([1e-4, 2., 2.], [-0.4843824471479197, 0.16288879582810398, 0.40019382800359915]),
        ):
            beta = fit_ridge_logistic_irls(x, y, np.array(diagonal))
            np.testing.assert_allclose(beta, expected, atol=1e-12, rtol=0)
        state = SimpleNamespace(
            pat_chroms=np.array([1]), cov10_by_chrom={1: x[:, 1:]},
            o_mat=np.ones((32, 1), bool), cf_mat=(x[:, 2:3] + 1.) / 2., p_mat=y[:, None],
        )
        state.o_mat[8, 0] = False
        args = state, np.arange(28), np.arange(28, 32), np.array([0])
        fitted, obs, _, _ = compute_horizon_residuals(*args, mode="pc10")
        self.assertFalse(obs[8, 0])
        np.testing.assert_allclose(fitted[[0, 1, 8, 27], 0], [
            -0.94980718219324, -0.9919597814938768, 0.0, 1.1249748670091344,
        ], atol=1e-12, rtol=0)
        state.p_mat[28:, 0] = 1. - state.p_mat[28:, 0]
        state.p_mat[8, 0] = np.nan
        np.testing.assert_array_equal(fitted, compute_horizon_residuals(*args, mode="pc10")[0])
        with self.assertRaises(ValueError):
            compute_horizon_residuals(*args, mode="invalid")

    def test_epochs_keep_held_out_groups_and_missing_calls_separate(self):
        import numpy as np
        from pattern_atlas.research.evolution import (
            build_epochs_for_constellation, build_locus_obs_for_rows, scope_horizon_rows,
        )

        state = SimpleNamespace(
            n_all=5, horizon_id=np.array([0, 0, 0, 1, 1]), region_id=np.array([0, 0, 1, 0, 0]),
            is_cat=np.array([True, False, False, True, False]),
            is_held_all=np.array([False, True, True, False, True]),
            is_fit_only=np.array([False, False, True, False, True]),
            cov10_global=np.arange(5)[:, None],
            patterns=[SimpleNamespace(pattern_id="chain", chrom=1, tier="local_combination",
                                      flank_sld_idx=3, flank_cm=0.5, pi_global=0.5)],
            two_copy_specs={"chain": {"kind": "binary"}},
            flank_posts={(1, 3): np.arange(5)[:, None]},
            p_mat=np.array([0.8, 0.6, np.nan, 0.7, 0.9])[:, None],
            cf_mat=np.array([0.7, 0.9, 0., 0.8, 0.85])[:, None],
        )
        epochs = build_epochs_for_constellation(state, [0], "Global")
        self.assertEqual(len(epochs), 5)
        self.assertEqual(epochs[0].cov_disc[:, 0].tolist(), [0])
        self.assertEqual(epochs[0].cov_rep[:, 0].tolist(), [1, 2])
        held = epochs[0].loci_rep[0]
        self.assertEqual(held.observed_mask.tolist(), [True, False])
        np.testing.assert_array_equal(held.ratio_mat[1], np.ones((2, 2)))
        self.assertFalse(epochs[4].loci_rep[0].observed_mask.size)
        strict = build_epochs_for_constellation(state, [0], "Global", rep_split="fit_only")
        self.assertEqual(strict[0].cov_rep[:, 0].tolist(), [2])
        self.assertEqual(scope_horizon_rows(state, "WestEurasia", "held_all")[0].tolist(), [1])
        perm = build_locus_obs_for_rows(state, 0, np.array([1, 2]), {1: np.array([1, 0])})
        self.assertEqual(perm.observed_mask.tolist(), [False, True])
        self.assertEqual(perm.flank_post[:, 0].tolist(), [2, 1])
        with self.assertRaises(ValueError):
            build_epochs_for_constellation(state, [0], "Global", rep_split="cat")
        with self.assertRaises(ValueError):
            scope_horizon_rows(state, "Global", "misspelled")

    def test_frozen_thresholds_and_catalog_identity(self):
        from dataclasses import asdict
        from pattern_atlas.research.evolution import FROZEN_THRESHOLDS
        from pattern_atlas.research.inputs import catalog_pins

        for name in ("recognition", "biographies", "evolution", "evolution_benchmark",
                     "evolution_benchmark_patch", "evolution_calibration"):
            report = json.loads((AUDITS / f"{name}.json").read_bytes())
            self.assertEqual(report["pins"], catalog_pins())
            if name in ("evolution", "evolution_calibration"):
                self.assertEqual(report["frozen_thresholds"], asdict(FROZEN_THRESHOLDS))

    def test_seed_file_requires_intact_identity_and_preserves_both_destinations(self):
        from audits.hierarchical import SEEDS_FILE, load_reference_seeds

        seeds = load_reference_seeds(SEEDS_FILE, source=AUDITS / "evolution.json")
        self.assertEqual(sum(map(len, seeds.values())), 18)
        self.assertEqual(len({tag for group in seeds.values() for tag, _ in group}), 16)
        with TemporaryDirectory() as root:
            bad = Path(root) / "seeds.json"
            with self.assertRaises(FileNotFoundError):
                load_reference_seeds(bad)
            bad.write_bytes(b"{}")
            with self.assertRaisesRegex(ValueError, "seed digest"):
                load_reference_seeds(bad)
            with self.assertRaisesRegex(ValueError, "Evolution report"):
                load_reference_seeds(SEEDS_FILE, source=bad)


class SeedProvenanceTests(unittest.TestCase):
    def test_ordered_reference_definitions_match_both_original_reports(self):
        raw = (AUDITS / "evolution.json").read_bytes()
        source = json.loads(raw)
        records = json.loads((AUDITS / "hierarchical_seeds.json").read_bytes())
        self.assertEqual(sha256(raw).hexdigest(), records["source_sha256"])
        results = json.loads((AUDITS / "hierarchical.json").read_bytes())["module_h1_self_nesting_dags"]
        expected = {}
        for cell, indices in (
            ("WestEurasia_PoolM", (8, 5, 24)), ("WestEurasia_PoolR", (2, 3, 1, 5)),
            ("Global_PoolM", (3, 5, 6, 7, 8)), ("Global_PoolR", (8, 10, 11, 7)),
        ):
            dossiers = source["module_e4_worked_dossiers"]["track_b"][cell]
            called = source["module_e3_track_b_ancestry_inclusive"][cell]["called_constellations"]
            for row in dossiers + called:
                if row["cand_idx"] in indices:
                    key = f"seed_{cell}_{row['cand_idx']}"
                    self.assertEqual(expected.setdefault(key, row["pattern_ids"]), row["pattern_ids"])
        self.assertEqual(len(expected), 16)
        actual = {}
        destinations = {}
        for row in records["candidates"]:
            self.assertEqual(set(row), {"scope", "source_pool", "candidate", "use_in", "pattern_ids"})
            tag = f"seed_{row['scope']}_Pool{row['source_pool']}_{row['candidate']}"
            actual[tag] = row["pattern_ids"]
            for pool in row["use_in"]:
                cell = f"{row['scope']}_Pool{pool}_TrackB"
                destinations[cell, tag] = sorted(row["pattern_ids"])
        self.assertEqual(list(actual.items()), list(expected.items()))
        archived = {(cell, node["source_tag"]): sorted(node["pattern_ids"])
                    for cell, graph in results.items() for node in graph["nodes"]
                    if node["source_tag"].startswith("seed_")}
        self.assertEqual(destinations, archived)
