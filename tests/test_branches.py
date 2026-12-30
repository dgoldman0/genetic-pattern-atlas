"""Unit tests for autosomal branch longevity primitives (`pattern_atlas.models.branches`)."""
from __future__ import annotations

import unittest

try:
    import numpy as np

    from pattern_atlas.models.branches import (
        DURATIONS_YR,
        N_GRID_WINDOWS,
        binomial_tail_ge_k,
        build_site_family_folds,
        enumerate_1000yr_comparisons,
        enumerate_duration_comparisons,
        grid_window_bounds,
        grid_window_index,
        kish_effective_count,
        parse_dating_distribution,
        partition_three_blocks,
        perfect_recognition_window_feasible,
        tile_intervals_dual_grid,
    )
    from pattern_atlas.models.branch_models import (
        SCALE3_SYNTH_REGIMES,
        SYNTHETIC_SCENARIOS,
        align_nomination_pair,
        calibrate_empirical_null_999,
        discover_cross_chrom_communities,
        discover_two_branch_splits,
        evaluate_interval_comparison,
        fit_ridge_logistic_prior,
        predict_ridge_logistic,
        prescreen_visible_components,
        simulate_complete_null_search,
        simulate_scale3_end_to_end,
        simulate_synthetic_interval,
    )
    HAS_NUMPY = True
except ImportError:
    HAS_NUMPY = False


@unittest.skipUnless(HAS_NUMPY, "NumPy required for branch longevity tests")
class TestBranchesPrimitives(unittest.TestCase):
    def test_calendar_grid_upper_excluded(self) -> None:
        self.assertEqual(grid_window_index(-8000.1), -1)
        self.assertEqual(grid_window_index(-8000.0), 0)
        self.assertEqual(grid_window_index(-7500.0), 1)
        self.assertEqual(grid_window_index(-2000.0), 12)
        self.assertEqual(grid_window_index(-1500.0), 13)
        self.assertEqual(grid_window_index(-500.0), 15)
        self.assertEqual(grid_window_index(0.0), 16)
        self.assertEqual(grid_window_index(1999.9), 19)
        self.assertEqual(grid_window_index(2000.0), N_GRID_WINDOWS)
        self.assertEqual(grid_window_bounds(12), (-2000, -1500))
        self.assertEqual(grid_window_bounds(15), (-500, 0))

    def test_duration_comparisons_and_intervening_blocks(self) -> None:
        comps = enumerate_duration_comparisons(DURATIONS_YR)
        # Design example: [-2000, -1500) vs [-500, 0) has D=1000 and intervening [-1500, -500)
        d1000 = {c.comparison_id: c for c in comps[1000]}
        ex = d1000["D1000_-2000_to_-500"]
        self.assertEqual(ex.start_bounds, (-2000, -1500))
        self.assertEqual(ex.end_bounds, (-500, 0))
        self.assertEqual(ex.intervening_blocks, ((-1500, -500),))
        self.assertEqual(ex.intervening_win_groups, ((13, 14),))

        # D=2000 splits into two 1000-yr intervening blocks
        d2000 = {c.comparison_id: c for c in comps[2000]}
        ex2 = d2000["D2000_-2000_to_500"]
        self.assertEqual(ex2.intervening_blocks, ((-1500, -500), (-500, 500)))
        self.assertTrue(all(b[1] - b[0] <= 1000 for b in ex2.intervening_blocks))

        # D=500 has one 500-yr intervening block
        ex500 = comps[500][0]
        self.assertEqual(ex500.start_bounds, (-8000, -7500))
        self.assertEqual(ex500.end_bounds, (-7000, -6500))
        self.assertEqual(ex500.intervening_blocks, ((-7500, -7000),))

        # D=8000 has 8 intervening 1000-yr blocks
        self.assertEqual(len(comps[8000]), 3)  # [-8000,-7500)->[500,1000), [-7500,-7000)->[1000,1500), [-7000,-6500)->[1500,2000)
        self.assertEqual(len(comps[8000][0].intervening_blocks), 8)

        # Option C 1,000-yr endpoint windows
        c1k = enumerate_1000yr_comparisons(DURATIONS_YR)
        d1k = {c.comparison_id: c for c in c1k[1000]}
        ex1k = d1k["D1000_-1000_to_1000"]
        self.assertEqual(ex1k.start_bounds, (-1000, 0))
        self.assertEqual(ex1k.end_bounds, (1000, 2000))
        self.assertEqual(ex1k.intervening_blocks, ((0, 1000),))
        self.assertEqual(ex1k.intervening_win_groups, ((16, 17),))

    def test_dating_distribution_parsing(self) -> None:
        d1 = parse_dating_distribution(-1085.0, date_str="1185-984 calBCE")
        self.assertEqual((d1.lo_ce, d1.hi_ce), (-1185.0, -984.0))
        self.assertTrue(d1.is_boundary_uncertain)  # crosses -1000

        d2 = parse_dating_distribution(-649.0, date_str="-781..-517 CE (C14)")
        self.assertEqual((d2.lo_ce, d2.hi_ce), (-781.0, -517.0))
        self.assertFalse(d2.is_boundary_uncertain)

        d3 = parse_dating_distribution(150.0, date_str="-150-450 CE (Western Steppe)")
        self.assertEqual((d3.lo_ce, d3.hi_ce), (-150.0, 450.0))
        self.assertTrue(d3.is_boundary_uncertain)

        d4 = parse_dating_distribution(395.5, date_str="265-273; 361-434; 521-526 CE (S1a C14)")
        self.assertEqual(d4.segments, ((265.0, 273.0), (361.0, 434.0), (521.0, 526.0)))
        self.assertTrue(d4.is_boundary_uncertain)

        d5 = parse_dating_distribution(-200.0, date_str="450 BCE-50 CE")
        self.assertEqual((d5.lo_ce, d5.hi_ce), (-450.0, 50.0))
        self.assertTrue(d5.is_boundary_uncertain)

        d6 = parse_dating_distribution(-480.0, date_str="480 BCE")
        self.assertEqual((d6.lo_ce, d6.hi_ce), (-480.0, -480.0))
        self.assertFalse(d6.is_boundary_uncertain)

        rng = np.random.default_rng(42)
        draws = [d4.sample(rng) for _ in range(50)]
        self.assertTrue(all(any(lo <= x <= hi for lo, hi in d4.segments) for x in draws))

    def test_site_family_fold_isolation_and_2to1_split(self) -> None:
        # Build synthetic fit entries where family F0 spans sites 1 and 2 (must stay in same fold)
        fit_all = [
            [0, 1, 0, 0, 0, "M0", "G0", 1, "F0"],
            [1, 2, 0, 0, 0, "M1", "G1", 1, "F0"],  # same family, second site!
        ]
        fit_reps = [fit_all[0]]
        for i in range(1, 25):
            r = [10 + i, 10 + i, 0, i % 3, 0, f"MF{i}", f"GF{i}", 1, f"F{i}"]
            fit_all.append(r)
            fit_reps.append(r)
        # Catalog entries: some share site 1, site 2, site 11 with fit; 60 disjoint sites
        cat_all = [
            [100, 1, 0, 0, 0, "MC0", "GC0", 0, "CF0"],   # overlaps F0's site 1
            [101, 2, 0, 0, 0, "MC1", "GC1", 0, "CF1"],   # overlaps F0's site 2!
            [102, 11, 0, 0, 0, "MC2", "GC2", 0, "CF2"],  # overlaps F1's site 11
        ]
        for j in range(60):
            cat_all.append([200 + j, 200 + j, 0, j % 3, 0, f"MCX{j}", f"GCX{j}", 0, f"CFX{j}"])

        reg = {r[0]: 0 for r in fit_all + cat_all}
        asy = {r[0]: r[3] for r in fit_all + cat_all}
        win = {r[0]: 15 + (r[0] % 3) for r in fit_all + cat_all}

        fa = build_site_family_folds(fit_all, fit_reps, cat_all, reg, asy, win, n_folds=5)
        f0_fold = fa.test_family_to_fold["F0"]
        # Both sites 1 and 2 must be excluded in F0's fold, so catalog rows 100 and 101 are excluded!
        self.assertIn(1, fa.fold_excluded_sites[f0_fold])
        self.assertIn(2, fa.fold_excluded_sites[f0_fold])
        self.assertIn(100, fa.fold_catalog_excluded_rows[f0_fold])
        self.assertIn(101, fa.fold_catalog_excluded_rows[f0_fold])
        self.assertNotIn(100, fa.fold_catalog_discovery_rows[f0_fold])
        self.assertNotIn(101, fa.fold_catalog_calibration_rows[f0_fold])

        # Verify zero site leakage across folds and ~2:1 discovery:calibration ratio
        for f in range(5):
            disc = set(fa.fold_catalog_discovery_rows[f])
            cal = set(fa.fold_catalog_calibration_rows[f])
            excl = set(fa.fold_catalog_excluded_rows[f])
            self.assertEqual(len(disc & cal), 0)
            self.assertEqual(len(disc & excl), 0)
            self.assertEqual(len(cal & excl), 0)
            self.assertEqual(len(disc) + len(cal) + len(excl), len(cat_all))
            ratio = len(disc) / len(cal)
            self.assertGreater(ratio, 1.5)
            self.assertLess(ratio, 2.5)

    def test_split_accepts_a_different_priority_region_and_calendar(self) -> None:
        from pattern_atlas.models.sampling import build_site_family_folds as split

        entries = [[i, i, 0, 0, 0, f"M{i}", f"G{i}", 1, f"F{i}"] for i in range(6)]
        regions = {i: i % 2 for i in range(6)}
        windows = dict(enumerate([-1, 0, 1, 2, 2, 3]))
        folds = split(entries, entries, [], regions, {}, windows, n_folds=3,
                      n_windows=3, priority_region=1, seed_tag="synthetic")
        self.assertEqual({folds.test_family_to_fold[f"F{i}"] for i in (1, 3, 5)}, {0, 1, 2})
        with self.assertRaisesRegex(ValueError, "outside"):
            split(entries, entries, [], regions, {}, windows, n_windows=2)

    def test_dual_grid_tiling_and_three_blocks(self) -> None:
        self.assertEqual(partition_three_blocks(6), ((0, 1), (2, 3), (4, 5)))
        self.assertEqual(partition_three_blocks(7), ((0, 1, 2), (3, 4), (5, 6)))
        self.assertEqual(partition_three_blocks(5), ((0, 1), (2, 3), (4,)))

        # 6 markers in [0.1, 0.8] (grid 0 bin 0), plus 6 markers in [0.5, 1.2] (grid 1 bin 0)
        cms = [0.10, 0.20, 0.30, 0.50, 0.60, 0.70, 0.95, 1.05, 1.15]
        cols = list(range(len(cms)))
        bps = [int(c * 1_000_000) for c in cms]
        pref = [0.01] * len(cms)
        md = [1] * len(cms)
        sides = [0] * len(cms)
        ivs = tile_intervals_dual_grid(1, cols, bps, cms, pref, md, sides)
        g0 = [iv for iv in ivs if iv.grid == 0 and iv.bin_index == 0][0]
        g1 = [iv for iv in ivs if iv.grid == 1 and iv.bin_index == 0][0]
        self.assertEqual(g0.n_markers, 6)
        self.assertEqual(g0.n_rotations_with_min_visible(4, 1), 3)
        self.assertEqual(g1.n_markers, 6)  # 0.50..1.15 are all in [0.45, 1.35)
        self.assertEqual(g1.n_rotations_with_min_visible(4, 1), 3)

        # Masked region sides never mix inside an interval
        sides_split = [0, 0, 0, 1, 1, 1, 1, 1, 1]
        ivs2 = tile_intervals_dual_grid(6, cols, bps, cms, pref, md, sides_split)
        for iv in ivs2:
            self.assertEqual(len({sides_split[c] for c in iv.cols}), 1)

    def test_marker_tiling_rejects_misaligned_columns_and_invalid_width(self) -> None:
        with self.assertRaisesRegex(ValueError, "length"):
            tile_intervals_dual_grid(1, [2], [], [0.1], [0.01], [1], [0])
        with self.assertRaisesRegex(ValueError, "width"):
            tile_intervals_dual_grid(1, [2], [10], [0.1], [0.01], [1], [0], width_cm=0.0)

    def test_kish_and_capacity_helpers(self) -> None:
        s1, neff = kish_effective_count(np.array([1.0] * 8 + [0.0] * 10))
        self.assertAlmostEqual(s1, 8.0)
        self.assertAlmostEqual(neff, 8.0)
        # Diluted probabilities: 16 people with p=0.5 -> sum=8.0, n_eff=16.0
        s1b, neffb = kish_effective_count(np.array([0.5] * 16))
        self.assertAlmostEqual(s1b, 8.0)
        self.assertAlmostEqual(neffb, 16.0)
        # Concentrated + tail: 4 people at 1.0, 8 people at 0.5 -> sum=8.0, sum(p^2)=6.0, n_eff=64/6=10.67
        s1c, neffc = kish_effective_count(np.array([1.0] * 4 + [0.5] * 8))
        self.assertAlmostEqual(s1c, 8.0)
        self.assertAlmostEqual(neffc, 64.0 / 6.0)
        self.assertAlmostEqual(binomial_tail_ge_k(10, 0.5, 0), 1.0)
        self.assertAlmostEqual(binomial_tail_ge_k(10, 0.5, 11), 0.0)
        f_ok = perfect_recognition_window_feasible(100, 10, 0.10)
        self.assertTrue(f_ok["expected_ok"])
        f_no = perfect_recognition_window_feasible(100, 10, 0.02)
        self.assertFalse(f_no["expected_ok"])


@unittest.skipUnless(HAS_NUMPY, "NumPy required for branch longevity tests")
class TestBranchModelsAndSimulator(unittest.TestCase):
    def test_ridge_logistic_prior_shrinkage_and_signal(self) -> None:
        rng = np.random.default_rng(7)
        X = rng.normal(0.0, 1.0, size=(120, 3))
        logits = -1.5 + 1.8 * X[:, 0]
        y = (rng.random(120) < 1.0 / (1.0 + np.exp(-logits))).astype(np.float64)
        b0, bc = fit_ridge_logistic_prior(X, y, prior_p=0.15, lam_coef=2.0)
        self.assertGreater(bc[0], 0.8)
        p = predict_ridge_logistic(X, b0, bc)
        self.assertTrue(np.all((p >= 0.005) & (p <= 0.995)))
        # Empty input falls back cleanly to logit(prior_p)
        b0_e, bc_e = fit_ridge_logistic_prior(np.zeros((0, 3)), np.zeros(0), prior_p=0.1)
        self.assertAlmostEqual(1.0 / (1.0 + np.exp(-b0_e)), 0.1, places=5)
        self.assertTrue(np.all(bc_e == 0.0))

    def test_positive_persistent_recovery_and_hidden_isolation(self) -> None:
        sim = simulate_synthetic_interval(
            "POS_PERSISTENT", seed=101, pi_a=0.14, pi_b=0.14, m_markers=21,
            n_test_by_win={"start": 100, "iv_0": 250, "end": 160},
            n_disc_start=320, n_cal_start=160,
        )
        res = evaluate_interval_comparison(
            sim["draws_all"], sim["cols"], sim["cms"], sim["p_ref_minor"],
            sim["blocks"], sim["cov_all"], sim["site_ids_all"],
            sim["fold_disc_start"], sim["fold_cal_start"],
            sim["fold_nt_by_win"], sim["fold_test_by_win"],
            sim["win_elapsed_yr"],
            n_boot=200, seed_prefix="test_pos",
        )
        self.assertEqual(res["status"], "scored")
        self.assertTrue(res["all_adequate"])
        self.assertGreaterEqual(res["n_rotations_aligned"], 2)
        self.assertTrue(res["all_windows_positive"])
        self.assertTrue(res["boot_positive"])
        self.assertGreater(res["weaker_gain_last"], 0.01)

        # Verify hidden-marker isolation: scrambling block 0 cannot change nomination in rotation 0!
        draws_mod = sim["draws_all"].copy()
        draws_mod[:, list(sim["blocks"][0])] = -1
        vis_idx = tuple(i for i in range(21) if i not in sim["blocks"][0])
        vis_cols = [sim["cols"][i] for i in vis_idx]
        vis_cms = [sim["cms"][i] for i in vis_idx]
        vis_pref = [sim["p_ref_minor"][i] for i in vis_idx]
        n1 = discover_two_branch_splits(
            sim["draws_all"][np.ix_(sim["fold_disc_start"][0], vis_idx)],
            vis_cols, vis_cms, vis_pref,
        )
        n2 = discover_two_branch_splits(
            draws_mod[np.ix_(sim["fold_disc_start"][0], vis_idx)],
            vis_cols, vis_cms, vis_pref,
        )
        self.assertEqual(len(n1), len(n2))
        if n1:
            self.assertEqual(n1[0].core_cols, n2[0].core_cols)
            self.assertEqual(n1[0].ext_a_cols, n2[0].ext_a_cols)

    def test_null_scenarios_rejected(self) -> None:
        for sc in SYNTHETIC_SCENARIOS:
            if sc == "POS_PERSISTENT":
                continue
            sim = simulate_synthetic_interval(
                sc, seed=202, pi_a=0.12, pi_b=0.12, m_markers=15,
                n_test_by_win={"start": 90, "iv_0": 200, "end": 150},
                n_disc_start=300, n_cal_start=150,
            )
            res = evaluate_interval_comparison(
                sim["draws_all"], sim["cols"], sim["cms"], sim["p_ref_minor"],
                sim["blocks"], sim["cov_all"], sim["site_ids_all"],
                sim["fold_disc_start"], sim["fold_cal_start"],
                sim["fold_nt_by_win"], sim["fold_test_by_win"],
                sim["win_elapsed_yr"],
                n_boot=100, seed_prefix=f"test_{sc}",
            )
            # Null must not pass persistent differentiation (both windows positive + boot positive)
            self.assertFalse(
                res.get("all_windows_positive", False) and res.get("boot_positive", False),
                msg=f"Null scenario {sc} falsely passed: {res}",
            )

    def test_empirical_null_999_shuffles_and_separates_true_signal(self) -> None:
        sim = simulate_synthetic_interval(
            "POS_PERSISTENT", seed=101, pi_a=0.14, pi_b=0.14, m_markers=21,
            n_test_by_win={"start": 100, "iv_0": 250, "end": 160},
            n_disc_start=320, n_cal_start=160,
        )
        res = evaluate_interval_comparison(
            sim["draws_all"], sim["cols"], sim["cms"], sim["p_ref_minor"],
            sim["blocks"], sim["cov_all"], sim["site_ids_all"],
            sim["fold_disc_start"], sim["fold_cal_start"],
            sim["fold_nt_by_win"], sim["fold_test_by_win"],
            sim["win_elapsed_yr"],
            n_boot=100, seed_prefix="test_null999", return_end_payload=True,
        )
        self.assertIsNotNone(res["end_payload"])
        # Assign coarse strata (0..3)
        strata = (np.arange(sim["draws_all"].shape[0]) % 4).astype(np.int64)
        null_res = calibrate_empirical_null_999([res["end_payload"]], strata, n_perms=99, seed_token="t99")
        self.assertGreater(null_res["mean_shuffled_fraction"], 0.95)
        self.assertLess(null_res["maxima_summary"]["median"], 0.005)
        self.assertLess(null_res["maxima_summary"]["q95"], res["weaker_gain_last"])

    def test_complete_null_search_and_cross_chrom_communities(self) -> None:
        r_null = simulate_complete_null_search(
            "NULL_RECOMB_EXCHANGE", search_seed=12345, n_loci=2, n_bg_loci=4, m_markers=21, pi_a=0.15, pi_b=0.15,
        )
        self.assertEqual(r_null["n_loci_evaluated"], 6)
        self.assertEqual(r_null["n_all_windows_positive"], 0)
        self.assertIsNone(r_null["max_weaker_gain_allpos"])
        self.assertIsNone(r_null["max_weaker_gain_full"])

        r_pos = simulate_complete_null_search(
            "POS_PERSISTENT", search_seed=12345, n_loci=2, n_bg_loci=0, m_markers=21, pi_a=0.15, pi_b=0.15,
        )
        self.assertGreaterEqual(r_pos["n_adequate"], 1)
        self.assertGreater(r_pos["max_weaker_gain_allpos"] or -1.0, 0.01)

        rng = np.random.default_rng(99)
        n = 180
        z1 = (rng.random(n) < 0.25).astype(np.int8)
        z2 = (rng.random(n) < 0.25).astype(np.int8)
        draws = rng.choice([0, 1], size=(n, 12), p=[0.95, 0.05]).astype(np.int8)
        chroms = np.array([1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 10, 11], dtype=np.int64)
        for j in (0, 1, 2):
            draws[:, j] = np.where((z1 == 1) | (z2 == 1), 1, draws[:, j])
        for j in (3, 4, 5):
            draws[:, j] = np.where(z1 == 1, 1, draws[:, j])
        for j in (6, 7, 8):
            draws[:, j] = np.where(z2 == 1, 1, draws[:, j])
        draws[:, 9] = draws[:, 0]
        # 1. Without mid_cms: enforces at most 1 locus per chrom
        comms = discover_cross_chrom_communities(draws, chroms, z_pair_min=2.5, min_chroms=5, min_loci=5, max_loci=9)
        self.assertGreaterEqual(len(comms), 1)
        for cm in comms:
            cs = [int(chroms[i]) for i in cm]
            self.assertEqual(len(cs), len(set(cs)), "Same chromosome appeared twice when mid_cms=None")

        # 2. With mid_cms: allows >= 10 cM distant loci on the same chromosome alongside other chroms,
        # while still excluding closely linked (< 10 cM) duplicate loci on the same chromosome!
        mid_cms = np.array([10.0, 20.0, 20.0, 20.0, 20.0, 20.0, 20.0, 20.0, 20.0, 55.0, 20.0, 20.0], dtype=np.float64)
        comms_far = discover_cross_chrom_communities(
            draws, chroms, mid_cms, z_pair_min=3.5, min_chroms=2, min_loci=5, max_loci=12, min_same_chrom_cm=10.0,
        )
        self.assertGreaterEqual(len(comms_far), 1)
        self.assertTrue(any(0 in cm and 9 in cm for cm in comms_far))

        mid_cms_close = mid_cms.copy()
        mid_cms_close[9] = 14.0  # only 4 cM from col 0 on chr1 -> must NOT co-occur!
        comms_close = discover_cross_chrom_communities(
            draws, chroms, mid_cms_close, z_pair_min=3.5, min_chroms=2, min_loci=5, max_loci=12, min_same_chrom_cm=10.0,
        )
        self.assertGreaterEqual(len(comms_close), 1)
        for cm in comms_close:
            self.assertFalse(0 in cm and 9 in cm, "Close (< 10 cM) same-chrom loci co-occurred")

    def test_scale3_end_to_end_discovery_calibration(self) -> None:
        self.assertEqual(len(SCALE3_SYNTH_REGIMES), 8)
        # 3-chrom 9-locus pattern (multiple distant loci per chrom) discovered blindly from scratch!
        r_3c = simulate_scale3_end_to_end("POS_S3_3chr_9loci", seed=610000, n_distractors=120, n_boot=50)
        self.assertTrue(r_3c["nominated_aligned"])
        self.assertTrue(r_3c["planted_recovered"])
        self.assertTrue(r_3c["all_windows_positive"])
        self.assertEqual(r_3c["alignment_mode"], "shared_markers")

        # 12-chrom 12-locus constellation discovered blindly passes full site-bootstrap!
        r_12c = simulate_scale3_end_to_end("POS_S3_12chr_12loci", seed=610000, n_distractors=120, n_boot=50)
        self.assertTrue(r_12c["nominated_aligned"])
        self.assertTrue(r_12c["planted_recovered"])
        self.assertTrue(r_12c["all_windows_positive"])
        self.assertTrue(r_12c["boot_positive"])
        self.assertEqual(r_12c["alignment_mode"], "shared_markers")

        # 2-chrom 8-locus pattern recovered via W_start discovery-carrier alignment!
        r_2c = simulate_scale3_end_to_end("POS_S3_2chr_8loci", seed=600001, n_distractors=120, n_boot=50)
        self.assertTrue(r_2c["nominated_aligned"])
        self.assertTrue(r_2c["planted_recovered"])
        self.assertTrue(r_2c["all_windows_positive"])
        self.assertEqual(r_2c["alignment_mode"], "discovery_carrier_overlap_2chr")

        # Independent assortment null across chroms is not nominated
        r_null = simulate_scale3_end_to_end("NULL_S3_indep_assort", seed=650001, n_distractors=120, n_boot=50)
        self.assertFalse(r_null["nominated_aligned"])
        self.assertFalse(r_null["all_windows_positive"])


if __name__ == "__main__":
    unittest.main()
