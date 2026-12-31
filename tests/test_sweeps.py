"""Planted-truth unit tests for cis-hitchhiking, selective-sweep, and confound-control primitives."""
from __future__ import annotations

from importlib.util import find_spec
import math
import unittest

COMPUTE = all(find_spec(name) for name in ("numpy", "scipy"))


@unittest.skipUnless(COMPUTE, "Install compute dependencies (numpy, scipy) for sweep tests")
class SweepModelTests(unittest.TestCase):
    def setUp(self):
        import numpy as np
        from pattern_atlas.models import recognition, sweeps

        self.np = np
        self.rec = recognition
        self.sw = sweeps

    def test_j_ab_invariance_under_marginal_frequency_shift(self):
        """Null 2: Doubling marginal allele frequencies at constant J_AB keeps delta J_AB near zero."""
        np = self.np
        j_true = 2.0
        # Early: low marginal frequencies (0.10, 0.10); Late: tripled marginal frequencies (0.30, 0.30)
        la_e, lb_e, _, _ = self.sw.simulate_cis_pair_from_j(2500, 0.10, 0.10, j_true, seed=101)
        la_l, lb_l, _, _ = self.sw.simulate_cis_pair_from_j(2500, 0.30, 0.30, j_true, seed=202)
        eta_e = np.full(2500, math.log(0.10 / 0.90))
        eta_l = np.full(2500, math.log(0.30 / 0.70))

        fit_e = self.sw.fit_pair_loglinear(la_e, lb_e, eta_e, eta_e, lam=0.5)
        fit_l = self.sw.fit_pair_loglinear(la_l, lb_l, eta_l, eta_l, lam=0.5)
        sc_e = self.sw.score_pair_loglinear(la_e, lb_e, eta_e, eta_e, fit_e["theta"])
        sc_l = self.sw.score_pair_loglinear(la_l, lb_l, eta_l, eta_l, fit_l["theta"])

        # J_AB stays close to 2.0 in both eras (invariant to 3x marginal frequency rise),
        # whereas raw mean_dll rises substantially purely from higher carrier frequency.
        self.assertAlmostEqual(fit_e["j_ab"], j_true, delta=0.35)
        self.assertAlmostEqual(fit_l["j_ab"], j_true, delta=0.35)
        self.assertLess(abs(fit_l["j_ab"] - fit_e["j_ab"]), 0.45)
        self.assertGreater(sc_l["mean_dll"], sc_e["mean_dll"] * 1.4)

    def test_neutral_recombination_decay_vs_planted_sweep_retention(self):
        """Null 1 & Positive 1: Neutral blocks lose J_AB over time while planted sweep blocks retain it."""
        np = self.np
        # 12 neutral decaying blocks (J: 2.2 -> 0.8) and 6 sweeping blocks (J: 1.5 -> 2.6)
        delta_j = []
        strata = []
        is_sweep = []
        for idx in range(18):
            sweep = idx < 6
            je_true = 1.5 if sweep else 2.2
            jl_true = 2.6 if sweep else 0.8
            la_e, lb_e, _, _ = self.sw.simulate_cis_pair_from_j(900, 0.15, 0.15, je_true, seed=300 + idx)
            la_l, lb_l, _, _ = self.sw.simulate_cis_pair_from_j(900, 0.25 if sweep else 0.15, 0.25 if sweep else 0.15, jl_true, seed=400 + idx)
            ee = np.full(900, math.log(0.15 / 0.85))
            el = np.full(900, math.log((0.25 if sweep else 0.15) / (0.75 if sweep else 0.85)))
            fe = self.sw.fit_pair_loglinear(la_e, lb_e, ee, ee, lam=1.0)
            fl = self.sw.fit_pair_loglinear(la_l, lb_l, el, el, lam=1.0)
            delta_j.append(fl["j_ab"] - fe["j_ab"])
            strata.append(idx % 2)
            is_sweep.append(sweep)

        delta_j = np.array(delta_j)
        is_sweep = np.array(is_sweep, dtype=bool)
        self.assertLess(float(delta_j[~is_sweep].mean()), -0.8)
        self.assertGreater(float(delta_j[is_sweep].mean()), 0.5)

        res = self.sw.stratified_enrichment_test(
            np.array(strata), is_sweep, ~is_sweep, {"delta_j": delta_j},
            n_draws=299, seed_token="sweep_retention_test",
        )
        self.assertLessEqual(res["metrics"]["delta_j"]["p_upper"], 0.01)

    def test_bait_density_confound_neutralized_by_stratified_matching_and_ols(self):
        """Null 3: Pure bait-density / recombination-desert signal vanishes after stratification & OLS."""
        np = self.np
        rng = np.random.default_rng(77)
        n_bins = 600
        log_dens = rng.normal(0.0, 1.0, n_bins)
        log_rec = rng.normal(0.0, 1.0, n_bins)
        # Outcome is 100% driven by density and recombination desert (zero biological effect)
        y = 2.0 * log_dens - 1.5 * log_rec + rng.normal(0.0, 0.5, n_bins)
        # Target bins are intentionally biased toward high bait density
        p_sel = 1.0 / (1.0 + np.exp(-(1.2 * log_dens - 2.0)))
        target = rng.random(n_bins) < p_sel
        self.assertGreater(int(target.sum()), 30)

        # Unstratified mean looks strongly enriched
        raw_diff = float(y[target].mean() - y[~target].mean())
        self.assertGreater(raw_diff, 1.0)

        # Confound OLS explains most variance and zeroes out target residual difference
        ols = self.sw.ols_confound_residualize(y, np.column_stack([log_dens, log_rec]))
        self.assertGreater(ols["r2"], 0.90)
        self.assertLess(abs(float(ols["z_residuals"][target].mean())), 0.35)

        # Stratified matching on (density quintile, rec quintile) removes the spurious enrichment
        q_d = np.digitize(log_dens, np.quantile(log_dens, [0.2, 0.4, 0.6, 0.8]))
        q_r = np.digitize(log_rec, np.quantile(log_rec, [0.2, 0.4, 0.6, 0.8]))
        strata = q_d * 10 + q_r
        enr = self.sw.stratified_enrichment_test(
            strata, target, ~target, {"y": y, "z_resid": ols["z_residuals"]},
            n_draws=299, seed_token="null_confound_test",
        )
        self.assertGreater(enr["metrics"]["z_resid"]["p_upper"], 0.05)

    def test_pattern_beats_single_snp_under_error_and_masking_on_planted_sweep(self):
        """Positive 1: Multi-marker rare cluster beats best single SNP under 1% error & 50% masking."""
        np = self.np
        rng = np.random.default_rng(555)
        n_cat, n_held, m = 1600, 800, 8
        t_cat = rng.uniform(-3.0, 2.0, n_cat)
        t_held = rng.uniform(-3.0, 2.0, n_held)
        cov_cat = rng.normal(0.0, 1.0, (n_cat, 3))
        cov_held = rng.normal(0.0, 1.0, (n_held, 3))

        def gen_draws(time_v: np.ndarray, err: float, mask_p: float) -> np.ndarray:
            n = len(time_v)
            # Sweeping haplotype frequency rises from 1% early to 18% late
            p_hap = 1.0 / (1.0 + np.exp(-(0.85 * time_v - 2.6)))
            z = (rng.random(n) < p_hap).astype(int) + (rng.random(n) < p_hap).astype(int)
            p_minor = np.where(z == 2, 0.96, np.where(z == 1, 0.49, 0.015))
            obs = rng.random((n, m)) < (0.70 * (1.0 - mask_p))
            raw = (rng.random((n, m)) < p_minor[:, None]).astype(np.int8)
            flip = rng.random((n, m)) < err
            raw = np.where(flip, 1 - raw, raw)
            return np.where(obs, raw, -1).astype(np.int8)

        d_cat = gen_draws(t_cat, err=0.01, mask_p=0.0)
        d_held = gen_draws(t_held, err=0.01, mask_p=0.50)
        p_ref = np.full(m, 0.015, dtype=np.float64)
        model = self.rec.fit_rare_cluster(d_cat, p_ref, max_k=1)

        p_held = self.rec.two_copy_carrier_posterior(d_held, model)[:, 0]
        cf_held = (d_held >= 0).mean(axis=1)
        obs_h = (d_held >= 0).any(axis=1)
        pat_stats = self.sw.partial_ols_slope(p_held[obs_h], t_held[obs_h], np.column_stack([cov_held[obs_h], cf_held[obs_h]]))

        # Best single constituent SNP nominated on cat_cc
        best_j, best_t = 0, -1.0
        for j in range(m):
            ok = d_cat[:, j] >= 0
            st = self.sw.partial_ols_slope(d_cat[ok, j].astype(float), t_cat[ok], cov_cat[ok])
            if abs(st["t"]) > best_t:
                best_t, best_j = abs(st["t"]), j
        ok_h = d_held[:, best_j] >= 0
        snp_stats = self.sw.partial_ols_slope(d_held[ok_h, best_j].astype(float), t_held[ok_h], cov_held[ok_h])

        add_m = self.sw.fit_additive_snp_time_model(d_cat, t_cat, cov_cat, lam=10.0)
        add_stats = self.sw.score_additive_snp_time_model(d_held, t_held, cov_held, add_m)

        self.assertGreater(pat_stats["t"], snp_stats["t"] + 1.5)
        self.assertGreater(pat_stats["t"], 4.0)
        self.assertGreater(add_stats["t"], 2.0)

    def test_z2_homozygote_phase_pinning_on_disjoint_subblocks(self):
        """Positive 2: Left-block Z=2 homozygotes pin cis-linked Right-block alleles monotonically."""
        np = self.np
        rng = np.random.default_rng(909)
        bps = [100_000, 105_000, 110_000, 115_000, 220_000, 225_000, 230_000, 235_000]
        split = self.sw.find_disjoint_subblocks(bps, min_gap_bp=20_000, min_side=2)
        self.assertIsNotNone(split)
        l_idx, r_idx, gap = split
        self.assertEqual(gap, 105_000)
        self.assertEqual(len(l_idx), 4)
        self.assertEqual(len(r_idx), 4)

        # Simulate diploid chromosomes with 20% frequency of linked (L=1, R=1) haplotype
        n = 1200
        h1 = (rng.random(n) < 0.20).astype(int)
        h2 = (rng.random(n) < 0.20).astype(int)
        z = h1 + h2
        p_minor = np.where(z == 2, 0.98, np.where(z == 1, 0.495, 0.01))
        obs = rng.random((n, 8)) < 0.85
        draws = np.where(obs, (rng.random((n, 8)) < p_minor[:, None]).astype(np.int8), -1).astype(np.int8)

        # Fit Left and Right completely separately (zero marker overlap)
        p_ref = np.full(4, 0.01)
        m_left = self.rec.fit_rare_cluster(draws[:600, l_idx], p_ref, max_k=1)
        m_right = self.rec.fit_rare_cluster(draws[:600, r_idx], p_ref, max_k=1)
        gamma_l, _ = self.rec.two_copy_posterior(draws[600:, l_idx], m_left)
        p_z0 = gamma_l[:, 0, 0]
        p_z1 = gamma_l[:, 0, 1] + gamma_l[:, 1, 0]
        p_z2 = gamma_l[:, 1, 1]
        p_right = self.rec.two_copy_carrier_posterior(draws[600:, r_idx], m_right)[:, 0]
        obs_r = (draws[600:, r_idx] >= 0).any(axis=1)

        # 4-marker Left block: posterior-weighted dosage pinning recovers monotonic cis lift
        pin4 = self.sw.dosage_phase_pinning_stats(p_z0, p_z1, p_z2, p_right, obs_r, thresh=0.80)
        self.assertGreaterEqual(pin4["mass_z2"], 15.0)
        self.assertTrue(pin4["w_monotonic"])
        self.assertGreater(pin4["wdelta_2_vs_1"], 0.15)
        self.assertGreater(pin4["wdelta_1_vs_0"], 0.30)

        # 8-marker Left block: strict hard-thresholded P(Z=2) >= 0.80 also clears with high power
        obs12 = rng.random((n, 12)) < 0.85
        draws12 = np.where(obs12, (rng.random((n, 12)) < p_minor[:, None]).astype(np.int8), -1).astype(np.int8)
        m_left8 = self.rec.fit_rare_cluster(draws12[:600, :8], np.full(8, 0.01), max_k=1)
        m_right4 = self.rec.fit_rare_cluster(draws12[:600, 8:], np.full(4, 0.01), max_k=1)
        gl8, _ = self.rec.two_copy_posterior(draws12[600:, :8], m_left8)
        gr4, _ = self.rec.two_copy_posterior(draws12[600:, 8:], m_right4)
        ez_r4 = (gr4[:, 0, 1] + gr4[:, 1, 0]) + 2.0 * gr4[:, 1, 1]
        or4 = (draws12[600:, 8:] >= 0).any(axis=1)
        pin8 = self.sw.dosage_phase_pinning_stats(
            gl8[:, 0, 0], gl8[:, 0, 1] + gl8[:, 1, 0], gl8[:, 1, 1], ez_r4, or4, thresh=0.80,
        )
        self.assertGreaterEqual(pin8["n_z2"], 10)
        self.assertTrue(pin8["monotonic"])
        self.assertGreater(pin8["delta_2_vs_1"], 0.40)
        self.assertGreater(pin8["delta_1_vs_0"], 0.50)

    def test_k2_exclusivity_separates_divergent_from_redundant(self):
        """Positive 3: K=2 audit distinguishes mutually exclusive regional haplotypes from co-occurring splits."""
        np = self.np
        rng = np.random.default_rng(1234)
        n = 600
        regions = np.where(np.arange(n) < 300, 0, 1)

        # Case A: Truly divergent exclusive haplotypes (h1 in region 0, h2 in region 1, never co-occurring)
        gamma_a = np.zeros((n, 3, 3), dtype=np.float64)
        r1_a = np.zeros(n)
        r2_a = np.zeros(n)
        for i in range(n):
            if regions[i] == 0 and rng.random() < 0.35:
                gamma_a[i, 0, 1] = 0.95; gamma_a[i, 0, 0] = 0.05; r1_a[i] = 1.0
            elif regions[i] == 1 and rng.random() < 0.35:
                gamma_a[i, 0, 2] = 0.95; gamma_a[i, 0, 0] = 0.05; r2_a[i] = 1.0
            else:
                gamma_a[i, 0, 0] = 1.0
        r1_a -= r1_a.mean(); r2_a -= r2_a.mean()
        res_a = self.sw.k2_exclusivity_stats(gamma_a, r1_a, r2_a, np.ones(n, dtype=bool), regions)
        self.assertEqual(res_a["class"], "divergent_exclusive")
        self.assertTrue(res_a["distinct_peak_regions"])
        self.assertLess(res_a["r_pc10"], -0.1)

        # Case B: Co-occurring / positively correlated haplotypes in same carriers
        gamma_b = np.zeros((n, 3, 3), dtype=np.float64)
        r1_b = np.zeros(n)
        r2_b = np.zeros(n)
        for i in range(n):
            if rng.random() < 0.20:
                gamma_b[i, 1, 2] = 0.95; gamma_b[i, 0, 0] = 0.05; r1_b[i] = 1.0; r2_b[i] = 1.0
            else:
                gamma_b[i, 0, 0] = 1.0
        r1_b -= r1_b.mean(); r2_b -= r2_b.mean()
        res_b = self.sw.k2_exclusivity_stats(gamma_b, r1_b, r2_b, np.ones(n, dtype=bool), regions)
        self.assertEqual(res_b["class"], "nested_or_cooccurring")
        self.assertGreater(res_b["r_pc10"], 0.5)


class SweepAuditArtifactTests(unittest.TestCase):
    """Stdlib-only structural integrity checks on the recorded Track 3 design and results."""

    def test_recorded_sweeps_json_matches_design_pin(self) -> None:
        from hashlib import sha256
        import json
        from pathlib import Path

        root = Path(__file__).resolve().parents[1]
        design = root / "audits" / "SWEEPS_DESIGN.md"
        results = root / "audits" / "sweeps.json"
        self.assertTrue(design.is_file())
        self.assertTrue(results.is_file())
        data = json.loads(results.read_text(encoding="utf-8"))
        self.assertEqual(data["design"]["sha256"], sha256(design.read_bytes()).hexdigest())
        self.assertEqual(data["scope"]["chroms"], list(range(1, 23)))
        self.assertEqual(data["scope"]["n_rare_clusters"], 3131)
        self.assertEqual(data["scope"]["n_local_combinations"], 919)
        self.assertEqual(data["scope"]["n_k2_clusters"], 73)
        self.assertEqual(data["module_s1_enrichment"]["n_loci_tier_a"], 50)
        self.assertEqual(data["module_s1_enrichment"]["n_loci_tier_b_uninspected"], 30)


if __name__ == "__main__":
    unittest.main()
