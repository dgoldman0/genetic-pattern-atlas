"""Unit tests for multi-contributor carrier search model, summary and audit invariants."""
import itertools
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import model
import score
import summarize


class CarrierModelTests(unittest.TestCase):
    def test_hmm_exact_matches_bruteforce_and_no_saturation(self):
        rng = np.random.default_rng(1234)
        B = 8
        llr = rng.normal(0.4, 1.5, size=(3, B))
        stay, prior = 0.90, 0.50
        post, full_lo = model.hmm_smooth_2state(llr, stay=stay, prior=prior)

        t11 = stay + (1.0 - stay) * prior
        t10 = (1.0 - stay) * (1.0 - prior)
        t01 = (1.0 - stay) * prior
        t00 = stay + (1.0 - stay) * (1.0 - prior)
        T = np.array([[t00, t01], [t10, t11]])
        p0 = np.array([1.0 - prior, prior])

        for row in range(3):
            log_paths = []
            all1_lp = None
            post_num = np.zeros(B)
            for bits in itertools.product((0, 1), repeat=B):
                lp = np.log(p0[bits[0]]) + (llr[row, 0] if bits[0] else 0.0)
                for b in range(1, B):
                    lp += np.log(T[bits[b - 1], bits[b]]) + (llr[row, b] if bits[b] else 0.0)
                if all(bits):
                    all1_lp = lp
                else:
                    log_paths.append(lp)
                post_num += np.array(bits) * np.exp(lp)
            log_not1 = np.logaddexp.reduce(log_paths)
            log_z = np.logaddexp(all1_lp, log_not1)
            self.assertAlmostEqual(full_lo[row], all1_lp - log_not1, places=11)
            np.testing.assert_allclose(post[row], post_num / np.exp(log_z), atol=1e-11)

        # Extreme positive scores must not saturate at ~27.6 (as float64 log_z - log_all1 does)
        extreme = np.full((2, 16), 35.0)
        extreme[1] = 36.0
        _, ext_lo = model.hmm_smooth_2state(extreme, stay=0.90, prior=0.50)
        self.assertTrue(np.all(np.isfinite(ext_lo)))
        self.assertGreater(ext_lo[0], 36.5)
        self.assertAlmostEqual(ext_lo[1] - ext_lo[0], 1.0, places=6)

    def test_mixed_copy_downweights_outlier_and_recovers_carrier(self):
        rng = np.random.default_rng(2026)
        n_blocks, M = 16, 640
        block = np.repeat(np.arange(n_blocks), M // n_blocks)
        mu = rng.uniform(0.03, 0.50, size=M)
        var = mu * (1.0 - mu) * 0.015 + 1e-4
        is_rare = mu < 0.05

        X = (rng.random(M) < mu).astype(np.uint8)
        Y = (rng.random(M) < mu).astype(np.uint8)

        def mk(c0, c1, obs_p=0.75):
            a = np.where(rng.integers(0, 2, size=M) == 0, c0, c1)
            return np.where(rng.random(M) < obs_p, 2 * a, 3).astype(np.uint8)

        # 3 on X, 1 half-X, 1 opposite-copy intruder on Y
        contribs = [
            mk(X, (rng.random(M) < mu).astype(np.uint8)),
            mk(X, (rng.random(M) < mu).astype(np.uint8)),
            mk(X, (rng.random(M) < mu).astype(np.uint8)),
            mk(np.where(block < 8, X, (rng.random(M) < mu).astype(np.uint8)), (rng.random(M) < mu).astype(np.uint8)),
            mk(Y, (rng.random(M) < mu).astype(np.uint8)),
        ]
        c_dos = np.vstack(contribs)
        carrier = mk(X, (rng.random(M) < mu).astype(np.uint8))
        opp = mk(Y, (rng.random(M) < mu).astype(np.uint8))
        decoys = np.vstack([mk((rng.random(M) < mu).astype(np.uint8), (rng.random(M) < mu).astype(np.uint8)) for _ in range(25)])
        t_dos = np.vstack([carrier[None, :], opp[None, :], decoys])

        scores, diag = model.score_locus(c_dos, t_dos, block, n_blocks, mu, var, is_rare)
        self.assertGreater(scores["pattern_hmm"][0], scores["pattern_hmm"][2:].max())
        self.assertGreater(scores["pattern_hmm"][0], scores["pattern_hmm"][1])
        self.assertLess(diag["min_contrib_w"], 0.35)

    def test_complementary_blocks_beat_single_pair(self):
        rng = np.random.default_rng(7777)
        n_blocks, M = 16, 640
        block = np.repeat(np.arange(n_blocks), M // n_blocks)
        mu = rng.uniform(0.05, 0.50, size=M)
        var = mu * (1.0 - mu) * 0.015 + 1e-4
        is_rare = mu < 0.05
        X = (rng.random(M) < mu).astype(np.uint8)

        def mk(c0, c1, obs_p=0.80):
            a = np.where(rng.integers(0, 2, size=M) == 0, c0, c1)
            return np.where(rng.random(M) < obs_p, 2 * a, 3).astype(np.uint8)

        c_full = np.vstack([mk(X, (rng.random(M) < mu).astype(np.uint8)) for _ in range(4)])
        c_comp = score.apply_complementary_masks(c_full, block, n_blocks)
        # No single contributor spans more than 6 blocks
        for i in range(4):
            covered_blocks = set(block[c_comp[i] != 3].tolist())
            self.assertLessEqual(len(covered_blocks), score.COMP_WIDTH_CM)

        carrier = mk(X, (rng.random(M) < mu).astype(np.uint8))
        half_c = mk(np.where(block < 8, X, (rng.random(M) < mu).astype(np.uint8)), (rng.random(M) < mu).astype(np.uint8))
        decoys = np.vstack([mk((rng.random(M) < mu).astype(np.uint8), (rng.random(M) < mu).astype(np.uint8)) for _ in range(20)])
        scores, _ = model.score_locus(c_comp, np.vstack([carrier[None, :], half_c[None, :], decoys]), block, n_blocks, mu, var, is_rare)
        self.assertGreater(scores["pattern_hmm"][0], scores["pattern_hmm"][2:].max())
        self.assertGreater(scores["pattern_hmm"][0], scores["pattern_hmm"][1])

    def test_sparse_mask_respects_existing_low_coverage(self):
        rng = np.random.default_rng(42)
        low_row = np.where(rng.random(200) < 0.14, 2, 3).astype(np.uint8)
        ref_pres = rng.random((20, 200)) < 0.25
        ref_rates = ref_pres.mean(axis=1)
        kept = score.apply_sparse_mask(low_row, ref_pres, ref_rates, np.random.default_rng(1))
        np.testing.assert_array_equal(kept, low_row)

        hi_row = np.where(rng.random(200) < 0.75, 2, 3).astype(np.uint8)
        thinned = score.apply_sparse_mask(hi_row, ref_pres, ref_rates, np.random.default_rng(1))
        self.assertLess((thinned != 3).mean(), 0.35)
        self.assertTrue(np.all(thinned[hi_row == 3] == 3))

    def test_summarize_loco_and_outputs_roundtrip(self):
        with TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            avail, hist, ctrl = [], [], []
            for idx in range(20):
                comp = f"C{idx % 5}"
                coh = "carpathian_migration" if idx < 10 else "slavic_period"
                avail.append(dict(
                    track="clique_carriers", regime="observed", case=idx, target=f"T{idx}",
                    cohort=coh, component=comp, chrom=1, start_cm="0.0", end_cm="16.0",
                    k_contrib=4, prior_edges=4, contrib_density="1.000000", n_elig=200,
                    n_common=150, n_rare=50, target_obs=120, contrib_obs_med="130.0",
                    ref_n=100, search_n=100, same_site_n=5, supported=1,
                ))
                for m in model.METHODS:
                    boost = 3.0 if m.startswith("pattern") else 1.5
                    hist.append(dict(
                        track="clique_carriers", regime="observed", case=idx, target=f"T{idx}",
                        cohort=coh, component=comp, k_contrib=4, prior_edges=4,
                        contrib_density="1.000000", search_n=100, same_site_n=5, method=m,
                        score=f"{boost + 0.1 * idx:.8f}", rank=1 if boost > 2.0 else 3,
                        max_decoy=f"{1.0 + 0.05 * idx:.8f}", max_same_site="0.80000000",
                        half_score="0.90000000", p78_score="1.20000000",
                        mean_w="0.950000", min_contrib_w="0.900000",
                    ))
                    for reg in ("observed", "mixed_copy"):
                        ctrl.append(dict(
                            regime=reg, case=idx, cohort=coh, component=comp, search_n=100,
                            method=m, score=f"{boost + 0.1 * idx:.8f}", rank=1 if boost > 2.0 else 2,
                            max_decoy=f"{1.0 + 0.05 * idx:.8f}", opp_score="0.10000000",
                            half_score="0.80000000", p78_score="1.10000000",
                        ))
            score.write_tsv_gz(tdir / "availability.tsv.gz", avail)
            score.write_tsv_gz(tdir / "historical.tsv.gz", hist)
            score.write_tsv_gz(tdir / "controls.tsv.gz", ctrl)

            out = tdir / "out"
            tables = summarize.write(tdir, out)
            for name in summarize.OUTPUTS:
                self.assertTrue((out / f"{name}.tsv").exists())
            self.assertEqual(len(tables["archives"]), 3)
            # With only 20 targets (< 60 adequacy floor), historical gates must be unresolved
            g1 = next(r for r in tables["decisions"] if r["gate"] == "gate1_vs_max_pair")
            self.assertEqual(g1["status"], "unresolved")


if __name__ == "__main__":
    unittest.main()
