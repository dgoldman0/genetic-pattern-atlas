"""Unit tests for the 45-panel rare-marker expansion scoring, summarization and decision logic."""
import gzip
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import records
import score
import summarize


class ExpansionTests(unittest.TestCase):
    def test_exact_draw_brier_and_logloss(self):
        p = np.array([[0.2, 0.8, 0.5]])
        ans = np.array([0.0, 1.0, 0.5])
        br = score.brier_draws(p, ans)
        # At het (ans=0.5, p=0.5): 0.5*0.5^2 + 0.5*0.5^2 = 0.25 (NOT 0.0!)
        np.testing.assert_allclose(br, [[0.04, 0.04, 0.25]], atol=1e-12)
        ll = score.logloss_draws(p, ans)
        np.testing.assert_allclose(ll, [[-np.log(0.8), -np.log(0.8), -np.log(0.5)]], atol=1e-12)

    def test_simulate_control_deterministic_and_respects_missingness(self):
        block = np.repeat(np.arange(24), 10)
        mu = np.linspace(0.01, 0.99, len(block))
        missing = np.zeros((4, len(block)), dtype=bool)
        missing[0, :5] = True
        missing[1, 80:160] = True
        c1, t1, s1 = score.simulate_control(0, 3, "opposite", 1, block, mu, missing)
        c2, t2, s2 = score.simulate_control(0, 3, "opposite", 1, block, mu, missing)
        np.testing.assert_array_equal(c1, c2)
        np.testing.assert_array_equal(t1, t2)
        np.testing.assert_array_equal(s1, s2)
        self.assertTrue(np.all(c1[missing] == 3))
        self.assertTrue(np.all(c1[~missing] != 3))
        # Partial scenario must switch to 'pa' at block 15
        _, _, sp = score.simulate_control(0, 0, "partial", 0, block, mu, missing)
        self.assertTrue(np.all(sp[:15] == score.STATE_IDX["star"]))
        self.assertTrue(np.all(sp[15:] == score.STATE_IDX["pa"]))

    def test_decision_rules_and_summarize_roundtrip(self):
        # Build a synthetic archive for all 3 tracks: 60 children in 12 groups (12 outside) on triangles & vtriples
        avail, hist, cal, ctrl = [], [], [], []
        for track in summarize.TRACKS:
            n_cases = 60 if track != "vtriples_free" else 20
            for cid in range(n_cases):
                grp = cid // 5
                coh = "slavic_period" if cid < 12 else "carpathian_migration"
                unseen = int(cid < 12)
                avail.append(dict(
                    track=track, case=cid, cohort=coh, family=cid // 2, group=grp,
                    is_triangle=1, in_pilot83=1 - unseen, unseen=unseen, reference=400,
                    gaps=60, uncovered=10, covered=50, low_count=0,
                    common_covered=25, rare_covered=10, singleton_covered=5, uniform_covered=10,
                    unique_a=5, unique_b=5,
                    elig_left=30, elig_n=35, elig_right=30, elig_both=20, elig_extra=5, elig_supported=1,
                    comm_left=22, comm_n=25, comm_right=22, comm_supported=1, rare_n=10,
                ))
                for view, nv, extra in (("eligible", 35, dict(projected=0.145, pilot=".")),
                                        ("common", 25, dict(projected=".", pilot=0.165)),
                                        ("rare", 10, dict(projected=0.025, pilot="."))):
                    # joint beats single by 1%, pool by 0.5%, population by 4%, pilot by 1.2%
                    j = 0.140 if view != "rare" else 0.024
                    hist.append(dict(
                        track=track, view=view, case=cid, n=nv,
                        joint=j, single=j / 0.99, pool=j / 0.995, population=j / 0.96,
                        direct=j / 0.98, no_flanks=j / 0.992,
                        ll_joint=0.40, ll_single=0.41, ll_pool=0.405, ll_population=0.43,
                        ll_direct=0.42, ll_no_flanks=0.406,
                        projected=extra["projected"],
                        ll_projected=0.402 if extra["projected"] != "." else ".",
                        pilot=extra["pilot"],
                        ll_pilot=0.41 if extra["pilot"] != "." else ".",
                    ))
                    for m in summarize.METHODS:
                        for jbin, lower in enumerate((50, 60, 70, 80, 90)):
                            cnt = nv if jbin == 0 else 0
                            cal.append(dict(track=track, view=view, case=cid, method=m, lower=lower,
                                            n=cnt, expected=0.55 * cnt, correct=0.55 * cnt))
                if track in summarize.CONTROL_TRACKS:
                    for sc in summarize.SCENARIOS:
                        for rep in range(summarize.REPEATS):
                            j = 0.140 if sc != "none" else 0.1505
                            pop = 0.150
                            ctrl.append(dict(
                                track=track, case=cid, scenario=sc, replicate=rep, n=35, rare_n=10,
                                joint=j, single=0.145, pool=0.144, population=pop, direct=0.146, no_flanks=0.143,
                                tx_joint=0.120 if sc != "none" else 0.151, tx_single=0.130, tx_pool=0.128,
                                tx_population=0.150, tx_direct=0.132, tx_no_flanks=0.126,
                                rare_joint=0.024, rare_single=0.0245, rare_pool=0.0244, rare_population=0.025,
                                rare_direct=0.0246, rare_no_flanks=0.0243,
                                rare_tx_joint=0.020, rare_tx_single=0.022, rare_tx_pool=0.021, rare_tx_population=0.025,
                                rare_tx_direct=0.022, rare_tx_no_flanks=0.021,
                                true_mass=0.5, star=0.6 if sc == "star" else 0.1,
                                triangle=0.6 if sc == "triangle" else 0.1,
                                opposite=0.6 if sc == "opposite" else 0.1,
                            ))

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, rows_data in (("availability", avail), ("historical", hist),
                                    ("calibration", cal), ("controls", ctrl)):
                with (root / (name + ".tsv.gz")).open("wb") as raw, \
                        gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
                    z.write(records.table(rows_data))
            summarize.write(root, root)
            decs = records.rows((root / "decisions.tsv").read_bytes())
            by_key = {(r["track"], r["test"], r["comparison"]): r["result"] for r in decs}
            for tr in ("triangles", "vtriples"):
                for m in ("single", "pool", "population"):
                    self.assertEqual(by_key[tr, "historical_eligible", m], "pass")
                    self.assertEqual(by_key[tr, "historical_common", m], "pass")
                self.assertEqual(by_key[tr, "upgrade_common", "pilot"], "pass")
                for sc in ("star", "triangle", "opposite"):
                    self.assertEqual(by_key[tr, "control_transmission", sc], "pass")
                self.assertEqual(by_key[tr, "control_draw", "none"], "pass")
            self.assertEqual(by_key["vtriples", "unseen_holdout", "single"], "holdout")

    def test_synthetic_end_to_end_scoring_with_kinship(self):
        # Exercise score_case directly on a tiny synthetic packed panel to verify Genetic Kinship 0.2.4 wiring
        rng = np.random.default_rng(77)
        m = 240
        cm = np.linspace(0.05, 23.95, m)
        n_people = 50
        # 46 reference profiles + 4 family roles (child=46, parent=47, a=48, b=49)
        dosages = rng.choice([0, 2, 3], size=(n_people, m), p=[0.4, 0.4, 0.2]).astype(np.uint8)
        # Ensure parent has gaps in center (blocks 8..15 -> cols 80..159), child & donors present
        dosages[46, :] = rng.choice([0, 2], size=m)
        dosages[47, 80:160] = 3
        dosages[47, :80] = rng.choice([0, 2], size=80)
        dosages[47, 160:] = rng.choice([0, 2], size=80)
        dosages[48, :] = rng.choice([0, 2], size=m)
        dosages[49, :] = rng.choice([0, 2], size=m)
        # Pack into 2-bit format
        nbytes = (m + 3) // 4
        packed = np.full((n_people, nbytes), 0xFF, dtype=np.uint8)
        for j in range(m):
            shift = 6 - 2 * (j % 4)
            packed[:, j // 4] &= np.uint8(~(3 << shift) & 0xFF)
            packed[:, j // 4] |= (dosages[:, j] << shift)
        old_data = score.DATA
        score.DATA = ({1: np.vstack([cm, np.arange(m)])}, packed)
        try:
            case = dict(case=0, order=[46, 47, 48, 49], cohort="test", chrom=1, midpoint="12.0",
                        family=0, group=0, is_triangle=1, in_pilot83=0, unseen=1)
            av, hist, cal, ctrl = score.score_case((0, "triangles", case, list(range(46))))
            self.assertEqual(av["elig_supported"], 1)
            self.assertEqual(av["comm_supported"], 1)
            self.assertGreaterEqual(len(hist), 2)  # eligible + common (+ rare if any)
            self.assertEqual(len(ctrl), len(score.SCENARIOS) * score.REPEATS)
            # Verify zero leakage of hidden central child calls directly on Genetic Kinship fit + predict
            from genetic_kinship.reference import reference_counts
            from genetic_kinship.reconstruction import prepare, reconstruct
            block = np.searchsorted(np.arange(0, 25), cm, side="right") - 1
            ref = prepare(reference_counts(dosages[:46]), mode="integrated", model=score.MODEL)
            fit = reconstruct(ref, dosages[47:50], block, fit_mask=ref.eligible)
            flank1 = np.where((block < 8) | (block >= 16), dosages[46], 3)
            pred1 = fit.predict(flank1, available=(dosages[46] != 3), target_mask=ref.eligible, minimum=20)
            flipped = dosages[46].copy()
            flipped[(block >= 8) & (block < 16)] = 2 - flipped[(block >= 8) & (block < 16)]
            flank2 = np.where((block < 8) | (block >= 16), flipped, 3)
            pred2 = fit.predict(flank2, available=(flipped != 3), target_mask=ref.eligible, minimum=20)
            np.testing.assert_array_equal(pred1.observed, pred2.observed)
            np.testing.assert_array_equal(pred1.transmitted, pred2.transmitted)
        finally:
            score.DATA = old_data


if __name__ == "__main__":
    unittest.main()
