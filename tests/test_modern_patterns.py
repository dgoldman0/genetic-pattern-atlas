"""Check the phased modern search and transfer on supplied small arrays."""
from importlib.util import find_spec
import unittest


@unittest.skipUnless(find_spec("numpy"), "Numerical comparisons")
class ModernTests(unittest.TestCase):
    def test_polarity_duplicate_and_phase(self):
        import numpy as np
        from pattern_atlas.adapters.phase3 import align
        from pattern_atlas.models.constellations import modal_state
        grid = {10: (5, "A", "C"), 20: (7, "C", "A"), 30: (8, "A", "C")}
        bp = np.array([10, 20, 30, 30])
        _, cols, flip = align(grid, bp, np.arange(4), np.array(["A"]*4), np.array([["C", ""]]*4))
        self.assertEqual(cols.tolist(), [5, 7])
        self.assertEqual(flip.tolist(), [True, False])
        x = np.array([[[1, 1], [0, 1]], [[1, 0], [0, 1]]])
        state, codes = modal_state(x)
        self.assertEqual(state.tolist(), [1, 1])
        self.assertEqual(codes.tolist(), [[True, False], [False, True]])
        with self.assertRaises(ValueError):
            modal_state(x - 1)

    def test_groups_preserve_chromosome_and_stratum(self):
        import numpy as np
        from pattern_atlas.models.constellations import exchange, select_groups, mean_links, control_range
        v = np.arange(36)
        data = np.column_stack([v, v, v, v, v, np.ones(36)])
        chroms = np.array([1, 1, 2, 3, 4, 5])
        groups = select_groups(data, chroms, 3)
        self.assertEqual(groups, [[0, 2, 3, 4]])
        self.assertAlmostEqual(mean_links(data, groups[0]), 1.)
        out = exchange(data, chroms, v // 12, np.random.default_rng(9))
        np.testing.assert_array_equal(out[:, 0], out[:, 1])
        np.testing.assert_array_equal(out[:, 0]//12, v//12)
        self.assertFalse(control_range(.3, [.2, None])["exceeds"])
        self.assertFalse(control_range(-.1, [-.2])["exceeds"])

    def test_population_roles_and_marker_halves(self):
        import numpy as np
        from audits.modern_patterns import partition, templates
        labels = {str(i): str(i // 10) for i in range(50)}
        _, fit, train, test = partition(labels, sorted(labels))
        np.testing.assert_array_equal(fit.astype(int) + train + test, np.ones(50))
        self.assertEqual([sum(v) for v in [fit, train, test]], [10, 20, 20])
        phased = np.tile(np.array([0, 1]), (8, 50, 1))
        earlier = templates(np.arange(8)/16, phased, fit, False)[0][0]
        phased[:, ~fit] = 1
        later = templates(np.arange(8)/16, phased, fit, False)[0][0]
        self.assertEqual(earlier[0], 1.)
        np.testing.assert_array_equal(earlier[1], np.arange(8))
        np.testing.assert_array_equal(earlier[2], later[2])
        expanded = np.tile(np.array([0, 1]), (16, 50, 1))
        adjacent, counts = templates(np.arange(16)/32, expanded, fit, True)
        self.assertEqual(counts["eligible"], 1)
        np.testing.assert_array_equal(adjacent[0][1], np.arange(4, 12))
        first, _ = templates(np.arange(16)/32, expanded, fit, False)
        np.testing.assert_array_equal(first[0][1], [0, 1, 2, 3, 8, 9, 10, 11])

    def test_partial_states_and_joint_control(self):
        import numpy as np
        from pattern_atlas.models.constellations import agreement, exchange
        draws = np.array([[1, 1, -1, 0], [-1, -1, 0, -1], [-1, 1, 0, -1]])
        scores = agreement(draws, np.array([1, 0, 0, 0]), 2)
        np.testing.assert_allclose(scores, [2/3, np.nan, .5], equal_nan=True)
        values = np.column_stack([scores, scores * 2, np.arange(3)])
        out = exchange(values, np.array([4, 4, 1]), np.zeros(3), np.random.default_rng(10))
        np.testing.assert_allclose(out[:, 0] * 2, out[:, 1], equal_nan=True)
        with self.assertRaises(ValueError):
            agreement(draws + 1, np.array([0]*4), 2)

    def test_backward_gain_and_common_rows(self):
        import numpy as np
        from pattern_atlas.models.constellations import nominate, compare_extension, direct_score
        a = np.tile([0., 0., 1., 1.], 30)
        b = np.tile([0., 1., 0., 1.], 30)
        y = (a + b) / 2
        data = np.column_stack([a, a, y, y, b, b, b, y, -y])
        group = [0, 1, 2, 3]
        chrom = np.array([1, 2, 3, 4, 5, 5, 6, 4, 7])
        chosen = nominate(data, chrom, group, 80)
        extra = [w["window"] for w in chosen["winners"]]
        self.assertEqual(extra, [4, 6])
        self.assertEqual(chosen["positive"], 3)
        self.assertEqual(chosen["tested"], 4)
        earlier = data.copy()
        earlier[:40, 4] = np.nan
        measured = compare_extension(earlier, group, extra, 80)
        self.assertEqual(measured["n"], 80)
        self.assertAlmostEqual(measured["direct"], 2**(-.5))
        self.assertAlmostEqual(measured["extended"], 1.)
        self.assertAlmostEqual(measured["gain"], 1 - 2**(-.5))
        self.assertEqual(direct_score(earlier, group, 80)[0], 120)
        self.assertIsNone(compare_extension(earlier, group, extra, 81)["gain"])
        self.assertEqual(nominate(data, chrom, group, 121)["winners"], [])
        self.assertEqual(direct_score(np.ones_like(data), group, 80), (120, None))
        earlier[:, 4] = earlier[:, 6] = 1-b
        self.assertLess(compare_extension(earlier, group, extra, 80)["gain"], 0.)

    def test_freeze_before_loading_and_id_holds(self):
        from pathlib import Path
        from types import SimpleNamespace
        from audits.backward_patterns import definitions, run, screen, overlaps
        base = Path(__file__).resolve().parents[1] / "audits"
        wrong = SimpleNamespace(modern=base / "modern_first.json")
        with self.assertRaisesRegex(ValueError, "frozen modern"):
            run(wrong)
        records = definitions(base / "modern_patterns.json")
        self.assertEqual(len(records["groups"]), 3)
        self.assertEqual(len(records["counts"]), 22)
        self.assertEqual(sum(c["eligible"] for c in records["counts"]), 36)
        self.assertEqual(len({j for g in records["groups"] for j in g["windows"]}), 12)
        for g in records["groups"]:
            self.assertEqual(len({records["windows"][j]["chrom"] for j in g["windows"]}), 4)
            self.assertEqual(sum(g["by_population"].values()), g["complete"])
        people = [SimpleNamespace(master_id="AA", genetic_id="BB.SG")]
        for excluded in ("AA", "BB", "BB.SG"):
            with self.assertRaises(ValueError):
                screen(people, {excluded})
        screen(people, {"C"})
        self.assertTrue(overlaps((1, 10, 30), (1, 30, 45)))
        self.assertFalse(overlaps((1, 10, 30), (2, 10, 30)))

    def test_full_search_and_support_gates(self):
        import numpy as np
        from audits.backward_patterns import evaluate, qualifies
        x = np.tile([0., 0., 1., 1.], 40)
        y = np.tile([0., 1., 0., 1.], 40)
        values = np.column_stack([x, x, (x+y)/2, (x+y)/2, y, y])
        batches = {(role, h): (values.copy(), np.zeros(len(x), int))
                   for role in ("discovery", "replication") for h in range(5)}
        batches["replication", 0][0][:100, 4] = np.nan
        batches["discovery", 2][0][:, 5] = np.nan
        windows = [dict(chrom=i+1) for i in range(6)]
        groups = [dict(windows=[0, 1, 2, 3], validation=.1)]
        direct, changes = evaluate(batches, windows, groups, trials=4)
        self.assertEqual([r["n"] for r in direct], [160]*5)
        self.assertEqual(changes[0]["score"]["n"], 60)
        self.assertIsNone(changes[0]["score"]["gain"])
        self.assertIsNone(changes[1]["score"])
        self.assertEqual(changes[1]["matched"]["nominated"], 0)
        self.assertAlmostEqual(changes[2]["score"]["extended"], 1.)
        self.assertFalse(changes[0]["informative"])
        valid = dict(score=dict(extended=.15), matched=dict(exceeds=True), shuffled=dict(exceeds=True))
        self.assertTrue(qualifies(.1, dict(controls=dict(exceeds=True)), valid))
        self.assertFalse(qualifies(.1, dict(controls=dict(exceeds=False)), valid))
        self.assertFalse(qualifies(0., dict(controls=dict(exceeds=True)), valid))


class RecordedBackwardTests(unittest.TestCase):
    def test_saved_denominators_and_controls(self):
        from hashlib import sha256
        import json
        from pathlib import Path

        folder = Path(__file__).resolve().parents[1] / "audits"
        first = json.loads((folder / "modern_first.json").read_text())
        modern = (folder / "modern_patterns.json").read_bytes()
        frozen = json.loads(modern)
        report = json.loads((folder / "backward_patterns.json").read_text())
        self.assertEqual(sha256(modern).hexdigest(), report["pins"]["modern"])
        self.assertEqual(first["pins"], frozen["pins"])
        self.assertEqual([w["chrom"] for w in first["windows"]], [21])
        self.assertEqual(first["unfilled"], 3)
        self.assertEqual(first["sample"], frozen["sample"])
        self.assertEqual(first["aligned"], frozen["aligned"])
        self.assertEqual(sum(first["aligned"]), 125036)
        self.assertEqual([sum(frozen["sample"][r].values()) for r in
                          ("fit", "select", "validate")], [291, 567, 541])
        self.assertEqual([sum(row["n"] for row in report["supports"] if row["role"] == name)
                          for name in ("discovery", "replication")], [8273, 1853])
        self.assertEqual([g["complete"] for g in frozen["groups"]], [170, 116, 115])

        def check(score, control):
            self.assertEqual(control["attempts"], 99)
            self.assertTrue(0 <= control["evaluable"] <= 99)
            self.assertEqual(bool(control["evaluable"]), bool(control["limits"]))
            if control["limits"]:
                self.assertEqual(sorted(control["limits"]), control["limits"])
            passed = (control["evaluable"] == 99 and score is not None
                      and score > 0 and score > control["limits"][2])
            self.assertEqual(control["exceeds"], passed)
            return passed

        for g in frozen["groups"]:
            self.assertFalse(check(g["validation"], g["controls"]))
        direct = {(r["period"], r["rank"]): r for r in report["direct"]}
        self.assertEqual(len(direct), 15)
        for r in direct.values():
            self.assertEqual(r["n"] >= 80, r["r"] is not None)
            self.assertFalse(check(r["r"], r["controls"]))
        self.assertEqual(sum(r["controls"]["evaluable"] == 99 for r in direct.values()), 6)
        self.assertEqual(sum(r["r"] is not None for r in direct.values()), 14)
        self.assertEqual(len(report["changes"]), 12)
        gains = []
        for r in report["changes"]:
            score = r["score"]
            earlier = direct[r["earlier"], r["rank"]]
            self.assertLessEqual(score["n"], earlier["n"])
            self.assertEqual(score["n"] >= 80, score["gain"] is not None)
            if score["gain"] is not None:
                self.assertAlmostEqual(score["gain"], score["extended"] - score["direct"])
                gains.append(score["gain"])
            indices = frozen["groups"][r["rank"]-1]["windows"] + [
                w["window"] for w in r["nomination"]["winners"]]
            self.assertEqual(len({frozen["windows"][j]["chrom"] for j in indices}), 6)
            self.assertFalse(check(score["gain"], r["matched"]))
            self.assertFalse(check(score["gain"], r["shuffled"]))
            self.assertLess(r["shuffled"]["evaluable"], 99)
            self.assertFalse(r["informative"])
        self.assertEqual((len(gains), sum(g > 0 for g in gains)), (6, 5))
        region = report["regional"]
        self.assertEqual((region["aligned"], region["recipients"]), (2462, 2736))
        self.assertEqual(region["selected"]["people"], 234)
        self.assertEqual(len(region["all_windows"]["west_intersections"]), 1)
        self.assertEqual(len(region["selected"]["windows"]), 12)
        for group in region["groups"]:
            self.assertEqual(sum(group["distinct_chromosomes_per_person"].values()), group["people"])
            self.assertNotIn("4", group["distinct_chromosomes_per_person"])
