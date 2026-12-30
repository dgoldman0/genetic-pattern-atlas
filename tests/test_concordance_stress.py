"""Structural and numerical checks for the paired-history experiment."""
from __future__ import annotations

from importlib.util import find_spec
from itertools import combinations
import unittest


@unittest.skipUnless(find_spec("numpy"), "NumPy is needed for synthetic histories")
class StressTests(unittest.TestCase):
    def setUp(self):
        import numpy as np
        from audits import concordance_stress as study
        from pattern_atlas.models import association_graph as graph
        self.np, self.study, self.graph = np, study, graph

    def test_same_conditional_marginals_and_graded_effect(self):
        np, study = self.np, self.study
        n = 30000
        rng = np.random.default_rng(31)
        u = rng.random((n, 20))
        for i in range(3):
            data = []
            for case in ("replacement", "moderate", "strong"):
                y = study.latent(case, np.arange(n) % 5, np.full(n, i), u)
                np.testing.assert_allclose(y[:, :4].mean(0), [.04+.24*i]*2 + [.10+.04*i]*2, atol=.011)
                data.append(np.corrcoef(y.T)[0, 1])
            np.testing.assert_allclose(data, [0, .34, .84], atol=.04)

    def test_parity_and_equal_association(self):
        np, study = self.np, self.study
        # Full factorial first three bits. Every pair count is fixed.
        u = np.zeros((160, 20))
        u[:, :3] = (np.arange(160)[:, None] >> np.arange(3)) % 2
        pair_counts = []
        for h in (0, 4):
            y = study.latent("parity", np.full(160, h), np.zeros(160), u)[:, :4].astype(int)
            self.assertEqual((1-2*y).prod(axis=1).mean(), 1 if h == 0 else -1)
            self.assertEqual(study.winner(y.T), -1)
            pair_counts.append(y.T @ y)
        np.testing.assert_array_equal(*pair_counts)
        u[:, 13] = np.arange(160) % 2
        y = study.latent("equal", np.zeros(160), np.zeros(160), u)
        self.assertEqual(study.winner(y[:, :4].T), -1)
        self.assertEqual(self.graph.reconstruct([(y.astype(float), y.astype(float))])[0], [((0,1,2,3),)])

    def test_group_transitions_and_missing_gap(self):
        np, study, graph = self.np, self.study, self.graph
        from pattern_atlas.components import CatalogMember
        from pattern_atlas.history import Catalog
        names = [str(i) for i in range(12)]
        catalog = Catalog("0"*64, {m: CatalogMember((i % 6)+1, (m,)) for i, m in enumerate(names)})
        x = np.random.default_rng(128).normal(size=(4096, 12))
        blocks = [(x, x[::-1])]*5
        for case in ("turnover", "branching", "fusion", "reassembly", "strong"):
            perm = np.random.default_rng(89).permutation(12)
            groups, truth = study.mapped_history(case, perm)
            recovered = [graph.maximal_groups([e for g in gs for e in combinations(g, 2)]) for gs in groups]
            self.assertEqual(recovered, groups)
            self.assertEqual(graph.transitions(recovered, blocks), truth)
            study.validate_graph(catalog, names, recovered, truth)
            if case == "reassembly":
                gap = blocks.copy()
                gap[2] = (x[:0], x[:0])
                self.assertFalse(any(e[0] == "reassembly" for e in graph.transitions(groups, gap)))
            if case == "turnover":
                self.assertTrue(set(groups[0][0]).isdisjoint(groups[-1][0]))
        self.assertEqual(graph.transitions([(study.DAUGHTERS[0],), study.DAUGHTERS], blocks[:2]),
                         (("continuation", 0, (study.CORE,), 1, (study.CORE,)),))

    def test_masked_edges_match_scalar(self):
        np, graph = self.np, self.graph
        rng = np.random.default_rng(33)
        for n in (0, 79, 100, 400):
            x = rng.normal(size=(2, n, 12))
            x[:, :, 1:4] += x[:, :, :1]
            x[rng.random(x.shape) < .19] = np.nan
            expect = []
            for i, j in combinations(range(12), 2):
                a, b = [graph.supported(y, i, j) for y in x]
                if a and b and a.z >= 3 and b.z >= 1.5:
                    expect.append((i,j))
            self.assertEqual(graph.replicated_edges(*x), expect)

    def test_independent_blocks_and_replayed_shuffles(self):
        np, study = self.np, self.study
        n = 320
        bank = [dict(theta=np.array([[.1]*24, [.95]*24])) for _ in range(12)]
        train = np.arange(n) < n//2
        mask = np.ones((n,12,24), bool)
        mask[:, :, :12] = False
        draws, panels = study.emissions(bank, mask, train, study.seeded("roles"))
        self.assertTrue(np.isnan(panels["sparse"][0][:, train]).all())
        self.assertTrue(np.isfinite(panels["sparse"][0][:, ~train]).all())
        self.assertTrue(np.isnan(panels["same"][0]).all())
        self.assertEqual(draws.shape, (2,n,12,24))
        strata = np.arange(n) % 5
        a = study.shuffle_indices(strata, 405)
        self.assertTrue(np.all(strata[a] == strata))
        np.testing.assert_array_equal(a, study.shuffle_indices(strata, 405))
        self.assertEqual(len({tuple(row) for row in a.reshape(-1,n)}), 64)

    def test_current_adjustment_and_fixed_question(self):
        np, study = self.np, self.study
        rng = study.seeded("test")
        n = 500
        noise = rng.normal(size=(n, 4))
        x = (np.repeat(rng.normal(size=(n, 2)), 2, axis=1) + .1*noise).T
        orders = [study.shuffle_indices(np.zeros(n), i) for i in (22,23)]
        y = study.quartet(x, x, np.arange(n) % 50, orders, 20)
        self.assertTrue(y["transfer"])
        y = study.quartet(np.tile(x[:1], (4, 1)), x, np.arange(n) % 50, orders, 20)
        self.assertEqual(y["early"], -1)
        self.assertIsNone(y["chosen"])
        self.assertGreater(y["fixed"], .7)

    @unittest.skipUnless(find_spec("adaptive_kinship"), "Discovery projection required")
    def test_projection_on_changed_observed_markers(self):
        np = self.np
        from pattern_atlas.models.baselines import PCAModel
        from pattern_atlas.research.overlay import build_overlay
        rng = np.random.default_rng(200)
        v = np.linalg.qr(rng.normal(size=(40, 5)))[0]
        model = PCAModel(np.arange(40), np.full(40,.5), np.full(40,.5), v, np.ones(5), np.ones(5), ())
        bg = rng.integers(0, 2, (3, 64, 40), dtype=np.int8)
        bg[:, :2, :10] = -1
        overlays, err = build_overlay(model, np.arange(40), bg, [np.arange(10), np.arange(50,60)], keep=3)
        self.assertLess(err, 1e-10)
        a,b = overlays
        zeros = np.zeros((64,10))
        source = np.arange(64) % 3
        out = a.project(source, zeros)
        self.assertFalse(np.allclose(out, a.project(source, zeros+1)))
        np.testing.assert_array_equal(b.project(source, zeros), b.project(source, zeros+1))
        np.testing.assert_array_equal(out[:2], a.project(source, zeros+1)[:2])


class DecisionTests(unittest.TestCase):
    def test_qualification_and_abstentions(self):
        from audits.verify_concordance_stress import paired_decision
        x = [True]*128
        y = [False]*16 + [True]*112
        self.assertEqual(paired_decision(x, y, [6, 0])["decision"], "material_loss")
        self.assertEqual(paired_decision(x, y, [0, 7])["decision"], "withhold_for_false_transfers")
        self.assertEqual(paired_decision(y, x, [1])["decision"], "material_loss_not_established")
        self.assertEqual(paired_decision([False]*128, y, [0])["decision"], "inconclusive_ideal_recovery")

    def test_false_ends_and_joint_parents(self):
        from audits.verify_concordance_stress import structure
        groups = [[[0,1,2,3],[0,1,4,5]], [[0,1,2,3,4,5]], [], [], []]
        item = dict(groups=groups, events=[["fusion",0,groups[0],1,groups[1]]])
        nodes, events = structure(item)
        self.assertEqual((len(nodes),len(events)), (3,1))
        item["events"][0][2] = [groups[0][0]]
        with self.assertRaisesRegex(ValueError, "arity"):
            structure(item)
        item["events"][0][2] = [groups[0][0],[0,1,2,5]]
        with self.assertRaisesRegex(ValueError, "endpoint"):
            structure(item)

    def test_archived_families_and_histories(self):
        from hashlib import sha256
        import json
        from pathlib import Path
        from audits.verify_concordance_stress import interval

        folder = Path(__file__).resolve().parents[1] / "audits"
        summary = json.loads((folder / "concordance_stress.json").read_bytes())
        design = (folder / "CONCORDANCE_STRESS_DESIGN.md").read_bytes()
        self.assertEqual(summary["inputs"]["design_sha256"], sha256(design).hexdigest())
        self.assertEqual(summary["stage"], "evaluation")
        self.assertEqual(summary["replicates"], 128)
        self.assertEqual(list(map(sum, summary["inputs"]["horizon_counts"])), [8273, 1853])
        counts = {"population": (0, 0), "replacement": (0, 0), "reassembly": (4, 3),
                  "branching": (8, 6), "fusion": (7, 5)}
        for case, levels in summary["comparison"].items():
            nodes, edges = counts.get(case, (5, 4))
            self.assertEqual(set(levels), set(summary["levels"]))
            for level, methods in levels.items():
                self.assertEqual(set(methods), set(summary["modes"]))
                for mode, d in methods.items():
                    with self.subTest(case=case, level=level, mode=mode):
                        self.assertEqual(d["nodes_correct"] + d["nodes_missed"], nodes*128)
                        self.assertEqual(d["events_correct"] + d["events_missed"], edges*128)
                        self.assertEqual(d["nominated"] + d["early_inadequate"] + d["early_close"], 128)
                        self.assertEqual(d["repeat"]+d["disagree"]+d["late_close"]+d["late_inadequate"],
                                         d["nominated"])
                        self.assertEqual(d["target_interval"], interval(d["target_success"], 128))
                        self.assertEqual(d["target_success"] - methods["current"]["target_success"],
                                         d["only_this"] - d["only_current"])
                        if case == "refuge":
                            self.assertEqual(d["reassembly_extra"], 0)
