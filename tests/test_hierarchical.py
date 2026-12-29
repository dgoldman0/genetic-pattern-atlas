"""Unit tests for pattern_atlas.models.hierarchy (self-nesting pattern DAG & internal transitions)."""
from __future__ import annotations

import unittest

try:
    import numpy as np
    from pattern_atlas.models import correlations
    from pattern_atlas.models import hierarchy as hier
    HAS_NUMPY = True
except ImportError:
    HAS_NUMPY = False


def _pair_mats_from_signals(
    signals_by_h: list[np.ndarray],
    obs_by_h: list[np.ndarray],
    chroms: np.ndarray,
) -> tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    z_list, w_list, zs_list = [], [], []
    for sig, obs in zip(signals_by_h, obs_by_h, strict=True):
        std = correlations.standardize_residuals(sig, obs)
        zeta, w, z = correlations.epoch_pair_correlations(std, obs, chroms)
        z_list.append(zeta)
        w_list.append(w)
        zs_list.append(z)
    return z_list, w_list, zs_list


@unittest.skipUnless(HAS_NUMPY, "NumPy required for hierarchy tests")
class PatternHierarchyTests(unittest.TestCase):
    def test_catalog_family_split_has_zero_family_leakage(self):
        rng = np.random.default_rng(11)
        fams = [f"fam_{i // 3}" for i in range(600)]
        horizons = rng.integers(0, 5, size=600)
        regions = rng.integers(0, 4, size=600)
        tr, va = hier.split_catalog_families_two_way(fams, horizons, regions, seed_token="test")
        tr_fams = {fams[i] for i in tr.tolist()}
        va_fams = {fams[i] for i in va.tolist()}
        self.assertEqual(len(tr) + len(va), 600)
        self.assertEqual(len(tr_fams & va_fams), 0)
        self.assertGreater(len(tr), 250)
        self.assertGreater(len(va), 250)
        # Deterministic repeat
        tr2, va2 = hier.split_catalog_families_two_way(fams, horizons, regions, seed_token="test")
        self.assertTrue(np.array_equal(tr, tr2))
        self.assertTrue(np.array_equal(va, va2))

    def test_homogeneous_single_block_is_not_split(self):
        # 12 chromosomes sharing one homogeneous latent factor -> validation gain must stay < MIN_GAIN
        rng = np.random.default_rng(21)
        u = 12
        chroms = np.arange(1, u + 1, dtype=np.int64)
        pids = [f"p{i}" for i in range(u)]
        pat_cols = np.arange(u, dtype=np.int64)

        def _gen_split(seed: int):
            r = np.random.default_rng(seed)
            sigs, obss = [], []
            for _ in range(5):
                n = 500
                car = (r.random(n) < 0.15).astype(np.float64)
                x = np.zeros((n, u), dtype=np.float64)
                for j in range(u):
                    hit = (car > 0.5) & (r.random(n) < 0.72)
                    bg = (car <= 0.5) & (r.random(n) < 0.03)
                    x[:, j] = np.where(hit | bg, 0.90, 0.02)
                sigs.append(x - x.mean(axis=0))
                obss.append(np.ones((n, u), dtype=bool))
            return _pair_mats_from_signals(sigs, obss, chroms)

        zt_tr, w_tr, _ = _gen_split(210)
        zt_va, w_va, _ = _gen_split(211)
        dag = hier.build_self_nesting_dag(
            pat_cols, pids, chroms, zt_tr, w_tr, zt_va, w_va,
            root_specs=[("root_pooled", list(range(u)))],
            min_branch_loci=4, min_gain=0.05, min_child_z=1.5,
        )
        self.assertEqual(len(dag.nodes), 1)
        self.assertEqual(len(dag.edges), 0)
        self.assertEqual(dag.trace[0].decision, "no_validation_gain")

    def test_recursive_two_level_hierarchy_and_shared_core_promotion(self):
        # 16 chromosomes: macro carrier factor (all 16) + 2 sub-demes (0..7 vs 8..15)
        # + 4 fine sub-sub-demes (0..3, 4..7, 8..11, 12..15) -> must recursively split to depth 2!
        u = 16
        chroms = np.arange(1, u + 1, dtype=np.int64)
        pids = [f"p{i}" for i in range(u)]
        pat_cols = np.arange(u, dtype=np.int64)

        def _gen_nested(seed: int):
            r = np.random.default_rng(seed)
            sigs, obss = [], []
            for _ in range(5):
                n = 900
                macro = r.random(n) < 0.24
                sub_a = macro & (r.random(n) < 0.50)
                sub_b = macro & (~sub_a)
                f0 = sub_a & (r.random(n) < 0.50)
                f1 = sub_a & (~f0)
                f2 = sub_b & (r.random(n) < 0.50)
                f3 = sub_b & (~f2)
                x = np.zeros((n, u), dtype=np.float64)
                for j in range(u):
                    prob = np.full(n, 0.015)
                    prob[macro] = 0.22
                    if j < 8:
                        prob[sub_a] = 0.45
                    else:
                        prob[sub_b] = 0.45
                    fine_mask = (f0, f1, f2, f3)[j // 4]
                    prob[fine_mask] = 0.88
                    y = r.random(n) < prob
                    x[:, j] = np.where(y, 0.92, 0.02)
                sigs.append(x - x.mean(axis=0))
                obss.append(np.ones((n, u), dtype=bool))
            return _pair_mats_from_signals(sigs, obss, chroms)

        zt_tr, w_tr, _ = _gen_nested(310)
        zt_va, w_va, _ = _gen_nested(311)
        # Seed root(0..15) PLUS two overlapping 10-chr super-patterns sharing a 6-chr core (0..5)
        dag = hier.build_self_nesting_dag(
            pat_cols, pids, chroms, zt_tr, w_tr, zt_va, w_va,
            root_specs=[
                ("root_all", list(range(16))),
                ("seed_sup1", [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]),
                ("seed_sup2", [0, 1, 2, 3, 4, 5, 10, 11, 12, 13]),
            ],
            min_branch_loci=4, min_gain=0.05, min_child_z=1.5, promote_shared_cores=True,
        )
        # Must recursively split depth 0 -> depth 1 -> depth 2
        depths = {n.depth for n in dag.nodes.values() if n.kind == "subdivision"}
        self.assertIn(1, depths)
        self.assertIn(2, depths)
        # Must recover exact 4-locus fine leaves {0..3}, {4..7}, {8..11}, {12..15}
        leaf_sets = {frozenset(n.chroms) for n in dag.nodes.values() if len(n.chroms) == 4}
        self.assertIn(frozenset({1, 2, 3, 4}), leaf_sets)
        self.assertIn(frozenset({5, 6, 7, 8}), leaf_sets)
        self.assertIn(frozenset({9, 10, 11, 12}), leaf_sets)
        self.assertIn(frozenset({13, 14, 15, 16}), leaf_sets)
        # Must promote the 6-chromosome shared core {1..6} with upward shared_core_in edges to >= 2 parents!
        core_id = hier.pattern_node_id((1, 2, 3, 4, 5, 6), ("p0", "p1", "p2", "p3", "p4", "p5"))
        self.assertIn(core_id, dag.nodes)
        self.assertGreaterEqual(len(dag.nodes[core_id].parent_ids), 2)
        up_edges = [e for e in dag.edges if e.child_id == core_id and e.relation == "shared_core_in"]
        self.assertGreaterEqual(len(up_edges), 2)

    def test_fixed_geography_region_matched_control_eliminates_sampling_mix_artifact(self):
        # Negative control for Codex's internal fusion question:
        # Two blocks S1=(0..3), S2=(4..7) have ZERO internal coupling inside Region 0
        # and CONSTANT elevated frequency inside Region 1 across all 5 horizons, while Region 1's
        # sample fraction jumps from 5% in H0-H1 to 40% in H2-H4 (pure sampling shift!).
        # Unmatched full cohort inflates Z_delta_zeta >> +2.5; region-matched weights must cancel it!
        rng = np.random.default_rng(410)
        u = 8
        std_by_h, obs_by_h, reg_by_h, pmask_by_h = [], [], [], []
        for t in range(5):
            n = 900
            p_r1 = 0.05 if t < 2 else 0.40
            reg = (rng.random(n) < p_r1).astype(np.int8)
            x = np.zeros((n, u), dtype=np.float64)
            for j in range(u):
                prob = np.where(reg == 1, 0.35, 0.02)
                x[:, j] = np.where(rng.random(n) < prob, 0.92, 0.02)
            obs = np.ones((n, u), dtype=bool)
            std = correlations.standardize_residuals(x - x.mean(axis=0), obs)
            std_by_h.append(std)
            obs_by_h.append(obs)
            reg_by_h.append(reg)
            pmask_by_h.append(np.ones(n, dtype=bool))

        res_unmatched = hier.evaluate_internal_subblock_transition(
            std_by_h, obs_by_h, (0, 1, 2, 3), (4, 5, 6, 7),
        )
        self.assertEqual(res_unmatched["status"], "INTERNAL_INTENSIFICATION")
        self.assertGreater(res_unmatched["z_diff"], 4.0)

        w_match = hier.compute_region_matched_weights(pmask_by_h, reg_by_h)
        res_matched = hier.evaluate_internal_subblock_transition(
            std_by_h, obs_by_h, (0, 1, 2, 3), (4, 5, 6, 7),
            matched_weights_by_h=w_match,
        )
        self.assertEqual(res_matched["status"], "COEVAL_STABLE")
        self.assertLess(abs(res_matched["z_diff"]), 2.5)

    def test_temporal_axis_discovers_internal_late_fusion_inside_older_root(self):
        # 12 chromosomes: macro-carrier factor across all 12 in H0-H4, PLUS two sub-blocks
        # (0..5 vs 6..11) that are uncoupled internally in H0-H1 and fuse strongly in H2-H4!
        # Must subdivide 12 -> {0..5} + {6..11} and detect DE_NOVO_INTERNAL_FUSION / INTERNAL_INTENSIFICATION!
        u = 12
        chroms = np.arange(1, u + 1, dtype=np.int64)
        pids = [f"p{i}" for i in range(u)]
        pat_cols = np.arange(u, dtype=np.int64)

        def _gen(seed: int):
            r = np.random.default_rng(seed)
            sigs, obss, stds = [], [], []
            for t in range(5):
                n = 900
                x = np.zeros((n, u), dtype=np.float64)
                if t < 2:
                    u_r = r.random(n)
                    c1 = u_r < 0.12
                    c2 = (u_r >= 0.12) & (u_r < 0.24)
                    for j in range(6):
                        x[:, j] = np.where((c1 & (r.random(n) < 0.78)) | (r.random(n) < 0.015), 0.92, 0.02)
                    for j in range(6, 12):
                        x[:, j] = np.where((c2 & (r.random(n) < 0.78)) | (r.random(n) < 0.015), 0.92, 0.02)
                else:
                    car = r.random(n) < 0.14
                    for j in range(12):
                        x[:, j] = np.where((car & (r.random(n) < 0.78)) | (r.random(n) < 0.015), 0.92, 0.02)
                obs = np.ones((n, u), dtype=bool)
                sig = x - x.mean(axis=0)
                sigs.append(sig)
                obss.append(obs)
                stds.append(correlations.standardize_residuals(sig, obs))
            zt, w, _ = _pair_mats_from_signals(sigs, obss, chroms)
            return zt, w, stds, obss

        zt_tr, w_tr, _, _ = _gen(510)
        zt_va, w_va, _, _ = _gen(511)
        _, _, std_te, obs_te = _gen(512)
        dag = hier.build_self_nesting_dag(
            pat_cols, pids, chroms, zt_tr, w_tr, zt_va, w_va,
            root_specs=[("root_fuse", list(range(12)))],
            min_branch_loci=4, min_gain=0.05, min_child_z=1.5,
        )
        sub_nodes = [n for n in dag.nodes.values() if n.kind == "subdivision"]
        self.assertEqual(len(sub_nodes), 2)
        child_sets = {frozenset(n.chroms) for n in sub_nodes}
        self.assertEqual(child_sets, {frozenset({1, 2, 3, 4, 5, 6}), frozenset({7, 8, 9, 10, 11, 12})})
        trans = hier.evaluate_internal_subblock_transition(
            std_te, obs_te, (0, 1, 2, 3, 4, 5), (6, 7, 8, 9, 10, 11),
        )
        self.assertEqual(trans["status"], "DE_NOVO_INTERNAL_FUSION")
        self.assertGreater(trans["z_diff"], 8.0)

    def test_iterative_multi_round_splits_promoted_shared_core(self):
        # Two 12-chr overlapping roots share an 8-chr core {0..7} whose internal structure
        # splits cleanly into {0..3} and {4..7}, while each root's outer 4-chr flank (8..11 or 12..15)
        # is coupled homogeneously to {0..7} so the 12-chr roots split along root/core or
        # promote the 8-chr shared core in round 0, which MUST then be subdivided in round 1!
        u = 16
        chroms = np.arange(1, u + 1, dtype=np.int64)
        pids = [f"p{i}" for i in range(u)]
        pat_cols = np.arange(u, dtype=np.int64)

        def _gen(seed: int):
            r = np.random.default_rng(seed)
            sigs, obss = [], []
            for _ in range(5):
                n = 1000
                # Three overlapping carrier streams:
                # Stream A carries {0..3} + flank1 {8..11}
                # Stream B carries {4..7} + flank2 {12..15}
                # Stream M carries all {0..7} + flank1 + flank2 (creating positive coupling across roots)
                u_r = r.random(n)
                s_m = u_r < 0.08
                s_a = (u_r >= 0.08) & (u_r < 0.20)
                s_b = (u_r >= 0.20) & (u_r < 0.32)
                x = np.zeros((n, u), dtype=np.float64)
                for j in range(u):
                    prob = np.full(n, 0.015)
                    prob[s_m] = 0.72
                    if j < 4:
                        prob[s_a] = 0.85
                    elif j < 8:
                        prob[s_b] = 0.85
                    elif j < 12:
                        prob[s_a] = 0.80
                    else:
                        prob[s_b] = 0.80
                    x[:, j] = np.where(r.random(n) < prob, 0.92, 0.02)
                sigs.append(x - x.mean(axis=0))
                obss.append(np.ones((n, u), dtype=bool))
            return _pair_mats_from_signals(sigs, obss, chroms)

        zt_tr, w_tr, _ = _gen(610)
        zt_va, w_va, _ = _gen(611)
        dag = hier.build_self_nesting_dag(
            pat_cols, pids, chroms, zt_tr, w_tr, zt_va, w_va,
            root_specs=[
                ("root_left", [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]),
                ("root_right", [0, 1, 2, 3, 4, 5, 6, 7, 12, 13, 14, 15]),
            ],
            min_branch_loci=4, min_gain=0.05, min_child_z=1.5,
            promote_shared_cores=True, enable_upward_extension=False,
        )
        core8_id = hier.pattern_node_id(
            tuple(range(1, 9)), tuple(f"p{i}" for i in range(8)),
        )
        self.assertIn(core8_id, dag.nodes)
        self.assertEqual(dag.nodes[core8_id].kind, "shared_core")
        # Round 1 must have subdivided the promoted 8-chr shared core into {1..4} and {5..8}!
        core8_children = [
            dag.nodes[e.child_id]
            for e in dag.edges
            if e.parent_id == core8_id and e.relation == "subdivision"
        ]
        self.assertEqual(len(core8_children), 2)
        self.assertEqual(
            {frozenset(c.chroms) for c in core8_children},
            {frozenset({1, 2, 3, 4}), frozenset({5, 6, 7, 8})},
        )
        self.assertGreaterEqual(len(dag.rounds), 2)

    def test_upward_validated_extension_discovers_competing_flank_and_rejects_noise(self):
        # 16 chromosomes: core {0..3} participates in TWO competing enclosing super-patterns:
        #   Parent 1 (seeded): {0..3} U {4..7}
        #   Parent 2 (UNSEEDED!): {0..3} U {8..11}
        # Chromosomes {12..15} are pure independent noise and must NOT be attached!
        u = 16
        chroms = np.arange(1, u + 1, dtype=np.int64)
        pids = [f"p{i}" for i in range(u)]
        pat_cols = np.arange(u, dtype=np.int64)

        def _gen_branch(seed: int):
            r = np.random.default_rng(seed)
            sigs, obss = [], []
            for _ in range(5):
                n = 900
                u_r = r.random(n)
                br1 = u_r < 0.14
                br2 = (u_r >= 0.14) & (u_r < 0.28)
                x = np.zeros((n, u), dtype=np.float64)
                for j in range(u):
                    prob = np.full(n, 0.02)
                    if j < 4:
                        prob[br1 | br2] = 0.85
                    elif j < 8:
                        prob[br1] = 0.85
                    elif j < 12:
                        prob[br2] = 0.85
                    else:
                        prob[:] = 0.15  # pure independent noise on chroms 13..16
                    x[:, j] = np.where(r.random(n) < prob, 0.92, 0.02)
                sigs.append(x - x.mean(axis=0))
                obss.append(np.ones((n, u), dtype=bool))
            return _pair_mats_from_signals(sigs, obss, chroms)

        zt_tr, w_tr, _ = _gen_branch(710)
        zt_va, w_va, _ = _gen_branch(711)
        dag = hier.build_self_nesting_dag(
            pat_cols, pids, chroms, zt_tr, w_tr, zt_va, w_va,
            root_specs=[("seed_core", [0, 1, 2, 3]), ("seed_parent1", [0, 1, 2, 3, 4, 5, 6, 7])],
            min_branch_loci=4, min_gain=0.05, min_child_z=1.5,
            promote_shared_cores=True, enable_upward_extension=True,
        )
        # Must discover the unseeded competing super-pattern {1..4, 9..12} via upward_extension!
        up_nodes = [n for n in dag.nodes.values() if n.kind == "upward_extension"]
        self.assertGreaterEqual(len(up_nodes), 1)
        up_sets = {frozenset(n.chroms) for n in up_nodes}
        self.assertIn(frozenset({1, 2, 3, 4, 9, 10, 11, 12}), up_sets)
        # Must never attach pure noise chromosomes {13..16}
        for n in up_nodes:
            self.assertTrue(set(n.chroms).isdisjoint({13, 14, 15, 16}))
        # Edge direction must remain enclosing -> enclosed (DAG acyclic)
        for e in dag.edges:
            self.assertGreater(len(dag.nodes[e.parent_id].chroms), len(dag.nodes[e.child_id].chroms))
            self.assertTrue(set(dag.nodes[e.child_id].chroms) < set(dag.nodes[e.parent_id].chroms))

        # Negative control: pure independent noise on all 16 chroms -> 0 upward extensions admitted!
        def _gen_noise(seed: int):
            r = np.random.default_rng(seed)
            sigs, obss = [], []
            for _ in range(5):
                n = 600
                x = np.where(r.random((n, u)) < 0.15, 0.92, 0.02)
                sigs.append(x - x.mean(axis=0))
                obss.append(np.ones((n, u), dtype=bool))
            return _pair_mats_from_signals(sigs, obss, chroms)

        zt_ntr, w_ntr, _ = _gen_noise(720)
        zt_nva, w_nva, _ = _gen_noise(721)
        dag_noise = hier.build_self_nesting_dag(
            pat_cols, pids, chroms, zt_ntr, w_ntr, zt_nva, w_nva,
            root_specs=[("seed_noise_core", [0, 1, 2, 3])],
            min_branch_loci=4, min_gain=0.05, min_child_z=1.5,
            promote_shared_cores=True, enable_upward_extension=True,
        )
        self.assertEqual([n for n in dag_noise.nodes.values() if n.kind == "upward_extension"], [])

    def test_upward_extension_rejects_proxy_swap_clones_of_existing_parent_cline(self):
        # 12 patterns across 12 chromosomes? Here p4..p7 and p8..p11 sit on the SAME chromosomes
        # (5, 6, 7, 8) carrying the EXACT same single carrier lineage (proxy-swap windows!),
        # while p12..p15 on chroms (9, 10, 11, 12) are pure independent noise.
        # Seed core {p0..p3} (chroms 1..4) and existing parent {p0..p7} (chroms 1..8):
        # {p0..p3, p8..p11} is a correlated proxy-swap of existing parent flank {p4..p7} and
        # MUST be rejected by branch separation (0 upward extensions admitted)!
        u = 16
        chroms = np.array([1, 2, 3, 4, 5, 6, 7, 8, 5, 6, 7, 8, 9, 10, 11, 12], dtype=np.int64)
        pids = [f"p{i}" for i in range(u)]
        pat_cols = np.arange(u, dtype=np.int64)

        def _gen_single_cline(seed: int):
            r = np.random.default_rng(seed)
            sigs, obss = [], []
            for _ in range(5):
                n = 900
                car = r.random(n) < 0.16
                x = np.zeros((n, u), dtype=np.float64)
                for j in range(u):
                    if j < 12:
                        prob = np.where(car, 0.85, 0.02)
                    else:
                        prob = np.full(n, 0.15)
                    x[:, j] = np.where(r.random(n) < prob, 0.92, 0.02)
                sigs.append(x - x.mean(axis=0))
                obss.append(np.ones((n, u), dtype=bool))
            return _pair_mats_from_signals(sigs, obss, chroms)

        zt_tr, w_tr, _ = _gen_single_cline(810)
        zt_va, w_va, _ = _gen_single_cline(811)
        dag = hier.build_self_nesting_dag(
            pat_cols, pids, chroms, zt_tr, w_tr, zt_va, w_va,
            root_specs=[("seed_core", [0, 1, 2, 3]), ("seed_parent", [0, 1, 2, 3, 4, 5, 6, 7])],
            min_branch_loci=4, min_gain=0.05, min_child_z=1.5,
            promote_shared_cores=True, enable_upward_extension=True,
        )
        # Proxy-swap {p0..p3, p8..p11} rides the exact same carrier cline as {p4..p7} -> must NOT admit
        self.assertEqual([n for n in dag.nodes.values() if n.kind == "upward_extension"], [])


if __name__ == "__main__":
    unittest.main()
