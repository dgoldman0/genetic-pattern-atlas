"""Unit tests for pattern_atlas.models.hierarchy (self-nesting pattern DAG & internal transitions)."""
from __future__ import annotations

import unittest

try:
    import numpy as np
    from pattern_atlas.models import evolution as evo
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
        std = evo._std_resid_matrix(sig, obs)
        zeta, w, z = evo._epoch_pair_corr_mats(std, obs, chroms)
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
            std = evo._std_resid_matrix(x - x.mean(axis=0), obs)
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
                stds.append(evo._std_resid_matrix(sig, obs))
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


if __name__ == "__main__":
    unittest.main()
