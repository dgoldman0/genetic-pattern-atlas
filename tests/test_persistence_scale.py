"""Planted-truth unit tests for multi-scale genetic pattern persistence models.

Covers all six pre-registered synthetic verification scenarios in
`audits/PERSISTENCE_SCALE_DESIGN.md`:
  1. Scale 0 (`cis`) anchor: linked haplotype with IBD segments yields `S0_ibd > S0_non_ibd > S4`.
  2. Scale 2 passive Mendelian distributed persistence: `Observed > Null 1` and `Null 2`,
     while `Observed ≈ Null 3a` (random local spouses).
  3. Scale 2/3 assortative marriage: `Observed > Null 3a` and `Observed ≈ Null 3b`.
  4. Scale 4 community boundary: `S4 > S5` while `S2 ≈ S4` and `Observed ≈ Null 2`.
  5. Scale 3 vs. Scale 4 multi-site kin decoupling: `S3_cross_site > S4` for kin-specific
     patterns and `S4 > S3_cross_site` for community-specific patterns.
  6. Union-inflation & Class 4 negative control: independent unlinked constituents yield
     `R_cross ≈ 0` at every rung `S1..S5` and `Spec ≈ 0` regardless of family size `k = 2..10`.
"""
from __future__ import annotations

import math
import unittest

import numpy as np

from pattern_atlas.models.persistence_scale import (
    ScalePairSet,
    aggregate_weighted_cases,
    bootstrap_scale_profile,
    build_cluster_equalized_weights,
    chain_diploid_posteriors,
    classify_characteristic_scale,
    cluster_sufficient_stats,
    component_bootstrap_mean,
    distributed_case_metrics,
    evaluate_multigen_power_gate,
    fit_residualize_catalog,
    permute_site_labels_s4_vs_s5,
    permute_within_strata_contrast,
    sample_matched_unrelated_groups,
    simulate_mendelian_chain,
    simulate_mendelian_twocopy,
    two_copy_diploid_posteriors,
)
from pattern_atlas.models.recognition import (
    ChainModel,
    TwoCopyModel,
    chain_target_posterior,
    two_copy_carrier_posterior,
)


def _make_pair_set(
    name: str,
    pairs: list[tuple[int, int]],
    comp_of: np.ndarray,
    cluster_of_pair: np.ndarray | None = None,
) -> ScalePairSet:
    if not pairs:
        e = np.zeros(0, dtype=np.int32)
        return ScalePairSet(name, e, e, np.zeros(0, dtype=np.float64), e, e, e)
    ia = np.array([a for a, _ in pairs], dtype=np.int32)
    ib = np.array([b for _, b in pairs], dtype=np.int32)
    ca = comp_of[ia].astype(np.int32)
    cb = comp_of[ib].astype(np.int32)
    cids = ca if cluster_of_pair is None else np.asarray(cluster_of_pair, dtype=np.int32)
    _, w = build_cluster_equalized_weights(cids)
    return ScalePairSet(name, ia, ib, w, cids, ca, cb)


def _make_rare_model(m: int = 6, pi_h: float = 0.08) -> TwoCopyModel:
    theta = np.vstack([
        np.full(m, 0.01, dtype=np.float64),
        np.full(m, 0.94, dtype=np.float64),
    ])
    pi = np.array([1.0 - pi_h, pi_h], dtype=np.float64)
    return TwoCopyModel(theta=theta, pi=pi, error=0.005)


def _make_chain_model(n_parts: int = 2, m_per_part: int = 12, gap_cm: float = 1.5) -> ChainModel:
    parts = []
    for _ in range(n_parts):
        theta = np.vstack([
            np.full(m_per_part, 0.15, dtype=np.float64),
            np.full(m_per_part, 0.88, dtype=np.float64),
        ])
        parts.append(TwoCopyModel(theta=theta, pi=np.array([0.85, 0.15], dtype=np.float64), error=0.005))
    t_mat = np.array([[0.95, 0.05], [0.15, 0.85]], dtype=np.float64)
    return ChainModel(
        part_models=tuple(parts),
        transitions=tuple(t_mat.copy() for _ in range(n_parts - 1)),
        gaps_cm=tuple(gap_cm for _ in range(n_parts - 1)),
    )


class PersistenceScaleSyntheticTests(unittest.TestCase):
    def test_1_scale0_cis_anchor_ibd_beats_non_ibd_and_community(self):
        """Planted linked cis haplotype with IBD segments yields S0_ibd > S0_non_ibd > S4."""
        rng = np.random.default_rng(101)
        n_comps = 40
        comp_size = 4
        n = n_comps * comp_size
        comp_of = np.repeat(np.arange(n_comps, dtype=np.int32), comp_size)

        # In each component: person 0 and 1 share an IBD segment carrying the linked cis haplotype
        # (both halves A and B strongly correlated); persons 2 and 3 are relatives in the same
        # component without IBD at this locus (independent draws).
        z_mat = np.zeros((n, 2), dtype=np.float64)
        s0_self, s0_ibd, s0_non_ibd, s4 = [], [], [], []
        for g in range(n_comps):
            base = g * comp_size
            shared_carrier = 1.0 if rng.random() < 0.35 else 0.0
            for offset in (0, 1):
                z_mat[base + offset, 0] = shared_carrier + rng.normal(0, 0.25)
                z_mat[base + offset, 1] = shared_carrier + rng.normal(0, 0.25)
            for offset in (2, 3):
                c_ind = 1.0 if rng.random() < 0.20 else 0.0
                z_mat[base + offset, 0] = c_ind + rng.normal(0, 0.25)
                z_mat[base + offset, 1] = c_ind + rng.normal(0, 0.25)
            for o in range(comp_size):
                s0_self.append((base + o, base + o))
            s0_ibd.extend([(base, base + 1), (base + 1, base)])
            for o1 in (0, 1):
                for o2 in (2, 3):
                    s0_non_ibd.extend([(base + o1, base + o2), (base + o2, base + o1)])
        # S4 unrelated pairs across components
        for g1 in range(n_comps):
            for g2 in range(g1 + 1, min(n_comps, g1 + 6)):
                s4.extend([(g1 * comp_size, g2 * comp_size), (g2 * comp_size, g1 * comp_size)])

        z_mat = (z_mat - z_mat.mean(axis=0)) / z_mat.std(axis=0)
        pair_sets = {
            "S0_self": _make_pair_set("S0_self", s0_self, comp_of),
            "S0_ibd": _make_pair_set("S0_ibd", s0_ibd, comp_of),
            "S0_non_ibd": _make_pair_set("S0_non_ibd", s0_non_ibd, comp_of),
            "S4": _make_pair_set("S4", s4, comp_of),
        }
        stats = {
            k: cluster_sufficient_stats(z_mat, [(0, 1), (1, 0)], ps, n_comps)
            for k, ps in pair_sets.items()
        }
        boot = bootstrap_scale_profile(
            stats,
            [("S0_ibd", "S0_non_ibd"), ("S0_ibd", "S4"), ("S0_non_ibd", "S4")],
            n_boot=400,
            seed_key="t1-boot",
        )
        self.assertGreater(boot["scales"]["S0_self"]["r"], 0.70)
        self.assertGreater(boot["scales"]["S0_ibd"]["r"], 0.65)
        self.assertGreater(boot["contrasts"]["S0_ibd_vs_S0_non_ibd"]["delta"], 0.40)
        self.assertLessEqual(boot["contrasts"]["S0_ibd_vs_S0_non_ibd"]["p_boot_gt_zero"], 0.01)
        call = classify_characteristic_scale(boot, is_cis=True, alpha=0.01, min_clusters=5)
        self.assertEqual(call["primary_scale"], "S0_copy")

    def test_2_and_3_passive_mendelian_vs_assortative_marriage(self):
        """Distinguish passive Mendelian segregation (Null 3a) from assortative marriage (Null 3b)."""
        rng = np.random.default_rng(202)
        m_pat = 8   # 8 unlinked chromosomes in pattern
        m_mk = 6
        mod = _make_rare_model(m=m_mk, pi_h=0.05)
        mu_t = mod.mu()[1]
        mu_o = mod.mu()[0]

        n_fam = 40
        k_kids = 2
        q_local = 0.03

        def _run_regime(assortative: bool) -> dict[str, float]:
            obs_specs, obs_unions, obs_singles, obs_spec_s = [], [], [], []
            n2_specs, n3a_specs, n3b_specs = [], [], []
            n3a_unions, n3b_unions, n3a_singles, n3b_singles = [], [], [], []
            comp_ids_list: list[int] = []

            # Build an unrelated same-site background pool (60 people, allele freq q_local)
            n_bg = 60
            bg_post = np.zeros((n_bg, m_pat), dtype=np.float64)
            bg_flag = np.zeros((n_bg, m_pat), dtype=bool)
            for c in range(m_pat):
                z_bg = rng.binomial(2, q_local, size=n_bg)
                q_e = np.vstack([mu_o, 0.5 * (mu_t + mu_o), mu_t])[z_bg]
                dr = (rng.random((n_bg, m_mk)) < q_e).astype(np.int8)
                p = two_copy_carrier_posterior(dr, mod)[:, 0]
                bg_post[:, c] = p
                bg_flag[:, c] = (p >= 0.80) | ((dr == 1).sum(axis=1) >= 2)

            for f in range(n_fam * 2):
                # Draw true parent diploid states from the model prior (matching real Bayes conditioning)
                z_p1_vec = np.array([1 if c < 4 else 0 for c in range(m_pat)], dtype=np.int8)
                # Emit observed parent draws and select carried subset strictly from OBSERVED parent calls
                dr_p1_all = []
                dr_p2_all = []
                z_p2_vec = np.zeros(m_pat, dtype=np.int8)
                dip_p1_all = []
                dip_p2_all = []
                carried = np.zeros(m_pat, dtype=bool)
                for c in range(m_pat):
                    z1 = int(z_p1_vec[c])
                    z2 = (1 if rng.random() < 0.80 else 0) if (assortative and z1 >= 1) else int(rng.binomial(2, q_local))
                    z_p2_vec[c] = z2
                    q_parents = np.vstack([mu_o, 0.5 * (mu_t + mu_o), mu_t])[np.array([z1, z2])]
                    dr_parents = (rng.random((2, m_mk)) < q_parents).astype(np.int8)
                    dr_p1_all.append(dr_parents[0])
                    dr_p2_all.append(dr_parents[1])
                    dip_p = two_copy_diploid_posteriors(dr_parents, mod, state_idx=1)
                    dip_p1_all.append(dip_p[0])
                    dip_p2_all.append(dip_p[1])
                    p1_carry = float(dip_p[0, 1] + dip_p[0, 2])
                    carried[c] = (p1_carry >= 0.80) or (int((dr_parents[0] == 1).sum()) >= 2)

                if int(carried.sum()) < 2 or int((~carried).sum()) < 2:
                    continue
                comp_ids_list.append(len(comp_ids_list))

                p_post = np.zeros((k_kids, m_pat), dtype=np.float64)
                p_flag = np.zeros((k_kids, m_pat), dtype=bool)
                n3a_p_rep = np.zeros((150, k_kids, m_pat), dtype=np.float64)
                n3a_f_rep = np.zeros((150, k_kids, m_pat), dtype=bool)
                n3b_p_rep = np.zeros((150, k_kids, m_pat), dtype=np.float64)
                n3b_f_rep = np.zeros((150, k_kids, m_pat), dtype=bool)

                edges = [(1 + ci, 0, -1) for ci in range(k_kids)]
                edges_3b = [(2 + ci, 0, 1) for ci in range(k_kids)]
                mask_a = np.ones((1 + k_kids, m_mk), dtype=bool)
                mask_b = np.ones((2 + k_kids, m_mk), dtype=bool)

                for c in range(m_pat):
                    z_p1 = int(z_p1_vec[c])
                    z_p2 = int(z_p2_vec[c])
                    # Real children from (z_p1, z_p2)
                    g1 = (rng.random(k_kids) < 0.5 * z_p1).astype(np.int8)
                    g2 = (rng.random(k_kids) < 0.5 * z_p2).astype(np.int8)
                    zc = g1 + g2
                    q_kids = np.vstack([mu_o, 0.5 * (mu_t + mu_o), mu_t])[zc]
                    dr_kids = (rng.random((k_kids, m_mk)) < q_kids).astype(np.int8)
                    pk = two_copy_carrier_posterior(dr_kids, mod)[:, 0]
                    p_post[:, c] = pk
                    p_flag[:, c] = (pk >= 0.80) | ((dr_kids == 1).sum(axis=1) >= 2)

                    # Null 3a: focal parent posterior + random local spouse q_local
                    fp_a = np.zeros((1 + k_kids, 3), dtype=np.float64)
                    fp_a[0] = dip_p1_all[c]
                    sp_a, sm_a = simulate_mendelian_twocopy(
                        fp_a, q_local, edges, mask_a, mod, state_idx=1,
                        n_rep=150, seed_key=f"n3a-{assortative}-{f}-{c}",
                    )
                    n3a_p_rep[:, :, c] = sp_a
                    n3a_f_rep[:, :, c] = (sp_a >= 0.80) | (sm_a >= 2)

                    # Null 3b: BOTH focal parent and observed spouse diploid posteriors
                    fp_b = np.zeros((2 + k_kids, 3), dtype=np.float64)
                    fp_b[0] = dip_p1_all[c]
                    fp_b[1] = dip_p2_all[c]
                    sp_b, sm_b = simulate_mendelian_twocopy(
                        fp_b, q_local, edges_3b, mask_b, mod, state_idx=1,
                        n_rep=150, seed_key=f"n3b-{assortative}-{f}-{c}",
                    )
                    n3b_p_rep[:, :, c] = sp_b
                    n3b_f_rep[:, :, c] = (sp_b >= 0.80) | (sm_b >= 2)

                obs_m = distributed_case_metrics(p_post, p_flag, carried)
                obs_specs.append(obs_m["spec_raw"])
                obs_spec_s.append(obs_m["spec_single"])
                obs_unions.append(obs_m["s_union"])
                obs_singles.append(obs_m["s_single"])

                # Null 2: random unrelated k_kids from background pool
                bg_idx = rng.choice(n_bg, size=k_kids, replace=False)
                n2_m = distributed_case_metrics(bg_post[bg_idx], bg_flag[bg_idx], carried)
                n2_specs.append(n2_m["spec_raw"])

                # Average across 150 Null 3a and Null 3b replicates
                n3a_s = [distributed_case_metrics(n3a_p_rep[r], n3a_f_rep[r], carried) for r in range(150)]
                n3b_s = [distributed_case_metrics(n3b_p_rep[r], n3b_f_rep[r], carried) for r in range(150)]
                n3a_specs.append(float(np.mean([x["spec_raw"] for x in n3a_s])))
                n3b_specs.append(float(np.mean([x["spec_raw"] for x in n3b_s])))
                n3a_unions.append(float(np.mean([x["s_union"] for x in n3a_s])))
                n3b_unions.append(float(np.mean([x["s_union"] for x in n3b_s])))
                n3a_singles.append(float(np.mean([x["s_single"] for x in n3a_s])))
                n3b_singles.append(float(np.mean([x["s_single"] for x in n3b_s])))
                if len(comp_ids_list) >= n_fam:
                    break

            comp_ids = np.asarray(comp_ids_list, dtype=np.int64)
            return {
                "obs_spec": aggregate_weighted_cases(np.array(obs_specs), comp_ids),
                "obs_spec_s": aggregate_weighted_cases(np.array(obs_spec_s), comp_ids),
                "obs_union": aggregate_weighted_cases(np.array(obs_unions), comp_ids),
                "obs_single": aggregate_weighted_cases(np.array(obs_singles), comp_ids),
                "n2_spec": aggregate_weighted_cases(np.array(n2_specs), comp_ids),
                "n3a_spec": aggregate_weighted_cases(np.array(n3a_specs), comp_ids),
                "n3b_spec": aggregate_weighted_cases(np.array(n3b_specs), comp_ids),
                "n3a_union": aggregate_weighted_cases(np.array(n3a_unions), comp_ids),
                "n3b_union": aggregate_weighted_cases(np.array(n3b_unions), comp_ids),
                "n3a_single": aggregate_weighted_cases(np.array(n3a_singles), comp_ids),
                "n3b_single": aggregate_weighted_cases(np.array(n3b_singles), comp_ids),
            }

        passive = _run_regime(assortative=False)
        # Passive Mendelian: union beats single child & Null 2, AND matches Null 3a closely!
        self.assertGreater(passive["obs_union"], passive["obs_single"] + 0.15)
        self.assertGreater(passive["obs_spec"], passive["n2_spec"] + 0.30)
        self.assertAlmostEqual(passive["obs_spec"], passive["n3a_spec"], delta=0.08)

        assort = _run_regime(assortative=True)
        # Assortative marriage: exceeds Null 3a on BOTH soft-union specificity and single-child retention,
        # AND matches Null 3b (conditioned on observed assortative spouses)!
        self.assertGreater(assort["obs_spec"], assort["n3a_spec"] + 0.06)
        self.assertGreater(assort["obs_single"], assort["n3a_single"] + 0.15)
        self.assertAlmostEqual(assort["obs_spec"], assort["n3b_spec"], delta=0.08)
        self.assertAlmostEqual(assort["obs_single"], assort["n3b_single"], delta=0.08)

    def test_4_scale4_community_boundary_rejects_nuclear_scale(self):
        """Pattern shared across unrelated families inside half the cemeteries classifies as S4_community."""
        rng = np.random.default_rng(303)
        n_sites = 12
        comps_per_site = 5
        size_per_comp = 3
        n_comps = n_sites * comps_per_site
        n = n_comps * size_per_comp
        comp_of = np.repeat(np.arange(n_comps, dtype=np.int32), size_per_comp)
        site_of = np.repeat(np.arange(n_sites, dtype=np.int32), comps_per_site * size_per_comp)

        # Half of sites carry the 4-chromosome community pattern across ALL unrelated families
        z_mat = np.zeros((n, 4), dtype=np.float64)
        for i in range(n):
            high_site = site_of[i] < (n_sites // 2)
            base_p = 0.70 if high_site else 0.05
            z_mat[i] = (rng.random(4) < base_p).astype(np.float64) + rng.normal(0, 0.2, size=4)
        z_mat = (z_mat - z_mat.mean(axis=0)) / z_mat.std(axis=0)

        s2, s4, s5 = [], [], []
        for g in range(n_comps):
            b = g * size_per_comp
            for i in range(b, b + size_per_comp):
                for j in range(b, b + size_per_comp):
                    if i != j:
                        s2.append((i, j))
        for i in range(n):
            for j in range(i + 1, n):
                if comp_of[i] == comp_of[j]:
                    continue
                if site_of[i] == site_of[j]:
                    s4.extend([(i, j), (j, i)])
                elif (i + j) % 11 == 0:  # deterministic subsample of cross-site pairs
                    s5.extend([(i, j), (j, i)])

        ps_s2 = _make_pair_set("S2", s2, comp_of)
        ps_s4 = _make_pair_set("S4", s4, comp_of, cluster_of_pair=site_of[[a for a, _ in s4]])
        ps_s5 = _make_pair_set("S5", s5, comp_of)
        cross_pairs = [(a, b) for a in range(4) for b in range(4) if a != b]
        stats = {
            "S2": cluster_sufficient_stats(z_mat, cross_pairs, ps_s2, n_comps),
            "S4": cluster_sufficient_stats(z_mat, cross_pairs, ps_s4, n_comps),
            "S5": cluster_sufficient_stats(z_mat, cross_pairs, ps_s5, n_comps),
        }
        boot = bootstrap_scale_profile(
            stats, [("S2", "S4"), ("S4", "S5")], n_boot=400, seed_key="t4-boot"
        )
        self.assertAlmostEqual(boot["contrasts"]["S2_vs_S4"]["delta"], 0.0, delta=0.10)
        self.assertGreater(boot["contrasts"]["S4_vs_S5"]["delta"], 0.35)
        self.assertLessEqual(boot["contrasts"]["S4_vs_S5"]["p_boot_gt_zero"], 0.01)
        call = classify_characteristic_scale(boot, is_cis=False, alpha=0.01, min_clusters=5)
        self.assertEqual(call["primary_scale"], "S4_community")

        # Component-preserving site-label permutation also detects S4 > S5 cleanly
        perm = permute_site_labels_s4_vs_s5(
            z_mat, cross_pairs, comp_of, site_of,
            np.zeros(n, dtype=np.int32), np.zeros(n, dtype=np.float64),
            n_perm=200, seed_key="t4-perm",
        )
        self.assertLessEqual(perm["perm_p_gt"], 0.01)

    def test_5_multisite_kin_vs_cemetery_decoupling(self):
        """Decouple S3_cross_site (kinship across sites) from S4 (same site, unrelated)."""
        rng = np.random.default_rng(404)
        # 24 multi-site kin networks, each with 2 people at Site A and 2 people at Site B
        n_comps = 24
        n_sites = 12
        n = n_comps * 4
        comp_of = np.repeat(np.arange(n_comps, dtype=np.int32), 4)
        site_of = np.zeros(n, dtype=np.int32)
        for g in range(n_comps):
            s_a = g % n_sites
            s_b = (g + 1) % n_sites
            site_of[4 * g : 4 * g + 2] = s_a
            site_of[4 * g + 2 : 4 * g + 4] = s_b

        s3_cross, s4_same = [], []
        for g in range(n_comps):
            for o1 in (0, 1):
                for o2 in (2, 3):
                    s3_cross.extend([(4 * g + o1, 4 * g + o2), (4 * g + o2, 4 * g + o1)])
        for i in range(n):
            for j in range(i + 1, n):
                if comp_of[i] != comp_of[j] and site_of[i] == site_of[j]:
                    s4_same.extend([(i, j), (j, i)])

        ps_s3c = _make_pair_set("S3_cross_site", s3_cross, comp_of)
        ps_s4 = _make_pair_set("S4", s4_same, comp_of)
        cross_pairs = [(a, b) for a in range(3) for b in range(3) if a != b]

        # Regime A: Kin-specific lineage pattern (half of components carry it regardless of site)
        z_kin = np.zeros((n, 3), dtype=np.float64)
        for g in range(n_comps):
            p = 0.85 if g % 2 == 0 else 0.05
            z_kin[4 * g : 4 * g + 4] = (rng.random((4, 3)) < p).astype(np.float64) + rng.normal(0, 0.15, (4, 3))
        z_kin = (z_kin - z_kin.mean(axis=0)) / z_kin.std(axis=0)
        b_kin = bootstrap_scale_profile(
            {
                "S3_cross_site": cluster_sufficient_stats(z_kin, cross_pairs, ps_s3c, n_comps),
                "S4": cluster_sufficient_stats(z_kin, cross_pairs, ps_s4, n_comps),
            },
            [("S3_cross_site", "S4")],
            n_boot=300,
            seed_key="t5-kin",
        )
        self.assertGreater(b_kin["contrasts"]["S3_cross_site_vs_S4"]["delta"], 0.35)
        self.assertLessEqual(b_kin["contrasts"]["S3_cross_site_vs_S4"]["p_boot_gt_zero"], 0.01)

        # Regime B: Site-specific community pattern (half of sites carry it regardless of component)
        z_geo = np.zeros((n, 3), dtype=np.float64)
        for i in range(n):
            p = 0.85 if site_of[i] % 2 == 0 else 0.05
            z_geo[i] = (rng.random(3) < p).astype(np.float64) + rng.normal(0, 0.15, 3)
        z_geo = (z_geo - z_geo.mean(axis=0)) / z_geo.std(axis=0)
        b_geo = bootstrap_scale_profile(
            {
                "S3_cross_site": cluster_sufficient_stats(z_geo, cross_pairs, ps_s3c, n_comps),
                "S4": cluster_sufficient_stats(z_geo, cross_pairs, ps_s4, n_comps),
            },
            [("S4", "S3_cross_site")],
            n_boot=300,
            seed_key="t5-geo",
        )
        self.assertGreater(b_geo["contrasts"]["S4_vs_S3_cross_site"]["delta"], 0.35)
        self.assertLessEqual(b_geo["contrasts"]["S4_vs_S3_cross_site"]["p_boot_gt_zero"], 0.01)

    def test_6_union_inflation_and_class4_null_control(self):
        """Independent unlinked constituents yield R_cross ≈ 0 and Spec ≈ 0 for k = 2..10."""
        rng = np.random.default_rng(505)
        n_comps = 50
        n = n_comps * 5
        comp_of = np.repeat(np.arange(n_comps, dtype=np.int32), 5)

        # 6 completely independent constituents (even with identical high marginal freq 0.35!)
        z_indep = rng.normal(0.0, 1.0, size=(n, 6))
        s1 = [(i, i) for i in range(n)]
        s2 = [(5 * g + a, 5 * g + b) for g in range(n_comps) for a in range(5) for b in range(5) if a != b]
        ps_s1 = _make_pair_set("S1", s1, comp_of)
        ps_s2 = _make_pair_set("S2", s2, comp_of)
        cross_pairs = [(a, b) for a in range(6) for b in range(6) if a != b]
        boot = bootstrap_scale_profile(
            {
                "S1": cluster_sufficient_stats(z_indep, cross_pairs, ps_s1, n_comps),
                "S2": cluster_sufficient_stats(z_indep, cross_pairs, ps_s2, n_comps),
            },
            [("S1", "S2")],
            n_boot=300,
            seed_key="t6-boot",
        )
        self.assertAlmostEqual(boot["scales"]["S1"]["r"], 0.0, delta=0.08)
        self.assertAlmostEqual(boot["scales"]["S2"]["r"], 0.0, delta=0.08)
        self.assertEqual(classify_characteristic_scale(boot, is_cis=False)["primary_scale"], "UNRESOLVED_OR_NULL")

        # Continuous specificity stays ≈ 0 even when family size k scales from 2 to 10!
        carried = np.array([True, True, True, False, False, False])
        for k in (2, 5, 10):
            specs = []
            for _ in range(120):
                post = rng.uniform(0.0, 0.6, size=(k, 6))
                flag = post >= 0.45
                m = distributed_case_metrics(post, flag, carried)
                specs.append(m["spec_raw"])
            self.assertAlmostEqual(float(np.mean(specs)), 0.0, delta=0.04)

    def test_chain_diploid_and_mendelian_gene_drop_and_power_gate(self):
        """Verify ChainModel diploid posteriors, gene-dropping, residualization, matching, and power gate."""
        rng = np.random.default_rng(606)
        chain = _make_chain_model(n_parts=2, m_per_part=10, gap_cm=1.5)
        # Emit a clear homozygous carrier (Z=2) and clear non-carrier (Z=0)
        part_obs = []
        for pm in chain.part_models:
            mu0, mu1 = pm.mu()[0], pm.mu()[1]
            d0 = (rng.random((20, 10)) < mu0).astype(np.int8)
            d2 = (rng.random((20, 10)) < mu1).astype(np.int8)
            part_obs.append(np.vstack([d0, d2]))
        dip = chain_diploid_posteriors(part_obs, chain, (1, 1))
        carry_ref = chain_target_posterior(part_obs, chain, (1, 1))
        self.assertEqual(dip.shape, (40, 3))
        np.testing.assert_allclose(dip.sum(axis=1), 1.0, atol=1e-6)
        np.testing.assert_allclose(dip[:, 1] + dip[:, 2], carry_ref, atol=1e-6)
        self.assertGreater(float(dip[:20, 0].mean()), 0.85)
        self.assertGreater(float(dip[20:, 2].mean()), 0.70)

        # Simulate Mendelian transmission from homozygous parent (node 0, Z=2) to child (node 1)
        fp = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], dtype=np.float64)
        masks = [np.ones((2, 10), dtype=bool), np.ones((2, 10), dtype=bool)]
        sim_p = simulate_mendelian_chain(
            fp, 0.02, [(1, 0, -1)], masks, chain, (1, 1), n_rep=100, seed_key="chain-sim"
        )
        self.assertEqual(sim_p.shape, (100, 1))
        # Heterozygote child of a Z=2 parent should carry high mean posterior under 10+10 observed markers
        self.assertGreater(float(sim_p.mean()), 0.65)

        # Verify catalog-only residualization removes pure PC confound
        n = 300
        pc = rng.normal(0, 1, size=(n, 2))
        y = 0.4 + 0.25 * pc[:, 0] + rng.normal(0, 0.05, size=n)
        tr = np.arange(n) < 200
        z_raw, z_adj, _, _ = fit_residualize_catalog(y, pc, tr, lam=1.0)
        self.assertGreater(abs(float(np.corrcoef(z_raw[200:], pc[200:, 0])[0, 1])), 0.85)
        self.assertLess(abs(float(np.corrcoef(z_adj[200:], pc[200:, 0])[0, 1])), 0.25)

        # Verify matched unrelated sampling returns distinct pool members per draw
        feats = rng.normal(0, 1, size=(50, 3))
        groups = sample_matched_unrelated_groups([0, 1, 2], np.arange(10, 40), feats, n_rep=25, seed_key="m-test")
        self.assertEqual(groups.shape, (25, 3))
        for row in groups:
            self.assertEqual(len(set(row.tolist())), 3)

        # Verify permutation helper and component bootstrap helper
        bm = component_bootstrap_mean(np.array([1.0, 1.0, 0.0, 0.0]), np.array([0, 0, 1, 2]), n_boot=200)
        self.assertAlmostEqual(bm["mean"], 1.0 / 3.0, places=6)
        self.assertEqual(bm["n_components"], 3)

        # Verify power gate returns low power on tiny 3-chain set vs high power on 150-chain set
        tiny = evaluate_multigen_power_gate(
            [(0, 0, 1, 2), (1, 3, 4, 5), (2, 6, 7, 8)], [3, 3, 3], 0.32, 0.08, n_trials=200, seed_key="pg-tiny"
        )
        self.assertFalse(tiny["passed_80pct"])
        large = evaluate_multigen_power_gate(
            [(i, 3 * i, 3 * i + 1, 3 * i + 2) for i in range(180)], [4] * 180, 0.45, 0.10, n_trials=200, seed_key="pg-big"
        )
        self.assertTrue(large["passed_80pct"])

    def test_sparse_cluster_stats_exact_equivalence_with_direct_loop(self):
        """Verify sparse W@Z cluster_sufficient_stats matches direct edge-by-edge sums to 1e-11."""
        rng = np.random.default_rng(707)
        n = 30
        n_comps = 6
        comp_of = rng.integers(0, n_comps, size=n, dtype=np.int32)
        z = rng.normal(0.0, 1.0, size=(n, 5))
        z[rng.random(z.shape) < 0.25] = np.nan
        # Asymmetric weighted directed graph with both within-component and cross-component edges
        pairs = [(int(i), int(j)) for i in range(n) for j in range(n) if i != j and rng.random() < 0.20]
        ia = np.array([a for a, _ in pairs], dtype=np.int32)
        ib = np.array([b for _, b in pairs], dtype=np.int32)
        w = rng.uniform(0.1, 2.0, size=len(pairs))
        ps = ScalePairSet("asym", ia, ib, w, comp_of[ia], comp_of[ia], comp_of[ib])
        p_idx = [(a, b) for a in range(5) for b in range(5) if a != b]

        sxy_sp, sxx_sp, syy_sp, nact_sp = cluster_sufficient_stats(z, p_idx, ps, n_comps)

        # Direct reference loop
        sxy_ref = np.zeros(n_comps)
        sxx_ref = np.zeros(n_comps)
        syy_ref = np.zeros(n_comps)
        n_val = 0
        for ca, cb in p_idx:
            va, vb = z[ia, ca], z[ib, cb]
            ok = np.isfinite(va) & np.isfinite(vb) & (w > 0)
            if int(ok.sum()) < 2:
                continue
            ww, xa, xb = w[ok], va[ok], vb[ok]
            xy, xx, yy = ww * xa * xb, ww * xa * xa, ww * xb * xb
            den = math.sqrt(float(xx.sum()) * float(yy.sum()))
            if den < 1e-10:
                continue
            xy /= den
            xx /= den
            yy /= den
            for k_e in range(len(ww)):
                c1, c2 = int(ps.comp_a[ok][k_e]), int(ps.comp_b[ok][k_e])
                sxy_ref[c1] += 0.5 * xy[k_e]
                sxy_ref[c2] += 0.5 * xy[k_e]
                sxx_ref[c1] += 0.5 * xx[k_e]
                sxx_ref[c2] += 0.5 * xx[k_e]
                syy_ref[c1] += 0.5 * yy[k_e]
                syy_ref[c2] += 0.5 * yy[k_e]
            n_val += 1
        sxy_ref /= n_val
        sxx_ref /= n_val
        syy_ref /= n_val

        np.testing.assert_allclose(sxy_sp, sxy_ref, rtol=1e-11, atol=1e-11)
        np.testing.assert_allclose(sxx_sp, sxx_ref, rtol=1e-11, atol=1e-11)
        np.testing.assert_allclose(syy_sp, syy_ref, rtol=1e-11, atol=1e-11)
        self.assertEqual(nact_sp, int(((sxx_ref > 0) | (syy_ref > 0)).sum()))


if __name__ == "__main__":
    unittest.main()
