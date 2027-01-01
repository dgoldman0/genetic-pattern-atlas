"""Synthetic planted-truth unit tests for `pattern_atlas.models.archaic`."""
from __future__ import annotations

import unittest

import numpy as np

from pattern_atlas.models.archaic import (
    classify_archaic_pattern,
    classify_archaic_sites,
    connected_components_from_pairs,
    discover_replicated_pairs,
    match_spacing_control_pairs,
    polarize_ancestral_tier1,
    stratified_bin_enrichment,
    validate_tier2_ancestral,
)


class ArchaicModelTests(unittest.TestCase):
    def test_archaic_derived_vs_ancestral_retained_ils_and_composite(self):
        # 4 markers, all minor_bits = 1 (dosage 2 = hom minor)
        mb = np.array([1, 1, 1, 1], dtype=np.int8)
        names = ["Altai", "Vindija", "Denisova3", "Denisova25"]

        # Case 1: Pure derived Neanderthal (ancestral=0, Altai/Vindija=2, Denisova=0, low SSA)
        anc = np.array([0, 0, 0, 0], dtype=np.int8)
        dos_nean = np.array([
            [2, 2, 2, 1],  # Altai: <=1 het -> forced=True!
            [2, 2, 2, 2],  # Vindija: forced=True!
            [0, 0, 0, 0],
            [0, 0, 0, 0],
        ], dtype=np.int8)
        res1 = classify_archaic_pattern(mb, dos_nean, names, ["Altai", "Vindija"], ["Denisova3", "Denisova25"], anc, np.zeros(4))
        self.assertEqual(res1["pattern_class"], "archaic_derived_neanderthal")
        self.assertTrue(res1["forced_nean"])
        self.assertFalse(res1["forced_den"])

        # Case 2: Retained ancestral ILS (ancestral=2 matches minor allele, even though archaics carry 2!)
        anc_ils = np.array([2, 2, 2, 2], dtype=np.int8)
        res2 = classify_archaic_pattern(mb, dos_nean, names, ["Altai", "Vindija"], ["Denisova3", "Denisova25"], anc_ils, np.full(4, 0.15))
        self.assertEqual(res2["pattern_class"], "ancestral_retained_ils")
        self.assertEqual(res2["n_arch_derived_low_ssa"], 0)

        # Case 3: Composite (1 derived Denisovan + 3 modern-human derived, 2 hets -> possible but NOT forced)
        dos_comp = np.array([
            [0, 0, 0, 0],
            [0, 0, 0, 0],
            [2, 0, 0, 0],
            [1, 0, 0, 0],
        ], dtype=np.int8)
        res3 = classify_archaic_pattern(mb, dos_comp, names, ["Altai", "Vindija"], ["Denisova3", "Denisova25"], anc, np.zeros(4))
        self.assertEqual(res3["pattern_class"], "mixed_archaic_composite")
        self.assertFalse(res3["forced_any_primary"])

        # Case 4: >=2 hets in archaic -> possible=True, forced=False
        dos_2het = np.array([
            [1, 1, 2, 2],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
        ], dtype=np.int8)
        res4 = classify_archaic_pattern(mb, dos_2het, names, ["Altai", "Vindija"], ["Denisova3", "Denisova25"], anc, np.zeros(4))
        self.assertTrue(res4["possible_any_primary"])
        self.assertFalse(res4["forced_any_primary"])

    def test_missing_lineage_guard_on_tier2_sites(self):
        anc = np.array([0, 0], dtype=np.int8)
        # Site 0: Neanderthal called (2), Denisova missing (-1) -> both_lineages_callable False
        # Site 1: Neanderthal called (2), Denisova called (0) -> both_lineages_callable True
        nean = np.array([[2, 2]], dtype=np.int8)
        den = np.array([[-1, 0]], dtype=np.int8)
        out = classify_archaic_sites(
            anc, nean, den,
            p_ssa_a1=np.array([0.0, 0.0]),
            p_ref_a1=np.array([0.08, 0.08]),
        )
        self.assertTrue(out["archaic_derived"][0])
        self.assertFalse(out["both_lineages_callable"][0])
        self.assertTrue(out["both_lineages_callable"][1])

    def test_tier2_concordance_gate_enforces_99pct_and_masks_discordant(self):
        chimp = np.array([0] * 100 + [2] * 100 + [-1] * 50, dtype=np.int8)
        gor = chimp.copy()
        t1, _ = polarize_ancestral_tier1(chimp, gor)
        self.assertEqual(int((t1 >= 0).sum()), 200)

        # Good Tier 2: 199/200 agree (99.5%) + adds 50 new sites
        t2_good = np.array([0] * 99 + [2] + [2] * 100 + [0] * 50, dtype=np.int8)
        merged, der, stats = validate_tier2_ancestral(t1, t2_good, min_concordance=0.99)
        self.assertEqual(stats["n_overlap"], 200)
        self.assertEqual(stats["n_agree"], 199)
        self.assertEqual(stats["n_discordant_masked"], 1)
        self.assertEqual(stats["n_tier2_added"], 50)
        self.assertEqual(int(merged[99]), -1)  # discordant site masked
        self.assertEqual(int(der[200]), 1)     # added Tier 2 anc=0 -> derived bit=1

        # Bad Tier 2: 95% agreement -> must raise ValueError
        t2_bad = t1.copy()
        t2_bad[:10] = 2
        with self.assertRaises(ValueError):
            validate_tier2_ancestral(t1, t2_bad, min_concordance=0.99)

    def test_planted_common_archaic_haplotype_discovery_and_spacing_ctrl(self):
        rng = np.random.default_rng(505)
        n = 1200
        h1 = np.arange(n) % 2 == 0
        h2 = ~h1

        # 4 linked archaic markers at MAF ~12% spanning 120 kb (0.12 cM) + 20 unlinked noise markers
        m = 24
        bps = np.sort(np.concatenate([np.array([100_000, 140_000, 180_000, 220_000]), rng.integers(1_000_000, 20_000_000, size=20)]))
        cms = bps / 1e6
        dr = rng.binomial(1, 0.12, size=(n, m)).astype(np.int8)
        carriers = rng.random(n) < 0.22  # ~12% allele freq -> 22% carriers (pseudohaploid 50% draw)
        for j in range(4):
            draw = np.where(carriers & (rng.random(n) < 0.55), 1, rng.binomial(1, 0.01, size=n))
            dr[:, j] = draw.astype(np.int8)
        # Apply 15% random missingness
        dr[rng.random((n, m)) < 0.15] = -1

        tested, passed = discover_replicated_pairs(dr, h1, h2, bps, cms, min_z=4.0)
        comps = connected_components_from_pairs(passed, min_size=3)
        self.assertEqual(comps, [[0, 1, 2, 3]])

        # Spacing-matched unlinked control pairs should pass 0 times & respect strict tolerances
        ctrl_bps = np.sort(rng.integers(100_000, 20_000_000, size=400))
        ctrl_cms = ctrl_bps / 1e6
        ctrl_mafs = np.full(400, 0.12)
        matched = match_spacing_control_pairs(tested, np.full(m, 0.12), ctrl_bps, ctrl_cms, ctrl_mafs)
        self.assertEqual(len(matched), len(tested))
        # Strict MAF gate (<= 0.02) must NOT fall back when control MAFs lie outside tolerance
        ctrl_mafs_far = np.full(400, 0.40)
        matched_far = match_spacing_control_pairs(tested, np.full(m, 0.12), ctrl_bps, ctrl_cms, ctrl_mafs_far)
        self.assertEqual(len(matched_far), 0)

    def test_extra_archaic_doses_excluded_from_human_derived(self):
        anc = np.array([0, 0], dtype=np.int8)
        nean = np.array([[0, 0]], dtype=np.int8)
        den = np.array([[0, 0]], dtype=np.int8)
        ext = np.array([[2, 0]], dtype=np.int8)
        out = classify_archaic_sites(
            anc, nean, den,
            p_ssa_a1=np.array([0.0, 0.0]),
            p_ref_a1=np.array([0.08, 0.08]),
            extra_archaic_doses=ext,
        )
        self.assertFalse(out["human_derived"][0])  # carried by Ext4 -> excluded from human_derived!
        self.assertTrue(out["human_derived"][1])

    def test_stratified_bin_enrichment_controls_confounds(self):
        # Stratum 0 has high values, stratum 1 has low values; target lies in stratum 0 -> null enrichment = 1.0
        vals = np.array([5.0] * 50 + [0.5] * 50)
        strata = [(0,)] * 50 + [(1,)] * 50
        tmask = np.zeros(100, dtype=bool)
        tmask[:10] = True
        res = stratified_bin_enrichment(vals, tmask, strata, n_perm=199, seed_label="confound_null")
        self.assertAlmostEqual(res["fold"], 1.0, places=3)
        self.assertGreater(res["p_ge"], 0.5)

        # True signal above stratum baseline
        vals2 = vals.copy()
        vals2[:10] = 15.0
        res2 = stratified_bin_enrichment(vals2, tmask, strata, n_perm=199, seed_label="true_sig")
        self.assertGreater(res2["fold"], 2.0)
        self.assertLessEqual(res2["p_ge"], 0.01)


if __name__ == "__main__":
    unittest.main()
