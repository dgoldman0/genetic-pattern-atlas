"""Planted-truth unit tests for PO/FS separation, pedigree resolution, UDG calibration, and phasing."""
from __future__ import annotations

import unittest

import numpy as np

from pattern_atlas.models.pedigree_phasing import (
    classify_first_degree,
    resolve_nuclear_pedigrees,
    sample_component_excluded_controls,
    score_po_pair_branch_cosegregation,
    score_trio_branch_transmissions,
    trio_deamination_counts,
    window_mismatch_stats,
)


def _sim_diploid(rng, p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return (rng.random(len(p)) < p).astype(np.int8), (rng.random(len(p)) < p).astype(np.int8)


def _pseudo(rng, c1: np.ndarray, c2: np.ndarray, *, miss: float = 0.15, err: float = 0.005) -> np.ndarray:
    pick = rng.random(len(c1)) < 0.5
    d = np.where(pick, c1, c2).astype(np.int8)
    flip = rng.random(len(c1)) < err
    d[flip] = 1 - d[flip]
    d[rng.random(len(c1)) < miss] = -1
    return d


class PedigreePhasingTests(unittest.TestCase):
    def test_po_vs_fs_window_variance_separates_cleanly(self):
        rng = np.random.default_rng(801)
        n_win = 140
        sites_per_win = 120
        m = n_win * sites_per_win
        p = rng.uniform(0.05, 0.45, size=m)
        win_ids = np.repeat(np.arange(n_win, dtype=np.int64), sites_per_win)

        # Simulate father, mother, and two full-sibling children with 1 recombination switch per 5 windows
        fa1, fa2 = _sim_diploid(rng, p)
        mo1, mo2 = _sim_diploid(rng, p)

        def gamete(c1, c2):
            # Constant per window, switching independently across windows (~10 Mb blocks)
            w_pick = rng.random(n_win) < 0.5
            s_pick = np.repeat(w_pick, sites_per_win)
            return np.where(s_pick, c1, c2)

        ch1_a, ch1_b = gamete(fa1, fa2), gamete(mo1, mo2)
        ch2_a, ch2_b = gamete(fa1, fa2), gamete(mo1, mo2)
        unrel1, unrel2 = _sim_diploid(rng, p)

        d_fa = _pseudo(rng, fa1, fa2)
        d_mo = _pseudo(rng, mo1, mo2)
        d_c1 = _pseudo(rng, ch1_a, ch1_b)
        d_c2 = _pseudo(rng, ch2_a, ch2_b)
        d_un = _pseudo(rng, unrel1, unrel2)

        st_po = window_mismatch_stats(d_fa, d_c1, p, win_ids)
        st_fs = window_mismatch_stats(d_c1, d_c2, p, win_ids)
        st_un = window_mismatch_stats(d_fa, d_mo, p, win_ids)
        st_dup = window_mismatch_stats(d_fa, _pseudo(rng, fa1, fa2), p, win_ids)

        self.assertEqual(classify_first_degree(st_po), "PO")
        self.assertEqual(classify_first_degree(st_fs), "FS")
        self.assertEqual(classify_first_degree(st_un), "second_or_distant")
        self.assertEqual(classify_first_degree(st_dup), "twin_or_duplicate")
        self.assertLess(st_po["sd_excess"], 0.04)
        self.assertGreater(st_fs["sd_excess"], 0.12)
        self.assertLess(st_po["frac_ibd0"] + st_po["frac_ibd2"], 0.05)
        self.assertGreater(st_fs["frac_ibd0"] + st_fs["frac_ibd2"], 0.15)
        self.assertLess(st_po["dispersion"], 1.35)
        self.assertGreater(st_fs["dispersion"], 2.00)

    def test_nuclear_pedigree_topology_resolves_trios_and_quartets(self):
        po = [("F1", "C1"), ("M1", "C1"), ("F1", "C2"), ("M1", "C2"), ("M2", "C3"), ("M2", "C4")]
        fs = [("C1", "C2"), ("C3", "C4")]
        sex = {"F1": "M", "M1": "F", "C1": "M", "C2": "F", "M2": "F", "C3": "M", "C4": "F"}
        res = resolve_nuclear_pedigrees(po, fs, sex, set())
        self.assertEqual(len(res["trios"]), 2)
        self.assertEqual(len(res["quartets"]), 1)
        self.assertEqual(res["quartets"][0], {"father": "F1", "mother": "M1", "children": ["C1", "C2"]})
        self.assertEqual(res["multi_child_parents"]["M2"], ["C3", "C4"])

    def test_trio_deamination_detects_ct_excess_over_tv(self):
        rng = np.random.default_rng(802)
        m = 30000
        # All markers low MAF = 0.01; class 0 = TV, class 1 = C->T/G->A deam, class 2 = T->C/A->G
        mut = np.tile([0, 1, 2], m // 3)
        mbin = np.zeros(m, dtype=np.int64)
        fa = (rng.random(m) < 0.01).astype(np.int8)
        mo = (rng.random(m) < 0.01).astype(np.int8)
        # Child inherits ~0.005 background minor + 0.002 base error + 0.015 extra deamination ONLY on class 1
        prob = np.where(mut == 1, 0.005 + 0.002 + 0.015, 0.005 + 0.002)
        ch = (rng.random(m) < prob).astype(np.int8)
        denom, numer = trio_deamination_counts(ch, fa, mo, mut, mbin)
        r_tv = numer[0, 0] / denom[0, 0]
        r_deam = numer[1, 0] / denom[1, 0]
        r_non = numer[2, 0] / denom[2, 0]
        self.assertGreater(r_deam - r_tv, 0.010)
        self.assertLess(abs(r_non - r_tv), 0.003)

    def test_trio_branch_transmission_and_sibling_segregation(self):
        # 2 core + 2 A + 2 B = 6 markers; columns: [child1, child2, father, mother]
        # Father carries A (and B heterozygous in truth -> observed A on one draw? here father carries A, mother carries 0)
        # Child1 inherits exact A; Child2 inherits exact B (from a second trio where mother carries B)
        draws = np.array([
            # chA, chB, faA, mo0, fa0, moB, chAB
            [1, 1, 1, 0, 0, 1, 1],  # core 0
            [1, 1, 1, 0, 0, 1, 1],  # core 1
            [1, 0, 1, 0, 0, 0, 1],  # A0
            [1, 0, 1, 0, 0, 0, 1],  # A1
            [0, 1, 0, 0, 0, 1, 1],  # B0
            [0, 1, 0, 0, 0, 1, 1],  # B1
        ], dtype=np.int8)
        trios = [(0, 2, 3), (1, 4, 5), (6, 2, 5)]
        sibs = [(0, 1)]
        res = score_trio_branch_transmissions(draws, mc=2, ma=2, trios_idx=trios, sib_pairs_idx=sibs)
        self.assertEqual(res["trio_tx_a"], 1)
        self.assertEqual(res["trio_tx_b"], 1)
        self.assertEqual(res["trio_both_tx"], 1)
        self.assertEqual(res["trio_opp_copy_ab"], 1)
        self.assertEqual(res["sib_opp_seg"], 1)

    def test_pseudohaploid_trio_cosegregation_permits_trans_inheritance(self):
        """Regression test: pseudohaploid co-parent 0-draws cannot rule out heterozygous trans inheritance.

        True diploids: father carries core-only on copy 1 (1,1,0,0) + A-only on copy 2 (0,0,1,0);
        mother carries (0,0,1,0) / (0,0,0,0) and draws 0 everywhere pseudohaploidly.
        Child inherits father's core-only copy (1,1,0,0) and mother's A-only copy (0,0,1,0),
        yet pseudohaploid draws match (1,1,1,0) in child, (1,1,1,0) in father, and (0,0,0,0) in mother.
        The counter flags this as a familial co-segregation match, documenting why pseudohaploid
        trio counts measure familial segregation rather than forced single-copy cis phase.
        """
        # 2 core + 1 A + 1 B = 4 markers; columns: [child, father, mother]
        draws = np.array([
            [1, 1, 0],  # core 0
            [1, 1, 0],  # core 1
            [1, 1, 0],  # A0 (inherited in trans from heterozygous mother whose observed draw was 0)
            [0, 0, 0],  # B0
        ], dtype=np.int8)
        res = score_trio_branch_transmissions(draws, mc=2, ma=1, trios_idx=[(0, 1, 2)], sib_pairs_idx=[])
        self.assertEqual(res["trio_tx_a"], 1)

    def test_all_po_pairs_cosegregation_and_component_excluded_controls(self):
        # 2 core + 1 A + 1 B = 4 markers; pairs (0,1) share A, (2,3) share B, (0,2) do not share same branch
        draws = np.array([
            [1, 1, 1, 1, 1],
            [1, 1, 1, 1, 1],
            [1, 1, 0, 0, -1],
            [0, 0, 1, 1, 0],
        ], dtype=np.int8)
        po_res = score_po_pair_branch_cosegregation(draws, mc=2, ma=1, po_pairs_idx=[(0, 1), (2, 3), (0, 4)], return_pairs=True)
        self.assertEqual(po_res["all_po_a"], 1)
        self.assertEqual(po_res["all_po_b"], 1)
        self.assertEqual(po_res["all_po_both"], 1)
        self.assertEqual(po_res["matched_pairs_a"], [(0, 1)])
        self.assertEqual(po_res["matched_pairs_b"], [(2, 3)])

        # Component-excluded controls must never draw child, same-component relatives, or same-component parents/pairs
        comp_of = {0: "c0", 1: "c0", 2: "c0", 3: "c1", 4: "c1", 5: "c2", 6: "c2"}
        reg_sex = {"SW": {"M": [(0, "c0"), (1, "c0"), (3, "c1"), (5, "c2")], "F": [(2, "c0"), (4, "c1"), (6, "c2")]}}
        reg_all = {"SW": [(i, comp_of[i]) for i in range(7)]}
        rng = np.random.default_rng(909)
        for _ in range(50):
            ft, fp, fs = sample_component_excluded_controls(
                rng,
                trio_specs=[(0, "SW", "c0")],
                po_regions=["SW", "SW"],
                sib_regions=["SW"],
                region_sex_entries=reg_sex,
                region_all_entries=reg_all,
            )
            self.assertEqual(len(ft), 1)
            ch, fa, mo = ft[0]
            self.assertEqual(ch, 0)
            self.assertNotEqual(comp_of[fa], comp_of[ch])
            self.assertNotEqual(comp_of[mo], comp_of[ch])
            self.assertNotEqual(comp_of[fa], comp_of[mo])
            for a, b in fp + fs:
                self.assertNotEqual(comp_of[a], comp_of[b])


if __name__ == "__main__":
    unittest.main()
