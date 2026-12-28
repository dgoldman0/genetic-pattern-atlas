"""Unit and synthetic integration tests for the inference-agnostic AtlasStore and baselines."""
from __future__ import annotations

from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "builders") not in sys.path:
    sys.path.insert(0, str(ROOT / "builders"))

from baselines import (
    auc_score,
    build_pc_strata,
    clustered_bootstrap_gain_ci,
    expected_binary_brier,
    fit_logistic_ridge,
    fit_out_of_chrom_pca,
    permute_within_strata,
    project_pca_ridge,
)
from ibd_clade import _discover_fit_cores, _fit_haplotype_em, _score_against_fit
from schema import EvidenceBlock, PatternEdge, PatternVertex, PersonPatternIncidence, content_id
from short_ld import _fit_local_templates, _project_templates
from store import AtlasStore, StoreInvariantError


def _pack_dosages(dos: np.ndarray) -> np.ndarray:
    """Pack 0..3 dosage matrix (N, M) into 2-bit-per-marker byte array matching merged_45panel."""
    n, m = dos.shape
    n_bytes = (m + 3) // 4
    padded = np.full((n, n_bytes * 4), 3, dtype=np.uint8)
    padded[:, :m] = dos
    b = (
        (padded[:, 0::4] << 6)
        | (padded[:, 1::4] << 4)
        | (padded[:, 2::4] << 2)
        | padded[:, 3::4]
    )
    return b.astype(np.uint8)


class TestAtlasStoreInvariants(unittest.TestCase):
    def _sample_block(self, view: str = "unrelated_sites", role: str = "catalog", start: float = 0.0) -> EvidenceBlock:
        bid = content_id("blk", [view, role, 21, start, start + 0.5])
        return EvidenceBlock(
            block_id=bid,
            build="GRCh37",
            map_id="grch37_1240k_std",
            chrom=21,
            start_cm=start,
            end_cm=start + 0.5,
            n_markers=20,
            marker_digest="a" * 64,
            source_release="rel",
            source_panel="panel",
            view_name=view,
            split_role=role,
        )

    def _sample_vertex(self, block_id: str, view: str = "unrelated_sites", tag: str = "v1") -> PatternVertex:
        return PatternVertex(
            vertex_id=content_id("vtx", [view, tag, block_id]),
            version=1,
            builder="short_ld_v1",
            kind="local_haplotype",
            view_name=view,
            chrom=21,
            chroms=(21,),
            start_cm=0.0,
            end_cm=0.5,
            left_boundary_ci=(0.0, 0.0),
            right_boundary_ci=(0.5, 0.5),
            evidence_block_ids=(block_id,),
            competing_set_id="cset_1",
            copy_resolution="unresolved_pseudohaploid",
            profile_digest="b" * 64,
            n_fit_carriers=20,
            eff_mass_fit=18.5,
            ll_gain=42.0,
        )

    def test_rejects_split_leakage_within_view(self) -> None:
        store = AtlasStore()
        b_cat = self._sample_block("unrelated_sites", "catalog")
        b_disc = self._sample_block("unrelated_sites", "discovery")
        b_eval = self._sample_block("unrelated_sites", "evaluation")
        for b in (b_cat, b_disc, b_eval):
            store.add_block(b)
        v = self._sample_vertex(b_cat.block_id)
        store.add_vertex(v)
        store.add_incidence(PersonPatternIncidence(
            person_id="M001", genetic_id="G001", vertex_id=v.vertex_id, block_id=b_disc.block_id,
            view_name="unrelated_sites", split_role="discovery", posterior_any=0.8,
            posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
            llr=1.4, n_obs_markers=12, supported=True, competing_set_id="cset_1", relation_class="unrelated_site_discovery",
        ))
        with self.assertRaises(StoreInvariantError):
            store.add_incidence(PersonPatternIncidence(
                person_id="M001", genetic_id="G001", vertex_id=v.vertex_id, block_id=b_eval.block_id,
                view_name="unrelated_sites", split_role="evaluation", posterior_any=0.7,
                posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
                llr=1.0, n_obs_markers=12, supported=True, competing_set_id="cset_1", relation_class="unrelated_site_evaluation",
            ))

    def test_allows_same_person_across_distinct_views(self) -> None:
        store = AtlasStore()
        b1_fit = self._sample_block("unrelated_sites", "catalog")
        b1_ev = self._sample_block("unrelated_sites", "evaluation")
        b2_fit = self._sample_block("ibd_clusters", "fit")
        for b in (b1_fit, b1_ev, b2_fit):
            store.add_block(b)
        v1 = self._sample_vertex(b1_fit.block_id, view="unrelated_sites", tag="u")
        v2 = self._sample_vertex(b2_fit.block_id, view="ibd_clusters", tag="i")
        store.add_vertex(v1)
        store.add_vertex(v2)
        store.add_incidence(PersonPatternIncidence(
            person_id="M001", genetic_id="G001", vertex_id=v1.vertex_id, block_id=b1_ev.block_id,
            view_name="unrelated_sites", split_role="evaluation", posterior_any=0.8,
            posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
            llr=1.2, n_obs_markers=10, supported=True, competing_set_id="cset_1", relation_class="unrelated_site_evaluation",
        ))
        store.add_incidence(PersonPatternIncidence(
            person_id="M001", genetic_id="G001", vertex_id=v2.vertex_id, block_id=b2_fit.block_id,
            view_name="ibd_clusters", split_role="fit", posterior_any=0.9,
            posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
            llr=3.0, n_obs_markers=15, supported=True, competing_set_id="cset_2", relation_class="fit_contributor",
        ))
        census = store.validate()
        self.assertEqual(census["vertices"], 2)
        self.assertEqual(census["incidences"], 2)

    def test_rejects_evaluation_block_in_vertex_and_zero_marker_supported(self) -> None:
        store = AtlasStore()
        b_eval = self._sample_block("unrelated_sites", "evaluation")
        store.add_block(b_eval)
        with self.assertRaises(StoreInvariantError):
            store.add_vertex(self._sample_vertex(b_eval.block_id))

        b_cat = self._sample_block("unrelated_sites", "catalog")
        store.add_block(b_cat)
        v = self._sample_vertex(b_cat.block_id)
        store.add_vertex(v)
        with self.assertRaises(StoreInvariantError):
            store.add_incidence(PersonPatternIncidence(
                person_id="M002", genetic_id="G002", vertex_id=v.vertex_id, block_id=b_eval.block_id,
                view_name="unrelated_sites", split_role="evaluation", posterior_any=0.0,
                posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
                llr=0.0, n_obs_markers=0, supported=True, competing_set_id="cset_1", relation_class="unrelated_site_evaluation",
            ))

    def test_disjoint_evidence_check_and_byte_deterministic_roundtrip(self) -> None:
        def build_store() -> AtlasStore:
            st = AtlasStore(name="det-test")
            b1 = self._sample_block("unrelated_sites", "catalog", 0.0)
            b2 = self._sample_block("unrelated_sites", "catalog", 0.5)
            st.add_block(b1)
            st.add_block(b2)
            v1 = self._sample_vertex(b1.block_id, tag="v1")
            v2 = self._sample_vertex(b1.block_id, tag="v2")
            v3 = self._sample_vertex(b2.block_id, tag="v3")
            for v in (v1, v2, v3):
                st.add_vertex(v)
            st.set_profile("b" * 64, {"p": np.array([0.1, 0.9], dtype=np.float64)})
            st.add_edge(PatternEdge(
                edge_id="edg_1", src_vertex_id=v1.vertex_id, dst_vertex_id=v3.vertex_id,
                relation="right_branch", builder="short_ld_v1", view_name="unrelated_sites",
                split_role="catalog", evidence_block_ids=(b1.block_id, b2.block_id),
                n_shared=15, eff_mass_joint=14.2, effect_size=0.5,
                competing_alternatives=({"alt_id": "no_connection"},),
            ))
            self.assertEqual(st.check_disjoint_evidence([v1.vertex_id, v2.vertex_id]), [b1.block_id])
            self.assertEqual(st.check_disjoint_evidence([v1.vertex_id, v3.vertex_id]), [])
            return st

        with TemporaryDirectory() as tmp:
            p1, p2 = Path(tmp) / "run1", Path(tmp) / "run2"
            build_store().save(p1)
            build_store().save(p2)
            for fname in ("manifest.json", "evidence_blocks.jsonl.gz", "pattern_vertices.jsonl.gz",
                          "person_pattern_incidences.jsonl.gz", "pattern_edges.jsonl.gz", "profiles.npz"):
                self.assertEqual((p1 / fname).read_bytes(), (p2 / fname).read_bytes(), f"Non-deterministic {fname}")
            loaded = AtlasStore.load(p1, verify_digests=True)
            self.assertEqual(loaded.census()["vertices"], 3)
            self.assertIn("b" * 64, loaded.profiles)


class TestBaselinesAndShortLD(unittest.TestCase):
    def test_observed_marker_ridge_pca_avoids_low_coverage_shrinkage(self) -> None:
        rng = np.random.default_rng(12345)
        n_ref, m_tot = 120, 400
        # Two clear ancestry populations
        pop = np.r_[np.zeros(60, dtype=int), np.ones(60, dtype=int)]
        f0 = rng.uniform(0.15, 0.40, size=m_tot)
        f1 = rng.uniform(0.60, 0.85, size=m_tot)
        probs = np.where(pop[:, None] == 0, f0[None, :], f1[None, :])
        draws = (rng.random((n_ref, m_tot)) < probs).astype(np.uint8) * 2
        # Add 10 high-coverage and 10 low-coverage (25%) test individuals from pop 1
        hi = (rng.random((10, m_tot)) < f1[None, :]).astype(np.uint8) * 2
        lo = hi.copy()
        lo[rng.random(lo.shape) > 0.25] = 3
        dos = np.vstack([draws, hi, lo])
        packed = _pack_dosages(dos)
        tv_map = {1: (np.linspace(0.0, 120.0, m_tot), np.arange(m_tot, dtype=np.int64))}
        model = fit_out_of_chrom_pca(packed, tv_map, np.arange(n_ref), n_components=4, bin_cm=0.25, min_cover=0.4, min_maf=0.05)
        pcs, cov = project_pca_ridge(packed, np.arange(n_ref, n_ref + 20), model, lam=0.01)
        mean_hi = float(pcs[:10, 0].mean())
        mean_lo = float(pcs[10:, 0].mean())
        # Low-coverage pop-1 samples should retain same sign and >85% of high-coverage PC1 magnitude (vs ~25% under zero-imputation)
        self.assertGreater(mean_hi * mean_lo, 0.0)
        self.assertGreater(abs(mean_lo) / abs(mean_hi), 0.85)
        self.assertLess(float(cov[10:].mean()), 0.35)

    def test_logistic_auc_and_pc_strata_permutation(self) -> None:
        rng = np.random.default_rng(54321)
        X = rng.normal(size=(200, 3))
        p = 1.0 / (1.0 + np.exp(-(1.5 * X[:, 0] - 0.8 * X[:, 1])))
        y = (rng.random(200) < p).astype(np.float64)
        m0 = fit_logistic_ridge(np.zeros((200, 0)), y)
        m1 = fit_logistic_ridge(X, y)
        self.assertGreater(m0.deviance, m1.deviance + 20.0)
        self.assertGreater(auc_score(y > 0.5, m1.predict(X)), 0.75)
        b0 = expected_binary_brier(y, m0.predict(np.zeros((200, 0))))
        b1 = expected_binary_brier(y, m1.predict(X))
        self.assertGreater(b0 - b1, 0.05)
        pt, lo, hi = clustered_bootstrap_gain_ci(y, m0.predict(np.zeros((200, 0))), m1.predict(X), np.arange(200) // 4)
        self.assertGreater(lo, 0.0)
        self.assertLess(lo, pt)
        self.assertGreater(hi, pt)

        pcs = rng.normal(size=(180, 6))
        assay = np.array([0] * 120 + [1] * 60)
        cov = rng.uniform(0.2, 0.9, size=180)
        strata, exch = build_pc_strata(pcs, assay, cov, target_size=16)
        self.assertEqual(exch, 180)
        perm = permute_within_strata(rng, strata)
        self.assertEqual(sorted(perm.tolist()), list(range(180)))
        self.assertTrue(np.array_equal(strata[perm], strata))

    def test_logistic_ridge_never_diverges_on_rare_separated_targets(self) -> None:
        rng = np.random.default_rng(999)
        n = 1500
        X = rng.normal(size=(n, 14))
        # Extreme rare target (8 positives in 1500) with quasi-complete separation on col 0
        y = np.zeros(n, dtype=np.float64)
        top8 = np.argsort(X[:, 0])[-8:]
        y[top8] = 1.0
        m_null = fit_logistic_ridge(np.zeros((n, 0)), y, lam=1.0)
        m_full = fit_logistic_ridge(X, y, lam=1.0)
        self.assertLessEqual(m_full.deviance, m_null.deviance + 1e-6)
        b_null = expected_binary_brier(y, m_null.predict(np.zeros((n, 0))))
        b_full = expected_binary_brier(y, m_full.predict(X))
        self.assertLess(b_full, 0.02)
        self.assertLessEqual(b_full, b_null + 1e-4)

    def test_short_ld_em_recovers_planted_two_haplotypes(self) -> None:
        rng = np.random.default_rng(777)
        m = 24
        p_ref = np.full(m, 0.5)
        hap1 = np.array([1, 0] * 12, dtype=np.int8)
        hap2 = np.array([0, 1] * 12, dtype=np.int8)
        n = 150
        data = np.full((n, m), -1, dtype=np.int8)
        for i in range(n):
            if i < 50:
                base = np.where(rng.random(m) < 0.5, hap1, (rng.random(m) < p_ref).astype(np.int8))
            elif i < 100:
                base = np.where(rng.random(m) < 0.5, hap2, (rng.random(m) < p_ref).astype(np.int8))
            else:
                base = (rng.random(m) < p_ref).astype(np.int8)
            miss = rng.random(m) < 0.25
            base = np.where(miss, -1, base)
            data[i] = base
        model = _fit_local_templates(data, p_ref, window_seed=94005)
        self.assertIsNotNone(model)
        self.assertGreaterEqual(model["k"], 2)
        resp, valid, _ = _project_templates(data, p_ref, model["seq"], model["prior"])
        self.assertTrue(np.all(valid))
        # First 50 and next 50 should strongly concentrate on distinct templates
        mean_first = resp[:, :50].mean(axis=1)
        mean_second = resp[:, 50:100].mean(axis=1)
        self.assertNotEqual(int(np.argmax(mean_first)), int(np.argmax(mean_second)))

    def test_ibd_clade_core_discovery_and_em_carrier_discrimination(self) -> None:
        # Four fit individuals overlapping [10, 20) cM on chr21 -> single deduplicated core
        intervals = [
            [0, 1, 21, 8.0, 22.0],
            [0, 2, 21, 10.0, 20.0],
            [1, 3, 21, 10.0, 22.0],
            [2, 3, 21, 8.0, 20.0],
            [0, 99, 21, 10.0, 20.0],  # non-fit partner must not enter fit core discovery
        ]
        cores = _discover_fit_cores(intervals, {0, 1, 2, 3})
        self.assertEqual(len(cores), 1)
        self.assertEqual(cores[0]["chrom"], 21)
        self.assertEqual(cores[0]["fit_rows"], [0, 1, 2, 3])
        self.assertGreaterEqual(cores[0]["end_cm"] - cores[0]["start_cm"], 6.0)

        # Synthetic 8 cM core (80 markers): 4 fit carriers + 5 held-out carriers vs 20 background
        rng = np.random.default_rng(888)
        m = 80
        mu = rng.uniform(0.15, 0.85, size=m)
        var = np.full(m, 0.005)
        is_rare = np.zeros(m, dtype=bool)
        block = np.repeat(np.arange(8, dtype=np.int64), 10)
        shared_hap = (rng.random(m) < mu).astype(np.uint8)

        def sim_carrier(n_k: int) -> np.ndarray:
            other = (rng.random((n_k, m)) < mu[None, :]).astype(np.uint8)
            pick = rng.random((n_k, m)) < 0.5
            draws = np.where(pick, shared_hap[None, :], other) * 2
            draws[rng.random((n_k, m)) < 0.25] = 3
            return draws.astype(np.uint8)

        def sim_bg(n_k: int) -> np.ndarray:
            draws = (rng.random((n_k, m)) < mu[None, :]).astype(np.uint8) * 2
            draws[rng.random((n_k, m)) < 0.25] = 3
            return draws.astype(np.uint8)

        c_dos = sim_carrier(4)
        t_dos = np.vstack([sim_carrier(5), sim_bg(20)])
        fitted = _fit_haplotype_em(c_dos, block, 8, mu, var, is_rare)
        pat_sum, pat_hmm, max_pair, n_obs = _score_against_fit(fitted, c_dos, t_dos, block, 8, mu, var, is_rare)
        y_true = np.array([True] * 5 + [False] * 20)
        self.assertTrue(np.all(n_obs >= 35))
        self.assertGreater(auc_score(y_true, pat_hmm), 0.90)
        self.assertGreater(auc_score(y_true, pat_sum), 0.90)
        self.assertGreater(float(pat_hmm[:5].mean()), float(pat_hmm[5:].mean()))


if __name__ == "__main__":
    unittest.main()
