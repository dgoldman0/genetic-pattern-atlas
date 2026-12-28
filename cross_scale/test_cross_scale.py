"""Unit and synthetic tests for CrossScaleStore (schema v2) and copy-resolved LOO integration."""
from __future__ import annotations

from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cs_io import PILOT_CHROMS
from engine import _fit_two_copy_core, _loo_allele_predictions, _score_two_copy_blocks
from ibd_clade import _fit_haplotype_em
from schema import EvidenceBlock, PatternEdge, PatternVertex, PersonPatternIncidence, content_id
from store import CrossScaleStore, StoreInvariantError


class TestCrossScaleStoreV2(unittest.TestCase):
    def _blk(self, view: str, role: str, c: int = 21, s: float = 0.0, e: float = 0.5) -> EvidenceBlock:
        return EvidenceBlock(
            block_id=content_id("blk", [view, role, c, s, e]),
            build="GRCh37", map_id="grch37_1240k_std", chrom=c, start_cm=s, end_cm=e,
            n_markers=20, marker_digest="a" * 64, source_release="rel", source_panel="panel",
            view_name=view, split_role=role,
        )

    def _vtx(self, builder: str, kind: str, view: str, blk_id: str, tag: str) -> PatternVertex:
        return PatternVertex(
            vertex_id=content_id("vtx", [builder, kind, view, tag]),
            version=2, builder=builder, kind=kind, view_name=view,
            chrom=21, chroms=(21,), start_cm=0.0, end_cm=10.0 if kind == "core_segment" else 0.5,
            left_boundary_ci=(0.0, 0.0), right_boundary_ci=(0.5, 0.5),
            evidence_block_ids=(blk_id,), competing_set_id="cs_" + tag,
            copy_resolution="two_copy_mixture", profile_digest="b" * 64,
            n_fit_carriers=6, eff_mass_fit=5.5, ll_gain=12.0,
        )

    def test_allows_leak_free_cross_scale_edges_and_roundtrip(self) -> None:
        def make_store() -> CrossScaleStore:
            st = CrossScaleStore(name="cs-test")
            st.register_person("M_CAT", "catalog", family_unit="U_CAT", fit_view="non_ibd_catalog")
            st.register_person("M_FIT", "fit", family_unit="U_FIT", fit_view="ibd_clusters")
            st.register_person("M_EVAL", "evaluation", family_unit="U_EVAL")

            b_cat = self._blk("non_ibd_catalog", "catalog", 21, 0.0, 0.5)
            b_fit = self._blk("ibd_clusters", "fit", 21, 0.0, 10.0)
            b_fit_p = self._blk("unified_ibd", "fit", 21, 0.0, 0.5)
            b_ev = self._blk("unified_ibd", "evaluation", 21, 0.0, 10.0)
            for b in (b_cat, b_fit, b_fit_p, b_ev):
                st.add_block(b)

            v_sld = self._vtx("short_ld_v1", "local_haplotype", "non_ibd_catalog", b_cat.block_id, "sld")
            v_core = self._vtx("ibd_clade_v2", "core_segment", "ibd_clusters", b_fit.block_id, "core")
            st.add_vertex(v_sld)
            st.add_vertex(v_core)

            st.add_incidence(
                PersonPatternIncidence(
                    person_id="M_EVAL", genetic_id="G_EVAL", vertex_id=v_core.vertex_id, block_id=b_ev.block_id,
                    view_name="unified_ibd", split_role="evaluation", posterior_any=0.9,
                    posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
                    llr=4.0, n_obs_markers=40, supported=True, competing_set_id="cs_core", relation_class="same_site_non_close",
                ),
                family_unit="U_EVAL",
            )
            st.add_edge(PatternEdge(
                edge_id="edg_cs_1", src_vertex_id=v_core.vertex_id, dst_vertex_id=v_sld.vertex_id,
                relation="contains_scale", builder="cross_scale_v1", view_name="unified_ibd",
                split_role="fit", evidence_block_ids=(b_fit.block_id, b_fit_p.block_id),
                n_shared=5, eff_mass_joint=4.2, effect_size=0.35,
                competing_alternatives=({"alt_id": "background"},),
            ))
            st.set_profile("b" * 64, {"p": np.array([0.2, 0.8])})
            return st

        with TemporaryDirectory() as tmp:
            p1, p2 = Path(tmp) / "a", Path(tmp) / "b"
            m1 = make_store().save(p1)
            make_store().save(p2)
            self.assertEqual(m1["census"]["cross_scale_edges"], 1)
            for fname in ("manifest.json", "person_registry.jsonl.gz", "evidence_blocks.jsonl.gz",
                          "pattern_vertices.jsonl.gz", "person_pattern_incidences.jsonl.gz",
                          "pattern_edges.jsonl.gz", "profiles.npz"):
                self.assertEqual((p1 / fname).read_bytes(), (p2 / fname).read_bytes())
            loaded = CrossScaleStore.load(p1, verify_digests=True)
            self.assertEqual(loaded.validate()["cross_scale_edges"], 1)

    def test_rejects_nuclear_family_and_cross_view_leakage(self) -> None:
        st = CrossScaleStore()
        st.register_person("M_A", "fit", family_unit="FAM_1", fit_view="ibd_clusters")
        # Nuclear relative in same family unit cannot enter evaluation
        with self.assertRaises(StoreInvariantError):
            st.register_person("M_B", "evaluation", family_unit="FAM_1")

        # Catalog person cannot appear in evaluation projection
        st.register_person("M_CAT", "catalog", family_unit="FAM_2", fit_view="non_ibd_catalog")
        b_cat = self._blk("non_ibd_catalog", "catalog")
        b_ev = self._blk("unified_ibd", "evaluation")
        st.add_block(b_cat)
        st.add_block(b_ev)
        v_sld = self._vtx("short_ld_v1", "local_haplotype", "non_ibd_catalog", b_cat.block_id, "sld")
        st.add_vertex(v_sld)
        with self.assertRaises(StoreInvariantError):
            st.add_incidence(
                PersonPatternIncidence(
                    person_id="M_CAT", genetic_id="G_CAT", vertex_id=v_sld.vertex_id, block_id=b_ev.block_id,
                    view_name="unified_ibd", split_role="evaluation", posterior_any=0.8,
                    posterior_copy0=None, posterior_copy1=None, posterior_both=None, posterior_neither=None,
                    llr=1.5, n_obs_markers=12, supported=True, competing_set_id="cs_sld", relation_class="cross_scale_proj_evaluation",
                ),
                family_unit="FAM_2",
            )


class TestCopyResolvedLOO(unittest.TestCase):
    def test_two_copy_mixture_beats_single_consensus_on_heterogeneous_cluster(self) -> None:
        from partition import fit as p_fit, scores as p_scores

        rng = np.random.default_rng(2026)
        m = 500
        n_blocks = 10
        e_block = np.repeat(np.arange(n_blocks, dtype=np.int64), 50)
        mu = rng.uniform(0.15, 0.85, size=m)
        var = np.full(m, 0.005)
        is_rare = np.zeros(m, dtype=bool)
        # Two independent haplotypes inside one 6-contributor cluster (3 on copy 0, 3 on copy 1)
        hap0 = (rng.random(m) < mu).astype(np.uint8)
        hap1 = (rng.random(m) < mu).astype(np.uint8)

        def draw_carriers(hap: np.ndarray, k: int) -> np.ndarray:
            other = (rng.random((k, m)) < mu[None, :]).astype(np.uint8)
            pick = rng.random((k, m)) < 0.5
            d = np.where(pick, hap[None, :], other) * 2
            d[rng.random((k, m)) < 0.15] = 3
            return d.astype(np.uint8)

        c_dos = np.vstack([draw_carriers(hap0, 3), draw_carriers(hap1, 3)])
        t_pos = np.vstack([draw_carriers(hap0, 4), draw_carriers(hap1, 4)])
        fitted_v1 = _fit_haplotype_em(c_dos, e_block, n_blocks, mu, var, is_rare)
        two_copy = _fit_two_copy_core(c_dos, e_block, n_blocks, mu, var, is_rare)
        v2_llr, _ = _score_two_copy_blocks(two_copy, t_pos, e_block, n_blocks)
        s_ref, s_one, _ = p_scores(p_fit(c_dos, e_block, n_blocks, mu, var, is_rare), t_pos, e_block, n_blocks)
        self.assertLess(float(np.max(np.abs(v2_llr - s_ref))), 1e-12)
        self.assertGreater(float(v2_llr.mean()), 2.0)
        self.assertGreater(float(v2_llr.mean()), float(s_one.mean()) + 1.0)

        core = {
            "n_blocks": n_blocks,
            "e_block": e_block,
            "mu": mu,
            "var": var,
            "is_rare": is_rare,
            "c_dos": c_dos,
            "fitted_v1": fitted_v1,
            "two_copy": two_copy,
        }
        preds = _loo_allele_predictions(core, t_pos, mu.copy(), np.repeat(mu[None, :], len(t_pos), axis=0))
        obs = (t_pos == 0) | (t_pos == 2)
        yt = (t_pos == 2).astype(np.float64)
        b_v1 = float(((yt - preds["ibd_v1"]) ** 2)[obs].mean())
        b_v2 = float(((yt - preds["ibd_v2_loo"]) ** 2)[obs].mean())
        self.assertLess(b_v2, b_v1)


if __name__ == "__main__":
    unittest.main()
