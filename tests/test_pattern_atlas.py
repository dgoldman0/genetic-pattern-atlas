"""Unit and integration tests for pattern_atlas (schema: 1 stdlib core + compute models)."""
from __future__ import annotations

from contextlib import redirect_stdout
from importlib.util import find_spec
from io import StringIO
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

from pattern_atlas import (
    SCHEMA_VERSION,
    AtlasStore,
    EvidenceBlock,
    PatternEdge,
    PatternVertex,
    PersonPatternIncidence,
    StoreInvariantError,
    content_id,
)
from pattern_atlas.cli import main as cli_main


class TestStdlibCoreAndCLI(unittest.TestCase):
    def _blk(self, view: str, role: str, c: int = 20, s: float = 0.0, e: float = 10.0) -> EvidenceBlock:
        return EvidenceBlock(
            block_id=content_id("blk", [view, role, c, s, e]),
            build="GRCh37", map_id="grch37_1240k_std", chrom=c, start_cm=s, end_cm=e,
            n_markers=40, marker_digest="a" * 64, source_release="rel", source_panel="panel",
            view_name=view, split_role=role,
        )

    def _build_fixture_store(self) -> tuple[AtlasStore, str, str]:
        st = AtlasStore(name="fixture-v1")
        st.register_person("M_CAT", "catalog", family_unit="U_CAT", fit_view="non_ibd_catalog")
        st.register_person("M_FIT", "fit", family_unit="U_FIT", fit_view="ibd_clusters")
        st.register_person("M_EVAL", "evaluation", family_unit="U_EVAL")

        b_cat = self._blk("non_ibd_catalog", "catalog", 20, 10.0, 10.5)
        b_fit = self._blk("ibd_clusters", "fit", 20, 0.0, 10.0)
        b_fit_p = self._blk("unified", "fit", 20, 10.0, 10.5)
        b_ev = self._blk("unified", "evaluation", 20, 0.0, 10.0)
        for b in (b_cat, b_fit, b_fit_p, b_ev):
            st.add_block(b)

        v_core = PatternVertex(
            vertex_id=content_id("vtx", ["core", 20, 0.0, 10.0]),
            version=1, builder="ibd_clade", kind="core_segment", fit_view="ibd_clusters",
            chrom=20, chroms=(20,), start_cm=0.0, end_cm=10.0,
            left_boundary_ci=(0.0, 2.0), right_boundary_ci=(10.0, 12.0),
            evidence_block_ids=(b_fit.block_id,), competing_set_id="cset_core",
            copy_resolution="multi_copy_mixture", profile_digest="b" * 64,
            n_fit_carriers=6, eff_mass_fit=5.6, ll_gain=14.2,
        )
        v_sld = PatternVertex(
            vertex_id=content_id("vtx", ["sld", 20, 10.0, 10.5]),
            version=1, builder="short_ld", kind="local_haplotype", fit_view="non_ibd_catalog",
            chrom=20, chroms=(20,), start_cm=10.0, end_cm=10.5,
            left_boundary_ci=(10.0, 10.0), right_boundary_ci=(10.5, 10.5),
            evidence_block_ids=(b_cat.block_id,), competing_set_id="cset_sld",
            copy_resolution="unresolved_pseudohaploid", profile_digest="c" * 64,
            n_fit_carriers=120, eff_mass_fit=115.0, ll_gain=55.0,
        )
        st.add_vertex(v_core)
        st.add_vertex(v_sld)
        st.add_incidence(
            PersonPatternIncidence(
                person_id="M_EVAL", genetic_id="G_EVAL", vertex_id=v_core.vertex_id,
                block_id=b_ev.block_id, view_name="unified", split_role="evaluation",
                posterior_any=0.92, posterior_copy0=None, posterior_copy1=None,
                posterior_both=None, posterior_neither=None, llr=3.8, n_obs_markers=35,
                supported=True, competing_set_id="cset_core", relation_class="cross_site_non_close",
            ),
            family_unit="U_EVAL",
        )
        st.add_edge(PatternEdge(
            edge_id=content_id("edg", [v_core.vertex_id, v_sld.vertex_id, "flank_short_ld_right"]),
            src_vertex_id=v_core.vertex_id, dst_vertex_id=v_sld.vertex_id,
            relation="flank_short_ld_right", builder="cross_scale", view_name="unified",
            split_role="fit", evidence_block_ids=(b_fit.block_id, b_fit_p.block_id),
            n_shared=5, eff_mass_joint=4.1, effect_size=0.32,
            competing_alternatives=({"alt_id": "unextended"},),
        ))
        return st, v_core.vertex_id, v_sld.vertex_id

    def test_schema_1_roundtrip_cli_and_stdlib_isolation(self) -> None:
        self.assertEqual(SCHEMA_VERSION, 1)
        with TemporaryDirectory() as tmp:
            p1, p2 = Path(tmp) / "run1", Path(tmp) / "run2"
            st1, vid_core, vid_sld = self._build_fixture_store()
            st2, _, _ = self._build_fixture_store()
            m1 = st1.save(p1, include_profiles=False)
            st2.save(p2, include_profiles=False)
            self.assertEqual(m1["schema"], 1)
            self.assertEqual(m1["census"]["cross_scale_edges"], 1)
            for fname in ("manifest.json", "person_registry.jsonl.gz", "evidence_blocks.jsonl.gz",
                          "pattern_vertices.jsonl.gz", "person_pattern_incidences.jsonl.gz",
                          "pattern_edges.jsonl.gz"):
                self.assertEqual((p1 / fname).read_bytes(), (p2 / fname).read_bytes())

            # Verify stdlib-only core imports even in a full compute environment.
            check_code = (
                "import sys; sys.modules.update(dict.fromkeys("
                "['numpy', 'genetic_network', 'genetic_kinship', 'adaptive_kinship'])); "
                "from pathlib import Path; "
                "import pattern_atlas.cli; "
                "from pattern_atlas import AtlasStore; "
                f"s = AtlasStore.load(Path({str(p1)!r}), load_profiles=False); "
                "assert s.census()['cross_scale_edges'] == 1"
            )
            subprocess.run([sys.executable, "-B", "-c", check_code], check=True)

            # Verify read-only CLI commands
            for argv in (
                ["verify", str(p1), "--json"],
                ["find", str(p1), "--chrom", "20"],
                ["inspect", str(p1), "--vertex", vid_core],
                ["person", str(p1), "--person-id", "M_EVAL"],
            ):
                buf = StringIO()
                with redirect_stdout(buf):
                    rc = cli_main(argv)
                self.assertEqual(rc, 0)
                self.assertTrue(len(buf.getvalue().strip()) > 0)

    def test_enforces_nuclear_family_and_evaluation_anti_leakage(self) -> None:
        st = AtlasStore()
        st.register_person("M1", "fit", family_unit="FAM_A", fit_view="ibd_clusters")
        with self.assertRaises(StoreInvariantError):
            st.register_person("M2", "evaluation", family_unit="FAM_A")
        b_ev = self._blk("unified", "evaluation")
        st.add_block(b_ev)
        with self.assertRaises(StoreInvariantError):
            st.add_vertex(PatternVertex(
                vertex_id="vtx_bad", version=1, builder="ibd_clade", kind="core_segment",
                fit_view="ibd_clusters", chrom=20, chroms=(20,), start_cm=0.0, end_cm=10.0,
                left_boundary_ci=None, right_boundary_ci=None, evidence_block_ids=(b_ev.block_id,),
                competing_set_id="cs", copy_resolution="unresolved_pseudohaploid",
                profile_digest="a" * 64, n_fit_carriers=3, eff_mass_fit=3.0, ll_gain=1.0,
            ))


@unittest.skipUnless(all(find_spec(name) for name in (
    "numpy", "genetic_network", "genetic_kinship", "adaptive_kinship"
)), "Install the compute extra for the numerical integration tests")
class TestMultiCopyAndModels(unittest.TestCase):
    def test_default_build_uses_regional_candidates_and_keeps_full_split_graph(self) -> None:
        from pattern_atlas.adapters import discovery

        source = Mock()
        source.screen.return_value = ({"A": 0, "B": 1}, None)
        source.panel.links = [Mock(a="A", b="B"), Mock(a="B", b="C")]
        source.regional_records = [{"map_id": discovery.MARKER_MAP, "a": "A", "b": "B"}]
        source.regional.return_value = source.regional_records
        with patch.object(discovery, "read_intervals", return_value=source) as read, \
                patch.object(discovery, "read_tsv", return_value=[]) as roster:
            result = discovery.load_screened_release(Path("release"), Path("panel.tsv"), "pin")
            read.assert_called_once_with(Path("release"), "pin")
            source.screen.assert_called_once_with(roster.return_value, reviews=("none",))
            source.regional.assert_called_once_with(result["index"], map_id="grch37_1240k_std")
            source.measured.assert_not_called()
            self.assertEqual(result["links"], [("A", "B"), ("B", "C")])
            self.assertEqual(result["regional_records"], source.regional_records)
            source.regional_records = [{"map_id": "different"}]
            with self.assertRaisesRegex(ValueError, "marker map"):
                discovery.load_screened_release(Path("release"), Path("panel.tsv"), "pin")

    def test_reference_model_failure_propagates(self) -> None:
        import numpy as np
        from pattern_atlas.adapters import discovery

        with patch.object(discovery, "prepare", side_effect=ImportError("unavailable model")):
            with self.assertRaisesRegex(ImportError, "unavailable model"):
                discovery.estimate_reference_frequencies(np.array([[0, 2], [2, 0]], dtype=np.uint8))

    def test_three_copy_12_person_cluster_beats_consensus(self) -> None:
        import numpy as np
        from pattern_atlas.models.baselines import auc_score, fit_logistic_ridge
        from pattern_atlas.models.haplotype import fit_multicopy_cluster, loo_multicopy_alleles, score_multicopy_cluster

        rng = np.random.default_rng(2027)
        m, n_blocks = 500, 10
        e_block = np.repeat(np.arange(n_blocks, dtype=np.int64), 50)
        mu = rng.uniform(0.15, 0.85, size=m)
        var = np.full(m, 0.005)
        is_rare = np.zeros(m, dtype=bool)
        haps = [(rng.random(m) < mu).astype(np.uint8) for _ in range(3)]

        def sim(hap, k):
            other = (rng.random((k, m)) < mu[None, :]).astype(np.uint8)
            d = np.where(rng.random((k, m)) < 0.5, hap[None, :], other) * 2
            d[rng.random((k, m)) < 0.15] = 3
            return d.astype(np.uint8)

        # 12 fit contributors: 4 on copy 0, 4 on copy 1, 4 on copy 2
        c_dos = np.vstack([sim(h, 4) for h in haps])
        cluster = fit_multicopy_cluster(c_dos, e_block, n_blocks, mu, var, is_rare)
        self.assertGreaterEqual(len(cluster.copies), 3)
        self.assertGreater(cluster.loco_gain, 10.0)

        # Held-out carriers from all 3 copies vs 24 background individuals
        t_pos = np.vstack([sim(h, 3) for h in haps])
        t_bg = ((rng.random((24, m)) < mu[None, :]).astype(np.uint8)) * 2
        t_bg[rng.random(t_bg.shape) < 0.15] = 3
        t_all = np.vstack([t_pos, t_bg])
        y_true = np.array([True] * len(t_pos) + [False] * len(t_bg))

        sc = score_multicopy_cluster(cluster, c_dos, t_all, e_block, n_blocks, mu, var, is_rare)
        auc_cons = auc_score(y_true, sc["consensus_hmm"])
        auc_mc = auc_score(y_true, sc["mix_sum"])
        self.assertGreater(auc_mc, 0.95)
        self.assertGreater(auc_mc, auc_cons)

        # Strict LOO allele Brier: multicopy beats single consensus, and per-copy short-LD blend stays valid
        p_sld_copies = np.stack([np.clip(0.5 * cp.p2_h1 + 0.5 * mu, 1e-4, 1.0 - 1e-4) for cp in cluster.copies], axis=0)
        preds = loo_multicopy_alleles(
            cluster, c_dos, t_pos, e_block, n_blocks, mu, var, is_rare, p_sld_copies=p_sld_copies
        )
        obs = (t_pos == 0) | (t_pos == 2)
        yt = (t_pos == 2).astype(np.float64)
        b_cons = float(((yt - preds["consensus"]) ** 2)[obs].mean())
        b_mc = float(((yt - preds["multicopy_loo"]) ** 2)[obs].mean())
        self.assertLess(b_mc, b_cons)
        self.assertEqual(preds["sld_loo"].shape, preds["multicopy_loo"].shape)
        self.assertTrue(np.all((preds["sld_loo"] > 0.0) & (preds["sld_loo"] < 1.0)))

        # Armijo-backtracked logistic never diverges on separated rare outcomes
        X = rng.normal(size=(800, 12))
        y = np.zeros(800)
        y[np.argsort(X[:, 0])[-5:]] = 1.0
        m0 = fit_logistic_ridge(np.zeros((800, 0)), y)
        m1 = fit_logistic_ridge(X, y)
        self.assertLessEqual(m1.deviance, m0.deviance + 1e-6)

    def test_loco_pca_suite_matches_direct_loco_pca(self) -> None:
        import numpy as np
        from pattern_atlas.models.baselines import fit_loco_pca, fit_loco_pca_suite

        rng = np.random.default_rng(777)
        n_people = 40
        m_per_chrom = 60
        total_m = m_per_chrom * 3
        dos = rng.choice([0, 2], size=(n_people, total_m), p=[0.6, 0.4]).astype(np.uint8)
        dos[rng.random(dos.shape) < 0.1] = 3
        # Pack into 2-bit packed bytes (4 markers per byte)
        n_bytes = (total_m + 3) // 4
        packed = np.zeros((n_people, n_bytes), dtype=np.uint8)
        for j in range(total_m):
            packed[:, j // 4] |= (dos[:, j] & 3) << (6 - 2 * (j % 4))
        tv_map = {
            c: (
                np.linspace(0.0, 29.5, m_per_chrom, dtype=np.float64),
                np.arange((c - 1) * m_per_chrom, c * m_per_chrom, dtype=np.int64),
            )
            for c in (1, 2, 3)
        }
        ref_rows = np.arange(n_people, dtype=np.int64)
        suite = fit_loco_pca_suite(packed, tv_map, ref_rows, target_chroms=(1, 2, 3), n_components=4)
        for c in (1, 2, 3):
            direct = fit_loco_pca(packed, tv_map, ref_rows, exclude_chroms=(c,), n_components=4)
            np.testing.assert_array_equal(suite[c].cols, direct.cols)
            np.testing.assert_allclose(suite[c].V, direct.V, atol=1e-10)
            np.testing.assert_allclose(suite[c].singular_values, direct.singular_values, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
