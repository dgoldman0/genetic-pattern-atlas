"""Standard-library-only unit tests for manifest-pinned external supplements and CLI."""
from __future__ import annotations

import contextlib
from hashlib import sha256
import io
import json
from pathlib import Path
import tempfile
import unittest

from pattern_atlas.cli import main as cli_main
from pattern_atlas.format import EvidenceBlock, PatternVertex, canonical_json
from pattern_atlas.research.supplements import build_archaic_supplement
from pattern_atlas.store import AtlasStore
from pattern_atlas.supplements import SupplementCatalog, write_supplement


def _build_minimal_store(store_dir: Path) -> tuple[AtlasStore, str, str]:
    store = AtlasStore(name="test-supp-store")
    store.register_person("P1", "catalog", "F1", fit_view="non_ibd_catalog")
    store.register_person("P2", "fit", "F2", fit_view="non_ibd_catalog")
    markers = [
        {"col": 100, "bp": 67_000_000, "cm": 60.1, "draw": 1, "p_ref": 0.01},
        {"col": 105, "bp": 67_500_000, "cm": 60.5, "draw": 1, "p_ref": 0.01},
    ]
    bids = []
    for k, m in enumerate(markers, start=1):
        bid = f"blk_000000000000000{k}"
        bids.append(bid)
        store.add_block(
            EvidenceBlock(
                block_id=bid,
                build="GRCh37",
                map_id="grch37_1240k_std",
                chrom=14,
                start_cm=m["cm"],
                end_cm=m["cm"],
                n_markers=1,
                marker_digest=f"{k}" * 64,
                source_release="rel_test",
                source_panel="panel_test",
                view_name="non_ibd_catalog",
                split_role="catalog",
                provenance={"column": m["col"], "bp": m["bp"]},
            )
        )
    vtx = PatternVertex(
        vertex_id="vtx_0000000000000001",
        version=1,
        builder="rare_pair",
        kind="observed_pair",
        fit_view="non_ibd_catalog",
        chrom=14,
        chroms=(14,),
        start_cm=60.1,
        end_cm=60.5,
        left_boundary_ci=None,
        right_boundary_ci=None,
        evidence_block_ids=tuple(bids),
        competing_set_id="cset_0000000000000001",
        copy_resolution="unresolved_pseudohaploid",
        profile_digest=sha256(canonical_json(markers).encode()).hexdigest(),
        n_fit_carriers=5,
        eff_mass_fit=4.5,
        ll_gain=0.0,
        metadata={"markers": markers},
    )
    store.add_vertex(vtx)
    store.save(store_dir)
    manifest_sha = sha256((store_dir / "manifest.json").read_bytes()).hexdigest()
    return store, manifest_sha, vtx.vertex_id


class SupplementTests(unittest.TestCase):
    def test_manifest_pin_enforcement_and_deterministic_roundtrip(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            store_dir = root / "store"
            store, manifest_sha, vid = _build_minimal_store(store_dir)
            from pattern_atlas.components import rare_components
            cid = rare_components(store)[0].cluster_id

            payload = {
                "supplement_schema": 1,
                "name": "example-annotation-v1",
                "description": "Generic external annotation test",
                "store_manifest": manifest_sha,
                "source_report": "example.json",
                "source_report_sha256": "c" * 64,
                "annotations": [
                    {
                        "annotation_id": "ann_cluster_1",
                        "target_kind": "rare_cluster",
                        "target_id": cid,
                        "chrom": 14,
                        "start_bp": 67_000_000,
                        "end_bp": 67_500_000,
                        "category": "class_alpha",
                        "summary": {"score": 0.9},
                    }
                ],
                "companion_patterns": [
                    {
                        "pattern_id": "comp_01",
                        "chrom": 14,
                        "start_bp": 67_100_000,
                        "end_bp": 67_400_000,
                        "category": "class_alpha",
                        "novel_vs_catalog": False,
                        "metrics": {"r": 0.58},
                    },
                    {
                        "pattern_id": "comp_02",
                        "chrom": 13,
                        "start_bp": 110_108_969,
                        "end_bp": 110_110_343,
                        "category": "class_beta",
                        "novel_vs_catalog": True,
                        "metrics": {"r": 0.57},
                    },
                ],
            }
            p1 = root / "supp1.json"
            p2 = root / "supp2.json"
            h1 = write_supplement(p1, payload)
            # Reversed order input must produce byte-identical output
            payload_rev = dict(payload, companion_patterns=list(reversed(payload["companion_patterns"])))
            h2 = write_supplement(p2, payload_rev)
            self.assertEqual(h1, h2)

            sc = SupplementCatalog.open(store_dir, p1)
            self.assertEqual(sc.census()["n_annotations"], 1)
            self.assertEqual(sc.census()["companion_novel_vs_catalog"], 1)
            self.assertEqual(len(sc.find_companion(novel_only=True)), 1)

            # Vertex lookup resolves rare_pair -> parent rare cluster AND overlapping companion pattern
            hit = sc.for_vertex(store, vid)
            self.assertEqual(len(hit["annotations"]), 1)
            self.assertEqual(hit["annotations"][0]["target_id"], cid)
            self.assertEqual(len(hit["overlapping_companion_patterns"]), 1)
            self.assertEqual(hit["overlapping_companion_patterns"][0]["pattern_id"], "comp_01")

            # Wrong manifest pin must fail fast
            bad_path = root / "bad.json"
            write_supplement(bad_path, dict(payload, store_manifest="0" * 64))
            with self.assertRaises(ValueError):
                SupplementCatalog.open(store_dir, bad_path)

            # CLI inspect --supplement and CLI supplement query both work stdlib-only
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = cli_main(["inspect", str(store_dir), "--vertex", vid, "--supplement", str(p1)])
            self.assertEqual(rc, 0)
            ins = json.loads(buf.getvalue())
            self.assertEqual(ins["supplement"]["supplement_name"], "example-annotation-v1")
            self.assertEqual(len(ins["supplement"]["annotations"]), 1)

            buf2 = io.StringIO()
            with contextlib.redirect_stdout(buf2):
                rc2 = cli_main(["supplement", str(store_dir), str(p1), "--section", "companion", "--novel", "--json"])
            self.assertEqual(rc2, 0)
            out2 = json.loads(buf2.getvalue())
            self.assertEqual(len(out2["companion_patterns"]), 1)
            self.assertEqual(out2["companion_patterns"][0]["pattern_id"], "comp_02")

    def test_build_archaic_supplement_deterministic(self):
        archaic_json = Path(__file__).resolve().parents[1] / "audits" / "archaic.json"
        if not archaic_json.is_file():
            self.skipTest("archaic.json not present")
        with tempfile.TemporaryDirectory() as td:
            out1 = Path(td) / "s1.json"
            out2 = Path(td) / "s2.json"
            r1 = build_archaic_supplement(archaic_json, out1)
            r2 = build_archaic_supplement(archaic_json, out2)
            self.assertEqual(r1["supplement_sha256"], r2["supplement_sha256"])
            self.assertEqual(r1["n_companion_patterns"], 73)
            self.assertEqual(r1["n_companion_novel"], 15)
            # Load via SupplementCatalog using exact pinned store manifest
            manifest_pin = json.loads(archaic_json.read_text())["pins"]["store_manifest"]
            sc = SupplementCatalog(manifest_pin, out1)
            self.assertEqual(sc.census()["n_companion_patterns"], 73)
            self.assertEqual(len(sc.find_companion(novel_only=True)), 15)
            self.assertGreater(len(sc.find_annotations(target_id="rcl_8e72de4066a9e2c3")), 0)


if __name__ == "__main__":
    unittest.main()
