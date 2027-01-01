"""Local support, missingness, conditional combinations and deterministic storage."""
from __future__ import annotations

from contextlib import redirect_stdout
from dataclasses import replace
from importlib.util import find_spec
from io import StringIO
from itertools import product
import json
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from pattern_atlas import AtlasStore, EvidenceBlock, PatternVertex, StoreInvariantError
from pattern_atlas.cli import main as cli
from pattern_atlas.projections import Projections, write_projections


@unittest.skipUnless(all(find_spec(name) for name in (
    "numpy", "genetic_network", "genetic_kinship", "adaptive_kinship"
)), "Install the pinned compute extra to test local discovery")
class PopulationTests(unittest.TestCase):
    def setUp(self):
        import numpy as np
        from pattern_atlas.builders import recurrence as rec
        self.np = np
        self.rec = rec
        self.half = np.repeat([0, 1], 256)
        self.everyone = (1 << len(self.half))-1

    def event(self, key, values, start, region=0):
        return self.rec.Event(key, start, start + .5, region, self.everyone, self.rec.mask(values))

    def matcher(self):
        return self.rec.Matcher(self.half, self.half)

    def fixture(self):
        # Marginally independent endpoints. Conditioning on the middle selects equal endpoints.
        a, b = self.np.tile(self.np.repeat(list(product([0, 1], repeat=2)), 64, axis=0), (2, 1)).T
        return [self.event("A", a, 0), self.event("X", a == b, .5), self.event("C", b, 1)]

    def test_catalog_name_is_independent_of_the_snapshot(self):
        from pattern_atlas.builders.local_graph import assemble
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "seal.json").write_text("{}")
            store = AtlasStore(name="archived-input", metadata={"review_policy": "catalog_v2"})
            report = {"totals": {"review": []}, "pins": {"parent": "digest"},
                      "partition": {"review_policy": "catalog_with_udg_damage"}}
            with patch.object(store, "save", return_value={"census": {}}):
                assemble(store, [], root, root, {}, report)
            self.assertEqual(store.name, "atlas-catalog")
            self.assertEqual(store.metadata["review_policy"], "catalog_with_udg_damage")
            self.assertEqual(store.metadata["local_population"]["parent"], "digest")

    def test_legacy_policy_selects_the_same_review_classes(self):
        from pattern_atlas.adapters.discovery import CATALOG_REVIEW_PRESETS
        from pattern_atlas.builders import run_build
        from pattern_atlas.format import REVIEW_ORDER
        for name in ("catalog_with_udg_damage", "catalog_v2"):
            with patch.object(run_build, "run_build", return_value={}) as build, redirect_stdout(StringIO()):
                run_build.main(["--release-dir", ".", "--panel-dir", ".", "--out-dir", ".",
                                "--mode", "catalog", "--review-policy", name])
            policy = build.call_args.kwargs["review_policy"]
            self.assertEqual(policy, "catalog_with_udg_damage")
            self.assertEqual(CATALOG_REVIEW_PRESETS[policy], REVIEW_ORDER)
        self.assertNotIn("damage_recorded", CATALOG_REVIEW_PRESETS["catalog"])

    def test_conditional_combination_without_pair_hits(self):
        matcher = self.matcher()
        hits = list(self.rec.search_templates([[x] for x in self.fixture()], matcher))
        self.assertEqual([h["parts"] for h in hits], [["A", "X", "C"]])
        self.assertEqual((hits[0]["joint"], hits[0]["expected"], hits[0]["callable"]), (128, 64, 256))
        self.assertEqual(matcher.counts["template_pair"]["tested"], 3)
        self.assertEqual(matcher.counts["triple"]["selected"], 1)

    def test_all_parts_must_match_in_the_same_people(self):
        a, x, c = self.fixture()
        c = replace(c, match=c.match & ~a.match)
        self.assertIsNone(self.matcher().select("triple", [a, x, c]))
        pool = self.rec.mask(self.half == 1)
        missing = replace(a, observed=pool, match=a.match & pool)
        matcher = self.matcher()
        self.assertIsNone(matcher.select("triple", [missing, x, c]))
        self.assertEqual(matcher.counts["triple"]["sparse"], 1)
        self.assertIsNone(self.matcher().select("pair", [a, replace(c, match=0)]))

    def test_strata_remove_ancestry_and_breaks_block_paths(self):
        a, x, c = self.fixture()
        same = replace(c, match=a.match)
        self.assertTrue(self.matcher().select("pair", [a, same]))
        labels = 2*self.half + self.rec.indices(a.match, len(self.half))
        conditioned = self.rec.Matcher(self.half, labels)
        self.assertIsNone(conditioned.select("pair", [a, same]))
        self.assertEqual(conditioned.counts["pair"]["no_variance"], 1)
        self.assertEqual(list(self.rec.search_templates([[a], [x], [replace(c, region=1)]], self.matcher())), [])

    def test_extensions_retested_from_both_sides(self):
        a, x, c = self.fixture()
        # Both internal states match all participants. Both ends recur together.
        y = replace(x, key="Y", start=1., end=1.5, match=self.everyone)
        d = replace(a, key="D", start=1.5, end=2.)
        x = replace(x, match=self.everyone)
        self.assertTrue(self.matcher().select("extension", [a, x, y, d]))
        self.assertIsNone(self.matcher().select("extension", [a, x, y, replace(d, match=c.match)]))

    def test_rare_pairs_and_disjoint_neighbor(self):
        a, _, c = self.fixture()
        left = replace(a, key="10", bp=9, end=0.)
        right = replace(a, key="11", bp=10, start=.4, end=.4)
        hits = list(self.rec.search_rare([left, right], [[a], [replace(c, match=a.match)]], self.matcher()))
        self.assertEqual([h["search"] for h in hits], ["rare_pair", "mixed_pair"])
        self.assertEqual(list(self.rec.search_rare([left, replace(right, bp=9)], [], self.matcher())), [])

    def test_one_representative_and_no_held_out_selection(self):
        from pattern_atlas.builders.populate import check_partition, representative_rows
        candidates = [[0, 1, 0, 0, 0, key, key, 0, "family"] for key in ("b", "a")]
        self.assertEqual(representative_rows(candidates), [candidates[1]])
        with self.assertRaises(ValueError):
            self.rec.strata(candidates, self.np.zeros((2, 10)), self.np.ones(2))
        with self.assertRaises(ValueError):
            self.rec.Matcher(self.half*0, self.half).select("pair", self.fixture()[:2])
        store = AtlasStore()
        store.register_person("a", "evaluation", "family")
        with self.assertRaises(ValueError):
            check_partition(store, {"roles": {"catalog": [candidates[1]]}})

    def test_quantized_observations_and_competition(self):
        from pattern_atlas.builders.populate import project
        np = self.np
        packed = np.array([[0, 0], [255, 255], [170, 170], [85, 85]], dtype=np.uint8)
        seq = np.array([[0.]*8, [1.]*8])
        obs, scores = project(packed, np.arange(4), np.arange(8), seq, np.full(8,.5), [1.,1.], 4)
        self.assertEqual(obs.tolist(), [8,0,8,0])
        self.assertTrue((scores[:, [1,3]] == 65535).all())
        self.assertGreater(scores[0,0], 32767)
        self.assertGreater(scores[1,2], 32767)
        self.assertTrue((scores[:,[0,2]].sum(axis=0) <= 65535).all())

    def test_rejects_wrong_base_pin(self):
        from pattern_atlas.builders.populate import check_inputs
        with TemporaryDirectory() as tmp:
            p = Path(tmp)
            (p / "manifest.json").write_text("{}")
            with self.assertRaisesRegex(ValueError, "parent"):
                check_inputs(p, p, "catalog")

    def test_refit_keeps_the_benchmark_on_its_own_parent(self):
        from pattern_atlas.builders.inputs import COLLECTION, PINS, REFIT_COLLECTION, REFIT_PARENT, population_pins
        new = population_pins("catalog", REFIT_COLLECTION)
        self.assertEqual(new["parent"], REFIT_PARENT)
        self.assertNotEqual(new["parent"], PINS["catalog"]["parent"])
        self.assertEqual(dict(new, parent=PINS["catalog"]["parent"]), population_pins("catalog", COLLECTION))
        for mode, col in [("benchmark", REFIT_COLLECTION), ("catalog", "0"*64)]:
            with self.assertRaisesRegex(ValueError, "Unregistered"):
                population_pins(mode, col)

    def test_graph_roundtrip_and_recipe_support(self):
        from pattern_atlas.builders.local_graph import add_hits
        st = AtlasStore(metadata={"source_release": "rel", "local_population": {"parent":"base"}})
        people = [["p", "g"], ["q", "h"]]
        for pid, _ in people:
            st.register_person(pid, "catalog", fit_view="non_ibd_catalog")
        for i, key in enumerate("AXC"):
            b = EvidenceBlock(key, "GRCh37", "map", 1, i*.5, i*.5+.5, 8, "0"*64,
                              "rel", "panel", "non_ibd_catalog", "catalog")
            st.add_block(b)
            st.add_vertex(PatternVertex(key, 1, "short_ld", "local_haplotype", b.view_name, 1,
                                        (1,), b.start_cm, b.end_cm, None, None, (key,), key,
                                        "unresolved_pseudohaploid", key, 1, 1., 0.))
            st.set_profile(key, {"a": self.np.ones(2)})
        hit = self.matcher().select("triple", self.fixture())
        add_hits(st, 1, [hit], [])
        vid = st.find_vertices(kind="compound_branch")[0].vertex_id
        self.assertEqual(st.check_disjoint_evidence([vid, "X"]), ["X"])
        with TemporaryDirectory() as tmp:
            p = Path(tmp)
            raw = struct.pack("<4H", 6, 0, 49000, 65535)
            groups = [([k], raw) for k in "AXC"]
            write_projections(p/"compact", people, groups)
            st.projections = Projections(p/"compact", st)
            self.assertEqual(st.projections.audit(), {"supported": 3, "unassessed": 3})
            st.save(p/"saved")
            loaded = AtlasStore.load(p/"saved")
            self.assertEqual(len(loaded.vertex_edges(vid)), 3)
            with self.assertRaisesRegex(StoreInvariantError, "partial store"):
                AtlasStore.load(p/"saved", load_incidences=False).save(p/"partial")
            self.assertEqual(loaded.save(p/"copy"), json.loads((p/"saved"/"manifest.json").read_text()))
            output = StringIO()
            with redirect_stdout(output):
                self.assertEqual(cli(["observations", str(p/"saved"), "--vertex", vid, "--all"]), 0)
            a, b = map(json.loads, output.getvalue().splitlines())
            self.assertTrue(a["match"])
            self.assertIsNone(b["match"])
            with (p/"saved"/"projections.zip").open("ab") as f:
                f.write(b"!")
            with self.assertRaises(StoreInvariantError):
                AtlasStore.load(p/"saved")
            st.edges.pop(next(iter(st.edges)))
            with self.assertRaisesRegex(StoreInvariantError, "component"):
                st.validate()

    def test_marker_binding_reconstructs_a_shared_sequence(self):
        from hashlib import sha256
        from pattern_atlas.builders.bindings import profile_key, rebind, sequence_key
        np = self.np
        store = AtlasStore()
        # Two loci have the same rounded shape. Only the second column survived in the old archive.
        seq = np.array([1.0-1e-14])
        old = sequence_key(seq)
        groups = {1: {}}
        for i in range(2):
            key = str(i)
            md = sha256(i.to_bytes(8, "little")).hexdigest()
            block = EvidenceBlock(key, "GRCh37", "map", 1, i, i+.5, 1, md, "rel", "panel",
                                  "non_ibd_catalog", "catalog")
            store.add_block(block)
            v = PatternVertex(key, 1, "short_ld", "local_haplotype", block.view_name, 1,
                              (1,), i, i+.5, None, None, (key,), key, "unresolved_pseudohaploid",
                              old, 1, 1., 0.)
            store.add_vertex(v)
            groups[1][(i, i+.5)] = [v]
        store.set_profile(old, {"cols": np.array([1]), "p_ref": np.array([.5]), "seq": seq})
        with self.assertRaisesRegex(StoreInvariantError, "Conflicting payloads"):
            store.set_profile(old, dict(store.profiles[old], cols=np.array([0])))
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "original"
            store.save(p)
            with self.assertRaisesRegex(StoreInvariantError, "marker digest"):
                AtlasStore.load(p, load_profiles=True)
            with self.assertRaisesRegex(StoreInvariantError, "original manifest"):
                AtlasStore.load(p, load_profiles=True, repair_profile_manifest="0"*64)
            pin = sha256((p/"manifest.json").read_bytes()).hexdigest()
            store = AtlasStore.load(p, load_profiles=True, repair_profile_manifest=pin)
        tv = {1: (np.array([0,1]), np.array([0,1]))}
        raw = np.array([[0],[170]], dtype=np.uint8)
        stale = store.blocks["0"]
        store.blocks["0"] = replace(stale, marker_digest="invalid")
        with self.assertRaisesRegex(ValueError, "marker digest"):
            rebind(store, groups, raw, tv, np.arange(2))
        store.blocks["0"] = stale
        report = rebind(store, groups, raw, tv, np.arange(2))
        from pattern_atlas.builders.bindings import verify_profiles
        self.assertEqual(verify_profiles(store, groups, raw, tv, np.arange(2))["checked"], 2)
        with self.assertRaisesRegex(ValueError, "marker grid"):
            verify_profiles(store, groups, raw, tv, np.array([0]))
        self.assertEqual(report["wrong_grid"], 1)
        self.assertEqual(len(store.profiles), 2)
        for key, vertex in store.vertices.items():
            data = store.profiles[vertex.profile_digest]
            self.assertEqual(data["cols"].tolist(), [int(key)])
            self.assertEqual(profile_key(data), vertex.profile_digest)
            self.assertEqual(sequence_key(data["seq"]), old)
            self.assertNotEqual(profile_key(dict(data, p_ref=np.array([.1]))), vertex.profile_digest)

        store.profiles[vertex.profile_digest]["seq"][0] = .25
        with self.assertRaisesRegex(ValueError, "profile key"):
            verify_profiles(store, groups, raw, tv, np.arange(2))

    def test_overlapping_pairs_share_evidence_without_carriage_claim(self):
        from pattern_atlas.builders.local_graph import add_hits
        st = AtlasStore(metadata={"source_release": "rel", "local_population": {"parent": "base"}})
        a, _, c = self.fixture()
        hit = self.matcher().select("rare_pair", [a, replace(c, match=a.match)])
        markers = [dict(cm=.1*i, bp=i+1, col=i, draw=1) for i in range(3)]
        hits = [dict(hit, key=str(i), markers=markers[i:i+2]) for i in range(2)]
        keys = list(add_hits(st, 1, hits, []).values())
        self.assertEqual(len(st.check_disjoint_evidence(keys)), 1)
        edge, = st.vertex_edges(keys[0])
        self.assertEqual(edge.relation, "overlaps")
        self.assertFalse(edge.metrics["joint_carriage_tested"])
        with self.assertRaises(StoreInvariantError):
            st.add_edge(replace(edge, edge_id="wrong", n_shared=1))
        st.validate()

    def test_verify_serial_checks_summary_and_output_digests(self):
        from dataclasses import dataclass
        from unittest.mock import patch
        from pattern_atlas.builders import populate

        @dataclass(frozen=True)
        class FakeShared:
            folder: Path

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            names = ("22.bin", "index-22.json", "observed-22.json", "shuffle-22.json")
            for name in names:
                (root / name).write_text(f"payload:{name}", encoding="utf-8")
            expected = [{"chrom": 22, "coverage": {"short_windows": 1}}]

            def matching_worker(chrom):
                self.assertEqual(chrom, 22)
                for name in names:
                    (populate._shared.folder / name).write_text(f"payload:{name}", encoding="utf-8")
                return {"chrom": 22, "coverage": {"short_windows": 1}}

            sentinel = FakeShared(root)
            with patch.object(populate, "_shared", sentinel), \
                    patch.object(populate, "population_chromosome", side_effect=matching_worker):
                populate.verify_serial(expected)
                self.assertIs(populate._shared, sentinel)

            def bad_summary(chrom):
                matching_worker(chrom)
                return {"chrom": 22, "coverage": {"short_windows": 2}}

            with patch.object(populate, "_shared", sentinel), \
                    patch.object(populate, "population_chromosome", side_effect=bad_summary):
                with self.assertRaisesRegex(ValueError, "summary mismatch"):
                    populate.verify_serial(expected)
                self.assertIs(populate._shared, sentinel)

            def bad_file(chrom):
                out = matching_worker(chrom)
                (populate._shared.folder / "shuffle-22.json").write_text("tampered", encoding="utf-8")
                return out

            with patch.object(populate, "_shared", sentinel), \
                    patch.object(populate, "population_chromosome", side_effect=bad_file):
                with self.assertRaisesRegex(ValueError, "output mismatch: shuffle-22.json"):
                    populate.verify_serial(expected)
                self.assertIs(populate._shared, sentinel)

    def test_audit_refit_branch_enforces_pins_and_rejects_benchmark(self):
        from hashlib import sha256
        from unittest.mock import patch
        from audits import population as audit_mod
        from pattern_atlas.builders.bindings import profile_key
        from pattern_atlas.builders.inputs import GRID, PINS, REFIT_COLLECTION, REFIT_GRAPH

        np = self.np
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            parent_dir = root / "parent"
            cat_root = root / "catalog"
            cat_store = cat_root / "store"
            cat_root.mkdir()

            payload = {"cols": np.array([0], dtype=np.int64),
                       "p_ref": np.array([0.5], dtype=np.float64),
                       "seq": np.array([0.8], dtype=np.float64)}
            pkey = profile_key(payload)
            md = sha256((0).to_bytes(8, "little")).hexdigest()

            parent = AtlasStore(
                name="atlas-catalog",
                metadata={"source_collection": REFIT_COLLECTION, "source_release": REFIT_GRAPH},
            )
            parent.register_person("P1", "catalog", fit_view="non_ibd_catalog")
            blk = EvidenceBlock("b0", "GRCh37", "grch37_1240k_std", 1, 0.0, 0.5, 1, md,
                                REFIT_GRAPH, "panel", "non_ibd_catalog", "catalog")
            parent.add_block(blk)
            vtx = PatternVertex("v0", 1, "short_ld", "local_haplotype", blk.view_name, 1,
                                (1,), 0.0, 0.5, None, None, ("b0",), "c0",
                                "unresolved_pseudohaploid", pkey, 1, 1.0, 0.0)
            parent.add_vertex(vtx)
            parent.set_profile(pkey, payload)
            parent.save(parent_dir)
            parent_digest = sha256((parent_dir / "manifest.json").read_bytes()).hexdigest()

            seal_path = cat_root / "seal.json"
            seal_path.write_text("{}\n", encoding="utf-8")
            seal_digest = sha256(seal_path.read_bytes()).hexdigest()
            pins = dict(PINS["catalog"], parent=parent_digest, collection=REFIT_COLLECTION, markers=GRID)

            cat = AtlasStore(
                name="atlas-catalog",
                metadata={
                    "source_collection": REFIT_COLLECTION,
                    "source_release": REFIT_GRAPH,
                    "local_population": dict(pins, nomination_digest=seal_digest),
                },
            )
            cat.register_person("P1", "catalog", fit_view="non_ibd_catalog")
            cat.add_block(blk)
            cat.add_vertex(vtx)
            cat.set_profile(pkey, payload)
            write_projections(cat_root / "tmp_proj.zip", [["P1", "P1.AG"]], [([vtx.vertex_id], struct.pack("<2H", 6, 49000))])
            cat.projections = Projections(cat_root / "tmp_proj.zip", cat)
            cat.save(cat_store)
            (cat_root / "tmp_proj.zip").unlink()

            totals = {"observed": {}, "shuffle": {}, "review": []}
            pop_report = {
                "pins": pins,
                "binding": {"checked": 1, "profiles": 1, "wrong_grid": 0},
                "store_census": cat.census(),
                "chromosomes": [{"chrom": 1, "coverage": {"short_windows": 1, "supported_windows": 1, "unassessed_windows": 0},
                                 "observed": {}, "shuffle": {}}],
                "totals": totals,
            }
            (cat_root / "population.json").write_text(json.dumps(pop_report), encoding="utf-8")

            fake_pins = lambda mode, col: dict(PINS["catalog"], parent=parent_digest)
            with patch.object(audit_mod, "population_pins", side_effect=fake_pins):
                with self.assertRaisesRegex(ValueError, "original catalog"):
                    audit_mod.audit(parent_dir, cat_root, root / "bench")
                result = audit_mod.audit(parent_dir, cat_root, None)
                self.assertEqual(result["binding"], pop_report["binding"])
                self.assertEqual(result["census"], cat.census())
                self.assertEqual(result["recount"]["wrong_first_template_grid_windows"], 0)
                self.assertEqual(set(result["pins"]), {"store/manifest.json", "population.json", "seal.json"})

                # Wrong graph digest must be rejected on the fresh refit path
                with patch.object(audit_mod, "REFIT_GRAPH", "0" * 64):
                    with self.assertRaisesRegex(ValueError, "Wrong graph"):
                        audit_mod.audit(parent_dir, cat_root, None)
