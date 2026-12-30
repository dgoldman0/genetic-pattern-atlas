"""Known temporal graphs, input binding and checks against the published study records."""
from collections import Counter
from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
from types import SimpleNamespace
import unittest

from pattern_atlas import AtlasStore, EvidenceBlock, PatternVertex, StoreInvariantError, content_id
from pattern_atlas.components import CatalogMember, catalog_members
from pattern_atlas.history import Catalog, Containment, Event, HistoryGraph, Period, Scenario, Timeline
from pattern_atlas.research.history import REPORTS, build_history, proposed_events
from pattern_atlas.research.pins import STORE_MANIFEST_PIN

ROOT = Path(__file__).resolve().parents[1]
REPORT_DIR = ROOT / "audits"
INPUT = "synthetic.json"
PINS = {INPUT: sha256(b"fixture").hexdigest()}


class TestGraph(unittest.TestCase):
    def setUp(self):
        self.catalog = Catalog("1" * 64, {key: CatalogMember(i // 2 + 1, (key,))
                                           for i, key in enumerate("abcdefghijkl")})
        self.graph = HistoryGraph(self.catalog, PINS)

    def timeline(self, members, start, *, context="study", state="strong", variant=""):
        row = Timeline(context, self.graph.define(members), (Period(start, start+10, state),),
                       INPUT, "known", variant=variant)
        self.graph.add_timeline(row)
        return row

    def test_multilocus_nested_overlaps_do_not_create_ancestry(self):
        core = self.timeline("abc", 0)
        self.assertEqual(core.pattern_id, self.graph.define("bca"))
        self.assertEqual(len(self.graph.patterns[core.pattern_id]), 3)
        for whole in (self.timeline("abcd", 0), self.timeline("abce", 0)):
            self.graph.add_containment(Containment(whole.key, core.key, "shared_core_in"))
        self.graph.validate()
        out = self.graph.inspect(pattern=core.pattern_id)
        self.assertEqual([v["chrom"] for v in out["members"].values()], [1, 1, 2])
        self.assertEqual(len(out["containment"]), 2)
        self.assertEqual(out["events"], [])
        self.assertEqual(len(self.graph.inspect(vertex="a")["matches"]), 3)
        with self.assertRaises(StoreInvariantError):
            self.graph.add_containment(Containment(core.key, whole.key, "subdivision"))
        for bad in ("", "az", "aa"):
            with self.assertRaises(StoreInvariantError):
                self.graph.define(bad)

    def test_ancestry_traversal_branch_fragmentation_and_joint_fusion(self):
        a, b, c, d, e, f = (self.timeline(parts, year).node(0) for parts, year in
                            [("ab", 0), ("bc", 10), ("bd", 10), ("cd", 20), ("c", 30), ("d", 30)])
        net = Scenario("study", "joint", (
            Event("branching", (a,), (b, c), "split"),
            Event("fusion", (b, c), (d,), "shared origin"),
            Event("fragmentation", (d,), (e, f), "parts"),
        ))
        self.graph.add_scenario(net)
        self.graph.validate()
        self.assertEqual(net.shape()["reticulation_number"], 1)
        self.assertEqual(net.shape()["roots"], 1)
        self.assertCountEqual(net.relatives(f, ancestors=True), [a, b, c, d])
        self.assertCountEqual(net.relatives(a), [b, c, d, e, f])

    def test_alternatives_stay_separate_after_round_trip(self):
        a = self.timeline("ab", 0).node(0)
        b = self.timeline("cd", 0).node(0)
        c = self.timeline("ef", 10).node(0)
        for name, parent, p in (("first", a, 0.3), ("second", b, 0.7)):
            self.graph.add_scenario(Scenario("study", name, (Event("continuation", (parent,), (c,), "test"),), p))
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "a"
            self.graph.save(path)
            graph = HistoryGraph.load(path, self.catalog)
            self.assertEqual(graph.scenarios, self.graph.scenarios)
            self.assertEqual([s.shape()["reticulation_number"] for s in graph.scenarios.values()], [0, 0])
            self.assertEqual(graph.scenarios["study", "second"].relatives(c, ancestors=True), [b])
            graph.timelines = dict(reversed(list(graph.timelines.items())))
            graph.save(Path(tmp) / "b")
            for name in ("graph.json", "manifest.json"):
                self.assertEqual((path / name).read_bytes(), (Path(tmp) / "b" / name).read_bytes())

    def test_temporal_gaps_and_convergence_never_create_descent(self):
        for i, kind in enumerate(("recurrence", "convergence", "reassembly")):
            row = Timeline("study", self.graph.define("ab"), (
                Period(None, 0, "weak"), Period(0, 20, "unpowered"), Period(20, 30, "absent"),
                Period(30, 40, "strong")), INPUT, "test", variant=str(i))
            self.graph.add_timeline(row)
            event = Event(kind, (row.node(0),), (row.node(-1),), kind)
            net = Scenario("study", kind, (event,))
            self.graph.add_scenario(net)
            self.assertEqual(net.relatives(row.node(0)), [])
            self.assertIsNone(net.shape()["reticulation_number"])
        self.graph.validate()

    def test_invalid_events_dates_weights_and_contexts(self):
        a = self.timeline("ab", 0).node(0)
        other = self.timeline("ab", 0, context="other").node(0)
        b = self.timeline("e", 0).node(0)
        late = self.timeline("bc", 10).node(0)
        later = self.timeline("de", 20).node(0)
        unknown = self.timeline("ij", 10, state="unpowered").node(0)
        invalid = [
            Event("branching", (a,), (late,), "test"),
            Event("fusion", (a,), (late,), "test"),
            Event("fusion", (a, a), (late,), "test"),
            Event("fusion", (a, b), (late, later), "test"),
            Event("fusion", (a, other), (late,), "test"),
            Event("continuation", (late,), (a,), "test"),
            Event("continuation", (a,), (b,), "test"),
            Event("continuation", (a,), (later,), "test"),
            Event("continuation", (a,), (unknown,), "test"),
            Event("continuation", (a,), ("missing",), "test"),
            Event("continuation", (a,), (late,), ""),
            Event("typo", (a,), (late,), "test"),
        ]
        one = Event("continuation", (a,), (late,), "test")
        two = Event("continuation", (b,), (late,), "test")
        rival = Event("convergence", (a,), (late,), "other hypothesis")
        for events in [(e,) for e in invalid] + [(one, one), (one, two), (one, rival)]:
            with self.subTest(events=events), self.assertRaises(StoreInvariantError):
                self.graph.scenarios.clear()
                self.graph.add_scenario(Scenario("study", "bad", events))
                self.graph.validate()
        for weight in (0.2, 1.2, float("nan")):
            self.graph.scenarios.clear()
            self.graph.add_scenario(Scenario("study", "bad_weight", (one,), weight))
            with self.assertRaises(StoreInvariantError):
                self.graph.validate()
        for ps in ((Period(1, 1, "strong"),), (Period(1, 3, "strong"), Period(2, 4, "weak")),
                   (Period(0, 10, "active"),), (Period(0, 10, "strong", ("e",)),)):
            with self.assertRaises(StoreInvariantError):
                self.graph.add_timeline(Timeline("other", self.graph.define("cd"), ps, INPUT, "test"))

    def test_bad_inputs_and_resealed_dangling_references(self):
        row = self.timeline("ab", 0)
        with self.assertRaises(StoreInvariantError):
            self.graph.add_timeline(replace(row, variant="bad", evidence={"calibrated_posteriors": {"x": .2}}))
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "history"
            source = Path(tmp) / INPUT
            source.write_bytes(b"fixture")
            manifest = self.graph.save(out)
            with self.assertRaises(FileExistsError):
                self.graph.save(out)
            HistoryGraph.load(out, self.catalog, sources=Path(tmp))
            source.write_bytes(b"changed")
            with self.assertRaisesRegex(StoreInvariantError, "source mismatch"):
                HistoryGraph.load(out, self.catalog, sources=Path(tmp))
            with self.assertRaisesRegex(StoreInvariantError, "catalog"):
                HistoryGraph.load(out, replace(self.catalog, manifest_sha256="2"*64))
            payload = (out / "graph.json").read_bytes().replace(b'"a","b"', b'"a","z"')
            (out / "graph.json").write_bytes(payload)
            with self.assertRaisesRegex(StoreInvariantError, "digest mismatch"):
                HistoryGraph.load(out, self.catalog)
            manifest["graph_sha256"] = sha256(payload).hexdigest()
            (out / "manifest.json").write_text(json.dumps(manifest))
            with self.assertRaisesRegex(StoreInvariantError, "Unknown catalog constituent"):
                HistoryGraph.load(out, self.catalog)

    def test_catalog_components(self):
        def rare(*cols):
            return SimpleNamespace(builder="rare_pair", chrom=1, metadata={"markers": [
                dict(col=i, draw=1, bp=i, cm=i/10, p_ref=.01) for i in cols]})
        def template(rank):
            return SimpleNamespace(builder="short_ld", chrom=2, start_cm=1., end_cm=1.5,
                                   vertex_id=f"t{rank}", metadata={"template_rank": rank})
        members = catalog_members(SimpleNamespace(vertices={
            "a": rare(1, 2), "b": rare(2, 3), "t2": template(2), "t1": template(1),
        }))
        key = content_id("rcl", [1, [1, 2, 3]])
        self.assertEqual(members[key + ":h2"].vertices, ("a", "b"))
        self.assertEqual(members["sld:t1:s2"].vertices, ("t2",))

    def test_stdlib_query_from_real_store_format(self):
        with TemporaryDirectory() as tmp:
            base, out = Path(tmp)/"store", Path(tmp)/"graph"
            store = AtlasStore()
            store.add_block(EvidenceBlock("b", "GRCh37", "map", 1, 0, 1, 20, "a"*64,
                                          "release", "panel", "catalog", "catalog"))
            store.add_vertex(PatternVertex("v", 1, "short_ld", "local_haplotype", "catalog",
                                           1, (1,), 0, 1, None, None, ("b",), "set",
                                           "unresolved_pseudohaploid", "b"*64, 12, 12., 1.))
            store.save(base)
            before = {p.name: p.read_bytes() for p in base.iterdir()}
            graph = HistoryGraph(Catalog.open(base), PINS)
            row = Timeline("ctx", graph.define(["v"]), (Period(0, 1, "strong"), Period(1, 2, "weak")),
                           INPUT, "test", {"history_call": "H1", "history_state": "STRONG_EVIDENCE",
                                           "existence_state": "STRONG_EVIDENCE"})
            weak = replace(row, evidence={**row.evidence, "existence_state": "WEAK_EVIDENCE"})
            self.assertEqual(proposed_events(weak), [])
            graph.add_timeline(row)
            graph.add_scenario(Scenario("ctx", "test", tuple(proposed_events(row))))
            with self.assertRaises(StoreInvariantError):
                graph.save(base/"forbidden")
            graph.save(out)
            def query(*args):
                cmd = [sys.executable, "-BS", "-m", "pattern_atlas.cli", "history", str(base), str(out), *args]
                return json.loads(subprocess.check_output(cmd, cwd=ROOT))
            self.assertEqual(query()["patterns"], 1)
            self.assertEqual(query("--vertex", "v")["matches"][0]["pattern_id"], row.pattern_id)
            self.assertEqual(query("--pattern", row.pattern_id)["events"][0]["kind"], "continuation")
            trace = query("--node", row.node(0), "--context", "ctx", "--scenario", "test")
            self.assertEqual(trace["descendants"], [row.node(1)])
            self.assertEqual(before, {p.name: p.read_bytes() for p in base.iterdir()})


class TestStudyImport(unittest.TestCase):
    """Replay all report rows without requiring a local genotype or catalog archive."""

    @classmethod
    def setUpClass(cls):
        cls.sources = {name: json.loads((REPORT_DIR / name).read_bytes()) for name in REPORTS}
        cls.hierarchy = cls.sources["hierarchical.json"]["module_h1_self_nesting_dags"]
        members = {}
        def register(name, chrom):
            item = CatalogMember(chrom, (name,))
            if members.setdefault(name, item) != item:
                raise ValueError("Inconsistent report chromosomes")
        for block in cls.hierarchy.values():
            for row in block["nodes"]:
                for name, chrom in zip(row["pattern_ids"], row["chroms"], strict=True):
                    register(name, chrom)
        for key in ("module_e2_track_a_pc10", "module_e3_track_b_ancestry_inclusive"):
            for block in cls.sources["evolution.json"][key].values():
                for row in block["called_constellations"]:
                    for name, chrom in zip(row["pattern_ids"], row["chroms"], strict=True):
                        register(name, chrom)
        blind = cls.sources["autosomal_branches.json"]["stage4_scale3_widened_and_carpathian_direct"]
        for cell in blind["scale3_blind_search"].values():
            for mode in ("excl_all_tested_chroms", "single_chrom_loco"):
                for group in cell[mode].values():
                    for row in group["top_candidates"]:
                        for value in row["core_patterns"] + row["ext_a_patterns"] + row["ext_b_patterns"]:
                            chrom, name = value.split(":", 1)
                            register(name, int(chrom[3:]))
        cls.graph = build_history(Catalog(STORE_MANIFEST_PIN, members), REPORT_DIR)

    def test_exact_build_and_containment(self):
        with TemporaryDirectory() as tmp:
            manifest = self.graph.save(Path(tmp) / "history")
            self.assertEqual(manifest, json.loads((REPORT_DIR / "history_manifest.json").read_bytes()))
        expected = set()
        for cell, block in self.hierarchy.items():
            prefix = "hierarchy:" + cell + "/"
            for edge in block["edge_divergences"]:
                expected.add(Containment(prefix + edge["parent_id"], prefix + edge["child_id"], edge["relation"]))
        self.assertEqual(self.graph.containment, expected)
        result = self.graph.inspect(pattern="hpat_45081b20fea5")
        self.assertEqual(len({c["whole"] for c in result["containment"] if c["part"].endswith("45081b20fea5")}), 18)
        self.assertEqual(result["events"], [])

    def test_every_observation_and_hypothesis(self):
        rows = self.graph.timelines.values()
        self.assertEqual(Counter(r.source for r in rows), {
            "hierarchical.json": 650, "evolution.json": 28, "autosomal_branches.json": 2})
        self.assertEqual(len({(r.source, r.record) for r in rows}), 680)
        links = set()
        for r in rows:
            source = self.sources[r.source]
            for step in r.record.split("/")[1:]:
                source = source[int(step) if isinstance(source, list) else step]
            evidence = r.evidence
            if r.source == "autosomal_branches.json":
                self.assertEqual(evidence["membership"], "diagnostics_only")
                self.assertEqual(evidence["n_loci_total"], 24)
                self.assertEqual(len(self.graph.patterns[r.pattern_id]), 6)
                for role in ("core_patterns", "ext_a_patterns", "ext_b_patterns"):
                    self.assertEqual(evidence[role], [v.split(":", 1)[1] for v in source[role]])
                self.assertEqual([p.measures for p in r.periods], [source["windows"][k] for k in ("start", "iv_0", "end")])
                self.assertTrue(all(p.state == "tested" for p in r.periods))
                continue
            self.assertCountEqual(self.graph.patterns[r.pattern_id], source["pattern_ids"])
            self.assertEqual([p.end for p in r.periods], [-3000, -1000, 0, 1000, 2100])
            self.assertEqual([p.start for p in r.periods], [None, -3000, -1000, 0, 1000])
            if r.source == "hierarchical.json":
                self.assertEqual(r.pattern_id, source["node_id"])
                self.assertEqual(evidence, {k: source[k] for k in evidence})
                for i, p in enumerate(r.periods):
                    self.assertEqual(p.state == "strong", i in source["strong_epochs"])
                    self.assertEqual(p.state != "inactive", i in source["active_epochs"])
                    for field in ("k_selected", "dll_raw", "dll_adj", "dll_pc10"):
                        self.assertEqual(p.measures[field], source["epoch_" + field.removesuffix("_selected")][i])
            else:
                hist = source["evidence"]["history"]
                self.assertEqual(evidence["history_call"], hist["call"])
                self.assertEqual(evidence["history_state"], hist["epistemic_state"])
                for field in ("calibrated_posteriors", "plausible_histories", "principal_competitor", "unresolved_reason"):
                    self.assertEqual(evidence[field], hist[field])
                for i, p in enumerate(r.periods):
                    rec = source["evidence"]["existence"]["per_epoch"][i]
                    self.assertEqual(p.state, rec["state"])
                    self.assertEqual(p.active_members, tuple(source["pattern_ids"][j] for j in source["active_by_epoch"][i]))
                    for field in ("dll_adj", "dll_raw", "k_selected", "eff_carriers"):
                        self.assertEqual(p.measures[field], rec[field])
            if evidence["history_state"] == "STRONG_EVIDENCE":
                active = [i for i, p in enumerate(r.periods) if p.state in ("weak", "strong")]
                for a, b in zip(active, active[1:]):
                    if b == a + 1 and evidence["history_call"] == "H1":
                        links.add(("continuation", r.node(a), r.node(b)))
                    if b > a + 1 and evidence["history_call"] in ("H4", "H5"):
                        kind = "reassembly" if evidence["history_call"] == "H4" else "convergence"
                        links.add((kind, r.node(a), r.node(b)))
        observed = {(e.kind, *e.before, *e.after) for s in self.graph.scenarios.values() for e in s.events}
        self.assertEqual(observed, links)
