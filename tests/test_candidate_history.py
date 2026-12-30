"""Portable checks of the subset, modern definitions and backward comparisons."""
from collections import Counter
from dataclasses import replace
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from pattern_atlas.components import CatalogMember, MarkerState
from pattern_atlas.history import Catalog, HistoryGraph, Period, StoreInvariantError, Timeline
from pattern_atlas.research import biographies, candidates
from pattern_atlas.research.history import proposed_events
from pattern_atlas.research.pins import STORE_MANIFEST_PIN

REPORTS = Path(__file__).resolve().parents[1] / "audits"


class MarkerTests(unittest.TestCase):
    def test_exact_identity_and_isolation(self):
        catalog = Catalog("0"*64, {"v": CatalogMember(1, ("v",))})
        graph = HistoryGraph(catalog, {"study": "a"*64})
        state = MarkerState("GRCh37", 1, (10, 20), "AC", "b"*64, (3, 4), (0, 1), "study", "/1")
        token = graph.add_marker_state(state)
        self.assertEqual(token, graph.add_marker_state(replace(state, record="/8")))
        self.assertEqual(graph.marker_states[token].record, "/1")
        self.assertNotIn(token, catalog.members)
        for change in (dict(sequence="AT"), dict(build="GRCh38"), dict(positions=(10, 21)), dict(chrom=2)):
            self.assertNotEqual(token, replace(state, **change).identifier)
        for change in (dict(sequence="AN"), dict(positions=(10, 10)), dict(cols=(3, 3)),
                       dict(first_allele=(1, 1)), dict(grid_sha256="bad"), dict(source="absent")):
            with self.subTest(change=change), self.assertRaises(StoreInvariantError):
                graph.add_marker_state(replace(state, **change))
        pid = graph.define([token, "v"])
        self.assertEqual(pid, graph.define(["v", token]))
        graph.add_timeline(Timeline("case", pid, (Period(0, 1000, "tested"),), "study", "/group"))
        self.assertEqual(graph.inspect(member=token), graph.inspect(vertex="v"))
        with self.assertRaises(StoreInvariantError):
            graph.inspect(vertex=token)
        graph.marker_states[token] = replace(state, sequence="TT")
        with self.assertRaisesRegex(StoreInvariantError, "identity"):
            graph.validate()

    def test_import_holds_for_wrong_input(self):
        graph = HistoryGraph(Catalog(STORE_MANIFEST_PIN, {}), {})
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for name in candidates.SOURCES:
                (folder/name).write_bytes((REPORTS/name).read_bytes())
            (folder/candidates.BACKWARD).write_bytes(b"{}")
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                candidates.add_backward_search(graph, folder)
            self.assertFalse(graph.patterns or graph.marker_states or graph.sources)
        with self.assertRaisesRegex(ValueError, "Mixed catalog"):
            candidates.add_backward_search(HistoryGraph(Catalog("0"*64, {}), {}), REPORTS)


class CandidateHistoryTests(unittest.TestCase):
    def test_original_and_expanded_groups(self):
        graph = HistoryGraph(Catalog(STORE_MANIFEST_PIN, {}), {})
        candidates.add_backward_search(graph, REPORTS)
        with TemporaryDirectory() as tmp:
            out = Path(tmp)/"history"
            graph.save(out)
            restored = HistoryGraph.load(out, graph.catalog, sources=REPORTS)
        self.assertEqual(restored.digest(), graph.digest())
        self.assertEqual(len(restored.marker_states), 20)
        self.assertEqual(len(restored.patterns), 13)
        self.assertEqual(len(restored.containment), 10)
        self.assertFalse(restored.scenarios)
        modern = json.loads((REPORTS / candidates.MODERN).read_text())
        study = json.loads((REPORTS / candidates.BACKWARD).read_text())
        for token, state in restored.marker_states.items():
            win = modern["windows"][int(state.record.split("/")[-1])]
            for field in ("positions", "first_allele", "cols"):
                self.assertEqual(list(getattr(state, field)), win[field])
            self.assertEqual((state.chrom, state.sequence), (win["chrom"], win["sequence"]))
            self.assertTrue(restored.inspect(member=token)["matches"])
        seen = Counter()
        for row in restored.timelines.values():
            evidence = row.evidence
            self.assertEqual(proposed_events(row), [])
            self.assertEqual(evidence["history_state"], "unresolved")
            self.assertFalse(restored.inspect(pattern=row.pattern_id)["events"])
            if "modern" in evidence:
                base = row
                self.assertEqual(len(row.periods), 5)
                self.assertEqual(len(restored.patterns[row.pattern_id]), 4)
            else:
                base = restored.timelines[evidence["original_group"]]
                self.assertEqual(set(restored.patterns[row.pattern_id]) - set(restored.patterns[base.pattern_id]),
                                 set(evidence["added"]))
                self.assertEqual(len(restored.patterns[row.pattern_id]), 6)
            for period in row.periods:
                m = period.measures
                section, idx = m["record"].lstrip("/").split("/")
                original = study[section][int(idx)]
                seen[m["record"]] += 1
                group = modern["groups"][original["rank"]-1]
                self.assertEqual(base.evidence["modern"]["group"], group)
                positions = [int(restored.marker_states[t].record.split("/")[-1])
                             for t in evidence["anchors"] + evidence["targets"]]
                self.assertEqual(positions, group["windows"])
                if section == "direct":
                    self.assertEqual(original, m["direct"])
                    score = original["r"]
                else:
                    self.assertEqual(original, m["comparison"])
                    self.assertEqual(set(m["added_in_nomination_order"]), set(evidence["added"]))
                    self.assertEqual(original["earlier"], m["horizon"])
                    self.assertEqual([restored.marker_states[t].record for t in m["added_in_nomination_order"]],
                                     [f"/windows/{w['window']}" for w in original["nomination"]["winners"]])
                    score = original["score"]["gain"]
                self.assertEqual(period.state, "tested" if score is not None else "unpowered")
                self.assertIsNone(period.active_members)
        self.assertEqual(seen, Counter(f"/{s}/{i}" for s in ("changes", "direct")
                                        for i in range(len(study[s]))))
        repeated = restored.inspect(pattern="hpat_6930a4bea0b0")["timelines"]
        self.assertEqual(len(repeated), 1)
        first, last = repeated[0]["periods"]
        self.assertLess(first["measures"]["comparison"]["score"]["gain"], 0)
        self.assertGreater(last["measures"]["comparison"]["score"]["gain"], 0)

    def test_subgroup_counts_and_reused_pair_evidence(self):
        names = {str(c): f"member-{c}" for c in (8, 13, 22, 3)}
        catalog = Catalog("0"*64, {m: CatalogMember(int(c), (m,)) for c, m in names.items()})
        graph = HistoryGraph(catalog, {"study": "1"*64, biographies.SUMMARY: "2"*64})
        pid = graph.define(names.values())
        original = Timeline("evolution", pid, (Period(0, 1000, "weak"),), "study", "/1")
        graph.add_timeline(original)
        obs = dict(hits=5, members={m: {"measured": 20} for m in names.values()},
                   pairs={"8+22": {"measured": 20, "both_flagged": 1}})
        census = Timeline("census", pid, (Period(0, 1000, "tested", measures=obs),),
                          biographies.SUMMARY, "/1", dict(members_by_chromosome=names, scope="test",
                          evolution_timeline=original.key, member_flags="full", evidence_scope="full group"))
        graph.add_timeline(census)
        counts = dict(n=20, flagged=5, predictor_flags_among_flagged=[0, 3, 1, 1],
                      predictor_two_eligible=19, predictor_two=2, both_sides=3)
        cell = dict(full_definition_counts=counts, prediction={"tested": 1})
        test = Period(0, 1000, "tested", measures=dict(adjusted=cell, adjusted_omit_site=cell))
        parent = Timeline("prediction", pid, (test,), "study", "/2", dict(
            full_definition=census.key, predictors=list(names.values())[:3], targets=[names["3"]]))
        graph.add_timeline(parent)
        row = candidates.add_predictor_subset(graph, parent, "subset")
        graph.validate()
        summary = row.periods[0].measures["all_sites"]
        self.assertEqual((summary["two_or_more_flagged"], summary["all_flagged"]), (2, 1))
        result = biographies.pair_history(graph, row.pattern_id, (22, 8))
        self.assertEqual(result["pairs_from"], census.key)
        self.assertEqual(result["periods"], biographies.pair_history(graph, pid, (8, 22))["periods"])
        with self.assertRaises(ValueError):
            biographies.pair_history(graph, row.pattern_id, (8, 3))
        self.assertFalse(graph.inspect(pattern=row.pattern_id)["events"])

    def test_manifest_additions(self):
        before = json.loads((REPORTS/"prediction_history_manifest.json").read_text())
        after = json.loads((REPORTS/"candidate_history_manifest.json").read_text())
        self.assertEqual(before["graph_sha256"], candidates.PREDICTION_GRAPH)
        self.assertEqual(after["sources"], {**before["sources"], **candidates.SOURCES})
        for name, digest in after["sources"].items():
            self.assertEqual(sha256((REPORTS/name).read_bytes()).hexdigest(), digest)
        expected = before["census"]
        expected["contexts"]["backward:Global"] = 13
        expected["contexts"]["prediction:WestEurasia"] += 1
        expected["timelines"] += 14
        expected["patterns"] += 14
        expected["constituents"] += 20
        expected["periods"]["tested"] += 25
        expected["periods"]["unpowered"] += 7
        expected["containment"]["upward_extension"] += 10
        expected["containment"]["subdivision"] += 1
        self.assertEqual(after["census"], expected)
