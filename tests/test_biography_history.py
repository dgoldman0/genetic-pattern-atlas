"""Portable checks of the history link. A full archive replay is in HISTORY.md."""
from hashlib import sha256
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from pattern_atlas.components import CatalogMember
from pattern_atlas.history import Catalog, HistoryGraph, Period, Timeline
from pattern_atlas.research import biographies, lives
from pattern_atlas.research.history import proposed_events

REPORTS = Path(__file__).resolve().parents[1] / "audits"


class BiographyTests(unittest.TestCase):
    def test_graph_and_summary_agree_on_scope(self):
        base = json.loads((REPORTS / "history_manifest.json").read_bytes())
        current = json.loads((REPORTS / "biography_history_manifest.json").read_bytes())
        payload = (REPORTS / biographies.SUMMARY).read_bytes()
        self.assertEqual(sha256(payload).hexdigest(), biographies.SUMMARY_SHA256)
        self.assertEqual(json.loads(payload)["pins"]["graph"], base["graph_sha256"])
        self.assertEqual(current["sources"], {**base["sources"], biographies.SUMMARY: biographies.SUMMARY_SHA256})
        expected = base["census"]
        expected["contexts"].update({"biographies:Global": 25, "biographies:WestEurasia": 3})
        expected["timelines"] += 28
        expected["periods"]["tested"] += 140
        self.assertEqual(current["census"], expected)

    def test_pair_and_missing_support(self):
        catalog = Catalog("0"*64, {name: CatalogMember(i, (name,)) for name, i in (("a", 7), ("b", 12))})
        graph = HistoryGraph(catalog, {"example": "0"*64, biographies.SUMMARY: biographies.SUMMARY_SHA256})
        pid = graph.define(["a", "b"])
        original = Timeline("evolution:Global", pid, (Period(None, 0, "unpowered"),), "example", "/0")
        graph.add_timeline(original)
        obs = dict(families=10, hits=0, measured=8, four=0, four_measured=0, observed_minor=0,
                   active_hits=None, regions=[], countries=[], sites=0, largest_site=0,
                   date_counts=[0]*20, shuffled=[0]*16, member_measured=[9, 9], member_hits=[1, 1])
        entry = dict(id=pid, members=["a", "b"], scope="Global", periods=[obs])
        trials = {}
        for mode in lives.MODES:
            for i in range(lives.SHUFFLES + 1):
                trials[mode, i] = {pid: dict(tested=[[] if mode == "raw" else [[0, 1]]],
                                            passed=[[[0, 1]] if mode == "whole" else []],
                                            groups=[[]], panels=[], events=[])}
        row = biographies.biography_timeline(original, 0, entry, [7, 12], [[[8, 0, 0, 0]]], trials)
        graph.add_timeline(row)
        self.assertEqual(proposed_events(row), [])
        self.assertEqual(len(graph.inspect(pattern=pid)["timelines"]), 2)
        a = biographies.pair_history(graph, pid, (12, 7))
        self.assertEqual(a["members"], ["a", "b"])
        self.assertEqual(a["periods"], [dict(start=None, end=0, earlier_state="unpowered", earlier_active=None,
                         measured=8, both_flagged=0, both_minor=0, sites=0, unadjusted_split="unsupported",
                         adjusted_split="below", adjusted_full="passed")])
        for pair in [(7, 7), (7, 15)]:
            with self.assertRaises(ValueError):
                biographies.pair_history(graph, pid, pair)
        with self.assertRaises(ValueError):
            biographies.pair_history(graph, pid, (7, 12), original.context)
        with TemporaryDirectory() as tmp:
            before = graph.digest()
            (Path(tmp) / "summary.json").write_bytes(b"{}")
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                biographies.attach_biographies(graph, REPORTS, Path(tmp))
            self.assertEqual(before, graph.digest())

    def test_mismatched_archive(self):
        with self.assertRaisesRegex(ValueError, "Ledger digest"):
            lives.read_networks({"ledger_sha256": "0"*64}, b"")
        obs = dict(hits=1, member_hits=[2, 2], observed_minor=0, member_measured=[8, 9])
        entries = [dict(id="id", members=["a", "b"], periods=[obs])]
        data = dict(observations="source", design="design", pairs={"id": [[[8, 2, 0, 1]]]})
        payload = gzip.compress(json.dumps(data).encode())
        with self.assertRaisesRegex(ValueError, "inconsistent with family"):
            lives.read_pairs(entries, payload, "source", "design")
        with self.assertRaisesRegex(ValueError, "Wrong descriptive"):
            lives.read_pairs(entries, payload, "other", "design")
