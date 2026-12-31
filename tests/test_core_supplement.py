"""Checks for the digest-bound supplemental catalog with the standard library."""
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import shutil
import tempfile
import unittest

from audits.verify_mini_y_survey import compact
from pattern_atlas.components import CatalogMember
from pattern_atlas.cores import CoreCatalog
from pattern_atlas.history import Catalog, HistoryGraph


ROOT = Path(__file__).resolve().parents[1] / "audits"


class SupplementTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = compact(ROOT)
        with (ROOT/"mini_y_pairs.tsv").open() as f:
            components = {r["component"]+":h1": CatalogMember(int(r["chrom"]), ())
                          for r in csv.DictReader(f, delimiter="\t")}
        cls.catalog = Catalog(cls.report["inputs"]["store_manifest"], components)

    def test_queries(self):
        survey = CoreCatalog(self.catalog, ROOT/"mini_y_survey.json")
        graph = survey.graph()
        self.assertEqual(len(graph.marker_states), 47)
        self.assertEqual(len(graph.timelines), 46)
        self.assertFalse(graph.scenarios)
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)/"history"
            graph.save(folder)
            copy = HistoryGraph.load(folder, self.catalog, sources=ROOT)
            self.assertEqual(copy.census(), graph.census())
        self.assertEqual(len(list(survey.find(novel=True))), 46)
        self.assertEqual(len(list(survey.find(phased=True))), 21)
        self.assertEqual(len(survey.pairs), 2064)
        item, row = next(survey.find())
        self.assertEqual(survey.inspect(item)["state"], row["state"])
        self.assertEqual(sum(x["phase"] is None for _, x in survey.find()), 26)
        with self.assertRaises(ValueError):
            survey.inspect(item, chrom=22)
        with self.assertRaises(ValueError):
            survey.inspect("unknown")
        self.assertIn(item, dict(survey.find(chrom=row["chrom"], start=row["positions"][-1],
                                             end=row["positions"][-1])))
        self.assertNotIn(item, dict(survey.find(chrom=row["chrom"], start=row["positions"][-1]+1)))

    def test_integrity(self):
        with self.assertRaises(ValueError):
            CoreCatalog(Catalog("0"*64, {}), ROOT/"mini_y_survey.json")
        with tempfile.TemporaryDirectory() as d:
            dest = Path(d)
            for name in ("mini_y_survey.json", *self.report["compact"]):
                shutil.copy(ROOT/name, dest/name)
            with (dest/"mini_y_cores.tsv").open("a") as out:
                out.write("extra\n")
            with self.assertRaises(ValueError):
                CoreCatalog(self.catalog, dest/"mini_y_survey.json")

    def test_unlisted_evidence_stays_out_of_history(self):
        survey = CoreCatalog(self.catalog, ROOT/"mini_y_survey.json")
        key, pair = next(iter(survey.pairs.items()))
        names = [f"other_{i}" for i in range(pair["nominated"])]
        rows = [dict(id=name, routes=["extended"], parents=[key]) for name in names]
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            manifest = folder/"manifest.json"
            pins = {}
            for kind, data in (("cores", dict(rows=rows, pairs={key: {"choices": {}}})),
                               ("trees", [dict(id=names[0], tests=[])])):
                path = folder/f"{kind}-real-{pair['chrom']}.json.gz"
                path.write_bytes(gzip.compress(json.dumps(data).encode()))
                pins[path.name] = sha256(path.read_bytes()).hexdigest()
            manifest.write_text(json.dumps({"files": pins}))
            with self.assertRaisesRegex(ValueError, "manifest mismatch"):
                survey.inspect(key, folder)
            survey.evidence = sha256(manifest.read_bytes()).hexdigest()
            self.assertEqual(survey.inspect(key, folder)["extensions"], rows)
            result = survey.inspect(names[0], folder, chrom=pair["chrom"])
            self.assertFalse(result["admitted"])
            self.assertEqual(result["trees"]["tests"], [])
            self.assertNotIn(names[0], survey.records)
            path.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "Altered"):
                survey.inspect(names[0], folder, chrom=pair["chrom"])

    def test_loose_and_strict_evidence(self):
        self.assertEqual(self.report["real"]["pairs"]["near"]["tried"], 271)
        self.assertEqual(self.report["real"]["trees"]["ancient_can_reach_first"], 0)
        self.assertEqual(self.report["real"]["persistent"], [])
        self.assertEqual(self.report["shuffle"]["strata"]["clear"]["ancient"], 0)
        self.assertEqual(self.report["real"]["resolution"]["all"]["best_conditional_tail"], 1/6)
        self.assertEqual(self.report["real"]["resolution"]["admitted"]["both_periods"], 0)
