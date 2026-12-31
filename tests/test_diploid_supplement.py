"""Offline checks for ancient observations and their relationship to the survey."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from audits.verify_mini_y_diploid import compact
from pattern_atlas.diploid import SURVEY, DiploidEvidence, distinct, individuals


class DiploidSupplementTests(unittest.TestCase):
    def test_decisions(self):
        report = compact()
        cores = report["cores"]["admitted"]["real"]
        self.assertEqual(cores["direct_or_family"], 10)
        self.assertEqual(cores["forced_observations"], 12)
        self.assertEqual(cores["old_exact_observations"], sum(
            cores["old_"+label+"_observations"] for label in ("certain", "ambiguous", "excluded", "missing")))
        self.assertEqual(report["pair_leads"]["forced_phase"], 1)
        self.assertEqual(report["old"]["primary"]["now_agree"], 14)
        self.assertEqual(report["old"]["all"]["best_floor"], 1/6)
        self.assertEqual(report["splits"]["primary"]["real"]["direct_or_family"], 3)
        self.assertEqual(report["splits"]["all"]["real"]["max_external"], 1)
        for trial in report["calibration"].values():
            self.assertEqual(trial["certain"]+trial["ambiguous"]-trial["trans"], trial["exact"])

    def test_distinct_individuals(self):
        self.assertEqual(individuals(3), 1 << 68)
        self.assertEqual(individuals(3 | (1 << 65)), (1 << 68) | (1 << 100))
        self.assertFalse(distinct(individuals(1), individuals(2)))
        self.assertFalse(distinct(0, 3))
        self.assertTrue(distinct(2, 3))

    def test_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root/"observations-1.json.gz"
            core = dict(id="a", real=dict(bounds=[7, 7, 6], old=[3, 3], inferred=[3, 3]),
                        transmitted=[3, 1])
            path.write_bytes(gzip.compress(json.dumps(dict(cores=[core], splits=[])).encode()))
            people = [dict(representative=i != 1, atlas=i != 2, connected=i != 2,
                           period="early", date=-3000+i) for i in range(3)]
            manifest = root/"manifest.json"
            manifest.write_text(json.dumps(dict(survey=SURVEY, people=people,
                files={path.name: sha256(path.read_bytes()).hexdigest()})))
            with patch("pattern_atlas.diploid.EVIDENCE", sha256(manifest.read_bytes()).hexdigest()):
                with self.assertRaisesRegex(ValueError, "Wrong survey"):
                    DiploidEvidence(root, "another")
                ev = DiploidEvidence(root, SURVEY)
            with self.assertRaisesRegex(ValueError, "Unknown definition"):
                ev.inspect(1, "other")
            row = ev.inspect(1, "a")["core"]
            self.assertEqual((row["measured"], row["direct_unambiguous"], row["ambiguous"]), (2, 1, 1))
            self.assertEqual((row["external_unambiguous"], row["first_mean_ce"]), (1, -2998))
            self.assertEqual((row["old_exact"], row["family_copies"], row["inferred_matches"]), (1, 1, 1))
            path.write_bytes(b"altered")
            with self.assertRaisesRegex(ValueError, "Damaged"):
                ev.chromosome(1)
