"""Small, offline checks for the compact checkout and archive handling."""
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import verify


class ArchiveTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.bundle = self.base / "scores.zip"
        self.name = "sample/evidence/rows.tsv.gz"
        self.archived = {self.name: sha256(b"fixture").hexdigest()}

    def write(self, data=b"fixture", name=None):
        with ZipFile(self.bundle, "w") as z:
            z.writestr(name or self.name, data)

    def run_cli(self, *args):
        with patch.object(sys, "argv", ["verify.py", *map(str, args)]), redirect_stdout(StringIO()):
            verify.main()

    def test_compact_needs_no_archive_or_git(self):
        with patch.object(verify, "from_history", side_effect=AssertionError), \
                patch.object(verify, "unpack", side_effect=AssertionError):
            self.run_cli()
        local, archived = verify.inventory()
        self.assertEqual(sum(k.endswith(".tsv.gz") for k in archived), 107)
        self.assertEqual(sum(k.endswith("/REPRODUCE.md") for k in archived), 3)
        self.assertTrue(all(not k.endswith(".tsv.gz") for k in local))

    def test_missing_or_unexpected_record(self):
        self.write(name="../outside")
        with self.assertRaisesRegex(ValueError, "unexpected"):
            verify.unpack(self.bundle, self.archived, self.base/"restored")
        self.assertFalse((self.base/"outside").exists())

    def test_duplicate_member(self):
        self.write()
        with self.assertWarns(UserWarning), ZipFile(self.bundle, "a") as z:
            z.writestr(self.name, b"fixture")
        with self.assertRaisesRegex(ValueError, "duplicate"):
            verify.unpack(self.bundle, self.archived)

    def test_checked_export_from_local_history(self):
        # A tiny throwaway repository stands in for the published atlas.
        path = self.base / self.name
        path.parent.mkdir(parents=True)
        path.write_bytes(b"fixture")
        env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}

        def git(*args):
            return subprocess.check_output(["git", *args], cwd=self.base, text=True, env=env)

        git("init", "-q")
        git("add", "-f", self.name)
        git("-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid",
            "-c", "commit.gpgsign=false", "commit", "-qm", "Record test data")
        with patch.dict(os.environ, env, clear=True), patch.object(verify, "ROOT", self.base), \
                patch.object(verify, "SNAPSHOT", git("rev-parse", "HEAD").strip()):
            verify.from_history(self.bundle, self.archived)
        verify.unpack(self.bundle, self.archived)

    def test_invalid_cache_never_falls_back_or_publishes_partial_files(self):
        out = self.base / "data"
        self.write(b"wrong")
        with patch.object(verify, "BUNDLE", self.bundle), \
                patch.object(verify, "inventory", return_value=({}, self.archived)), \
                patch.object(verify, "compact"), \
                patch.object(verify, "from_history", side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                self.run_cli("--restore", out)
        self.assertFalse(out.exists())

    def test_restore_uses_explicit_bundle_and_never_overwrites(self):
        out = self.base / "data"
        self.write()
        with patch.object(verify, "inventory", return_value=({}, self.archived)), \
                patch.object(verify, "compact"), \
                patch.object(verify, "from_history", side_effect=AssertionError):
            self.run_cli("--restore", out, "--bundle", self.bundle)
            self.assertEqual((out/self.name).read_bytes(), b"fixture")
            with self.assertRaisesRegex(ValueError, "new output path"):
                self.run_cli("--restore", out, "--bundle", self.bundle)
            with self.assertRaisesRegex(ValueError, "new output path"):
                self.run_cli("--export", self.bundle)


if __name__ == "__main__":
    unittest.main()
