#!/usr/bin/env python3
"""Test distribution-checksum verification with disposable source packages."""
import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

CHECKER = Path(__file__).resolve().parents[1] / "scripts/check_sources.py"


class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="manifest-check-test-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        (self.root / "scripts").mkdir()
        self.checker = self.root / "scripts/check_sources.py"
        self.checker.write_bytes(CHECKER.read_bytes())
        (self.root / "README.md").write_text("Fixture\n")
        self.rows = [dict(path=p.relative_to(self.root).as_posix(),
                          sha256=hashlib.sha256(p.read_bytes()).hexdigest())
                     for p in self.root.rglob("*") if p.is_file()]

    def run_check(self, rows=None):
        with (self.root / "PACKAGE_MANIFEST.csv").open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["path", "sha256"])
            writer.writeheader()
            writer.writerows(self.rows if rows is None else rows)
        return subprocess.run([sys.executable, str(self.checker), "--verify-manifest"],
                              capture_output=True, text=True)

    def test_valid_manifest(self):
        result = self.run_check()
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_empty_manifest_rejected(self):
        self.assertNotEqual(self.run_check([]).returncode, 0)

    def test_missing_entry_rejected(self):
        self.assertNotEqual(self.run_check(self.rows[:-1]).returncode, 0)

    def test_duplicate_entry_rejected(self):
        self.assertNotEqual(self.run_check(self.rows + self.rows[:1]).returncode, 0)

    def test_parent_path_rejected(self):
        rows = self.rows + [dict(path="../outside.txt", sha256="0" * 64)]
        result = self.run_check(rows)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("unsafe", result.stderr)

    def test_changed_file_rejected(self):
        (self.root / "README.md").write_text("Changed\n")
        self.assertNotEqual(self.run_check().returncode, 0)

    def test_unlisted_file_rejected(self):
        (self.root / "unexpected.txt").write_text("Unlisted\n")
        self.assertNotEqual(self.run_check().returncode, 0)

    def test_virtual_environment_is_ignored(self):
        (self.root / ".venv").mkdir()
        (self.root / ".venv/broken_third_party.py").write_text("not valid python ???")
        result = self.run_check()
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
