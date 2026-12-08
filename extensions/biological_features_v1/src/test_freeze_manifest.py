"""Regression tests: no started model mode may have its manifest replaced.

Run with ``python3 src/test_freeze_manifest.py`` from the extension root.
Requires Rscript. Fixtures contain only temporary dummy files; no data or
completed analysis directory is changed.
"""
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("freeze_manifest.R")


class FreezeManifestTests(unittest.TestCase):
    def invoke(self, root):
        return subprocess.run(
            ["Rscript", str(SCRIPT), str(root)],
            capture_output=True, text=True, timeout=30, check=False,
        )

    def fixture(self, directory):
        root = Path(directory)
        (root / "data/raw").mkdir(parents=True)
        (root / "data/processed").mkdir()
        (root / "config").mkdir()
        (root / "data/raw/example.csv").write_text("value\n1\n")
        return root

    def test_fresh_root_can_freeze(self):
        with tempfile.TemporaryDirectory() as directory:
            root = self.fixture(directory)
            result = self.invoke(root)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("example.csv", (root / "data/manifest.csv").read_text())

    def assert_mode_protected(self, mode):
        with tempfile.TemporaryDirectory() as directory:
            root = self.fixture(directory)
            manifest = root / "data/manifest.csv"
            manifest.write_text("sentinel: preserve this existing manifest\n")
            checkpoint = root / "results" / mode / "repeat01/checkpoints/started.rds"
            checkpoint.parent.mkdir(parents=True)
            checkpoint.write_text("dummy checkpoint; no R object is needed")
            before = manifest.read_bytes()
            result = self.invoke(root)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Analysis already started", result.stderr)
            self.assertEqual(manifest.read_bytes(), before)

    def test_primary_protected(self):
        self.assert_mode_protected("primary")

    def test_sensitivity_protected(self):
        self.assert_mode_protected("sensitivity")

    def test_smoke_protected(self):
        self.assert_mode_protected("smoke")


if __name__ == "__main__":
    if shutil.which("Rscript") is None:
        raise SystemExit("Rscript is required for the manifest regression tests.")
    unittest.main()
