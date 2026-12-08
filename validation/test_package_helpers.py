#!/usr/bin/env python3
"""Check workspace-copy safety using temporary fake files, never patient data."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/prepare_workspace.py"


class WorkspaceCopyTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="workspace-helper-test-")
        self.addCleanup(self.temporary.cleanup)
        self.base = Path(self.temporary.name)
        self.source = self.base / "source project"
        for folder in ["config", "data/raw", "data/provenance",
                       "extensions/biological_features_v1/data"]:
            (self.source / folder).mkdir(parents=True, exist_ok=True)
        (self.source / "config/analysis_config.R").write_text("# fixture only\n")
        (self.source / "data/raw/input.txt").write_text("fixture, not patient data\n")
        self.destination = self.base / "new workspace"
        self.package = self.base / "code package"
        (self.package / "scripts").mkdir(parents=True)
        self.script = self.package / "scripts/prepare_workspace.py"
        self.script.write_bytes(SCRIPT.read_bytes())
        for folder in ["src", "results/full_v1", ".venv",
                       "extensions/biological_features_v1/results/summary"]:
            (self.package / folder).mkdir(parents=True, exist_ok=True)
        (self.package / "src/run_analysis.R").write_text("# source fixture\n")
        (self.package / "results/full_v1/aggregate.csv").write_text("package aggregate\n")
        (self.package / "extensions/biological_features_v1/results/summary/aggregate.csv").write_text("package aggregate\n")
        (self.package / ".venv/third_party.py").write_text("# should not be copied\n")

    def run_helper(self, *extra, destination=None):
        return subprocess.run([sys.executable, str(self.script),
                               "--source-project", str(self.source),
                               "--destination", str(destination or self.destination),
                               *extra], capture_output=True, text=True)

    def test_dry_run_does_not_create_destination(self):
        result = self.run_helper("--dry-run")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse(self.destination.exists())

    def test_existing_destination_is_not_overwritten(self):
        self.destination.mkdir()
        marker = self.destination / "keep.txt"
        marker.write_text("unchanged")
        result = self.run_helper()
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(marker.read_text(), "unchanged")
        self.assertEqual(list(self.destination.iterdir()), [marker])

    def test_destination_inside_source_is_rejected(self):
        destination = self.source / "do not create"
        result = self.run_helper(destination=destination)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(destination.exists())

    def test_missing_input_directory_stops_before_copy(self):
        (self.source / "data/provenance").rmdir()
        result = self.run_helper()
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.destination.exists())

    def test_results_option_checks_missing_archive(self):
        result = self.run_helper("--include-results", "--dry-run")
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.destination.exists())

    def test_successful_copy_keeps_source_unchanged(self):
        original = (self.source / "data/raw/input.txt").read_bytes()
        result = self.run_helper()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.destination / "data/raw/input.txt").read_bytes(), original)
        self.assertEqual((self.source / "data/raw/input.txt").read_bytes(), original)
        self.assertTrue((self.destination / "workspace_copy_record.json").is_file())
        self.assertTrue((self.destination / "src/run_analysis.R").is_file())
        self.assertFalse((self.destination / "results").exists())
        self.assertFalse((self.destination / "extensions/biological_features_v1/results").exists())
        self.assertFalse((self.destination / ".venv").exists())

    def test_include_results_restores_archives_and_processed_cohorts(self):
        for folder in ["data/processed", "results/full_v1",
                       "extensions/biological_features_v1/results/primary/repeat01"]:
            (self.source / folder).mkdir(parents=True, exist_ok=True)
        files = ["data/processed/analysis_cohort.csv", "results/full_v1/saved.txt",
                 "extensions/biological_features_v1/results/primary/repeat01/saved.txt"]
        for rel in files:
            (self.source / rel).write_text("original fixture\n")
        result = self.run_helper("--include-results")
        self.assertEqual(result.returncode, 0, result.stderr)
        for rel in files:
            self.assertEqual((self.destination / rel).read_bytes(), (self.source / rel).read_bytes())
        self.assertFalse((self.destination / "results/full_v1/aggregate.csv").exists())
        self.assertFalse((self.destination / "extensions/biological_features_v1/results/summary").exists())


if __name__ == "__main__":
    unittest.main()
