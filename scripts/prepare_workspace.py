#!/usr/bin/env python3
"""Create a new, local analysis workspace from this code package and existing data.

This is a file-copy helper, not an analysis step. It never writes into the source
project and refuses to reuse an existing destination. By default it copies the
original study's raw inputs and the extension's frozen data. --include-results
also copies saved results for checkpoint/prediction verification. Raw data are
not distributed in the submission package.
"""
from __future__ import annotations

import argparse
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

CLOUD_ONLY = 0x40000000  # macOS UF_DATALESS: file content is not downloaded.
INPUT_DIRS = ("data/raw", "data/provenance",
              "extensions/biological_features_v1/data")
RESULT_DIRS = ("results", "extensions/biological_features_v1/results")


def inside(child: Path, parent: Path) -> bool:
    """Whether child is parent or below it, after callers resolve both paths."""
    return child == parent or parent in child.parents


def planned_files(source: Path, include_results: bool) -> list[Path]:
    paths = []
    for rel in INPUT_DIRS + (("data/processed",) + RESULT_DIRS if include_results else ()):
        folder = source / rel
        if not folder.is_dir():
            raise ValueError(f"Required source directory is missing: {folder}")
        paths.extend(f for f in folder.rglob("*") if f.is_file()
                     and f.name != ".DS_Store")
    return sorted(paths)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-project", type=Path, required=True,
                        help="Existing Project_2_2026 folder containing the data.")
    parser.add_argument("--destination", type=Path, required=True,
                        help="New directory outside the existing project.")
    parser.add_argument("--include-results", action="store_true",
                        help="Also copy the original saved model/results archives.")
    parser.add_argument("--allow-cloud-download", action="store_true",
                        help="Allow file copying to request iCloud downloads; may wait.")
    parser.add_argument("--dry-run", action="store_true",
                        help="Validate inputs and print a plan without creating files.")
    args = parser.parse_args()
    package = Path(__file__).resolve().parents[1]
    source = args.source_project.expanduser().resolve()
    destination = args.destination.expanduser().resolve()
    if destination.exists():
        parser.error("Destination already exists. Choose a NEW directory.")
    if inside(destination, source) or inside(destination, package):
        parser.error("Destination must be outside the source project and code package.")
    if not (source / "config/analysis_config.R").is_file():
        parser.error("Source does not look like the original Project_2_2026 folder.")
    try:
        inputs = planned_files(source, args.include_results)
    except ValueError as exc:
        parser.error(str(exc))
    cloud = [f for f in inputs if getattr(f.stat(), "st_flags", 0) & CLOUD_ONLY]
    plan = {"source_project": str(source), "destination": str(destination),
            "input_files": len(inputs),
            "input_bytes": sum(f.stat().st_size for f in inputs),
            "cloud_only_files": len(cloud),
            "include_results": args.include_results}
    print(json.dumps(plan, indent=2))
    if cloud and not args.allow_cloud_download:
        for f in cloud[:10]:
            print("Not downloaded:", f.relative_to(source))
        parser.error("Some inputs are iCloud placeholders. Download them in Finder "
                     "first, or explicitly allow cloud downloads. No files copied.")
    if args.dry_run:
        return
    # All location/input checks finish before the first write.
    # The package includes small historical result tables for plotting. Do not
    # populate new fitting directories with those unsigned output snapshots.
    shutil.copytree(package, destination,
                    ignore=shutil.ignore_patterns("__pycache__", ".DS_Store",
                                                 ".venv", "venv", ".git",
                                                 "results"))
    for f in inputs:
        target = destination / f.relative_to(source)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, target)
    plan["created_utc"] = datetime.now(timezone.utc).isoformat()
    (destination / "workspace_copy_record.json").write_text(
        json.dumps(plan, indent=2) + "\n", encoding="utf-8")
    print("Workspace copied. Read docs/REPRODUCING.md before fitting models.")
    print("The extension's packaged safety/summation fixes change frozen source hashes.")
    print("For NEW fits, retain the old manifest as provenance and generate a new")
    print("manifest in a new run root; never refreeze a copied completed run.")


if __name__ == "__main__":
    main()
