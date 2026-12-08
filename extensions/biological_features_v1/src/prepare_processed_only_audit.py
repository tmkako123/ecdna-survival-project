#!/usr/bin/env python3
"""Create a fresh numerical-audit root from existing processed cohorts.

This is NOT raw annotation reconstruction. It copies three already processed
cohort inputs, the packaged code/configuration and protocol into a new directory,
freezes exactly those available files, and checks model inputs and split logic.
It never reuses original model checkpoints or fabricates missing input hashes.

Example, from the packaged extension directory:
  python3 src/prepare_processed_only_audit.py \
    --input-root /path/to/original/extensions/biological_features_v1 \
    --destination /path/to/new_extension_numerical_audit
"""
import argparse
import hashlib
import json
import shutil
import subprocess
from pathlib import Path


INPUTS = (
    "data/processed/analysis_cohort.csv",
    "data/processed/endpoint_sensitivity_cohort.csv",
    "data/raw/base/analysis_cohort.csv",
)


def locally_available(path):
    if not path.is_file():
        raise FileNotFoundError(f"Required cohort file is missing: {path}")
    stat = path.stat()
    # UF_DATALESS on macOS: avoid waiting indefinitely for cloud hydration.
    if getattr(stat, "st_flags", 0) & 0x40000000:
        raise RuntimeError(f"Download this iCloud file before continuing: {path}")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-root", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    args = parser.parse_args()
    code_root = Path(__file__).resolve().parents[1]
    input_root = args.input_root.resolve()
    destination = args.destination.resolve()
    if destination.exists():
        parser.error("Destination already exists. Choose a new directory.")
    if shutil.which("Rscript") is None:
        parser.error("Rscript is required to freeze and validate the new audit root.")
    files = [(input_root / name, name) for name in INPUTS]
    for directory in ("src", "config"):
        files.extend((p, str(p.relative_to(code_root)))
                     for p in (code_root / directory).rglob("*")
                     if p.is_file() and "__pycache__" not in p.parts and not p.name.startswith("."))
    for document in ("PROTOCOL.md", "SCRIPT_GUIDE.md"):
        files.append((code_root / "docs" / document, "docs/" + document))
    for name in ("freeze_manifest.R", "build_gene_features.py"):
        original = "provenance/frozen_source/" + name
        files.append((code_root / original, original))
    for source, _ in files:
        locally_available(source)
    destination.mkdir(parents=True)
    for source, relative in files:
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
        if digest(source) != digest(target):
            raise RuntimeError(f"Copied file differs: {relative}")
    audit = destination / "audit"
    audit.mkdir()
    inventory = [{"path": name, "bytes": (destination / name).stat().st_size,
                  "sha256": digest(destination / name)} for name in INPUTS]
    (audit / "processed_input_checksums.json").write_text(json.dumps(inventory, indent=2) + "\n")
    (destination / "NUMERICAL_RERUN_SCOPE.txt").write_text(
        "Fresh numerical validation from copied processed cohorts, not a raw gene/enhancer rebuild.\n"
        "Model definitions, tuning grid and seeds are unchanged. The new manifest covers only\n"
        "the actual files in this root. No historical checkpoint is copied or reused.\n"
        "Results establish numerical behavior on supplied model inputs; they cannot verify\n"
        "the upstream raw annotations that generated those model inputs.\n"
    )
    commands = [
        ["Rscript", "src/freeze_manifest.R", "."],
        ["Rscript", "src/validate_expansion.R", "--root", ".",
         "--report", "audit/input_validation.csv"],
    ]
    with (audit / "preparation.log").open("w") as log:
        for command in commands:
            subprocess.run(command, cwd=destination, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
    print(f"Created and validated fresh numerical-audit root: {destination}")
    print("Run the fixed production commands in docs/SCRIPT_GUIDE.md from that root.")
    print("No models have been fitted by this preparation helper.")


if __name__ == "__main__":
    main()
