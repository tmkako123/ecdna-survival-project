#!/usr/bin/env python3
"""Parse every shipped Python/R source without executing analysis code.

Optionally verify the complete distribution against PACKAGE_MANIFEST.csv.
Parsing checks syntax only; it does not replace statistical or runtime tests.
"""
from __future__ import annotations
import argparse
import ast
import csv
import hashlib
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tempfile


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-manifest", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    sources = []
    package_files = set()
    for directory, folders, filenames in os.walk(root):
        folders[:] = [name for name in folders
                      if name not in {"__pycache__", ".venv", "venv", ".git"}]
        for name in filenames:
            if name == ".DS_Store":
                continue
            p = Path(directory) / name
            if p.suffix in {".R", ".py"}:
                sources.append(p)
            if p != root / "PACKAGE_MANIFEST.csv":
                package_files.add(p.relative_to(root).as_posix())
    sources.sort()
    failures = []
    python_files = [p for p in sources if p.suffix == ".py"]
    r_files = [p for p in sources if p.suffix == ".R"]
    for p in python_files:
        try:
            ast.parse(p.read_text(encoding="utf-8-sig"), filename=str(p))
        except (SyntaxError, UnicodeError) as exc:
            failures.append(f"{p.relative_to(root)}: {exc}")
    rscript = shutil.which("Rscript")
    if not rscript:
        failures.append("Rscript was not found; R parsing was NOT checked.")
    else:
        with tempfile.TemporaryDirectory(prefix="project-source-check-") as tmp:
            paths = Path(tmp) / "r_sources.txt"
            paths.write_text("\n".join(str(p) for p in r_files) + "\n")
            expression = ('files <- readLines(commandArgs(TRUE)[1]); '
                          'failed <- FALSE; for(f in files) tryCatch(parse(f), '
                          'error=function(e) {failed <<- TRUE; '
                          'cat(f, conditionMessage(e), "\\n")}); '
                          'if(failed) quit(status=1)')
            result = subprocess.run([rscript, "-e", expression, str(paths)],
                                    capture_output=True, text=True)
            if result.returncode:
                failures.append(result.stdout + result.stderr)
    if args.verify_manifest:
        manifest = root / "PACKAGE_MANIFEST.csv"
        if not manifest.is_file():
            failures.append("PACKAGE_MANIFEST.csv is missing.")
        else:
            with manifest.open(newline="") as handle:
                reader = csv.DictReader(handle)
                if not {"path", "sha256"}.issubset(reader.fieldnames or []):
                    failures.append("Manifest requires path and sha256 columns.")
                    rows = []
                else:
                    rows = list(reader)
            listed = set()
            if not rows:
                failures.append("Manifest is empty.")
            for row in rows:
                relative = row.get("path") or ""
                safe = PurePosixPath(relative)
                if not relative or safe.is_absolute() or ".." in safe.parts or "\\" in relative:
                    failures.append("Manifest contains an unsafe or empty path.")
                    continue
                if relative in listed:
                    failures.append(f"Duplicate manifest path: {relative}")
                listed.add(relative)
                p = root / relative
                if not p.is_file():
                    failures.append(f"Missing packaged file: {row['path']}")
                elif hashlib.sha256(p.read_bytes()).hexdigest() != row["sha256"]:
                    failures.append(f"Changed packaged file: {row['path']}")
            if listed != package_files:
                failures.append("Manifest file list differs from package: "
                                f"{len(package_files - listed)} unlisted, "
                                f"{len(listed - package_files)} missing/invalid.")
    print(f"Python sources: {len(python_files)}; R sources: {len(r_files)}")
    if failures:
        print("\n".join(failures), file=sys.stderr)
        raise SystemExit(1)
    print("PASS: all shipped source files parse." +
          (" Packaged file checksums match." if args.verify_manifest else ""))


if __name__ == "__main__":
    main()
