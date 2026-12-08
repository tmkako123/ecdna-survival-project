#!/usr/bin/env python3
"""Check the report biological-figure exports against figure_manifest.csv.

Run after render_biological_figures.R:
    python3 figure_plotting/latex/figure_code/validate_exports.py figure_plotting/latex

Uses pypdf and Pillow. Reads PDFs/PNGs; writes figure_code/export_validation.json.
Optional combined supplementary S1 is checked when its PDF and PNG exist.
This verifies file structure, dimensions and pixel density; visual review is separate.
"""
import argparse
import csv
import json
from pathlib import Path

from PIL import Image
from pypdf import PdfReader


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent,
                        help="LaTeX report directory containing figure_code/ and figures/.")
    root = parser.parse_args().root.resolve(strict=True)
    code = root / "figure_code"
    with (code / "figure_manifest.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    expected = {"Figure_5_biological_added_value", "Figure_6_biological_context",
                "Figure_5_biological_extension"}
    assert len(rows) == 3 and {r["figure"] for r in rows} == expected, "Unexpected figure manifest."
    supplementary = root / "figures/Figure_S1_supplementary.pdf"
    if supplementary.exists():
        rows.append(dict(figure="Figure_S1_supplementary", width_mm=183, height_mm=148, png_dpi=600))
    results = []
    for row in rows:
        name = row["figure"]
        reader = PdfReader(root / "figures" / (name + ".pdf"))
        assert len(reader.pages) == 1, name + ": expected one page."
        page = reader.pages[0]
        width = float(page.mediabox.width) * 25.4 / 72
        height = float(page.mediabox.height) * 25.4 / 72
        assert abs(width - float(row["width_mm"])) < 0.01, name + ": incorrect PDF width."
        assert abs(height - float(row["height_mm"])) < 0.01, name + ": incorrect PDF height."
        assert len(page.extract_text() or "") > 30, name + ": expected searchable labels."
        with Image.open(root / "figures" / (name + ".png")) as im:
            pixels = list(im.size)
        dpi = [pixels[0] / (width / 25.4), pixels[1] / (height / 25.4)]
        assert all(abs(d - float(row["png_dpi"])) < 1 for d in dpi), name + ": incorrect pixel density."
        results.append(dict(figure=name, passed=True, width_mm=width, height_mm=height,
                            pixels=pixels, effective_dpi=dpi))
    (code / "export_validation.json").write_text(json.dumps(results, indent=2) + "\n")
    print(f"PASS: {len(results)} report figure pairs have valid PDF/PNG dimensions and searchable labels.")


if __name__ == "__main__":
    main()
