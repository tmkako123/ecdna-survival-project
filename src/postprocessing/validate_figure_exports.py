"""Validate the 12-figure presentation export and its numeric validation log.

Reads PDFs/PNGs without altering them; writes export_validation.json under the
audit directory. Usage: python3 src/postprocessing/validate_figure_exports.py .
Optional --figures and --audit paths support isolated rendering destinations.
Dependencies: pypdf and Pillow. This checks export structure, not visual layout.
"""
from pathlib import Path
import argparse
import csv
import json
from pypdf import PdfReader
from PIL import Image

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("root", type=Path, help="Project root containing figures/ and results/.")
parser.add_argument("--figures", type=Path, help="Override the presentation_v2 figure directory.")
parser.add_argument("--audit", type=Path, help="Override the figure_redesign_v2 audit directory.")
args = parser.parse_args()
root = args.root.resolve(strict=True)
out = args.figures if args.figures is not None else root / "figures" / "presentation_v2"
audit = args.audit if args.audit is not None else root / "results" / "figure_redesign_v2"
checks = []


def check(name, passed, detail=""):
    checks.append({"check": name, "passed": bool(passed), "detail": detail})
    if not passed:
        raise AssertionError(f"{name}: {detail}")


pdfs = sorted(out.glob("*.pdf"))
pngs = sorted(out.glob("*.png"))
check("13 PDF exports", len(pdfs) == 13, str(len(pdfs)))
check("12 PNG exports", len(pngs) == 12, str(len(pngs)))
for path in pdfs:
    reader = PdfReader(path)
    expected = 12 if path.name == "RSF_figures_presentation_v2.pdf" else 1
    check(f"{path.name}: page count", len(reader.pages) == expected)
    for i, page in enumerate(reader.pages, 1):
        width = float(page.mediabox.width)
        height = float(page.mediabox.height)
        check(f"{path.name}: page {i} ratio", abs(width / height - 16 / 9) < 1e-5)
        text = page.extract_text() or ""
        check(f"{path.name}: page {i} searchable text", len(text) > 300 and "FIGURE" in text)
        fonts = page["/Resources"].get("/Font", {})
        for font_ref in fonts.values():
            font = font_ref.get_object()
            descriptor = font.get("/FontDescriptor")
            if descriptor is None and "/DescendantFonts" in font:
                descriptor = font["/DescendantFonts"][0].get_object().get("/FontDescriptor")
            embedded = descriptor is not None and any(
                k in descriptor.get_object() for k in ("/FontFile", "/FontFile2", "/FontFile3")
            )
            check(f"{path.name}: page {i} embedded {font.get('/BaseFont')}", embedded)
for path in pngs:
    with Image.open(path) as im:
        check(f"{path.name}: dimensions", im.size == (4000, 2250), str(im.size))
        # Quartz PNGs omit the optional pHYs DPI tag. Check the actual pixel
        # density at the declared 13 1/3 x 7.5 inch presentation page size.
        check(f"{path.name}: 300 pixels/inch at declared size", abs(im.width / (40 / 3) - 300) < .1 and abs(im.height / 7.5 - 300) < .1,
              "4,000 x 2,250 pixels; optional DPI metadata: " + str(im.info.get("dpi", "not stored by Quartz")))
with (audit / "figure_validation.csv").open() as handle:
    numerical = list(csv.DictReader(handle))
check("R numerical/plot validation", all(x["passed"] == "TRUE" for x in numerical), f"{len(numerical)} checks")
with (audit / "export_validation.json").open("w") as handle:
    json.dump(checks, handle, indent=2)
print(f"PASS: {len(checks)} export checks; {len(numerical)} R validation checks.")
