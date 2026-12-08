"""Verify the finalized scientific PDF/PNG exports without changing inputs."""
from pathlib import Path
import csv
import hashlib
import json
import sys
from pypdf import PdfReader
from PIL import Image

root = Path(sys.argv[1]).resolve()
out = root / "figures"
audit = root / "results/figure_qc"
checks = []


def check(name, passed, detail=""):
    checks.append({"check": name, "passed": bool(passed), "detail": detail})
    if not passed:
        raise AssertionError(f"{name}: {detail}")


pdfs, pngs = sorted(out.glob("*.pdf")), sorted(out.glob("*.png"))
check("Seven PDF exports", len(pdfs) == 7, str(len(pdfs)))
check("Six PNG exports", len(pngs) == 6, str(len(pngs)))
for path in pdfs:
    reader = PdfReader(path)
    expected = 6 if path.name == "RSF_biological_expansion_figure_book.pdf" else 1
    check(f"{path.name}: page count", len(reader.pages) == expected)
    for i, page in enumerate(reader.pages, 1):
        w, h = float(page.mediabox.width), float(page.mediabox.height)
        check(f"{path.name}: page {i} dimensions", abs(w - 960) < .01 and abs(h - 540) < .01)
        text = page.extract_text() or ""
        check(f"{path.name}: page {i} searchable text", len(text) > 300 and "FIGURE" in text)
        for ref in page["/Resources"].get("/Font", {}).values():
            font = ref.get_object()
            descriptor = font.get("/FontDescriptor")
            if descriptor is None and "/DescendantFonts" in font:
                descriptor = font["/DescendantFonts"][0].get_object().get("/FontDescriptor")
            embedded = descriptor is not None and any(
                x in descriptor.get_object() for x in ("/FontFile", "/FontFile2", "/FontFile3")
            )
            check(f"{path.name}: page {i} embedded {font.get('/BaseFont')}", embedded)
for path in pngs:
    with Image.open(path) as im:
        check(f"{path.name}: dimensions", im.size == (4000, 2250), str(im.size))
        check(f"{path.name}: not blank", len(im.getcolors(maxcolors=256) or range(257)) > 2)
with (audit / "figure_validation.csv").open() as handle:
    numerical = list(csv.DictReader(handle))
check("R plotting and input-integrity checks", all(x["passed"] == "TRUE" for x in numerical))
with (audit / "export_validation.json").open("w") as handle:
    json.dump(checks, handle, indent=2)
with (audit / "exports_sha256.csv").open("w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["file", "bytes", "sha256"])
    for path in pdfs + pngs:
        writer.writerow([path.name, path.stat().st_size, hashlib.sha256(path.read_bytes()).hexdigest()])
print(f"PASS: {len(checks)} export checks and {len(numerical)} R checks. Visual review remains separate.")
