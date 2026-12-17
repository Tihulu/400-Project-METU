# SPDX-License-Identifier: AGPL-3.0-only
"""Render the paper reader's local pages, then update reader.js.

Install Pillow and PyMuPDF. Run python web/source/paper-pages.py for every
paper, or append one or more keys, e.g. energy or shell shell-tr.
"""
import argparse
import json
import shutil
from pathlib import Path
import re

import fitz
from PIL import Image

WEB = Path(__file__).resolve().parents[1]
PAPERS = {
    "energy": "papers/Ground-State-Energy.pdf",
    "shell": "lab/report.pdf",
    "shell-tr": "lab/report.tr.pdf",
    "cavities": "2026/cavities/Matched-Cavities.pdf",
    "kerr": "2026/Kerr-VQE.pdf",
    "ringdown": "2026/ringdown/Ringdown.pdf",
    "crossover": "2026/crossover/Crossover.pdf",
    "spectral-barriers": "2026/spectral-barriers/Spectral-Barriers.pdf",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("papers", nargs="*", help=", ".join(PAPERS))
    parser.add_argument("--from-web", type=Path, default=WEB, help="Alternative input directory")
    parser.add_argument("--from-study", action="store_true",
                        help="Sync the particle study PDF and bookmarked filenames before rendering")
    args = parser.parse_args()
    for key in args.papers:
        if key not in PAPERS:
            parser.error(f"Paper must be one of {', '.join(PAPERS)}")
    output = WEB / "papers"
    output.mkdir(exist_ok=True)
    if args.from_study:
        if args.from_web != WEB or (args.papers and "energy" not in args.papers):
            parser.error("--from-study requires the local energy paper")
        canonical = WEB.parent / "study/paper/Ground-State-Energy.pdf"
        shutil.copyfile(canonical, WEB / PAPERS["energy"])
        for old in ("Corrected-Radius-Scan.pdf", "Corrected-PHYS400.pdf"):
            shutil.copyfile(canonical, output / old)
            shutil.copyfile(canonical, WEB.parent / "2022/paper" / old)
    js = WEB / "reader.js"
    source = js.read_text(encoding="utf-8")
    match = re.search(r'const pageCounts = (\{[^\n]*\});', source)
    if not match:
        raise ValueError(f"No pageCounts object in {js}")
    counts = json.loads(match[1])
    for key in args.papers or PAPERS:
        pdf = args.from_web / PAPERS[key]
        with fitz.open(pdf) as doc:
            if not doc.page_count or doc.needs_pass:
                raise ValueError(f"Unable to read pages in {pdf}")
            for page in doc:
                zoom = 1200 / page.rect.width
                pix = page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), colorspace=fitz.csRGB, alpha=False)
                image = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
                target = output / f"{key}-{page.number + 1}.webp"
                image.save(target, "WEBP", lossless=True, method=4)
                if key == "energy":
                    shutil.copyfile(target, output / f"corrected-{page.number + 1}.webp")
            counts[key] = doc.page_count
            print(f"{key} — {counts[key]} pages from {pdf}")
    js.write_text(source[:match.start(1)] + json.dumps(counts) + source[match.end(1):], encoding="utf-8")


if __name__ == "__main__":
    main()
