# SPDX-License-Identifier: AGPL-3.0-only
"""Refresh both interactive guides and the offline research archive."""
import base64
import csv
import json
from pathlib import Path
import re
from shutil import copyfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[2]
REL = Path("2026/ringdown")
STUDY, WEB = ROOT / REL, ROOT / "web" / REL
PDF = STUDY / "paper/Ringdown.pdf"
FILES = """README.md README.tr.md Ringdown.html Ringdown.ipynb Ringdown.tr.ipynb
build_site.py check_records.py figures.py readout.py requirements.txt ringdown.py
study.py template.html verify.py paper/Ringdown.pdf paper/Ringdown.tex
paper/figures/shots.pdf paper/figures/sweep.pdf paper/figures/wave.pdf""".split()
TABLES = """modes convergence branches observations sampling ordering ancilla trace
ancilla_counts counts pauli""".split()
FILES.extend("data/" + name + ".csv" for name in TABLES)
pattern = re.compile(r"(?m)^(const D=)(\{.+\})(, \$=id=>)")
offline = (STUDY / "Ringdown.html").read_text(encoding="utf-8")
data = pattern.search(offline)[2]
model = json.loads(data)
if base64.b64encode(PDF.read_bytes()).decode() not in offline:
    raise ValueError("Rebuild Ringdown.html with the latest PDF first")
if len(model["modes"]) != 46 or len(model["coeff"]) != 46:
    raise ValueError("Review the slider range and labels for a new experiment")
with (STUDY / "data/observations.csv").open(newline="", encoding="utf-8") as file:
    rows = list(csv.DictReader(file))
if len(rows) != len(model["observations"]):
    raise ValueError("Observation count changed")
for row, item in zip(rows, model["observations"]):
    if any((float(row[k]) if isinstance(v, (int, float)) else row[k]) != v for k, v in item.items()):
        raise ValueError("Rebuild Ringdown.html from the current observations")
for name in ("index.html", "tr.html"):
    page = WEB / name
    body, replacements = pattern.subn(lambda m: m[1]+data+m[3], page.read_text(encoding="utf-8"))
    if replacements != 1:
        raise ValueError(f"Expected one data object in {name}")
    page.write_text(body, encoding="utf-8")
copyfile(PDF, WEB / PDF.name)
archive = WEB / "Kerr-Ringdown.zip"
with ZipFile(archive, "w") as out:
    for name in [Path("LICENSE")] + sorted(REL / f for f in FILES):
        entry = ZipInfo(name.as_posix(), date_time=(2026, 12, 16, 0, 0, 0))
        entry.external_attr = 0o100644 << 16
        out.writestr(entry, (ROOT / name).read_bytes(), compress_type=ZIP_DEFLATED, compresslevel=9)
print(f"Updated both languages and {archive.name} with {len(FILES)} study files and license.")
