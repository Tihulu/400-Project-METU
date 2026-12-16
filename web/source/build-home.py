# SPDX-License-Identifier: AGPL-3.0-only
"""Build the English and Turkish landing pages from the measured fit records."""
import csv
from hashlib import sha256
import json
from math import isclose, pi
from pathlib import Path
import re

WEB = Path(__file__).resolve().parents[1]
SRC = WEB / "source"
REPO = WEB.parent
URL = "https://github.com/Tihulu/400-Project-METU"
with (REPO / "further/PHYS400-39-radius.csv").open(encoding="utf-8") as f:
    data = [dict({key: float(row[key]) for key in ("r", "s", "dense", "vqe", "abs_error")},
                 evaluations=int(row["evaluations"])) for row in csv.DictReader(f)]
assert len(data) == 39
for i, row in enumerate(data, 1):
    assert isclose(row["r"], i / 10)
    s = .5 * (1 + 5 / (2 * row["r"])) ** .25
    assert isclose(row["s"], s) and isclose(row["dense"], pi * s / 16, abs_tol=1e-14, rel_tol=0)
    assert abs(abs(row["dense"] - row["vqe"]) - row["abs_error"]) < 2e-16
    assert row["abs_error"] < 5e-13

template = (SRC / "home.in").read_text(encoding="utf-8")
template = template.replace("@reader", (SRC / "reader.in").read_text(encoding="utf-8"))
template = template.replace("@fits", json.dumps(data, separators=(",", ":"), allow_nan=False))
template = template.replace("@repo", URL)
for file in ("home.css", "home.js", "reader.css", "reader.js", "type.css"):
    digest = sha256((WEB / file).read_bytes()).hexdigest()[:16]
    template = template.replace('"' + file + '"', f'"{file}?v={digest}"')
for i, name in enumerate(("index.html", "tr.html")):
    html = re.sub(r"«([^«»|]*)\|([^«»]*)»", lambda m: m[i + 1], template)
    assert "«" not in html and "»" not in html
    (WEB / name).write_text(html, encoding="utf-8")
    print(f"Built {name} with {len(data)} fits")

