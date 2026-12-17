# SPDX-License-Identifier: AGPL-3.0-only
"""Build the English and Turkish landing pages from the measured fit records."""
import csv
from hashlib import sha256
from html import escape
from urllib.parse import quote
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

# Keep both code links and the interactive destination in the HTML itself.
# Verify the catalogue every time so a new study cannot silently disappear.

subjects = ["«Archive and corrections|Arşiv ve düzeltmeler»", "«Four-qubit VQE|Dört kübitli VQE»",
            "«Geometry and waves|Geometri ve dalgalar»", "«Hawking radiation|Hawking ışınımı»",
            "«Kerr ringdown|Kerr titreşimleri»", "«Quantum advantage|Kuantum avantajı»"]
catalog = json.loads((REPO / "walkthroughs/catalog.json").read_text(encoding="utf-8"))
records = {record["path"]: record for record in catalog}
routes = json.loads((SRC / "routes.json").read_text(encoding="utf-8"))
assert len(records) == len(catalog) and records.keys() == routes.keys()
groups = [[] for _ in subjects]
for path, (chapter, title_tr, en, tr, keywords) in routes.items():
    record = records[path]
    assert 1 <= chapter <= len(subjects)
    title = f'«{escape(record["title"])}|{escape(title_tr)}»'
    terms = escape(" ".join([path, keywords, record["title"], title_tr, record["detail"]]))
    link = f'«{escape(en)}|{escape(tr)}»'
    base = URL + "/blob/main/walkthroughs/" + quote(path[:-3])
    lang = '«| <small>(EN)</small>»' if tr == en and not en.startswith("#") else ""
    groups[chapter - 1].append(
        f'<li data-terms="{terms}"><a href="{link}">{title}{lang}</a>'
        f'<span><a href="{base}.ipynb" aria-label="{title} · Jupyter">.ipynb</a>'
        f'<a href="{base}.py" aria-label="{title} · Python">.py</a></span></li>')
options, directory = [], []
# Keep the records of the original project available at the end of the list.
for n in (2, 3, 4, 5, 6, 1):
    subject, items = subjects[n-1], groups[n-1]
    assert items
    options.append(f'<option value="{n}">{subject} ({len(items)})</option>')
    directory.append(f'<div data-topic="{n}"><h3>{subject}</h3><ul>' + "\n".join(items) + '</ul></div>')

template = (SRC / "home.in").read_text(encoding="utf-8")
for part in ("contents", "origins", "radiation", "reader", "library-links"):
    template = template.replace("@" + part, (SRC / (part + ".in")).read_text(encoding="utf-8"))
# A study and its paper always point to the same interactive destination.
sites = {
    "energy": "#study",
    "shell": "lab/«index|tr».html#geometry",
    "cavities": "2026/cavities/index.html«|?lang=tr»",
    "kerr": "2026/«index|tr».html",
    "hawking": "reference«|.tr».html#hawking-lab",
    "observatory": "observatory/«index|tr».html",
    "ringdown": "2026/ringdown/«index|tr».html",
    "crossover": "2026/crossover/index.html",
    "spectral-barriers": "2026/spectral-barriers/index.html",
}
for key, destination in sites.items():
    token = f"@site({key})"
    assert template.count(token) == (1 if key in {"hawking", "observatory"} else 2), key
    template = template.replace(token, destination)
assert "@site(" not in template
template = template.replace("@directory", "\n".join(directory)).replace("@options", "".join(options))
template = template.replace("@count", str(len(records)))
template = template.replace("@fits", json.dumps(data, separators=(",", ":"), allow_nan=False))
template = template.replace("@repo", URL)
# GitHub Pages stores the ringdown archive in three parts. The mirror keeps
# one portable archive, so a home-only rebuild should still link to that file.
if (WEB / "2026/ringdown/Kerr-Ringdown-counts.zip").exists():
    template = template.replace('href="2026/ringdown/Kerr-Ringdown.zip" download',
        'href="https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/2026/ringdown/Kerr-Ringdown.zip"')
for file in ("home.css", "home.js", "reader.css", "reader.js", "type.css"):
    digest = sha256((WEB / file).read_bytes()).hexdigest()[:16]
    template = template.replace('"' + file + '"', f'"{file}?v={digest}"')
for i, name in enumerate(("index.html", "tr.html")):
    html = re.sub(r"«([^«»|]*)\|([^«»]*)»", lambda m: m[i + 1], template)
    assert "«" not in html and "»" not in html
    (WEB / name).write_text(html, encoding="utf-8")
    print(f"Built {name} with {len(data)} fits")

