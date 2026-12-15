# SPDX-License-Identifier: AGPL-3.0-only
"""Check the two rendered guides, the exact minima and the archive images offline."""
import base64
from html.parser import HTMLParser
import json
from pathlib import Path
import re
from urllib.parse import unquote

import numpy as np
from numpy.testing import assert_allclose

web = Path(__file__).resolve().parents[1]
repo = web.parent
github = "https://github.com/Tihulu/400-Project-METU/blob/main/"


class Reader(HTMLParser):
    def __init__(self):
        super().__init__()
        self.listings, self.ids, self.links = [], set(), set()
        self.pre, self.lesson, self.math = False, False, False

    def handle_starttag(self, tag, attr):
        attrs = dict(attr)
        if "id" in attrs:
            assert attrs["id"] not in self.ids
            self.ids.add(attrs["id"])
        if tag == "a":
            self.links.add(attrs["href"])
        if "data-lesson" in attrs:
            self.lesson, self.math = True, False
        if tag == "math":
            self.math = True
        if tag == "pre":
            assert not self.lesson or self.math
            self.pre = True
            self.listings.append("")

    def handle_data(self, text):
        if self.pre:
            self.listings[-1] += text

    def handle_endtag(self, tag):
        if tag == "pre":
            self.pre = False
        if tag == "article":
            self.lesson = False


example = (web / "vqe_example.py").read_text(encoding="utf-8")
blocks = [s.strip() for s in re.split(r"^# %% [^\n]+\n", example, flags=re.M)[1:]]
assert len(blocks) == 7 and "RUN_ON_QPU = False" in blocks[-1]
for page in ["index.html", "tr.html"]:
    parser = Reader()
    parser.feed((web / page).read_text(encoding="utf-8"))
    parser.close()
    assert parser.listings[:7] == blocks
    for target in parser.links:
        if target.startswith("#"):
            assert target[1:] in parser.ids, target
        elif target.startswith(github):
            path = unquote(target[len(github):].split("#")[0])
            assert (repo / path).is_file(), path
        elif not target.startswith("https://"):
            assert (web / target).exists(), target
    print(page, "links, math and Python blocks OK")

# Reconstruct the Fourier grid independently of the cached values in lab.js.
js = (web / "lab.js").read_text(encoding="utf-8")
stored = re.search(r"const minima = (\[.*?\])", js)[1]
values = json.loads(stored.replace("Math.PI/16", str(np.pi / 16)))
assert len(values) == 5
for q, reference in enumerate(values, 4):
    n = 2 ** (q - 2)
    F = np.fft.ifft(np.eye(n), norm="ortho")
    P = F.conj().T @ np.diag((np.arange(n) - n/2) * np.sqrt(np.pi/(2*n))) @ F
    terms = [np.kron(np.kron(np.eye(m), P @ P), np.eye(4//m)) for m in [1, 2, 4]]
    K = sum(terms)/2
    exact = np.linalg.eigvalsh(K)[0]
    assert_allclose(reference, exact, atol=1e-12, rtol=0)
    print(q, "qubits, E0(K) =", round(exact, 10))

data = (web / "lab-data.js").read_text(encoding="utf-8")
plots, fit = [json.loads(line.split("=", 1)[1][:-1]) for line in data.splitlines()]
archive = json.loads((repo / "hawkingradipytsim.ipynb").read_text(encoding="utf-8"))
assert set(plots) == {"3", "4", "6", "7", "9", "10"}
for key, item in {**plots, "5": {"b64": fit}}.items():
    raw = next(o["data"]["image/png"] for o in archive["cells"][int(key)]["outputs"]
               if "image/png" in o.get("data", {}))
    assert base64.b64decode(item["b64"]) == base64.b64decode("".join(raw))
print("Six original scans and the curve fit match the archived PNGs.")

# Compare values served to the interactive panels with the published tables.
import csv


def read_table(stem):
    with (repo / 'further' / (stem + '.csv')).open(encoding='utf-8') as fp:
        return list(csv.DictReader(fp))


study = json.loads(js.splitlines()[0].split('=', 1)[1].removesuffix(';'))
assert len(study['waves']) == 90 and len(study['fits']) == 120
assert len(study['sizes']) == 13
for point, row in zip(study['waves'], read_table('scattering'), strict=True):
    assert point == [float(row[k]) for k in ('w', 'ell', 'T', 'R')]
    assert abs(sum(point[2:])-1) < 1e-10
    assert point[2] >= float(row['bound']) - 1e-12
for point, row in zip(study['sizes'], read_table('lanczos'), strict=True):
    assert point == [float(row[k]) for k in ('dimension', 'energy', 'residual', 'matvecs')]
    assert point[0] == 2**int(row['q'])
runs = [d for d in read_table('optimizers') if d['mode'] != 'analytic']
for point, row in zip(study['fits'], runs, strict=True):
    assert point == [row['mode'], row['method'], float(row['exact_gap']), float(row['heldout_energy'])]
rot = [r for r in study['fits'] if r[:2] == ['sampled', 'Rotosolve']]
assert len(rot) == 10 and all(r[2] <= np.pi/1600 for r in rot)
assert sum(abs(r[3] - np.pi/16) <= np.pi/1600 for r in rot) == 8
print('13 widths, 120 optimizations and 90 scattering results match the reference tables.')
