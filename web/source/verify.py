# SPDX-License-Identifier: AGPL-3.0-only
"""Check the two rendered guides, the exact minima and the archive images offline."""
import base64
import hashlib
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
        self.slides, self.radii = 0, []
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
        if "slideformula" in attrs.get("class", "").split():
            self.slides += 1
        if "data-eqr" in attrs:
            self.radii.append(float(attrs["data-eqr"]))
        if tag == "math":
            self.math = True
        if tag == "pre" and self.lesson:
            assert not self.lesson or self.math
            self.pre = True
            self.listings.append("")

    def handle_data(self, text):
        if self.pre:
            self.listings[-1] += text

    def handle_endtag(self, tag):
        if tag == "pre" and self.lesson:
            self.pre = False
        if tag == "article":
            self.lesson = False


example = (web / "vqe_example.py").read_text(encoding="utf-8")
blocks = [s.strip() for s in re.split(r"^# %% [^\n]+\n", example, flags=re.M)[1:]]
assert len(blocks) == 7 and "RUN_ON_QPU = False" in blocks[-1]
for page in ["reference.html", "reference.tr.html"]:
    parser = Reader()
    html = (web / page).read_text(encoding="utf-8")
    # Verify both languages against the final files, including the CSS bundle.
    for name in ('type.css', 'math.css', 'lab.css', 'lab-data.js', 'lab.js', 'stellar.js', 'stellar.css', 'reference.css'):
        revision = hashlib.sha256((web/name).read_bytes()).hexdigest()[:16]
        assert html.count(f'"{name}?v={revision}"') == 1, (page, name)
        assert f'"{name}"' not in html, (page, name)
    parser.feed(html)
    parser.close()
    assert {"explore","present","menu","burger","archive-links","model","guide","notebooks","runs"} <= parser.ids
    assert not ({"corrected","ph-chart","studies","papers","paper-reader"} & parser.ids)
    home = "tr.html" if page == "reference.tr.html" else "index.html"
    assert f"{home}#study" in parser.links
    assert {"reference.html", "reference.tr.html"} <= set(parser.links)
    assert {"check", "nomass", "backscan", "equations", "eq-five", "eq-twelve", "eq-scale"} <= parser.ids
    assert {"normalization", "norm-r", "norm-vqe", "presentation-normalization"} <= parser.ids
    assert {'quantum-bridge','packet-lab','qsky-panel','qp-counts','pt-fallback',
            'presentation-circuits','pt-hold-label'} <= parser.ids
    assert {'presentation-shell', 'presentation-discussion'} <= parser.ids
    assert parser.slides == 50 and parser.radii == [0.2, 1.0, 5.0]
    assert {'sampling','thermal-vqe','pairfreq','sqtable','pairrun'} <= parser.ids
    assert {'hawking-lab','presentation-hawking','hl-ray','hl-fit','hl-pair','hl-wave'} <= parser.ids
    assert {'particle-lab','sky-lab','pt-H','pt-transfer','sk-chart','sk-ratio',
            'presentation-particle','presentation-sky'} <= parser.ids
    assert {'sk-source-chart','sk-peak','sk-separation','sk-bin','sk-fit',
            'sk-star','sk-observed','sk-export'} <= parser.ids
    assert {'sk-source-export','sk-compare','sk-ruler','sk-sweep','sk-rate',
            'sk-frequency','sk-wavelength','sk-energy-mode','sk-frequency-mode'} <= parser.ids
    assert {'ms-curve','ms-hist','measurements','presentation-shots','ms-rerun'} <= parser.ids
    assert {'pt-equation','pt-shift','pt-local-terms','pt-h-terms','pt-scale',
            'pt-vqe','ms-budget','ms-origin'} <= parser.ids
    for law in ('rest','local','canonical','fall','ray'):
        assert html.count(f'data-pt-law="{law}"') == 2, (page, law)

    assert {'simulation-map','presentation-equations','eq-matched','eq-gates',
            'energy-five','energy-twelve','energy-half','energy-loop','checkwhy'} <= parser.ids
    assert html.count('class="slide-role"') == parser.slides - 1
    legend = html.split('id="checkvals"',1)[1].split('</dl>',1)[0]
    assert legend.count('<math ') == 5 and legend.count('<dd ') == 5
    assert {'presentation-targets','presentation-flat','checkm','checkfit','energy-slice','deckplot'} <= parser.ids
    assert 'id="nomass" type="checkbox" checked' not in html
    assert html.count('class="operation"') == 7 + 8 + 4
    assert 'SIMULATION_MAP' not in html
    assert parser.listings == blocks
    for target in parser.links:
        if target.startswith("#"):
            assert target[1:] in parser.ids, target
        elif target.startswith(github):
            path = unquote(target[len(github):].split("#")[0])
            assert (repo / path).is_file(), path
        elif not target.startswith("https://"):
            resource, _, section = target.partition("#")
            resource = resource.partition("?")[0]
            if resource.endswith("/"):
                resource += "index.html"
            assert (web / resource).exists(), target
            if section:
                assert f'id="{section}"' in (web / resource).read_text(encoding="utf-8"), target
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

# Compare the single-field spectrum with independent sums of the partial waves.
spec = np.array(study['thermal'])
assert spec.shape == (30, 4)
gamma = {(w, ell): trans for w, ell, trans, refl in study['waves']}
for (w, n, flux, power), row in zip(spec, read_table('hawking'), strict=True):
    assert [w, n, flux, power] == [float(row[k]) for k in ('w','occupation','number','power')]
    modes = sum((2*l+1)*gamma[w, l] for l in range(3))
    assert_allclose(n, 1/np.expm1(8*np.pi*w), rtol=1e-13, atol=0)
    assert_allclose([flux,power], [modes*n/(2*np.pi),w*flux], rtol=1e-13, atol=0)
assert_allclose(spec[np.argmax(spec[:,2:], axis=0),0], [0.08,0.12])
assert_allclose(np.trapezoid(spec[:,3], x=spec[:,0]), 7.4011311646e-5, rtol=1e-10, atol=0)
# Local X signs in the same bit order as the four buttons in the paper section.
modes = {1: np.array([1.,1.])/np.sqrt(2), -1: np.array([1.,-1.])/np.sqrt(2)}
for a in modes:
    for b in modes:
        trial = np.kron(modes[a],modes[b])
        fourier = np.fft.ifft(np.eye(4), norm='ortho')
        p_squared = np.diag((np.arange(4)-2)**2*np.pi/8)
        block = fourier.conj().T @ p_squared @ fourier
        assert_allclose(trial @ block @ trial, np.pi/16*(3+a+2*b+2*a*b), atol=1e-14)
print('Paper comparison, thermal spectrum and band integral OK.')

# Check both input tables and the physical domain of the static energy.
assert len(study['hamiltonian']) == 100 and len(study['shell']) == 7
for values, row in zip(study['hamiltonian'], read_table('hamiltonian'), strict=True):
    assert values == [float(row[k]) if row[k] else None
                      for k in ('rho','R','E5','E12','T_slice','E_inf')]
    rho, R, e5, e12, spatial, energy = values
    psi = 1 + 2.5/rho
    assert_allclose([R, e5, e12, spatial], [rho*psi**2, np.pi/32*psi**.25,
                    2*e5, np.pi/16/psi**4], rtol=2e-10, atol=0)
    if rho <= 2.5:
        assert energy is None
    else:
        assert_allclose(energy, (1-2.5/rho)/psi*np.sqrt(1+2*spatial), rtol=2e-10)
for point, row in zip(study['shell'], read_table('shell'), strict=True):
    assert point == [int(row['n']), float(row['proper']), float(row['areal'])]
print('100 radii and 7 shell refinements verified.')

# Check the prep circuit against the closed form, independent of browser code.
for key, stem in (('pairs', 'pair_vqe'), ('sampling', 'modern')):
    assert study[key] == [{k: float(v) for k,v in row.items()} for row in read_table(stem)]
assert len(study['pairs']) == 30
for d, (w, mean, count, power) in zip(study['pairs'], study['thermal'], strict=True):
    assert (d['w'], d['bits'], d['shots']) == (w, 3, 8192)
    assert_allclose(d['n_vqe'], mean-8/np.expm1(64*np.pi*w), atol=2e-14, rtol=0)
    assert_allclose([d['number_vqe'], d['power_vqe']],
                    np.array([count,power])*d['n_vqe']/mean, rtol=2e-12, atol=1e-17)
assert [d['shots'] for d in study['sampling']] == [2**k for k in range(3,12)]
for d in study['sampling']:
    assert 0 <= d['sqd_full'] <= d['active_full'] <= d['repeats'] == 64
    assert d['sqd_dim'] <= d['active_dim'] <= min(16, 2+d['sqd_dim'])
    assert d['active_err'] <= d['sqd_err']+1e-14
print("30 thermal circuit runs and 9 sampling budgets verified.")

# Independent operator minima for the 2022 grid, then the new statevector estimates.
norm = study['normalization']
assert norm == [{k: float(v) for k,v in row.items()} for row in read_table('PHYS400-39-radius')]
assert len(norm) == 39 and sum(d['evaluations'] for d in norm) == 25761
history = 1.0
for i, d in enumerate(norm, start=1):
    assert d['r'] == i/10
    k0 = np.pi/16
    scale = 0.5*(1+2.5/d['r'])**0.25
    history *= scale
    assert_allclose([d[k] for k in ('s','old_loop','half_only','reset_only','fixed','dense')],
                    [scale,2*k0*history,k0*history,2*k0*scale,k0*scale,k0*scale],
                    rtol=3e-13, atol=0)
    assert_allclose(abs(d['vqe']-d['dense']), d['abs_error'], rtol=0, atol=1e-15)
    assert d['abs_error'] < 4.59e-13
for page in ('reference.html','reference.tr.html'):
    slide = (web/page).read_text(encoding='utf-8').split('id="presentation-normalization"')[1].split('</article>')[1]
    for key in ('old_loop','half_only','reset_only','fixed'):
        value = format(norm[9][key], '.8f')
        assert (value.replace('.', ',') if page == 'reference.tr.html' else value) in slide
print('39 radii, four operator controls, VQE estimates and both slides verified.')

# Reconcile every control in the Hawking lab with its saved calculation.
for key, stem, size in (
    ('ray', 'horizon_qft', 15), ('counts', 'horizon_counts', 10),
    ('thermalOpt', 'thermal_optimizers', 45), ('squeeze', 'squeezing', 90),
    ('packet', 'wave_packet', 30), ('flux', 'horizon_flux', 30)
):
    assert len(study[key]) == size
    for d, row in zip(study[key], read_table(stem), strict=True):
        assert d == {k: (v if k in ('case','method') else float(v) if v else None)
                     for k, v in row.items()}
for d in study['ray']:
    assert_allclose(d['MT'], -d['w']/np.log(d['ratio']), rtol=2e-14)
    assert d['fft_error'] < 1e-12
    assert_allclose(d['n_vqe'], d['mean']-8/np.expm1(-8*d['log_ratio']), atol=2e-14)
for d in study['counts']:
    assert (d['median'] is None) == (d['missing'] == d['repeats'])
    assert 0 <= d['empty_bins'] <= 53
for w in (.02,.08,.12,.30,.60):
    for budget in (3456,27648):
        trials = [d for d in study['thermalOpt'] if d['w']==w and d['budget']==budget]
        assert len(trials) == 4 and all(d['settings']*d['shots_per_setting']==budget for d in trials)
        for key in ('fit_median','readout_median'):
            assert min(trials, key=lambda d:d[key])['method']=='parallel'
for d in study['squeeze']:
    assert_allclose(d['n_exact'], 1/np.expm1(8*np.pi*d['w']), rtol=1e-12)
for d in study['packet']:
    assert_allclose(d['transmitted']+d['reflected'],1, atol=1e-8, rtol=0)
for d, thermal in zip(study['flux'], study['thermal'], strict=True):
    assert_allclose([d['w'], d['power_reference']], [thermal[0], thermal[3]], rtol=1e-10)
    assert_allclose(d['power'], d['w']*d['n_vqe']*d['transmission_weight'])
assert_allclose(np.trapezoid([d['power'] for d in study['flux']],
                             x=[d['w'] for d in study['flux']]), 7.396671576e-5, rtol=1e-9, atol=0)
print('Hawking lab verified across six tables, including the 30-frequency band power.')

# Recompute the bands and every displayed sample from raw outcomes.
field=study['fieldShots']
raw=study['fieldCounts']
particles=study['particleShots']
assert (len(field),len(raw),len(particles))==(180,4320,117)
for key, stem in (('fieldShots','field_shots'),('particleShots','radius_shots')):
    for row, d in zip(read_table(stem), study[key], strict=True):
        assert {k:float(v) for k,v in row.items()} == {k:v for k,v in d.items() if k!='offset'}
for row, counts in zip(read_table('field_counts'),raw,strict=True):
    assert [int(row[f'c{i}']) for i in range(8)]==counts
for idx, d in enumerate(field):
    start=d['offset']
    assert start == idx*24
    block=np.asarray(raw[start:start+24])
    assert (block.sum(axis=1)==d['shots']).all() and (block>=0).all()
    n=block@np.arange(8)/d['shots']
    assert n[0]==d['first'] and np.sum(n==0)==d['zeros']
    p=d['error']
    for pre, estimator in (('',n),('corr_', (n-7*p)/(1-2*p))):
        assert_allclose([d[pre+k] for k in ('mean','p10','median','p90')],
                        [estimator.mean(),*np.percentile(estimator,[10,50,90])],atol=2e-15)
    flux=study['flux'][round(50*d['w'])-1]
    assert_allclose([d['q'],d['power_scale']*d['target']], [flux['ratio'],flux['power']],atol=1e-14)
for d in particles:
    counts=np.array([d['c'+str(i)] for i in range(16)])
    assert counts.sum()==d['shots'] and d['repeats']==32
    scores=np.array([24,16,10,10,10,2,4,4,18,10,4,4,12,4,6,6])
    ref=np.pi/32*(1+2.5/d['r'])**.25
    assert_allclose([d['exact'],d['first']], [ref,(ref/2)*(counts@scores)/d['shots']],rtol=3e-14)
    assert d['exact']-1e-14 <= d['p10'] <= d['median'] <= d['p90']
for page in ('reference.html','reference.tr.html'):
    text=(web/page).read_text().split('id="presentation-shots"')[1].split('</article>')[0]
    example=next(d for d in field if d['w']==.12 and d['error']==.01 and d['shots']==1024)
    for k in ('median','corr_median','target'):
        value=format(example[k],'.5f')
        assert (value.replace('.',',') if page=='reference.tr.html' else value) in text
print('4,320 Aer readouts and 117 radius summaries match the two measurement panels.')

# The portable report embeds the same notebook, program and results as the website.
portable = (web / 'PHYS400-Rapor.html').read_text(encoding='utf-8')
downloads = dict(re.findall(r'download="([^"]+)" href="data:[^"]+?;base64,([^"]+)"', portable))
for filename, path in [('Normalizasyon.ipynb','notebooks/normalization.tr.ipynb'),
                       ('hawkingrad_fixed.py','further/hawkingrad_fixed.py'),
                       ('39-radius.csv','further/PHYS400-39-radius.csv')]:
    assert base64.b64decode(downloads[filename]) == (repo / path).read_bytes()
print('Equation labels, slide roles and offline downloads OK.')

# Each site entry must retain the mass, radius and direction of its own fit.
targets = study['targets']
source = read_table('radial_targets')
assert len(targets) == len(source) == 3003
assert len({tuple(row[:3]) for row in targets}) == 3003
for data_row, original in zip(targets, source, strict=True):
    m, i, j, ideal, sampled = data_row
    assert 0 <= m <= 10 and 1 <= i <= 39
    assert (m, i) == (int(original['M']), round(float(original['r'])*10))
    assert j == ['fixed','once','half','old','slice'].index(original['target']) + 3*(original['direction']=='back')
    assert [ideal, sampled] == [float(original[k]) for k in ('ideal','sampled')]
    assert abs(ideal / float(original['exact']) - 1) < 1e-12
print('6,006 target fits and both interactive guides verified.')

# Both languages use the published EGRET table and the spin-one transmission.
assert len(study['egret']) == 10 and len(study['photons']) == 532
assert study['egret'] == [{k:float(v) for k,v in row.items()} for row in read_table('egret')]
assert study['photons'] == [[float(row['w']),float(row['weight'])] for row in read_table('photon_barrier')]
# The mini plot shows the photon number spectrum per energy, not its energy-weighted form.
w, weight = np.asarray(study['photons']).T
peak = w[np.argmax(weight/np.expm1(8*np.pi*w))]
assert_allclose(peak, .228, atol=1e-10)
hbar_eVs = 6.62607015e-34/(2*np.pi*1.602176634e-19)
peak_eV = peak * hbar_eVs * 299792458**3 / (10*1.3271244e20)
assert_allclose(peak_eV, 3.05e-12, rtol=.002, atol=0)
first,second,*_ = read_table('sky')
assert_allclose(float(first['ratio']),0.0201942,rtol=1e-5)
assert_allclose(float(second['ratio'])/float(first['ratio']),0.05238,rtol=2e-4)
print('Test particle and photon data OK')
