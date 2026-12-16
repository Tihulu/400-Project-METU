"""Rebuild the English study from the archived computations.

Run python build_site.py [--hosted /path/to/2026/ringdown/index.html].
The standalone file embeds the PDF. The optional hosted file points to sibling
Ringdown.pdf and Kerr-Ringdown.zip. Neither version requests data at runtime.
"""
from pathlib import Path
import argparse
import base64
import csv
import gzip
import json
from itertools import product
from ringdown import LABELS, block, pauli

ROOT = Path(__file__).resolve().parent
PROJECT = "https://tihulu.github.io/400-Project-METU/"
FIELDS = 'shots u v rel_error nearest cost eval_shots k a b c p q r'.split()
BASES = [''.join(basis) for basis in product('XYZ', repeat=2)]


def value(v):
    if v in ('', None):
        return None
    try:
        x = float(v)
        return int(x) if x.is_integer() else x
    except ValueError:
        return v


def load(path):
    with (ROOT / (path + '.csv')).open(encoding='utf-8', newline='') as f:
        return [{k: value(v) for k, v in r.items()} for r in csv.DictReader(f)]


def index(r):
    return (r['method'], int(r['mode']), int(r['budget']), int(r['seed']), float(r['noise']))


def ensemble():
    """Group each trajectory with its endpoint. Retain all monitor histograms."""
    exp = {s: load('experiments/' + s)
           for s in ('baseline', 'resources', 'second_event', 'summary', 'diagnostics')}
    exp['bfgs'] = [[r['mode'], r['step'], r['rel_error']]
                   for r in load('experiments/baseline_history')]
    exp['progress'] = [{k: r[k] for k in ('mode', 'method', 'budget', 'noise',
                                          'step', 'median_shots', 'median_rel_error')}
                       for r in load('experiments/convergence')]
    runs = {}
    counts = {}
    for r in load('experiments/runs'):
        runs[index(r)] = {k: r[k] for k in ('method', 'mode', 'budget', 'seed', 'noise',
                                              'seconds', 'queries', 'circuits', 'success')}
        runs[index(r)]['trace'] = []
    with gzip.open(ROOT / 'experiments/counts.csv.gz', 'rt', encoding='utf-8', newline='') as f:
        for r in csv.DictReader(f):
            if r['role'] != 'monitor':
                continue
            if r['method'] == 'pauli':
                raw = [int(r[f'{b}_{i:02b}']) for b in BASES for i in range(4)]
                assert sum(raw) == int(r['eval_shots'])
            else:
                raw = int(r['k'])
                assert raw + int(r['one']) == int(r['eval_shots'])
            counts[index(r), int(r['step'])] = raw
    for r in sorted(load('experiments/history'), key=lambda r: r['step']):
        run = runs[index(r)]
        assert len(run['trace']) == r['step']
        hist = [r[k] for k in FIELDS]
        # Only the display copy rounds circuit angles. Full precision is in CSV.
        hist[8:] = [round(x, 8) for x in hist[8:]]
        if r['step']:
            raw = counts[index(r), r['step']]
            if r['method'] == 'pauli':
                hist.append(raw)
            else:
                assert raw == r['k'] and abs(r['cost'] - 4*raw/r['eval_shots']) < 1e-12
        run['trace'].append(hist)
    for r in runs.values():
        assert len(r['trace']) == 11 and r['trace'][-1][0] == r['budget']
    assert len(runs) == 240 and len(exp['summary']) == 20
    exp['runs'] = list(runs.values())
    exp['fields'] = FIELDS + ['pauli_counts']
    exp['bases'] = BASES
    exp['notes'] = ('Each trace contains checkpoints 0–10. The optional final array contains '
                    'Pauli monitor counts by basis, then bit string 00, 01, 10, 11. Angles '
                    'are in radians rounded to 8 decimals. See CSV for full precision and probes.')
    return exp


def page_data():
    data = {s: load('data/' + s) for s in
            ('modes', 'convergence', 'branches', 'observations', 'sampling',
             'ordering', 'ancilla', 'trace')}
    data['coeff'] = {}
    for r in data['modes']:
        key = '%d_%g' % (r['mode'], r['spin'])
        T = block(complex(r['u_vqe'], -r['v_vqe']), r['spin'])
        data['coeff'][key] = list(zip(LABELS, pauli(T)))
    data['notes'] = {
        'mass_detector_solar': 68.4, 'event_spin': .68, 'reference': 'qnm 0.4.4',
        'vqe': 'Qiskit Statevector BFGS with classical gradients. Finite-shot runs use Qiskit Aer.',
        'units': 'f Hz, gamma inverse seconds, tau ms. u_ref and v_ref are dimensionless frequencies.',
        'observations': 'Published marginal summaries with no strain refit. See DOI fields.'}
    assert all(r['positive'] == 0 for r in data['ancilla'] if not r['detune'])
    data['experiment'] = ensemble()
    return data


def build():
    template = (ROOT / 'template.html').read_text(encoding='utf-8')
    for file in ('style.css', 'optimizer.html', 'circuits.html', 'radial.html', 'app.js'):
        path = ROOT / 'interactive' / file
        key = '__' + path.stem.upper() + '__'
        assert template.count(key) == 1
        template = template.replace(key, path.read_text(encoding='utf-8'))
    data = json.dumps(page_data(), separators=(',', ':'), allow_nan=False).replace('</', '<\\/')
    return template.replace('__DATA__', data)


def render(embed=True, hosted=None):
    html = build()
    if hosted:
        path = Path(hosted)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(html.replace('__PAPER__', ''), encoding='utf-8')
    script = ''
    if embed:
        pdf = base64.b64encode((ROOT / "paper/Ringdown.pdf").read_bytes()).decode('ascii')
        script = ("const pdfBytes=Uint8Array.from(atob('" + pdf + "'),x=>x.charCodeAt(0));"
                  "const url=URL.createObjectURL(new Blob([pdfBytes],{type:'application/pdf'}));"
                  "document.querySelectorAll('a.paper').forEach(x=>x.href=url);")
        html = html.replace('href="../../index.html', 'href="' + PROJECT + 'index.html')
        html = html.replace('href="../index.html', 'href="' + PROJECT + '2026/index.html')
        html = html.replace('href="Kerr-Ringdown.zip"', 'href="' + PROJECT + '2026/ringdown/Kerr-Ringdown.zip"')
    (ROOT / "Ringdown.html").write_text(html.replace('__PAPER__', script), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hosted', type=Path, help='Also write an index.html with relative project links.')
    render(hosted=parser.parse_args().hosted)
