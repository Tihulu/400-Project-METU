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


def replication():
    """Compact replay data from freshly scored tables, with three-bit monitor counts."""
    rep = {s: load('replication/' + s)
           for s in ('summary', 'contrasts', 'resources', 'classical')}
    rep['stress'] = load('gates/stress')
    rep['trace'] = {}
    votes = {}
    with gzip.open(ROOT / 'replication/counts-vote.csv.gz', 'rt', encoding='utf-8', newline='') as f:
        for r in csv.DictReader(f):
            if r['role'] != 'monitor':
                continue
            bins = [int(r[f'v{i:03b}']) for i in range(8)]
            assert sum(bins) == 9216
            assert bins[0]+bins[1]+bins[2]+bins[4] == int(r['k'])
            votes[int(r['mode']), int(r['seed']), int(r['step'])] = bins
    rep['fields'] = ['u', 'v', 'rel_error', 'nearest', 'k_or_pauli_cost', 'vote_counts']
    for r in sorted(load('replication/history'), key=lambda r: r['step']):
        arm, m, seed, t = r['arm'], r['mode'], r['seed'], r['step']
        seq = rep['trace'].setdefault(f'{m}-{arm}-{seed}', [])
        assert len(seq) == t
        row = [r[k] for k in ('u', 'v', 'rel_error', 'nearest')]
        row.append(r['cost'] if arm == 'pauli' else r['k'])
        if arm == 'vote' and t:
            row.append(votes[m, seed, t])
        seq.append(row)
    assert len(votes) == 960 and len(rep['trace']) == 480
    for s in rep['summary']:
        hits = 0
        for seed in range(301,349):
            seq = rep['trace'][f"{s['mode']}-{s['arm']}-{seed}"]
            assert len(seq) == 11
            hits += int(seq[-1][2] <= .01 and seq[-1][3] == s['mode'])
        assert hits == s['wins']
    return rep


def strain():
    data = {s: load('strain/' + s) for s in ('summary', 'controls', 'profile')}
    data['trace'] = {}
    for r in load('strain/trace'):
        data['trace'].setdefault(r['event'], []).append(
            [r['time_ms'], round(r['H1'], 6), round(r['L1'], 6)])
    assert all(len(seq) == 1024 for seq in data['trace'].values())
    data['fields'] = ['time_ms', 'H1', 'L1']
    data['notes'] = ('Derived GWOSC data · LIGO, Virgo and KAGRA · CC BY 4.0. '
                     '10.7935/1g4j-2028 and 10.7935/82H3-HH23. Approximate whitening, '
                     'bandpass and normalization to off-source RMS. Traces rounded to six decimals.')
    return data


def compiled_search():
    """Validate all 24 independent groups before embedding the recorded histories.

    Rebuilds need the scored CSVs, not the much larger compressed probe logs.
    The separate gates/probes.csv calculation is diagnostic and feeds no update.
    """
    gate = {s: load('gate_runs/' + s) for s in ('summary', 'contrasts')}
    gate['probes'] = load('gates/probes')
    gate['budget'] = load('gates/budget')
    assert len(gate['budget']) == 6
    assert sum(r['new_shots'] for r in gate['budget']) == 70260800
    for b in gate['budget']:
        assert b['n'] == 20 and b['flip'] == .01
        if b['new_shots']:
            assert b['dep'] == .001 and b['new_shots'] == 16*20*b['shots']
            ref = {r['dep']: r['snr'] for r in gate['probes']
                   if r['readout'] == 'vote' and r['mode'] == b['mode'] and r['flip'] == .01}
            assert round(9216*(ref[0]/ref[.001])**2) == b['shots']
    gate['fields'] = ['u', 'v', 'rel_error', 'nearest', 'k']
    gate['notes'] = ('Indices in each trace are iterations 0 through 10. The key is mode, '
                     'readout, CX mixing weight, bit-flip probability, and seed. '
                     'The u and v display coordinates are rounded to 10 decimals. '
                     'Errors and the nearest reference use full precision. Each fresh '
                     'monitor stores the decoded zero count k out of 9216 shots. '
                     'The probe diagnostics use separate exact calculations.')
    trace = {}
    def key(r, seed):
        return f"{r['mode']}-{r['readout']}-{r['dep']}-{r['flip']}-{seed}"
    for r in sorted(load('gate_runs/history'), key=lambda r: r['step']):
        seq = trace.setdefault(key(r, r['seed']), [])
        assert len(seq) == r['step'] and r['shots'] == 156672 * r['step']
        assert r['budget'] == 1566720
        if r['step']:
            assert 0 <= r['k'] <= 9216
            assert abs(4*r['k']/9216-r['cost']) < 1e-12
        else:
            assert r['k'] is None and r['cost'] is None
        seq.append([round(r['u'], 10), round(r['v'], 10),
                    r['rel_error'], r['nearest'], r['k']])
    assert len(trace) == 480 and len(gate['summary']) == len(gate['probes']) == 24
    assert len(gate['contrasts']) == 40
    assert len({key(r, 501) for r in gate['summary']}) == 24
    assert sum(s['total_shots'] for s in gate['summary']) == 752025600
    for s in gate['summary']:
        hits = 0
        for seed in range(501, 521):
            seq = trace[key(s, seed)]
            assert len(seq) == 11
            hits += int(seq[-1][2] <= .01 and seq[-1][3] == s['mode'])
        assert hits == s['wins'] and s['n'] == 20
    gate['trace'] = trace
    return gate


def allocation_search():
    """Compact, lossless shot schedules with checked histories for the crossed design."""
    study = {s: load('allocation/' + s) for s in ('summary', 'contrasts')}
    assert len(study['summary']) == 16 and len(study['contrasts']) == 20
    assert sum(r['total_shots'] for r in study['summary']) == 501350400
    study['checks'] = [{k: r[k] for k in ('mode', 'encoding', 'encoder_cx', 'cx', 'depth',
                                         'gram_error', 'literal_error', 'probability_error')}
                       for r in load('gates/compact_checks')
                       if r['readout'] == 'vote' and r['point'] == 'start']
    study['check_stress'] = [{k: r[k] for k in ('mode','encoding','dep','flip','z_9216')}
                             for r in load('gates/compact_stress')
                             if r['readout'] == 'vote' and r['flip'] == .01]
    assert len(study['checks']) == 6 and len(study['check_stress']) == 18

    def key(r, seed):
        return f"{r['mode']}-{r['encoding']}-{r['allocation']}-{r['dep']}-{seed}"

    study['fields'] = ['u', 'v', 'rel_error', 'nearest', 'k']
    study['notes'] = ('All five-qubit vote searches use a bit-flip probability of 0.01. '
                      'The key is mode, encoding, allocation, CX mixing and seed. '
                      'Trace indices 0 through 10 are recorded checkpoints, with u and v '
                      'rounded to 10 decimals and exact archived relative errors. '
                      'k counts decoded monitor zeros in 9216 shots. Schedule entries give '
                      'shots per sign for adaptive steps 2 through 10 in direction order. '
                      'The eighth equals 73728 minus the first seven. Adaptive step 1 and '
                      'all uniform steps have 9216 shots per sign in each direction.')
    trace = {}
    for r in sorted(load('allocation/history'), key=lambda r: r['step']):
        seq = trace.setdefault(key(r, r['seed']), [])
        assert r['flip'] == .01 and len(seq) == r['step']
        assert r['budget'] == 1566720 and r['shots'] == 156672*r['step']
        assert (r['step'] == 0 and r['k'] is None) or (
            0 <= r['k'] <= 9216 and abs(4*r['k']/9216-r['cost']) < 1e-12)
        seq.append([round(r['u'],10), round(r['v'],10), r['rel_error'], r['nearest'], r['k']])
    assert len(trace) == 320 and all(len(row) == 11 for row in trace.values())

    schedule = {}
    for r in load('allocation/schedule'):
        assert r['flip'] == .01 and r['shots'] >= 2304 and 1 <= r['step'] <= 10
        group = (key(r, r['seed']), r['step'])
        doses = schedule.setdefault(group, {})
        assert r['direction'] not in doses
        doses[r['direction']] = r['shots']
    assert len(schedule) == 3200
    packed = {}
    for r in study['summary']:
        wins = 0
        for seed in range(701, 721):
            trial = key(r, seed)
            endpoint = trace[trial][-1]
            wins += int(endpoint[2] <= .01 and endpoint[3] == r['mode'])
            for step in range(1,11):
                by_direction = schedule[trial,step]
                direction = sorted(by_direction)
                assert direction == list(range(1,9))
                full = [by_direction[j] for j in direction]
                assert sum(full) == 73728
                if r['allocation'] == 'uniform' or step == 1:
                    assert full == [9216]*8
                else:
                    packed.setdefault(trial,[]).append(full[:-1])
        assert r['n'] == 20 and r['wins'] == wins
    assert len(packed) == 160 and all(len(rows) == 9 for rows in packed.values())
    study['trace'] = trace
    study['schedule'] = packed
    return study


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
        'observations': 'Published marginals. See strain.profile separately for the exploratory GW250114 grid fit.'}
    assert all(r['positive'] == 0 for r in data['ancilla'] if not r['detune'])
    data['experiment'] = ensemble()
    data['replication'] = replication()
    data['strain'] = strain()
    data['gate_runs'] = compiled_search()
    data['allocation'] = allocation_search()
    data['geometry'] = {s: load('geometry/' + s) for s in ('summary', 'contrasts')}
    assert len(data['geometry']['summary']) == len(data['geometry']['contrasts']) == 2
    assert sum(r['total_shots'] for r in data['geometry']['summary']) == 62668800
    return data


def build():
    template = (ROOT / 'template.html').read_text(encoding='utf-8')
    for file in ('style.css', 'optimizer.html', 'circuits.html', 'radial.html', 'app.js',
                 'replication.html', 'strain.html', 'replica.js', 'compiled.html', 'noise.js',
                 'factorial.html', 'allocation.js'):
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
        html = html.replace('href="Kerr-Ringdown.zip"', 'href="https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/2026/ringdown/Kerr-Ringdown.zip"')
    (ROOT / "Ringdown.html").write_text(html.replace('__PAPER__', script), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hosted', type=Path, help='Also write an index.html with relative project links.')
    render(hosted=parser.parse_args().hosted)
