# SPDX-License-Identifier: AGPL-3.0-only
"""Statistics and shot planning for VQE Lab 16b. Python standard library only.

Run python lab/budget.py --out web/lab/benchmarks.js from the repository root.
This reads published results. It neither fits a circuit nor submits a hardware job.
"""
import argparse
import csv
import json
import math
from decimal import Decimal, localcontext
from functools import lru_cache
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]


def rows(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as fp:
        return list(csv.DictReader(fp))


@lru_cache(maxsize=256)
def _thresholds(w, probability, relative_rms):
    # Rounding a float before ceil can lose a shot in the rare tail. Use the
    # closed-form moments of the eight-level geometric law for both thresholds.
    with localcontext() as ctx:
        ctx.prec = 50
        pi = Decimal("3.1415926535897932384626433832795028841971693993751")
        q = (-8 * pi * Decimal(str(w))).exp()
        tail = q**8
        log_p0 = (1-q).ln() - (1-tail).ln()
        mean = q/(1-q) - 8*tail/(1-tail)
        var = q/(1-q)**2 - 64*tail/(1-tail)**2
        n = (1-Decimal(str(probability))).ln()/log_p0
        m = var/(Decimal(str(relative_rms))*mean)**2
        return max(1, math.ceil(n)), math.ceil(m)


def plan(w=.228, probability=.95, shots=1024, mass=10., relative_rms=.10):
    """Fixed ideal eight-level state. The precision target is one relative RMSE."""
    if not (.01 <= w <= 1 and 0 < probability < 1 and 0 < relative_rms <= 1
            and isinstance(shots, int) and shots > 0 and math.isfinite(mass) and mass > 0):
        raise ValueError("Check w, mass, probability, integer shots and relative RMS target")
    q = math.exp(-8 * math.pi * w)
    log_p0 = math.log1p(-q) - math.log1p(-(q**8))
    weights = [q**k for k in range(8)]
    mean = sum(k*p for k, p in enumerate(weights))/sum(weights)
    var = sum((k-mean)**2*p for k, p in enumerate(weights))/sum(weights)
    minimum, precision = _thresholds(w, probability, relative_rms)
    return dict(mean=mean, variance=var, chance=-math.expm1(shots*log_p0),
                minimum=minimum, precision=precision,
                empty=math.exp(shots*log_p0),
                frequency=w*299792458**3/(2*math.pi*1.3271244e20*mass))


def rms(values):
    return math.sqrt(sum(x*x for x in values)/len(values))


def poster():
    records = rows('further/optimizers.csv')
    data = {}
    for mode in ('ideal', 'sampled'):
        sample = [r for r in records if r['mode'] == mode]
        assert len(sample) == 60
        methods = sorted({r['method'] for r in sample})
        groups = []
        for method in methods:
            g = [r for r in sample if r['method'] == method]
            assert len(g) == 10 and all(int(r['budget']) == 768 for r in g)
            assert all(abs(float(r['exact_energy'])-float(r['exact_gap'])-math.pi/16) < 1e-12 for r in g)
            gaps = [float(r['exact_gap']) for r in g]
            groups.append(dict(name=method, gap=median(gaps), all=gaps, seeds=[int(r['seed']) for r in g],
                               calls=median(int(r['calls']) for r in g),
                               budget=median(int(r['train_shots']) for r in g)))
        assert len(groups) == 6 and all(g['seeds'] == groups[0]['seeds'] for g in groups)
        data[mode] = sorted(groups, key=lambda g: g['gap'])
    return data


def shells():
    data = {}
    counts = {m: [] for m in ['roto','slsqp','cobyla']}
    for q in range(3, 9):
        records = rows(f'lab/data/shell{q}.csv')
        assert len(records) == 1600
        for x in sorted({float(r['x']) for r in records}):
            group = [r for r in records if float(r['x']) == x]
            assert len(group) == 40
            # The eight copies of each ideal fit are repeated measurements.
            # Count an optimization only once for this box and resolution.
            single = {r['method']:r for r in group if int(r['repeat']) == 0}
            for m, seq in counts.items():
                r = single[m]
                assert abs(float(r['fit'])-float(r['projected'])) < 1e-14
                seq.append(int(r['calls']))
            ref = float(single['roto']['exact'])
            fine = float(single['roto']['refined'])
            hybrid = [float(r['hybrid'])-ref for r in group if r['method'] == 'aer']
            assert len(hybrid) == 8
            data.setdefault(f'{x:.1f}', []).append(dict(
                q=q, grid=abs(ref-fine), two=abs(float(single['two']['fit'])-ref),
                four=abs(float(single['roto']['fit'])-ref), aer=rms(hybrid), exact=ref, fine=fine))
    assert len(data) == 40 and all(len(g) == 240 for g in counts.values())
    return data, {m:[min(g),median(g),max(g)] for m,g in counts.items()}


def checked_readout(r, prefix, key):
    counts = [int(r[prefix+str(j)]) for j in range(8)]
    shots = int(r['shots'])
    assert min(counts) >= 0 and sum(counts) == shots
    value = sum(k*n for k,n in enumerate(counts))/shots
    assert value == float(r[key])
    return value


def collect():
    shell, calls = shells()
    thermal = [{k:(v if k == 'method' else float(v)) for k,v in row.items()}
               for row in rows('further/thermal_optimizers.csv')]
    assert len(thermal) == 45 and sum(r['repeats'] for r in thermal if r['budget']) == 2560
    peak = rows('further/peak_vqe.csv')
    fixed = rows('lab/data/modes_counts.csv')
    assert len(peak) == 96 and len(fixed) == 384
    result = dict(poster=poster(), shell=shell, calls=calls, thermal=thermal, peak=[], fixed=[])
    for s in (256, 1024, 4096, 16384):
        g = [r for r in peak if int(r['shots']) == s]
        assert len(g) == 24
        target = float(g[0]['bose'])
        p = dict(S=s, bose=target)
        for key,prefix in [('vqe','c'),('direct','d')]:
            values = [checked_readout(r, prefix, key) for r in g]
            errors = [abs(v-target) for v in values]
            p[key] = dict(all=values, mean=sum(values)/len(g), rmse=rms(errors), mad=median(errors))
        result['peak'].append(p)
        for w in (.12,.228,.60):
            group = [r for r in fixed if int(r['shots']) == s and float(r['w']) == w]
            assert len(group) == 32 and all(abs(float(r['vqe'])-plan(w)['mean']) < 1e-12 for r in group)
            values = [checked_readout(r, 'c','aer') for r in group]
            result['fixed'].append(dict(w=w, S=s, bose=float(group[0]['bose']), vqe=float(group[0]['vqe']),
                                        zero=values.count(0), mean=sum(values)/32, all=values))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    opt = parser.parse_args()
    payload = json.dumps(collect(), ensure_ascii=False, allow_nan=False, separators=(',',':'))
    opt.out.write_text('// SPDX-License-Identifier: AGPL-3.0-only\nwindow.PHYS400Budget='+payload+';\n',
                       encoding='utf-8')
