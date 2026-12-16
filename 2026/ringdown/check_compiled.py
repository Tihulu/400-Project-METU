"""Audit the compiled-search release with the Python standard library only.

Run python check_compiled.py from the study directory. This checks counts,
checkpoints, budgets and final Kerr distances. The independent update replay
and the circuit/noise checks in tests/test_gate_search.py need the full environment.
"""
from collections import defaultdict
import csv
from itertools import groupby, product
import lzma
from math import isclose
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'gate_runs'
READOUTS = ('ancilla','vote')
MODES = (220,221)
DEP = (0.,.001,.005)
FLIP = (0.,.01)
S = 9216
BUDGET = 170*S
COORDS = ('u','v','a','b','c','p','q','r')

def require(ok, label):
    if not ok: raise ValueError(f'Inconsistent record: {label}')

def rows(path):
    with path.open(encoding='utf-8',newline='') as f: yield from csv.DictReader(f)

def cell(r):
    return r['readout'], int(r['mode']), float(r['dep']), float(r['flip'])

def trial(r):
    return (*cell(r),int(r['seed']))

def frequency(r):
    return complex(float(r['u']),-float(r['v']))

def audit():
    refs={int(r['mode']):frequency(r) for r in rows(ROOT/'experiments/references.csv')}
    require(set(refs)=={220,221,222},'reference set')
    runs=list(rows(DATA/'runs.csv'))
    history=list(rows(DATA/'history.csv'))
    terminal={trial(r):r for r in runs}
    states={(trial(r), int(r['step'])): r for r in history}
    require(len(runs)==len(terminal)==480 and len(history)==len(states)==5280,'run and checkpoint counts')
    expected=set(product(READOUTS,MODES,DEP,FLIP,range(501,521)))
    streams=set()
    errors=defaultdict(list)
    successes=defaultdict(int)
    spent=0
    for name in READOUTS:
        with lzma.open(DATA/f'counts-{name}.csv.xz','rt',encoding='utf-8',newline='') as f:
            for key,records in groupby(csv.DictReader(f),trial):
                require(key in expected and key[0]==name,key)
                expected.remove(key)
                group,mode=key[:-1], key[1]
                raw=list(records)
                require(len(raw)==170,key)
                for j,q in enumerate(raw):
                    step,idx=divmod(j,17)
                    monitor=idx==16
                    require(int(q['step'])==step+1 and int(q['query'])==j+1,key)
                    require(q['role']==('monitor' if monitor else 'probe'),(key,j))
                    js=int(q['job_seed'])
                    require(js%256==0 and int(q['job_index'])==idx%16,(key,j))
                    if idx in (0,16):
                        require(js not in streams,(key,j))
                        streams.add(js)
                    else:require(js==int(raw[17*step]['job_seed']),(key,j))
                    k=int(q['k'])
                    require(0<=k<=S and k+int(q['one'])==int(q['eval_shots'])==S,(key,j))
                    if name=='vote':
                        bins=[int(q[f'v{i:03b}']) for i in range(8)]
                        require(min(bins)>=0 and sum(bins)==S and sum(bins[i] for i in (0,1,2,4))==k,(key,j))
                    require(float(q['cost'])==4*k/S,(key,j))
                    spent+=S
                    if monitor:
                        y=states[key,step+1]
                        require(all(y[c]==q[c] for c in (*COORDS,'k','cost')) and int(y['shots'])==(j+1)*S,(key,step))
                t=terminal[key]
                require(all(t[c]==raw[-1][c] for c in COORDS) and int(t['shots'])==BUDGET,key)
                z=frequency(t)
                closest=min(refs,key=lambda m:abs(refs[m]-z))
                err=abs(z-refs[mode])/abs(refs[mode])
                hit=int(closest==mode and err<=.01)
                require(int(t['nearest'])==closest and int(t['success'])==hit,key)
                require(isclose(float(t['rel_error']),err,abs_tol=1e-10),key)
                errors[group].append(err)
                successes[group]+=hit
    require(not expected and spent==752025600 and len(streams)==9600,'totals')
    groups=set(product(READOUTS,MODES,DEP,FLIP))
    print('mode   readout   CX mix   flip   hits   median error')
    for s in rows(DATA/'summary.csv'):
        g=cell(s)
        a,m,d,e=g
        groups.remove(g)
        med=median(errors[g])
        require(int(s['n'])==20 and int(s['wins'])==successes[g] and int(s['total_shots'])==20*BUDGET,g)
        require(isclose(float(s['median_rel_error']),med,abs_tol=1e-10),g)
        print(f'{m}    {a:<7}    {d:.3f}    {e:.0%}    {successes[g]:2}/20    {med:.3%}')
    require(not groups,'summary coverage')
    print(f'Checked {len(runs)} endpoints, {spent//S:,} circuit records and {spent:,} simulated shots.')

if __name__=='__main__':audit()
