"""Reconstruct the probe and monitor parameters of every allocation run.

The complete release also contains the original coordinates. The portable web
edition can regenerate this optional cache from full-precision checkpoint states.
"""
import argparse
import csv
from itertools import groupby
from pathlib import Path
import numpy as np
from adaptive_search import KEY, ANGLES, ROOT, paired
from score_allocation import COORDS, digest, write_xz

def records(name,folder):
    with (ROOT/folder/(name+'.csv')).open() as f:
        yield from csv.DictReader(f)

def ident(r):
    return tuple(r[k] for k in KEY)

def reconstruct(folder='allocation'):
    runs=list(records('runs',folder))
    for run,(key,group) in zip(runs,groupby(records('history',folder),ident),strict=True):
        history=list(group)
        if key!=ident(run) or [int(r['step']) for r in history]!=list(range(11)):
            raise ValueError(f'Inconsistent run {key}')
        coords=[]
        for i in range(10):
            x=np.array([float(history[i][k]) for k in COORDS])
            probes,_=paired(x,i)
            coords.extend(dict(zip(COORDS,y)) for y in probes)
            coords.append({k:history[i+1][k] for k in COORDS})
        yield run,coords

def export(destination,strict,folder='allocation'):
    dest=Path(destination)
    if dest.exists():raise FileExistsError(f'Use a new path. Found {dest}')
    rows=[]
    different=[]
    for run,coords in reconstruct(folder):
        if digest(coords)!=run['params_sha256']:different.append(ident(run))
        rows.extend(coords)
    assert len(rows)==(54400 if folder=="allocation" else 6800)
    if different:
        print(len(different),'traces differ at binary precision. Inspect the pinned environment and run the numerical tests.')
        if strict:raise ArithmeticError(different[0])
    write_xz(dest,rows)
    print(f'{len(rows)} rows saved. {len(different)} of {len(rows)//170} parameter checksums differ.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('destination',type=Path)
    p.add_argument('--strict',action='store_true',help='Require bitwise equality of the float64 values')
    p.add_argument('--folder',choices=('allocation','geometry'),default='allocation')
    opts=p.parse_args()
    export(opts.destination,opts.strict,opts.folder)
