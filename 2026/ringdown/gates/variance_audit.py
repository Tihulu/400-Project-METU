"""Offline estimate of local proposal variance along the recorded adaptive paths.

No new shots, oracle calls, scoring references or optimizer steps. Run this
module after score_allocation.py to rebuild the eight comparisons.
"""
from collections import defaultdict
from pathlib import Path
import csv
import lzma
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from adaptive_search import (ANGLES, DEP, ENCODINGS, FLIP, MINIMUM, Q, ROOT, SEEDS,
                             START, chart, metric, save)
import numpy as np

UNIFORM = np.full(8,Q,dtype=int)
NBOOT = 10_000
SEED = 20261216


def key(r):
    return r['encoding'],int(r['mode']),float(r['dep']),float(r['flip']),int(r['seed'])


def series():
    """Load only pre-step states and probe histograms of the adaptive trajectories."""
    states=defaultdict(dict)
    counts=defaultdict(dict)
    with (ROOT/'allocation/history.csv').open() as f:
        for r in csv.DictReader(f):
            i=int(r['step'])
            if r['allocation']=='adaptive' and 1<=i<=9:
                k=key(r)
                assert i not in states[k]
                states[k][i]=np.array([float(r[c]) for c in ('u','v',*ANGLES)])
    with lzma.open(ROOT/'allocation/counts.csv.xz','rt') as f:
        for r in csv.DictReader(f):
            if r['allocation']!='adaptive' or r['role']!='probe' or int(r['step'])==1:
                continue
            k=key(r)
            j=int(r['query'])-1
            assert j//17+1==int(r['step']) and 0<=j%17<16 and j not in counts[k]
            zero=sum(int(r['v'+s]) for s in ('000','001','010','100'))
            assert zero==int(r['k'])
            counts[k][j]=zero,int(r['eval_shots'])
    assert set(counts)==set(states)
    for k in sorted(states):
        assert len(states[k])==9 and len(counts[k])==144
        yield k,states[k],counts[k]


def geometry(x,i):
    """a_j is the squared norm of column j of D_i L_i diag(1/h_i)."""
    L=metric(x,chart(x))
    h=np.minimum(.033*.94**i,
          np.minimum(.08/np.maximum(np.linalg.norm(L[:6],axis=0),1e-12),
                     .012/np.maximum(np.linalg.norm(L[6:],axis=0),1e-12)))
    caps=np.array([.095/(1+.25*i)]*6+[.014/(1+.29*i)]*2)
    norms=np.linalg.norm(L/caps[:,None],axis=0)/h
    free=8*(Q-MINIMUM)
    exact=free*norms/norms.sum()
    units=np.floor(exact).astype(int)
    units[np.argsort(units-exact,kind='stable')[:free-units.sum()]]+=1
    return norms**2,units+MINIMUM


def assess(x,i,hist):
    """One local comparison. i=1 means the second step, starting at history row 1."""
    assert 1<=i<=9
    k,n=np.asarray(hist,dtype=float).T
    assert k.size==16 and (n>1).all() and (k>=0).all() and (k<=n).all()
    S=n[::2]
    assert np.array_equal(S,n[1::2]) and S.sum()==8*Q and S.min()>=MINIMUM
    a,G=geometry(x,i)
    # Each current batch estimates p*(1-p), even when n differs by direction.
    v=(k*(n-k)/(n*(n-1))).reshape(8,2).sum(axis=1)
    weights=(.53/(1+.38*i))**2*a*v
    traces=[float(np.sum(weights/allocation)) for allocation in (S,G,UNIFORM)]
    tv=[float(np.abs(S-other).sum()/(16*Q)) for other in (G,UNIFORM)]
    return np.array([*traces,*tv])


def run_stats(states,counts):
    return np.sum([assess(states[i],i,[counts[17*i+j] for j in range(16)])
                   for i in range(1,10)],axis=0)


def summary(cell,rs):
    """Use one resampled run index across the three estimates on the same path."""
    enc,mode,dep,flip=cell
    X=np.asarray(rs,dtype=float)
    n=len(X)
    assert X.shape==(n,5)
    total=X.sum(axis=0)
    # Independent random streams across cells and a shared path sample within each.
    rng=np.random.default_rng([SEED,ENCODINGS.index(enc),mode,DEP.index(dep)])
    boot=X[rng.integers(0,n,(NBOOT,n)),:3].sum(axis=1)
    assert (boot>0).all()
    d=dict(encoding=enc,mode=mode,dep=dep,flip=flip,n_runs=n,n_steps=9*n,
           sum_adaptive=total[0],sum_geometry=total[1],sum_uniform=total[2])
    for label,a,b in [('adaptive_vs_geometry',0,1),('adaptive_vs_uniform',0,2),
                      ('geometry_vs_uniform',1,2)]:
        d[label]=total[a]/total[b]
        d[label+'_low'],d[label+'_high']=np.quantile(boot[:,a]/boot[:,b],[.025,.975])
    d.update(mean_tv=total[3]/(9*n),mean_tv_uniform=total[4]/(9*n))
    return d


def audit():
    runs=defaultdict(dict)
    for k,states,counts in series():
        runs[k[:-1]][k[-1]]=run_stats(states,counts)
    rows=[]
    for enc in ENCODINGS:
        for mode in START:
            for dep in DEP:
                cell=enc,mode,dep,FLIP
                assert set(runs[cell])==set(SEEDS)
                rows.append(summary(cell,[runs[cell][s] for s in SEEDS]))
    assert len(rows)==len(runs)==8
    return rows


if __name__=='__main__':
    save(HERE/'variance_audit.csv',audit())
