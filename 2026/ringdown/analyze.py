"""Blind scoring and aggregation. No output of this module is used by optimize.py."""
import argparse, csv, gzip, time
from pathlib import Path
from math import sqrt
from collections import defaultdict
from statistics import NormalDist
import numpy as np
from qiskit import transpile
from ringdown import SPIN, BASES, classical, physical, variational, measurement_circuits
from optimize import (ROOT, START, SEEDS, BUDGETS, ANGLES, init, matrix,
                      ancilla_circuit, configurations, save)

OUT=ROOT/"experiments"
META=["method","mode","budget","seed","noise"]
def ref_modes():
    return {n:classical(SPIN,n-220) for n in (220,221,222)}
def benchmark():
    OUT.mkdir(exist_ok=True,parents=True)
    records=[];history=[]; resources=[];refs=[]
    for mode in [220,221,222]:
        t=time.perf_counter()
        z=classical(SPIN,mode-220)
        elapsed=time.perf_counter()-t
        f,g,tau=physical(z)
        refs.append(dict(mode=mode,u=z.real,v=-z.imag,f=f,gamma=g,tau=tau,seconds=elapsed))
    save(OUT/'references.csv',refs)
    for mode,guess in START.items():
        x=init(mode)
        ref=classical(SPIN,mode-220)
        f0,g0,t0=physical(ref)
        t=time.perf_counter()
        z,angles,loss,res,path=variational(SPIN,guess)
        elapsed=time.perf_counter()-t
        f,g,tau=physical(z)
        records.append(dict(mode=mode,u=z.real,v=-z.imag,f=f,gamma=g,tau=tau,
            abs_error=abs(z-ref),nit=res.nit,nfev=res.nfev,status=res.status,seconds=elapsed,
            **dict(zip(ANGLES,angles)),u_ref=ref.real,v_ref=-ref.imag,f_ref=f0,
            gamma_ref=g0,tau_ref=t0,loss=loss))
        for i,y in enumerate(path):
            h=y[0]-1j*y[1];ff,gg,tt=physical(h)
            history.append(dict(mode=mode,step=i,u=y[0],v=y[1],
              **dict(zip(ANGLES,y[2:])),f=ff,gamma=gg,tau=tt,abs_error=abs(h-ref),rel_error=abs(h-ref)/abs(ref)))
        for b,qc in [('Z',ancilla_circuit(matrix(x),x[2:]))]+list(zip(BASES,measurement_circuits(x[2:]))):
            tq=transpile(qc,basis_gates=["rz","sx","x","cx"],optimization_level=1,seed_transpiler=19)
            resources.append(dict(mode=mode,readout='ancilla' if b=='Z' else 'pauli',basis=b,
                qubits=qc.num_qubits,depth=tq.depth(),cx=tq.count_ops().get("cx",0)))
    save(OUT/'resources.csv',resources)
    save(OUT/'baseline.csv',records)
    save(OUT/'baseline_history.csv',history)
def score(row,refs):
    z=complex(float(row['u']),-float(row['v']))
    f,g,t=physical(z)
    mode=int(row['mode'])
    ref=refs[mode];f0,g0,t0=physical(ref)
    nearest=min(refs,key=lambda k:abs(refs[k]-z))
    rel=abs(z-ref)/abs(ref)
    return dict(f=f,gamma=g,tau=t,abs_error=abs(z-ref),f_error=abs(f-f0),
        tau_error=abs(t-t0),gamma_error=abs(g-g0),rel_error=rel,nearest=nearest,
        wrong=int(nearest!=mode),success=int(nearest==mode and rel<=.01))
def wilson(k,n):
    z=NormalDist().inv_cdf(.975);p=k/n
    h=z*sqrt(p*(1-p)/n+z*z/(4*n*n));a=p+z*z/(2*n);d=1+z*z/n
    return max(0,(a-h)/d),min(1,(a+h)/d)
def summarize(rows,step=False):
    by=defaultdict(list)
    for r in rows:
        key=[r[k] for k in ('method','mode','budget','noise')]
        if step:key.append(int(r['step']))
        by[tuple(key)].append(r)
    result=[]
    for key,rs in by.items():
        m,n,b,e=key[:4]
        def q(k,p=.5):return float(np.quantile([float(r[k]) for r in rs],p))
        wins=sum(int(r['success']) for r in rs)
        lo,hi=wilson(wins,len(rs))
        meta=dict(method=m,mode=n,budget=b,noise=e)
        if step:meta.update(step=key[4],median_shots=q('shots'))
        result.append(dict(**meta,n=len(rs),wins=wins,success_rate=wins/len(rs),ci_low=lo,
            ci_high=hi,wrong=sum(int(r['wrong']) for r in rs),
            **{'median_'+k:q(k) for k in ('f_error','tau_error','abs_error','rel_error','f','tau','gamma','seconds')},
            q25_rel_error=q('rel_error',.25),q75_rel_error=q('rel_error',.75),
            total_shots=sum(int(r['shots']) for r in rs),
            **{f'q{p}_{k}':q(k,p/100) for p in (25,75) for k in ('f','tau','gamma')},
            frac_2pct=sum(float(r['rel_error'])<=.02 and not int(r['wrong']) for r in rs)/len(rs)))
    return result
def analyze(folder):
    refs=ref_modes();raw=[];history=[];runs=[]
    for m,n,b,s,e in configurations():
        name='_'.join(map(str,[m,n,b,s,e]))
        with open(folder/(name+'.csv')) as f:
            h=list(csv.DictReader(f))
        with gzip.open(folder/(name+'.csv.gz'),'rt') as f:
            rows=list(csv.DictReader(f))
        assert len(rows)==170 and len(h)==11 and sum(int(row['eval_shots']) for row in rows)==b
        assert int(h[-1]['shots'])==b
        for r in h:
            r.update(score(r,refs))
        raw.extend(rows);history.extend(h)
        r=h[-1].copy()
        for k in ('cost','k','eval_shots'):r['final_'+k.replace('eval_','')]=r.pop(k)
        r.update(queries=len(rows),circuits=len(rows)*(9 if m=='pauli' else 1))
        runs.append(r)
    save(OUT/'counts.csv.gz',raw);save(OUT/'history.csv',history);save(OUT/'runs.csv',runs)
    summary=summarize(runs)
    save(OUT/'summary.csv',summary)
    save(OUT/'convergence.csv',summarize(history,True))
    print(len(runs),'runs',len(raw),'queries',sum(int(r["shots"]) for r in runs),'shots')
    for d in summary:
        print(d['method'],d['mode'],d['budget'],d['noise'],d['wins'],d['wrong'],round(100*d['median_rel_error'],3))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--baseline-only',action='store_true')
    parser.add_argument('--scores-only',action='store_true')
    parser.add_argument('--directory',type=Path,default=ROOT/'replicates')
    opt=parser.parse_args()
    if not opt.scores_only:benchmark()
    if not opt.baseline_only:analyze(opt.directory)
