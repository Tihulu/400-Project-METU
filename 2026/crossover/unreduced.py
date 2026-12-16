"""Exploratory finite-matrix control. Set N=d-1 in every call, so no exterior rows remain."""
import csv
import gzip
from statistics import median
from kernel import DATA, START, save
from search import QS, trajectory, size, MONITOR
from score import read, wilson

SEEDS=range(3001,3049)

def run():
    steps=[]
    for mode in START:
        for q in QS:
            d=2**q
            for seed in SEEDS:
                history,counts,elapsed=trajectory(mode,q,'fixed',seed,N=d-1)
                for row,raw in zip(history[1:],counts,strict=True):
                    steps.append(dict(mode=mode,q=q,d=d,N=d-1,seed=seed,step=row['step'],u=row['u'],v=row['v'],
                        per_probe=size(d,'fixed'),monitor_shots=MONITOR,k_monitor=raw[-1],k_probes=' '.join(map(str,raw[:-1])),
                        shots=row['shots'],run_ms=elapsed))
            print(mode,d,len(steps)//10,flush=True)
    with gzip.open(DATA/'unreduced_counts.csv.gz','wt',encoding='utf-8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=steps[0].keys())
        out.writeheader()
        out.writerows(steps)
    return steps

def score(steps):
    refs={int(r['mode']):complex(float(r['z_real']),float(r['z_imag'])) for r in read('roots')}
    roots={(int(r['mode']),int(r['rows'])):complex(float(r['z_real']),float(r['z_imag'])) for r in read('classical')}
    rows=[]
    for r in steps:
        if r['step']!=10:continue
        z=complex(r['u'],-r['v'])
        m=r['mode']
        ref=refs[m]
        fin=roots[m,r['d']]
        near=min(refs,key=lambda k:abs(refs[k]-z))
        e=abs(z-ref)/abs(ref)
        ef=abs(z-fin)/abs(fin)
        rows.append(dict(mode=m,q=r['q'],d=r['d'],N=r['N'],seed=r['seed'],u=r['u'],v=r['v'],nearest=near,
                    rel_error=e,vs_finite=ef,finite_hit=int(ef<=.01),hit=int(e<=.01 and near==m),shots=r['shots'],run_ms=r['run_ms']))
    save(DATA/'unreduced_runs.csv',rows)
    summary=[]
    for m in START:
        for q in QS:
            d=2**q
            sel=[r for r in rows if r['mode']==m and r['d']==d]
            k=sum(r['hit'] for r in sel)
            n=len(sel)
            assert n==len(SEEDS)
            lo,hi=wilson(k,n)
            summary.append(dict(mode=m,q=q,d=d,N=d-1,n=n,hits=k,lo=lo,hi=hi,finite_hits=sum(r['finite_hit'] for r in sel),
                truncation_error=abs(roots[m,d]-refs[m])/abs(refs[m]),median_rel_error=median(r['rel_error'] for r in sel),
                median_vs_finite=median(r['vs_finite'] for r in sel),wrong=sum(r['nearest']!=m for r in sel),
                shots=sel[0]['shots'],median_ms=median(r['run_ms'] for r in sel)))
    save(DATA/'unreduced.csv',summary)
    for r in summary:print(*(r[k] for k in ('mode','d','hits','finite_hits','median_rel_error','wrong')))

if __name__=='__main__':score(run())
