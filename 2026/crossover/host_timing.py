"""Measure the existing host update loop with every circuit replaced by a count lookup."""
import numpy as np
from classical import direct
from kernel import START,DATA,save
from search import QS, trajectory
from score import read
import csv,gzip
from time import perf_counter_ns

def replay_table():
    trials={}
    with gzip.open(DATA/'counts.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            if r['policy']!='fixed' or int(r['seed'])!=1001:continue
            k=int(r['mode']),int(r['q'])
            a=trials.setdefault(k,[])
            a.append(np.fromstring(r['k_probes'],dtype=np.int64,sep=' '))
            a.append(np.array([int(r['k_monitor'])],dtype=np.int64))
    return trials

def host(m,q,arrays):
    # No backend, no calculation of probabilities and no hardware/queue cost.
    i=iter(arrays)
    history,_,_=trajectory(m,q,'fixed',1001,lambda *unused:next(i))
    assert next(i,None) is None
    return complex(history[-1]['u'],-history[-1]['v'])

def measure():
    trials=replay_table()
    ends={(int(r['mode']),int(r['q'])):complex(float(r['u']),-float(r['v']))
          for r in read('endpoints') if r['policy']=='fixed' and int(r['seed'])==1001}
    cases=[(m,q) for m in START for q in QS]
    for m,q in cases:
        direct(m,192)
        assert abs(host(m,q,trials[m,q])-ends[m,q])<1e-10
    rows=[]
    rng=np.random.default_rng(20261216)
    for rep in range(1,22):
        for j in rng.permutation(len(cases)):
            m,q=cases[j]
            items=[('host',host,(m,q,trials[m,q])),('cf',direct,(m,192))]
            ms={}
            for name,fn,args in items[::(-1 if rep%2 else 1)]:
                t=perf_counter_ns()
                fn(*args)
                ms[name]=(perf_counter_ns()-t)/1.e6
            rows.append(dict(mode=m,q=q,d=2**q,rep=rep,**ms,ratio=ms['host']/ms['cf']))
    save(DATA/'host_timings.csv',rows)
    summary=[]
    for m,q in cases:
        a=[r for r in rows if r['mode']==m and r['q']==q]
        summary.append(dict(mode=m,q=q,d=2**q,repeats=len(a),**{f'{k}_{label}':np.quantile([r[k] for r in a],p)
            for k in ('host','cf','ratio') for label,p in [('q25',.25),('median',.5),('q75',.75)]}))
        print(m,q,*[round(summary[-1][k+'_median'],3) for k in ('host','cf','ratio')])
    save(DATA/'host.csv',summary)
if __name__=='__main__':measure()
