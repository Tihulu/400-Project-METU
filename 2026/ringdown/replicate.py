"""Fresh high-budget replication and controls. Only observed counts enter updates.
Use python replicate.py --workers 7, followed by python score_replication.py.
"""
from optimize import (ROOT, START, ANGLES, init, simulator, queries, paired,
                      matrix, ancilla_circuit, move, limit, chart, save)
from qiskit import QuantumCircuit
import argparse, time
from pathlib import Path
import numpy as np

ARMS=('ancilla','pauli','identity','flip','vote')
SEEDS=range(301,349)
Q=9216
BUDGET=170*Q
def settings():
    for s in SEEDS:
        for mode in START:
            for arm in ARMS:
                yield arm,mode,s

def seed_for(arm,mode,seed,job):
    # Reserve 256 consecutive seeds per job. Above the first campaign's seed range.
    index=((seed-301)*2+(mode-220))*len(ARMS)+ARMS.index(arm)
    return 2_060_000_000 + 256*(index*20+job)

def vote_circuit(x):
    base=ancilla_circuit(matrix(x),x[2:]).remove_final_measurements(inplace=False)
    qc=QuantumCircuit(5,3)
    qc.compose(base,[0,1,2],inplace=True)
    qc.cx(2,3)
    qc.cx(2,4)
    qc.measure([2,3,4],[0,1,2])
    return qc

def vote_query(backend,xs,S,job_seed):
    result=backend.run([vote_circuit(x) for x in xs],shots=S,seed_simulator=job_seed).result()
    data=result.get_counts()
    if isinstance(data,dict):data=[data]
    rows=[]
    for d in data:
        assert sum(d.values())==S
        k=sum(c for bits,c in d.items() if bits.count('0')>=2)
        rows.append(dict(cost=4*k/S,k=k,one=S-k,**{'v'+format(i,'03b'):d.get(format(i,'03b'),0) for i in range(8)}))
    return rows

def identity(x,i):
    # Same 8 paired directions, perturbation and update caps as optimize.paired,
    # except the inverse triangular factor is replaced by the identity.
    frame=chart(x)
    h=np.minimum(.033*.94**i,np.array([.08]*6+[.012]*2))
    probes=[move(x,frame,sign*d) for d in np.diag(h) for sign in (1,-1)]
    def step(costs):
        diff=np.array(costs)[::2]-np.array(costs)[1::2]
        return move(x,frame,limit(-.53/(1+.38*i)*diff/(4*h),.095/(1+.25*i),.014/(1+.29*i)))
    return probes,step

def run(arm,mode,seed,oracle=None):
    if arm not in ARMS or mode not in START or seed not in SEEDS:raise ValueError('unknown setting')
    start=time.perf_counter()
    noise=.01 if arm in ('flip','vote') else 0
    backend=simulator(noise)
    x=init(mode)
    meta=dict(arm=arm,mode=mode,seed=seed,noise=noise)
    def state(x):return dict(u=x[0],v=x[1],**dict(zip(ANGLES,x[2:])))
    history=[dict(**meta,step=0,shots=0,**state(x),k='',cost='')]
    raw=[]
    def measure(xs,j):
        js=seed_for(arm,mode,seed,j)
        if oracle is not None:rs=oracle(arm,xs,Q,js)
        elif arm=='vote':rs=vote_query(backend,xs,Q,js)
        else:rs=queries(backend,arm,xs,Q,js)
        for k,(y,r) in enumerate(zip(xs,rs,strict=True)):
            raw.append(dict(**meta,step=j//2+1,query=len(raw)+1,job_seed=js,job_index=k,
                  eval_shots=Q,role='monitor' if j%2 else 'probe',**state(y),**r))
        return [r['cost'] for r in rs]
    for i in range(10):
        xs,update=(identity if arm=='identity' else paired)(x,i)
        x=update(measure(xs,2*i))
        cost=measure([x],2*i+1)[0]
        history.append(dict(**meta,step=i+1,shots=len(raw)*Q,**state(x),k=raw[-1]['k'],cost=cost))
    assert len(raw)==170
    return history,raw,time.perf_counter()-start

def stem(key):return '_'.join(map(str,key))
def worker(job):
    key,folder=job
    h,r,t=run(*key)
    for row in h:row['seconds']=t
    save(folder/(stem(key)+'.csv.gz'),r)
    save(folder/(stem(key)+'.csv'),h)
    return stem(key),round(t,3)

if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=7)
    parser.add_argument('--directory',type=Path,default=ROOT/'replication_jobs')
    args=parser.parse_args()
    args.directory.mkdir(exist_ok=True,parents=True)
    for n in START:init(n)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for label,elapsed in pool.map(worker,[(c,args.directory) for c in settings()]):
            print(label,elapsed,flush=True)
