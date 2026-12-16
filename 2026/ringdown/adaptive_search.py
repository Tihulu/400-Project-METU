"""Fresh crossed comparison of two encoders and two shot policies.

The optimizer consumes observed histograms. Classical SVD is used to compile
the compact readout, never for a direction, an objective or a stopping test.
Use score_allocation.py only after all endpoint files have been produced.
"""
import argparse
import time
from pathlib import Path
from optimize import START, ANGLES, ROOT, init, chart, metric, paired, save
from gate_search import compiler, simulator, vote_circuit, Q, BUDGET, stem
from compact import compact_circuit
import numpy as np

ENCODINGS=('dense','compact')
POLICIES=('uniform','adaptive')
DEP=(0.,.001)
FLIP=.01
SEEDS=range(701,721)
KEY=('encoding','allocation','mode','dep','flip','seed')
MINIMUM=2304

def settings():
    for s in SEEDS:
        for m in START:
            for d in DEP:
                for a in ENCODINGS:
                    for b in POLICIES:
                        yield a,b,m,d,s

def seed_for(encoding,allocation,mode,dep,seed,i,batch):
    # Ten reserved batches per step: at most eight different sizes plus a monitor.
    if allocation=='geometry':
        # Exploratory compact-only control, separate from the 2 x 2 comparison.
        return 2_130_000_000 + 256*(100*((seed-801)*2+mode-220)+10*i+batch)
    index=(((seed-701)*2+mode-220)*2+DEP.index(dep))*4+2*ENCODINGS.index(encoding)+POLICIES.index(allocation)
    return 2_110_000_000 + 256*(100*index+10*i+batch)

def allocate(policy,x,i,previous):
    """Integer shots for each sign. Previous has 16 tuples (k, shots).

    A fixed floor plus a Neyman-style allocation of the remaining budget.
    Estimate contrast variance using lagged, smoothed measured proportions.
    """
    if policy=='uniform' or i==0:return [Q]*8
    if policy=='geometry':
        v=np.ones(8)
    else:
        if policy!='adaptive' or len(previous)!=16: raise ValueError('missing probe histories')
        p=np.array([(k+.5)/(s+1.) for k,s in previous])
        v=(p*(1-p)).reshape(8,2).sum(axis=1)
    L=metric(x,chart(x))
    h=np.minimum(.033*.94**i,
          np.minimum(.08/np.maximum(np.linalg.norm(L[:6],axis=0),1e-12),
                     .012/np.maximum(np.linalg.norm(L[6:],axis=0),1e-12)))
    caps=np.array([.095/(1+.25*i)]*6+[.014/(1+.29*i)]*2)
    w=np.linalg.norm(L/caps[:,None],axis=0)*np.sqrt(v)/h
    free=8*(Q-MINIMUM)
    target=free*w/w.sum()
    units=np.floor(target).astype(int)
    # Descending fractional part, then direction index.
    remainder=int(free-units.sum())
    units[np.argsort(units-target,kind='stable')[:remainder]]+=1
    answer=(MINIMUM+units).tolist()
    assert sum(answer)==8*Q and min(answer)>=MINIMUM
    return answer

def sample(backend,encoding,xs,shots,js):
    """Compile and request actual Aer counts for one equal-size sub-batch."""
    construct=vote_circuit if encoding=='dense' else compact_circuit
    cs=compiler().run([construct(y) for y in xs],num_processes=1)
    if not isinstance(cs,list):cs=[cs]
    result=backend.run(cs,shots=shots,seed_simulator=js).result()
    if not result.success:raise RuntimeError(result.status)
    data=result.get_counts()
    if isinstance(data,dict):data=[data]
    rows=[]
    for c,dist in zip(cs,data,strict=True):
        if sum(dist.values())!=shots:raise ArithmeticError('incomplete histogram')
        k=sum(n for b,n in dist.items() if b.count('0')>=2)
        rows.append(dict(depth=c.depth(),cx=c.count_ops()['cx'],k=k,one=shots-k,cost=4*k/shots,
                         **{f'v{z:03b}':dist.get(f'{z:03b}',0) for z in range(8)}))
    return rows

def run(encoding,allocation,mode,dep,seed,oracle=sample):
    if allocation=='geometry':
        if encoding!='compact' or mode not in START or dep!=.001 or seed not in range(801,821):
            raise ValueError('unknown supplementary setting')
    elif (encoding not in ENCODINGS or allocation not in POLICIES or mode not in START
            or dep not in DEP or seed not in SEEDS):raise ValueError('unknown setting')
    start=time.perf_counter()
    meta=dict(zip(KEY,(encoding,allocation,mode,dep,FLIP,seed)))
    backend=simulator(dep,FLIP)
    x=init(mode)
    def state(y):return dict(zip(('u','v',*ANGLES),y))
    history=[dict(**meta,step=0,shots=0,**state(x),k='',cost='')]
    raw=[]
    previous=None
    def measure(xs,sizes,monitor=False):
        rows=[None]*len(xs)
        for group,S in enumerate(sorted(set(sizes))):
            batch=9 if monitor else group
            js=seed_for(encoding,allocation,mode,dep,seed,i,batch)
            ids=[j for j,s in enumerate(sizes) if s==S]
            res=oracle(backend,encoding,[xs[j] for j in ids],S,js)
            for loc,(j,r) in enumerate(zip(ids,res,strict=True)):
                rows[j]=dict(**meta,step=i+1,query=len(raw)+1+j,job_seed=js,job_index=loc,
                             eval_shots=S,role='monitor' if monitor else 'probe',**state(xs[j]),**r)
        raw.extend(rows)
        return rows
    for i in range(10):
        shots=allocate(allocation,x,i,previous)
        xs,update=paired(x,i)
        probes=measure(xs,[s for s in shots for _ in range(2)])
        x=update([r['cost'] for r in probes])
        previous=[(r['k'],r['eval_shots']) for r in probes]
        monitor=measure([x],[Q],True)[0]
        history.append(dict(**meta,step=i+1,shots=(i+1)*17*Q,**state(x),k=monitor['k'],cost=monitor['cost']))
    assert len(raw)==170 and sum(r['eval_shots'] for r in raw)==BUDGET
    return history,raw,time.perf_counter()-start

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
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--directory',type=Path,default=ROOT/'allocation_jobs')
    args=parser.parse_args()
    args.directory.mkdir(exist_ok=True,parents=True)
    for m in START:init(m)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for label,elapsed in pool.map(worker,[(c,args.directory) for c in settings()]):
            print(label,elapsed,flush=True)
