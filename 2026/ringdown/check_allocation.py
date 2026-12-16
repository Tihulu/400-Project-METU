"""Standard-library audit of allocation, measurements and endpoints, no simulator."""
import csv
import hashlib
from itertools import groupby, product
import lzma
from math import isclose
import struct
from collections import defaultdict
from pathlib import Path
from statistics import median

ROOT=Path(__file__).resolve().parent
COORDS=('u','v','a','b','c','p','q','r')
Q=9216

def read(path):
    reader=lzma.open if path.suffix=='.xz' else open
    with reader(path,'rt',encoding='utf-8',newline='') as f:yield from csv.DictReader(f)

def key(r):
    return (r['encoding'],r['allocation'],int(r['mode']),float(r['dep']),float(r['flip']),int(r['seed']))

def ensure(test,what):
    if not test:raise ValueError(f'Inconsistent data: {what}')

def audit(control=False):
    data=ROOT/('geometry' if control else 'allocation')
    if control:
        groups=[('compact','geometry',m,.001,.01) for m in (220,221)]
        seeds=range(801,821)
    else:
        groups=list(product(('dense','compact'),('uniform','adaptive'),(220,221),(0.,.001),(.01,)))
        seeds=range(701,721)
    missing={g+(i,) for g in groups for i in seeds}
    n_runs=len(missing)
    print(data.name)
    roots={int(x['mode']):complex(float(x['u']),-float(x['v'])) for x in read(ROOT/'experiments/references.csv')}
    sched={(key(x),int(x['step']),int(x['direction'])):int(x['shots']) for x in read(data/'schedule.csv')}
    states={(key(x),int(x['step'])):x for x in read(data/'history.csv')}
    ensure(len(sched)==n_runs*80 and len(states)==n_runs*11,'tables')
    optional=data/'coordinates.csv.xz'
    coords=read(optional) if optional.is_file() else None
    results=defaultdict(list)
    batches=set()
    total=0
    for r,(k,stream) in zip(read(data/'runs.csv'),groupby(read(data/'counts.csv.xz'),key),strict=True):
        ensure(k==key(r) and k in missing,k)
        missing.remove(k)
        a,b,m,d,e,seed=k
        rows=list(stream)
        ensure(len(rows)==170,k)
        checksum=hashlib.sha256()
        for step in range(1,11):
            previous=states.pop((k,step-1))
            ensure(int(previous['shots'])==17*Q*(step-1),k)
            sizes=[sched.pop((k,step,j)) for j in range(1,9)]
            ensure(sum(sizes)==8*Q and min(sizes)>=2304,(k,step))
            if b=='uniform' or step==1: ensure(set(sizes)=={Q},k)
            job_sizes=sorted(set(sizes))
            for j,q in enumerate(rows[17*(step-1):17*step]):
                role='monitor' if j==16 else 'probe'
                shots=Q if role=='monitor' else sizes[j//2]
                ensure(q['role']==role and int(q['eval_shots'])==shots and
                    int(q['step'])==step and int(q['query'])==17*(step-1)+j+1,(k,step,j))
                batch=9 if j==16 else job_sizes.index(shots)
                idx=0 if j==16 else 2*sizes[:j//2].count(shots)+j%2
                if control:
                    base=2130000000
                    n=(seed-801)*2+m-220
                else:
                    base=2110000000
                    n=(((seed-701)*2+m-220)*2+int(d>0))*4+2*int(a=='compact')+int(b=='adaptive')
                js=base+256*(100*n+10*(step-1)+batch)
                ensure(int(q['job_seed'])==js and int(q['job_index'])==idx,(k,step,j))
                if idx==0:
                    ensure(js not in batches,js)
                    batches.add(js)
                bins=[int(q[f'v{i:03b}']) for i in range(8)]
                zeros=sum(bins[i] for i in (0,1,2,4))
                ensure(min(bins)>=0 and sum(bins)==shots and int(q['k'])==zeros and
                       int(q['one'])==shots-zeros and float(q['cost'])==4*zeros/shots,(k,step,j))
                ensure(int(q['cx'])==dict(dense=26,compact=15)[a],(k,step,j))
                y=states[k,step]
                if coords is not None:
                    params=next(coords)
                    checksum.update(struct.pack('<8d',*(float(params[c]) for c in COORDS)))
                    if j==16:ensure(all(float(params[c])==float(y[c]) for c in COORDS),(k,step))
                if j==16:ensure(all(q[c]==y[c] for c in ('cost','k')),(k,step))
                total+=shots
        if coords is not None:ensure(checksum.hexdigest()==r['params_sha256'],k)
        last=states.pop((k,10))
        ensure(int(last['shots'])==int(r['shots'])==170*Q and all(r[c]==last[c] for c in COORDS),k)
        z=complex(float(last['u']),-float(last['v']))
        err=abs(z-roots[m])/abs(roots[m])
        near=min(roots,key=lambda i:abs(z-roots[i]))
        hit=int(near==m and err<=.01)
        ensure(int(r['nearest'])==near and int(r['success'])==hit and isclose(float(r['rel_error']),err,abs_tol=1e-10),k)
        results[k[:-1]].append((hit,err))
    if coords is not None:ensure(next(coords,None) is None,'excess coordinates')
    ensure(not missing and not sched and not states and total==n_runs*1566720,'complete ledger')
    for s in read(data/'summary.csv'):
        g=key(dict(s,seed='0'))[:-1]
        wins,errors=zip(*results.pop(g))
        ensure(len(wins)==20 and sum(wins)==int(s['wins']) and
               isclose(median(errors),float(s['median_rel_error']),abs_tol=1e-10),g)
        print(*g[:4],f'{sum(wins)}/20, median error {median(errors):.3%}')
    ensure(not results,'all cells')
    print(f'{n_runs} complete searches, {80*n_runs:,} pair budgets, {len(batches):,} Aer batches and {total:,} shots checked.')
    print('All coordinate hashes checked.' if coords is not None else 'Optional expanded coordinate cache absent.')

if __name__=='__main__':
    audit()
    audit(control=True)
