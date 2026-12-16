"""Post hoc scoring only. No reference value or oracle success label enters search.py."""
import csv
from collections import defaultdict
from statistics import median, NormalDist
from math import sqrt,log,ceil,log1p
from kernel import DATA, START, save, physical
from search import QS,POLICIES,REPEATS,MONITOR,size

def read(name):
    with (DATA/(name+'.csv')).open(encoding='utf-8') as f:return list(csv.DictReader(f))

def wilson(k,n):
    z=NormalDist().inv_cdf(.975)
    p=k/n
    h=z*sqrt(p*(1-p)/n+z*z/(4*n*n))
    a=p+z*z/(2*n)
    b=1+z*z/n
    return max(0.,(a-h)/b),min(1.,(a+h)/b)

def repeats99(k,n):
    if k==0:return ''
    if k==n:return 1
    return ceil(log(.01)/log1p(-k/n))

def evaluate():
    refs={int(r['mode']):complex(float(r['z_real']),float(r['z_imag'])) for r in read('roots')}
    clocks={int(r['mode']):float(r['median_ms']) for r in read('classical') if r['N']=='192'}
    paths=defaultdict(list)
    for r in read('paths'):
        paths[int(r['mode']),int(r['q']),r['policy'],int(r['seed'])].append(r)
    finals=[]
    for (m,q,pol,seed),h in paths.items():
        ref=refs[m]
        assert [int(r['step']) for r in h]==list(range(11))
        ever=0
        for r in h:
            z=complex(float(r['u']),-float(r['v']))
            nearest=min(refs,key=lambda k:abs(refs[k]-z))
            rel=abs(z-ref)/abs(ref)
            hit=int(nearest==m and rel<=.01)
            ever=max(ever,hit)
        f,tau=physical(z)
        f0,tau0=physical(ref)
        finals.append(dict(mode=m,q=q,d=2**q,policy=pol,seed=seed,u=z.real,v=-z.imag,f_hz=f,tau_ms=tau,
          f_error=abs(f-f0),tau_error=abs(tau-tau0),rel_error=rel,success=hit,nearest=nearest,wrong=int(nearest!=m),
          ever=ever,lost=ever-hit,shots=int(h[-1]['shots']),ms=float(h[-1]['ms'])))
    assert len(finals)==864
    save(DATA/'endpoints.csv',finals)
    report=[]
    for m in START:
        for q in QS:
            d=2**q
            for policy in POLICIES:
                sel=[v for v in finals if v['mode']==m and v['q']==q and (q==2 or v['policy']==policy)]
                n=len(sel)
                assert n==REPEATS
                k=sum(r['success'] for r in sel)
                lo,hi=wilson(k,n)
                shots=10*(4*d*size(d,policy)+MONITOR)
                assert all(r['shots']==shots for r in sel)
                trials=repeats99(k,n)
                ms=clocks[m]
                row=dict(mode=m,q=q,d=d,policy=policy,n=n,hits=k,lo=lo,hi=hi,
                  **{'median_'+field:median(r[field] for r in sel) for field in ('rel_error','f_error','tau_error','ms')},
                  **{field:sum(r[field] for r in sel) for field in ('wrong','ever','lost')},
                  shots=shots,per_probe=size(d,policy),calls=10*(4*d+1),baseline_ms=ms,
                  ns_per_shot=ms*1e6/shots,repeats99=trials,oracle99_ns_per_shot=ms*1e6/(shots*trials) if trials else '',
                  shared_q2=int(q==2))
                report.append(row)
                print(m,d,policy,k,round(100*row['median_rel_error'],3),round(row['median_ms'],2),trials)
    save(DATA/'search.csv',report)
    print('Unique runs, objective calls, simulated Bernoulli trials and hits',
          len(finals),sum(10*(4*r['d']+1) for r in finals),sum(r['shots'] for r in finals),sum(r['success'] for r in finals))

if __name__=='__main__':evaluate()
