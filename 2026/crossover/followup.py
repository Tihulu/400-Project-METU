"""Exploratory 221 check after inspecting the exact-radius sweep.

This is separate from the 864 scaling trajectories. Both arms use a fresh
stream per trial. Inputs are trial states, with no reference-assisted updates.
"""
import csv
import gzip
import numpy as np
from kernel import START,DATA,save
from search import MONITOR,initialize,binomial_flags,geometry,move
from score import wilson,read

def simulate(arm,seed,oracle=binomial_flags):
    m,d=221,64
    factor=(1.,.125)[arm]
    rng=np.random.default_rng([720261,m,6,arm,seed])
    z=START[m]
    psi=initialize(z,d)
    hlog=[]
    for i in range(10):
        Q,L,h=geometry(z,psi,i)
        h*=factor
        shifts=np.stack(((L*h).T,-(L*h).T),axis=1).reshape(4*d,-1)
        probes=move(z,psi,Q,shifts)
        k=oracle(*probes,MONITOR,rng)
        step=-.53/(1+.38*i)*L@((k[::2]-k[1::2])/MONITOR/h)
        clip=max(1.,np.linalg.norm(step[:-2])*(1+.25*i)/.095,np.linalg.norm(step[-2:])*(1+.29*i)/.014)
        nextz,states=move(z,psi,Q,(step/clip)[None,:])
        z=nextz[0]
        psi=states[0]*np.exp(-1j*np.angle(states[0,0]))
        km=oracle(np.array([z]),psi[None,:],MONITOR,rng)[0]
        hlog.append(dict(factor=factor,arm=arm,seed=seed,step=i+1,u=z.real,v=-z.imag,clip_factor=clip,k_monitor=km,
                         k_probes=' '.join(map(str,k)),per_probe=MONITOR,monitor_shots=MONITOR))
    return hlog

def main():
    allrows=[r for seed in range(2001,2049) for arm in [0,1] for r in simulate(arm,seed)]
    with gzip.open(DATA/'pilot_counts.csv.gz','wt',encoding='utf-8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=allrows[0].keys())
        out.writeheader()
        out.writerows(allrows)
    refs={int(r['mode']):complex(float(r['z_real']),float(r['z_imag'])) for r in read('roots')}
    outcomes=[]
    for r in allrows:
        if r['step']!=10:continue
        z=complex(r['u'],-r['v'])
        error=abs(z-refs[221])/abs(refs[221])
        near=min(refs,key=lambda k:abs(refs[k]-z))
        outcomes.append(dict(mode=221,d=64,seed=r['seed'],arm=r['arm'],factor=r['factor'],u=z.real,v=-z.imag,
                             shots=10*257*MONITOR,nearest=near,rel_error=error,hit=int(near==221 and error<=.01)))
    save(DATA/'pilot_runs.csv',outcomes)
    summary=[]
    for arm in [0,1]:
        a=[r for r in outcomes if r['arm']==arm]
        k=sum(r['hit'] for r in a)
        lo,hi=wilson(k,len(a))
        summary.append(dict(mode=221,d=64,factor=a[0]['factor'],shots=a[0]['shots'],n=len(a),hits=k,lo=lo,hi=hi,
           median_rel_error=np.median([r['rel_error'] for r in a]),wrong=sum(int(r['nearest']!=221) for r in a)))
    save(DATA/'pilot.csv',summary)
    print(summary)
if __name__=='__main__':main()
