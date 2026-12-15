# SPDX-License-Identifier: AGPL-3.0-only
"""Separate, semiclassical experiment. No shell eigenvalue enters the radiation.
Run with: python lab/radiation.py --out results
References and model limits in further/sky.py and further/pair_vqe.py.
"""
import argparse, csv, sys
from pathlib import Path
import numpy as np
from qiskit import ClassicalRegister
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from further import pair_vqe, sky, photon_barrier
FREQ=np.arange(1,31)/50.
MASSES=(1.,1.5,2.,3.,5.)
DEPTHS=(1,3,5)
BUDGETS=(256,1024,4096)
REPEATS=16
FRAC=1e-7

def write(file,rows):
    with file.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def thermal(out):
    """Fit the pair Hamiltonian once per width/frequency, sample only the outgoing register."""
    backend=AerSimulator(method='statevector',max_parallel_threads=1)
    rows=[]
    for b in (2,3,4):
        for k,w in enumerate(FREQ):
            parent=pair_vqe.parent(w,b)
            theta,costs=pair_vqe.optimize(parent)
            qc=pair_vqe.circuit(theta)
            sv=Statevector.from_instruction(qc)
            nfit=float(sv.expectation_value(pair_vqe.number_op(b)).real)
            ncut=pair_vqe.finite_mean(w,b)
            assert abs(nfit-ncut)<1e-12
            qc.add_register(ClassicalRegister(b,'outside'))
            qc.measure(range(b),range(b))
            for shots in BUDGETS:
                seed=9680000+b*100000+1000*k+100*BUDGETS.index(shots)
                job=backend.run([qc]*REPEATS,shots=shots,seed_simulator=seed).result()
                for r in range(REPEATS):
                    counts=np.zeros(2**b,dtype=int)
                    for key,v in job.get_counts(r).items():
                        counts[int(key,2)]=v
                    assert counts.sum()==shots
                    rows.append(dict(w=w,q=2*b,shots=shots,batch_seed=seed,repeat=r,
                         bose=1/np.expm1(8*np.pi*w),cutoff=ncut,fit=nfit,cost=costs[-1],
                         measured=counts@np.arange(2**b)/shots,
                         theta=' '.join(map(str,theta)),counts=' '.join(map(str,counts))))
        print('Thermal register',2*b,'qubits',flush=True)
    write(out/'thermal.csv',rows)
    return rows

def kernel(mass,lo,hi,zmax):
    """Positive weights per frequency for the *shared* window.
    Interpolate n_circuit/n_Bose linearly, multiply by n_Bose at each node.
    This uses a known thermal shape between samples. Full prediction independent.
    """
    b=sky.w(mass,1.)
    left=max(FREQ[0],b*lo)
    right=min(FREQ[-1],b*hi*(1+zmax))
    if left>=right: return np.zeros(len(FREQ))
    knots=np.r_[b*hi,b*lo*(1+zmax),FREQ,photon_barrier.grid()]
    edges=np.unique(np.r_[left,knots[(knots>left)&(knots<right)],right])
    nodes,weights=sky._gauss(64)
    half=np.diff(edges)[:,None]/2
    u=edges[:-1,None]+(1+nodes)*half
    lower=np.maximum(1.,u/(b*hi))
    upper=np.minimum(1+zmax,u/(b*lo))
    duration=(sky._age(lower)-sky._age(upper))/sky.H0
    base=(sky._normalization(mass,FRAC,zmax)/(b*np.pi*sky.HBAR_MEV_S))
    weights=(base*duration*sky.transmission(u)*half*weights/np.expm1(8*np.pi*u)).ravel()
    j=np.clip(np.searchsorted(FREQ,u.ravel())-1,0,len(FREQ)-2)
    a=np.clip((u.ravel()-FREQ[j])/(FREQ[j+1]-FREQ[j]),0,1)
    return np.bincount(j,weights*(1-a),minlength=30)+np.bincount(j+1,weights*a,minlength=30)

def sky_table(out,thermal_rows):
    result=[]
    ratios={}
    for b in (2,3,4):
        for shots in BUDGETS:
            rows=[r for r in thermal_rows if r['q']==2*b and r['shots']==shots]
            exact=np.array([r['fit']/r['bose'] for r in rows[::REPEATS]])
            noisy=np.array([r['measured']/r['bose'] for r in rows]).reshape(-1,REPEATS)
            ratios[2*b,shots]=np.column_stack((exact,noisy))
    for scale in MASSES:
        mass=scale*1e12
        for z in DEPTHS:
            for obs in sky.observations():
                lo,hi=obs['lo'],obs['hi']
                full,window,*_=sky.band(mass,lo,hi,FRAC,z)
                weights=kernel(mass,lo,hi,z)
                assert np.isclose(weights.sum(),window,rtol=1.e-9,atol=1e-28)
                for (q,shots),vec in ratios.items():
                    v=weights@vec
                    result.append(dict(mass=mass,z=z,lo=lo,hi=hi,q=q,shots=shots,f=FRAC,
                        temperature=sky.temperature(mass),kT=sky.temperature(mass)*sky.K_MEV_K,
                        full=full,window=window,ideal=v[0],sampled=np.mean(v[1:]),
                        p10=np.percentile(v[1:],10),p90=np.percentile(v[1:],90),
                        **{f'r{i}':y for i,y in enumerate(v[1:])}))
        print('Population',mass,flush=True)
    write(out/'bands.csv',result)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    out=parser.parse_args().out
    out.mkdir(exist_ok=True,parents=True)
    sky_table(out,thermal(out))
