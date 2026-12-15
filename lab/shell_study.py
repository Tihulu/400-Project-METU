# SPDX-License-Identifier: AGPL-3.0-only
"""Fixed proper width scan. Energies in natural units. Use --out NEW_DIR."""
import argparse, csv
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from qiskit import QuantumCircuit
from qiskit.circuit.library import UnitaryGate
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator
if __package__:
    from . import experiment as lab
else:
    import experiment as lab

Q = range(3,9)
X = lab.XS
METHODS = ('two','roto','slsqp','cobyla','aer')
REPS, SHOTS = 8, 1024
BASE = 7190000
BACKEND = AerSimulator(method='statevector',max_parallel_threads=1)
SHIFTS = np.eye(3)*np.pi/2

@lru_cache(None)
def transform(q):
    return UnitaryGate(lab.sine(2**q),label="DST-I",check_input=False)

def prepare(theta,q,position=True):
    """Real four-mode ansatz on the low bits. The sine transform acts on all q bits."""
    a,b,c = theta
    qc=QuantumCircuit(q)
    qc.ry(float(a),0)
    qc.cx(0,1)
    qc.ry(float(b),1)
    qc.ry(float(c),0)
    if position:
        qc.append(transform(q),range(q))
    return qc

def amplitudes(t):
    return Statevector.from_instruction(prepare(t,2,False)).data.real

def kinetic_levels(n):
    k=np.arange(1,5)
    return 2*np.sin(np.pi*k/(2*(n+1)))**2/(lab.MASS*(lab.L/(n+1))**2)

def model(x,q):
    n=2**q
    V=lab.potential(x,n)
    S=lab.sine(n)[:,:4]
    T=kinetic_levels(n)
    return V,S,T,np.diag(T)+S.T@(V[:,None]*S)

def ideal_fit(H,method):
    """Count every expectation, including both shifts for each partial derivative."""
    calls=0
    def objective(t):
        nonlocal calls
        calls+=1
        v=amplitudes(t)
        return float(v@H@v)*100
    def jac(t):
        return np.array([.5*(objective(t+d)-objective(t-d)) for d in SHIFTS])
    t=np.zeros(3)
    if method in ('two','roto'):
        for _ in range(1 if method=='two' else 3):
            for j in ([2] if method=='two' else [2,1,0]):
                d=SHIFTS[j]
                t[j]+=lab.optimal_angle(objective(t),objective(t+d),objective(t-d))
        return t,calls,True
    if method=='slsqp':
        res=minimize(objective,t,method='SLSQP',jac=jac,options={'ftol':1e-14,'maxiter':80})
    elif method=='cobyla':
        res=minimize(objective,t,method='COBYLA',options={'rhobeg':.04,'tol':1e-8,'maxiter':220})
    else:
        raise ValueError(method)
    return res.x,calls,bool(res.success)

def measure(angles,q,seed,position=True):
    """Aer histogram in site or mode basis, one independent circuit per row."""
    circuits=[]
    for t in angles:
        qc=prepare(t,q,position)
        qc.measure_all()
        circuits.append(qc)
    result=BACKEND.run(circuits,shots=SHOTS,seed_simulator=int(seed)).result()
    if not result.success:
        raise RuntimeError(result.status)
    out=np.zeros((len(angles),2**q if position else 4),dtype=np.uint16)
    for i in range(len(angles)):
        for bits,count in result.get_counts(i).items():
            out[i,int(bits,2)]=count
    assert (out.sum(-1)==SHOTS).all()
    return out

def train(V,T,q,seed):
    """One finite-shot coordinate sweep. Only the potential needs a site sample."""
    angles=np.zeros((REPS,3))
    batches=[]
    for i,j in enumerate((2,1,0)):
        probes=np.stack((angles,angles+SHIFTS[j],angles-SHIFTS[j]),axis=1).reshape(-1,3)
        counts=measure(probes,q,seed+100*i)
        values=(counts@V/SHOTS+np.array([amplitudes(t)**2@T for t in probes])).reshape(-1,3)
        for t,energies in zip(angles,values):
            t[j]+=lab.optimal_angle(*energies)
        batches.append(counts.reshape(REPS,3,-1))
    return angles,np.concatenate(batches,axis=1)

def write(file,rows):
    with file.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def point(x,q,index):
    n=2**q
    V,S,T,H=model(x,q)
    ref=lab.lowest(x,n)
    projected=np.linalg.eigvalsh(H)[0]
    fine=lab.lowest(x,2048)
    seed=BASE+q*100000+index*1000
    angles,training=train(V,T,q,seed)
    jobs=[]
    for method in METHODS[:-1]:
        t,calls,success=ideal_fit(H,method)
        jobs.extend([(t,calls,success)]*REPS)
    jobs.extend((t,9,True) for t in angles)
    ts=[job[0] for job in jobs]
    sites=measure(ts,q,seed+400)
    modes=measure(ts,q,seed+600,False)
    rows=[]
    for i,(t,calls,ok) in enumerate(jobs):
        method=METHODS[i//REPS]
        amp=amplitudes(t)
        kin=amp**2@T
        pos=sites[i]@V/SHOTS
        fit=float(amp@H@amp)
        if i%REPS==0 or method=='aer':
            actual=Statevector.from_instruction(prepare(t,q)).data
            np.testing.assert_allclose(actual,S@amp,atol=2e-13,rtol=0)
            full=float((actual.conj()@lab.matrix(x,n)@actual).real)
            assert abs(full-fit)<2e-12
        if fit < ref-1.e-12:
            raise ValueError('Variational bound failed')
        rows.append(dict(q=q,n=n,x=x,method=method,repeat=i%REPS,modes=2 if method=='two' else 4,
          calls=calls,success=int(ok),seed_base=seed,shots=SHOTS,theta0=t[0],theta1=t[1],theta2=t[2],
          flat=T[0],exact=ref,refined=fine,projected=projected,fit=fit,kinetic=kin,
          sampled_V=pos,hybrid=kin+pos,both=modes[i]@T/SHOTS+pos))
    return rows,(training,sites,modes)

def run(out,qs=Q,xs=X):
    out.mkdir(exist_ok=True,parents=True)
    for q in qs:
        rows,counts=[],[]
        for x in xs:
            r,c=point(x,q,X.index(x))
            rows.extend(r)
            counts.append(c)
            if len(counts)%10==0:print('q',q,'locations',len(counts),flush=True)
        write(out/f'shell{q}.csv',rows)
        a,b,c=map(np.stack,zip(*counts))
        np.savez_compressed(out/f'counts{q}.npz',training=a,sites=b,modes=c)
        print('Finished',q,'qubits.',len(rows),'readout pairs.',sum(not r['success'] for r in rows), 'unsuccessful rows.',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--qubits',nargs='+',choices=Q,type=int,default=list(Q))
    args=p.parse_args()
    run(args.out,args.qubits)
