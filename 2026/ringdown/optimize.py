"""Finite-shot Kerr search. No reference solver, statevector, or noiseless cost in the loop.

The only oracle returns sampled histograms. Classic local geometry is optional.
See analyze.py for post hoc scoring. All files are relative to the study folder.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","RAYON_NUM_THREADS"):
    os.environ[key]="1"
os.environ["QISKIT_PARALLEL"]="FALSE"
from pathlib import Path
import time, csv, gzip, argparse
from functools import lru_cache
import numpy as np
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel,ReadoutError
from ringdown import SPIN, BASES, block, circuit, encode, seed_angles, measurement_circuits, pauli, outcome_weights

METHODS=("pauli","ancilla","adaptive","spsa")
BUDGETS=(97920,1566720)
SEEDS=range(101,113)
START={220:.50-.08j,221:.50-.24j}
ANGLES=("a","b","c","p","q","r")
ROOT=Path(__file__).resolve().parent
def init(mode):
    z=START[mode]
    return np.r_[z.real,-z.imag,seed_angles(block(z,SPIN))]
def matrix(x):
    return block(complex(x[0],-x[1]),SPIN)
def sqrtm_psd(A):
    e,V=np.linalg.eigh(A)
    if e.min() < -1e-12: raise ArithmeticError("dilation")
    return (V*np.sqrt(e.clip(0)))@V.conj().T
def ancilla_circuit(T,theta):
    # No call to the older readout.dilation, which reports a diagnostic probability.
    B=T*.5
    D=B.conj().T
    U=np.block([[B,sqrtm_psd(np.eye(4)-B@D)],
                [sqrtm_psd(np.eye(4)-D@B),-D]])
    qc=QuantumCircuit(3,1)
    qc.compose(circuit(theta),[0,1],inplace=True)
    qc.unitary(U,[0,1,2],label="U(T/2)")
    qc.measure(2,0)
    return qc
def simulator(noise):
    options=dict(method='statevector',max_parallel_threads=1)
    if noise:
        nm=NoiseModel()
        nm.add_all_qubit_readout_error(ReadoutError([[1-noise,noise],[noise,1-noise]]))
        options["noise_model"]=nm
    return AerSimulator(**options)
def vector(theta):
    # Algebraic chart for state preparation, used for retraction, never scored.
    a,b,c,p,q,r=theta
    return np.exp(1j*np.array([0,p,q,r])) * np.array([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),
                                                    np.sin(a)*np.cos(c),np.sin(a)*np.sin(c)])
def chart(x):
    w=vector(x[2:])
    ortho=np.linalg.qr(w[:,None],mode="complete")[0][:,1:]
    return w,np.hstack([ortho,1j*ortho])
def move(x,frame,d):
    w,Q=frame
    y=w+Q@d[:6]
    return np.r_[np.clip(x[:2]+d[6:],[.25,.025],[.8,.65]),encode(y/np.linalg.norm(y))]
def metric(x,frame):
    """Classical Jacobian only. QR orders state directions before the frequencies."""
    w,Q=frame
    z=x[0]-1j*x[1]
    eps=2.e-6
    cols=[(block(z+eps*k,SPIN)-block(z-eps*k,SPIN))@w/(2*eps) for k in (1,-1j)]
    J=np.column_stack([matrix(x)@Q,*cols])
    R=np.linalg.qr(np.vstack([J.real,J.imag]),mode='r')
    return np.linalg.pinv(R,rcond=1e-8)
def limit(d,angular=.14,spectral=.022):
    return d/max(1.,np.linalg.norm(d[:6])/angular,np.linalg.norm(d[6:])/spectral)
def paired(x,iteration):
    frame=chart(x)
    L=metric(x,frame)
    h=np.minimum(.033*.94**iteration,
       np.minimum(.08/np.maximum(np.linalg.norm(L[:6],axis=0),1e-12),
                  .012/np.maximum(np.linalg.norm(L[6:],axis=0),1e-12)))
    probes=[move(x,frame,sign*h[i]*L[:,i]) for i in range(8) for sign in (1,-1)]
    def step(costs):
        diff=np.array(costs)[::2]-np.array(costs)[1::2]
        return move(x,frame,limit(-.53/(1+.38*iteration)*(L@(diff/(4*h))),.095/(1+.25*iteration),.014/(1+.29*iteration)))
    return probes,step
def spsa(x,i,rng):
    # No T derivatives. Two independently sampled objective values per update.
    frame=chart(x)
    scale=np.array([.055]*6+[.012]*2)
    signs=rng.choice([-1.,1.],size=8)
    c=.45/(i+1)**.101
    gain=.12/(1+i/5)**.70
    probes=[move(x,frame,sgn*c*scale*signs) for sgn in (1,-1)]
    def step(costs):
        g=(costs[0]-costs[1])/(2*c)*signs
        return move(x,frame,limit(-gain*scale*g/.055**2,.026,.005))
    return probes,step
def allocation(i,remaining,previous):
    """Count-responsive ramp. One group has 16 probes plus an independent monitor."""
    if i==9:return remaining
    factor=1.0 if previous is None else float(np.clip(np.sqrt(2/(previous+.5)),.85,1.35))
    weights=np.arange(1,11,dtype=float)**.65
    a=weights[i]*factor
    return max(1,min(remaining-(9-i),int(round(remaining*a/(a+weights[i+1:].sum())))))
def queries(backend,kind,xs,S,job_seed):
    """Batch independent Aer circuits. Return measured costs and retained counts only."""
    circuits=[]; observables=[]
    for x in xs:
        T=matrix(x)
        if kind=='pauli':
            coeff=pauli(T)
            observables.append((coeff[0],outcome_weights(coeff)))
            circuits.extend(measurement_circuits(x[2:]))
        else:
            circuits.append(ancilla_circuit(T,x[2:]))
    n=S//9 if kind=='pauli' else S
    result=backend.run(circuits,shots=n,seed_simulator=job_seed).result()
    data=result.get_counts()
    if isinstance(data,dict):data=[data]
    rows=[]
    for j,x in enumerate(xs):
        if kind=='pauli':
            table=np.array([[d.get(f'{q:02b}',0) for q in range(4)] for d in data[j*9:j*9+9]])
            assert (table.sum(axis=1)==n).all()
            c,w=observables[j]
            cost=float(c+np.sum(w*table)/n)
            counts={f'{b}_{o:02b}':int(table[k,o]) for k,b in enumerate(BASES) for o in range(4)}
            counts.update(k='',one='')
        else:
            k=data[j].get('0',0); one=data[j].get('1',0)
            assert k+one==S
            counts=dict(k=k,one=one);cost=4*k/S
        rows.append(dict(cost=cost,**counts))
    return rows
def streams(method,mode,budget,seed,noise):
    rng,perturb=[np.random.default_rng(s) for s in np.random.SeedSequence(
        [seed,mode,budget,METHODS.index(method),int(round(1e6*noise))]).spawn(2)]
    return rng,perturb

@lru_cache(maxsize=1)
def schedules():
    """Guarantee non-overlapping 256-seed blocks across the entire fixed campaign.
    Resolve repeat draws in configuration order, before looking at any scores.
    """
    used=set()
    out={}
    replacement=8_000_000
    for key in configurations():
        rng,_=streams(*key)
        ids=list(rng.choice(8_000_000,90,replace=False))
        for j in range(89,-1 if key[0]=='spsa' else 69,-1):
            if ids[j] in used:
                ids[j]=replacement
                replacement+=1
            used.add(ids[j])
        out[key]=tuple(ids)
    return out

def schedule(*key):
    if key in schedules():return schedules()[key]
    return tuple(streams(*key)[0].choice(8_000_000,90,replace=False))

def run(method,mode,budget,seed,noise=0,oracle=queries):
    """Execute one full search. The endpoint is always the last iterate."""
    if method not in METHODS or budget%170 or budget%1530 or mode not in START: raise ValueError("configuration")
    start=time.perf_counter()
    x=init(mode)
    backend=simulator(noise)
    meta=dict(method=method,mode=mode,budget=budget,seed=seed,noise=noise)
    _,perturb=streams(method,mode,budget,seed,noise)
    shots=0; raw=[];history=[]
    def record(y):
        return dict(u=y[0],v=y[1],**dict(zip(ANGLES,y[2:])))
    history.append(dict(**meta,step=0,shots=0,**record(x),cost='',eval_shots=0,k=''))
    def evaluate(xs,role):
        nonlocal shots
        # Aer increments internal circuit seeds within one job. Disjoint blocks within a run.
        job_seed=int(jobseeds.pop())*256
        results=oracle(backend,method,xs,S,job_seed)
        for j,(y,res) in enumerate(zip(xs,results,strict=True)):
            shots+=S
            raw.append(dict(**meta,step=i+1,query=len(raw)+1,role=role,shots=shots,
                eval_shots=S,job_seed=job_seed,job_index=j,**record(y),**res))
        return [r["cost"] for r in results]
    jobseeds=list(schedule(method,mode,budget,seed,noise))
    for i in range(10):
        S=allocation(i,(budget-shots)//17,None if not i else history[-1]['k']) if method=='adaptive' else budget//170
        for j in range(8 if method=='spsa' else 1):
            xs,update=spsa(x,i*8+j,perturb) if method=='spsa' else paired(x,i)
            x=update(evaluate(xs,'probe'))
        c=evaluate([x],'monitor')[0]
        history.append(dict(**meta,step=i+1,shots=shots,**record(x),cost=c,eval_shots=S,k=raw[-1]['k']))
    assert shots==budget and len(raw)==170
    return history,raw,time.perf_counter()-start

def configurations():
    for budget in BUDGETS:
        for noise in ([0] if budget==BUDGETS[0] else [0,.01]):
            for seed in SEEDS:
                for mode in START:
                    for m in (METHODS if not noise else ('ancilla','pauli')):
                        yield m,mode,budget,seed,noise
def save(path,rows):
    cols=list(dict.fromkeys(k for row in rows for k in row))
    with (gzip.open(path,"wt",newline="") if str(path).endswith(".gz") else open(path,"w",newline="")) as f:
        out=csv.DictWriter(f,fieldnames=cols)
        out.writeheader();out.writerows(rows)
def worker(arg):
    key,folder=arg
    h,r,t=run(*key)
    for row in h:row['seconds']=t
    name='_'.join(map(str,key))
    save(folder/(name+'.csv.gz'),r)
    save(folder/(name+'.csv'),h)
    return name,t
if __name__=="__main__":
    from concurrent.futures import ProcessPoolExecutor
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--directory",type=Path,default=ROOT/"replicates")
    args=parser.parse_args()
    args.directory.mkdir(exist_ok=True,parents=True)
    # Compile recurrence kernels before timing. Each task records its own wall time.
    for n in START: init(n)
    with ProcessPoolExecutor(args.workers) as pool:
        for label,elapsed in pool.map(worker,[(c,args.directory) for c in configurations()]):
            print(label,round(elapsed,3),flush=True)
