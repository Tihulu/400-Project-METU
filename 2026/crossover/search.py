"""Finite-shot ideal flag estimation. No root calls or reference input in this module.
A trajectory is independent. Reuse its q=2 outcomes at the shared budget.
"""
import csv
import gzip
import time
import numpy as np
from kernel import DATA, START, bands, matrix, recurrence, save

REPEATS=48
MONITOR=9216
N=192
QS=range(2,7)
POLICIES=('fixed','per_probe')

def designs():
    for m in START:
        for q in QS:
            for policy in POLICIES[:1 if q==2 else 2]:
                for j in range(REPEATS):yield m,q,policy,1001+j

def initialize(z,d,N=N):
    """Match the 4-row warm start. Extend by solving the lower equations only."""
    a,b,c=recurrence(z,N=N)
    piv=b.copy()
    for k in range(N-1,3,-1):
        piv[k]-=a[k]*c[k+1]/piv[k+1]
    psi=np.ones(d,complex)
    for k in range(3):
        psi[k+1]=-(b[k]*psi[k]+(c[k]*psi[k-1] if k else 0))/a[k]
    for k in range(4,d):psi[k]=-c[k]*psi[k-1]/piv[k]
    return psi/np.linalg.norm(psi)

def geometry(z,psi,i,N=N):
    d=len(psi)
    Q=np.linalg.qr(psi[:,None],mode='complete')[0][:,1:]
    basis=np.column_stack((Q,1j*Q))
    def derivative(h):return (matrix(z+h,d,N)-matrix(z-h,d,N))@psi/4.e-6
    J=np.column_stack((matrix(z,d,N)@basis,derivative(2.e-6),derivative(-2.e-6j)))
    R=np.linalg.qr(np.vstack((J.real,J.imag)),mode='r')
    # Solve triangular systems instead of using an SVD pseudoinverse.
    from scipy.linalg import solve_triangular
    L=solve_triangular(R,np.eye(2*d),check_finite=True)
    h=np.minimum(.033*.94**i,np.minimum(.08/np.maximum(np.linalg.norm(L[:-2],axis=0),1e-12),
                  .012/np.maximum(np.linalg.norm(L[-2:],axis=0),1e-12)))
    return basis,L,h

def move(z,psi,basis,displacements):
    state=psi+displacements[:,:-2]@basis.T
    state/=np.linalg.norm(state,axis=1)[:,None]
    zs=np.clip(z.real+displacements[:,-2],.25,.8)-1j*np.clip(-z.imag+displacements[:,-1],.025,.65)
    return zs,state

def ask(z,psi,i,N=N):
    basis,L,h=geometry(z,psi,i,N)
    probes=np.stack(((L*h).T,-(L*h).T),axis=1).reshape(4*len(psi),-1)
    def advance(k,S):
        diff=(k[::2]-k[1::2])/S
        shift=-.53/(1+.38*i)*(L@(diff/h))
        lim=max(1.,np.linalg.norm(shift[:-2])*(1+.25*i)/.095,np.linalg.norm(shift[-2:])*(1+.29*i)/.014)
        fresh,states=move(z,psi,basis,(shift/lim)[None,:])
        return fresh[0],states[0]*np.exp(-1j*np.angle(states[0,0]))
    return move(z,psi,basis,probes),advance

def binomial_flags(zs,states,shots,rng,N=N):
    # This simulation boundary alone computes the ideal probabilities. Only
    # integer counts leave it. Batch repeated values of z across tangent probes.
    d=states.shape[1]
    p=np.empty(len(states))
    for z in np.unique(zs):
        mask=(zs==z)
        x=states[mask]
        a,b,c=bands(z,d,N)
        v=x*b
        v[:,:-1]+=x[:,1:]*a[:-1]
        v[:,1:]+=x[:,:-1]*c[1:]
        p[mask]=(abs(v)**2).sum(axis=1)/4
    if not np.all((0<=p)&(p<=.75000000001)):raise ArithmeticError(p)
    return rng.binomial(shots,p)

def size(d,policy):return 36864//d if policy=='fixed' else MONITOR

def trajectory(m,q,policy,seed,oracle=None,N=N):
    if oracle is None:
        from functools import partial
        oracle=partial(binomial_flags,N=N)
    t0=time.perf_counter_ns()
    rng=np.random.default_rng([720260, m, q, POLICIES.index(policy), seed])
    d=2**q
    z=START[m]
    psi=initialize(z,d,N)
    per=size(d,policy)
    history=[dict(step=0,u=z.real,v=-z.imag,k='',shots=0)]
    counts=[]
    for i in range(10):
        (zs,states),advance=ask(z,psi,i,N)
        k=oracle(zs,states,per,rng)
        z,psi=advance(k,per)
        monitor=oracle(np.array([z]),psi[None,:],MONITOR,rng)[0]
        counts.append([*map(int,k),int(monitor)])
        history.append(dict(step=i+1,u=z.real,v=-z.imag,k=monitor,shots=(i+1)*(4*d*per+MONITOR)))
    return history,counts,(time.perf_counter_ns()-t0)/1e6

def run():
    logs=[]
    records=[]
    for m in START:trajectory(m,2,'fixed',99)
    for m,q,policy,seed in designs():
        hd=dict(mode=m,q=q,d=2**q,policy=policy,seed=seed)
        h,cs,elapsed=trajectory(m,q,policy,seed)
        for r in h:logs.append(dict(**hd,**r,ms=elapsed))
        for i,k in enumerate(cs):
            records.append(dict(**hd,step=i+1,per_probe=size(2**q,policy),
                    monitor_shots=MONITOR,k_monitor=k[-1],k_probes=' '.join(map(str,k[:-1]))))
        if seed==1000+REPEATS:print(m,q,policy,len(records)//10,flush=True)
    save(DATA/'paths.csv',logs)
    with gzip.open(DATA/'counts.csv.gz','wt',encoding='utf-8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=records[0].keys())
        out.writeheader()
        out.writerows(records)

if __name__=='__main__':run()
