"""Inject the fitted single tone into 22 off-source windows. No random resampling.
Conditional sensitivity only. These recoveries are not observations or a posterior.
"""
import numpy as np
from scipy.linalg import solve_triangular
from fit_strain import (FS,OFFSETS,DELAY,PEAK,start,F,G,templates,load,write,whitening)
N=128
DELAY_M=10.5
def recovery():
    # Build projections using a batched two-column Gram solve independent of
    # the Gram-Schmidt implementation in fit_strain.profile.
    mats=templates(N)
    items=[]
    for detector in PEAK:
        x=load('GW250114',detector)*1e21
        L=whitening(x,N)
        beta=np.column_stack([solve_triangular(L,m,lower=True) for m in mats])
        design=np.stack(np.split(beta,2,axis=1),axis=2).transpose(1,0,2).copy()
        gram=design.transpose(0,2,1)@design
        inverse=np.linalg.inv(gram)@design.transpose(0,2,1)
        ix=start(detector,DELAY_M)+np.r_[0,OFFSETS][None,:]+np.arange(N)[:,None]
        y=solve_triangular(L,np.diff(x[ix],n=2,axis=0),lower=True)
        items.append((design,inverse,y))
    def score(A,M,Y):
        return ((A.transpose(0,2,1)@Y)*(M@Y)).sum(axis=1)
    original=sum(score(A,M,Y[:,:1]) for A,M,Y in items)[:,0]
    k=int(original.argmax())
    injections=[]
    for A,M,Y in items:
        z=A[k]@(M[k]@Y[:,:1])
        injections.append(score(A,M,Y[:,1:]+z))
    ix=np.argmax(sum(injections),axis=0)
    return [dict(detector='network',samples=N,delay=DELAY_M,offset_s=o/FS,injected_f=F[k],
                 injected_gamma=G[k],f=F[i],gamma=G[i],tau=1000/G[i]) for o,i in zip(OFFSETS,ix)]
if __name__=='__main__':
    rows=recovery()
    write('injection.csv',rows)
    for k in ('f','gamma','tau'):
        print(k,np.percentile([r[k] for r in rows],[0,25,50,75,100]))
