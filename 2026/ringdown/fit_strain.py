"""Exploratory time-domain profile fit of one damped oscillation to GW250114.
Uses calibrated GWOSC data under CC BY 4.0, see strain/README.md. No quantum inputs.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.linalg import solve_triangular
from strain.check_strain import FS,OFFSETS,load
ROOT=Path(__file__).resolve().parent
# GPS seconds past 1420878141. Table II, LVK 2025 extended manuscript 2509.08054.
PEAK={'H1':.2190118,'L1':.2165165}
TM=.000337
DELAY=(6.,10.5,15.,20.)
LENGTHS=(64,128,256)
GRID_F=np.arange(120.,401,2)
GRID_G=np.arange(50.,801,10)
F,G=(v.ravel() for v in np.meshgrid(GRID_F,GRID_G))
ZERO=int(round(.2*FS)) # index relative to integer GPS for center of excerpt
def start(detector,delay):
    return 8*FS-ZERO+int(np.ceil((PEAK[detector]+delay*TM)*FS))
def whitening(x,n):
    # Second differences use only the n samples in each window.
    # Average uncentered lag-product matrices of sliding off-source windows.
    cov=np.zeros((n-2,n-2))
    for segment in (x[:4*FS],x[-4*FS:]):
        z=np.lib.stride_tricks.sliding_window_view(np.diff(segment,n=2),n-2).copy()
        cov+=z.T@z/(2*len(z))
    reg=1.e-8*np.trace(cov)/(n-2)
    return np.linalg.cholesky(cov+np.eye(n-2)*reg)
def templates(n):
    t=np.arange(n)/FS
    z=np.exp(t[:,None]*(2j*np.pi*F-G))
    return np.diff(z.real,n=2,axis=0),np.diff(z.imag,n=2,axis=0)
def profile(x,det,n):
    # All starts and all controls use the same local templates. Free phase absorbs
    # sub-sample timing offsets. Apply identical differencing and whitening.
    L=whitening(x,n)
    def white(a):return solve_triangular(L,a,lower=True,check_finite=False)
    A,B=[white(M) for M in templates(n)]
    A/=np.linalg.norm(A,axis=0)
    B-=A*(A*B).sum(axis=0)
    B/=np.linalg.norm(B,axis=0)
    offsets=np.r_[0,OFFSETS]
    indices=np.array([start(det,d) for d in DELAY])[:,None]+offsets
    windows=x[indices.ravel()[None,:]+np.arange(n)[:,None]]
    y=white(np.diff(windows,n=2,axis=0))
    gain=(A.T@y)**2+(B.T@y)**2
    return gain.reshape(len(F),len(DELAY),-1)
def analyze():
    x={d:load('GW250114',d)*1e21 for d in PEAK}
    rows=[];controls=[]
    for n in LENGTHS:
        h,l=(profile(x[d],d,n) for d in PEAK)
        for det,scores in [('network',h+l),('H1',h),('L1',l)]:
            for j,d in enumerate(DELAY):
                best=scores[:,j].argmax(axis=0)
                heights=scores[best,j,np.arange(len(best))]
                k=best[0]
                boundary=int(F[k] in (GRID_F[0],GRID_F[-1]) or G[k] in (GRID_G[0],GRID_G[-1]))
                rows.append(dict(detector=det,samples=n,duration_ms=1000*n/FS,delay=d,delay_ms=1000*d*TM,
                                 f=F[k],gamma=G[k],tau=1000/G[k],edge=boundary,gain=heights[0],
                                 largest_control=max(heights[1:]),exceedances=sum(heights[1:]>=heights[0])))
                for b,s,value in zip(best[1:],OFFSETS,heights[1:]):
                    controls.append(dict(detector=det,samples=n,delay=d,offset_s=s/FS,f=F[b],gamma=G[b],gain=value))
    return rows,controls
def write(filename,rows):
    with (ROOT/'strain'/filename).open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys());out.writeheader();out.writerows(rows)
if __name__=='__main__':
    rows,controls=analyze()
    write('profile.csv',rows)
    write('profile_controls.csv',controls)
