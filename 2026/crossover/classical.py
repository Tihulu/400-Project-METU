"""Warm, single-thread reference timing. Kernel compiled once, with scalar storage."""
import time
import platform
from pathlib import Path
import sys
import numpy as np
from numba import njit
import qnm
from scipy.optimize import root
from kernel import START, DATA, save, reference, physical, solve_info

CUTS=(3,7,15,31,63,127,192,255,511,1023,2047,4095)
REPS=41

@njit
def fraction(z,N,inv,A):
    d0,d1,d2,d3,d4=qnm.radial.D_coeffs(z,.68,-2,2,A)
    p=N*(-2*N+d1+2)+d3
    for k in range(N-1,inv-1,-1):
        a=(k+1)*(k+d0)
        c=k*(k+d2-1)+d4
        if abs(p)<1.e-280: raise ArithmeticError('Tail pole')
        p=k*(-2*k+d1+2)+d3-a*c/p
    if inv==1:
        if abs(d3)<1.e-280: raise ArithmeticError('Head pole')
        p-=d0*d4/d3
    return p

def direct(m,N):
    def equations(x):
        z=complex(*x)
        A=qnm.angular.sep_const_closest(4+0j,-2,.68*z,2,12)
        r=fraction(z,N,m-220,A)
        return r.real,r.imag
    z0=START[m]
    res=root(equations,[z0.real,z0.imag],method='hybr',tol=1.e-11)
    return complex(*res.x),res.nfev,int(res.success),np.linalg.norm(res.fun)

def bench():
    keys=[(m,N) for m in START for N in CUTS]
    # All warm-up solves outside the timed interval. No frequency memoization.
    for m,N in keys: direct(m,N)
    jobs=[]
    order=np.random.default_rng(72636)
    for rep in range(1,REPS+1):
        for j in order.permutation(len(keys)):
            m,N=keys[j]
            t=time.perf_counter_ns()
            z,n,ok,residual=direct(m,N)
            elapsed=(time.perf_counter_ns()-t)/1.e6
            jobs.append(dict(mode=m,N=N,rep=rep,ms=elapsed,nfev=n,ok=ok,residual=residual,z_real=z.real,z_imag=z.imag))
    save(DATA/'timings.csv',jobs)
    refs={m:reference(m) for m in (220,221,222)}
    save(DATA/'roots.csv',[dict(mode=m,z_real=z.real,z_imag=z.imag,f_hz=physical(z)[0],tau_ms=physical(z)[1]) for m,z in refs.items()])
    output=[]
    for m,N in keys:
        runs=[r for r in jobs if (r['mode'],r['N'])==(m,N)]
        r=runs[0]
        z=complex(r['z_real'],r['z_imag'])
        assert all(abs(z-complex(x['z_real'],x['z_imag']))<1e-12 for x in runs)
        compare=solve_info(START[m],N,inversion=m-220)[0]
        assert abs(z-compare)<1e-9,(z,compare)
        lo,mid,hi=np.percentile([r['ms'] for r in runs],[25,50,75])
        f,tau=physical(z)
        row=dict(mode=m,N=N,rows=N+1,nfev=r['nfev'],repeats=len(runs),median_ms=mid,q25_ms=lo,q75_ms=hi,
           rel_error=abs(z-refs[m])/abs(refs[m]),z_real=z.real,z_imag=z.imag,f_hz=f,tau_ms=tau,
           all_converged=int(all(x['ok'] and x['residual']<1e-8 for x in runs)),nearest=min(refs,key=lambda k:abs(refs[k]-z)))
        output.append(row)
        print(m,N,round(mid,4),'ms',row['rel_error'],row['all_converged'],row['nearest'])
    save(DATA/'classical.csv',output)
    cpu=next((x.split(':',1)[1].strip() for x in Path('/proc/cpuinfo').read_text().splitlines() if x.startswith('model name')), 'unreported') if Path('/proc/cpuinfo').exists() else 'unreported'
    (DATA/'platform.txt').write_text(f'CPU reported by host: {cpu}\n{platform.system()} {platform.machine()}\nPython {sys.version}\n',encoding='utf-8')

if __name__=='__main__':bench()
