"""Local classical control with the same four-dimensional row-normalized T and initial frequencies."""
from optimize import ROOT,START,save
from ringdown import SPIN,block,variational,physical,classical
from scipy.optimize import root
import time, numpy as np
OUT=ROOT/'replication'
def determinant(z0):
    def equations(x):
        d=np.linalg.det(block(complex(x[0],-x[1]),SPIN))
        return [d.real,d.imag]
    res=root(equations,[z0.real,-z0.imag],method='hybr',tol=1e-12)
    if not res.success or np.linalg.norm(res.fun)>1e-11:raise ArithmeticError(res)
    return complex(res.x[0],-res.x[1]),res.nfev

def bfgs(z0):
    z,_,_,res,_=variational(SPIN,z0)
    if not res.success:raise ArithmeticError(res)
    return z,res.nfev

def main():
    OUT.mkdir(exist_ok=True)
    rows=[];summary=[]
    for mode,guess in START.items():
        methods=[determinant,bfgs]
        for fn in methods:fn(guess)
        for i in range(20):
            for fn in methods[::1 if i%2==0 else -1]:
                block.cache_clear()
                t0=time.perf_counter_ns()
                z,n=fn(guess)
                elapsed=(time.perf_counter_ns()-t0)/1e6
                f,g,t=physical(z)
                rows.append(dict(mode=mode,method=fn.__name__,repeat=i+1,ms=elapsed,nfev=n,
                                 u=z.real,v=-z.imag,f=f,tau=t))
    for mode in START:
        ref=classical(SPIN,mode-220)
        for fn in methods:
            a=[r for r in rows if r['mode']==mode and r['method']==fn.__name__]
            assert len(set((r['u'],r['v'],r['nfev']) for r in a))==1
            r=a[0]
            lo,mid,hi=np.quantile([h['ms'] for h in a],[.25,.5,.75])
            e=abs(complex(r['u'],-r['v'])-ref)
            summary.append(dict(mode=mode,method=fn.__name__,n=len(a),median_ms=mid,q25_ms=lo,
                                q75_ms=hi,nfev=r['nfev'],abs_error=e,f=r['f'],tau=r['tau']))
    save(OUT/'timings.csv',rows)
    save(OUT/'classical.csv',summary)
if __name__=='__main__':main()
