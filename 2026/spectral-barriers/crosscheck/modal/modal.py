"""Chebyshev trial functions and ultraspherical C(2) residual projection for the regular Kerr-Newman radial variable."""
from operators import angular
from functools import lru_cache
import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.linalg import solve_banded
from scipy.sparse import diags
from scipy.optimize import root
import time, pandas as pd
from pathlib import Path
DATA=Path(__file__).parent/'data'
SPINS=[.20,.30,.35,.40,.45,.50]
Q=.4
def poly(z,a,lam,tilt=.85):
    # Polynomials in t = (1+x)/2, with bars denoting removed t poles.
    s=-1; q=Q
    t=P([0,1]); rp=1+np.sqrt(1-a*a-q*q); rm=2-rp
    c=rp*(1+1j*tilt)
    F=c*(1-t);Y=F+(rp-rm)*t;r=F+rp*t; D=F*Y
    xi=2*z*q*q/(1-q*q)
    K=2*a*t*t-(r*r+a*a*t*t)*z-xi*D
    dr=-s*2*z*q/(1-q*q)
    R=dr*(r-q*q*t)+1.5j/q*t; h=R+1j*s*lam*t
    A=D*h
    B=((1-3*s)*(r-t)*t+2j*K)*h-D*dr*t
    C=-h*(R*R+lam*lam*t*t)
    k=1j*(2*z+xi);p=4j*z
    G=k*Y+p*t
    a2=4*A*t*t*Y/c**2
    a1=4*A*t*Y/c**2-2*(2*A*G+B*Y)/c
    num=F*h*(G*G-p*t*t)+B*G+C*Y
    # The outgoing prefactor makes the t^0,t^1 coefficients vanish.
    assert abs(num.coef[:2]).max()<1.e-9, num
    a0=P(num.coef[2:])
    return [p(P([.5,.5])).coef for p in (a2,a1,a0)]
LOW,UP=4,8
def dense(ab):
    A=np.zeros((ab.shape[1],ab.shape[1]),complex)
    k,j=np.nonzero(ab)
    A[k+j-UP,j]=ab[k,j]
    return A
@lru_cache(None)
def basis(n):
    k=np.arange(n+8)
    X=diags([(k[:-1]+1)/(2*(k[:-1]+2)),(k[1:]+3)/(2*(k[1:]+2))],[-1,1]).tocsr()
    S0=diags([np.where(k==0,1.,.5),-.5*np.ones(len(k)-2)],[0,2])
    S1=diags([1./(1+k),-1./(1+k[2:])],[0,2])
    d2=diags(2.*k[2:],2)
    d1=S1@diags(k[1:]*1.,1)
    d0=S1@S0
    out=[]
    for d,degree in zip((d2,d1,d0),(6,5,2)):
        powers=[]
        for _ in range(degree+1):
            A=d.tocsr()[:n,:n].tocoo()
            ab=np.zeros((1+LOW+UP,n))
            ab[UP+A.row-A.col,A.col]=A.data
            powers.append(ab)
            d=X@d
        out.append(np.array(powers))
    return out
@lru_cache(None)
def bandpos(n):
    k,j=np.indices((1+LOW+UP,n))
    keep=(k+j>=UP)&(k+j<UP+n)
    return k[keep], j[keep], (k+j-UP)[keep]
def band(z,a,lam,n,tilt=.85):
    coeff=poly(z,a,lam,tilt)
    ab=sum(np.tensordot(c,B[:len(c)],1) for c,B in zip(coeff,basis(n)))
    k,j,i=bandpos(n)
    norm=np.sqrt(np.bincount(i,weights=abs(ab[k,j])**2,minlength=n))
    ab[k,j]/=norm[i]
    return ab
def mat(z,a,lam,n,tilt=.85):
    return dense(band(z,a,lam,n,tilt))
def residual(z,a,sg,n,tilt=.85,l=13):
    lam=angular(z,a,Q,-1,sg,l)
    ab=band(z,a,lam,n,tilt)
    j=np.arange(min(n,UP+1))
    row=ab[UP-j,j]
    ab[UP-j,j]=0;ab[UP,0]=1
    e=np.zeros(n);e[0]=1
    v=solve_banded((LOW,UP),ab,e)
    return row@v[j]
def solve(z0,a,sg,n,tilt=.85,l=13):
    def f(t):
        val=residual(complex(*t),a,sg,n,tilt,l)
        return val.real,val.imag
    r=root(f,[z0.real,z0.imag],tol=1e-10)
    return complex(*r.x),bool(r.success),np.linalg.norm(r.fun),r.nfev
def refs():
    df=pd.concat([pd.read_csv(DATA/name) for name in ['kn.csv','extra_kn.csv']])
    return {(r.a,r.b):(complex(r.re,r.im),complex(r.lam_re,r.lam_im)) for r in df.query('n==64 and s==-1').itertuples()}

def run():
    roots=[];scale=[]
    # Blind solve from inherited common starts. No reference data in the root loop.
    for a in SPINS:
      for sg in (1,-1):
        for tilt in (.85,.50):
          for n in (8,16,32,64,128,256):
            z0=.44-.09j if sg==1 else .54-.09j
            l=13
            st=time.perf_counter_ns()
            z,ok,res,ne=solve(z0,a,sg,n,tilt,l)
            lam=angular(z,a,Q,-1,sg,l)
            elapsed=(time.perf_counter_ns()-st)/1.e6
            roots.append(dict(spin=a,sign=sg,n=n,l=l,tilt=tilt,re=z.real,im=z.imag,lr=lam.real,li=lam.imag,
                              success=ok,residual=res,calls=ne,ms=elapsed))
    table=refs()
    for x in roots:
        a=x['spin'];sg=x['sign'];n=x['n'];tilt=x['tilt']
        z,u=table[a,sg]
        x['zerr']=abs(z-complex(x['re'],x['im']))/abs(z)
        x['lerr']=abs(u-complex(x['lr'],x['li']))/abs(u)
        x['hit']=int(x['success'] and max(x['zerr'],x['lerr'])<=.01)
        if tilt!=.85: continue
        for frac in [0.,.01]:
            w=z*(1+frac)
            lam=angular(w,a,Q,-1,sg,13)
            ab=band(w,a,lam,n,tilt)
            T=dense(ab)
            sv=np.linalg.svd(T,compute_uv=False)
            sigma=sv[-1] if frac else sv[-2]
            alpha_diag=np.amax(abs(ab),axis=1).sum()
            d=(1-1/np.sqrt(2))/np.arcsin(sigma/np.sqrt(n))
            scale.append(dict(spin=a,sign=sg,n=n,shift=frac,smallest=sv[-1],next_sv=sv[-2],
                        probe_sv=sigma,x=sigma/np.sqrt(n),degree_floor=d,cx_floor=d*2*n*(n-1),
                        alpha_diag=alpha_diag,x_diag=sigma/alpha_diag))
    d=pd.DataFrame(roots)
    d.to_csv(DATA/'modal_roots.csv',index=False)
    print(d.groupby(['tilt','n']).agg(hits=('hit','sum'),med_ms=('ms','median'),worst=('zerr','max'),worst_l=('lerr','max')))
    print(d.query("hit==0").to_string(index=False))
    s=pd.DataFrame(scale);s.to_csv(DATA/'modal_scaling.csv',index=False)
    print(s.groupby(['shift','n']).median().to_string())
if __name__=='__main__':run()
