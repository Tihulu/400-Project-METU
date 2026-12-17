"""Coupled black-hole perturbation benchmark: RN and Schwarzschild dCS.
All calculations are classical or ideal Born-count simulations, no circuits or QPU.
Equations: Leaver (1990), Molina et al. (2010) Eq. 2.8-2.9.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[k]='1'
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.linalg import svd, eigvalsh
from scipy.optimize import root
from math import comb, log1p, log, ceil, sqrt
from pathlib import Path
import time, csv, platform, sys
from functools import lru_cache

HERE=Path(__file__).parent
DATA=HERE/'data'
DATA.mkdir(exist_ok=True)
L=6; START={'g':.36-.09j,'s':.50-.10j}
BUDGET=1566720
RADII=.012*.78**np.arange(10)
OFFSETS=[0j]+[complex(x,y) for x in (-1,0,1) for y in (-1,0,1) if (x,y)!=(0,0)]
FIXED=np.full(10,BUDGET//90,dtype=int)
wg=1.5**np.arange(10); STAGED=np.floor(BUDGET/9*wg/wg.sum()).astype(int)
STAGED[-1]+=BUDGET//9-STAGED.sum()
BETA=100.
def save(name,rows):
    rows=list(rows)
    with (DATA/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def rn_coeff(z,Q,N):
    # Leaver's units R=r/(2M), rho=-2i M omega, Q_scaled=Qphysical/(2M).
    rm=(1-np.sqrt(1-Q**2))/2
    rp=1-rm; rho=-2j*z; b=rho*rp**2/(rp-rm)
    n=np.arange(N+1)
    a=(n*n+2*(b+1)*n+2*b+1)*rp
    B=(-2+rm)*n*n+(-2-2*b*(2-rm)-4*rho*rp**2+6*rm)*n+(-2*rho*rho*rp**3-4*rho*rp**2*(1+b)-2*b*b*(2-1/rp)-rp*L-(3-2*b)*rm)
    c=(1+rm)*n*n+(2*rho*rp*(1+2*rm)+2*b*(1+rm)-10*rm)*n+(rho*rp*(2-12*rm+(rho+2*b)*(1+2*rm))-1-2*b*(1+3*rm)+b*b*(16+8*rm-(15-38*rm+26*rm**2)/rp**3)+(L+13)*rm)
    d=(-n*n+2*(3-rho-b)*n-(9+4*rho*b-6*b-6*rho))*rm
    return a,B,c,d

def rn_matrix(z,Q,rows):
    a,b,c,d=rn_coeff(z,Q,rows-1)
    # q eigenvalues Leaver Eq 1: (3±sqrt(9+4(Q/M)^2(l-1)(l+2)))/2
    C=np.array([[3,Q*sqrt(L-2)],[Q*sqrt(L-2),0]],float)
    I=sparse.eye(2,format='csc')
    J=sparse.diags([np.ones(rows),-np.ones(rows-1)],[0,-1],format='csc')
    A=sparse.diags([a[:-1],b,c[1:],d[2:]],[1,0,-1,-2],format='csc')
    return (sparse.kron(A,I)+sparse.kron(J,C)).tocsc()

def rn_resid(z,Q,rows,branch):
    a,b,c,d=rn_coeff(z,Q,rows-1)
    q=(3+(1 if branch=='g' else -1)*sqrt(9+4*Q**2*(L-2)))/2
    b+=q;c-=q
    for j in range(2,rows):
        x=d[j]/c[j-1];b[j]-=x*a[j-1];c[j]-=x*b[j-1]
    p=b[-1]
    for j in range(rows-2,-1,-1): p=b[j]-a[j]*c[j+1]/p
    return p

def poly_diag(rows,power):
    return sparse.diags([(-1)**j*comb(power,j)*np.ones(rows-j) for j in range(min(power+1,rows))],[-j for j in range(min(power+1,rows))],format='csc')

@lru_cache(None)
def static_dcs(rows,beta):
    # dimensionless R=r/(2M); b=M^4 beta, alpha=1; use symmetric field rescaling.
    # After multiplication of potential by R^2/f:
    # V_g = L - 3/R ; V_s = L +1/R +9*pi*L/(b R^6)
    # V_gs = sqrt(216*pi/b)/R^3  (ell=2).
    C=np.diag([3.,-1.]); X=np.array([[0.,1.],[1.,0.]]); Y=np.diag([0.,1.])
    P=sparse.kron(poly_diag(rows,1),C)
    if np.isfinite(beta):
        P=P-sqrt(216*np.pi/beta)*sparse.kron(poly_diag(rows,3),X)-9*np.pi*L/beta*sparse.kron(poly_diag(rows,6),Y)
    return P.tocsc()

def dcs_matrix(z,rows,beta):
    a,b,c,_=rn_coeff(z,0,rows-1)
    A=sparse.diags([a[:-1],b,c[1:]],[1,0,-1],format='csc')
    return (sparse.kron(A,sparse.eye(2,format='csc'),format='csc')+static_dcs(rows,beta)).tocsc()

def rownorm(A):
    r=np.sqrt(np.asarray(abs(A).power(2).sum(axis=1)).ravel())
    assert np.all(r>0)
    return sparse.diags(1/r,format='csc')@A,r

def schur(A):
    # first coefficient block, solve tail once for two RHS
    b=A[2:,:2].toarray()
    lu=splu(A[2:,2:].tocsc())
    Y=-lu.solve(b)
    S=A[:2,:2].toarray()+A[:2,2:]@Y
    return S,Y

def root_solve(resid,start):
    def f(v):
        r=resid(complex(*v))
        return r.real,r.imag
    r=root(f,[start.real,start.imag],tol=1e-10)
    return complex(*r.x),r.nfev,bool(r.success),np.linalg.norm(r.fun)

def coupled_root(fun,start):
    # Row normalization and determinant of two-by-two Schur complement;
    # all zeros coincide with full determinant when tail invertible.
    def f(z):
        A,_=rownorm(fun(z));S,_=schur(A)
        return np.linalg.det(S)
    return root_solve(f,start)

def null_state(z,rows,beta,branch):
    A,r=rownorm(dcs_matrix(z,rows,beta))
    S,Y=schur(A)
    pivot=0 if branch=='g' else 1
    other=1-pivot
    v=np.zeros(2,dtype=complex);v[pivot]=1
    v[other]=-S[other,pivot]/S[other,other]
    w=np.concatenate([v,Y@v]);psi=w/np.linalg.norm(w)
    F=S[pivot]@v/np.linalg.norm(w)
    return A,psi,F

def pflag(z,rows,beta,branch,alpha):
    A,psi,F=null_state(z,rows,beta,branch)
    return float(abs(F/alpha)**2)

def alpha_bound(rows):
    # After row normalization, ||A||^2 <= max column support count.
    # A coefficient can enter at most 12 scalar rows with this stencil; even
    # a conservative bound of 16 supports the fixed alpha=4.
    # Conservative constant alpha=4; not previously used alpha=2.
    return 4.

def main():
    rn=[]
    for Q in (0.,.2,.4,.6,.8,.9):
      for branch,guess in [('g',.38-.09j),('e',.46-.095j+.15*Q**2)]:
        for rows in (32,64,128,256):
            z,ne,ok,res=root_solve(lambda w:rn_resid(w,Q,rows,branch),guess)
            z2,ne2,ok2,res2=coupled_root(lambda w:rn_matrix(w,Q,rows),guess)
            rn.append(dict(Q=Q,branch=branch,rows=rows,z_re=z.real,z_im=z.imag,coupled_re=z2.real,coupled_im=z2.imag,delta=abs(z-z2),nfev_scalar=ne,nfev_coupled=ne2,scalar_ok=int(ok),coupled_ok=int(ok2),residual_scalar=res,residual_coupled=res2))
    save('rn.csv',rn)
    print('RN max delta',max(x['delta'] for x in rn),flush=True)
    dcs=[]
    for rows in (16,32,64,128,256,512):
      z={'g':.37-.09j,'s':.48-.10j}
      for b in (np.inf,1000.,300.,100.,30.,10.,3.,1.):
        for br in z:
            zz,ne,ok,res=coupled_root(lambda w:dcs_matrix(w,rows,b),z[br])
            dcs.append(dict(rows=rows,beta=b,branch=br,start_re=z[br].real,start_im=z[br].imag,z_re=zz.real,z_im=zz.imag,nfev=ne,ok=int(ok),det_res=res))
            z[br]=zz
      print('dcs',rows,z,flush=True)
    save('dcs.csv',dcs)
    ref={row['branch']:complex(row['z_re'],row['z_im']) for row in dcs if row['rows']==512 and row['beta']==BETA}
    print('ref',ref,flush=True)
    # Timing: same fixed starts and BETA, no root caching. Static stencil cached (frequency independent).
    timing=[]
    for rows in (16,32,64,128,256,512,1024,2048):
      for br in START:
        fun=lambda w:dcs_matrix(w,rows,BETA)
        coupled_root(fun,START[br])
        for rep in range(15):
            t=time.perf_counter_ns();z,ne,ok,res=coupled_root(fun,START[br]);ms=(time.perf_counter_ns()-t)/1e6
            timing.append(dict(rows=rows,dimension=2*rows,branch=br,rep=rep,z_re=z.real,z_im=z.imag,nfev=ne,ok=int(ok),det_res=res,rel_err=abs(z-ref[br])/abs(ref[br]),ms=ms))
    save('timing.csv',timing)
    # SVD diagnostic: actual finite roots, algebraic norm, gap, overlap.
    spectral=[];detect=[]
    for rows in (8,16,32,64,128,256,512):
      for br in START:
        z,_,ok,res=coupled_root(lambda w:dcs_matrix(w,rows,BETA),START[br])
        A,psi,F=null_state(z,rows,BETA,br)
        U,s,Vh=svd(A.toarray(),full_matrices=False)
        v=Vh[-1,:].conj()
        # coefficient state, not field norm/observable
        spectral.append(dict(rows=rows,dimension=2*rows,branch=br,z_re=z.real,z_im=z.imag,root_error=abs(z-ref[br])/abs(ref[br]),sigma_min=s[-1],sigma_next=s[-2],norm=s[0],uniform_overlap=abs(np.vdot(np.ones(len(v))/sqrt(len(v)),v))**2,pivot_overlap=abs(v[0 if br=='g' else 1])**2,constructed_overlap=abs(np.vdot(psi,v))**2,max_col_nnz=int(np.max(np.diff(A.indptr))),nnz=A.nnz))
        for eps in (.01,.001,.0001):
          for j in range(8):
            zz=z+abs(z)*eps*np.exp(2j*np.pi*j/8)
            p=pflag(zz,rows,BETA,br,alpha_bound(rows))
            detect.append(dict(rows=rows,branch=br,relative_offset=eps,direction=j,p=p,shots95=ceil(log(.05)/log1p(-p)),inverse_sqrt_p=1/sqrt(p)))
    save('spectral.csv',spectral);save('detection.csv',detect)
    # Pilot: repeat common 3x3 count-only grid, dCS beta=100; probability is
    # cached ONLY inside classical simulator across indistinguishable trial points.
    # Timings are intentionally excluded: cache would bias runtime comparison.
    countlog=[];ends=[]
    @lru_cache(maxsize=100000)
    def sampler_oracle(z,rows,br):
        return pflag(z,rows,BETA,br,alpha_bound(rows))
    for br in START:
      for rows in (32,128):
        for pol in ('exact','fixed','staged'):
          for seed in ([0] if pol=='exact' else range(1001,1049)):
            rng=np.random.default_rng(np.random.SeedSequence([72618,0 if br=='g' else 1,rows,0 if pol=='fixed' else 1,seed]))
            z=START[br]
            for j,h in enumerate(RADII):
                shots=0 if pol=='exact' else int((FIXED if pol=='fixed' else STAGED)[j])
                probes=[z+h*w for w in OFFSETS]
                vals=[]
                for idx,zz in enumerate(probes):
                    p=sampler_oracle(zz,rows,br)
                    val=p if pol=='exact' else int(rng.binomial(shots,p))
                    vals.append(val)
                    countlog.append(dict(branch=br,rows=rows,policy=pol,seed=seed,step=j+1,probe=idx,z_re=zz.real,z_im=zz.imag,shots=shots,count=val if pol!='exact' else '',exact_p=val if pol=='exact' else '',selected=0))
                choose=int(np.argmin(vals));z=probes[choose];countlog[-9+choose]['selected']=1
            err=abs(z-ref[br])/abs(ref[br])
            nearest=min(ref,key=lambda k:abs(ref[k]-z))
            ends.append(dict(branch=br,rows=rows,policy=pol,seed=seed,z_re=z.real,z_im=z.imag,relative_error=err,nearest=nearest,hit=int(err<=.01 and nearest==br),hit01=int(err<=.001 and nearest==br),shots=0 if pol=='exact' else BUDGET))
          print('search',br,rows,pol,flush=True)
    save('counts.csv',countlog);save('endpoints.csv',ends)
    (DATA/'platform.txt').write_text(f'{platform.platform()}\nPython {sys.version}\nNumPy {np.__version__}\nSciPy {__import__("scipy").__version__}\n{next((x for x in Path("/proc/cpuinfo").read_text().splitlines() if x.startswith("model name")), "")}\n')
    print(sampler_oracle.cache_info(),flush=True)
if __name__=='__main__':main()
