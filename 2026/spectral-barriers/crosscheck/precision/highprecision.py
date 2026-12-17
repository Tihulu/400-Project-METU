"""Recompute the original radial probes without importing the earlier solver."""
import csv, math, sys
from pathlib import Path
from multiprocessing import Pool
import mpmath as mp
BASE = Path(__file__).resolve().parent

def angular(z, branch):
    """Polynomial eigenproblem on the quotient by T_13(x), s=-1, ell=m=2."""
    n=13
    q=a=mp.mpf('0.4')
    # Multiplication by x in Chebyshev coefficients. T_n vanishes on the grid.
    X=mp.zeros(n); D=mp.zeros(n); I=mp.eye(n)
    X[1,0]=1
    for k in range(1,n):
        X[k-1,k]=mp.mpf('0.5')
        if k+1<n: X[k+1,k]=mp.mpf('0.5')
        for h in range(k-1,-1,-2): D[h,k]=k if h==0 else 2*k
    J=-3*I/(2*q)+2*a*z*q*X/(1-q*q)
    F=a*z*(1+q*q)/(1-q*q)
    # Combine the two regular pole factors analytically before differentiation.
    G=1j*((I+X)*(F*I-D)-4*I)
    H=1j*((X-I)*(D+F*I)+I)
    A=mp.zeros(2*n)
    A[:n,:n]=J; A[n:,n:]=-J; A[:n,n:]=G; A[n:,:n]=H
    values=mp.eig(A,left=False,right=False)
    return min(values,key=lambda v:abs(v-branch*mp.mpf('4.25')))

def radial(z,lam,n):
    """Apply the unmultiplied radial equation to each orthonormal cosine mode."""
    a=q=mp.mpf('0.4'); eta=mp.mpf('0.85')
    gap=mp.sqrt(1-a*a-q*q)
    rp,rm=1+gap,1-gap
    c=rp*(1+1j*eta)
    xi=2*z*q*q/(1-q*q)
    def xmap(r): return 2*c/(r-rp+c)-1
    def phase(r): return 1j*((2*z+xi)*r+4*z*mp.log(r-rm))
    def R(r): return 2*z*q*(r-q*q)/(1-q*q)+3j/(2*q)
    mat=mp.zeros(n)
    for i in range(n):
        theta=mp.pi*(2*i+1)/(2*n)
        x=mp.cos(theta); u=mp.sin(theta)
        r=rp+c*(1-x)/(1+x)
        delta=r*r-2*r+a*a+q*q
        K=2*a-(r*r+a*a)*z
        B=(4*(r-1)+2j*K)/delta-2j*xi-mp.diff(R,r)/(R(r)-1j*lam)
        C=-(R(r)**2+lam**2)/delta
        xp=mp.diff(xmap,r); xpp=mp.diff(xmap,r,2)
        gp=mp.diff(phase,r); gpp=mp.diff(phase,r,2)
        row=[]
        for k in range(n):
            f=mp.cos(k*theta)
            dx=k*mp.sin(k*theta)/u
            dxx=(x*dx-k*k*f)/(u*u)
            first=dx*xp+gp*f
            second=dxx*xp*xp+dx*xpp+2*gp*dx*xp+(gpp+gp**2)*f
            row.append((second+B*first+C*f)*mp.sqrt(mp.mpf(2 if k else 1)/n))
        norm=mp.norm(row)
        for k in range(n): mat[i,k]=row[k]/norm
    return mat

def runjob(args):
    sg,offset,dps,sizes=args
    mp.mp.dps=dps
    with (BASE/'frequencies.csv').open() as f:
        freq=next(x for x in csv.DictReader(f) if x['source']=='extra_kn' and int(x['sign'])==sg)
    z=mp.mpc(freq['re'],freq['im'])*(1+mp.mpf(offset))
    lam=angular(z,sg)
    result=[]
    print('angular',sg,offset,dps,mp.nstr(lam,17),flush=True)
    for n in sizes:
        A=radial(z,lam,n)
        sv=mp.svd_c(A,compute_uv=False)
        smallest,second=sv[n-1],sv[n-2]
        probe=smallest if float(offset) else second
        with (BASE/'baseline.csv').open() as f:
            base=next(r for r in csv.DictReader(f) if int(r['sign'])==sg and int(r['n'])==n and r['shift']==offset)
        rel=abs(probe/mp.mpf(base['probe_sv'])-1)
        x=probe/mp.sqrt(n)
        d=(1-1/mp.sqrt(2))/mp.asin(x)
        row={'sign':sg,'shift':offset,'dps':dps,'n':n,'z_re':z.real,'z_im':z.imag,'lam_re':lam.real,'lam_im':lam.imag,
             'smallest':smallest,'second':second,'probe_sv':probe,'normalized_probe':x,'degree_floor':d,
             'baseline_minimum':base['smallest'],'baseline_probe':base['probe_sv'],'rel_probe_difference':rel}
        result.append({k:mp.nstr(v,32) if isinstance(v,mp.mpf) else v for k,v in row.items()})
        print(sg,offset,dps,n,mp.nstr(smallest,9),mp.nstr(second,9),mp.nstr(rel,7),flush=True)
        assert rel<mp.mpf('1e-8')
    return result

def main():
    jobs=[(s,h,55,[8,16,32,64]) for s in (1,-1) for h in ('0.0','0.01')]
    with Pool(4) as pool:
        result=sum(pool.map(runjob,jobs),[])
    with (BASE/'results.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=result[0].keys());writer.writeheader();writer.writerows(result)
    print('Maximum relative probe discrepancy',max(float(r['rel_probe_difference']) for r in result))
if __name__=='__main__':main()
