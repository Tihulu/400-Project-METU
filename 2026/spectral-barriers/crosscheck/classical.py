"""Banded classical reference using frequency-independent short interpolation tables."""
from trial import *
from transfer import NEW
from operators import angular,root_solve
from modal.modal import bandpos,LOW,UP
from scipy.linalg import solve_banded
import time
def fastband(z,a,u,n):
    t=(nodes(7)[0]+1)/2
    rp=1+np.sqrt(.84-a*a)
    Y=rp*(1+.85j)*(1-t)+(2*rp-2)*t
    polys=coeffs(z,a,u,7)
    ab=sum(np.tensordot(v*t*Y,B,1) for v,B in zip(polys[::-1],modal_tables(n)))
    k,j,i=bandpos(n)
    norm=np.sqrt(np.bincount(i,weights=abs(ab[k,j])**2,minlength=n))
    ab[k,j]/=norm[i]
    return ab
def residual(z,a,u,n):
    ab=fastband(z,a,u,n)
    j=np.arange(min(n,UP+1))
    row=ab[UP-j,j]
    ab[UP-j,j]=0;ab[UP,0]=1
    e=np.zeros(n);e[0]=1
    v=solve_banded((LOW,UP),ab,e)
    return row@v[j]
def benchmark():
    t=pd.read_csv(DATA/'transfer_ref.csv').query("n==64").set_index(['spin','sign'])
    records=[]
    for a in NEW:
      for sg in (1,-1):
        for n,l in [(8,4),(16,8),(32,13),(64,13),(128,13),(256,13)]:
            z0=start('K',sg)[0]
            for rep in range(6):
                ts=time.perf_counter_ns()
                root,k,ok,err=root_solve(lambda z:residual(z,a,angular(z,a,.4,-1,sg,l),n),z0)
                lam=angular(root,a,.4,-1,sg,l)
                dt=(time.perf_counter_ns()-ts)/1e6
                if rep:
                    d=t.loc[a,sg]
                    Z=complex(d.re,d.im);U=complex(d.lr,d.li)
                    f=abs(root-Z)/abs(Z);v=abs(lam-U)/abs(U)
                    records.append(dict(spin=a,sign=sg,n=n,l=l,rep=rep,ms=dt,re=root.real,im=root.imag,lr=lam.real,li=lam.imag,success=ok,calls=k,resid=err,freq_err=f,lambda_err=v,hit=int(ok and max(f,v)<=.01)))
    d=pd.DataFrame(records)
    d.to_csv(DATA/'classical.csv',index=False)
    print(d.groupby('n').agg(hits=('hit','sum'),med_ms=('ms','median'),worst=('freq_err','max'),worst_l=('lambda_err','max')))
if __name__=='__main__':benchmark()
