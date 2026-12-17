"""Chebyshev trial coordinate controls. Matrices and trial evaluations use no spectral solution."""
from compare import np,lru_cache,reference,SPINS,start,DATA,pd
from operators import angular,radial,nodes,root_solve
from numpy.polynomial import chebyshev as cheb
METHODS=['nodal','orthogonal','scaled','integral']
@lru_cache(None)
def tables(n,method):
    # Right bases are evaluated via exact polynomial differentiation in coefficient space.
    x=nodes(n)[0]; eye=np.eye(n)
    V=cheb.chebvander(x,n-1)
    if method=='orthogonal':
        coeff=eye*np.sqrt(2/n);coeff[0,0]=1/np.sqrt(n)
    elif method=='scaled':
        coeff=eye/np.maximum(np.arange(n),1)**2
    elif method=='integral':
        coeff=eye.copy()
        coeff[:,2:]=cheb.chebint(np.eye(n-2),m=2,axis=0)
        coeff[:2,2:]=0
    else: raise ValueError(method)
    return tuple(V[:,:n-j]@cheb.chebder(coeff,m=j,axis=0) for j in [0,1,2])
def coeffs(z,a,lam,n,tilt=.85):
    # This is the same transformed exterior equation as operators.radial.
    x=nodes(n)[0];t=(x+1)*.5
    q=.4; s=-1
    rp=1+np.sqrt(1-a*a-q*q); c=rp*(1+1j*tilt)
    r=rp+c*(1-t)/t
    dt=-t*t/c; ddt=2*t**3/c**2
    delta=(r-rp)*(r-2+rp)
    xi=2*z*q*q/(1-q*q)
    K=2*a-(r*r+a*a)*z-xi*delta
    dr=-s*2*z*q/(1-q*q)
    R=dr*(r-q*q)+1.5j/q; h=R+1j*s*lam
    A=delta*h
    B=((1-3*s)*(r-1)+2j*K)*h-delta*dr
    C=-h*(R*R+lam*lam)
    k=1j*(2*z+xi);p=4j*z
    y=r-2+rp;g=k+p/y
    return (A*(g**2-p/y**2)+B*g+C,2*(A*ddt+(2*A*g+B)*dt),4*A*dt**2)
def operator(method,z,a,u,n):
    if method=='nodal':return radial(z,a,.4,-1,u,n,.85)
    T=sum(b[:,None]*v for b,v in zip(coeffs(z,a,u,n),tables(n,method)))
    return T/np.linalg.norm(T,axis=1)[:,None]
def atfreq(z,a,sg,n,method,l=13):
    return operator(method,z,a,angular(z,a,.4,-1,sg,l),n)
def roots(a,sg,n,method,z0,l=13):
    def res(z):
        A=atfreq(z,a,sg,n,method,l)
        i=n//2
        old=A[i].copy()
        A[i]=np.eye(n)[i] if method=='nodal' else tables(n,method)[0][i]
        return old@np.linalg.solve(A,np.eye(n)[i])
    return root_solve(res,z0)
def measure(method,A):
    n=len(A)
    _,sv,V=np.linalg.svd(A)
    overlap=abs(V[-1].sum())**2/n if method=='nodal' else abs(V[-1,0])**2
    return sv[-1],sv[-2],overlap,sv[0]
def run():
    t=reference();out=[];freq=[]
    for a in SPINS:
      for sg in (1,-1):
        z,_=t[a,sg]
        for n in (8,16,32,64,128,256):
          for m in METHODS:
            for shift in (0.,.01):
                w=z*(1+shift);A=atfreq(w,a,sg,n,m)
                sv,second,weight,top=measure(m,A)
                sigma=second if shift==0 else sv
                x=sigma/np.sqrt(n)
                floor=np.pi/(4*np.arcsin(x))
                out.append(dict(method=m,spin=a,sign=sg,n=n,shift=shift,smallest=sv,next_sv=second,top=top,
                    overlap=weight,x=x,floor=floor,cx_floor=floor*2*n*(n-1)))
            if n<=64:
                z0=start('K',sg)[0]
                r,k,ok,err=roots(a,sg,n,m,z0)
                freq.append(dict(method=m,spin=a,sign=sg,n=n,re=r.real,im=r.imag,calls=k,ok=ok,residual=err,rel=abs(r-z)/abs(z),hit=int(ok and abs(r-z)/abs(z)<=.01)))
    d=pd.DataFrame(out);d.to_csv(DATA/'basis_scan.csv',index=False)
    f=pd.DataFrame(freq);f.to_csv(DATA/'basis_roots.csv',index=False)
    print(d.groupby(['shift','method','n'])[['x','overlap','cx_floor']].median().to_string())
    print(f.groupby(['method','n']).agg(hits=('hit','sum'),med=('rel','median'),worst=('rel','max')))
if __name__=='__main__':run()
