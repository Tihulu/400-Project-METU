"""Kerr-Newman radial and angular collocation from arXiv:2610.07142, M=1, m=l=2."""
from study import *
from scipy.linalg import eigvals, solve
@lru_cache(None)
def nodes(n):
    k=np.arange(n); theta=np.pi*(k+.5)/n; x=np.cos(theta)
    w=(-1.)**k*np.sin(theta)
    D=(w[None,:]/w[:,None])/(x[:,None]-x[None,:]+np.eye(n))
    D-=np.diag(D.sum(axis=1))
    return x,D

def angular_matrix(z,a,q,s,b,l):
    x,D=nodes(l);u=np.sqrt(1-x*x)
    t=-1.5/q-s*2*a*z*q*x/(1-q*q)
    W=1.5*x/u+s*(2/u-a*z*(1+q*q)*u/(1-q*q))
    off=[]
    for j in (2,1):
        p=(abs(s*2+j)+.5)/2; v=(abs(s*2-j)+.5)/2
        ratio=((1-x)/(1+x))**(s*(1 if j==2 else -1)*.5)
        off.append(1j*ratio[:,None]*(-u[:,None]*D+np.diag(u*(p/(1-x)-v/(1+x))+(1 if j==2 else -1)*W)))
    A=np.block([[np.diag(t),off[0]],[off[1],-np.diag(t)]])
    return A

def angular(z,a,q,s,b,l):
    A=angular_matrix(z,a,q,s,b,l)
    roots=eigvals(A,check_finite=False)
    return min(roots,key=lambda h:abs(h-b*np.sqrt(4+2.25/q**2)))

def radial(z,a,q,s,lam,n,tilt):
    x,D=nodes(n); t=(x+1)*.5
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
    # r-r_minus has no zero on the exterior contour
    y=r-2+rp
    g=k+p/y
    T=(4*A*dt**2)[:,None]*(D@D)+(2*(A*ddt+(2*A*g+B)*dt))[:,None]*D+np.diag(A*(g**2-p/y**2)+B*g+C)
    return T/np.linalg.norm(T,axis=1)[:,None]
def residual(z,a,q,s,b,n,l,tilt):
    lam=angular(z,a,q,s,b,l)
    T=radial(z,a,q,s,lam,n,tilt)
    j=n//2
    col=np.eye(n)[:,j]
    T0=T[j].copy();T[j]=col
    v=solve(T,col,check_finite=False)
    return T0@v
def knroot(a,q,s,b,n,l,tilt,guess):
    return root_solve(lambda z:residual(z,a,q,s,b,n,l,tilt),guess)
if __name__=='__main__':
    for s in (1,-1):
        for b in (1,-1):
            z=.38-.09j if b==1 else .48-.095j
            for a in (0.,.1,.2,.3,.4,.5):
                z,ne,ok,res=knroot(a,.4,s,b,40,9,.5,z)
                print(s,b,a,z,ne,ok,res,angular(z,a,.4,s,b,9))
