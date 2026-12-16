"""Kerr s=-2, l=m=2. N is the inclusive last radial index. d counts retained rows."""
from pathlib import Path
import numpy as np
from scipy.optimize import root
import qnm
import csv

HERE=Path(__file__).resolve().parent
DATA=HERE/'data'
START={220:.50-.08j,221:.50-.24j}
MASS=68.4
TIME=MASS*4.9254909476412675e-6

def save(path,rows):
    rows=list(rows)
    with path.open('w',newline='',encoding='utf-8') as f:
        out=csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)

def recurrence(z,spin=.68,N=192,L=12):
    A=qnm.angular.sep_const_closest(4+0j,-2,spin*z,2,L)
    d0,d1,d2,d3,d4=qnm.radial.D_coeffs(z,spin,-2,2,A)
    k=np.arange(N+1,dtype=float)
    return (k+1)*(k+d0), k*(-2*k+d1+2)+d3, (k-1)*(k+d2-2)+d4

def tail(a,b,c,stop):
    pivot=b[-1]
    for k in range(len(b)-2,stop-1,-1):
        if abs(pivot)<1e-280: raise ArithmeticError('Tail pole')
        pivot=b[k]-a[k]*c[k+1]/pivot
    return pivot

def bands(z,d,N=192,spin=.68,L=12):
    if not 2<=d<=N+1:raise ValueError('Require 2 <= d <= N+1')
    a,b,c=recurrence(z,spin,N,L)
    b[d-1]=tail(a,b,c,d-1)
    a[d-1]=0.
    c[0]=0.
    norm=np.sqrt(abs(a[:d])**2+abs(b[:d])**2+abs(c[:d])**2)
    if np.any(norm==0):raise ArithmeticError('Zero row')
    return a[:d]/norm,b[:d]/norm,c[:d]/norm

def matrix(z,d,N=192,spin=.68,L=12):
    a,b,c=bands(z,d,N,spin,L)
    return np.diag(b)+np.diag(a[:-1],1)+np.diag(c[1:],-1)

def scalar(z,N=192,spin=.68,L=12,inversion=0):
    a,b,c=recurrence(z,spin,N,L)
    p=tail(a,b,c,inversion)
    if inversion==0:return p
    if inversion==1:
        if abs(b[0])<1e-280: raise ArithmeticError('Head pole')
        return p-a[0]*c[1]/b[0]
    raise ValueError('Choose inversion 0 or 1')

def solve_info(z0,N=192,spin=.68,L=12,inversion=0,tol=1.e-11):
    def equations(x):
        r=scalar(complex(x[0],x[1]),N,spin,L,inversion)
        return [r.real,r.imag]
    sol=root(equations,[z0.real,z0.imag],method='hybr',tol=tol)
    return complex(*sol.x),int(sol.nfev),bool(sol.success),float(np.linalg.norm(sol.fun))

def solve(z0,N=192,spin=.68,L=12):
    z,n,ok,resid=solve_info(z0,N,spin,L,int(-z0.imag>.16))
    if not ok or resid>1.e-8:raise ArithmeticError((z,n,ok,resid))
    return z

def reference(mode,spin=.68):
    return qnm.modes_cache(s=-2,l=2,m=2,n=mode-220)(a=spin)[0]

def physical(z):
    return z.real/(2*np.pi*TIME),1000*TIME/(-z.imag)
