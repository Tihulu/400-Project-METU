"""Exact one-plaquette vacuum split. All proof steps use Python integers or fractions.

The trial generator only finds polynomials. The proof verifies those polynomials
on the whole continuous interval. No spin cutoff enters the conclusion.
"""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import csv

# Integer polynomials, coefficients in ascending powers of y = cos(theta).
def add(*polys):
    out = [0]*max(map(len,polys))
    for p in polys:
        for i,c in enumerate(p):
            out[i] += c
    return out

def mul(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        if c:
            for j,d in enumerate(b):
                out[i+j] += c*d
    return out

def scale(a,s):
    return [s*t for t in a]

def derivative(a):
    return [i*a[i] for i in range(1,len(a))] or [0]

def wronskian(a,b):
    return add(mul(derivative(a),b),scale(mul(a,derivative(b)),-1))

def bernstein(a,d):
    """Returns d! times the Bernstein coefficients on [-1,1] at degree d."""
    if d < len(a)-1:
        raise ValueError("Insufficient degree")
    # Shift y = 2t - 1, then use t^j = sum_i C(i,j)/C(d,j) B_{i,d}.
    shifted = []
    for j in range(len(a)):
        t = sum((-1)**(k-j)*comb(k,j)*a[k] for k in range(j,len(a)))
        shifted.append((t<<j)*factorial(j)*factorial(d-j))
    return [sum(comb(i,j)*c for j,c in enumerate(shifted[:i+1]))
            for i in range(d+1)]

def ratio_range(num,den):
    """Prove denominator positivity and enclose the quotient by convexity."""
    d=max(len(num),len(den))-1
    a,b=bernstein(num,d),bernstein(den,d)
    if min(b)<=0:
        raise ArithmeticError("Denominator positivity not proved")
    ratios=[Q(c,e) for c,e in zip(a,b)]
    return min(ratios), max(ratios)

def apply_h(a,x):
    """2pq times h for positive rational x=p/q."""
    p,q=x.numerator,x.denominator
    out=[0]*(len(a)+1)
    for n,c in enumerate(a):
        out[n]+=p*p*n*(n+2)*c
        if n>=2:
            out[n-2]-=p*p*n*(n-1)*c
        out[n+1]-=4*q*q*c
    return out

def verify(x,phi,psi):
    """Check a pair of integer trial functions independently of their origin."""
    x=Q(x)
    if x<=0:
        raise ValueError("x must be positive")
    unit=2*x.numerator*x.denominator
    a,b=apply_h(phi,x),apply_h(psi,x)
    lo,hi=ratio_range(a,phi)  # certifies phi > 0
    w=wronskian(psi,phi)
    den=mul(phi,w)
    num=add(mul(phi,wronskian(b,phi)),scale(mul(psi,wronskian(a,phi)),-1),
            scale(mul(a,w),-1))
    u,v=ratio_range(num,den)  # certifies z=W/phi^2 > 0
    return tuple(t/unit for t in (lo,hi,u,v,u-(hi-lo),v+(hi-lo)))

def trial(x,index,degree,bits):
    """Seed only. Find two Ritz polynomials in the character basis by bisection."""
    p,q=x.numerator,x.denominator
    off=2*q*q
    grid=1<<bits
    ds=[p*p*n*(n+2)*grid for n in range(degree+1)]
    a=off*grid
    lo,hi=-2*a-1,ds[-1]+2*a+1
    while hi-lo>1:
        m=(lo+hi)//2
        # Signs of consecutive principal minors. Ignore intermediate zeroes.
        prev,cur,sign,changes=0,1,1,0
        for d in ds:
            prev,cur=cur,(d-m)*cur-a*a*prev
            if cur and (cur>0)!=(sign>0):
                sign=-sign
                changes+=1
        if changes<=index:
            lo=m
        else:
            hi=m
    # Backward recurrence, fixed precision for the trial only.
    c=[0]*(degree+2)
    c[degree]=grid
    for n in range(degree,0,-1):
        c[n-1]=((ds[n]-lo)*c[n])//a - c[n+1]
    norm=max(map(abs,c))
    prev,cur=[0],[1]
    out=[0]
    for cn in c[:-1]:
        out=add(out,scale(cur,(cn*grid)//norm))
        prev,cur=cur,add([0]+scale(cur,2),scale(prev,-1))
    return out

def certify(x,degree=32,bits=192):
    x=Q(x)
    if x<=0 or degree<1 or bits<1:
        raise ValueError("Require x>0, degree>=1, bits>=1")
    return verify(x,trial(x,0,degree,bits),trial(x,1,degree,bits))

def outward(value,up=False,digits=12):
    """Decimal with directed rounding from a rational, also for negative inputs."""
    factor=10**digits
    n= -((-value*factor)//1) if up else (value*factor)//1
    i,f=divmod(abs(n),factor)
    return ('-' if n<0 else '')+str(i)+'.'+str(f).zfill(digits)

def run():
    with (Path(__file__).parent/'certificate.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['x','trial_degree','trial_bits','R_min_lower','R_max_upper',
                      'osc_R_upper','reference_gap_lower','reference_gap_upper',
                      'a_gap_lower','a_gap_upper'])
        for x0,deg,bits in [('0.125',64,320),('0.25',40,224),('0.5',32,192),
                            ('1',24,160),('2',20,128),('4',16,128),('6',16,128),
                            ('10',16,128)]:
            lo,hi,u,v,g,h=certify(x0,deg,bits)
            if g<=0:
                raise ArithmeticError('No positive lower bound at '+x0)
            out.writerow([x0,deg,bits,outward(lo),outward(hi,True),outward(hi-lo,True),
                          outward(u),outward(v,True),outward(g),outward(h,True)])

if __name__=='__main__':
    run()
