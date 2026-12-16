"""Audit the fixed s=-2, l=m=2 Kerr data using only Python's standard library.

Run from the study directory or pass that directory as the sole argument.
This recomputes stored residuals and readout statistics, without rerunning
optimization or simulation. See Cook & Zalutskiy, Phys. Rev. D 90, 124021
(2014), Eqs. 31 and 52–55, https://doi.org/10.1103/PhysRevD.90.124021.
"""
import cmath
import csv
from itertools import product
from math import cos, sin, sqrt, pi, isclose
from pathlib import Path
from statistics import mean, stdev
import sys


def radial(z, a, N=192, L=12):
    """Four row-normalized radial equations at the requested cutoffs."""
    # Multiplication by cos(theta) in the spin-weighted spherical basis.
    # Retain the intermediate l=L+1 component when forming cos^2(theta).
    ell = range(2, L+1)
    def off(j):
        return (j*j-4)/(j*sqrt(4*j*j-1))
    def cosine(v, end):
        return {j: off(j)*v.get(j-1, 0) + 4*v.get(j, 0)/(j*(j+1))
                + off(j+1)*v.get(j+1, 0) for j in range(2, end+1)}

    # Fix the l=2 entry to one and iterate the other coefficients.
    c, v = a*z, {2: 1}
    for _ in range(80):
        w = cosine(v, L+1)
        w2 = cosine(w, L)
        q = {j: 4*c*w[j] + c*c*w2[j] for j in ell}
        A = 4 - q[2]
        new = {j: q[j]/(j*(j+1)-2-A) for j in range(3, L+1)}
        err = max(abs(new[j]-v.get(j, 0)) for j in new)
        v.update(new)
        if err < 2e-15:
            break
    else:
        raise ArithmeticError("Angular iteration failed")

    b = sqrt(1-a*a)
    x = (z-a)/b
    p = 1j*b*z
    d, g = 3-2j*(x+z), -1-2j*(x-z)
    h, mu = d-4, 1-2j*x
    sigma = A+(a*a-8)*z*z+p*(2*h+g-d)+(1+mu)*(2-mu)
    def upper(k): return (k+1)*(k+d)
    def diag(k): return k*(-2*k+4*p-2*h+g-d)+h*(4*p-d)-sigma
    def lower(k): return (k+h-1)*(k+h-g)
    tail = diag(N)
    for k in range(N-1, 2, -1):
        tail = diag(k)-upper(k)*lower(k+1)/tail
    rows = [[diag(0),upper(0),0,0], [lower(1),diag(1),upper(1),0],
            [0,lower(2),diag(2),upper(2)], [0,0,lower(3),tail]]
    return [[x/sqrt(sum(abs(t)**2 for t in r)) for x in r] for r in rows]


def coefficients(T):
    """Tr(T^dagger T P)/4 via the Pauli action on each basis vector."""
    for a, b in product('IXYZ', repeat=2):
        flip = 2*int(a in 'XY')+int(b in 'XY')
        sign = 2*int(a in 'YZ')+int(b in 'YZ')
        phase = 1j**((a+b).count('Y'))
        val = sum(row[i].conjugate()*row[i ^ flip] * phase
                  * (-1)**((i & sign).bit_count()) for i in range(4) for row in T)
        yield a+b, val.real/4

def residual(T, r):
    u,v,w,p,q,t = (float(r[k]) for k in 'uvwpqr')
    state = [cos(u)*cos(v), cos(u)*sin(v)*cmath.exp(1j*p),
             sin(u)*cos(w)*cmath.exp(1j*q), sin(u)*sin(w)*cmath.exp(1j*t)]
    return sum(abs(sum(x*y for x,y in zip(row,state)))**2 for row in T)


def det(T):
    """Tridiagonal determinant from leading principal minors."""
    prev, val = 1, T[0][0]
    for j in range(1,4):
        prev, val = val, T[j][j]*val - T[j][j-1]*T[j-1][j]*prev
    return val


def root(z, a):
    """Polish a zero by treating its two components as real variables."""
    h = 1e-6
    for _ in range(15):
        f = det(radial(z,a))
        if abs(f) < 1e-14:
            return z
        fx = (det(radial(z+h,a))-f)/h
        fy = (det(radial(z+1j*h,a))-f)/h
        den = fx.real*fy.imag - fx.imag*fy.real
        z -= (f.real*fy.imag-f.imag*fy.real + 1j*(fx.real*f.imag-fx.imag*f.real))/den
    raise ArithmeticError("Root polishing failed")


def audit(folder):
    def rows(name, n):
        with (folder/'data'/(name+'.csv')).open(newline='',encoding='utf8') as f:
            data = list(csv.DictReader(f))
        assert len(data) == n, (name,len(data))
        return data

    def frequency(r, suffix=''):
        return complex(float(r['u'+suffix]),-float(r['v'+suffix]))

    # Track each root from a rough Schwarzschild seed independently of the CSV.
    spins = {i/20 for i in range(19)} | {.67,.68,.69,.875}
    roots = {}
    for mode,z in enumerate([.374-.089j,.347-.274j,.301-.478j],220):
        for a in sorted(spins | {k/40 for k in range(37)}):
            z = roots[mode,a] = root(z,a)

    fits, errors, losses, coeff = {}, [], [], {}
    clock = 68.4 * 4.9254909476412675e-6
    for r in rows('modes',46):
        mode, a = int(r['mode']), float(r['spin'])
        fits[mode,a] = r
        ref,z = frequency(r,'_ref'),frequency(r,'_vqe')
        errors.append(abs(ref-roots[mode,a]))
        assert abs(z-ref) < 1e-5 and abs(abs(z-ref)-float(r['abs_error'])) < 1e-13
        for suffix, value in [('_ref',ref),('_vqe',z)]:
            vals = [value.real/(2*pi*clock),-value.imag/clock,-1000*clock/value.imag]
            for k,v in zip(['f','gamma','tau'],vals):
                assert isclose(v,float(r[k+suffix]),rel_tol=1e-11)
        T = radial(z,a)
        loss = residual(T,r)
        assert abs(loss-float(r['loss'])) < 1e-20 and loss < 1e-12
        losses.append(loss)
        if a == .68:
            for d in [0,.05]:
                coeff[mode,d] = dict(coefficients(radial(z+z.real*d,a)))
    assert set(fits) == set(product([220,221],spins)) and max(errors)<1e-10
    warnings = sum(int(r['status']) != 0 for r in fits.values())
    print(f"46 fits. Max root discrepancy {max(errors):.3g}, max squared residual {max(losses):.3g}.")
    print(f"{warnings} flagged optimizer terminations.")
    for r in rows('convergence',48):
        n,a = int(r['mode']),float(r['spin'])
        z = frequency(r)
        assert abs(det(radial(z,a,int(r['N']),int(r['L'])))) < 1e-11
        assert abs(abs(z-roots[n,a])-float(r['error'])) < 1e-10
    for r in rows('branches',2):
        distances = {n: abs(frequency(r)-roots[n,.9]) for n in [221,222]}
        for n,d in distances.items():
            assert abs(float(r['distance_'+str(n)])-d)<1e-10
        assert min(distances,key=distances.get) == {.85:222,.875:221}[float(r['start'])]
    print("48 cutoff checks. Direct spin step leads to 222, intermediate step to 221.")
    for r in rows('observations',6):
        fit = fits[int(r['mode']),.68]
        if r['mode']=='220' and r['quantity']=='gamma':
            assert float(r['low'])==189, 'See Phys. Rev. Lett. 135, 111403 p. 4.'
        for suffix in ['_ref','_vqe']:
            assert float(r['low'])<=float(fit[r['quantity']+suffix])<=float(r['high'])
    print("Both predictions lie in each of six marginal intervals for one event.")
    for r in rows('pauli',32):
        assert abs(coeff[int(r['mode']),0][r['label']]-float(r['coefficient']))<1e-12

    # Pauli parity in each joint basis, retaining single-site contributions.
    pauli, anc = {}, {}
    labels = [''.join(b) for b in product('XYZ',repeat=2)]
    for r in rows('counts',1600):
        mode,d,k,j = int(r['mode']),float(r['detune']),int(r['shots']),int(r['rep'])
        hist = {b:[int(r[f'{b}_{i:02b}']) for i in range(4)] for b in labels}
        assert all(min(v)>=0 and sum(v)==k for v in hist.values())
        value = 0
        for label,c in coeff[mode,d].items():
            mask = 2*int(label[0]!='I')+int(label[1]!='I')
            ticks = hist[label.replace('I','Z')]
            value += c*sum(v*(-1)**((i&mask).bit_count()) for i,v in enumerate(ticks))/k
        assert abs(value-float(r['estimate']))<1e-12
        pauli[mode,d,9*k,j] = value
    for r in rows('ancilla_counts',1600):
        mode,d,k,j = int(r['mode']),float(r['detune']),int(r['budget']),int(r['rep'])
        z,o = int(r['zero']),int(r['one'])
        assert min(z,o)>=0 and z+o==k
        anc[mode,d,k,j] = 4*z/k
    budgets = [2304,9216,36864,147456]
    assert set(pauli)==set(anc)==set(product([220,221],[0,.05],budgets,range(100)))
    total = sum(k for _,_,k,_ in pauli)
    print(f"{total:,} Pauli + {total:,} ancilla shots = {2*total:,} shots.")
    wins = {}
    for method,measurements,table in [('Pauli',pauli,'sampling'),('Ancilla',anc,'ancilla')]:
        for r in rows(table,16):
            n,d = int(r['mode']),float(r['detune'])
            k = 9*int(r['shots']) if table=='sampling' else int(r['budget'])
            vals = [measurements[n,d,k,j] for j in range(100)]
            assert abs(mean(vals)-float(r['mean']))<1e-12
            if table=='sampling':
                assert abs(stdev(vals)-float(r['sd']))<1e-12
                assert sum(v<0 for v in vals)==int(r['negative'])
                truth = float(r['truth'])
            else:
                assert sum(v>0 for v in vals)==int(r['positive'])
                truth = 4*float(r['p0'])
            assert abs(sqrt(mean((v-truth)**2 for v in vals))-float(r['rmse']))<1e-12
            if d:
                wins[method,n,k] = sum(v>measurements[n,0,k,j] for j,v in enumerate(vals))
                if table=='ancilla':
                    assert wins[method,n,k]==int(r['positive'])
    for r in rows('ordering',8):
        n,k = int(r['mode']),9*int(r['shots'])
        assert wins['Pauli',n,k]==int(r['ordered'])
    print("Per-candidate budget | mode | Pauli wins | ancilla wins (100 pairs each)")
    for k,n in product(budgets,[220,221]):
        print(f"{k:20,} | {n:4} | {wins['Pauli',n,k]:10} | {wins['Ancilla',n,k]:12}")


if __name__ == '__main__':
    if not __debug__:
        sys.exit("Run without -O so that checks remain enabled.")
    audit(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent)
