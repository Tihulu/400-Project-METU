"""SU(2) Kogut–Susskind on a one-square-wide open strip.

No static charges. Every spin and magnetic index in the implementation
is stored as *twice* its physical value. See README.md for conventions.
"""
from functools import lru_cache
from itertools import product
from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh
from sympy.physics.wigner import wigner_3j


def fuse(j, k, cap):
    """Integer labels in the truncated tensor product."""
    return range(abs(j-k), min(j+k, cap)+1, 2)


def states(n, cap):
    """Exact trivalent singlets. Missing boundary edges have spin zero."""
    if n < 1 or cap < 1:
        raise ValueError("n and 2*jmax must be positive")

    def extend(u, d, v):
        if len(v) == n:
            if u[-1] == d[-1]:
                yield u+(0,), d+(0,), v+(u[-1],)
            return
        for r in range(cap+1):
            for a in fuse(u[-1], r, cap):
                for b in fuse(d[-1], r, cap):
                    if len(v) < n-1 or a == b:
                        yield from extend(u+(a,), d+(b,), v+(r,))

    yield from extend((0,), (0,), ())


@lru_cache(None)
def dimension(n, cap):
    """Count the basis without materializing it."""
    count = {(0, 0): 1}
    for _ in range(n):
        new = {}
        for (u, d), mult in count.items():
            for r in range(cap+1):
                for a in fuse(u, r, cap):
                    for b in fuse(d, r, cap):
                        new[a,b] = new.get((a,b),0) + mult
        count = new
    return sum(k for (a,b), k in count.items() if a == b)


@lru_cache(None)
def vertex(js, top):
    """Normalized 3j tensor in edge indices (left, right, vertical).

    The orientation is rightward and upward. Convert incoming dual
    representations to outgoing indices using the SU(2) invariant metric.
    """
    left, right, vert = js
    out = {}
    for a in range(-left, left+1, 2):
        for b in range(-right, right+1, 2):
            c = a-b
            if abs(c) > vert or (vert+c)%2:
                continue
            symbol = float(wigner_3j(left/2, right/2, vert/2, -a/2, b/2, c/2))
            if top:
                c = -c
            sign = (-1)**((left-a)//2 + ((vert-c)//2 if top else 0))
            out[a,b,c] = sign*symbol
    return out


def cg(j, m, f, target):
    """Condon–Shortley <j,m;1/2,f|target,m+f>, all labels doubled."""
    if target == j+1:
        return sqrt((j+2+f*m)/(2*(j+1)))
    if target == j-1:
        return -f*sqrt((j-f*m)/(2*(j+1)))
    raise ValueError("The fundamental flips a link by half a unit.")


@lru_cache(None)
def corner(top, left, ext, j, r, J, R):
    """One local contraction of a counterclockwise fundamental loop.

    ext is the spectator horizontal spin. j and r are the old horizontal
    and vertical spins. J and R are the corresponding new spins.
    """
    i = int(left)  # left corner acts on right horizontal leg
    old = (ext,j,r) if left else (j,ext,r)
    new = (ext,J,R) if left else (J,ext,R)
    u, v = vertex(old, top), vertex(new, top)
    # Along the top and left edges the path follows U^{-1}.
    total = 0.
    for m, amp in u.items():
        for f in (-1, 1):
            h, k = (-f if top else f), (-f if left else f)
            mp = list(m)
            mp[i] += h
            mp[2] += k
            # At either endpoint of an inverse link the metric contributes f.
            target_amp = v.get(tuple(mp), 0.)
            total += (amp*target_amp*f**(top+left) *
                      cg(j,m[i],h,J) * cg(r,m[2],k,R))
    # Divide the Peter–Weyl edge normalization equally between endpoints.
    return total * (((j+1)*(r+1))/((J+1)*(R+1)))**0.25


@lru_cache(32768)
def transitions(cap, a,b,c,d, j,k,l,r):
    """For one local neighborhood return all allowed outgoing labels."""
    choices = (fuse(q,1,cap) for q in (j,k,l,r))
    output = []
    for J,K,L,R in product(*choices):
        if (J not in fuse(a,L,cap) or J not in fuse(b,R,cap)
                or K not in fuse(c,L,cap) or K not in fuse(d,R,cap)):
            continue
        coeff = (corner(True,True,a,j,l,J,L) * corner(True,False,b,j,r,J,R)
                 * corner(False,True,c,k,l,K,L) * corner(False,False,d,k,r,K,R))
        output.append((J,K,L,R,coeff))
    return output


def operators(n, cap, which=None):
    """Return electric Casimir diagonal and sum of projected loop traces.

    Passing which limits the sum to zero-based plaquette indices.
    No symmetrization or matrix-element thresholds are used.
    """
    index = {s:i for i,s in enumerate(states(n,cap))}
    if len(index) != dimension(n,cap):
        raise AssertionError("state count inconsistent")
    size = len(index)
    casimir = np.empty(size)
    rows, cols, values = [], [], []
    selected = range(n) if which is None else tuple(which)
    for (u,d,v), i in index.items():
        casimir[i] = sum(t*(t+2) for t in u+d+v)/4
        for p in selected:
            if not 0 <= p < n:
                raise ValueError("invalid plaquette")
            local = transitions(cap, u[p],u[p+2],d[p],d[p+2],
                                u[p+1],d[p+1],v[p],v[p+1])
            for J,K,L,R,amp in local:
                t = (u[:p+1]+(J,)+u[p+2:], d[:p+1]+(K,)+d[p+2:],
                     v[:p]+(L,R)+v[p+2:])
                rows.append(index[t])
                cols.append(i)
                values.append(amp)
    loop = coo_matrix((values, (rows, cols)), shape=(size,size)).tocsr()
    delta = loop-loop.T
    if np.max(np.abs(delta.data), initial=0.) > 1e-12:
        raise AssertionError("non-Hermitian Wilson term")
    return casimir, loop


def levels(casimir, loop, x, seed=461, *, block=2):
    """Lowest two Ritz energies, absolute residuals and overlap check."""
    if x <= 0:
        raise ValueError("x=g0^2 must be positive")
    h = diags(x/2*casimir) - loop/x
    m = len(casimir)
    if m <= 128:
        e, q = np.linalg.eigh(h.toarray())
        e, q = e[:2], q[:,:2]
    else:
        init = np.random.default_rng(seed).standard_normal(m)
        # Resolving the complete lowest multiplet accelerates the search
        # on short strips at a high spin cutoff.
        e, q = eigsh(h, k=block, which='SA', v0=init, tol=2e-12,
                     ncv=32 if block == 2 else 48)
        e, q = e[:2], q[:,:2]
    residual = np.linalg.norm(h@q - q*e, axis=0)
    if np.max(residual) > 1e-8 or abs(q[:,0]@q[:,1]) > 1e-8:
        raise AssertionError("unreliable eigenpair")
    return e, residual
