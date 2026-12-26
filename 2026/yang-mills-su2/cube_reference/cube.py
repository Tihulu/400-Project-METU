"""Pure SU(2) gauge theory on one open cube. All spin labels are 2*j."""
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import argparse
import csv
import numpy as np
from sympy import S
from sympy.physics.wigner import wigner_3j
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

# Vertices 0,...,7 with (x,y,z) as bits in that order. Link orientation
# always increases the corresponding bit. Local leg order is x,y,z.
EDGES = [(v,v^(1<<k)) for k in range(3) for v in range(8) if not v&(1<<k)]
LEGS = [[EDGES.index(tuple(sorted((v,v^(1<<k))))) for k in range(3)] for v in range(8)]
FACES = [(v,v^(1<<i),v^(1<<i)^(1<<j),v^(1<<j))
         for i,j in combinations(range(3),2) for v in range(8)
         if not v&((1<<i)|(1<<j))]
EPS_INV = np.array([[0.,-1.],[1.,0.]])

def e(u,v):
    return EDGES.index(tuple(sorted((u,v))))

def valid(a,b,c):
    return abs(a-b)<=c<=a+b and (a+b+c)%2==0

def states(n):
    """Classify both horizontal squares by compatible z-link spins, then join."""
    options = {}
    ring = FACES[0]  # 0,1,3,2
    for sides in product(range(n+1),repeat=4):
        # z-links are indexed by the bottom vertex.
        zvals = [None]*4
        for k,v in enumerate(ring):
            zvals[v] = [c for c in range(n+1) if valid(sides[k-1],sides[k],c)]
        for z in product(*zvals):
            options.setdefault(z,[]).append(sides)
    rows = np.empty((sum(len(a)**2 for a in options.values()),12),dtype=np.int16)
    pos = 0
    for z,choices in options.items():
        count = len(choices)
        block = rows[pos:pos+count**2]
        block[:,8:] = z
        for k,v in enumerate(ring):
            w = ring[(k+1)%4]
            values = np.array([s[k] for s in choices])
            block[:,e(v,w)] = np.repeat(values,count)
            block[:,e(v+4,w+4)] = np.tile(values,count)
        pos += count**2
    keys = rows @ ((n+1)**np.arange(12,dtype=np.int64))
    return rows[np.argsort(keys)]

@lru_cache(None)
def invariant(a,b,c):
    """Unit trivalent singlet, magnetic basis in decreasing m."""
    result = np.zeros((a+1,b+1,c+1))
    for i,j in product(range(a+1),range(b+1)):
        k = (a+b+c)//2-i-j
        if 0<=k<=c:
            result[i,j,k] = float(wigner_3j(S(a)/2,S(b)/2,S(c)/2,
                                            S(a)/2-i,S(b)/2-j,S(c)/2-k))
    return result

@lru_cache(None)
def fuse(a,d):
    """Clebsch-Gordan C[j,m; 1/2,alpha | j+d/2,M]."""
    C = np.zeros((a+1,2,a+d+1))
    for i in range(a+1):
        if d==1:
            C[i,0,i] = np.sqrt((a+1-i)/(a+1))
            C[i,1,i+1] = np.sqrt((i+1)/(a+1))
        elif d==-1:
            if i>0:
                C[i,0,i-1] = -np.sqrt(i/(a+1))
            if i<a:
                C[i,1,i] = np.sqrt((a-i)/(a+1))
        else:
            raise ValueError(d)
    return C

@lru_cache(None)
def corner_table(n,prev,nxt):
    """Contract incoming and outgoing spin-1/2 lines through a corner."""
    table = np.zeros((n+1,n+1,n+1,2,2))
    other = 3-prev-nxt
    order = [prev,nxt,other]
    for old in product(range(n+1),repeat=3):
        if not valid(*old):
            continue
        O = invariant(*old).transpose(order)
        for di,dj in product((-1,1),repeat=2):
            new = list(old)
            new[prev] += di
            new[nxt] += dj
            if min(new)<0 or max(new)>n or not valid(*new):
                continue
            N = invariant(*new).transpose(order)
            C,D = fuse(old[prev],di),fuse(old[nxt],dj)
            table[old+(int(di>0),int(dj>0))] = np.einsum(
                'abc,ABc,aiA,bjB,ij->', O,N,C,D,EPS_INV,optimize=True)
    return table

def face_matrix(n,rows,face):
    """Assemble the unnormalized fundamental character Tr(U_p)."""
    weights = (n+1)**np.arange(12,dtype=np.int64)
    keys = rows @ weights
    boundary = [e(v,face[(k+1)%4]) for k,v in enumerate(face)]
    factors = []
    for k,v in enumerate(face):
        legs = LEGS[v]
        lookup = corner_table(n,legs.index(boundary[k-1]),legs.index(boundary[k]))
        factors.append(lookup[tuple(rows[:,legs].T)])
    indices,targets,data = [],[],[]
    for deltas in product((-1,1),repeat=4):
        coef = np.ones(len(rows))
        for k in range(4):
            coef *= factors[k][:,int(deltas[k-1]>0),int(deltas[k]>0)]
        idx = np.flatnonzero(coef)
        if not idx.size:
            continue
        dims = rows[idx][:,boundary].astype(float)+1
        coef = coef[idx] * np.sqrt(np.prod(dims/(dims+deltas),axis=1))
        target_keys = keys[idx] + np.dot(weights[boundary],deltas)
        dst = np.searchsorted(keys,target_keys)
        assert np.array_equal(keys[dst],target_keys)
        indices.append(idx)
        targets.append(dst)
        data.append(coef)
    M = coo_matrix((np.concatenate(data),(np.concatenate(targets),np.concatenate(indices))),
                   shape=(len(rows),len(rows))).tocsr()
    assert abs(M-M.T).max()<2e-13
    return M

def operators(n):
    rows = states(n)
    electric = np.sum(rows*(rows+2),axis=1)/8
    magnetic = sum(face_matrix(n,rows,f) for f in FACES)
    return electric,magnetic

def spectrum(ops,x):
    electric,magnetic = ops
    h = diags(x*electric)-magnetic/x
    start = np.random.default_rng(814).normal(size=len(electric))
    E,U = eigsh(h,k=3,which='SA',v0=start,tol=2e-12,ncv=28)
    residual = np.max(np.linalg.norm(h@U-U*E,axis=0))
    assert residual<1e-8
    return dict(x=x,e0=E[0],e1=E[1],gap=E[1]-E[0],e2=E[2],max_residual=residual)

def analytic_bound(x):
    """Finite untruncated cube. See README for the proof, valid for x >= 2."""
    if x < 2:
        raise ValueError('This form of the bound is for x >= 2')
    electric = 1.5*x
    subtraction = (4*2**0.5+1/3)/x
    # Stable negative of the lowest eigenvalue of the two-vector trial matrix.
    improvement = (12/x**2)/(electric+np.sqrt(electric**2+24/x**2))
    return electric-subtraction+improvement

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cutoffs',type=int,nargs='+',default=[1,2,3,4],choices=range(1,5))
    parser.add_argument('--x',type=float,nargs='+',default=[0.25,0.5,1/2**0.5,1.,2/2**0.5,2.,4.,10.])
    parser.add_argument('--output',type=Path,default=Path(__file__).with_name('cube.csv'))
    args = parser.parse_args()
    with args.output.open('w',newline='') as out:
        writer = None
        for n in args.cutoffs:
            ops = operators(n)
            print('2*jmax =',n,'dim =',len(ops[0]),'nnz =',ops[1].nnz,flush=True)
            for x in args.x:
                row = dict(jmax=n/2,dimension=len(ops[0]),**spectrum(ops,x))
                if writer is None:
                    writer = csv.DictWriter(out,fieldnames=row.keys())
                    writer.writeheader()
                writer.writerow(row)
                out.flush()
                print(row,flush=True)
            del ops
if __name__=='__main__':
    main()
