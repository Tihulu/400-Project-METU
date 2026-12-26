"""Open SU(2) boxes with j<=1/2. Cells, not sites, specify dimensions.
The physical Hilbert space includes both singlets at four occupied half-links.
Only boxes with maximum degree <=5 are supported by this ED code.
"""
from functools import lru_cache
from itertools import product, combinations
import csv
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

EPS = np.array([[0., 1.], [-1., 0.]])
S = EPS / np.sqrt(2.)
PAIR = np.einsum('ij,kl->ijkl', S, S)
OTHER = PAIR.transpose(0, 2, 1, 3)
SINGLET = {0: [np.array(1.)], 2: [S], 4: [PAIR, (2*OTHER-PAIR)/np.sqrt(3.)]}


def geometry(cells):
    if len(cells) != 3 or min(cells)<0:
        raise ValueError('Specify three nonnegative cell counts')
    vertices = list(product(*(range(n+1) for n in cells)))
    incident = {v: [] for v in vertices}
    edge_id = {}
    faces = []
    def add(v, i):
        return tuple(v[k] + (k==i) for k in range(3))
    for v in vertices:
        for i in range(3):
            if v[i] >= cells[i]:
                continue
            w = add(v,i)
            edge = len(edge_id)
            edge_id[v,w] = edge
            incident[v].append(edge)
            incident[w].append(edge)
    for v in vertices:
        for i,j in combinations(range(3),2):
            if v[i] >= cells[i] or v[j] >= cells[j]:
                continue
            vi,vj = add(v,i),add(v,j)
            vij = add(vi,j)
            corners = v,vi,vij,vj
            edges = [edge_id[min(a,b),max(a,b)] for a,b in
                     zip(corners,corners[1:]+corners[:1])]
            faces.append((sum(1<<e for e in edges),
                          {w:(edges[k-1],edges[k]) for k,w in enumerate(corners)}))
    if not faces:
        raise ValueError('Need at least one square face')
    return incident, faces, len(edge_id)


def cycle_masks(faces, rank):
    """Row reduce face boundaries over GF(2). Open boxes are contractible."""
    pivots = {}
    for mask,_ in faces:
        while mask:
            i = mask.bit_length()-1
            if i not in pivots:
                pivots[i] = mask
                break
            mask ^= pivots[i]
    assert len(pivots) == rank
    if rank > 16:
        raise ValueError('ED size guard. Use smaller boxes (cycle rank <=16).')
    masks = [0]
    for pivot in pivots.values():
        masks += [m^pivot for m in masks]
    return masks


@lru_cache(None)
def corner(initial, final, prev, nxt):
    """Vertex factor for one fundamental plaquette insertion.
    Occupied edge functions are sqrt(2) (U epsilon)_{ab}. At a corner
    the loop inserts epsilon_{out,in}. A disappearing edge contracts
    both old and loop indices by epsilon. A new one uses a Kronecker delta.
    """
    shared = sorted(set(initial)&set(final))
    idx = {e:i for i,e in enumerate(shared)}
    u,v = len(shared),len(shared)+1
    old, new = {}, {}
    parts = [EPS,[v,u]]
    for e,i in ((prev,u),(nxt,v)):
        if e in initial:
            old[e]=i+2
            parts.extend([EPS,[i+2,i]])
        else:
            new[e]=i
    old.update(idx)
    new.update(idx)
    return np.array([[np.einsum(a,[old[e] for e in initial],
                                 b,[new[e] for e in final],*parts,[])
                      for a in SINGLET[len(initial)]]
                     for b in SINGLET[len(final)]])


def basis(cells):
    incident,faces,nedge = geometry(cells)
    masks = cycle_masks(faces,nedge-len(incident)+1)
    if max(map(len,incident.values())) > 5:
        raise ValueError('Use maximum degree <=5 for ED')
    groups = {}
    electric = []
    for m in masks:
        occupied = {v:tuple(e for e in ed if m>>e & 1) for v,ed in incident.items()}
        assert all(len(ed) in SINGLET for ed in occupied.values())
        mult = {v:i for i,v in enumerate(v for v,ed in occupied.items() if len(ed)==4)}
        groups[m] = len(electric), occupied, mult
        electric.extend([.75*m.bit_count()]*(1<<len(mult)))
    return groups,np.array(electric),faces


def build(cells):
    groups, D, faces = basis(cells)
    rows,cols,values = [],[],[]
    for mask, (src, occ, imult) in groups.items():
        for flip,corners in faces:
            target = mask^flip
            if target<mask:  # build one triangle, plus its adjoint
                continue
            dst,out,omult = groups[target]
            fixed = [(i,omult[v]) for v,i in imult.items() if v not in corners]
            # Each changed edge contributes 1/sqrt(2). A square has two
            # reversed edges for the axis orientation, with cancelling signs.
            terms = [(0,0,.25)]
            for v,(prev,nxt) in corners.items():
                A = corner(occ[v],out[v],prev,nxt)
                opts = [(i<<imult.get(v,0),j<<omult.get(v,0),val)
                        for j,row in enumerate(A) for i,val in enumerate(row)
                        if abs(val)>1e-13]
                terms = [(a|i,b|j,t*val) for a,b,t in terms for i,j,val in opts]
            for i,j in fixed:
                terms += [(a|(1<<i), b|(1<<j), val) for a,b,val in terms]
            for a,b,val in terms:
                rows.append(src+a)
                cols.append(dst+b)
                values.append(val)
    upper = coo_matrix((values,(rows,cols)),shape=(len(D),)*2).tocsr()
    T = upper + upper.T
    assert np.isclose(T[0].power(2).sum(),len(faces))
    return D,T


def solve(D,T,x,eta=1.):
    H = diags(.5*x*D) - eta/x*T
    if len(D)<128:
        eig,vec = np.linalg.eigh(H.toarray())
    else:
        rng = np.random.default_rng(1285)
        eig,vec = eigsh(H,k=3,which='SA',v0=rng.normal(size=len(D)),tol=1e-11)
        idx = eig.argsort()
        eig,vec = eig[idx],vec[:,idx]
    residual = np.max(np.linalg.norm(H@vec[:,:2]-vec[:,:2]*eig[:2],axis=0))
    return (eig[0],eig[1],eig[1]-eig[0],residual)


def run():
    path = Path(__file__).parent/'data'/'boxes.csv'
    with path.open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['cells','dim','eta','x','E0','E1','a_gap','max_residual'])
        for cells in [(1,1,0),(1,1,1),(2,1,1),(3,1,1),(2,2,1)]:
            label = 'x'.join(map(str,cells))
            D,T=build(cells)
            for x in [.5,1.,2.,4.,7.,10.]:
                ans=solve(D,T,x)
                writer.writerow([label,len(D),1,x,*ans])
                f.flush()
                print(label,len(D),x,*ans,flush=True)


if __name__=='__main__':
    run()
