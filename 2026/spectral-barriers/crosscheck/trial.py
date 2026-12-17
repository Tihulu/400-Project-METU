"""Finite-count experiment. The optimizer consumes only counts and known schedules."""
from basis import operator,coeffs
from compare import (np,pd,lru_cache,SPINS,start,length,DIR,matrix,component,move,effect,
                     settings,cost,DATA,score,binomtest)
from operators import nodes
from modal.modal import basis as band_basis,dense
ARMS=['nodal','scaled','integral','modal','scaled_short','modal_short']
@lru_cache(None)
def modal_tables(n):
    x=nodes(7)[0]
    # Inverse interpolation for three polynomial coefficients is a fixed offline table.
    # No trial frequency enters its construction.
    from numpy.polynomial import chebyshev as cheb
    modes=cheb.chebvander(x,6).T*(2/7)
    modes[0]*=.5
    poly=np.zeros((7,7))
    for j in range(7):
        a=cheb.cheb2poly(np.eye(7)[j])
        poly[:len(a),j]=a
    return tuple(np.einsum('ij,ikl->jkl',(poly@modes)[:len(B)],B) for B in band_basis(n))
def modal_fast(z,a,u,n):
    t=(nodes(7)[0]+1)/2
    rp=1+np.sqrt(1-a*a-.16)
    Y=rp*(1+.85j)*(1-t)+(2*rp-2)*t
    polys=coeffs(z,a,u,7)
    ab=sum(np.tensordot(v*t*Y,B,1) for v,B in zip(polys[::-1],modal_tables(n)))
    A=dense(ab)
    return A/np.linalg.norm(A,axis=1)[:,None]

def trial_matrix(kind,z,a,u,n=8):
    if kind=='modal':return modal_fast(z,a,u,n)
    return operator(kind,z,a,u,n)

def schedule(arm,op,sg,j):
    L=length(op,sg,j)
    if op=='R':
        if arm=='scaled_short': L//=8 if sg==1 else 4
        if arm=='modal_short': L//=2
    return L

@lru_cache(32768)
def pzero(kind,z,u,a,sg,L):
    if kind=='A':
        T=matrix('A',z,u,a,0,sg);v=component('A',sg)
    else:
        T=trial_matrix(kind,z,a,u)
        v=component('R',sg) if kind=='nodal' else np.eye(8)[0]
    p=float((v@effect(T,'qsp_row',L)@v).real)
    assert -1e-6<=p<=1+1e-6
    return min(1.,max(0.,p))
def trajectory(arm,a,sg,seed,S,tag):
    rng=np.random.default_rng(np.random.SeedSequence([tag,ARMS.index(arm),round(a*100),sg+1,seed,S]))
    z,u,r=start('K',sg); logs=[];ca=cr=0
    for j in range(10):
        for op in r:
            h=r[op];L=schedule(arm,op,sg,j)
            k=[]
            m=settings('qsp_row',L)[2]
            cx=cost('qsp_row',L)[1]*S
            if op=='R':cr+=5*cx
            else:ca+=5*cx
            for t,v in enumerate(DIR):
                w=z+h*v if op=='R' else z
                lam=u+h*v if op=='A' else u
                p=pzero('A' if op=='A' else arm.split('_')[0],w,lam,a,sg,L)
                clicks=rng.binomial(S,p);k.append(clicks)
                logs.append((j,op,t,w.real,w.imag,lam.real,lam.imag,h,L,m,clicks,S,cx))
            delta,r[op]=move(k,h,0)
            if op=='A':u+=delta
            else:z+=delta
    return z,u,ca,cr,logs
def run(arms=ARMS,shots=64,N=24,seed0=12001,tag=7320,prefix='main'):
    rows=[];logs=[]
    for arm in arms:
        for a in SPINS:
            for sg in (1,-1):
                for seed in range(seed0,seed0+N):
                    idx=len(rows)
                    z,u,ca,cr,hist=trajectory(arm,a,sg,seed,shots,tag)
                    rows.append(dict(id=idx,arm=arm,spin=a,sign=sg,seed=seed,shots=shots,re=z.real,im=z.imag,lr=u.real,li=u.imag,angular_cx=ca,radial_cx=cr,cx=cr+ca))
                    logs.extend((idx,*x) for x in hist)
        print(arm,'finished',flush=True)
    pd.DataFrame(logs,columns='id step op index re im lr li radius L degree clicks shots cx'.split()).to_csv(DATA/f'{prefix}_counts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    d=score(pd.DataFrame(rows))
    d.to_csv(DATA/f'{prefix}_runs.csv',index=False)
    s=d.groupby('arm').agg(n=('id','size'),hit=('hit','sum'),strict=('strict','sum'),bad=('opposite','sum'),fmed=('freq_err','median'),lmed=('lambda_err','median'),cx=('cx','mean'),radial=('radial_cx','mean'))
    s.to_csv(DATA/f'{prefix}_summary.csv')
    print(s.to_string())
    cells=d.groupby(['arm','spin','sign']).agg(n=('id','size'),hit=('hit','sum'),strict=('strict','sum'),bad=('opposite','sum'),cx=('cx','first'),fmed=('freq_err','median'),lmed=('lambda_err','median'))
    cells['lo'],cells['hi']=zip(*[binomtest(int(k),N).proportion_ci(method='wilson') for k in cells.hit])
    cells.to_csv(DATA/f'{prefix}_cells.csv')
if __name__=='__main__':run()
