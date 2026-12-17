"""Schur-free finite-count experiment. Underlying probabilities are simulated classically."""
from search import matrix,start,length,move,DIR,DATA,lru_cache,np,pd,time,binomtest
from math import sqrt,log2,ceil,cosh,tanh
from pathlib import Path
C=2.5
ARMS=['clock_dense','clock_row','qsp_dense','qsp_row','rational_dense','rational_row']
SPINS=[.20,.30,.35,.40,.45,.50]
@lru_cache(None)
def settings(arm,L):
    mode,enc=arm.split('_')
    alpha=8 if enc=='dense' else (4 if mode=='clock' else sqrt(8))
    # K is the negative quadratic coefficient in the normalized singular value.
    K=(L*L-1)*(alpha/8)**2/3
    if mode=='clock':m=L if enc=='dense' else L//2
    elif mode=='qsp':m=max(1,2*round((sqrt(K*C/tanh(C))-1)/2)+1)
    else:
        # q=1-r and 2r/(1-r)^2=K
        m=2/(1+sqrt(1+2*K))
    return mode,alpha,m

def cost(arm,L):
    mode,alpha,m=settings(arm,L)
    oracle=128 if arm.endswith('dense') else 112
    bits=4 if alpha>=4 else 3
    if mode=='clock':
        blocks=phases=2*(m-1)
        bits+=1
        qubits=7+int(log2(m))
    else:
        qubits=7 if alpha==8 else 6
        if mode=='qsp':
            blocks=m;phases=m-1
        else:
            r=1-m;blocks=2*r/(1-r*r)
            phases=blocks-2*r/(1+r)
    # Gray implementation decomposes an n-bit selected phase in 2^n-2 CX.
    cx=oracle*blocks+phases*(2**bits-2)
    legacy=oracle*blocks+phases*((bits-2)*2**bits+2)
    return blocks,cx,legacy,qubits

def effect(T,arm,L):
    mode,alpha,m=settings(arm,L)
    I=np.eye(8)
    G=(T.conj().T@T)/alpha**2
    if mode=='clock':
        X=I-2*G
        Y=I
        for j in range(m.bit_length()-1):
            Y=(Y+Y@X)*.5
            if j<m.bit_length()-2:X=2*(X@X)-I
        return Y
    if mode=='qsp':
        # T_m(x)^2 = (1+T_m(2x^2-1))/2. Evaluate without singular vectors.
        X=2*cosh(C/m)**2*(I-G)-I
        A,B=I,X
        for bit in bin(m)[2:]:
            mixed=2*A@B-X
            if bit=='0': A,B=2*(A@A)-I,mixed
            else: A,B=mixed,2*(B@B)-I
        return (I+A)/(2*cosh(C)**2)
    k=4*(1-m)/m**2
    # Finite doubling evaluation of a Neumann series for the exact ensemble average.
    R=(I-G)*(k/(1+k)); Y=I/(1+k)
    for it in range(ceil(log2(40*(1+k)))):
        Y=Y+Y@R
        R=R@R
    return (I+Y)*.5

def component(op,sg):
    if op=='R':return np.ones(8)/sqrt(8)
    v=np.zeros(8);j=4 if sg==1 else 0;v[j:j+4]=.5
    return v
@lru_cache(65536)
def born(op,z,u,a,sg,L,arm):
    T=matrix(op,z,u,a,0,sg);v=component(op,sg)
    p=float((v@effect(T,arm,L)@v).real)
    if not -3e-6<p<1+3e-6:raise ValueError((p,arm))
    return max(0.,min(p,1.))

def runone(arm,a,sg,seed,S,tag=7317):
    rng=np.random.default_rng(np.random.SeedSequence([tag,ARMS.index(arm),round(a*100),sg+1,seed,S]))
    z,u,r=start('K',sg); logs=[]
    for j in range(10):
        for op in r:
            h=r[op];L=length(op,sg,j)
            k=[]
            for t,v in enumerate(DIR):
                w=z+h*v if op=='R' else z
                lam=u+h*v if op=='A' else u
                p=born(op,w,lam,a,sg,L,arm)
                clicks=rng.binomial(S,p);k.append(clicks)
                logs.append((j,op,t,w.real,w.imag,lam.real,lam.imag,h,L,clicks,S))
            delta,r[op]=move(k,h,0)
            if op=='A':u+=delta
            else:z+=delta
    return z,u,logs

def reference():
    df=pd.concat([pd.read_csv(DATA/name) for name in ['kn.csv','extra_kn.csv']])
    return {(r.a,r.b):(complex(r.re,r.im),complex(r.lam_re,r.lam_im)) for r in df.query('n==64 and s==-1').itertuples()}

def score(df):
    ref=reference()
    targets=[]
    for r in df.itertuples():
        z,u=complex(r.re,r.im),complex(r.lr,r.li)
        Z,U=ref[r.spin,r.sign];opp=ref[r.spin,-r.sign][0]
        ze=abs(z-Z)/abs(Z);ue=abs(u-U)/abs(U)
        bad=int(abs(z-opp)<abs(z-Z))
        targets.append((ze,ue,bad,int(max(ze,ue)<=.01 and not bad),int(max(ze,ue)<=.001 and not bad)))
    df[['freq_err','lambda_err','opposite','hit','strict']]=targets
    return df
def search_cost(arm,sg,S):
    stats=np.array([cost(arm,length(op,sg,j)) for op in ('A','R') for j in range(10)])
    return (*list(stats[:,:3].sum(0)*S*5),int(max(stats[:,3])))
def run(arms=ARMS,S=64,N=24,seed0=9001,tag=7317,prefix='main'):
    rows=[];logs=[]
    for arm in arms:
        for a in SPINS:
            for sg in (1,-1):
                calls,cx,old,qubits=search_cost(arm,sg,S)
                for seed in range(seed0,seed0+N):
                    idx=len(rows)
                    z,u,hist=runone(arm,a,sg,seed,S,tag)
                    rows.append(dict(id=idx,arm=arm,spin=a,sign=sg,seed=seed,shots=S,re=z.real,im=z.imag,lr=u.real,li=u.imag,blocks=calls,cx=cx,original_phases_cx=old,qubits=qubits))
                    logs.extend((idx,*x) for x in hist)
        print(arm,'finished',flush=True)
    pd.DataFrame(logs,columns='id step op index re im lr li radius L clicks shots'.split()).to_csv(DATA/f'{prefix}_counts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    d=score(pd.DataFrame(rows))
    d.to_csv(DATA/f'{prefix}_runs.csv',index=False)
    s=d.groupby('arm').agg(n=('id','size'),hit=('hit','sum'),strict=('strict','sum'),bad=('opposite','sum'),fmed=('freq_err','median'),lmed=('lambda_err','median'),cx=('cx','mean'),old=('original_phases_cx','mean'),qubits=('qubits','max'))
    s.to_csv(DATA/f'{prefix}_summary.csv')
    print(s.to_string())
    cells=d.groupby(['arm','spin','sign']).agg(n=('id','size'),hit=('hit','sum'),strict=('strict','sum'),bad=('opposite','sum'),cx=('cx','first'),fmed=('freq_err','median'),lmed=('lambda_err','median'))
    cells['lo'],cells['hi']=zip(*[binomtest(int(k),N).proportion_ci(method='wilson') for k in cells.hit])
    cells.to_csv(DATA/f'{prefix}_cells.csv')
if __name__=='__main__':run()
