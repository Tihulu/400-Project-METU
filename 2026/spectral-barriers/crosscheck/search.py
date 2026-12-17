"""Finite-count zero-phase searches. No linear solves in the probability model."""
from operators import angular_matrix,radial
from study import dcs_matrix,rownorm,DATA,np,time,lru_cache
import pandas as pd
from scipy.stats import binomtest
DIR=np.array([0,1,-1,1j,-1j])
def normalized(T):
    return T/np.linalg.norm(T,axis=1)[:,None]

@lru_cache(1024)
def static(n,b):
    # Split off the z-independent part of the recurrence.
    return dcs_matrix(0j,n,b).toarray()
def dcs(z,n,b):
    j=np.repeat(np.arange(n),2)
    rho=-2j*z
    A=static(n,b).copy()
    i=np.arange(2*n)
    A[i,i]+= -8*rho*j-8*rho**2-4*rho
    A[i[:-2],i[2:]]+=2*rho*(j[:-2]+1)
    A[i[2:],i[:-2]]+=4*rho*j[2:]+4*rho**2
    return normalized(A)
def matrix(op,z,lam,a,b,sign):
    if op=='D': return dcs(z,8,b)
    if op=='A': return normalized(angular_matrix(z,a,.4,-1,sign,4)-lam*np.eye(8))
    return radial(z,a,.4,-1,lam,8,.85)

def filter_prob(T,L,state='mixed'):
    # Success effect of the DC output of a uniform clock. Doubling in the signal subspace.
    n=len(T)
    eye=np.eye(n)
    C=eye-(2/n**2)*(T.conj().T@T)
    Y=eye
    assert L>1 and not (L&(L-1))
    for k in range(L.bit_length()-1):
        Y=(Y+Y@C)*.5
        if 2**(k+1)<L:C=2*(C@C)-eye
    p=Y.trace().real/n if state=='mixed' else (Y.sum().real/n if state=='plus' else Y[state,state].real)
    assert -1e-6<=p<=1+1e-6
    return float(np.clip(p,0,1))

@lru_cache(65536)
def born(op,z,lam,a,b,sign,L):
    T=matrix(op,z,lam,a,b,sign)
    return filter_prob(T,L,'plus' if op=='R' else 'mixed')
def move(counts,h,adaptive):
    y=np.asarray(counts,float)
    i=int(y.argmax())
    if i:
        return h*DIR[i],h*((.68,.90,.76)[adaptive])
    d=[]
    for p,q in [y[1:3],y[3:5]]:
        c=2*y[0]-p-q
        d.append((p-q)/(2*c) if c else 0.)
    return h*complex(*d),h*((.68,.50,.60)[adaptive])

def start(case,sign):
    if case=='D':
        return (.38-.09j if sign==1 else .48-.10j),0j,{'D':.024}
    return (.44-.09j if sign==1 else .54-.09j),complex(sign*4.25),{'A':.16,'R':.04}
def length(op,sign,j):
    L={'D':512,'A':128 if sign==1 else 512,'R':512 if sign==1 else 256}[op]
    return L*2**(j//2)
def trajectory(case,a,b,sign,adaptive,seed,shots):
    rng=np.random.default_rng(np.random.SeedSequence([7315,int(case=='K'),int(a*100),b,sign+1,int(adaptive),seed,shots]))
    z,lam,r=start(case,sign)
    log=[]
    for j in range(10):
        for op in r:
            k=[];h=r[op];L=length(op,sign,j)
            for i,v in enumerate(DIR):
                w=z+h*v if op!='A' else z
                u=lam+h*v if op=='A' else lam
                p=born(op,w,u,a,b,sign,L)
                clicks=rng.binomial(shots,p)
                k.append(clicks)
                log.append((j,op,i,w.real,w.imag,u.real,u.imag,h,L,clicks,shots,2*(L-1)*shots))
            delta,r[op]=move(k,h,adaptive)
            if op=='A':lam+=delta
            else:z+=delta
    return z,lam,log
def score(df,extra=False):
    d=pd.read_csv(DATA/'dcs.csv').query('rows==512')
    t=pd.read_csv(DATA/('extra_kn.csv' if extra else 'kn.csv')).query('s==-1 and n==64')
    table={('D',0,row.beta,1 if row.branch=='g' else -1):complex(row.z_re,row.z_im) for row in d.itertuples()}
    table.update({('K',row.a,0,row.b):complex(row.re,row.im) for row in t.itertuples()})
    for i,r in df.iterrows():
        z=complex(r.re,r.im)
        target=table[r.case,r.a,r.b,r.sign]
        other=table[r.case,r.a,r.b,-r.sign]
        wrong=abs(z-other)<abs(z-target)
        err=abs(z-target)/abs(target)
        df.loc[i,['error','wrong','hit','strict']]=[err,int(wrong),int(err<=.01 and not wrong),int(err<=.001 and not wrong)]
    return df
def run(N,seed0,shots,prefix,bs=(30,100,300),spins=(.2,.4,.5)):
    runs=[];logs=[]
    for case,a,b in [('D',0,b) for b in bs]+[('K',a,0) for a in spins]:
      for sign in [1,-1]:
       for adaptive in (range(2) if prefix=="pilot_" else range(3)):
        if prefix=="cap_":
            basecost=sum(10*(length(op,sign,j)-1) for op in start(case,sign)[2] for j in range(10))
            shots=1566720//basecost
        for seed in range(seed0,seed0+N):
            i=len(runs)
            t=time.perf_counter()
            z,u,log=trajectory(case,a,b,sign,adaptive,seed,shots)
            elapsed=time.perf_counter()-t
            runs.append(dict(id=i,case=case,a=a,b=b,sign=sign,policy=('fixed','feedback','gentle')[adaptive],seed=seed,shots=shots,re=z.real,im=z.imag,lr=u.real,li=u.imag,sim_ms=elapsed*1000))
            logs.extend((i,)+l for l in log)
    data=pd.DataFrame(logs,columns='id round op direction re im lr li radius length clicks shots calls'.split())
    data.to_csv(DATA/(prefix+'counts.csv.gz'),index=False,compression={'method':'gzip','mtime':0})
    df=score(pd.DataFrame(runs))
    df.to_csv(DATA/(prefix+'runs.csv'),index=False)
    summary=df.groupby(['case','a','b','sign','policy']).agg(hits=('hit','sum'),strict=('strict','sum'),wrong=('wrong','sum'),med=('error','median'),n=('id','size')).reset_index()
    summary['low'],summary['high']=zip(*[binomtest(int(k),N).proportion_ci(method='wilson') for k in summary.hits])
    print(summary.to_string(index=False),flush=True)
    summary.to_csv(DATA/(prefix+'summary.csv'),index=False)
if __name__=='__main__':
    run(6,4001,2048,'pilot_')
    run(48,5001,2048,'main_')
    run(48,6001,0,'cap_')
