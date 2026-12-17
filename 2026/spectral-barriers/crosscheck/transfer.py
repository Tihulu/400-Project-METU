"""Fresh spins, two branch-aware radial policies and independent terminal scoring."""
from trial import *
from operators import knroot,angular
from modal.modal import solve
NEW=[.22,.25,.32,.38,.42,.48]
def target_grid():
    rows=[];refs={}
    for sg in (1,-1):
        for n,l,tilt in [(48,11,.5),(64,13,.85)]:
            z=.38-.09j if sg==1 else .48-.095j
            for a in [0.,.10,.20]+NEW:
                z,k,ok,err=knroot(a,.4,-1,sg,n,l,tilt,z)
                lam=angular(z,a,.4,-1,sg,l)
                rows.append(dict(method='nodal',sign=sg,n=n,l=l,tilt=tilt,spin=a,re=z.real,im=z.imag,lr=lam.real,li=lam.imag,success=ok,residual=err,calls=k))
                if n==64:refs[(a,sg)]=(z,lam)
        for a in NEW:
            z,ok,err,k=solve(start('K',sg)[0],a,sg,32)
            lam=angular(z,a,.4,-1,sg,13)
            rows.append(dict(method='modal',sign=sg,n=32,l=13,tilt=.85,spin=a,re=z.real,im=z.imag,lr=lam.real,li=lam.imag,success=ok,residual=err,calls=k))
    df=pd.DataFrame(rows)
    df['ref_diff']=[abs(complex(r.re,r.im)-refs[r.spin,r.sign][0]) for r in df.itertuples()]
    df['lambda_diff']=[abs(complex(r.lr,r.li)-refs[r.spin,r.sign][1]) for r in df.itertuples()]
    df.to_csv(DATA/'transfer_ref.csv',index=False)
    print(df.groupby(['method','n']).agg(ok=('success','sum'),delta=('ref_diff','max'),l_diff=('lambda_diff','max')))
    return refs

def run_transfer():
    out=[];logs=[]
    for policy in ['baseline','hybrid']:
        for a in NEW:
            for sg in (1,-1):
                arm='nodal' if policy=='baseline' else ('scaled_short' if sg==1 else 'modal')
                for seed in range(13001,13049):
                    i=len(out)
                    z,u,ca,cr,hist=trajectory(arm,a,sg,seed,64,7321)
                    out.append(dict(id=i,policy=policy,arm=arm,spin=a,sign=sg,seed=seed,shots=64,re=z.real,im=z.imag,lr=u.real,li=u.imag,angular_cx=ca,radial_cx=cr,cx=cr+ca))
                    logs.extend((i,*l) for l in hist)
        print(policy,'finished',flush=True)
    pd.DataFrame(logs,columns='id step op index re im lr li radius L degree clicks shots cx'.split()).to_csv(DATA/'transfer_counts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    refs=target_grid()
    for r in out:
        w=complex(r['re'],r['im']);u=complex(r['lr'],r['li'])
        Z,U=refs[r['spin'],r['sign']]
        fe=abs(w-Z)/abs(Z);le=abs(u-U)/abs(U)
        bad=abs(w-refs[r['spin'],-r['sign']][0])<abs(w-Z)
        r.update(freq_err=fe,lambda_err=le,opposite=int(bad),hit=int(max(fe,le)<=.01 and not bad),strict=int(max(fe,le)<=.001 and not bad))
    t=pd.DataFrame(out)
    t.to_csv(DATA/'transfer_runs.csv',index=False)
    s=t.groupby(['policy','spin','sign']).agg(n=('id','size'),hit=('hit','sum'),strict=('strict','sum'),bad=('opposite','sum'),cx=('cx','first'),fmed=('freq_err','median'),lmed=('lambda_err','median'))
    s['lo'],s['hi']=zip(*[binomtest(int(k),48).proportion_ci(method='wilson') for k in s.hit])
    s.to_csv(DATA/'transfer_cells.csv')
    for by in [['policy'],['policy','sign']]:
        print(t.groupby(by).agg(n=('id','size'),hits=('hit','sum'),strict=('strict','sum'),bad=('opposite','sum'),cx=('cx','mean'),radial=('radial_cx','mean'),fmed=('freq_err','median'),lmed=('lambda_err','median')).to_string())
    for k in ['hit','strict']:
        g=t.groupby(['policy','spin','sign'])[k]
        means=g.mean().groupby('policy').mean()
        delta=means.hybrid-means.baseline
        ci=1.96*np.sqrt((g.var()/g.size()).sum())/12
        print(k,'stratified difference and descriptive normal intervals',delta,delta-ci,delta+ci)
if __name__=='__main__':run_transfer()
