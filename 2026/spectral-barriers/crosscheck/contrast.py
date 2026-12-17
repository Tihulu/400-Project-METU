"""Offline contrast scans. Diagonalization is confined to this diagnostic."""
from trial import *
from compare import reference,C
from modal.modal import mat
from operators import angular
from basis import atfreq
def prob(s,w,n,degrees):
    # Desired QSP response is the squared failure amplitude.
    m=degrees[:,None]
    y=np.sqrt(np.clip(1-s*s/n,0,1))*np.cosh(C/m)
    # Stable 1-y via (1-y²)/(1+y), even when c/m is tiny.
    gap=((s*s/n)*np.cosh(C/m)**2-np.sinh(C/m)**2)/(1+y)
    phase=2*np.arcsin(np.sqrt((gap/2).astype(complex)))
    return (np.cos(m*phase).real/np.cosh(C))**2@w
def run():
    out=[]
    t=reference()
    arrays=[]
    for a in SPINS:
      for sg in (1,-1):
        z,u=t[a,sg]
        for n in (8,16,32,64,128,256):
          for method in ('nodal','scaled','integral','modal'):
            deg=2**np.arange(2,26)-1
            signals=[]
            for shift in (0.,.01):
                w=z*(1+shift)
                lam=angular(w,a,.4,-1,sg,13)
                A=mat(w,a,lam,n) if method=='modal' else operator(method,w,a,lam,n)
                _,s,V=np.linalg.svd(A)
                weight=abs(V.sum(axis=1)/np.sqrt(n))**2 if method=='nodal' else abs(V[:,0])**2
                p=prob(s,weight,n,deg)
                assert abs(weight.sum()-1)<1e-10
                signals.append(p)
                arrays.append(dict(spin=a,sign=sg,n=n,method=method,shift=shift,
                              sv1=s[-1],sv2=s[-2],weight1=weight[-1],weight2=weight[-2],max_weight=weight.max(),weight_index=n-int(weight.argmax())))
            diff=signals[0]-signals[1]
            for m,p1,p2,delta in zip(deg,*signals,diff):
                out.append(dict(spin=a,sign=sg,n=n,method=method,degree=m,ref_p=p1,offset_p=p2,contrast=delta,cx=2*n*(n-1)*m+(m-1)*(n-2)))
    d=pd.DataFrame(out)
    d.to_csv(DATA/'contrast.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame(arrays).to_csv(DATA/'weights.csv',index=False)
    for th in [.05,.1,.2]:
        g=d[d.contrast>=th].groupby(['spin','sign','n','method']).first().reset_index()
        print(th,g.groupby(['method','n']).agg(ncases=('degree','size'),median_degree=('degree','median'),cx=('cx','median')).to_string())
if __name__=='__main__':run()
