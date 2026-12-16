"""Exploratory noiseless trajectory control and first-step signal to noise.
This module is isolated from finite-shot execution.
"""
import numpy as np
from kernel import START,DATA,matrix,save
from search import QS,initialize,geometry,ask,MONITOR,size
from score import read

def ideal(zs,xs):
    return np.array([np.linalg.norm(matrix(z,len(x))@x)**2/4 for z,x in zip(zs,xs)])

def controls():
    refs={int(r['mode']):complex(float(r['z_real']),float(r['z_imag'])) for r in read('roots')}
    logs=[]
    steps=[]
    for m in START:
        for q in QS:
            d=2**q
            z=START[m]
            w=initialize(z,d)
            M=matrix(z,d)
            sv=np.linalg.svd(M,compute_uv=False)
            Q,L,h=geometry(z,w,0)
            for i in range(11):
                logs.append(dict(mode=m,q=q,d=d,step=i,u=z.real,v=-z.imag,rel_error=abs(z-refs[m])/abs(refs[m]),p=ideal([z],[w])[0]))
                if i==10:break
                probes,update=ask(z,w,i)
                p=ideal(*probes)
                if i==0:
                    pa,pb=p[::2],p[1::2]
                    sd=np.sqrt(pa*(1-pa)+pb*(1-pb))
                    snr=(pa-pb)/sd
                    delta=-.53*L@((pa-pb)/h)
                    gain=.53*L/h
                    for j in [-2,-1]:
                        se=np.linalg.norm(gain[j]*sd/np.sqrt(MONITOR))
                        steps.append(dict(mode=m,q=q,d=d,axis='u' if j==-2 else 'v',s_min=sv[-1],cond_t=sv[0]/sv[-1],
                            cond_j=np.linalg.cond(L),h=h[j],p_plus=pa[j],p_minus=pb[j],abs_pair_snr_9216=abs(snr[j])*np.sqrt(MONITOR),
                            abs_pair_snr_fixed=abs(snr[j])*np.sqrt(size(d,'fixed')),mean_delta=delta[j],sd_delta_9216=se,
                            abs_delta_snr_9216=abs(delta[j])/se,shots_snr_one=MONITOR*(se/delta[j])**2))
                # Fractional probabilities supplied ONLY for this exact control.
                z,w=update(p,1.)
            print(m,d,'ideal end err %',round(logs[-1]['rel_error']*100,5),'condJ',round(steps[-1]['cond_j'],1),'SNR u,v',*[round(r['abs_delta_snr_9216'],5) for r in steps[-2:]])
    save(DATA/'exact.csv',logs)
    save(DATA/'first_step.csv',steps)

if __name__=='__main__': controls()
