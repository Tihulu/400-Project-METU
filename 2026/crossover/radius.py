"""Exploratory radius sweep on the same ten-step noiseless control.
Inputs are the initial guesses. The reference roots only score the output.
"""
import numpy as np
from kernel import START, DATA, save, matrix
from search import QS,initialize,geometry,move,MONITOR
from score import read
from diagnostics import ideal

def limit(L,h,p,basis,z,psi,i):
    g=.53/(1+.38*i)
    v=-g*L@((p[::2]-p[1::2])/h)
    clip=max(1.,np.linalg.norm(v[:-2])*(1+.25*i)/.095,np.linalg.norm(v[-2:])*(1+.29*i)/.014)
    new,x=move(z,psi,basis,(v/clip)[None,:])
    return new[0],x[0]*np.exp(-1j*np.angle(x[0,0])),v,clip

def exact_limit(z,w,basis,i):
    def diff(h):return (matrix(z+h,len(w))-matrix(z-h,len(w)))@w/4.e-6
    M=matrix(z,len(w))
    E=np.column_stack((M@basis,diff(2.e-6),diff(-2.e-6j)))
    rhs=M@w
    step=np.linalg.solve(np.vstack((E.real,E.imag)),np.r_[rhs.real,rhs.imag])
    return -.53/(1+.38*i)*step

def sweep():
    refs={int(r['mode']):complex(float(r['z_real']),float(r['z_imag'])) for r in read('roots')}
    results=[]
    for mode,z0 in START.items():
        for q in QS:
            d=2**q
            for factor in (1.,.5,.25,.125,.0625,.03125,.015625,.0078125):
                z=z0
                w=initialize(z,d)
                for i in range(10):
                    basis,L,h=geometry(z,w,i)
                    h=h*factor
                    jumps=np.stack(((L*h).T,-(L*h).T),axis=1).reshape(4*d,-1)
                    p=ideal(*move(z,w,basis,jumps))
                    nz,nw,direction,clip=limit(L,h,p,basis,z,w,i)
                    if i==0:
                        linear=exact_limit(z,w,basis,i)
                        # Relative bias in the two spectral coordinates, before clipping.
                        err=np.linalg.norm(direction[-2:]-linear[-2:])/np.linalg.norm(linear[-2:])
                        V=p*(1-p)
                        sd=np.linalg.norm(.53*L[-2:,:]/h*np.sqrt((V[::2]+V[1::2])/MONITOR))
                        a=dict(mode=mode,q=q,d=d,radius_factor=factor,clip=clip,
                            raw_du=direction[-2],raw_dv=direction[-1],linear_du=linear[-2],linear_dv=linear[-1],
                            relative_vector_bias=err,rms_noise_9216=sd,linear_to_noise=np.linalg.norm(linear[-2:])/sd)
                    z,w=nz,nw
                e=abs(z-refs[mode])/abs(refs[mode])
                results.append(dict(**a,final_u=z.real,final_v=-z.imag,rel_error=e,hit=int(e<=.01 and min(refs,key=lambda k:abs(refs[k]-z))==mode)))
    save(DATA/'radius.csv',results)
    for r in results:
        if r['mode']==221 and r['d']==64:print(*[round(r[f],7) for f in ('radius_factor','relative_vector_bias','rms_noise_9216','linear_to_noise','rel_error')])

if __name__=='__main__':sweep()
