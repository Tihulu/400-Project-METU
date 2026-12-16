"""Reproduce the two branches, numerical controls, and sampled readout."""
import csv
from pathlib import Path
import numpy as np
from ringdown import (MASS, SPIN, SPINS, BASES, LABELS, block, variational,
    physical, classical, check_depth, encode, pauli, sample, energy)

DATA=Path(__file__).parent/'data'
def write(name,items):
    with open(DATA/(name+'.csv'),'w',newline='') as f:
        out=csv.DictWriter(f, fieldnames=list(items[0]))
        out.writeheader()
        out.writerows(items)

def sweep():
    rows=[]; trace=[]; depth=[]; coeffs=[]; branches=[]
    for n,start in enumerate([.39-.09j,.355-.28j]):
        guess=start
        for spin in SPINS:
            if n==1 and spin==.875:
                # Deliberately skip the midpoint to test branch identification.
                jump,_,cost,coarse,_=variational(.90,guess)
                branches.append(dict(start=.85,end=.90,u=jump.real,v=-jump.imag,loss=cost,
                    distance_221=abs(jump-classical(.90,1)),distance_222=abs(jump-classical(.90,2))))
            z,angles,loss,res,hist=variational(spin,guess)
            if n==1 and spin==.9:
                branches.append(dict(start=.875,end=.90,u=z.real,v=-z.imag,loss=loss,
                    distance_221=abs(z-classical(.90,1)),distance_222=abs(z-classical(.90,2))))

            # qnm's root is evaluated only after the variational search.
            target=classical(spin,n)
            assert abs(z-target)<1e-5
            fields=dict(mode=220+n,spin=spin)
            f,g,t=physical(target)
            fq,gq,tq=physical(z)
            row={**fields,'u_ref':target.real,'v_ref':-target.imag,
                'u_vqe':z.real,'v_vqe':-z.imag,'abs_error':abs(z-target),
                'f_ref':f,'gamma_ref':g,'tau_ref':t,'f_vqe':fq,'gamma_vqe':gq,'tau_vqe':tq,
                'loss':loss,'nfev':res.nfev,'nit':res.nit,'status':res.status,
                'grad_inf':max(abs(res.jac)),'seed_u':guess.real,'seed_v':-guess.imag,
                **dict(zip(['u','v','w','p','q','r'],angles))}
            print(220+n,spin,abs(z-target),res.status,loss,flush=True)
            rows.append(row)
            if spin==SPIN:
                for i,x in enumerate(hist):
                    trace.append({**fields,'step':i,'u':x[0],'v':x[1],'cost':energy(x,spin)})
                for label,c in zip(LABELS,pauli(block(z,spin))):
                    coeffs.append({**fields,'label':label,'coefficient':c})
            if spin in (0,SPIN,.9):
                for N,L in [(16,12),(32,12),(64,12),(128,12),(192,12),(384,12),(384,6),(384,18)]:
                    a=check_depth(spin,z,N,L)
                    depth.append({**fields,'N':N,'L':L,'u':a.real,'v':-a.imag,'error':abs(a-target)})
            guess=z
    write('modes',rows)
    write('branches',branches)
    write('convergence',depth)
    write('trace',trace)
    write('pauli',coeffs)
    return rows

def sampling(rows,reps=100):
    summaries=[]; raw=[]; comparisons=[]
    for row in rows:
        if float(row['spin'])!=SPIN: continue
        mode=int(row['mode'])
        z=complex(float(row['u_vqe']),-float(row['v_vqe']))
        for detune in [0,.05]:
            trial=z+z.real*detune
            T=block(trial,SPIN)
            # Let the detuned point find its best possible state (classical SVD).
            if detune:
                angles=encode(np.linalg.svd(T)[2][-1].conj())
            else:
                angles=np.array([float(row[k]) for k in ('u','v','w','p','q','r')])
            coeff=pauli(T)
            for shots in (256,1024,4096,16384):
                seed=mode*100000+shots+int(detune*1e6)
                vals,counts,exact,se=sample(angles,coeff,shots,reps,seed)
                assert abs(exact - np.linalg.svd(T,compute_uv=False)[-1]**2)<1e-11
                fields=dict(mode=mode,detune=detune,shots=shots)
                summaries.append({**fields,'reps':reps,'seed':seed,'truth':exact,
                    'predicted_sd':se,'mean':vals.mean(),'sd':vals.std(ddof=1),
                    'rmse':np.mean((vals-exact)**2)**.5,'negative':int((vals<0).sum())})
                for k,v in enumerate(vals):
                    raw.append({**fields,'rep':k,'estimate':v,
                         **{basis+'_'+f'{j:02b}':int(counts[k,b,j])
                           for b,basis in enumerate(BASES) for j in range(4)}})
                if detune==0: continue
                other=[r for r in raw if r['mode']==mode and r['shots']==shots and r['detune']==0]
                wins=int(sum(v>r['estimate'] for r,v in zip(other,vals)))
                comparisons.append(dict(mode=mode,shots=shots,pairs=reps,ordered=wins))
    write('counts',raw)
    write('sampling',summaries)
    write('ordering',comparisons)

if __name__=='__main__':
    sampling(sweep())

