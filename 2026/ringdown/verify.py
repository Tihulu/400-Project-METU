"""Audit stored runs, raw counts and model equations with no re-optimization."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize._numdiff import approx_derivative
from ringdown import (MASS, SPIN, SPINS, P, LABELS, BASES, gradient, energy,
                      classical, physical, block, encode, circuit, pauli,
                      outcome_weights, Statevector)
from readout import dilation

def table(name):
    with open(Path(__file__).parent/'data'/(name+'.csv')) as f:
        return list(csv.DictReader(f))

def angles(r):
    return np.array([float(r[k]) for k in ('u','v','w','p','q','r')])

def check():
    modes=table('modes')
    assert len(modes)==2*len(SPINS)==46
    assert {(int(r['mode']),float(r['spin'])) for r in modes}=={(n,s) for n in (220,221) for s in SPINS}
    np.testing.assert_allclose(classical(0,0),.373671684418-.088962315689j,atol=2e-11,rtol=0)
    for r in modes:
        s=float(r['spin'])
        z=complex(float(r['u_vqe']),-float(r['v_vqe']))
        ref=classical(s,int(r['mode'])-220)
        np.testing.assert_allclose(ref,complex(float(r['u_ref']),-float(r['v_ref'])),rtol=0,atol=1.e-10)
        assert abs(z-ref)<1e-5
        T=block(z,s)
        np.testing.assert_allclose(np.tensordot(pauli(T),P,axes=1),T.conj().T@T,atol=5e-14)
        v=Statevector.from_instruction(circuit(angles(r))).data
        assert np.linalg.norm(T@v)**2<1.e-12
        np.testing.assert_allclose(physical(z),[float(r[k+'_vqe']) for k in ('f','gamma','tau')],rtol=1e-11)
        np.testing.assert_allclose(physical(z,2*MASS),np.array(physical(z))*[.5,.5,2])
    print("All 46 eigenfrequencies, Pauli reconstructions, circuits and unit conversions passed.")
    rng=np.random.default_rng(26)
    for s in [0,.68,.9]:
        x=np.r_[.51,.19,rng.uniform(-2,2,6)]
        numerical=approx_derivative(lambda y:energy(y,s),x,method='3-point')
        np.testing.assert_allclose(numerical,gradient(x,s),rtol=2.e-6,atol=2.e-8)
    for r in table('branches'):
        z=complex(float(r['u']),-float(r['v']))
        for n in [1,2]:
            assert abs(float(r['distance_'+str(220+n)])-abs(z-classical(.90,n)))<1.e-10
    assert max(float(r['error']) for r in table('convergence') if int(r['N'])==192)<1e-10
    print("Classical gradients, depth controls and root labels passed.")
    estimates={}; anc={}; shared={}
    for r in modes:
        if float(r['spin'])!=SPIN:continue
        n=int(r['mode'])
        for delta in [0.,.05]:
            z=complex(float(r['u_vqe']),-float(r['v_vqe']))
            T=block(z+z.real*delta,SPIN)
            a=angles(r) if delta==0 else encode(np.linalg.svd(T)[2][-1].conj())
            qc,p=dilation(T,a)
            assert abs(4*p-np.linalg.svd(T,compute_uv=False)[-1]**2)<1e-11
            coeff=pauli(T)
            shared[n,delta]=coeff[0],outcome_weights(coeff)
    for r in table('counts'):
        n,d,k,j=int(r['mode']),float(r['detune']),int(r['shots']),int(r['rep'])
        data=np.array([[int(r[b+'_'+f'{i:02b}']) for i in range(4)] for b in BASES])
        assert (data.sum(axis=1)==k).all()
        c,w=shared[n,d]
        result=c+(w*data).sum()/k
        assert abs(result-float(r['estimate']))<1e-12
        estimates[n,d,k,j]=result
    for r in table('ancilla_counts'):
        n,d,k,j=int(r['mode']),float(r['detune']),int(r['budget']),int(r['rep'])
        assert int(r['zero'])+int(r['one'])==k
        anc[n,d,k,j]=int(r['zero'])
    assert len(anc)==len(estimates)==1600
    for r in table('ordering'):
        n,k=int(r['mode']),int(r['shots'])
        assert sum(estimates[n,.05,k,j]>estimates[n,0,k,j] for j in range(100))==int(r['ordered'])
    for r in table('ancilla'):
        n,d,k=int(r['mode']),float(r['detune']),int(r['budget'])
        assert sum(anc[n,d,k,j]>0 for j in range(100))==int(r['positive'])
        if d==0:assert int(r['positive'])==0
    for r in table('sampling'):
        n,d,k=int(r['mode']),float(r['detune']),int(r['shots'])
        a=np.array([estimates[n,d,k,j] for j in range(100)])
        np.testing.assert_allclose([a.mean(),a.std(ddof=1)],[float(r['mean']),float(r['sd'])],atol=1e-12)
    print("3,200 estimates rebuilt from 16,000 simulated circuit count records.")
    for r in table('observations'):
        pred=next(q for q in modes if q['mode']==r['mode'] and float(q['spin'])==SPIN)
        assert float(r['low'])<=float(pred[r['quantity']+'_ref'])<=float(r['high'])
    print("Reference point inside all six published marginal intervals.")
if __name__=='__main__':check()

