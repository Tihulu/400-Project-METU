"""Alternative residual readout. Run after study.py, from this directory."""
import csv
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator
from ringdown import SPIN, block, encode, circuit, measurement_circuits
from study import write, DATA

def sqrt_psd(A):
    e,U=np.linalg.eigh(A)
    assert e.min()>-1.e-12
    return (U*np.sqrt(np.maximum(e,0)))@U.conj().T

def dilation(T,angles):
    # ||T||_2 <= ||T||_F = 2 as each row has unit norm.
    B=T/2
    D=B.conj().T
    U=np.block([[B,sqrt_psd(np.eye(4)-B@D)],
                [sqrt_psd(np.eye(4)-D@B),-D]])
    assert np.allclose(U.conj().T@U,np.eye(8),rtol=0,atol=2e-13)
    qc=QuantumCircuit(3,1)
    qc.compose(circuit(angles),[0,1],inplace=True)
    qc.unitary(U,[0,1,2],label='residual')
    prob=Statevector.from_instruction(qc).probabilities([2])[0]
    qc.measure(2,0)
    return qc,prob

def cx(qc):
    gates=transpile(qc,basis_gates=['rz','sx','x','cx'],optimization_level=1,seed_transpiler=19)
    return gates.count_ops().get('cx',0)

def run(reps=100):
    rows=list(csv.DictReader(open(DATA/'modes.csv')))
    backend=AerSimulator(method='statevector',max_parallel_threads=1)
    raw=[]; summary=[]
    for row in rows:
        if float(row['spin'])!=SPIN: continue
        mode=int(row['mode'])
        z=complex(float(row['u_vqe']),-float(row['v_vqe']))
        for detune in (0,.05):
            T=block(z+z.real*detune,SPIN)
            angles=encode(np.linalg.svd(T)[2][-1].conj()) if detune else np.array(
                [float(row[k]) for k in ('u','v','w','p','q','r')])
            qc,p=dilation(T,angles)
            assert abs(4*p-np.linalg.svd(T,compute_uv=False)[-1]**2)<1e-11
            n_gate=cx(qc)
            n_base=cx(measurement_circuits(angles)[-1])
            for settings in [256,1024,4096,16384]:
                budget=9*settings
                seed=mode*200000+settings+int(detune*1.e6)
                counts=backend.run([qc]*reps, shots=budget,seed_simulator=seed).result().get_counts()
                hits=np.array([d.get('0',0) for d in counts])
                fields=dict(mode=mode,detune=detune,budget=budget)
                for k,v in enumerate(hits):
                    raw.append({**fields,'rep':k,'zero':v,'one':budget-v})
                summary.append({**fields,'seed':seed,'reps':reps,'p0':p,
                    'prob_any':-np.expm1(budget*np.log1p(-p)),'positive':int((hits>0).sum()),
                    'mean':4*hits.mean()/budget,'rmse':np.mean((4*hits/budget-4*p)**2)**.5,
                    'cx_pauli':n_base,'cx_dilation':n_gate})
                print(summary[-1],flush=True)
    write('ancilla_counts',raw)
    write('ancilla',summary)

if __name__=='__main__': run()

