"""Tridiagonal block encoding with two offset labels and no SVD.

Qiskit wires 0,...,q-1 hold the system. Wires q and q+1 are respectively
the low and high bits of the label. Only |00> is initially occupied.
"""
from pathlib import Path
import csv
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import UCRYGate, UCRZGate, DiagonalGate
from qiskit.quantum_info import Statevector

ROOT=Path(__file__).resolve().parent
SYSTEM_SIZES=range(2,7)
OFFSETS=(0,1,-1,0)


def bands(T):
    """t[label, row] is T[row, row-offset], zero-padded at the two ends."""
    T=np.asarray(T,dtype=complex)
    if T.ndim!=2 or T.shape[0]!=T.shape[1]:
        raise ValueError('T must be square')
    d=T.shape[0]
    if d<4 or d&(d-1):
        raise ValueError('Expected dimension 2**q with q >= 2')
    if not np.all(np.isfinite(T)):
        raise ValueError('Matrix contains nonfinite entries')
    if np.any(np.tril(T,-2)) or np.any(np.triu(T,2)):
        raise ValueError('Nonzero entry outside the three diagonals')
    t=np.zeros((4,d),complex)
    t[0]=np.diag(T)
    t[1,1:]=np.diag(T,-1)
    t[2,:-1]=np.diag(T,1)
    if not np.allclose(np.sum(np.abs(t)**2,axis=0),1.,atol=2e-12,rtol=0.):
        raise ValueError('Every row must have unit norm')
    return t


def shift(q):
    """Compute j -> j + low - high modulo 2**q, preserving the label.

    The Fourier transform omits swaps. Its wire k has phase pi*j/2**k.
    The two label bits therefore contribute opposite phase increments.
    """
    ft=QuantumCircuit(q,name='QFT-no-swaps')
    for k in reversed(range(q)):
        ft.h(k)
        for j in reversed(range(k)):
            ft.cp(np.pi/(1<<(k-j)),j,k)
    qc=QuantumCircuit(q+2,name='shift')
    qc.compose(ft,range(q),inplace=True)
    for k in range(q):
        if k==0:
            qc.cz(q,k)
            qc.cz(q+1,k)
        else:
            qc.cp(np.pi/(1<<k),q,k)
            qc.cp(-np.pi/(1<<k),q+1,k)
    qc.compose(ft.inverse(),range(q),inplace=True)
    return qc


def unprepare(t):
    """Adjoint of a row-controlled preparation of conjugated band entries."""
    d=t.shape[1]
    q=d.bit_length()-1
    wires=list(range(q))
    lo,hi=q,q+1
    qc=QuantumCircuit(q+2,name='row-adjoint')
    # For 00,01,10 these three controls apply phases f0,f1,f2. The
    # unoccupied row-preparation amplitude at 11 permits any fourth phase.
    f0,f1,f2=np.angle(t[:3])
    qc.append(DiagonalGate(np.exp(.5j*(f1+f2)).tolist()),wires)
    qc.append(UCRZGate((f1-f0).tolist()),[lo,*wires])
    qc.append(UCRZGate((f2-f0).tolist()),[hi,*wires])
    a,b,c=np.abs(t[:3])
    lo_angles=np.r_[-2*np.arctan2(b,a),np.zeros(d)]
    hi_angles=-2*np.arctan2(c,np.hypot(a,b))
    qc.append(UCRYGate(lo_angles.tolist()),[lo,*wires,hi])
    qc.append(UCRYGate(hi_angles.tolist()),[hi,*wires])
    return qc


def encoder(T):
    """Return a q+2 wire circuit with top-left block T/2."""
    t=bands(T)
    return _assemble(t)


def _assemble(t):
    q=t.shape[1].bit_length()-1
    qc=QuantumCircuit(q+2,name='tridiagonal')
    qc.h(q)
    qc.h(q+1)
    qc.compose(shift(q),inplace=True)
    qc.compose(unprepare(t),inplace=True)
    return qc


def compile_encoder(circuit):
    """Encoder only. No state preparation, readout, routing or ancillary wires."""
    return transpile(circuit,basis_gates=['rz','sx','x','cx'],
                     optimization_level=1,seed_transpiler=19)


def encoder_bands(upper,diag,lower):
    """O(d) synthesis inputs, ordered as kernel.bands. Supply d entries per band."""
    u,b,l=(np.asarray(x,dtype=complex) for x in (upper,diag,lower))
    d=b.size
    if d<4 or d&(d-1) or any(t.shape!=(d,) for t in (u,b,l)):
        raise ValueError('Three equal-length vectors with d=2**q and q >= 2 required')
    if u[-1]!=0 or l[0]!=0:
        raise ValueError('Upper and lower boundary padding must vanish')
    t=np.stack([b,l,u,np.zeros_like(b)])
    if not np.all(np.isfinite(t)) or not np.allclose(
            np.sum(np.abs(t)**2,axis=0),1.,atol=2e-12,rtol=0.):
        raise ValueError('Every row must be finite and have unit norm')
    return _assemble(t)


def top_block(circuit):
    """Read the entire flag-00 block using a validation-only reference register."""
    from qiskit_aer import AerSimulator
    q=circuit.num_qubits-2
    d=1<<q
    # Prepare a maximally entangled sum of column indices. The reference
    # adds q wires only in this test and does not affect the encoder counts.
    qc=QuantumCircuit(2*q+2)
    for k in range(q):
        qc.h(k+q+2)
        qc.cx(k+q+2,k)
    qc.compose(circuit,range(q+2),inplace=True)
    flat=transpile(qc,basis_gates=['rz','ry','rx','cx','h','x','sx','cz','cp'],
                   optimization_level=0,seed_transpiler=19)
    flat.save_statevector()
    backend=AerSimulator(method='statevector',max_parallel_threads=1)
    result=backend.run(flat,shots=None).result()
    if not result.success: raise RuntimeError(result.status)
    state=np.asarray(result.get_statevector())
    return np.sqrt(d)*state.reshape(d,4,d)[:,0,:].T


def statevector_probability(circuit,psi):
    """Qiskit Statevector check with a supplied normalized system vector."""
    d=1<<(circuit.num_qubits-2)
    y=np.asarray(psi,dtype=complex)
    if y.shape!=(d,) or not np.isclose(np.vdot(y,y),1,atol=1e-12,rtol=0):
        raise ValueError('Input must be a normalized system vector')
    vec=Statevector(np.pad(y,(0,3*d))).evolve(circuit)
    return float(np.sum(abs(vec.data[:d])**2))


def controls(mode,z,q):
    from kernel import matrix,bands as radial_bands
    d=1<<q
    T=matrix(z,d)
    logical=encoder_bands(*radial_bands(z,d))
    native=compile_encoder(logical)
    block=top_block(logical)
    built=top_block(native)
    # Separate direct checks, with no reference qubits or measurements.
    seed=612000+10*mode+q
    rng=np.random.default_rng(seed)
    psi=rng.normal(size=d)+1j*rng.normal(size=d)
    psi/=np.linalg.norm(psi)
    vecs=[psi,np.eye(d)[0],np.eye(d)[-1],
          (np.eye(d)[0]+1j*np.eye(d)[-1])/np.sqrt(2),
          np.exp(2j*np.pi*np.arange(d)/d)/np.sqrt(d)]
    predicted=[np.linalg.norm(T@y)**2/4 for y in vecs]
    observed=[statevector_probability(native,y) for y in vecs]
    errs=dict(block_error=np.linalg.norm(block-T/2),compiled_error=np.linalg.norm(built-T/2),
              probability_error=max(abs(a-b) for a,b in zip(predicted,observed)),
              boundary_error=max(abs(built[0,-1]),abs(built[-1,0])))
    if max(errs.values())>1e-10:raise ArithmeticError(errs)
    return dict(mode=mode,q=q,d=d,qubits=native.num_qubits,cx=native.count_ops()['cx'],
                depth=native.depth(),**errs,seed=seed,n_vectors=len(vecs),
                random_expected=predicted[0],random_observed=observed[0],
                u=z.real,v=-z.imag,shots=0)


if __name__=='__main__':
    from kernel import START
    rows=[]
    for mode,z in START.items():
        for q in SYSTEM_SIZES:
            record=controls(mode,z,q)
            rows.append(record)
            print(record,flush=True)
    path=ROOT/'data/sparse.csv'
    path.parent.mkdir(exist_ok=True)
    with path.open('w',newline='',encoding='utf-8') as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)
