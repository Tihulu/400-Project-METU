"""Singular-value block encoding of T/2. Keep the final factor for a literal
block, or omit it when only the flag probability is needed.
"""
from optimize import matrix
from ringdown import circuit
import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import UCRYGate

def encoder(T,full=True):
    # Classical synthesis, recomputed at the trial frequency. No access to
    # the current state or the target. Outputs a circuit, not singular data.
    U,s,Vh=np.linalg.svd(T*.5)
    if s.max()>1.+1e-12: raise ValueError('T/2 is not a contraction')
    q=QuantumCircuit(3)
    q.unitary(Vh,[0,1],label='V†')
    q.append(UCRYGate((2*np.arccos(np.clip(s,0.,1.))).tolist()),[2,0,1])
    if full:q.unitary(U,[0,1],label='U')
    return q

def compact_circuit(x,vote=True,full=False):
    q=QuantumCircuit(5 if vote else 3,3 if vote else 1)
    q.compose(circuit(x[2:]),[0,1],inplace=True)
    q.compose(encoder(matrix(x),full),[0,1,2],inplace=True)
    if vote:
        q.cx(2,3)
        q.cx(2,4)
        q.measure([2,3,4],[0,1,2])
    else:q.measure(2,0)
    return q
