"""Offline compact-encoder controls. No parameter updates, shots or device jobs."""
from pathlib import Path
import math
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))

from optimize import ancilla_circuit, matrix, save, vector
from compact import encoder, compact_circuit
from gates.stress import (DEP, FLIP, Q, READOUTS, assigned_zero, export,
                          parameters, probabilities)
from gate_search import compiler
from replicate import vote_circuit
import numpy as np
from qiskit import qasm2
from qiskit.quantum_info import Operator

ENCODINGS = ('dense','full','flag')


def phase_match(actual, ideal):
    """Use one phase inferred from the entire matrix, including both flag sectors."""
    overlap = np.vdot(ideal,actual)
    if abs(overlap)<1.e-10:
        raise ArithmeticError('No common phase')
    return actual*(overlap.conjugate()/abs(overlap))


def op(qc):
    return Operator(qc.remove_final_measurements(inplace=False)).data


def build(x,encoding,readout):
    """Return isolated encoder and complete query, both compiled."""
    T = matrix(x)
    if encoding == 'dense':
        single = ancilla_circuit(T,x[2:])
        enc = single.copy_empty_like()
        enc.append(single.data[-2].operation,[0,1,2])
        query = vote_circuit(x) if readout=='vote' else single
    else:
        enc = encoder(T,full=encoding=='full')
        query = compact_circuit(x, vote=readout=='vote', full=encoding=='full')
    compiled = compiler().run([enc,query],num_processes=1)
    return compiled[0],compiled[1],query


def expected(T, encoding):
    """Form all four blocks analytically in the flag-first basis."""
    B = T/2
    U,s,Vh = np.linalg.svd(B)
    D = np.diag(np.sqrt(np.maximum(0.,1.-s**2)))
    if encoding=='dense':
        return np.block([[B, U@D@U.conj().T], [Vh.conj().T@D@Vh,-B.conj().T]])
    left = U if encoding=='full' else np.eye(4)
    a = left@np.diag(s)@Vh
    b = left@D@Vh
    return np.block([[a,-b],[b,a]])


def validate(x,encoding,readout,path=None):
    """Check all columns, the flag-zero block, its Gram matrix and one prepared state."""
    enc,qc,original = build(x,encoding,readout)
    T = matrix(x)
    target = expected(T,encoding)
    W = phase_match(op(enc),target)
    A = W[:4,:4]
    prepared = op(qc)
    logical = op(original)
    prob = float(np.linalg.norm(matrix(x)@vector(x[2:]))**2/4)
    # Qiskit ordering is |q4 q3 q2 q1 q0> for majority readout.
    decoded = sum(abs(v)**2 for i,v in enumerate(prepared[:,0])
                  if 2*(i>>2).bit_count() < qc.num_qubits-2)
    values = dict(qubits=qc.num_qubits,encoder_cx=enc.count_ops()['cx'],
                  cx=qc.count_ops()['cx'],depth=qc.depth(),
                  operator_error=np.linalg.norm(W-target),
                  query_error=np.linalg.norm(phase_match(prepared,logical)-logical),
                  block_error=np.linalg.norm(A-target[:4,:4]),
                  literal_error=np.linalg.norm(A-T/2),
                  gram_error=np.linalg.norm(A.conj().T@A-T.conj().T@T/4),
                  probability_error=abs(decoded-prob),qasm_error='',file='')
    if path:
        text=export(qc)
        if path.startswith('compact_qasm/'):
            (HERE/path).write_text(text,encoding='ascii')
        rebuilt=qasm2.load(str(HERE/path),strict=True)
        values.update(file=path,qasm_error=np.linalg.norm(
            phase_match(op(rebuilt),logical)-logical))
    if any(v != '' and v>1e-10 for k,v in values.items()
           if k.endswith('_error') and not (k=='literal_error' and encoding=='flag')):
        raise ArithmeticError(values)
    return qc,values


def generate():
    (HERE/'compact_qasm').mkdir(exist_ok=True)
    records,checks=[],[]
    for mode,points in parameters():
        for encoding in ENCODINGS:
            for readout in READOUTS:
                circuits={}
                for point,x in points.items():
                    path=None
                    if point=='start':
                        path=(f'qasm/{mode}-{readout}-start.qasm' if encoding=='dense'
                              else f'compact_qasm/{mode}-{encoding}-{readout}.qasm')
                    qc,check=validate(x,encoding,readout,path)
                    circuits[point]=qc
                    checks.append(dict(mode=mode,point=point,encoding=encoding,
                                       readout=readout,**check))
                    if point=='start':
                        resources={k:check[k] for k in ('qubits','depth','cx','encoder_cx')}
                for dep in DEP:
                    distrib={point:probabilities(qc,dep) for point,qc in circuits.items()}
                    for flip in FLIP:
                        p={k:assigned_zero(v,flip) for k,v in distrib.items()}
                        gap=p['detuned']-p['fit']
                        sd=math.sqrt(sum(p[k]*(1-p[k]) for k in ('detuned','fit'))/Q)
                        records.append(dict(mode=mode,encoding=encoding,readout=readout,
                             dep=dep,flip=flip,**resources,**{'p_'+k:v for k,v in p.items()},
                             gap=gap,z_9216=gap/sd))
    save(HERE/'compact_checks.csv',checks)
    save(HERE/'compact_stress.csv',records)


if __name__=='__main__':
    generate()
