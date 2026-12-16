"""Fixed-circuit noise controls. Run with python gates/stress.py from the study.
Local only. Uses neither a hardware service nor any quantum optimization calls.
"""
from pathlib import Path
import csv
import math
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from optimize import ANGLES, ROOT, ancilla_circuit, init, matrix, save
from replicate import Q, vote_circuit
from ringdown import encode
import numpy as np
from qiskit import qasm2, transpile
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error

DEP = (0., .001, .005)
FLIP = (0., .01)
POINTS = ('start', 'fit', 'detuned')
READOUTS = ('ancilla', 'vote')


def parameters():
    """Keep the original physical damping rate when raising frequency by 5%."""
    with (ROOT / 'experiments/baseline.csv').open() as f:
        for record in csv.DictReader(f):
            mode = int(record['mode'])
            fit = np.array([float(record[k]) for k in ('u', 'v', *ANGLES)])
            trial = fit.copy()
            trial[0] *= 1.05
            trial[2:] = encode(np.linalg.svd(matrix(trial))[2][-1].conj())
            yield mode, dict(start=init(mode), fit=fit, detuned=trial)


def compiled(x, readout):
    """Match the study's unrestricted-connectivity resource benchmark."""
    qc = (vote_circuit(x) if readout == 'vote'
          else ancilla_circuit(matrix(x), x[2:]))
    return transpile(qc, basis_gates=['rz','sx','x','cx'],
                     optimization_level=1, seed_transpiler=19)


def export(qc):
    # qelib1.inc in strict OpenQASM 2 omits sx. The following U3 is SX up
    # to global phase. Neither the placement nor the number of CX gates changes.
    return qasm2.dumps(qc).replace('\nsx ', '\nu3(pi/2,-pi/2,pi/2) ')+'\n'


def probabilities(qc, dep):
    """Exact density-matrix probabilities before assigning recorded bits."""
    nm = NoiseModel()
    if dep:
        nm.add_all_qubit_quantum_error(depolarizing_error(dep, 2), ['cx'])
    sim = AerSimulator(method='density_matrix', noise_model=nm,
                       max_parallel_threads=1, fusion_enable=False,
                       enable_truncation=False, zero_threshold=1e-22)
    bare = qc.remove_final_measurements(inplace=False)
    bare.save_probabilities(list(range(2, qc.num_qubits)), label='distribution')
    data = sim.run(bare, shots=None).result().data(0)['distribution']
    p = np.asarray(data, dtype=float)
    if abs(p.sum()-1.) > 1e-11 or p.min() < -1e-12:
        raise ArithmeticError('Invalid density matrix')
    # Round-off at a null may be slightly negative. Clip these only.
    return p.clip(0., 1.)


def assigned_zero(probs, flip):
    """Classical independent bit flips and majority decoding, no sampling."""
    n = len(probs)
    width = n.bit_length()-1
    assert width in (1, 3) and n == 2**width
    return sum(p * flip**d * (1.-flip)**(width-d)
               for i, p in enumerate(probs)
               for j in range(n) if 2*j.bit_count() < width
               for d in [(i^j).bit_count()])


def generate():
    (HERE/'qasm').mkdir(exist_ok=True)
    rows, manifest = [], []
    for mode, points in parameters():
        for readout in READOUTS:
            circuits = {name:compiled(x,readout) for name,x in points.items()}
            for name,qc in circuits.items():
                filename = f'qasm/{mode}-{readout}-{name}.qasm'
                (HERE/filename).write_text(export(qc),encoding='ascii')
                manifest.append(dict(mode=mode,readout=readout,point=name,file=filename,
                    qubits=qc.num_qubits,depth=qc.depth(),cx=qc.count_ops()['cx'],
                    **dict(zip(('u','v',*ANGLES),points[name]))))
            start = circuits['start']
            for dep in DEP:
                populations = {name:probabilities(qc,dep) for name,qc in circuits.items()}
                for flip in FLIP:
                    p = {name:assigned_zero(x,flip) for name,x in populations.items()}
                    gap = p['detuned']-p['fit']
                    sd = math.sqrt(sum(p[k]*(1-p[k]) for k in ('fit','detuned'))/Q)
                    rows.append(dict(mode=mode,readout=readout,dep=dep,flip=flip,
                        qubits=start.num_qubits,depth=start.depth(),cx=start.count_ops()['cx'],
                        **{'p_'+k:v for k,v in p.items()},gap=gap,z_9216=gap/sd))
    save(HERE/'stress.csv',rows)
    save(HERE/'circuits.csv',manifest)


if __name__ == '__main__':
    generate()
