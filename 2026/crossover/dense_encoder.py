"""Dense SVD flag readout for a retained Kerr recurrence block.

The measured quantity would be ||T psi||^2/4. The retained system output is
not T psi/2. Resources cover the encoder only. No sampling or optimization.
"""
import csv
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import UCRYGate
from qiskit.quantum_info import Operator

ROOT = Path(__file__).resolve().parent
BASIS = ("rz", "sx", "x", "cx")
N = 192
TOL = 1e-8


def encoder(T):
    """Synthesize a flag-only readout for any 2^q square T with ||T||_2 <= 2."""
    T = np.asarray(T, dtype=complex)
    if T.ndim != 2 or T.shape[0] != T.shape[1]:
        raise ValueError("Expected a square matrix")
    d = T.shape[0]
    if d < 2 or d & (d-1) or not np.isfinite(T).all():
        raise ValueError("Expected a finite matrix of dimension 2^q, q >= 1")
    q = d.bit_length() - 1
    _, singular, vh = np.linalg.svd(T / 2)
    if singular[0] > 1 + 1e-12:
        raise ValueError("T/2 is not a contraction")
    circuit = QuantumCircuit(q+1)
    circuit.unitary(vh, list(range(q)), label="V†")
    angles = 2*np.arccos(np.clip(singular, 0., 1.))
    # UCRY takes the target first. The flag is the most significant Qiskit bit.
    circuit.append(UCRYGate(angles.tolist()), [q, *range(q)])
    return circuit


def compile_encoder(circuit):
    """All-to-all compilation with the same basis as the four-amplitude study."""
    return transpile(circuit, basis_gates=list(BASIS), optimization_level=1,
                     seed_transpiler=19)


def errors(T, before, after):
    """Spectral norms of the two Gram residuals and the phase-aligned unitary gap."""
    d = len(T)
    target = T.conj().T @ T / 4
    def gram_error(unitary):
        a = unitary[:d, :d]
        return float(np.linalg.norm(a.conj().T @ a - target, ord=2))
    overlap = np.vdot(before, after)
    aligned = after * np.exp(-1j*np.angle(overlap))
    return dict(gram_error=gram_error(before), compiled_error=gram_error(after),
                phase_error=float(np.linalg.norm(before-aligned, ord=2)))


def benchmark(mode, z, q):
    from kernel import matrix
    d = 2**q
    T = matrix(z, d, N=N, spin=.68, L=12)
    circuit = encoder(T)
    compiled = compile_encoder(circuit)
    checks = errors(T, Operator(circuit).data, Operator(compiled).data)
    if not all(v < TOL for v in checks.values()):
        raise ArithmeticError((mode, q, checks))
    ops = compiled.count_ops()
    if set(ops) - set(BASIS) or compiled.num_qubits != q+1:
        raise ValueError("Unexpected compilation basis or wire count")
    return dict(mode=mode, q=q, d=d, qubits=compiled.num_qubits, cx=ops.get("cx", 0),
                depth=compiled.depth(), **checks, single_qubit=compiled.size()-ops.get("cx", 0),
                n_last=N, spin=.68, ell_max=12, z_real=z.real, z_imag=z.imag,
                norm_t_over_2=float(np.linalg.norm(T, ord=2)/2))


def main():
    from kernel import START
    rows = []
    for q in range(2, 7):
        for mode, z in sorted(START.items()):
            row = benchmark(mode, z, q)
            rows.append(row)
            print(mode, q, row["cx"], row["depth"], row["compiled_error"], flush=True)
    path = ROOT / "data" / "dense.csv"
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
