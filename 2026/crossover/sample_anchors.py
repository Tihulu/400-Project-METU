"""Finite-shot validation on a single fixed equal-amplitude input.

No optimization, feedback or hardware. One Aer statevector job per circuit.
"""
import csv
from math import sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator

import dense_encoder
import sparse_encoder
from kernel import START, matrix

ROOT = Path(__file__).resolve().parent
ENCODERS = {"dense": dense_encoder, "sparse": sparse_encoder}
SHOTS = 65_536
BINS = ("0", "1", "00", "01", "10", "11")


def wilson(k, shots):
    z = NormalDist().inv_cdf(.975)
    p = k / shots
    total = shots + z*z
    center = (k + z*z/2) / total
    half = z*sqrt(shots*p*(1-p)+z*z/4) / total
    return max(0., center-half), min(1., center+half)


def trial(T, encoding):
    """Surround the compiled encoder with q Hadamards and flag measurements."""
    q = len(T).bit_length() - 1
    module = ENCODERS[encoding]
    native = module.compile_encoder(module.encoder(T))
    flags = native.num_qubits - q
    qc = QuantumCircuit(native.num_qubits, flags)
    qc.h(range(q))
    qc.compose(native, inplace=True)
    qc.measure(range(q, native.num_qubits), range(flags))
    return qc, native


def sample(backend, mode, q, encoding):
    d = 2**q
    T = matrix(START[mode], d, N=192, spin=.68, L=12)
    qc, native = trial(T, encoding)
    seed = 630_600 + 100*(mode-220) + 10*q + int(encoding == "sparse")
    result = backend.run(qc, shots=SHOTS, seed_simulator=seed).result()
    if not result.success:
        raise RuntimeError(result.status)
    counts = result.get_counts()
    flags = qc.num_clbits
    valid = {s for s in BINS if len(s) == flags}
    if not set(counts) <= valid or sum(counts.values()) != SHOTS:
        raise ArithmeticError("Unexpected register or shot count")
    k = counts.get("0"*flags, 0)
    p = k/SHOTS
    low, high = wilson(k, SHOTS)
    # Post hoc prediction only. The circuit has already been measured.
    psi = np.ones(d)/sqrt(d)
    exact = float(np.linalg.norm(T @ psi)**2 / 4)
    if not 0 < exact < 1:
        raise ArithmeticError("Expected an interior binomial probability")
    score = (p-exact)/sqrt(exact*(1-exact)/SHOTS)
    return dict(encoding=encoding, mode=mode, q=q, d=d, qubits=qc.num_qubits,
                flags=flags, cx=native.count_ops()["cx"], depth=native.depth(),
                shots=SHOTS, seed=seed, k=k, p_exact=exact, p_hat=p,
                low=low, high=high, z_score=score,
                **{"c"+s: counts.get(s, 0) if s in valid else "" for s in BINS})


def main():
    backend = AerSimulator(method="statevector", max_parallel_threads=1)
    rows = []
    for mode in START:
        for q in range(2, 7):
            for encoding in ENCODERS:
                r = sample(backend, mode, q, encoding)
                rows.append(r)
                print(mode, q, encoding, r["k"], r["z_score"], flush=True)
    path = ROOT / "data" / "anchors.csv"
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
