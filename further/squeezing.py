# SPDX-License-Identifier: AGPL-3.0-only
"""A digital two-mode squeezer for one Hawking frequency before scattering.

    python further/squeezing.py --out results/squeezing.csv

Use G = c = hbar = k_B = 1, w = M omega and the semiclassical input
T_H = 1/(8 pi M). For two bosonic modes A and B the unitary is
exp[r(a† b† - a b)] with tanh(r) = exp(-omega/(2 T_H)).
Here r is a dimensionless squeezing parameter. A product-formula step
subdivides r, not elapsed time in a black hole evaporation model.

The pair-creation model follows Brady, Agullo & Kranas, Fig. 2 and
Eq. (III.7), https://arxiv.org/pdf/2209.11317#page=9. This circuit
implements the first stage of that diagram. To get an asymptotic flux
one still needs the transmission through the curvature barrier.

We exploit the exact equal-occupation symmetry to simulate within D
levels. A final isometry exposes both modes for measurement. This is
a small ideal gate simulation. The same amplitudes can be calculated
efficiently by classical tridiagonal matrix methods.
"""
import argparse
import csv
from math import exp, expm1, isfinite, log, log1p, pi
from numbers import Integral
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import UCRYGate
from qiskit.quantum_info import Statevector
from scipy.linalg import expm
from scipy.special import entr

OUTPUT = Path(__file__).with_suffix(".csv")
FREQUENCIES = (0.02, 0.08, 0.12, 0.30, 0.60)
BITS = (2, 3, 4)
STEPS = (1, 2, 4, 8, 16, 32)


def _positive_integer(value, name):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def strength(w):
    """Squeezing parameter arctanh(exp(-4 pi w)), stable at small w."""
    if not (isfinite(w) and w > 0):
        raise ValueError("w = M omega must be positive and finite")
    x = 4 * pi * w
    return 0.5 * (log1p(exp(-x)) - log(-expm1(-x)))


def generator(bits=3):
    """Real skew generator G restricted to |n,n>, n = 0,...,D-1.

    Each raising operator gives sqrt(n+1), so the combined transition
    has weight n+1. At n = D-1 we remove the next edge in both directions
    to preserve skew symmetry and hence unitarity of exp(r G).
    """
    D = 2 ** _positive_integer(bits, "bits")
    up = np.diag(np.arange(1., D), k=-1)
    return up - up.T


def _layer(qc, bits, parity, delta):
    """Apply exp(delta G_parity) in reflected Gray order on register A.

    Neighboring levels have Gray labels differing in exactly one bit.
    Edges of one parity have disjoint endpoints, so their rotations
    commute. One multiplexed Ry per target can perform many rotations.
    """
    angles = {}
    for n in range(parity, 2**bits - 1, 2):
        left = n ^ (n >> 1)
        right = (n + 1) ^ ((n + 1) >> 1)
        target = (left ^ right).bit_length() - 1
        if target not in angles:
            angles[target] = [0.] * 2**(bits - 1)

        # Remove the target from the Gray word to get Qiskit's control
        # index. Unused patterns stay at angle zero. Ry uses half angles.
        low_mask = (1 << target) - 1
        index = (left & low_mask) | ((left >> (target + 1)) << target)
        sign = -1 if left & (1 << target) else 1
        angles[target][index] = sign * 2 * delta * (n + 1)

    for target, table in angles.items():
        controls = [j for j in range(bits) if j != target]
        qc.append(UCRYGate(table), [target, *controls])


def circuit(w, bits=3, steps=8):
    """Prepare a truncated pair from vacuum using symmetric splitting.

    With delta = r / steps each step is even(delta/2), odd(delta),
    even(delta/2). Adjacent half steps merge into one full step.
    """
    bits = _positive_integer(bits, "bits")
    steps = _positive_integer(steps, "steps")
    delta = strength(w) / steps
    qc = QuantumCircuit(2 * bits, name="squeeze")
    _layer(qc, bits, 0, delta / 2)
    for k in range(steps):
        _layer(qc, bits, 1, delta)
        _layer(qc, bits, 0, delta / 2 if k == steps - 1 else delta)

    # Convert g(n) back to binary by prefix XOR from high to low bits.
    # Finally map |0>_B |n>_A to |n>_B |n>_A, extending by linearity.
    # This entangles the modes while preserving the number difference.
    for j in range(bits - 1, 0, -1):
        qc.cx(j, j - 1)
    for j in range(bits):
        qc.cx(j, bits + j)
    return qc


def _matched(qc):
    """Extract the diagonal in (B,A) order, including complex phase."""
    D = 2 ** (qc.num_qubits // 2)
    psi = Statevector.from_instruction(qc).data.reshape(D, D)
    v = psi.diagonal()
    if not np.isclose(np.vdot(v, v).real, 1, rtol=0, atol=1e-10):
        raise ArithmeticError("State leaked outside the pair subspace")
    return v / np.linalg.norm(v)


def amplitudes(w, bits=3, steps=8):
    """Ideal Qiskit amplitudes for equal occupations 0 through 2**bits-1."""
    return _matched(circuit(w, bits, steps))


def run(w, bits=3, steps=8):
    """One circuit and three references. Entanglement is in bits.

    n_generator: exact finite-unitary result, isolating splitting error.
    n_cutoff: condition the infinite geometric distribution on n < D.
    n_exact: unbounded Bose mean. The two finite references can differ
    even as steps -> infinity because projection and exponentiation do
    not commute. Fidelity uses the squared pure-state overlap.
    """
    qc = circuit(w, bits, steps)
    gates = transpile(qc, basis_gates=["ry", "cx"], optimization_level=0)
    v = _matched(gates)
    p = abs(v)**2
    n = np.arange(len(v))
    r = strength(w)
    finite = expm(r * generator(bits))[:, 0]
    geometric = np.exp(-4 * pi * w * n)
    geometric /= np.linalg.norm(geometric)
    # The joint state is pure. Its reduced density matrix is diagonal
    # because the partner labels are orthogonal. This gives S(A)=S(B).
    entropy = entr(p).sum() / log(2)
    return dict(w=w, bits=bits, steps=steps, r=r, n_circuit=float(n @ p),
                n_generator=float(n @ abs(finite)**2),
                n_cutoff=float(n @ geometric**2),
                n_exact=exp(-8 * pi * w) / -expm1(-8 * pi * w),
                entropy_bits=float(entropy),
                fidelity_generator=min(1., float(abs(np.vdot(finite, v))**2)),
                fidelity_cutoff=min(1., float(abs(np.vdot(geometric, v))**2)),
                cx=gates.count_ops()["cx"], depth=gates.depth())


def sweep():
    """Report un-routed Ry/CX costs and statevector results for the grid."""
    for w in FREQUENCIES:
        for bits in BITS:
            for steps in STEPS:
                yield run(w, bits, steps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    path = parser.parse_args().out
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii", newline="") as stream:
        for i, row in enumerate(sweep()):
            if i == 0:
                writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
    print(f"Saved {i + 1} statevector experiments to {path}")
