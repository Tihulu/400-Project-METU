# SPDX-License-Identifier: AGPL-3.0-only
"""A variational circuit for the thermal factor in the Hawking spectrum.

    python further/pair_vqe.py --out my_spectrum.csv

Take a fixed Schwarzschild exterior, one real massless scalar and no
incoming bath. Use G = c = hbar = k_B = 1. Input the semiclassical law
T_H = 1/(8 pi M) and the classical transmissions in scattering.csv.
The experiment asks how faithfully a small register represents one mode.

At w = M omega, let q = exp(-8 pi w). The outgoing mode A has a geometric
occupation law. Keep n = 0,...,D-1, D = 2**bits. An auxiliary register B
purifies the normalized distribution as sum_n sqrt(p_n) |n>_B |n>_A.
B serves as a mathematical copy. We make no inference about the interior.
Training minimizes a dimensionless projector cost. Flux follows from
measuring the occupation on A, separately from that minimization.

The temperature, scattering and binary encoding are explicit inputs.
There is no step that converts the 2022 probe eigenvalue into radiation.
Exact angles are available for this factorized state. VQE provides a
controlled numerical check, with no speedup claimed.

Physics: Harris & Kanti, https://arxiv.org/abs/hep-ph/0309054
Thermofield double as a ground state: https://arxiv.org/abs/1811.11528
Rotosolve: Ostaszewski et al., https://arxiv.org/abs/1905.09692
"""

import argparse
import csv
from math import atan2, exp, expm1, isfinite, pi, sqrt
from numbers import Integral
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import SparsePauliOp, Statevector

if __package__:
    from . import hawking
else:
    import hawking

INPUT = hawking.INPUT
OUTPUT = Path(__file__).with_suffix(".csv")


def _positive_integer(value, name):
    if isinstance(value, bool) or not isinstance(value, Integral) or value <= 0:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def _exponent(w):
    if not isfinite(w) or w <= 0:
        raise ValueError("w = M omega must be positive and finite")
    return 8 * pi * w


def parent(w, bits=3):
    """Sum of I - |phi_j><phi_j| on disjoint pairs (A_j, B_j).

    The binary expansion n = sum_j 2**j n_j factorizes q**(n/2).
    Pair j needs |phi_j> = (|00> + t |11>) / sqrt(1 + t**2),
    t = exp(-4 pi w 2**j). Its projector has the Pauli expansion
    [II + ZZ + z (ZI + IZ) + x (XX - YY)] / 4.
    The sum is positive semidefinite with one zero-cost ground state.
    """
    bits = _positive_integer(bits, "bits")
    beta_omega = _exponent(w)
    terms = [("I", [0], 3 * bits / 4)]
    for j in range(bits):
        t = exp(-0.5 * beta_omega * 2**j)
        z = (1 - t * t) / (1 + t * t)
        x = 2 * t / (1 + t * t)
        a, b = j, bits + j
        terms.extend([
            ("ZZ", [a, b], -0.25),
            ("Z", [a], -z / 4), ("Z", [b], -z / 4),
            ("XX", [a, b], -x / 4), ("YY", [a, b], x / 4),
        ])
    return SparsePauliOp.from_sparse_list(terms, num_qubits=2 * bits)


def number_op(bits=3):
    """N_A = sum_j 2**j (I - Z_j)/2 on the low bits of |B>|A>."""
    bits = _positive_integer(bits, "bits")
    terms = [("I", [0], (2**bits - 1) / 2)]
    terms.extend(("Z", [j], -(2**j) / 2) for j in range(bits))
    return SparsePauliOp.from_sparse_list(terms, num_qubits=2 * bits)


def circuit(theta):
    """One Ry and one controlled copy per pair. All qubits start in |0>."""
    theta = np.asarray(theta, dtype=float)
    if theta.ndim != 1 or not theta.size or not np.isfinite(theta).all():
        raise ValueError("Give one finite angle per pair")
    bits = len(theta)
    qc = QuantumCircuit(2 * bits)
    for j, angle in enumerate(theta):
        qc.ry(angle, j)
        qc.cx(j, bits + j)
    return qc


def optimize(parent):
    """One Rotosolve sweep. Return fitted angles and costs including the start.

    Each coordinate occurs in a single rotation, so its objective has
    the form C(theta) = c + a cos(theta) + b sin(theta). Evaluate three
    circuits to recover a,b. The minimum occurs at atan2(-b, -a).
    A single sweep suffices because the pairs here are independent.
    """
    if parent.num_qubits % 2:
        raise ValueError("Use one qubit on each side per bit")
    theta = np.full(parent.num_qubits // 2, pi / 4)

    def cost():
        state = Statevector.from_instruction(circuit(theta))
        return float(state.expectation_value(parent).real)

    history = [cost()]
    for j in range(len(theta)):
        theta[j] = 0
        zero = cost()
        theta[j] = pi / 2
        plus = cost()
        theta[j] = -pi / 2
        minus = cost()
        a = zero - (plus + minus) / 2
        b = (plus - minus) / 2
        theta[j] = atan2(-b, -a)
        history.append(cost())
    return theta, history


def finite_mean(w, bits=3):
    """Exact mean at cutoff D. Sum the normalized weights directly.

    Algebraically n_D = 1/(exp(x)-1) - D/(exp(D*x)-1), x = 8 pi w.
    Summation avoids subtracting two large numbers at small w.
    """
    D = 2 ** _positive_integer(bits, "bits")
    n = np.arange(D)
    weights = np.exp(-_exponent(w) * n)
    return float((weights @ n) / weights.sum())


def solve(w, bits=3, shots=8192, seed=400):
    """Fit one frequency in a statevector simulator and sample A afterwards.

    n_vqe is the ideal Pauli expectation. n_shots is a seeded sample
    mean. shot_se is its predicted standard error from the fitted state.
    A high-frequency sample can contain only zeros. The simulator still
    resolves small nonzero probabilities. The cost and fidelity retain
    machine roundoff near 0 and 1, respectively.
    """
    bits = _positive_integer(bits, "bits")
    shots = _positive_integer(shots, "shots")
    if isinstance(seed, bool) or not isinstance(seed, Integral) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    theta, history = optimize(parent(w, bits))
    state = Statevector.from_instruction(circuit(theta))
    n_vqe = float(state.expectation_value(number_op(bits)).real)

    # Qiskit numbers the least significant bit first. For |n>|n> the
    # index is n*D + n. Check the full pure state including its phases.
    D = 2**bits
    n = np.arange(D)
    x = _exponent(w)
    target = np.exp(-0.5 * x * n)
    target /= np.linalg.norm(target)
    fidelity = float(abs(target @ state.data[n * (D + 1)])**2)

    # Finite shots enter only at readout. Use all probabilities for
    # the standard error so a rare count is not mistaken for certainty.
    register = list(range(bits))
    p = state.probabilities(qargs=register)
    shot_se = sqrt(float(p @ (n - n_vqe)**2) / shots)
    state.seed(int(seed))
    counts = state.sample_counts(shots=shots, qargs=register)
    n_shots = sum(int(key, 2) * int(value) for key, value in counts.items()) / shots

    # q/(1-q) is the infinite Bose mean. expm1 keeps 1-q accurate.
    n_exact = exp(-x) / -expm1(-x)
    return dict(w=w, bits=bits, shots=shots, seed=seed, cost=history[-1],
                fidelity=fidelity, n_vqe=n_vqe, n_cutoff=finite_mean(w, bits),
                n_exact=n_exact, n_shots=n_shots, shot_se=shot_se)


def spectrum(bits=3, shots=8192, seed=400, path=INPUT):
    """Apply the same three classical partial waves to both occupations.

    number = d²N/(dt dω), power = M d²E/(dt dω) = w number.
    The suffix 'exact' refers to infinite occupation support with the
    same numerical scattering data and the same ell = 0,1,2 truncation.
    """
    transmission = hawking.read_transmissions(path)
    rows = []
    for i, w in enumerate(hawking.FREQUENCIES):
        row = solve(w, bits, shots, seed + i)
        factor = sum((2 * ell + 1) * transmission[w, ell]
                     for ell in hawking.MODES) / (2 * pi)
        for label in ("vqe", "exact"):
            number = factor * row[f"n_{label}"]
            row[f"number_{label}"] = number
            row[f"power_{label}"] = w * number
        rows.append(row)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=3, help="bits per register")
    parser.add_argument("--shots", type=int, default=8192)
    parser.add_argument("--seed", type=int, default=400, help="first of 30 seeds")
    parser.add_argument("--input", type=Path, default=INPUT)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    args = parser.parse_args()
    if args.input.resolve() == args.out.resolve():
        parser.error("Choose an output path distinct from the scattering input")
    results = spectrum(args.bits, args.shots, args.seed, args.input)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print(f"{2*args.bits} qubits, {len(results)} frequencies, {args.shots} shots each")
    for a, b in (("n_vqe", "n_cutoff"), ("n_cutoff", "n_exact"), ("n_shots", "n_vqe")):
        worst = max(results, key=lambda row: abs(row[a] - row[b]))
        print(f"max |{a} - {b}| = {abs(worst[a]-worst[b]):.8g} at w = {worst['w']:.2f}")
