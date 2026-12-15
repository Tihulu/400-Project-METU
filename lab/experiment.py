# SPDX-License-Identifier: AGPL-3.0-only
"""Ground kinetic energy in a fixed-width Schwarzschild spatial shell.

Run locally with Python 3.12 and NumPy, SciPy and Qiskit. The calculation
never contacts a backend. All energies are in G = c = hbar = 1 units.
From the repository root: python lab/experiment.py --out results
"""
from argparse import ArgumentParser
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

M, MASS, L = 5., 1., 20.       # source mass, particle mass, proper shell width
N, REFINED = 16, 512          # interior nodes, excluding the two Dirichlet walls
XS = tuple(i / 5 for i in range(11, 51))  # inner areal radius divided by M
BUDGETS, REPEATS = (256, 1024, 4096), 32
PROBES = (0., np.pi / 2, -np.pi / 2)


def distance(R):
    """Proper distance from the throat to R on the static exterior slice."""
    return np.sqrt(R * (R - 2*M)) + 2*M * np.arccosh(np.sqrt(R / (2*M)))


def geometry(x, n=N):
    """Interior proper coordinates s, areal radii R(s), and the outer wall."""
    if not np.isfinite(x) or x <= 2 or not isinstance(n, int) or n < 2:
        raise ValueError("Use finite x > 2 and at least two interior sites.")
    inner = M * x
    # dR/ds < 1 on this exterior, hence all roots lie below inner + L.
    s = np.arange(1, n+1) * (L / (n+1))
    start = distance(inner)
    def radius(y):
        return brentq(lambda R: distance(R) - start - y, inner, inner + L)
    return s, np.array([radius(y) for y in s]), radius(L)


@lru_cache(maxsize=128)
def potential(x, n=N):
    """Diagonal s-wave curvature term after rescaling the radial state by R."""
    R = geometry(x, n)[1]
    V = M / (2*MASS * R**3)
    V.flags.writeable = False
    return V


def bands(x, n=N):
    h = L / (n+1)
    t = 1 / (2*MASS * h*h)
    return 2*t + potential(x, n), np.full(n-1, -t)


def matrix(x, n=N):
    """Return the full finite-difference operator for small-grid checks."""
    diagonal, off = bands(x, n)
    return np.diag(diagonal) + np.diag(off, 1) + np.diag(off, -1)


def lowest(x, n=N):
    """Classical reference. No eigenvector or eigenvalue enters the fit."""
    return float(eigh_tridiagonal(*bands(x, n), select='i', select_range=(0, 0),
                                  eigvals_only=True)[0])


def sine(n=N):
    j = np.arange(1, n+1)
    return np.sqrt(2/(n+1)) * np.sin(np.pi * np.outer(j, j)/(n+1))


def kinetic(theta, n=N):
    """Analytic cost of the known Dirichlet kinetic stencil in modes 1 and 2."""
    h = L / (n+1)
    l1, l2 = 2*np.sin(np.pi*np.array([1., 2.])/(2*(n+1)))**2 / (MASS*h*h)
    return l1*np.cos(theta/2)**2 + l2*np.sin(theta/2)**2


def circuit(theta, n=N):
    """q0 is the least significant bit. Integer outcome i means site j=i+1."""
    if not isinstance(n, int) or n < 2 or n & (n-1):
        raise ValueError("Use a power of two for the quantum register.")
    qc = QuantumCircuit(n.bit_length()-1)
    qc.ry(float(theta), 0)
    # A dense transform is practical on this simulator. Hardware would need
    # gate synthesis, routing and a separate noise assessment.
    qc.unitary(sine(n), qc.qubits, label="DST-I")
    return qc


@lru_cache(maxsize=16)
def probabilities(theta, n=N):
    """Cache probability vectors, never the counts. The probes recur often."""
    p = Statevector.from_instruction(circuit(theta, n)).probabilities()
    p /= p.sum()
    p.flags.writeable = False
    return p


def optimal_angle(e0, ep, em):
    """The two-mode expectation is C + A cos(theta) + B sin(theta)."""
    A = e0 - (ep+em)/2
    B = (ep-em)/2
    return float(np.arctan2(-B, -A)) if A or B else 0.


def ideal_fit(x):
    """Optimize by three noiseless evaluations of the Qiskit trial circuit."""
    V = potential(x)
    def cost(t):
        return kinetic(t) + V @ probabilities(t)
    theta = optimal_angle(*(cost(t) for t in PROBES))
    return theta, float(cost(theta))


def run(x, shots, seed, *, with_probes=False):
    """Fit from three batches, then measure once more with a new random stream.

    Outcome i contributes V[i]. The nonrandom kinetic cost is computed at
    the current trial angle. No unmeasured mean enters the noisy optimizer.
    The returned energy estimates a mean and can lie below the eigenvalue.
    """
    if not isinstance(shots, (int, np.integer)) or shots < 1:
        raise ValueError("shots must be a positive integer.")
    V = potential(x)
    # Independent streams for each scan point, budget, repeat and circuit.
    streams = np.random.SeedSequence([seed, round(1e6*x), shots]).spawn(4)
    def sample(t, stream):
        rng = np.random.default_rng(stream)
        counts = rng.multinomial(shots, probabilities(t))
        return float(kinetic(t) + V @ counts / shots), counts
    probes = tuple(sample(t, stream)[0] for t, stream in zip(PROBES, streams[:3]))
    theta = optimal_angle(*probes)
    value, counts = sample(theta, streams[3])
    if with_probes:
        return theta, value, counts, probes
    return theta, value, counts


def readout_se(x, theta, shots):
    """Fixed-angle final-readout SE, excluding the noise in training.

    Compare an optimistic separate-Pauli estimator (optimal fractional shot
    allocation, no grouping) with the position estimator at the same budget.
    """
    state = Statevector.from_instruction(circuit(theta))
    paulis = SparsePauliOp.from_operator(Operator(matrix(x)), atol=1e-14, rtol=0)
    total = 0.
    for P, coeff in zip(paulis.paulis, paulis.coeffs):
        if not (P.x.any() or P.z.any()):
            continue  # identity
        mu = float(state.expectation_value(P).real)
        total += abs(coeff) * np.sqrt(max(0., 1 - mu*mu))
    V, p = potential(x), probabilities(theta)
    return total / np.sqrt(shots), np.sqrt(p @ (V - p @ V)**2 / shots)


def sweep(xs=XS, budgets=BUDGETS, repeats=REPEATS):
    """Summary table and raw held-out histograms. Keep every repeat."""
    summaries, runs = [], []
    for x in xs:
        exact, refined = lowest(x), lowest(x, REFINED)
        radius = geometry(x)[2]
        theta, ideal = ideal_fit(x)
        pauli, position = readout_se(x, theta, 1)
        for shots in budgets:
            values = []
            for seed in range(repeats):
                angle, energy, counts, probes = run(x, shots, seed, with_probes=True)
                values.append(energy)
                runs.append(dict(x=x, shots=shots, seed=seed, theta=angle, energy=energy,
                                 **{f"c{i}": value for i, value in enumerate(counts)},
                                 probe_zero=probes[0], probe_plus=probes[1], probe_minus=probes[2]))
            v = np.array(values)
            p10, median, p90 = np.percentile(v, [10, 50, 90])
            summaries.append(dict(x=x, R_in=M*x, R_out=radius, shots=shots, repeats=repeats,
                flat=kinetic(0.), exact=exact, refined=refined, theta=theta, ideal=ideal,
                mean=v.mean(), median=median, p10=p10, p90=p90,
                rmse=np.sqrt(np.mean((v-exact)**2)), below=np.count_nonzero(v < exact),
                pauli_se=pauli/np.sqrt(shots), position_se=position/np.sqrt(shots)))
    return summaries, runs


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in zip(("results.csv", "runs.csv"), sweep()):
        with (out / name).open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"{len(rows)} rows in {out / name}")


if __name__ == "__main__":
    main()
