# SPDX-License-Identifier: AGPL-3.0-only
"""Four-qubit kinetic energy as a function of radius in the PHYS 400 model.

The historical filename survives here. The observable is a particle's lowest
energy on a finite grid. There are no radiation modes or Hawking flux.

Try this from the repository root to visit r=1 twice:
    python examples/phys400/hawkingrad.py --mass 5 --radii 1 0.1 1

Read exact and vqe for the corrected calculation. The last two columns
show what went wrong in 2022. The old Pauli sum was twice the reference,
then each new radius multiplied the matrix from the previous step.

The old script optimized Rx/Ry/Rz circuits on Aer, switching from CZ to CX
between the sampled and statevector runs. Here SLSQP optimizes one Ry/CZ
statevector locally. Optional shots measure that same state. No QPU is used.
"""

import argparse
import csv
from pathlib import Path
from typing import NamedTuple

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import n_local
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector
from scipy.optimize import minimize

RADII = np.arange(1, 40) / 10


def bases():
    """Return position Q, the Fourier map F and momentum P in position coordinates."""
    j = np.arange(4)
    q = np.sqrt(np.pi / 8) * np.diag(j - 2)
    f = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
    # In this convention the momentum grid uses the same four eigenvalues
    # as Q. Apply F to the state, multiply by that grid, then transform back.
    return q, f, f.conj().T @ q @ f


def kinetic():
    """Embed P² on overlapping pairs (3,2), (2,1), (1,0) in a 16-state space."""
    _, _, p = bases()
    b = p @ p
    left = np.kron(b, np.eye(4))
    middle = np.kron(np.kron(np.eye(2), b), np.eye(2))
    right = np.kron(np.eye(4), b)
    # Keep each p²/2 in the 2022 dense reference (the paper's Eq. 5).
    # Omitting this divisor reproduces the old Pauli table, Hp = 2K.
    return (left + middle + right) / 2


def scale(r, mass=5.0):
    """Reproduce the project's fourth root, with r > 0 and G = 1.

    The power 1/4 is an assumption of this model. The inverse spatial
    metric would give a power of -4. See notebooks/hamiltonian-check.ipynb.
    """
    r = np.asarray(r, dtype=float)
    if np.any(~np.isfinite(r)) or np.any(r <= 0):
        raise ValueError("Each radius must be positive and finite.")
    if not np.isfinite(mass) or mass < 0:
        raise ValueError("Mass must be nonnegative and finite.")
    return 0.5 * (1 + mass / (2 * r)) ** 0.25


def hamiltonian(r, mass=5.0):
    """Build the dense matrix for a single radius, always starting from K."""
    return scale(float(r), mass) * kinetic()


def pauli(matrix):
    """Qiskit includes the divisor in Tr(S† H)/16 for a four-qubit word S."""
    return SparsePauliOp.from_operator(Operator(matrix), atol=1e-12, rtol=0)


class Fit(NamedTuple):
    energy: float
    angles: np.ndarray
    circuit: QuantumCircuit
    calls: int
    success: bool


def fit_vqe(seed=50):
    """Find a trial state for K. Every positive rescaling has the same minimizers."""
    op = pauli(kinetic())
    trial = n_local(4, "ry", "cz", reps=3, entanglement="full")
    rng = np.random.default_rng(seed)
    start = rng.uniform(-np.pi, np.pi, trial.num_parameters)

    def cost(angles):
        state = Statevector.from_instruction(trial.assign_parameters(angles))
        return float(state.expectation_value(op).real)

    fit = minimize(cost, start, method="SLSQP", options={"maxiter": 1000, "ftol": 1e-12})
    return Fit(float(fit.fun), fit.x, trial.assign_parameters(fit.x), fit.nfev, fit.success)


def sample_x(circuit, shots=4096, seed=50):
    """Estimate K in one measurement setting. Both labels and bits run q3 to q0."""
    if shots <= 0:
        raise ValueError("Choose a positive number of shots.")
    rotated = circuit.copy()
    rotated.h(range(4))  # Measure X by rotating its eigenstates to the Z basis.
    state = Statevector.from_instruction(rotated)
    state.seed(seed)
    counts = {str(b): int(n) for b, n in state.sample_counts(shots).items()}

    def sign(bits, word):
        # A measured 1 means X = -1. Ignore the bits where the word has I.
        flips = sum(b == "1" and p == "X" for b, p in zip(bits, word))
        return (-1) ** flips

    energy = 0.0
    for word, c in pauli(kinetic()).to_list():
        if set(word) - {"I", "X"}:
            raise ValueError("This readout only covers products of I and X.")
        energy += c.real * sum(n * sign(bits, word) for bits, n in counts.items()) / shots
    return counts, float(energy)


def sweep(radii, energy, mass=5.0):
    """Compare the fresh calculation with two exact diagnostics of the old loop.

    energy is the trial expectation of K before scaling. The original Pauli
    table encoded 2K, then each new factor multiplied the preceding operator.
    legacy_min is the analytic minimum along that path in the supplied order.
    It does not reconstruct the optimizer's measured values.
    """
    radii = np.asarray(radii, dtype=float)
    if radii.ndim != 1 or not radii.size:
        raise ValueError("Supply radii as a nonempty one-dimensional list.")
    factors = scale(radii, mass)
    k0 = np.linalg.eigvalsh(kinetic())[0]
    # Recreate the old assignment Hp = Hmtrxcm only in the diagnostic.
    # Each corrected row below uses its own factor s and the original K.
    legacy = 2 * k0 * np.cumprod(factors)
    return [
        dict(r=float(r), exact=float(s * k0), vqe=float(s * energy),
             doubled=float(2 * s * k0), legacy_min=float(old))
        for r, s, old in zip(radii, factors, legacy)
    ]


def plot(rows, path):
    """Show how the cumulative curve changes while the fresh estimates agree."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
    r = [row["r"] for row in rows]
    for key, style, label in [
        ("exact", "-", "Exact"),
        ("vqe", "o", "VQE"),
        ("doubled", "--", "Doubled only"),
        ("legacy_min", ":", "Old loop, exact minimum"),
    ]:
        ax.plot(r, [row[key] for row in rows], "o" if len(rows) == 1 else style, label=label,
                markerfacecolor="none", markersize=5, linewidth=2)
    ax.set(xlabel="Radius parameter r", ylabel="Energy (model units)")
    ax.legend(frameon=False)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mass", type=float, default=5.0)
    parser.add_argument("--radii", type=float, nargs="+", default=RADII, metavar="R",
                        help="positive radii in visit order (default 0.1, 0.2, ..., 3.9)")
    parser.add_argument("--seed", type=int, default=50)
    parser.add_argument("--shots", type=int, help="sample the final state in the X basis")
    parser.add_argument("--out", type=Path, help="save the radius sweep as CSV")
    parser.add_argument("--plot", type=Path, help="save a plot, e.g. radial.png")
    args = parser.parse_args()
    if args.seed < 0 or (args.shots is not None and args.shots <= 0):
        parser.error("Use a nonnegative seed and a positive shot count.")
    if args.out and args.plot and args.out.resolve() == args.plot.resolve():
        parser.error("Choose different files for --out and --plot.")
    try:
        scale(args.radii, args.mass)
    except ValueError as exc:
        parser.error(str(exc))
    fit = fit_vqe(args.seed)
    rows = sweep(args.radii, fit.energy, args.mass)
    print(f"K  exact={np.linalg.eigvalsh(kinetic())[0]:.12f}  VQE={fit.energy:.12f}"
          f"  calls={fit.calls}  converged={fit.success}")
    if args.shots is not None:
        counts, estimate = sample_x(fit.circuit, args.shots, args.seed)
        print(f"X counts={counts}  sampled K={estimate:.12f}")
    print("Use exact and vqe. The last two columns diagnose the old normalization and loop.")
    print("         r          exact            vqe        doubled     legacy_min")
    for row in rows:
        print(f"{row['r']:10g}" + "".join(f"{row[k]:15.9g}" for k in list(row)[1:]))
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
    if args.plot:
        args.plot.parent.mkdir(parents=True, exist_ok=True)
        plot(rows, args.plot)


if __name__ == "__main__":
    main()
