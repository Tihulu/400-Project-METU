# SPDX-License-Identifier: AGPL-3.0-only
"""Finite-shot VQE for the corrected four-qubit test-particle operator.

    python further/radius_shots.py --out results/radius_shots.csv

Each of 39 radii gets fresh training and readout at three shot budgets.
This is a new simulation. It keeps M=5 and H=s(r)K from hawkingrad_fixed,
with one Ry per qubit because all the Pauli terms share an X eigenbasis.
The eight term estimates from one bit string are correlated. Score the
whole string once. No Hawking quanta or photon counts enter this model.

A Qiskit Statevector supplies samples after a Hadamard on each qubit. The
optimizer sees finite counts only. There are no gate or detector errors.
Each run spends 12 batches on training and one independent batch on readout.
The interval p10 to p90 describes the spread of held-out energies across
repeats. c0,...,c15 are the first repeat's raw held-out X histogram, ordered
as q3 q2 q1 q0, with 0 for +1 and 1 for -1. "first" is its energy.
The angles theta0,...,theta3 of that first fit are in q0 to q3 order.
For independent readouts, P(bit_j=1) = [1 - sin(theta_j)] / 2.
Rotosolve: https://arxiv.org/abs/1905.09692
"""
import argparse
import csv
from numbers import Integral
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector

if __package__:
    from .hawkingrad_fixed import MASS, RADII, scale
else:
    from hawkingrad_fixed import MASS, RADII, scale

SHOTS = (256, 1024, 4096)
REPEATS = 32
SEED = 400
ORDER = (0, 2, 1, 3)  # Sweep the even sites of the chain, then the odd sites.
OUTPUT = Path(__file__).with_suffix('.csv')

# For a measured string, replace each X in K by its sign. For example
# 0101 yields (+,-,+,-). The vector includes the identity term.
SIGNS = 1 - 2*((np.arange(16)[:, None] >> np.arange(3, -1, -1)) & 1)
UNITS = 9 + SIGNS @ [1, 3, 3, 2] + 2*(SIGNS[:, :-1]*SIGNS[:, 1:]).sum(axis=1)


def x_circuit(theta):
    """Prepare a product state. H turns a computational readout into X."""
    angles = np.asarray(theta, dtype=float)
    if angles.shape != (4,) or not np.isfinite(angles).all():
        raise ValueError("Provide four finite Ry angles")
    qc = QuantumCircuit(4)
    for j, angle in enumerate(angles):
        qc.ry(angle, j)
    qc.h(range(4))
    return qc


def measure(theta, shots, rng, *, readout=False):
    """Sample all four signs together, keeping unobserved bins at zero.

    Use integer labels in the training loop to avoid sorting thousands
    of strings. The held-out histogram uses Qiskit's sample_counts. Both
    paths draw the same outcomes when initialized with the same RNG.
    """
    state = Statevector.from_instruction(x_circuit(theta))
    if not readout:
        samples = rng.choice(16, p=state.probabilities(), size=shots)
        return np.bincount(samples, minlength=16)
    state.seed(rng)
    counts = state.sample_counts(shots).int_outcomes()
    return np.array([counts.get(i, 0) for i in range(16)], dtype=np.int64)


def _positive(value, label):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 1:
        raise ValueError(f"{label} must be a positive integer")


def trial(r, shots, seed=SEED):
    """Run one finite-shot fit. Each tenth of a radius identifies one stream."""
    _positive(shots, "shots")
    if not np.isfinite(r) or r <= 0 or not np.isclose(10*r, round(10*r), rtol=0, atol=1e-10):
        raise ValueError("Use a positive radius in tenths")
    key = np.random.SeedSequence([seed, round(10*r), shots])
    init, train, read = map(np.random.default_rng, key.spawn(3))
    theta = init.uniform(-np.pi/8, np.pi/8, size=4)
    unit = float(scale(r, MASS))*np.pi/32

    def energy(x):
        return unit * (measure(x, shots, train) @ UNITS) / shots

    # A single Ry per site gives C(delta) = c + a cos(delta) + b sin(delta).
    # All three measurements are new, including the center of the fit.
    for j in ORDER:
        shift = np.zeros(4)
        shift[j] = np.pi/2
        center, plus, minus = energy(theta), energy(theta+shift), energy(theta-shift)
        a = center - (plus + minus)/2
        b = (plus - minus)/2
        if np.hypot(a, b) > 1e-14:
            theta[j] += np.arctan2(-b, -a)

    counts = measure(theta, shots, read, readout=True)
    return dict(theta=theta, counts=counts, energy=unit*(counts @ UNITS)/shots)


def summary(r, shots, repeats=REPEATS, seed=SEED):
    """Quantiles refer to fresh readouts, without choosing the best run."""
    _positive(repeats, "repeats")
    runs = [trial(r, shots, seed+i) for i in range(repeats)]
    held_out = np.array([result['energy'] for result in runs])
    p10, median, p90 = np.quantile(held_out, [.1, .5, .9])
    row = dict(r=float(r), shots=shots, repeats=repeats, seed=seed,
               train_settings=3*len(ORDER), exact=float(scale(r, MASS))*np.pi/16,
               p10=p10, median=median, p90=p90, mean=held_out.mean(), first=held_out[0])
    row.update({f'c{k}': int(n) for k, n in enumerate(runs[0]['counts'])})
    row.update({f'theta{j}': angle for j, angle in enumerate(runs[0]['theta'])})
    return row


def benchmark():
    for shots in SHOTS:
        for r in RADII:
            yield summary(r, shots)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results") / OUTPUT.name)
    args = parser.parse_args()
    rows = list(benchmark())
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)*REPEATS} fits over {len(RADII)} radii saved in {args.out}")
    for shots in SHOTS:
        rel = [row['mean']/row['exact']-1 for row in rows if row['shots'] == shots]
        print(f"{shots:4d} shots/setting   mean relative excess {np.mean(rel):.4%}")


if __name__ == "__main__":
    main()
