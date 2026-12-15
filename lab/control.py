# SPDX-License-Identifier: AGPL-3.0-only
"""Calibration on H(r) = s(r) K. Local Qiskit simulation, four qubits.

Run `python control.py --out control.csv`. The output contains one separate
Rotosolve fit at each radius, plus two sets of 32 repeated fits of K. Every
repeated fit supplies the whole curve. Those radii are perfectly correlated.

All measurements use one common X basis. The only noise is finite sampling.
This model tests the solver in model units. Its radius is an external scale.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector

MASS, SHOTS, REPEATS = 5, 1024, 32
ORDER = (0, 2, 1, 3)  # Even sites, then odd sites.
RADII = np.arange(1, 40) / 10


def matrix():
    """Build the reference independently on three overlapping two-qubit pairs."""
    j = np.arange(4)
    q = np.diag((j - 2) * np.sqrt(np.pi / 8))
    fourier = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
    p = fourier.conj().T @ q @ fourier
    b = p @ p
    return (np.kron(b, np.eye(4)) + np.kron(np.eye(2), np.kron(b, np.eye(2)))
            + np.kron(np.eye(4), b)) / 2


# Qiskit returns q3 q2 q1 q0. A zero gives X = +1 and a one gives X = -1.
# Score the full string once so the Pauli terms retain their correlations.
x3, x2, x1, x0 = (1 - 2 * ((np.arange(16) >> j) & 1) for j in (3, 2, 1, 0))
UNITS = 9 + x3 + 3*x2 + 3*x1 + 2*x0 + 2*(x3*x2 + x2*x1 + x1*x0)


def counts(theta, rng):
    """Four Ry rotations and a Hadamard basis change before X readout."""
    circuit = QuantumCircuit(4)
    for j, angle in enumerate(theta):
        circuit.ry(float(angle), j)
    circuit.h(range(4))
    state = Statevector.from_instruction(circuit)
    state.seed(rng)
    histogram = state.sample_counts(SHOTS).int_outcomes()
    return np.array([histogram.get(i, 0) for i in range(16)])


def fit(scale, key, method):
    """One coordinate sweep with independent initialization, training and readout."""
    init, train, read = map(np.random.default_rng, np.random.SeedSequence(key).spawn(3))
    theta = init.uniform(-np.pi/8, np.pi/8, 4)
    scores = scale * np.pi / 32 * UNITS

    for j in ORDER:
        def cost(angle):
            trial = theta.copy()
            trial[j] = angle
            return counts(trial, train) @ scores / SHOTS

        if method == 'roto':
            # Fit C(delta) = c + a cos(delta) + b sin(delta) around theta[j].
            center = cost(theta[j])
            plus, minus = cost(theta[j] + np.pi/2), cost(theta[j] - np.pi/2)
            a, b = center - (plus + minus)/2, (plus - minus)/2
            if a or b:
                theta[j] += np.arctan2(-b, -a)
        elif method == 'sign':
            # Only I and X occur. At fixed other angles, C = c + a sin(theta[j]).
            # Measure both possible endpoints. No eigenvector enters this choice.
            theta[j] = min((-np.pi/2, np.pi/2), key=cost)
        else:
            raise ValueError(method)
    final = counts(theta, read)
    return float(final @ scores / SHOTS), final


def benchmark():
    k = matrix()
    h = np.array([[1., 1.], [1., -1.]]) / np.sqrt(2)
    u = np.kron(np.kron(h, h), np.kron(h, h))
    np.testing.assert_allclose(u @ k @ u.T, np.diag(np.pi/32 * UNITS), atol=1e-14)

    # Each pair shares its initial angles and random streams (common random
    # numbers). Each final readout uses a separate stream from training.
    # The 32 pairs are independent. Never select a winner from repeated fits.
    pooled = {}
    for method in ('roto', 'sign'):
        energy = np.array([fit(1., [41000+i, MASS, SHOTS], method)[0]
                           for i in range(REPEATS)])
        lo, median, hi = np.quantile(energy, [.1, .5, .9])
        pooled.update({method + '_' + key: value for key, value in
                       [('mean', energy.mean()), ('p10', lo), ('median', median), ('p90', hi)]})

    for i, r in enumerate(RADII, start=1):
        scale = .5 * (1 + MASS/(2*r))**.25
        exact = np.linalg.eigvalsh(scale * k)[0]
        np.testing.assert_allclose(exact, scale*np.pi/16, rtol=1e-12, atol=0)
        sampled, hist = fit(scale, [40022, MASS, i, 0, 0, SHOTS], 'roto')
        row = dict(r=r, scale=scale, exact=exact, sampled=sampled,
                   relative_pct=100*abs(sampled-exact)/exact)
        row.update({f'c{j}': n for j, n in enumerate(hist)})
        row['repeats'] = REPEATS
        row.update({name: scale * value for name, value in pooled.items()})
        yield row


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path(__file__).with_suffix('.csv'))
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    records = list(benchmark())
    with args.out.open('w', newline='', encoding='ascii') as f:
        writer = csv.DictWriter(f, fieldnames=records[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    print(f'{len(records)} independently fitted radii saved to {args.out}')
    print(f'Independent sweep: {len(records)*13*SHOTS:,} shots')
    for name, settings in [('roto', 13), ('sign', 9)]:
        excess = abs(records[0][name+'_mean']/records[0]['exact'] - 1)
        print(f'{name} relative error of mean {excess:.4%}, {settings*SHOTS:,} shots per shared curve, '
              f'{REPEATS*settings*SHOTS:,} across {REPEATS} repeats')
