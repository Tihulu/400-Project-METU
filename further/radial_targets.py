# SPDX-License-Identifier: AGPL-3.0-only
"""Fit each radial Hamiltonian independently. Run from the repository root.

    python further/radial_targets.py --out results/radial_targets.csv

The first four controls reproduce the *operators* of the normalization study.
The last is the fixed-coordinate-momentum quadratic form on a spatial slice.
All circuits are new local simulations. No 2022 point is used for training.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from qiskit.quantum_info import Statevector

if __package__:
    from .hawkingrad_fixed import RADII, ORIGINAL, make_operators, scale
    from .radius_shots import ORDER, UNITS, x_circuit, measure
else:
    from hawkingrad_fixed import RADII, ORIGINAL, make_operators, scale
    from radius_shots import ORDER, UNITS, x_circuit, measure

SHOTS, SEED = 1024, 40022
TARGETS = ("fixed", "once", "half", "old", "slice")
K0 = np.pi/16
TABLE = Path(__file__).with_suffix(".csv")


def operators(mass, reverse=False):
    """Emit H=aK in scan order. Only the two history controls depend on order."""
    grid = RADII[::-1] if reverse else RADII
    product = 1.
    for step, r in enumerate(grid, 1):
        s = float(scale(r, mass))
        product *= s
        psi = 1 + mass/(2*r)
        factors = (s, 2*s, product, 2*product, psi**-4)
        for j, a in enumerate(factors):
            history = TARGETS[j] in ("half", "old")
            if reverse and not history:
                continue  # the very same local Hamiltonian has already been fit
            yield dict(M=mass, r=float(r), target=TARGETS[j],
                       direction=("back" if reverse else "forward") if history else "local",
                       step=step if history else 0, a=float(a))


def fit(spec, shots, seed=SEED):
    """A fresh four-angle Rotosolve, with one final independent readout.

    Every term is an X string. In this basis H is diagonal, with entries
    a*pi/32 times UNITS. Score a complete string to retain correlations.
    shots=0 requests exact expectation values. Do not warm start from K
    or a previous target. Use independent random streams for all fits.
    """
    if not isinstance(shots, int) or shots < 0:
        raise ValueError("shots must be a nonnegative integer")
    key = [seed, spec["M"], round(10*spec["r"]), TARGETS.index(spec["target"]),
           int(spec["direction"] == "back"), shots]
    init, train, read = map(np.random.default_rng, np.random.SeedSequence(key).spawn(3))
    theta = init.uniform(-np.pi/8, np.pi/8, 4)
    spectrum = spec["a"] * np.pi/32 * UNITS

    def energy(x):
        if shots:
            return float(measure(x, shots, train) @ spectrum / shots)
        p = Statevector.from_instruction(x_circuit(x)).probabilities()
        return float(p @ spectrum)

    for j in ORDER:  # even qubits first, then odd qubits
        d = np.zeros(4)
        d[j] = np.pi/2
        e0, ep, em = energy(theta), energy(theta+d), energy(theta-d)
        # E(delta) = c + A cos(delta) + B sin(delta). Scale-relative
        # arithmetic matters for the exponentially small legacy energies.
        A, B = e0 - (ep+em)/2, (ep-em)/2
        if A or B:
            theta[j] += np.arctan2(-B, -A)
    if not shots:
        return energy(theta), theta, None
    counts = measure(theta, shots, read, readout=True)
    return float(counts @ spectrum / shots), theta, counts


def benchmark(masses=range(11)):
    K, _, _ = make_operators(ORIGINAL)
    for mass in masses:
        for reverse in (False, True):
            for spec in operators(mass, reverse):
                # Independent reference, in the position basis.
                exact = float(np.linalg.eigvalsh(spec["a"] * K)[0])
                ideal, _, _ = fit(spec, 0)
                sampled, theta, counts = fit(spec, SHOTS)
                np.testing.assert_allclose(exact, spec["a"]*K0, atol=0, rtol=1e-12)
                row = dict(**spec, exact=exact, ideal=ideal, sampled=sampled, shots=SHOTS)
                row.update({f"theta{j}": v for j, v in enumerate(theta)})
                row.update({f"c{j}": int(n) for j, n in enumerate(counts)})
                yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=TABLE)
    out = parser.parse_args().out
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = list(benchmark())
    with out.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} operators, {2*len(rows)} independent fits, saved to {out}")
    print("Maximum relative ideal residual", max(abs(d["ideal"]/d["exact"]-1) for d in rows))


if __name__ == "__main__":
    main()
