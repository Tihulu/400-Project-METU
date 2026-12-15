# SPDX-License-Identifier: AGPL-3.0-only
"""Fit and independently prepare one thermal mode at the photon number peak.

From the repository root, using the notebook environment:
    python further/peak_vqe.py --out results/peak_vqe.csv

The peak is the maximum on the saved spin-one grid. At that w, I supply
the analytic Hawking ratio to the preparation cost. This isolates circuit
training and readout from the separate QFT fit and interpolation experiment
in field_shots.py. Changing the mass shifts the physical frequency, while
the dimensionless occupation at the peak stays the same.

Each row contains two independent held-out histograms of the low register.
c0..c7 follow a three-angle VQE fit. d0..d7 use the known optimal angles.
Both readouts use the same number of shots. The VQE additionally spends
nine times that many shots on training. All gates are ideal in Qiskit Aer.
"""
import argparse
from pathlib import Path

import numpy as np

if __package__:
    from . import field_shots as field, photon_barrier
else:
    import field_shots as field
    import photon_barrier

BUDGETS = (256, 1024, 4096, 16384)
REPEATS = 24
SEED = 400


def number_peak():
    """Maximize d²N/(dt dE) on the tabulated grid, not its energy-weighted form."""
    grid = photon_barrier.grid()
    spectrum = photon_barrier.weight(grid) / np.expm1(8*np.pi*grid)
    return float(grid[np.argmax(spectrum)])


def readout(backend, angles, shots, seed):
    """Trace out the high register by summing counts over its bit strings."""
    counts = field.sample(backend, angles, "Z", shots, seed)[0]
    return counts.reshape(len(angles), 8, 8).sum(axis=1)


def run_batch(shots, repeats=REPEATS, seed=SEED):
    """Return one row per fit and direct control at one shot budget."""
    for name, value, minimum in (("shots", shots, 1), ("repeats", repeats, 1), ("seed", seed, 0)):
        if not isinstance(value, (int, np.integer)) or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    w = number_peak()
    q = np.exp(-8*np.pi*w)
    levels = np.arange(8)
    ideal = q**levels @ levels / np.sum(q**levels)
    bose = 1/np.expm1(8*np.pi*w)
    backend = field.simulator(0.)

    # Match the starting angles across budgets. Draw independent Aer
    # streams for the probes, the held-out VQE readout and the control.
    key = [seed, round(1000*w)]
    rng = np.random.default_rng(key)
    train_seed, read_seed, control_seed = np.random.SeedSequence(key+[shots]).generate_state(3)
    start = rng.uniform(-np.pi/2, np.pi/2, (repeats, 3))

    # Each projector acts on one disjoint pair. Sample all three costs
    # simultaneously at shifts 0 and ±π/2 in the X, Y and Z bases.
    probes = np.concatenate((start, start+np.pi/2, start-np.pi/2))
    freq = field.sample(backend, probes, "XYZ", shots, train_seed) / shots
    zero, plus, minus = np.split(field.pair_costs(freq, q), 3)
    a, b = zero-(plus+minus)/2, (plus-minus)/2
    delta = np.where((a == 0) & (b == 0), 0., np.arctan2(-b, -a))
    theta = start + delta
    c = readout(backend, theta, shots, read_seed)

    # Direct control. The j-th bit has odds q^(2^j) of being one.
    fixed = 2*np.arctan(q**(field.WEIGHTS/2))
    d = readout(backend, np.tile(fixed, (repeats, 1)), shots, control_seed)
    vqe, direct = c @ levels / shots, d @ levels / shots

    # These exact diagnostics are computed only after the fit. Compare
    # fitted vs ideal for training error, then vqe vs fitted for readout.
    fitted = np.sin(theta/2)**2 @ field.WEIGHTS
    before, after = field.exact_cost(start, q), field.exact_cost(theta, q)
    return [
        dict(w=w, shots=shots, trial=i, seed=seed, q=q, bose=bose, ideal=ideal,
             vqe=vqe[i], direct=direct[i], fitted=fitted[i],
             initial_cost=before[i], final_cost=after[i],
             **{f"theta{j}": t for j, t in enumerate(theta[i])},
             **{f"c{j}": count for j, count in enumerate(c[i])},
             **{f"d{j}": count for j, count in enumerate(d[i])})
        for i in range(repeats)
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/peak_vqe.csv"))
    args = parser.parse_args()
    rows = []
    print("shots       Bose     ideal     fitted      VQE    direct")
    for shots in BUDGETS:
        batch = run_batch(shots)
        rows.extend(batch)
        print(f"{shots:5d}", *(f"{np.mean([r[k] for r in batch]):.7f}"
                               for k in ("bose", "ideal", "fitted", "vqe", "direct")), flush=True)
    field.save(args.out, rows)


if __name__ == "__main__":
    main()
