# SPDX-License-Identifier: AGPL-3.0-only
"""Repeat the shell fits with explicit Qiskit Aer measurement circuits.

From the checkout run python lab/measured.py --out results
Local statevector simulation with finite sampling, no device noise or IBM job.
The only input is the model in experiment.py. No CSV enters the fit.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from qiskit_aer import AerSimulator

if __package__:
    from . import experiment as ex
else:
    import experiment as ex


def circuit(theta):
    """Sample all four sites' address bits after the sine transform."""
    qc = ex.circuit(theta)
    qc.measure_all()
    return qc


def batch_seed(x, shots, stage):
    """Separate the two Aer jobs at every radius and budget.

    Aer 0.18.4 increments the seed by 2113 per circuit. At most 96
    circuits share a job. Reserve 250000 consecutive seeds per job.
    """
    if stage not in (0, 1):
        raise ValueError("Stage must be 0 for training or 1 for final readout.")
    i = ex.XS.index(x) * len(ex.BUDGETS) + ex.BUDGETS.index(shots)
    return 500_000 + i * 1_000_000 + stage * 250_000


def histograms(backend, circuits, shots, base, seen):
    """Preserve Qiskit q3 q2 q1 q0 ordering and zero-count bins."""
    result = backend.run(circuits, shots=shots, seed_simulator=base).result()
    if not result.success:
        raise RuntimeError(result.status)
    rows = np.zeros((len(circuits), ex.N), dtype=np.int64)
    for i, record in enumerate(result.results):
        key = record.seed_simulator
        if key in seen or not base <= key < base + 250_000:
            raise RuntimeError("Unexpected or reused Aer circuit seed.")
        seen.add(key)
        for label, count in result.get_counts(i).items():
            rows[i, int(label, 2)] = count
    if not np.all(rows.sum(axis=1) == shots):
        raise RuntimeError("Incomplete measured histogram.")
    return rows


def batch(x, shots, repeats=ex.REPEATS, *, backend=None, seen=None):
    """Return one row per trial. 'seed' is the zero-based repetition index.

    z, p, m encode the training counts at 0, +pi/2, -pi/2 respectively.
    c is an independent final readout. Each circuit uses 'shots' samples.
    """
    if not 1 <= repeats <= ex.REPEATS:
        raise ValueError("Use 1 to 32 repetitions per batch.")
    if backend is None:
        backend = AerSimulator(method="statevector", max_parallel_threads=1)
    if seen is None:
        seen = set()
    V = ex.potential(x)

    # The same circuit templates can be reused. All outcomes are sampled anew.
    train = histograms(backend, [circuit(t) for t in ex.PROBES] * repeats,
                       shots, batch_seed(x, shots, 0), seen).reshape(repeats, 3, ex.N)
    probes = ex.kinetic(np.asarray(ex.PROBES)) + (train @ V) / shots
    angles = [ex.optimal_angle(*v) for v in probes]
    final = histograms(backend, [circuit(t) for t in angles], shots,
                       batch_seed(x, shots, 1), seen)

    rows = []
    for i, angle in enumerate(angles):
        value = ex.kinetic(angle) + (final[i] @ V) / shots
        row = dict(x=x, shots=shots, seed=i, theta=angle, energy=value)
        row.update({f"c{j}": count for j, count in enumerate(final[i])})
        row.update(probe_zero=probes[i, 0], probe_plus=probes[i, 1], probe_minus=probes[i, 2])
        for prefix, counts in zip("zpm", train[i]):
            row.update({f"{prefix}{j}": count for j, count in enumerate(counts)})
        rows.append(row)
    return rows


def sweep():
    """Report the same statistics as experiment.py using only Aer samples."""
    backend = AerSimulator(method="statevector", max_parallel_threads=1)
    summaries, runs, seen = [], [], set()
    for x in ex.XS:
        exact, refined = ex.lowest(x), ex.lowest(x, ex.REFINED)
        outer = ex.geometry(x)[2]
        theta, ideal = ex.ideal_fit(x)
        pauli, position = ex.readout_se(x, theta, 1)
        for shots in ex.BUDGETS:
            rows = batch(x, shots, backend=backend, seen=seen)
            runs.extend(rows)
            values = np.array([r["energy"] for r in rows])
            p10, median, p90 = np.percentile(values, [10, 50, 90])
            summaries.append(dict(x=x, R_in=ex.M*x, R_out=outer, shots=shots, repeats=len(rows),
                flat=ex.kinetic(0.), exact=exact, refined=refined, theta=theta, ideal=ideal,
                mean=values.mean(), median=median, p10=p10, p90=p90,
                rmse=np.sqrt(np.mean((values-exact)**2)), below=np.count_nonzero(values < exact),
                pauli_se=pauli/np.sqrt(shots), position_se=position/np.sqrt(shots)))
    if len(seen) != 4*len(runs):
        raise RuntimeError("Not every circuit has a unique random seed.")
    return summaries, runs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in zip(("measured-summary.csv", "measured.csv"), sweep()):
        with (out / name).open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"{len(rows)} rows in {out / name}")


if __name__ == "__main__":
    main()
