# SPDX-License-Identifier: AGPL-3.0-only
"""Measure a six-qubit occupation VQE with Qiskit Aer.

Run from the root with the notebook requirements installed:
    python further/field_shots.py --out results/field_shots.csv --counts results/field_counts.csv

Input q is the fitted 14-qubit ratio saved by horizon_qft.py. The quantum
Fourier transform is not rerun or resampled. Three Ry–CX pairs purify an
eight-level geometric distribution. I estimate three separate projector
costs from the same XX, YY and Z measurements and fit all three harmonics
at once (parallel Rotosolve). No exact expectation enters the update.

The only optional noise is a known symmetric classical bit flip after each
measurement, including training. Real devices need separate calibration.
A correction to the held-out mean cannot undo a biased training step.
"""
import argparse
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit import ParameterVector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, ReadoutError

INPUT = Path(__file__).with_name("horizon_flux.csv")
BUDGETS = (256, 1024, 4096)
ERRORS = (0., .01)
WEIGHTS = np.array([1., 2., 4.])
ANGLES = ParameterVector("theta", 3)
# get_counts returns strings q5 ... q0. Quanta are in q2 q1 q0.
SIGNS = 1 - 2*((np.arange(64)[:, None] >> np.arange(6)) & 1)
PRODUCT = SIGNS[:, :3] * SIGNS[:, 3:]


@lru_cache(maxsize=1)
def inputs():
    with INPUT.open(encoding="utf-8") as f:
        return {float(r["w"]): (float(r["ratio"]), float(r["w"])*float(r["transmission_weight"]))
                for r in csv.DictReader(f)}


def measurement(basis):
    """Measure all three pairs in one common basis, retaining joint counts."""
    if basis not in ("X", "Y", "Z"):
        raise ValueError("Choose X, Y or Z")
    qc = QuantumCircuit(6)
    for j in range(3):
        qc.ry(ANGLES[j], j)
        qc.cx(j, j+3)
    if basis == "Y":
        qc.sdg(range(6))
    if basis != "Z":
        qc.h(range(6))
    qc.measure_all()
    return qc


@lru_cache(maxsize=4)
def simulator(error):
    model = NoiseModel()
    if error:
        model.add_all_qubit_readout_error(ReadoutError([[1-error, error], [error, 1-error]]))
    return AerSimulator(method="statevector", noise_model=model, max_parallel_threads=1)


def sample(backend, theta, bases, shots, seed):
    """Aer binds each row of angles to every circuit in bases."""
    binding = {p: theta[:, j].tolist() for j, p in enumerate(ANGLES)}
    result = backend.run([measurement(b) for b in bases], shots=shots,
                         parameter_binds=[binding for _ in bases],
                         seed_simulator=int(seed)).result()
    if not result.success:
        raise RuntimeError(result.status)
    counts = np.zeros((len(bases)*len(theta), 64), dtype=np.int64)
    for i, row in enumerate(counts):
        for bits, n in result.get_counts(i).items():
            row[int(bits, 2)] = n
    if not np.all(counts.sum(axis=-1) == shots):
        raise RuntimeError("Missing simulator shots")
    return counts.reshape(len(bases), len(theta), 64)


def pair_costs(frequencies, q):
    """Each input row is one normalized 64-outcome frequency table.

    The data, including ZZ and both Z marginals, are measured even when
    the ideal state would imply perfect register agreement.
    """
    t = q**(WEIGHTS/2)
    x, z = 2*t/(1+t*t), (1-t*t)/(1+t*t)
    fx, fy, fz = frequencies
    return .75 - (fz @ PRODUCT + z*(fz @ (SIGNS[:, :3]+SIGNS[:, 3:]))
                  + x*((fx-fy) @ PRODUCT))/4


def exact_cost(theta, q):
    """Diagnostic for a fixed fitted state, evaluated only after training."""
    return np.sin(theta/2 - np.arctan(q**(WEIGHTS/2)))**2 @ np.ones(3)


def run_batch(w, shots, error, repeats=24, seed=400):
    """Return one dict per independent fit at a tabulated dimensionless w."""
    for name, value, minimum in (("shots", shots, 1), ("repeats", repeats, 1), ("seed", seed, 0)):
        if not isinstance(value, (int, np.integer)) or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    if not 0 <= error < .5:
        raise ValueError("Require 0 <= readout error < 1/2")
    if not np.isfinite(w) or round(w, 12) not in inputs():
        raise ValueError("Choose a frequency 0.02, 0.04, ..., 0.60")
    w = round(w, 12)
    q, power_scale = inputs()[w]
    backend = simulator(error)
    # Match start angles across noise levels and budgets. Use separate
    # streams for experiment settings and for held-out readout.
    keys = [seed, round(100*w)]
    rng = np.random.default_rng(keys)
    train_seed, read_seed = np.random.SeedSequence(
        keys + [shots, round(1e9*error)]).generate_state(2)
    initial = rng.uniform(-np.pi/2, np.pi/2, (repeats, 3))
    probes = np.concatenate([initial, initial+np.pi/2, initial-np.pi/2])
    freq = sample(backend, probes, "XYZ", shots, train_seed) / shots
    at_zero, plus, minus = np.split(pair_costs(freq, q), 3)
    a, b = at_zero-(plus+minus)/2, (plus-minus)/2
    delta = np.where((a == 0) & (b == 0), 0., np.arctan2(-b, -a))
    theta = initial + delta
    # Each row of eight counts is the marginal over the three high bits.
    read = sample(backend, theta, "Z", shots, read_seed).reshape(repeats, 8, 8).sum(axis=1)
    measured = read @ np.arange(8) / shots
    corrected = (measured-7*error)/(1-2*error)
    before, after = exact_cost(initial, q), exact_cost(theta, q)
    probabilities = q**np.arange(8)
    target = float(probabilities @ np.arange(8) / probabilities.sum())
    return [dict(trial=i, q=q, target=target, power_scale=power_scale,
                 n=float(measured[i]), corrected=float(corrected[i]),
                 initial_cost=float(before[i]), final_cost=float(after[i]),
                 **{f"theta{j}":float(t) for j,t in enumerate(theta[i])},
                 **{f"c{j}":int(n) for j,n in enumerate(read[i])})
            for i in range(repeats)]


def summary(w, shots, error, trials, seed=400):
    first = trials[0]
    row = dict(w=w, shots=shots, error=error, repeats=len(trials), seed=seed,
               q=first["q"], target=first["target"], power_scale=first["power_scale"],
               bose=1/np.expm1(8*np.pi*w))
    for prefix, field in (("", "n"), ("corr_", "corrected")):
        values = [trial[field] for trial in trials]
        p10, median, p90 = np.quantile(values, [.1, .5, .9])
        row.update({prefix+k:v for k,v in zip(("mean","p10","median","p90"),
                                               (np.mean(values),p10,median,p90))})
    row["zeros"] = sum(t["n"] == 0 for t in trials)
    row["first"] = first["n"]
    for key in ["theta0","theta1","theta2"]+[f"c{i}" for i in range(8)]:
        row[key] = first[key]
    return row


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/field_shots.csv"))
    parser.add_argument("--counts", type=Path, default=Path("results/field_counts.csv"))
    args = parser.parse_args()
    if args.out.resolve() == args.counts.resolve():
        parser.error("Use separate paths for the summary and counts")
    data, runs = [], []
    for shots in BUDGETS:
        for error in ERRORS:
            for w in inputs():
                trials = run_batch(w, shots, error)
                data.append(summary(w, shots, error, trials))
                runs.extend(dict(w=w, shots=shots, error=error, trial=t["trial"],
                                 **{f"c{i}":t[f"c{i}"] for i in range(8)}) for t in trials)
            print(f"{shots} shots per circuit, error {error:.0%}, completed {len(runs)} fits", flush=True)
    save(args.out, data)
    save(args.counts, runs)


if __name__ == "__main__":
    main()
