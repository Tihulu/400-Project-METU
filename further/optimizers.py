# SPDX-License-Identifier: AGPL-3.0-only
"""Controlled optimizer study for the four-qubit METU 400 poster model.

Run from the repository root in the pinned reproduction environment:
    python further/optimizers.py --out my_runs.csv

The command-line run sets BLAS thread counts to one before importing NumPy.
For interactive use, set OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1 and
OMP_NUM_THREADS=1 before launching Python. Finite-difference SLSQP is
particularly sensitive to rounding and its path can vary across platforms.

The objective is K before multiplication by the positive radial factor.
Each seed fixes a common 16-angle start. Training uses either exact energies
or fresh multinomial samples in the joint X basis. One sample scores all
eight terms. The final state is scored exactly and with an independent sample
drawn *after* fitting. Neither score is used for model selection.

Methods and references:
  SLSQP: https://docs.scipy.org/doc/scipy-1.17.0/reference/optimize.minimize-slsqp.html
  COBYLA: https://docs.scipy.org/doc/scipy-1.17.0/reference/optimize.minimize-cobyla.html
  Parameter shift: https://arxiv.org/abs/1811.11184
  SPSA: https://doi.org/10.1109/9.119632 (Qiskit automatic calibration)
  Rotosolve: https://arxiv.org/abs/1905.09692
  Checked-Rotosolve adds a local heuristic for finite sampling, described below.
This uses ideal circuit probabilities. No Aer or physical device is involved.
"""
import argparse
import csv
import os
from pathlib import Path

if __name__ == "__main__":
    for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[variable] = "1"

import numpy as np
from numpy.testing import assert_allclose
from qiskit.circuit.library import n_local
from qiskit.quantum_info import Statevector
from qiskit_algorithms.optimizers import SPSA
from qiskit_algorithms.utils import algorithm_globals
from scipy.optimize import minimize

SEEDS = tuple(range(50, 60))
BUDGET, SHOTS, HOLDOUT = 768, 1024, 4096
METHODS = ("SLSQP", "Shift-SLSQP", "COBYLA", "SPSA", "Rotosolve", "Checked-Rotosolve")
REFERENCE = Path(__file__).with_name("optimizers.csv")

# Printed strings run from q3 to q0. Bit 0 means X=+1 and bit 1 means X=-1.
BITS = (np.arange(16)[:, None] >> np.arange(3, -1, -1)) & 1
X = 1 - 2*BITS
SCORES = (np.pi/32) * (9 + X @ [1, 3, 3, 2] + 2*(X[:, :-1]*X[:, 1:]).sum(axis=1))
WINNER = int(np.argmin(SCORES))
K0 = float(SCORES[WINNER])
# Applying an H gate to every qubit turns an X measurement into a Z measurement.
HADAMARD = (-1.0)**(BITS @ BITS.T) / 4
# Each fully connected CZ layer multiplies |b> by (-1)^(number of 11 pairs).
weight = BITS.sum(axis=1)
PHASE = (-1.0)**(weight*(weight-1)//2)
SHIFTS = np.eye(16) * (np.pi/2)


def initial_angles(seed):
    """Same start distribution and parameter order as reproduction/run.py."""
    return np.random.default_rng(seed).uniform(-np.pi, np.pi, 16)


def probabilities(theta):
    """Fast real-amplitude simulation of four Ry layers and three full CZ layers."""
    a = np.asarray(theta, dtype=float).reshape(4, 4)/2
    co, si = np.cos(a), np.sin(a)
    state = np.zeros(16)
    state[0] = 1
    for layer in range(4):
        # q0 varies fastest in Qiskit's statevector.
        for q in range(4):
            c, s = co[layer, q], si[layer, q]
            blocks = state.reshape(-1, 2, 1 << q)
            lo, hi = blocks[:, 0], blocks[:, 1]
            lo[:], hi[:] = c*lo - s*hi, s*lo + c*hi
        if layer < 3:
            state *= PHASE
    p = (HADAMARD @ state)**2
    return p / p.sum()


def product_angles():
    """Enumerate 16 classical scores and prepare the minimizing X product state."""
    x = np.zeros(16)
    x[-4:] = (np.pi/2)*X[WINNER, ::-1]
    return x


def estimate(counts):
    """Mean and empirical standard error of complete bit-string energies."""
    n = counts.sum()
    mean = float(counts @ SCORES / n)
    se = float(np.sqrt(counts @ (SCORES - mean)**2 / (n*(n-1))))
    return mean, se


class BudgetReached(Exception):
    """Raised before an optimizer could exceed the common call limit."""


class Objective:
    def __init__(self, budget, shots, rng):
        self.budget, self.shots, self.rng = budget, shots, rng
        self.calls = 0

    def mean_se(self, x):
        if self.calls >= self.budget:
            raise BudgetReached
        self.calls += 1
        p = probabilities(x)
        if self.shots == 0:
            return float(p @ SCORES), 0.0
        return estimate(self.rng.multinomial(self.shots, p))

    def __call__(self, x):
        return self.mean_se(x)[0]

    def shift_gradient(self, x):
        # Each angle occurs once and has a generator with eigenvalues ±1/2.
        return np.array([(self(x+d) - self(x-d))/2 for d in SHIFTS])


def rotosolve(f, start, checked=False):
    """Cyclic coordinate minimization. Re-estimate all three points every time.

    In sampled mode, Checked-Rotosolve spends two additional calls for an
    independent comparison of the old and proposed angles. Require an estimated
    gain greater than one combined standard error. This is a decision heuristic,
    not a significance test. In exact mode both variants coincide.
    """
    x = start.copy()
    verify = checked and f.shots > 0
    cost = 5 if verify else 3
    for step in range(f.budget // cost):
        i = step % len(x)
        d = SHIFTS[i]
        # E(delta) = C + A cos(delta) + B sin(delta)
        center, plus, minus = f(x), f(x+d), f(x-d)
        a = center - (plus + minus)/2
        b = (plus - minus)/2
        y = x.copy()
        if np.hypot(a, b) > 1e-14:
            y[i] += np.arctan2(-b, -a)
        if verify:
            old, se_old = f.mean_se(x)
            new, se_new = f.mean_se(y)
            if old - new <= np.hypot(se_old, se_new):
                continue
        x = y
    return x, "budget"


def fit(method, f, start, perturbation_seed):
    if method in ("Rotosolve", "Checked-Rotosolve"):
        return rotosolve(f, start, method == "Checked-Rotosolve")
    if method == "SPSA":
        # Qiskit Algorithms 0.4.0: 25 calibration pairs, 2 calls per update,
        # then 1 call at the returned point. Count all via Objective.
        previous = algorithm_globals.random_seed
        state = algorithm_globals.random.bit_generator.state
        try:
            algorithm_globals.random_seed = perturbation_seed
            solver = SPSA(maxiter=(f.budget - 51)//2)
            result = solver.minimize(fun=f, x0=start)
        finally:
            algorithm_globals.random_seed = previous
            algorithm_globals.random.bit_generator.state = state
        return result.x, "budget"
    if method == "COBYLA":
        result = minimize(f, start, method="COBYLA",
                          options={"maxiter": f.budget, "rhobeg": 1.0, "tol": 1e-6})
    else:
        checkpoints = [start.copy()]

        def record(xk):
            checkpoints.append(xk.copy())

        jac = f.shift_gradient if method == "Shift-SLSQP" else None
        try:
            result = minimize(f, start, method="SLSQP", jac=jac, callback=record,
                              options={"eps": 2.0**-26, "ftol": 1e-12, "maxiter": 1000})
        except BudgetReached:
            # At the cap return the last callback iterate, never the point
            # with the smallest noisy observation or a gradient probe.
            return checkpoints[-1], "budget"
    if result.success:
        return result.x, "converged"
    return result.x, "budget" if f.calls == f.budget else f"scipy-{result.status}"


def run(method, seed=50, shots=SHOTS, budget=BUDGET):
    """One reproducible fit. shots=0 selects an exact training objective.

    Use method='Product' for the structural reference, which has no search.
    The columns theta_0 through theta_15 preserve the returned Qiskit angles.
    """
    if method not in METHODS + ("Product",):
        raise ValueError(f"Unknown method: {method}")
    if not isinstance(shots, (int, np.integer)) or shots < 0 or shots == 1:
        raise ValueError("Use shots=0 or an integer >= 2")
    if not isinstance(budget, (int, np.integer)) or budget < 53:
        raise ValueError("Budget must allow SPSA calibration and at least one update")
    mode = "sampled" if shots else "ideal"
    if method == "Product":
        mode, shots, budget = "analytic", 0, 0
        start = product_angles()
        index = 0
    else:
        start = initial_angles(seed)
        index = 1 + METHODS.index(method)
    # Separate streams for training, fresh scoring, and SPSA directions.
    # SPSA sees the same sequence of directions in both observation modes.
    train = np.random.default_rng([seed, index, shots, 1])
    test = np.random.default_rng([seed, index, shots, 2])
    perturbation_seed = int(np.random.SeedSequence([seed, 3]).generate_state(1)[0])
    f = Objective(budget, shots, train)
    if method == "Product":
        x, status = start, "analytic"
    else:
        x, status = fit(method, f, start.copy(), perturbation_seed)
    p = probabilities(x)
    counts = test.multinomial(HOLDOUT, p)
    heldout, se = estimate(counts)
    exact = float(p @ SCORES)
    return dict(mode=mode, seed=seed, method=method, budget=budget,
                shots_per_call=shots, calls=f.calls, train_shots=shots*f.calls,
                status=status, start_exact=float(probabilities(start) @ SCORES),
                exact_energy=exact, exact_gap=max(0.0, exact - K0),
                ground_probability=float(p[WINNER]), heldout_shots=HOLDOUT,
                heldout_energy=heldout, heldout_se=se,
                heldout_counts=" ".join(map(str, counts)),
                **{f"theta_{i}": float(angle) for i, angle in enumerate(x)})


def verify(rows):
    """Independent checks using the Fourier matrix, tensor products and Qiskit."""
    j = np.arange(4)
    F = np.exp(2j*np.pi*np.outer(j, j)/4)/2
    P = F.conj().T @ np.diag((j-2)*np.sqrt(np.pi/8)) @ F
    B = P @ P
    K = (np.kron(B, np.eye(4)) + np.kron(np.kron(np.eye(2), B), np.eye(2))
         + np.kron(np.eye(4), B))/2
    assert_allclose(HADAMARD @ K @ HADAMARD, np.diag(SCORES), rtol=0, atol=1e-12)
    assert WINNER == 5 and abs(K0 - np.pi/16) < 1e-12
    circuit = n_local(4, "ry", "cz", reps=3, entanglement="full")
    for row in rows:
        start = product_angles() if row["method"] == "Product" else initial_angles(row["seed"])
        assert_allclose(probabilities(start) @ SCORES, row["start_exact"], atol=1e-12, rtol=0)
        x = np.array([row[f"theta_{i}"] for i in range(16)])
        state = Statevector(circuit.assign_parameters(x)).data
        p = probabilities(x)
        assert_allclose(abs(HADAMARD @ state)**2, p, atol=1e-10, rtol=0)
        assert_allclose(p[WINNER], row["ground_probability"], atol=1e-12, rtol=0)
        assert_allclose(np.vdot(state, K @ state), row["exact_energy"], atol=1e-10, rtol=0)
        assert_allclose(row["exact_energy"] - K0, row["exact_gap"], atol=1e-12, rtol=0)
        counts = np.fromstring(row["heldout_counts"], sep=" ", dtype=int)
        assert len(counts) == 16 and counts.sum() == row["heldout_shots"] == HOLDOUT
        assert np.all(counts >= 0)
        assert_allclose(estimate(counts), [row["heldout_energy"], row["heldout_se"]],
                        atol=1e-12, rtol=0)
        assert row["calls"] <= row["budget"]
        assert row["train_shots"] == row["calls"] * row["shots_per_call"]


def benchmark(seeds=SEEDS, budget=BUDGET, shots=SHOTS, methods=METHODS):
    """Paired starts, two training modes and one analytic reference."""
    if shots < 2:
        raise ValueError("Set the sampled regime to at least 2 shots")
    rows = [run(m, seed, n, budget) for seed in seeds for n in (0, shots) for m in methods]
    rows.append(run("Product"))
    verify(rows)
    return rows


def summary(rows):
    """Median exact regret and interquartile range across runs per variant."""
    groups = {}
    for row in rows:
        groups.setdefault((row["mode"], row["method"]), []).append(row)
    result = []
    for (mode, method), group in groups.items():
        gaps = np.array([row["exact_gap"] for row in group])
        q1, median, q3 = np.quantile(gaps, [.25, .5, .75])
        result.append(dict(mode=mode, method=method, n=len(group),
                           median_gap=float(median), q1=float(q1), q3=float(q3),
                           hits_1pct=int(np.sum(gaps <= .01*K0)),
                           median_calls=float(np.median([r["calls"] for r in group]))))
    return result


def read_csv(path=REFERENCE):
    """Read results with numeric types restored. Counts run from 0000 to 1111."""
    integers = {"seed", "budget", "shots_per_call", "calls", "train_shots", "heldout_shots"}
    strings = {"method", "mode", "status", "heldout_counts"}
    with Path(path).open(encoding="utf-8", newline="") as src:
        return [{k: v if k in strings else int(v) if k in integers else float(v)
                 for k, v in row.items()} for row in csv.DictReader(src)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Optional destination for per-run CSV")
    parser.add_argument("--check", action="store_true", help="Validate the saved CSV instead of fitting")
    args = parser.parse_args()
    if args.check:
        rows = read_csv()
        verify(rows)
    else:
        rows = benchmark()
    if args.out:
        with args.out.open("w", encoding="utf-8", newline="") as dest:
            w = csv.DictWriter(dest, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print("Mode      Method              Median gap       Q1        Q3      ≤1%    Median calls")
    for s in summary(rows):
        print(f"{s['mode']:9s} {s['method']:19s} {s['median_gap']:10.4g} "
              f"{s['q1']:10.4g} {s['q3']:10.4g}    {s['hits_1pct']:2d}/{s['n']:<2d} "
              f"{s['median_calls']:10g}")


if __name__ == "__main__":
    main()
