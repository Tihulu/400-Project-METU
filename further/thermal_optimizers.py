# SPDX-License-Identifier: AGPL-3.0-only
"""How much error comes from fitting the thermal circuit with finite shots?

    python further/thermal_optimizers.py --out results/thermal_optimizers.csv

Use the same three disjoint Ry–CX pairs and parent Hamiltonian as pair_vqe.
At w = M omega the input law q = exp(-8 pi w) determines both the cost
and an exact control circuit. The target is the normalized occupation on
n = 0,...,7. Separating this from the infinite Bose mean isolates training
and readout error from the truncation error studied in pair_vqe.

A call uses three fresh global settings (all X, all Y, all Z). The binomial
sampler below is exact for this circuit's grouped Pauli statistics. Tests
compare it with Qiskit probabilities. Only shot noise is included.
All optimizers use the same total training shots at each budget. Every
result gets a separate 8192-shot Z readout. The direct control spends no
training shots. An exact mean evaluated after training scores the fitted
state and is never fed back to the optimizer.

References
  Rotosolve, Ostaszewski et al. https://arxiv.org/abs/1905.09692
  Parameter shift, Schuld et al. https://arxiv.org/abs/1811.11184
  Simultaneous perturbation, Spall https://doi.org/10.1109/9.119632
The parallel update and shift-based SPSA below use this cost's extra
structure. The fixed schedules are examples, not fitted to each frequency.
"""

import argparse
import csv
from numbers import Integral
from pathlib import Path

import numpy as np

if __package__:
    from . import pair_vqe
else:
    import pair_vqe

FREQUENCIES = (.02, .08, .12, .30, .60)
BUDGETS = (3456, 27648)
CALLS = {"direct": 0, "rotosolve": 9, "parallel": 3, "shift_gd": 72, "spsa": 72}
METHODS = tuple(CALLS)
WEIGHTS = np.array([1., 2., 4.])
READOUT = 8192
SEED = 400
REPEATS = 64
OUTPUT = Path(__file__).with_suffix(".csv")


def _integer(value, name, minimum):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def _ratios(w):
    if not np.isfinite(w) or w <= 0:
        raise ValueError("w must be finite and positive")
    return np.exp(-4 * np.pi * w * WEIGHTS)


def direct_angles(w):
    """The ratio of the two amplitudes in pair j is tan(theta_j/2)."""
    return 2 * np.arctan(_ratios(w))


def basis_means(theta):
    """Expected XX, YY and Z_A on each pair. The rows are settings."""
    s = np.sin(theta)
    return np.array([s, -s, np.cos(theta)])


class Measurements:
    """Return all three pair costs, or sum them for a scalar optimizer."""

    def __init__(self, w, shots_per_setting, rng):
        # Same coefficients as the parent in pair_vqe.py.
        t = _ratios(w)
        self.x = 2 * t / (1 + t*t)
        self.z = (1 - t*t) / (1 + t*t)
        self.shots = shots_per_setting
        self.rng = rng
        self.calls = 0

    def local(self, theta):
        self.calls += 1
        means = basis_means(theta)
        if self.shots:
            # One X, Y or Z shot measures all three independent pairs.
            # Within each pair, the two Z outcomes coincide, ZZ = +1.
            # Drawing a second independent Z would underestimate variance.
            plus = self.rng.binomial(self.shots, (1 + means) / 2)
            means = 2 * plus / self.shots - 1
        xx, yy, za = means
        return .5 - self.z * za / 2 - self.x * (xx - yy) / 4

    def total(self, theta):
        return self.local(theta).sum()


def _minimum(at_zero, at_plus, at_minus):
    # For f(d) = c + a cos(d) + b sin(d), fit at d = 0, pi/2, -pi/2.
    a = at_zero - (at_plus + at_minus) / 2
    b = (at_plus - at_minus) / 2
    return np.arctan2(-b, -a)


def _fit(theta, method, measure, directions):
    shift = np.pi / 2
    if method == "rotosolve":
        # One complete scalar sweep. Each angle occurs in just one gate.
        f = measure.total
        for j, step in enumerate(shift * np.eye(3)):
            theta[j] += _minimum(f(theta), f(theta + step), f(theta - step))
    elif method == "parallel":
        # Each local cost depends on just one angle. The same three calls
        # can fit all three harmonics by retaining the separate pair costs.
        f = measure.local
        theta += _minimum(f(theta), f(theta + shift), f(theta - shift))
    elif method == "shift_gd":
        f = measure.total
        for k in range(12):
            grad = np.array([(f(theta+d) - f(theta-d)) / 2
                             for d in shift * np.eye(3)])
            theta -= (1.8 / max(1, k - 4)) * grad
    else:  # SPSA with a parameter-shift difference
        f = measure.total
        for k in range(36):
            signs = directions.choice([-1., 1.], size=3)
            # Additive first harmonics give (f+ - f-)/2 = signs · grad.
            # E[signs signs^T] = I. This choice need not work with cross terms.
            d = shift * signs
            grad = signs * ((f(theta+d) - f(theta-d)) / 2)
            theta -= (.72 / (1 + k/4)**.602) * grad
    return theta


def trial(w, method, budget, seed, ideal=False):
    """Run one fit. Supply budget=0 for 'direct' or ideal=True controls.

    Same seed means identical initial angles across all trained methods.
    Independent streams handle perturbations, training shots and readout.
    Both budgets use the same SPSA directions at a given seed. The random
    streams also repeat across budgets and frequencies. Compare methods
    within a condition and avoid pooling all rows as independent trials.
    """
    if method not in METHODS:
        raise ValueError(f"Choose one of {METHODS}")
    budget = _integer(budget, "budget", 0)
    seed = _integer(seed, "seed", 0)
    settings = 0 if ideal else 3 * CALLS[method]
    if settings and (budget == 0 or budget % settings):
        raise ValueError(f"budget must be a positive multiple of {settings}")
    if not settings and budget:
        raise ValueError("Use budget=0 for direct or ideal training")
    shots = budget // settings if settings else 0
    start_rng, directions, rest = np.random.SeedSequence(seed).spawn(3)
    start = np.random.default_rng(start_rng).uniform(-np.pi/2, np.pi/2, 3)
    which = METHODS.index(method)
    train_rng, read_rng = rest.spawn(len(METHODS))[which].spawn(2)
    meter = Measurements(w, shots, np.random.default_rng(train_rng))
    if method == "direct":
        theta = direct_angles(w)
    else:
        theta = _fit(start.copy(), method, meter, np.random.default_rng(directions))
    assert meter.calls == CALLS[method]

    # Only now use the known optimum for scoring. The occupation of A is
    # a sum of independent Bernoulli variables weighted by the bit values.
    target = pair_vqe.finite_mean(w, bits=3)
    cost = np.sum(np.sin((theta - direct_angles(w)) / 2)**2)
    p = np.sin(theta/2)**2
    ones = np.random.default_rng(read_rng).binomial(READOUT, p)
    return dict(theta=theta, start=start, n_fit=float(p @ WEIGHTS),
                n_shots=float(ones @ WEIGHTS / READOUT), cost=float(cost),
                target=target, calls=meter.calls, settings=settings,
                train_shots=budget, shots_per_setting=shots)


def summary(w, method, budget, repeats=REPEATS, seed=SEED):
    """Median and 90th percentile across starts, using absolute errors."""
    repeats = _integer(repeats, "repeats", 1)
    seed = _integer(seed, "seed", 0)
    runs = [trial(w, method, budget, i) for i in range(seed, seed+repeats)]
    first = runs[0]
    target = first["target"]
    fit = [abs(row["n_fit"] - target) for row in runs]
    readout = [abs(row["n_shots"] - target) for row in runs]
    return dict(w=w, method=method, budget=budget, repeats=repeats, seed=seed,
                calls=first["calls"], settings=first["settings"],
                shots_per_setting=first["shots_per_setting"], readout_shots=READOUT,
                target=target, cost_median=np.median([row["cost"] for row in runs]),
                fit_median=np.median(fit), fit_p90=np.quantile(fit, .9),
                readout_median=np.median(readout), readout_p90=np.quantile(readout, .9),
                zero_reads=sum(row["n_shots"] == 0 for row in runs))


def benchmark():
    """The zero-training control is shared by the two shot budgets."""
    for w in FREQUENCIES:
        yield summary(w, "direct", 0)
        for budget in BUDGETS:
            for method in METHODS[1:]:
                yield summary(w, method, budget)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results") / OUTPUT.name)
    args = parser.parse_args()
    rows = list(benchmark())
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="ascii") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} summaries, {len(rows)*REPEATS} trials → {args.out}")
