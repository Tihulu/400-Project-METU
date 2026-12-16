"""Exploratory marginal ratios of geometric mean endpoint errors.

Only the archived 2 x 2 allocation experiment enters this analysis.
No search, threshold labels, monitors or geometry-control results are used.
"""
import csv
from itertools import product
from math import isfinite
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = HERE.parent / "allocation" / "runs.csv"
OUTPUT = HERE / "error_contrasts.csv"
MODES = (220, 221)
DEPS = (0., .001)
ENC = ("dense", "compact")
POL = ("uniform", "adaptive")
SEEDS = range(701, 721)
REPLICATES = 20_000
# Values are ordered as numerator, denominator. Each has four equally weighted cells.
EFFECTS = {"allocation": ("adaptive", "uniform"), "encoding": ("compact", "dense")}


def endpoints(rows):
    """Reject missing cells, duplicates, zero errors and out-of-design data."""
    table = {}
    for r in rows:
        key = (float(r["dep"]), int(r["mode"]), r["encoding"], r["allocation"], int(r["seed"]))
        if key in table:
            raise ValueError(f"Duplicate endpoint {key}")
        e = float(r["rel_error"])
        if not isfinite(e) or e <= 0:
            raise ValueError(f"Expected a positive finite error at {key}")
        if float(r["flip"]) != .01 or int(r["step"]) != 10 or int(r["shots"]) != 1_566_720:
            raise ValueError(f"Unexpected noise, step or budget at {key}")
        table[key] = e
    if set(table) != set(product(DEPS, MODES, ENC, POL, SEEDS)):
        raise ValueError("Expected 320 endpoints across the 16 primary cells")
    return table


def contrast(table, dep, effect, seed, reps=REPLICATES):
    # Axes are side, target, level of the other factor, then bootstrap replicate.
    rng = np.random.Generator(np.random.PCG64(seed))
    sides = EFFECTS[effect]
    other = ENC if effect == "allocation" else POL
    observed = np.empty((2, 2, 2))
    simulated = np.empty((2, 2, 2, reps))
    for i, j, k in np.ndindex(observed.shape):
        a, b = sides[i], other[k]
        encoder, policy = (b, a) if effect == "allocation" else (a, b)
        values = np.log([table[dep, MODES[j], encoder, policy, seed_id] for seed_id in SEEDS])
        observed[i, j, k] = values.mean()
        # Seed labels repeat across arms. Actual simulation streams are independent.
        # Draw new indices for each cell, never matched seeds between the two sides.
        index = rng.integers(len(values), size=(reps, len(values)))
        simulated[i, j, k] = values[index].mean(axis=1)
    diffs = observed[0] - observed[1]
    draws = np.exp((simulated[0] - simulated[1]).mean(axis=(0, 1)))
    lo, hi = np.quantile(draws, [.025, .975], method="linear")
    num, den = np.exp(observed.mean(axis=(1, 2)))
    return dict(dep=dep, flip=.01, effect=effect, numerator=sides[0], denominator=sides[1],
                ratio=np.exp(diffs.mean()), low=lo, high=hi, gm_num=num, gm_den=den,
                ratio_220=np.exp(diffs[0].mean()), ratio_221=np.exp(diffs[1].mean()),
                other0=other[0], other1=other[1],
                ratio_220_other0=np.exp(diffs[0, 0]), ratio_220_other1=np.exp(diffs[0, 1]),
                ratio_221_other0=np.exp(diffs[1, 0]), ratio_221_other1=np.exp(diffs[1, 1]),
                n_per_side=80, n_per_cell=20, replicates=reps, rng_seed=seed)


def analyze():
    with RUNS.open(encoding="utf-8", newline="") as src:
        table = endpoints(csv.DictReader(src))
    return [contrast(table, dep, effect, 20261216 + i)
            for i, (dep, effect) in enumerate(product(DEPS, EFFECTS))]


if __name__ == "__main__":
    results = analyze()
    with OUTPUT.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    for r in results:
        print(f"{r['dep']:.3f} {r['numerator']}/{r['denominator']} "
              f"{r['ratio']:.4f} [{r['low']:.4f}, {r['high']:.4f}]")
