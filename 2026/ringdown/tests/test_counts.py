"""Reconstruct every measured cost and allocation without Qiskit or qnm."""

import csv
from functools import lru_cache
import gzip
from itertools import groupby, product
import math
import unittest

from test_results import EXP, frequency, key, records
from check_records import coefficients, radial

BASES = tuple("".join(pair) for pair in product("XYZ", repeat=2))
PARAMETERS = tuple("uvabcpqr")


def searches():
    """Stream one search at a time in the recorded execution order."""
    with gzip.open(EXP / "counts.csv.gz", "rt", encoding="utf-8", newline="") as src:
        for ident, rows in groupby(csv.DictReader(src), key):
            yield ident, list(rows)


@lru_cache(maxsize=16384)
def terms(z):
    # Independent angular series, radial elimination and Pauli traces.
    return list(coefficients(radial(z, .68)))


def estimate(row):
    """Use only the trial frequency, measured histograms and per-call budget."""
    shots = int(row["eval_shots"])
    if row["method"] != "pauli":
        zero, one = int(row["k"]), int(row["one"])
        if zero < 0 or one < 0 or zero + one != shots:
            raise ValueError(f"Invalid ancilla counts in query {row['query']}")
        return 4 * zero / shots
    n, remainder = divmod(shots, 9)
    hist = {b: [int(row[f"{b}_{i:02b}"]) for i in range(4)] for b in BASES}
    if remainder or any(sum(h) != n or min(h) < 0 for h in hist.values()):
        raise ValueError(f"Invalid joint-basis counts in query {row['query']}")
    if row["k"] or row["one"]:
        raise ValueError("Unexpected ancilla counts in Pauli record")
    cost = 0.
    for label, coeff in terms(frequency(row)):
        mask = 2 * int(label[0] != "I") + int(label[1] != "I")
        ticks = hist[label.replace("I", "Z")]
        signed = sum(v * (-1)**((i & mask).bit_count()) for i, v in enumerate(ticks))
        cost += coeff * signed / n
    return cost


def expected_shots(step, remaining, previous):
    """Independent check of adaptive allocations, including the final remainder."""
    units = remaining // 17
    if step == 10:
        return units
    factor = 1 if previous is None else min(1.35, max(.85, math.sqrt(2 / (previous + .5))))
    current = factor * step**.65
    future = sum(i**.65 for i in range(step + 1, 11))
    return max(1, min(units - (10 - step), round(units * current / (current + future))))


class CountTests(unittest.TestCase):
    def test_histograms_costs_and_allocation(self):
        checkpoints = {(key(r), int(r["step"])): r for r in records("history")}
        unseen = {key(r) for r in records("runs")}
        global_seeds = set()
        total = 0
        for ident, rows in searches():
            method, mode, budget, noise, seed = ident
            with self.subTest(run=ident):
                self.assertIn(ident, unseen)
                unseen.remove(ident)
                self.assertEqual(len(rows), 170)
                spent = 0
                seeds = set()
                previous = None
                for index, row in enumerate(rows):
                    i, j = divmod(index, 17)
                    step = i + 1
                    monitor = j == 16
                    if j == 0:
                        shots = (expected_shots(step, budget - spent, previous)
                                 if method == "adaptive" else budget // 170)
                    self.assertGreater(shots, 0)
                    self.assertEqual(int(row["eval_shots"]), shots)
                    spent += shots
                    self.assertEqual(int(row["shots"]), spent)
                    self.assertEqual(int(row["query"]), index + 1)
                    self.assertEqual(int(row["step"]), step)
                    self.assertEqual(row["role"], "monitor" if monitor else "probe")
                    offset = 0 if monitor else (j % 2 if method == "spsa" else j)
                    self.assertEqual(int(row["job_index"]), offset)
                    job_seed = int(row["job_seed"])
                    if offset == 0:
                        self.assertEqual(job_seed % 256, 0)
                        self.assertNotIn(job_seed, global_seeds)
                        global_seeds.add(job_seed)
                        seeds.add(job_seed)
                    else:
                        self.assertEqual(job_seed, int(rows[index - offset]["job_seed"]))
                    self.assertAlmostEqual(estimate(row), float(row["cost"]), delta=2e-11)
                    if monitor:
                        saved = checkpoints[ident, step]
                        self.assertEqual(saved["k"], row["k"])
                        for name in (*PARAMETERS, "shots", "eval_shots", "cost"):
                            self.assertAlmostEqual(float(row[name]), float(saved[name]), delta=1e-12)
                        if method == "adaptive":
                            previous = int(row["k"])
                self.assertEqual(len(seeds), 90 if method == "spsa" else 20)
                self.assertEqual(spent, budget)
                total += spent
        self.assertFalse(unseen)
        self.assertEqual(len(global_seeds), 8160)
        self.assertEqual(total, 235_008_000)


if __name__ == "__main__":
    unittest.main()
