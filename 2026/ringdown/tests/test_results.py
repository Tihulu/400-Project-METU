"""Audit the archived searches with the Python standard library alone.

Run python -m unittest discover -s tests -p test_results.py -v at the study root.
Only the auditor uses reference roots. The reference construction here uses the
independent angular iteration and tridiagonal determinant in check_records.py.
"""

import csv
from contextlib import redirect_stdout
import io
from collections import defaultdict
from functools import lru_cache
from itertools import product
import math
from pathlib import Path
from statistics import median, NormalDist, quantiles
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from check_records import audit, radial, residual, root

EXP = ROOT / "experiments"
CLOCK = 68.4 * 4.9254909476412675e-6
SEEDS = range(101, 113)
BUDGETS = (97920, 1566720)
MODES = (220, 221)
METHODS = ("pauli", "ancilla", "adaptive", "spsa")


def records(name):
    with (EXP / f"{name}.csv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def group(row):
    return row["method"], int(row["mode"]), int(row["budget"]), float(row["noise"])


def key(row):
    return (*group(row), int(row["seed"]))


def frequency(row):
    return complex(float(row["u"]), -float(row["v"]))


def physical(z):
    return z.real / (2 * math.pi * CLOCK), -z.imag / CLOCK, -1000 * CLOCK / z.imag


@lru_cache(maxsize=1)
def references():
    """Track three separate roots from Schwarzschild, without qnm or saved fits."""
    refs = {}
    for mode, value in enumerate((.374-.089j, .347-.274j, .301-.478j), 220):
        for j in range(0, 69, 4):
            value = root(value, j / 100)
        refs[mode] = value
    return refs


def wilson(successes, n):
    z = NormalDist().inv_cdf(.975)
    p = successes / n
    center = (p + z*z / (2*n)) / (1 + z*z/n)
    half = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / (1 + z*z/n)
    return center - half, center + half


class ArchiveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.history = defaultdict(list)
        cls.groups = defaultdict(list)
        for row in records("history"):
            cls.history[key(row)].append(row)
        for row in records("runs"):
            cls.groups[group(row)].append(row)

    def close(self, actual, expected, tolerance=1e-9):
        self.assertAlmostEqual(float(actual), float(expected), delta=tolerance)

    def test_design_and_budgets(self):
        expected = set(product(METHODS, MODES, BUDGETS, (0.,)))
        expected.update(product(("ancilla", "pauli"), MODES, (BUDGETS[1],), (.01,)))
        self.assertEqual(set(self.groups), expected)
        self.assertEqual(set(self.history), {(*g, s) for g in expected for s in SEEDS})
        for g, runs in self.groups.items():
            method, mode, budget, noise = g
            self.assertCountEqual([int(row["seed"]) for row in runs], SEEDS)
            for run in runs:
                with self.subTest(run=key(run)):
                    self.assertEqual(int(run["shots"]), budget)
                    self.assertEqual(int(run["queries"]), 170)
                    self.assertEqual(int(run["circuits"]), 170 * (9 if method == "pauli" else 1))
                    self.assertGreater(float(run["seconds"]), 0)
                    trace = sorted(self.history[key(run)], key=lambda row: int(row["step"]))
                    self.assertEqual([int(r["step"]) for r in trace], list(range(11)))
                    self.assertEqual(int(trace[0]["shots"]), 0)
                    self.assertEqual(frequency(trace[0]), .5 - (.08j if mode == 220 else .24j))
                    self.assertEqual(int(trace[-1]["shots"]), budget)
                    for a, b in zip(trace, trace[1:]):
                        self.assertGreater(int(b["shots"]), int(a["shots"]))
                        if method != "adaptive":
                            self.assertEqual(int(b["shots"]) - int(a["shots"]), budget // 10)
                    for col in ("u", "v", "a", "b", "c", "p", "q", "r", "f", "gamma", "tau",
                                "abs_error", "rel_error", "success", "wrong", "nearest",
                                "f_error", "gamma_error", "tau_error", "seconds"):
                        self.close(run[col], trace[-1][col])
                    self.close(run["final_cost"], trace[-1]["cost"])
                    self.close(run["final_shots"], trace[-1]["eval_shots"])
                    if method != "pauli":
                        self.close(run["final_k"], trace[-1]["k"])

    def test_scores_and_starts(self):
        refs = references()
        starts = {}
        for ident, rows in self.history.items():
            mode = ident[1]
            ref = refs[mode]
            fr, gr, tr = physical(ref)
            for row in rows:
                z = frequency(row)
                self.assertGreater(z.real, 0)
                self.assertLess(z.imag, 0)
                f, g, t = physical(z)
                if int(row["step"]) == 0:
                    ang = tuple(float(row[k]) for k in "abcpqr")
                    self.assertEqual(ang, starts.setdefault(mode, ang))
                    self.assertIn(row["cost"], ("", None))
                for col, value in (("f", f), ("gamma", g), ("tau", t), ("f_error", abs(f - fr)),
                                   ("tau_error", abs(t - tr)), ("gamma_error", abs(g - gr)),
                                   ("abs_error", abs(z - ref)),
                                   ("rel_error", abs(z - ref) / abs(ref))):
                    self.close(row[col], value)
                nearest = min(refs, key=lambda n: abs(z - refs[n]))
                self.assertEqual(int(row["nearest"]), nearest)
                self.assertEqual(int(row["wrong"]), int(nearest != mode))
                success = nearest == mode and abs(z - ref) <= .01 * abs(ref)
                self.assertEqual(int(row["success"]), int(success))

    def test_original_branch_switch_and_readout(self):
        # The original archive also has a standalone, standard-library audit.
        self.assertTrue(__debug__, "Run the legacy audit without Python -O")
        with redirect_stdout(io.StringIO()):
            audit(ROOT)

    def test_second_event(self):
        rows = records("second_event")
        history = records("second_event_history")
        self.assertCountEqual([row["quantity"] for row in rows], ["f", "tau"])
        spin = .67
        clock = 67.3 * 4.9254909476412675e-6
        ref = root(references()[220], spin)
        self.assertEqual(len(history), int(rows[0]["nit"]) + 1)
        for i, h in enumerate(history):
            self.assertEqual(int(h["iteration"]), i)
            z = complex(float(h["Re_z"]), -float(h["minus_Im_z"]))
            self.close(h["energy"], residual(radial(z, spin), h), 1e-12)
        for row in rows:
            self.assertEqual(row["event"], "GW150914")
            self.assertEqual(int(row["shots"]), 0)
            self.close(row["spin"], spin)
            self.close(row["mass"], 67.3)
            self.close(row["u_ref"], ref.real, 1e-11)
            self.close(row["v_ref"], -ref.imag, 1e-11)
            self.close(row["abs_error"], abs(z - ref), 1e-11)
            self.assertLess(abs(z - ref), 1e-7)
            self.close(row["u_vqe"], z.real)
            self.close(row["v_vqe"], -z.imag)
            for column, value in (("ref", ref), ("vqe", z)):
                expected = (value.real / (2 * math.pi * clock) if row["quantity"] == "f"
                            else -1000 * clock / value.imag)
                self.close(row[column], expected)
                self.assertLess(float(row["low"]), expected)
                self.assertLess(expected, float(row["high"]))

    def test_baseline(self):
        known = records("references")
        self.assertCountEqual([int(row["mode"]) for row in known], [220, 221, 222])
        for row in known:
            self.assertLess(abs(frequency(row) - references()[int(row["mode"])]), 1e-11)
        rows = records("baseline")
        self.assertCountEqual([int(row["mode"]) for row in rows], MODES)
        for row in rows:
            mode = int(row["mode"])
            ref = references()[mode]
            path = [r for r in records("baseline_history") if int(r["mode"]) == mode]
            start = self.history[("pauli", mode, BUDGETS[0], 0., 101)][0]
            self.assertEqual(len(path), int(row["nit"]) + 1)
            for col in "uvabcpqr":
                self.close(start[col], path[0][col], 1e-12)
                self.close(row[col], path[-1][col], 1e-12)
            for i, h in enumerate(path):
                self.assertEqual(int(h["step"]), i)
                self.close(h["abs_error"], abs(frequency(h) - ref), 1e-11)
                self.close(h["rel_error"], abs(frequency(h) - ref) / abs(ref), 1e-11)
            self.close(row["u_ref"], ref.real, 1e-11)
            self.close(row["v_ref"], -ref.imag, 1e-11)
            z = frequency(row)
            self.close(row["abs_error"], abs(z - ref), 1e-11)
            self.assertLess(abs(z - ref), 1e-5)
            for col, value in zip(("f", "gamma", "tau"), physical(z)):
                self.close(row[col], value)
            angles = {k: row[v] for k, v in zip("uvwpqr", "abcpqr")}
            self.assertLess(residual(radial(z, .68), angles), 1e-12)

    def test_summary_includes_every_seed(self):
        self.check_summary(records("summary"), self.groups, group)

    def test_convergence_includes_every_seed(self):
        def step(row):
            return (*group(row), int(row["step"]))

        traces = defaultdict(list)
        for history in self.history.values():
            for row in history:
                traces[step(row)].append(row)
        self.check_summary(records("convergence"), traces, step)

    def check_summary(self, summaries, groups, identifier):
        self.assertCountEqual(list(map(identifier, summaries)), groups.keys())
        for row in summaries:
            with self.subTest(condition=identifier(row)):
                runs = groups[identifier(row)]
                n = len(runs)
                wins = sum(int(r["success"]) for r in runs)
                self.assertEqual(int(row["n"]), n)
                self.assertEqual(int(row["wins"]), wins)
                self.close(row["success_rate"], wins / n)
                lo, hi = wilson(wins, n)
                self.close(row["ci_low"], lo, 1e-12)
                self.close(row["ci_high"], hi, 1e-12)
                wins2 = sum(not int(r["wrong"]) and float(r["rel_error"]) <= .02 for r in runs)
                self.close(row["frac_2pct"], wins2 / n)
                if "step" in row:
                    self.close(row["median_shots"], median(int(r["shots"]) for r in runs))
                self.assertEqual(int(row["wrong"]), sum(int(r["wrong"]) for r in runs))
                self.assertEqual(int(row["total_shots"]), sum(int(r["shots"]) for r in runs))
                for col in ("f", "tau", "gamma", "f_error", "tau_error", "abs_error",
                            "rel_error", "seconds"):
                    self.close(row["median_" + col], median(float(r[col]) for r in runs))
                for field in ("rel_error", "f", "tau", "gamma"):
                    quartiles = quantiles([float(r[field]) for r in runs], method="inclusive")
                    self.close(row["q25_" + field], quartiles[0])
                    self.close(row["q75_" + field], quartiles[2])


if __name__ == "__main__":
    unittest.main()
