"""Audit the finite radial sections, with N=d−1 at every query.

The reconstruction uses an independently assembled tridiagonal matrix and
the QR replay in test_paths. KERR_FULL_REPLAY=1 regenerates all 480 paths.
Reference roots enter only the separate endpoint and summary checks.
"""

from collections import defaultdict
from contextlib import ExitStack
from functools import lru_cache
from itertools import product
import os
from statistics import median
import unittest
from unittest.mock import patch

import numpy as np

import test_paths as audit
from test_reduction import START, kernel, normalize, polish, section
import search

SEEDS = range(3001, 3049)
CELLS = tuple(product(START, range(2, 7)))
DESIGNS = {(*cell, seed) for cell in CELLS for seed in SEEDS}


def key(row):
    return int(row["mode"]), int(row["q"]), int(row["seed"])


@lru_cache(maxsize=256)
def finite(z, d):
    """Assemble all d equations explicitly. Do not evaluate an exterior tail."""
    return normalize(section(z, N=d-1))


@lru_cache(maxsize=10)
def warm_start(mode, d):
    A = section(START[mode], N=d-1)
    head = np.r_[1, np.linalg.solve(A[:3, 1:4], -A[:3, 0])]
    if d == 4:
        return head / np.linalg.norm(head)
    # Solve equations 4 through d−1 with the first four amplitudes held fixed.
    lower = np.linalg.solve(A[4:, 4:], -A[4:, :4] @ head)
    state = np.r_[head, lower]
    return state / np.linalg.norm(state)


class UnreducedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.steps = defaultdict(list)
        for row in audit.records("unreduced_counts.csv.gz"):
            cls.steps[key(row)].append(row)

    def test_inclusive_last_row_and_warm_start(self):
        for mode, q in CELLS:
            z, d = START[mode], 2**q
            with self.subTest(mode=mode, d=d):
                T = finite(z, d)
                initial = warm_start(mode, d)
                observed = kernel.matrix(z, d, N=d-1)
                np.testing.assert_allclose(observed, T, atol=2e-12, rtol=0)
                np.testing.assert_allclose(search.initialize(z, d, N=d-1), initial,
                                           atol=2e-12, rtol=0)
                self.assertLess(np.linalg.norm(np.delete(T @ initial, 3)), 2e-12)
                # The finite and Schur-reduced problems differ at the last row.
                reduced = kernel.matrix(z, d, N=192)
                np.testing.assert_allclose(reduced[:-1], T[:-1], rtol=0, atol=2e-12)
                self.assertGreater(np.linalg.norm(reduced[-1]-T[-1]), 1e-5)
                with self.assertRaises(ValueError):
                    kernel.matrix(z, d, N=d-2)

    def test_design_shots_and_counts(self):
        self.assertEqual(set(self.steps), DESIGNS)
        other = {int(r["seed"]) for name in ("pilot_runs.csv", "endpoints.csv")
                 for r in audit.records(name)}
        self.assertTrue(other.isdisjoint(SEEDS))
        total = calls = 0
        for ident, path in self.steps.items():
            mode, q, seed = ident
            d = 2**q
            with self.subTest(run=ident):
                self.assertEqual(len(path), 10)
                spent = 0
                for i, row in enumerate(path, 1):
                    self.assertFalse({"hit", "nearest", "rel_error", "finite_hit"} & set(row))
                    self.assertEqual(int(row["step"]), i)
                    self.assertEqual((int(row["d"]), int(row["N"])), (d, d-1))
                    shots = int(row["per_probe"])
                    self.assertEqual(4*d*shots, 147456)
                    self.assertEqual(int(row["monitor_shots"]), 9216)
                    k = audit.decoded(row)
                    self.assertEqual(len(k), 4*d)
                    self.assertTrue(np.all((0 <= k) & (k <= shots)))
                    self.assertTrue(0 <= int(row["k_monitor"]) <= 9216)
                    spent += shots*len(k) + 9216
                    self.assertEqual(int(row["shots"]), spent)
                    calls += len(k)+1
                self.assertEqual(spent, 1566720)
                total += spent
        self.assertEqual(total, 752025600)
        self.assertEqual(calls, 480960)

    def test_independent_finite_draws_and_guarded_replay(self):
        seeds = SEEDS if os.environ.get("KERR_FULL_REPLAY") == "1" else [SEEDS.start]
        # Substitute the direct section only in the independent test harness.
        with patch.object(audit, "reduced", finite):
            for (mode, q), seed in product(CELLS, seeds):
                ident = mode, q, seed
                with self.subTest(run=ident):
                    d = 2**q
                    z, psi = START[mode], warm_start(mode, d)
                    rng = np.random.default_rng([720260, mode, q, 0, seed])
                    shots = 147456 // (4*d)
                    jobs = []
                    for i, row in enumerate(self.steps[ident]):
                        k = audit.decoded(row)
                        zs, states, _ = audit.candidates(z, psi, i, k, shots)
                        p = audit.flag_probabilities(zs, states)
                        self.assertTrue(np.all((0 <= p) & (p <= .75 + 1e-12)))
                        np.testing.assert_array_equal(rng.binomial(shots, p[:-1]), k)
                        mon = int(row["k_monitor"])
                        self.assertEqual(rng.binomial(9216, p[-1:])[0], mon)
                        z, psi = zs[-1], states[-1]
                        self.assertLess(abs(z-audit.frequency(row)), 2e-8)
                        if seed == SEEDS.start:
                            jobs.append((zs[:-1], states[:-1], shots, k))
                            jobs.append((zs[-1:], states[-1:], 9216, np.array([0 if mon else 9216])))
                    if seed == SEEDS.start:
                        self.replay_without_references(ident, jobs)

    def replay_without_references(self, ident, jobs):
        """Alter monitors while retaining only the measured probe counts."""
        mode, q, seed = ident

        def oracle(zs, states, shots, generator):
            target, psi, requested, counts = jobs.pop(0)
            self.assertEqual(shots, requested)
            np.testing.assert_allclose(zs, target, atol=2e-8, rtol=0)
            np.testing.assert_allclose(states, psi, atol=2e-7, rtol=0)
            return counts

        with ExitStack() as stack:
            for name in ("solve", "solve_info", "scalar", "reference", "root"):
                stack.enter_context(patch.object(kernel, name, side_effect=AssertionError))
            stack.enter_context(patch.object(kernel.qnm, "modes_cache", side_effect=AssertionError))
            stack.enter_context(patch.object(search, "binomial_flags", side_effect=AssertionError))
            stack.enter_context(patch.object(search, "bands", side_effect=AssertionError))
            history, _, _ = search.trajectory(mode, q, "fixed", seed, oracle=oracle, N=2**q-1)
        self.assertFalse(jobs)
        for actual, logged in zip(history[1:], self.steps[ident], strict=True):
            self.assertNotEqual(int(actual["k"]), int(logged["k_monitor"]))
            self.assertLess(abs(audit.frequency(actual)-audit.frequency(logged)), 2e-8)

    def test_two_error_targets_and_all_summaries(self):
        refs = {mode: kernel.qnm.modes_cache(s=-2, l=2, m=2, n=mode-220)(a=.68)[0]
                for mode in (220, 221, 222)}
        fits = {(int(r["mode"]), int(r["rows"])): complex(float(r["z_real"]), float(r["z_imag"]))
                for r in audit.records("classical.csv")}
        finite_roots = {}
        for mode, q in CELLS:
            d = 2**q
            z = polish(START[mode], N=d-1)
            self.assertLess(abs(z-fits[mode, d]), 2e-10)
            finite_roots[mode, q] = z

        runs = audit.records("unreduced_runs.csv")
        self.assertCountEqual([key(r) for r in runs], DESIGNS)
        groups = defaultdict(list)
        for row in runs:
            m, q, seed = key(row)
            path = self.steps[m, q, seed]
            z = audit.frequency(path[-1])
            ref, root = refs[m], finite_roots[m, q]
            rel = abs(z-ref)/abs(ref)
            ef = abs(z-root)/abs(root)
            nearest = min(refs, key=lambda mode: abs(refs[mode]-z))
            self.assertEqual((int(row["d"]), int(row["N"])), (2**q, 2**q-1))
            self.assertEqual(audit.frequency(row), z)
            self.assertEqual(int(row["shots"]), 1566720)
            self.assertAlmostEqual(float(row["rel_error"]), rel, delta=2e-10)
            self.assertAlmostEqual(float(row["vs_finite"]), ef, delta=2e-10)
            self.assertEqual(int(row["nearest"]), nearest)
            self.assertEqual(int(row["finite_hit"]), int(ef <= .01))
            self.assertEqual(int(row["hit"]), int(rel <= .01 and nearest == m))
            self.assertEqual(float(row["run_ms"]), float(path[-1]["run_ms"]))
            groups[m, q].append(row)

        reports = audit.records("unreduced.csv")
        self.assertCountEqual([(int(r["mode"]), int(r["q"])) for r in reports], CELLS)
        for row in reports:
            m, q = int(row["mode"]), int(row["q"])
            selected = groups[m, q]
            n = len(selected)
            self.assertEqual(n, 48)
            self.assertEqual((int(row["d"]), int(row["N"])), (2**q, 2**q-1))
            self.assertEqual(int(row["n"]), n)
            self.assertEqual(int(row["shots"]), 1566720)
            hits = sum(int(r["hit"]) for r in selected)
            self.assertEqual(int(row["hits"]), hits)
            self.assertEqual(int(row["finite_hits"]), sum(int(r["finite_hit"]) for r in selected))
            self.assertEqual(int(row["wrong"]), sum(int(r["nearest"]) != m for r in selected))
            lo, hi = audit.wilson(hits, n)
            self.assertAlmostEqual(float(row["lo"]), lo, delta=1e-12)
            self.assertAlmostEqual(float(row["hi"]), hi, delta=1e-12)
            bias = abs(finite_roots[m, q] - refs[m])/abs(refs[m])
            self.assertAlmostEqual(float(row["truncation_error"]), bias, delta=2e-10)
            for col in ("rel_error", "vs_finite", "run_ms"):
                label = "median_ms" if col == "run_ms" else "median_" + col
                self.assertAlmostEqual(float(row[label]), median(float(r[col]) for r in selected),
                                       delta=1e-12)


if __name__ == "__main__":
    unittest.main()
