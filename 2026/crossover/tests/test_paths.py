"""Audit budget scaling, independent count-driven replay and fixed Aer controls.

Each q=2 trajectory belongs to both reported policies and counts once toward
physical shot totals. Exact probabilities are reconstructed here only to check
the random draws. No scoring reference enters the replay.

By default, the seeded replay covers the first path of every unique design.
Set KERR_FULL_REPLAY=1 to regenerate every trajectory and every binomial draw.
"""

from collections import defaultdict
from contextlib import ExitStack
import csv
from functools import lru_cache
import gzip
import os
from itertools import product
from math import pi, sqrt
from statistics import median, NormalDist
import unittest
from unittest.mock import patch

import numpy as np
from scipy.linalg import solve_banded

from test_reduction import START, coefficients, kernel, normalize, section
import search

DATA = kernel.DATA
POLICIES = ("fixed", "per_probe")
SEEDS = range(1001, 1049)
SETTINGS = tuple(product(START, range(2, 7), POLICIES))
UNIQUE = tuple(k for k in SETTINGS if k[1] > 2 or k[2] == "fixed")
MONITOR = 9216
TM = 68.4 * 4.9254909476412675e-6


def records(table):
    path = DATA / table
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="", encoding="utf-8") as src:
        return list(csv.DictReader(src))


def cell(r):
    return int(r["mode"]), int(r["q"]), r["policy"]


def key(r):
    return *cell(r), int(r["seed"])


def frequency(r):
    return complex(float(r["u"]), -float(r["v"]))


def physical(z):
    return z.real/(2*pi*TM), -1000*TM/z.imag


def wilson(k, n):
    z = NormalDist().inv_cdf(.975)
    mid = (k + z*z/2)/(n+z*z)
    half = z*sqrt(k*(n-k)/n+z*z/4)/(n+z*z)
    return mid-half, mid+half


def budget(q, policy):
    d = 2**q
    shots = MONITOR if policy == "per_probe" else 147456 // (4*d)
    return shots, 10*(4*d*shots+MONITOR)


@lru_cache(maxsize=256)
def reduced(z, d):
    """Independent Schur complement using a pivoted banded tail solve."""
    a, b, c = coefficients(z)
    tail = np.vstack((np.r_[0, a[d:-1]], b[d:], np.r_[c[d+1:], 0]))
    rhs = np.zeros(len(b)-d, complex)
    rhs[0] = c[d]
    solution = solve_banded((1, 1), tail, rhs)
    A = np.diag(b[:d]) + np.diag(a[:d-1], 1) + np.diag(c[1:d], -1)
    A[-1, -1] -= a[d-1]*solution[0]
    return normalize(A)


@lru_cache(maxsize=10)
def initial(z, d):
    A = section(z)
    head = np.r_[1, np.linalg.solve(A[:3, 1:4], -A[:3, 0])]
    tail = np.linalg.solve(A[4:, 4:], -A[4:, :4] @ head)
    trial = np.r_[head, tail][:d]
    return trial / np.linalg.norm(trial)


def candidates(z, state, step, k, shots):
    """Independent QR directions, sampling locations and count-driven update."""
    d = len(state)
    frame = np.linalg.qr(state[:, None], mode="complete")[0][:, 1:]
    basis = np.column_stack((frame, 1j*frame))

    def derivative(dz):
        return ((reduced(z+dz, d) - reduced(z-dz, d)) @ state) / 4e-6

    J = np.column_stack((reduced(z, d) @ basis, derivative(2e-6), derivative(-2e-6j)))
    R = np.linalg.qr(np.vstack((J.real, J.imag)), mode="r")
    L = np.linalg.solve(R, np.eye(2*d))
    inv_h = np.maximum(1/(.033 * .94**step),
                       np.maximum(np.linalg.norm(L[:-2], axis=0)/.08,
                                  np.linalg.norm(L[-2:], axis=0)/.012))
    shifts = np.repeat((L / inv_h).T, 2, axis=0)
    shifts[1::2] *= -1
    # Compute the slope explicitly from the two cost estimates in each pair.
    costs = (4 * k / shots).reshape(2*d, 2)
    slope = (costs[:, 0] - costs[:, 1]) * inv_h / 2
    delta = -(.265 / (1 + .38 * step)) * np.linalg.solve(R, slope)
    cap_state = .095 / (1 + .25 * step)
    cap_freq = .014 / (1 + .29 * step)
    ratio = max(1., np.linalg.norm(delta[:-2])/cap_state, np.linalg.norm(delta[-2:])/cap_freq)
    shifts = np.vstack((shifts, delta/ratio))
    points = np.clip(np.array([z.real, -z.imag]) + shifts[:, -2:], [.25, .025], [.8, .65])
    states = state + shifts[:, :-2] @ basis.T
    states /= np.linalg.norm(states, axis=1, keepdims=True)
    states[-1] *= np.exp(-1j*np.angle(states[-1, 0]))
    return points[:, 0] - 1j*points[:, 1], states, ratio


def flag_probabilities(zs, states):
    """Evaluate the full dense Gram cost as an independent sampler check."""
    d = states.shape[1]
    result = np.empty(len(zs))
    for z in np.unique(zs):
        use = zs == z
        amplitudes = reduced(z, d) @ states[use].T
        result[use] = np.linalg.norm(amplitudes, axis=0)**2 / 4
    return result


def decoded(row):
    return np.array([int(n) for n in row["k_probes"].split()], dtype=np.int64)


class PathTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.paths = defaultdict(list)
        cls.counts = defaultdict(list)
        for r in records("paths.csv"):
            cls.paths[key(r)].append(r)
        for r in records("counts.csv.gz"):
            cls.counts[key(r)].append(r)

    def test_histograms_and_unique_budgets(self):
        expected = {(*setting, seed) for setting in UNIQUE for seed in SEEDS}
        self.assertEqual(len(expected), 864)
        self.assertEqual(set(self.paths), expected)
        self.assertEqual(set(self.counts), expected)
        total = 0
        calls = 0
        for ident in expected:
            mode, q, policy, seed = ident
            d = 2**q
            shots, cap = budget(q, policy)
            with self.subTest(run=ident):
                path = self.paths[ident]
                batches = self.counts[ident]
                self.assertEqual(len(path), 11)
                self.assertEqual(len(batches), 10)
                self.assertEqual(frequency(path[0]), START[mode])
                self.assertEqual(path[0]["k"], "")
                self.assertEqual(int(path[0]["step"]), 0)
                self.assertEqual(int(path[0]["shots"]), 0)
                spent = 0
                for i, (row, point) in enumerate(zip(batches, path[1:], strict=True), 1):
                    self.assertEqual(int(row["step"]), i)
                    self.assertEqual(int(point["step"]), i)
                    self.assertEqual(int(row["d"]), d)
                    self.assertEqual(int(point["d"]), d)
                    self.assertEqual(int(row["per_probe"]), shots)
                    self.assertEqual(int(row["monitor_shots"]), MONITOR)
                    k = decoded(row)
                    self.assertEqual(len(k), 4*d)
                    self.assertTrue(np.all((0 <= k) & (k <= shots)))
                    self.assertEqual(int(row["k_monitor"]), int(point["k"]))
                    self.assertTrue(0 <= int(point["k"]) <= MONITOR)
                    spent += len(k)*shots + MONITOR
                    calls += len(k)+1
                    self.assertEqual(int(point["shots"]), spent)
                    z = frequency(point)
                    self.assertTrue(.25 <= z.real <= .8 and .025 <= -z.imag <= .65)
                self.assertEqual(spent, cap)
                total += spent
        self.assertEqual(total, sum(budget(q, p)[1]*48 for m, q, p in UNIQUE))
        self.assertEqual(calls, sum((4*2**q + 1)*10*48 for m, q, p in UNIQUE))

    def test_independent_paths_and_guarded_replay(self):
        active = set()
        seeds = SEEDS if os.environ.get("KERR_FULL_REPLAY") == "1" else [SEEDS.start]
        for (mode, q, policy), seed in product(UNIQUE, seeds):
            ident = (mode, q, policy, seed)
            with self.subTest(run=ident):
                steps = self.counts[ident]
                trajectory = self.paths[ident]
                z = START[mode]
                psi = initial(z, 2**q)
                shots = budget(q, policy)[0]
                rng = np.random.default_rng([720260, mode, q, POLICIES.index(policy), seed])
                jobs = []
                for i, row in enumerate(steps):
                    k = decoded(row)
                    zs, states, ratio = candidates(z, psi, i, k, shots)
                    # Recover the pre-normalization tangent length from the
                    # state overlap, which is invariant under the phase reset.
                    length = sqrt(max(0., abs(np.vdot(psi, states[-1]))**-2 - 1))
                    relative = max(length*(1+.25*i)/.095, abs(zs[-1]-z)*(1+.29*i)/.014)
                    active.add(ratio > 1)
                    self.assertLessEqual(relative, 1+1e-10)
                    if ratio > 1:
                        self.assertAlmostEqual(relative, 1., delta=1e-9)
                    np.testing.assert_allclose(np.linalg.norm(states, axis=1), 1., atol=1e-12)
                    p = flag_probabilities(zs, states)
                    self.assertTrue(np.all((0 <= p) & (p <= .75 + 1e-12)))
                    np.testing.assert_array_equal(rng.binomial(shots, p[:-1]), k)
                    self.assertEqual(rng.binomial(MONITOR, p[-1:])[0], int(row["k_monitor"]))
                    jobs.append((zs[:-1], states[:-1], shots, k))
                    # Change every monitor. It must not affect any later probe.
                    altered = 0 if int(row["k_monitor"]) else MONITOR
                    jobs.append((zs[-1:], states[-1:], MONITOR, np.array([altered])))
                    z, psi = zs[-1], states[-1]
                    self.assertLess(abs(z - frequency(trajectory[i + 1])), 2e-8)

                # Exercise production code under guards once per design.
                if seed != SEEDS.start:
                    continue

                def oracle(actual_z, actual_state, n, generator):
                    expected_z, expected_state, expected_n, counts = jobs.pop(0)
                    self.assertEqual(n, expected_n)
                    np.testing.assert_allclose(actual_z, expected_z, rtol=0, atol=2e-8)
                    np.testing.assert_allclose(actual_state, expected_state, rtol=0, atol=2e-7)
                    return counts

                with ExitStack() as stack:
                    for name in ("solve", "solve_info", "scalar", "reference", "root"):
                        stack.enter_context(patch.object(kernel, name, side_effect=AssertionError))
                    stack.enter_context(patch.object(kernel.qnm, "modes_cache", side_effect=AssertionError))
                    stack.enter_context(patch.object(search, "bands", side_effect=AssertionError))
                    stack.enter_context(patch.object(search, "binomial_flags", side_effect=AssertionError))
                    replay, raw, _ = search.trajectory(*ident, oracle=oracle)
                self.assertFalse(jobs)
                self.assertEqual(len(raw), 10)
                for actual, logged in zip(replay[1:], trajectory[1:], strict=True):
                    self.assertNotEqual(int(actual["k"]), int(logged["k"]))
                    self.assertLess(abs(frequency(actual)-frequency(logged)), 2e-8)

        self.assertEqual(active, {True, False})

    def test_scoring_and_report_groups(self):
        refs = {int(r["mode"]): complex(float(r["z_real"]), float(r["z_imag"]))
                for r in records("roots.csv")}
        self.assertEqual(set(refs), {220, 221, 222})
        for mode, value in refs.items():
            ref = kernel.qnm.modes_cache(s=-2, l=2, m=2, n=mode-220)(a=.68)[0]
            self.assertLess(abs(value-ref), 1e-11)
        endpoints = records("endpoints.csv")
        self.assertCountEqual([key(r) for r in endpoints], self.paths)
        groups = defaultdict(list)
        for final in endpoints:
            mode, q, policy, seed = key(final)
            path = self.paths[key(final)]
            groups[cell(final)].append(final)
            ref = refs[mode]
            fr, tr = physical(ref)
            hits = []
            for point in path:
                z = frequency(point)
                nearest = min(refs, key=lambda n: abs(refs[n]-z))
                error = abs(z-ref)/abs(ref)
                hits.append(nearest == mode and error <= .01)
            self.assertEqual(frequency(final), z)
            self.assertEqual(int(final["d"]), 2**q)
            self.assertEqual(int(final["shots"]), int(path[-1]["shots"]))
            self.assertEqual(int(final["nearest"]), nearest)
            self.assertEqual(int(final["wrong"]), int(nearest != mode))
            self.assertEqual(int(final["success"]), int(hits[-1]))
            self.assertEqual(int(final["ever"]), int(any(hits)))
            self.assertEqual(int(final["lost"]), int(any(hits) and not hits[-1]))
            f, t = physical(z)
            for name, value in (("f_hz", f), ("tau_ms", t), ("rel_error", error),
                                ("f_error", abs(f-fr)), ("tau_error", abs(t-tr))):
                self.assertAlmostEqual(float(final[name]), value, delta=1e-10)

        summary = records("search.csv")
        self.assertCountEqual([cell(r) for r in summary], SETTINGS)
        for r in summary:
            m, q, policy = cell(r)
            with self.subTest(condition=cell(r)):
                rows = groups[m, q, "fixed" if q == 2 else policy]
                self.assertCountEqual([int(row["seed"]) for row in rows], SEEDS)
                n = len(rows)
                hits = sum(int(row["success"]) for row in rows)
                self.assertEqual(int(r["n"]), n)
                self.assertEqual(int(r["hits"]), hits)
                self.assertEqual(int(r["d"]), 2**q)
                self.assertEqual(int(r["shared_q2"]), int(q == 2))
                self.assertEqual(int(r["calls"]), 10*(4*2**q+1))
                self.assertEqual((int(r["per_probe"]), int(r["shots"])), budget(q, policy))
                lo, hi = wilson(hits, n)
                self.assertAlmostEqual(float(r["lo"]), lo, delta=1e-12)
                self.assertAlmostEqual(float(r["hi"]), hi, delta=1e-12)
                for col in ("ever", "wrong", "lost"):
                    self.assertEqual(int(r[col]), sum(int(row[col]) for row in rows))
                self.assertEqual(int(r["ever"])-int(r["lost"]), hits)
                for col in ("rel_error", "f_error", "tau_error"):
                    value = median(float(row[col]) for row in rows)
                    self.assertAlmostEqual(float(r["median_"+col]), value, delta=1e-11)
                # Repetition count assumes a perfect verifier. Check the
                # minimal integer via the failure probability, without logs.
                if hits:
                    trials = int(r["repeats99"])
                    failure = 1 - hits/n
                    self.assertLessEqual(failure**trials, .01)
                    self.assertGreater(failure**(trials-1), .01)
                else:
                    self.assertEqual(r["repeats99"], "")
                    self.assertEqual(r["oracle99_ns_per_shot"], "")

    def test_seeded_anchor_jobs(self):
        # The equal-amplitude Aer controls are separate from every optimizer
        # draw. Recompute all predictions and rerun the q=2 jobs for each flag.
        from qiskit_aer import AerSimulator
        from sample_anchors import trial
        backend = AerSimulator(method="statevector", max_parallel_threads=1)
        got = set()
        for row in records("anchors.csv"):
            kind, mode, q = row["encoding"], int(row["mode"]), int(row["q"])
            self.assertNotIn((kind, mode, q), got)
            got.add((kind, mode, q))
            d = 2**q
            S = int(row["shots"])
            self.assertEqual(S, 65536)
            seed = 630600 + 100*(mode-220) + 10*q + int(kind == "sparse")
            self.assertEqual(int(row["seed"]), seed)
            target = reduced(START[mode], d) @ (np.ones(d) / sqrt(d))
            p = np.vdot(target, target).real/4
            self.assertAlmostEqual(float(row["p_exact"]), p, delta=1e-12)
            if q == 2:
                qc, _ = trial(kernel.matrix(START[mode], d), kind)
                result = backend.run(qc, seed_simulator=seed, shots=S).result()
                hist = result.get_counts()
                for j in range(2**qc.num_clbits):
                    label = format(j, f"0{qc.num_clbits}b")
                    self.assertEqual(hist.get(label, 0), int(row["c"+label]))
        self.assertEqual(got, set(product(("dense", "sparse"), START, range(2, 7))))


if __name__ == "__main__":
    unittest.main()
