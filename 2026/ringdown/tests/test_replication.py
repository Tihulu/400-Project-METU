"""Fresh-campaign audit. This module never imports the experimental solver.

The replay uses a separate state chart, a direct triangular solve for the
inverse metric, the angular series in check_records.py and measured counts.
"""

import csv
from collections import defaultdict
from functools import lru_cache
import gzip
from itertools import groupby, product
from math import hypot
import unittest

import numpy as np

import test_results as discovery
from test_counts import estimate, PARAMETERS
from check_records import radial

ARCHIVE = discovery.ROOT / "replication"
ARMS = ("ancilla", "pauli", "identity", "flip", "vote")
SEEDS = range(301, 349)
MODES = (220, 221)
SHOTS = 9216
BUDGET = 170 * SHOTS


def records(table):
    with (ARCHIVE / f"{table}.csv").open(newline="", encoding="utf-8") as src:
        return list(csv.DictReader(src))


def cell(row):
    return row["arm"], int(row["mode"])


def key(row):
    return *cell(row), int(row["seed"])


def searches():
    for arm in ARMS:
        with gzip.open(ARCHIVE / f"counts-{arm}.csv.gz", "rt",
                       newline="", encoding="utf-8") as src:
            for ident, rows in groupby(csv.DictReader(src), key):
                if ident[0] != arm:
                    raise ValueError(f"{ident} in wrong arm archive")
                yield ident, list(rows)


def pars(row):
    return np.array([float(row[col]) for col in PARAMETERS])


@lru_cache(maxsize=256)
def kernel(z):
    return np.array(radial(z, .68))


def start(mode):
    z = .5 - (.08j if mode == 220 else .24j)
    T = kernel(z)
    # The first three equations determine the trial state at the prescribed z.
    psi = np.r_[1, np.linalg.solve(T[:3, 1:], -T[:3, 0])]
    return np.array([z.real, -z.imag]), psi / np.linalg.norm(psi)


def encode_batch(uv, states):
    """Both the input states and the output angle arrays are row-major."""
    a, b, c, d = abs(states).T
    angles = np.column_stack((np.arctan2(np.hypot(c, d), np.hypot(a, b)),
                              np.arctan2(b, a), np.arctan2(d, c),
                              np.angle(states[:, 1:] / states[:, :1])))
    return np.column_stack((uv, angles))


def replay_step(arm, iteration, uv, psi, samples):
    """Predict 16 probes and the next state without the production optimizer."""
    Q = np.linalg.qr(psi[:, None], mode="complete")[0][:, 1:]
    basis = np.column_stack((Q, 1j * Q))
    L = np.eye(8)
    if arm != "identity":
        z = complex(*uv).conjugate()
        def derivative(dz):
            return ((kernel(z + dz) - kernel(z - dz)) @ psi) / 4e-6
        J = np.column_stack((kernel(z) @ basis, derivative(2e-6), derivative(-2e-6j)))
        R = np.linalg.qr(np.vstack((J.real, J.imag)), mode="r")
        # No truncation needed if all singular values exceed the pinv cutoff.
        if np.linalg.cond(R) >= 1e8:
            raise ArithmeticError("Replay requires the truncated inverse")
        L = np.linalg.solve(R, L)
    h = np.full(8, .033 * .94**iteration)
    for block, cap in ((L[:6], .08), (L[6:], .012)):
        h = np.minimum(h, cap / np.maximum(np.linalg.norm(block, axis=0), 1e-12))
    probes = np.stack(((L * h).T, -(L * h).T), axis=1).reshape(16, 8)
    slope = (samples[0::2] - samples[1::2]) / (2 * h)
    d = -(.265 / (1 + .38 * iteration)) * (L @ slope)
    ratio = max(1., np.linalg.norm(d[:6]) * (1 + .25 * iteration) / .095,
                np.linalg.norm(d[6:]) * (1 + .29 * iteration) / .014)
    shifts = np.vstack((probes, d / ratio))
    trial = np.clip(uv + shifts[:, 6:], [.25, .025], [.8, .65])
    states = psi + shifts[:, :6] @ basis.T
    states /= np.linalg.norm(states, axis=1, keepdims=True)
    # Fix global phase before constructing the next orthogonal complement.
    updated = states[-1] * np.exp(-1j * np.angle(states[-1, 0]))
    return trial[-1], updated, encode_batch(trial, states)


def measured(row):
    """Recover the cost without consulting the logged estimate."""
    if row["arm"] == "vote":
        hist = [int(row[f"v{i:03b}"]) for i in range(8)]
        if min(hist) < 0 or sum(hist) != SHOTS:
            raise ValueError("Invalid three-bit histogram")
        k = sum(hist[i] for i in (0, 1, 2, 4))
        if k != int(row["k"]) or SHOTS - k != int(row["one"]):
            raise ValueError("Majority vote mismatch")
        return 4 * k / SHOTS
    return estimate(dict(row, method=row["arm"]))


def noise(arm):
    return .01 if arm in ("vote", "flip") else 0.


class ReplicationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.traces = defaultdict(list)
        cls.groups = defaultdict(list)
        for row in records("history"):
            cls.traces[key(row)].append(row)
        for row in records("runs"):
            cls.groups[cell(row)].append(row)

    close = discovery.ArchiveTests.close

    def test_histograms_decisions_and_disjoint_streams(self):
        old = set()
        with gzip.open(discovery.EXP / "counts.csv.gz", "rt", newline="") as src:
            for row in csv.DictReader(src):
                old.add(int(row["job_seed"]))
        self.assertEqual(len(old), 8160)
        unseen = set(product(ARMS, MODES, SEEDS))
        streams = set()
        total = 0
        vote_disagreements = 0
        for ident, rows in searches():
            arm, mode, seed = ident
            with self.subTest(run=ident):
                unseen.remove(ident)
                self.assertEqual(len(rows), 170)
                trace = self.traces[ident]
                uv, psi = start(mode)
                self.assertLess(np.max(abs(encode_batch(uv[None], psi[None])[0]
                                           - pars(trace[0]))), 1e-12)
                for i in range(10):
                    batch = rows[17*i:17*(i + 1)]
                    run_index = (seed - 301)*10 + (mode - 220)*5 + ARMS.index(arm)
                    costs = []
                    for j, r in enumerate(batch):
                        self.assertEqual(int(r["step"]), i + 1)
                        self.assertEqual(int(r["query"]), 17*i + j + 1)
                        self.assertEqual(int(r["eval_shots"]), SHOTS)
                        self.assertEqual(float(r["noise"]), noise(arm))
                        monitor = j == 16
                        self.assertEqual(r["role"], "monitor" if monitor else "probe")
                        self.assertEqual(int(r["job_index"]), 0 if monitor else j)
                        stream = int(r["job_seed"])
                        block = 20*run_index + 2*i + int(monitor)
                        self.assertEqual(stream, 2_060_000_000 + 256*block)
                        if j in (0, 16):
                            self.assertEqual(stream % 256, 0)
                            self.assertNotIn(stream, streams)
                            streams.add(stream)
                        else:
                            self.assertEqual(stream, int(batch[0]["job_seed"]))
                        total += SHOTS
                        cost = measured(r)
                        if arm == "vote":
                            vote_disagreements += SHOTS - int(r["v000"]) - int(r["v111"])
                        self.close(r["cost"], cost, 2e-11)
                        costs.append(cost)
                    uv, psi, expected = replay_step(arm, i, uv, psi, np.array(costs[:16]))
                    error = np.max(abs(expected - np.array([pars(r) for r in batch])))
                    self.assertLess(error, 2e-7, f"Probe or update mismatch at step {i+1}")
                    checkpoint = trace[i + 1]
                    self.close(checkpoint["cost"], costs[-1], 2e-11)
                    self.assertEqual(checkpoint["k"], batch[-1]["k"])
                    self.assertLess(np.max(abs(pars(checkpoint) - pars(batch[-1]))), 1e-12)
        self.assertFalse(unseen)
        self.assertEqual(total, 752_025_600)
        # Disagreement is independent of the prepared ideal bit. This is a
        # six-standard-deviation check of the simulated readout channel.
        disagreement = 3*.01*.99
        n = 96 * BUDGET
        self.assertLess(abs(vote_disagreements - n * disagreement),
                        6 * (n * disagreement * (1 - disagreement))**.5)
        self.assertEqual(len(streams), 9600)
        self.assertGreater(min(streams), max(old) + 255)
        self.assertLess(max(streams) + 255, 2**31)
        self.assertEqual(streams, set(range(2_060_000_000, 2_060_000_000 + 256*9600, 256)))

    def test_scoring_and_all_endpoints(self):
        refs = discovery.references()
        starts = {int(r["mode"]): r for r in discovery.records("baseline_history")
                  if int(r["step"]) == 0}
        self.assertEqual(set(self.traces), set(product(ARMS, MODES, SEEDS)))
        self.assertEqual(set(self.groups), set(product(ARMS, MODES)))
        circuits = 0
        for (arm, mode), runs in self.groups.items():
            ref = refs[mode]
            fr, gr, tr = discovery.physical(ref)
            self.assertCountEqual([int(row["seed"]) for row in runs], SEEDS)
            for run in runs:
                with self.subTest(run=key(run)):
                    trace = self.traces[key(run)]
                    self.assertLess(np.max(abs(pars(trace[0]) - pars(starts[mode]))), 1e-12)
                    self.assertEqual(len(trace), 11)
                    self.assertEqual(trace[0]["cost"], "")
                    self.assertEqual(trace[0]["k"], "")
                    for i, row in enumerate(trace):
                        self.assertEqual(int(row["step"]), i)
                        self.assertEqual(int(row["shots"]), 17 * i * SHOTS)
                        self.assertEqual(int(row["budget"]), BUDGET)
                        self.assertEqual(float(row["noise"]), noise(arm))
                        z = discovery.frequency(row)
                        self.assertGreater(z.real, 0)
                        self.assertLess(z.imag, 0)
                        nearest = min(refs, key=lambda mode: abs(refs[mode] - z))
                        self.assertEqual(int(row["nearest"]), nearest)
                        self.assertEqual(int(row["wrong"]), int(nearest != mode))
                        self.assertEqual(int(row["success"]),
                                         int(nearest == mode and abs(z - ref) <= .01*abs(ref)))
                        f, g, t = discovery.physical(z)
                        expected = dict(f=f, gamma=g, tau=t, f_error=abs(f-fr),
                                        gamma_error=abs(g-gr), tau_error=abs(t-tr),
                                        abs_error=abs(z-ref), rel_error=abs(z-ref)/abs(ref))
                        for name, value in expected.items():
                            self.close(row[name], value)
                    for name in (*PARAMETERS, *expected, "wrong", "nearest", "success",
                                 "seconds", "noise", "shots", "step", "budget"):
                        self.close(run[name], trace[-1][name])
                    self.assertGreater(float(run["seconds"]), 0)
                    self.assertEqual(int(run["queries"]), 170)
                    self.assertEqual(int(run["circuits"]), 1530 if arm == "pauli" else 170)
                    circuits += int(run["circuits"])
                    self.close(run["final_cost"], trace[-1]["cost"])
                    self.assertEqual(run["final_k"], trace[-1]["k"])
                    self.assertEqual(int(run["final_shots"]), SHOTS)
        self.assertEqual(circuits, 212_160)

    def test_retention_and_summary_statistics(self):
        summaries = records("summary")
        discovery.ArchiveTests.check_summary(self, summaries, self.groups, cell)
        for row in summaries:
            arm, mode = cell(row)
            self.assertEqual(float(row["noise"]), noise(arm))
            self.assertEqual(int(row["budget"]), BUDGET)
            totals = defaultdict(int)
            for run in self.groups[arm, mode]:
                seed = int(run["seed"])
                trace = self.traces[arm, mode, seed]
                first, final = trace[0], trace[-1]
                hit = any(int(q["success"]) for q in trace)
                zero = final["k"] == "0"
                failed = int(final["success"]) == 0
                improved = float(final["rel_error"]) < float(first["rel_error"])
                events = dict(improved=improved, ever=hit, lost=hit and failed,
                              zero=zero, zero_failed=zero and failed)
                for name, occurred in events.items():
                    totals[name] += occurred
                    if arm == "pauli" and name.startswith("zero"):
                        self.assertEqual(run[name], "")
                    else:
                        self.assertEqual(int(run[name]), int(occurred))
            self.assertEqual(totals["ever"] - totals["lost"], int(row["wins"]))
            for name, value in totals.items():
                if arm == "pauli" and name.startswith("zero"):
                    self.assertEqual(row[name], "")
                else:
                    self.assertEqual(int(row[name]), value)

    def test_checkpoint_statistics(self):
        def step(r):
            return *cell(r), int(r["step"])

        checkpoints = defaultdict(list)
        for path in self.traces.values():
            for row in path:
                checkpoints[step(row)].append(row)
        discovery.ArchiveTests.check_summary(self, records("convergence"), checkpoints, step)

    def test_newcombe_contrasts(self):
        # Independent arms have disjoint random streams. Do not pool discovery
        # seeds, pair the binomial counts, or treat checkpoints as replicates.
        requested = (("ancilla", "pauli"), ("ancilla", "identity"),
                     ("ancilla", "flip"), ("vote", "flip"), ("ancilla", "vote"))
        unseen = {(mode, a, b) for mode in MODES for a, b in requested}
        for row in records("contrasts"):
            mode, a, b = int(row["mode"]), row["a"], row["b"]
            unseen.remove((mode, a, b))
            def rates(arm):
                hits = sum(int(r["success"]) for r in self.groups[arm, mode])
                return hits / 48, *discovery.wilson(hits, 48)
            p, left_p, right_p = rates(a)
            q, left_q, right_q = rates(b)
            self.close(row["delta"], p - q, 1e-12)
            self.close(row["low"], p - q - hypot(p - left_p, right_q - q), 1e-12)
            self.close(row["high"], p - q + hypot(right_p - p, q - left_q), 1e-12)
        self.assertFalse(unseen)


if __name__ == "__main__":
    unittest.main()
