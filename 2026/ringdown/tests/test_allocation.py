"""Audit the fixed-budget encoding × allocation campaign.

The independent replay reconstructs the QR geometry from the recurrence,
derives each next allocation from prior probe histograms and propagates the
trial state using the measured differences. The reference roots are used in
a separate scoring check. The live checks exercise a small set of Aer jobs.
"""

from collections import defaultdict
from contextlib import ExitStack
import csv
from functools import lru_cache
import hashlib
from itertools import groupby, product
import lzma
from math import hypot, sqrt
import os
from statistics import median
import struct
import unittest
from unittest.mock import patch

import numpy as np
from qiskit import transpile

import test_results as discovery
from test_counts import PARAMETERS
from test_gate_search import disagreement
from test_replication import BUDGET, MODES, SHOTS, encode_batch, kernel, pars, replay_step, start
from test_replay import counts_only
import gate_search
import compact
import adaptive_search

ARCHIVE = discovery.ROOT / "allocation"
ENCODINGS = ("dense", "compact")
POLICIES = ("uniform", "adaptive")
DEP = (0., .001)
FLIP = .01
SEEDS = range(701, 721)
CELLS = tuple(product(ENCODINGS, POLICIES, MODES, DEP, (FLIP,)))
FLOOR = 2304
PER_SIGN = 73728


def records(table):
    with (ARCHIVE / f"{table}.csv").open(newline="", encoding="utf-8") as src:
        return list(csv.DictReader(src))


def cell(row):
    return (row["encoding"], row["allocation"], int(row["mode"]),
            float(row["dep"]), float(row["flip"]))


def key(row):
    return *cell(row), int(row["seed"])


def digest(coordinates):
    sha = hashlib.sha256()
    for x in coordinates:
        sha.update(struct.pack("<8d", *x))
    return sha.hexdigest()


def searches(with_coordinates=False):
    """The large coordinate stream is optional. Its row order matches counts."""
    with ExitStack() as stack:
        def read(file):
            src = stack.enter_context(lzma.open(file, "rt", newline="", encoding="utf-8"))
            return csv.DictReader(src)

        rows = read(ARCHIVE / "counts.csv.xz")
        if with_coordinates:
            coords = read(ARCHIVE / "coordinates.csv.xz")
            if tuple(coords.fieldnames) != PARAMETERS:
                raise ValueError("Unexpected coordinate ordering")
            rows = (dict(row, **point) for row, point in zip(rows, coords, strict=True))
        for ident, group in groupby(rows, key):
            yield ident, list(group)


@lru_cache(maxsize=1)
def examples():
    return {ident: rows for ident, rows in searches() if ident[-1] == SEEDS.start}


def decoded(row):
    """No use of the stored decoded count or estimated cost."""
    hist = [int(row[f"v{i:03b}"]) for i in range(8)]
    if min(hist) < 0 or sum(hist) != int(row["eval_shots"]):
        raise ValueError(f"Bad histogram at {key(row)}, query {row['query']}")
    return sum(hist[i] for i in (0, 1, 2, 4))


def direction_scale(i, uv, psi):
    """Scaled norm of the update map before clipping and common gain."""
    ortho = np.linalg.qr(psi[:, None], mode="complete")[0][:, 1:]
    basis = np.column_stack((ortho, 1j * ortho))
    z = complex(*uv).conjugate()

    def derivative(dz):
        return ((kernel(z+dz) - kernel(z-dz)) @ psi) / 4e-6

    J = np.column_stack((kernel(z) @ basis, derivative(2e-6), derivative(-2e-6j)))
    R = np.linalg.qr(np.vstack((J.real, J.imag)), mode="r")
    L = np.linalg.solve(R, np.eye(8))
    angular = np.linalg.norm(L[:6], axis=0)
    spectral = np.linalg.norm(L[6:], axis=0)
    inv_h = np.maximum(1/(.033 * .94**i), np.maximum(angular/.08, spectral/.012))
    return inv_h * np.hypot(angular * (1 + .25*i)/.095, spectral * (1 + .29*i)/.014)


def expected_shots(policy, i, uv, psi, previous):
    if i == 0 or policy == "uniform":
        return [SHOTS] * 8
    # Each row of previous holds the two zero counts and one shared shot total.
    p = [(np.array([a, b]) + .5)/(n + 1) for a, b, n in previous]
    sigma = [sqrt(sum(pair * (1 - pair))) for pair in p]
    weights = direction_scale(i, uv, psi) * sigma
    quota = (PER_SIGN - 8*FLOOR) * weights / sum(weights)
    shots = [FLOOR + int(x) for x in quota]
    rank = sorted(range(8), key=lambda j: -(quota[j] % 1))
    for j in rank[:PER_SIGN - sum(shots)]:
        shots[j] += 1
    return shots


class AllocationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.traces = defaultdict(list)
        cls.groups = defaultdict(list)
        cls.finals = {}
        for row in records("history"):
            cls.traces[key(row)].append(row)
        for row in records("runs"):
            cls.groups[cell(row)].append(row)
            cls.finals[key(row)] = row

    close = discovery.ArchiveTests.close

    def test_scoring_and_retention(self):
        refs = discovery.references()
        starts = {int(r["mode"]): r for r in discovery.records("baseline_history")
                  if int(r["step"]) == 0}
        self.assertEqual(set(self.traces), {(*c, s) for c in CELLS for s in SEEDS})
        self.assertEqual(set(self.groups), set(CELLS))
        for condition, runs in self.groups.items():
            mode = condition[2]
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
                    hits = []
                    for i, row in enumerate(trace):
                        self.assertEqual(int(row["step"]), i)
                        self.assertEqual(int(row["shots"]), 156672 * i)
                        self.assertEqual(int(row["budget"]), BUDGET)
                        z = discovery.frequency(row)
                        self.assertGreater(z.real, 0)
                        self.assertLess(z.imag, 0)
                        nearest = min(refs, key=lambda n: abs(refs[n] - z))
                        self.assertEqual(int(row["nearest"]), nearest)
                        self.assertEqual(int(row["wrong"]), int(nearest != mode))
                        hit = nearest == mode and abs(z - ref) <= .01*abs(ref)
                        self.assertEqual(int(row["success"]), int(hit))
                        hits.append(hit)
                        f, g, t = discovery.physical(z)
                        expected = dict(f=f, gamma=g, tau=t, f_error=abs(f-fr),
                                        gamma_error=abs(g-gr), tau_error=abs(t-tr),
                                        abs_error=abs(z-ref), rel_error=abs(z-ref)/abs(ref))
                        for name, value in expected.items():
                            self.close(row[name], value)
                    for name in (*PARAMETERS, *expected, "wrong", "nearest", "success",
                                 "seconds", "shots", "step", "budget"):
                        self.close(run[name], trace[-1][name])
                    self.assertGreater(float(run["seconds"]), 0)
                    self.assertEqual(int(run["queries"]), 170)
                    self.assertEqual(int(run["circuits"]), 170)
                    self.close(run["final_cost"], trace[-1]["cost"])
                    self.assertEqual(run["final_k"], trace[-1]["k"])
                    self.assertEqual(int(run["final_shots"]), SHOTS)
                    zero = int(trace[-1]["k"]) == 0
                    improved = float(trace[-1]["rel_error"]) < float(trace[0]["rel_error"])
                    events = dict(improved=improved, ever=any(hits), lost=any(hits) and not hits[-1],
                                  zero=zero, zero_failed=zero and not hits[-1])
                    for name, occurred in events.items():
                        self.assertEqual(int(run[name]), int(occurred))

    def test_histograms_allocations_and_replay(self):
        # The public archive uses chronological query order. Each equal-size
        # Aer sub-batch has its own seed and its own contiguous index sequence.
        indices = {(e, a, m, d, FLIP, s): i for i, (s, m, d, e, a)
                   in enumerate(product(SEEDS, MODES, DEP, ENCODINGS, POLICIES))}
        orders = records("schedule")
        schedule = {(key(r), int(r["step"]), int(r["direction"])): int(r["shots"])
                    for r in orders}
        self.assertEqual(len(orders), 25600)
        self.assertEqual(len(schedule), len(orders))
        # Opt into byte-exact regeneration only on a matching numerical stack.
        # With the supplied coordinates the archived bytes are always checked.
        rebuild = os.environ.get("RINGDOWN_REBUILD_COORDS") == "1"
        supplied = (ARCHIVE / "coordinates.csv.xz").is_file() and not rebuild
        spent = 0
        streams = set()
        mixed = defaultdict(int)
        for ident, rows in searches(supplied):
            encoding, policy, mode, d, f, seed = ident
            run_index = indices.pop(ident)
            with self.subTest(run=ident):
                self.assertEqual(len(rows), 170)
                for field in ("depth", "cx", "probe_shots"):
                    if field == "probe_shots":
                        values = [int(r["eval_shots"]) for r in rows if r["role"] == "probe"]
                    else:
                        values = [int(r[field]) for r in rows]
                    self.assertGreater(min(values), 0)
                    self.assertEqual(int(self.finals[ident][field + "_min"]), min(values))
                    self.assertEqual(int(self.finals[ident][field + "_max"]), max(values))
                trace = self.traces[ident]
                uv, psi = start(mode)
                self.assertLess(np.max(abs(encode_batch(uv[None], psi[None])[0]
                                           - pars(trace[0]))), 1e-12)
                previous = None
                run_shots = 0
                spectral = 0
                all_params = []
                first_job = len(streams)
                for i in range(10):
                    batch = rows[17*i:17*(i + 1)]
                    plan = expected_shots(policy, i, uv, psi, previous)
                    self.assertEqual(sum(plan), PER_SIGN)
                    self.assertGreaterEqual(min(plan), FLOOR)
                    for direction, n in enumerate(plan, 1):
                        self.assertEqual(schedule.pop((ident, i + 1, direction)), n)
                    spectral += 2 * sum(plan[-2:])
                    sizes = sorted(set(plan))
                    jobs = defaultdict(int)
                    ks = []
                    costs = []
                    for j, r in enumerate(batch):
                        self.assertEqual(int(r["step"]), i + 1)
                        self.assertEqual(int(r["query"]), 17*i + j + 1)
                        monitor = j == 16
                        self.assertEqual(r["role"], "monitor" if monitor else "probe")
                        n = SHOTS if monitor else plan[j//2]
                        self.assertEqual(int(r["eval_shots"]), n)
                        index = 9 if monitor else sizes.index(n)
                        stream = int(r["job_seed"])
                        block = 100*run_index + 10*i + index
                        self.assertEqual(stream, 2_110_000_000 + 256*block)
                        self.assertEqual(int(r["job_index"]), jobs[index])
                        if jobs[index] == 0:
                            self.assertNotIn(stream, streams)
                            streams.add(stream)
                        jobs[index] += 1
                        k = decoded(r)
                        ks.append(k)
                        self.assertEqual(int(r["k"]), k)
                        self.assertEqual(int(r["one"]), n-k)
                        mixed[d] += n - int(r["v000"]) - int(r["v111"])
                        costs.append(4*k/n)
                        self.close(r["cost"], costs[-1], 1e-14)
                        run_shots += n
                    self.assertEqual(run_shots, (i + 1) * 156672)
                    self.assertEqual(len(jobs), len(sizes) + 1)
                    # Only the previous probe pairs enter next step's policy.
                    previous = [(ks[2*j], ks[2*j + 1], n) for j, n in enumerate(plan)]
                    uv, psi, predicted = replay_step(encoding, i, uv, psi, np.array(costs[:16]))
                    checkpoint = trace[i + 1]
                    self.assertEqual(int(checkpoint["k"]), ks[-1])
                    self.close(checkpoint["cost"], costs[-1], 1e-14)
                    self.assertLess(np.max(abs(predicted[-1] - pars(checkpoint))), 2e-7)
                    if supplied:
                        coordinates = np.array([pars(row) for row in batch])
                    else:
                        probes, _ = adaptive_search.paired(pars(trace[i]), i)
                        coordinates = np.vstack((probes, pars(checkpoint)))
                    self.assertLess(np.max(abs(predicted - coordinates)), 2e-7)
                    all_params.extend(coordinates)
                self.assertEqual(run_shots, BUDGET)
                spent += run_shots
                final = self.finals[ident]
                self.assertEqual(len(streams) - first_job, int(final["jobs"]))
                self.close(final["spectral_share"], spectral / (BUDGET - 10*SHOTS), 1e-14)
                self.assertRegex(final["params_sha256"], r"^[0-9a-f]{64}$")
                if supplied or rebuild:
                    self.assertEqual(digest(all_params), final["params_sha256"])
        self.assertFalse(schedule)
        self.assertFalse(indices)
        self.assertEqual(spent, 501_350_400)
        # Prior campaigns and the separate first-step budget control end below
        # the reserved base. Each new job receives its own block of 256 seeds.
        self.assertGreater(min(streams), 2_100_000_000 + 40*256 - 1)
        self.assertLess(max(streams) + 255, 2**31)
        for d in DEP:
            n = len(SEEDS) * len(MODES) * len(ENCODINGS) * len(POLICIES) * BUDGET
            p = disagreement(d, FLIP)
            self.assertLess(abs(mixed[d] - n*p), 6 * sqrt(n*p*(1-p)))

    def test_summary_and_convergence(self):
        summaries = records("summary")
        discovery.ArchiveTests.check_summary(self, summaries, self.groups, cell)
        for row in summaries:
            runs = self.groups[cell(row)]
            self.assertEqual(int(row["budget"]), BUDGET)
            self.close(row["median_final_cost"], median(float(r["final_cost"]) for r in runs))
            for field in ("improved", "ever", "lost", "zero", "zero_failed"):
                self.assertEqual(int(row[field]), sum(int(r[field]) for r in runs))
            self.assertEqual(int(row["ever"]) - int(row["lost"]), int(row["wins"]))
            for field in ("jobs", "spectral_share"):
                self.close(row["median_" + field], median(float(r[field]) for r in runs))
            for field in ("depth", "cx", "probe_shots"):
                for suffix, fn in (("_min", min), ("_max", max)):
                    self.assertEqual(int(row[field + suffix]),
                                     fn(int(r[field + suffix]) for r in runs))
            if int(row["wins"]):
                self.close(row["shots_per_success"], len(SEEDS)*BUDGET / int(row["wins"]))
            else:
                self.assertEqual(row["shots_per_success"], "")

        def step(r):
            return *cell(r), int(r["step"])

        checkpoints = defaultdict(list)
        for path in self.traces.values():
            for row in path:
                checkpoints[step(row)].append(row)
        convergence = records("convergence")
        discovery.ArchiveTests.check_summary(self, convergence, checkpoints, step)
        for row in convergence:
            if int(row["step"]):
                self.close(row["median_cost"], median(float(r["cost"]) for r in checkpoints[step(row)]))
            else:
                self.assertEqual(row["median_cost"], "")

    def test_newcombe_contrasts(self):
        # Four simple contrasts and one joint change per mode × CX channel.
        requested = set()
        for m, d in product(MODES, DEP):
            for enc in ENCODINGS:
                requested.add(((enc, "adaptive", m, d, FLIP), (enc, "uniform", m, d, FLIP)))
            for policy in POLICIES:
                requested.add((("compact", policy, m, d, FLIP), ("dense", policy, m, d, FLIP)))
            requested.add((("compact", "adaptive", m, d, FLIP),
                           ("dense", "uniform", m, d, FLIP)))
        self.assertEqual(len(requested), 20)

        def rates(condition):
            runs = self.groups[condition]
            wins = sum(int(r["success"]) for r in runs)
            return wins / len(runs), *discovery.wilson(wins, len(runs))

        for row in records("contrasts"):
            first = cell(row)
            other = (row["other_encoding"], row["other_allocation"], *first[2:])
            requested.remove((first, other))
            p, left_p, right_p = rates(first)
            q, left_q, right_q = rates(other)
            self.close(row["delta"], p - q, 1e-12)
            self.close(row["low"], p - q - hypot(p - left_p, right_q - q), 1e-12)
            self.close(row["high"], p - q + hypot(right_p - p, q - left_q), 1e-12)
        self.assertFalse(requested)

    def test_fixed_probe_replay_under_changed_conditions(self):
        # A synthetic negative control: supply the same probe counts, change
        # every monitor, swap encoders, and reverse the simulator noise setting.
        # The allocator and optimizer should still request the same shots and
        # reach the same checkpoints. No actual circuit is compiled here.
        self.assertCountEqual([ident[:-1] for ident in examples()], CELLS)
        for ident, rows in examples().items():
            encoding, policy, mode, d, f, seed = ident
            alternate = "compact" if encoding == "dense" else "dense"
            with self.subTest(run=ident), counts_only(policy), \
                    patch.object(adaptive_search, "simulator", lambda *_: None), \
                    patch.object(adaptive_search, "compiler", side_effect=AssertionError), \
                    patch.object(compact, "encoder", side_effect=AssertionError):
                expected_jobs = []
                for i in range(10):
                    probes = rows[17*i:17*i+16]
                    for n in sorted({int(r["eval_shots"]) for r in probes}):
                        expected_jobs.append([r for r in probes if int(r["eval_shots"]) == n])
                    expected_jobs.append([rows[17*i+16]])

                def oracle(backend, kind, proposals, n, stream):
                    self.assertIsNone(backend)
                    self.assertEqual(kind, alternate)
                    saved = expected_jobs.pop(0)
                    self.assertEqual(len(proposals), len(saved))
                    values = []
                    for r in saved:
                        self.assertEqual(n, int(r["eval_shots"]))
                        k = decoded(r)
                        if r["role"] == "monitor":
                            k = n if k < n else 0
                        values.append(dict(k=k, one=n-k, cost=4*k/n))
                    return values

                hist, raw, _ = adaptive_search.run(alternate, policy, mode, .001-d, seed,
                                                   oracle=oracle)
                self.assertFalse(expected_jobs)
                self.assertEqual(len(raw), 170)
                for q, h in zip(self.traces[ident][1:], hist[1:], strict=True):
                    self.assertNotEqual(int(q["k"]), h["k"])
                    self.assertLess(np.max(abs(pars(h) - pars(q))), 2e-7)

    def test_count_driven_reallocation_without_motion(self):
        # Equal signed-pair costs give zero slope. Move only the pair with
        # high uncertainty and test that the next budget follows its index.
        for high in (0, 7):
            calls = 0

            def synthetic(backend, kind, points, n, stream):
                nonlocal calls
                calls += 1
                return [dict(k=n//2, cost=4*(n//2)/n) if calls == 1 and j//2 == high
                        else dict(k=0, cost=0.) for j in range(len(points))]

            with counts_only("adaptive"), patch.object(adaptive_search, "simulator", lambda *_: None):
                hist, raw, _ = adaptive_search.run("compact", "adaptive", 221, .001, 701,
                                                  oracle=synthetic)
            for h in hist:
                self.assertLess(np.max(abs(pars(h) - pars(hist[0]))), 1e-12)
            plan = [int(r["eval_shots"]) for r in raw[17:33:2]]
            self.assertEqual(sum(plan), PER_SIGN)
            self.assertEqual(np.argmax(plan), high)

    def test_live_monitors_and_variable_shot_batches(self):
        checked = 0
        shots = 0
        for ident, rows in examples().items():
            encoding, policy, mode, d, f, seed = ident
            with self.subTest(run=ident):
                trace = self.traces[ident]
                backend = gate_search.simulator(d, f)
                x = pars(trace[-1])
                original = (gate_search.vote_circuit(x) if encoding == "dense"
                            else compact.compact_circuit(x, vote=True, full=False))
                qc = transpile(original, basis_gates=["rz", "sx", "x", "cx"],
                               seed_transpiler=19, optimization_level=1)
                saved = rows[-1]
                self.assertEqual((qc.num_qubits, qc.num_clbits), (5, 3))
                self.assertEqual(qc.depth(), int(saved["depth"]))
                self.assertEqual(qc.count_ops()["cx"], int(saved["cx"]))
                live = backend.run(qc, shots=SHOTS, seed_simulator=int(saved["job_seed"]))
                counts = live.result().get_counts()
                for j in range(8):
                    self.assertEqual(counts.get(f"{j:03b}", 0), int(saved[f"v{j:03b}"]))
                checked += 1
                shots += SHOTS
                if d == .001 and mode == 221:
                    # Step two is the first opportunity for unequal allocation.
                    probes, _ = adaptive_search.paired(pars(trace[1]), 1)
                    jobs = defaultdict(list)
                    for x, row in zip(probes, rows[17:33], strict=True):
                        jobs[int(row["job_seed"])].append((x, row))
                    for stream, group in jobs.items():
                        xs, archived = zip(*group)
                        n = int(archived[0]["eval_shots"])
                        live = adaptive_search.sample(backend, encoding, xs, n, stream)
                        for result, r in zip(live, archived, strict=True):
                            self.assertEqual(n, int(r["eval_shots"]))
                            for field, value in result.items():
                                self.close(r[field], value, 1e-14)
                            shots += n
                            checked += 1
        self.assertEqual(checked, 80)
        self.assertEqual(shots, 737280)


if __name__ == "__main__":
    unittest.main()
