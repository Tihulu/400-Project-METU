"""Audit the compiled finite-shot cohort independently of the two prior cohorts.

The full replay uses only the measured histograms, prescribed starts and the
independent angular iteration and tangent-space update from test_replication.
A smaller live sample checks the production compiler and Aer implementation.
Exact probabilities appear only in the post-hoc channel checks.
"""

from collections import defaultdict
import csv
from functools import lru_cache
from itertools import groupby, product
import lzma
from math import hypot, sqrt
from statistics import median
import unittest
from unittest.mock import patch

import numpy as np
from qiskit import transpile

import test_results as discovery
from test_counts import PARAMETERS
from test_replication import (BUDGET, MODES, SHOTS, encode_batch, measured,
                              pars, replay_step, start)
from test_replay import counts_only
import gate_search

ARCHIVE = discovery.ROOT / "gate_runs"
READOUTS = ("ancilla", "vote")
DEP = (0., .001, .005)
FLIP = (0., .01)
SEEDS = range(501, 521)
CELLS = tuple(product(READOUTS, MODES, DEP, FLIP))
SEARCHES = {(r, m, d, f, s): i for i, (s, m, d, f, r)
            in enumerate(product(SEEDS, MODES, DEP, FLIP, READOUTS))}


def records(table):
    with (ARCHIVE / f"{table}.csv").open(newline="", encoding="utf-8") as src:
        return list(csv.DictReader(src))


def cell(row):
    return row["readout"], int(row["mode"]), float(row["dep"]), float(row["flip"])


def key(row):
    return *cell(row), int(row["seed"])


def searches():
    for readout in READOUTS:
        file = ARCHIVE / f"counts-{readout}.csv.xz"
        with lzma.open(file, "rt", newline="", encoding="utf-8") as src:
            for ident, rows in groupby(csv.DictReader(src), key):
                if ident[0] != readout:
                    raise ValueError(f"{ident} in wrong readout archive")
                yield ident, list(rows)


def disagreement(d, f):
    """Probability the three recorded bits are not unanimous.

    If the second CX mixes its pair, the two affected bits are uniform.
    If only the first mixes, one bit is independent of the last copied pair.
    Otherwise the ideal three bits agree. The result is independent of the
    unknown state of the measured ancilla before the two CX gates.
    """
    ok = (1 - d)**2 * ((1 - f)**3 + f**3)
    first = d * (1 - d) * .5 * ((1 - f)**2 + f**2)
    second = d / 4
    return 1 - ok - first - second


def vote_zero(p, d, f):
    """Majority-zero probability given the noisy pre-fanout probability p."""
    e = 3*f**2 - 2*f**3
    # Condition on neither pair mixed, only second mixed, or first mixed.
    return ((1 - d)**2 * (e + (1 - 2*e)*p)
            + d * (1 - d) * (.25 + .5 * (f + (1 - 2*f)*p)) + d/2)


def explicit_channel(qc, d):
    """Apply each native gate and a local depolarizing map using NumPy.

    The two CX operands are moved to the leading tensor axes with the target
    as the most significant operand. Mixing replaces only that subsystem by
    I/4 and leaves the reduced state on spectator wires unchanged.
    """
    n = qc.num_qubits
    dim = 1 << n
    rho = np.zeros((dim, dim), dtype=complex)
    rho[0, 0] = 1
    pre_copy = None
    for inst in qc.remove_final_measurements(inplace=False).data:
        gate = inst.operation
        qargs = [qc.find_bit(q).index for q in inst.qubits]
        if qargs == [2, 3]:
            pre_copy = rho.diagonal().real[(np.arange(dim) & 4) == 0].sum()
        front = [n - 1 - q for q in reversed(qargs)]
        axes = front + [i for i in range(n) if i not in front]
        order = np.arange(dim).reshape((2,)*n).transpose(axes).ravel()
        ix = np.ix_(order, order)
        rest = dim >> len(qargs)
        u = np.kron(gate.to_matrix(), np.eye(rest))
        block = u @ rho[ix] @ u.conj().T
        if gate.name == "cx" and d:
            spectators = np.trace(block.reshape(4, rest, 4, rest), axis1=0, axis2=2)
            block = (1 - d)*block + d*np.kron(np.eye(4)/4, spectators)
        rho[ix] = block
    return rho.diagonal().real.reshape(-1, 4).sum(axis=1), pre_copy


def assign(prob, flip):
    bits = len(prob).bit_length() - 1
    return np.array([sum(p * flip**distance * (1 - flip)**(bits - distance)
                         for i, p in enumerate(prob)
                         for distance in [(i ^ j).bit_count()])
                     for j in range(len(prob))])


class GateSearchTests(unittest.TestCase):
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

    def test_histograms_allocations_and_decisions(self):
        unseen = set(SEARCHES)
        streams = set()
        resources = defaultdict(list)
        mixed = defaultdict(int)
        shots = 0
        for ident, rows in searches():
            readout, mode, d, f, seed = ident
            with self.subTest(run=ident):
                unseen.remove(ident)
                self.assertEqual(len(rows), 170)
                trace = self.traces[ident]
                for field in ("depth", "cx"):
                    values = [int(r[field]) for r in rows]
                    self.assertEqual(int(self.finals[ident][field + "_min"]), min(values))
                    self.assertEqual(int(self.finals[ident][field + "_max"]), max(values))
                uv, psi = start(mode)
                self.assertLess(np.max(abs(encode_batch(uv[None], psi[None])[0]
                                           - pars(trace[0]))), 1e-12)
                for i in range(10):
                    batch = rows[17*i:17*(i + 1)]
                    costs = []
                    for j, r in enumerate(batch):
                        self.assertEqual(int(r["step"]), i + 1)
                        self.assertEqual(int(r["query"]), 17*i + j + 1)
                        self.assertEqual(int(r["eval_shots"]), SHOTS)
                        monitor = j == 16
                        self.assertEqual(r["role"], "monitor" if monitor else "probe")
                        self.assertEqual(int(r["job_index"]), 0 if monitor else j)
                        stream = int(r["job_seed"])
                        block = 20*SEARCHES[ident] + 2*i + int(monitor)
                        self.assertEqual(stream, 2_080_000_000 + 256*block)
                        if j in (0, 16):
                            self.assertNotIn(stream, streams)
                            streams.add(stream)
                        shots += SHOTS
                        cost = measured(dict(r, arm=readout))
                        if readout == "vote":
                            mixed[d, f] += SHOTS - int(r["v000"]) - int(r["v111"])
                        self.close(r["cost"], cost, 1e-14)
                        costs.append(cost)
                        depth, cx = int(r["depth"]), int(r["cx"])
                        self.assertTrue(depth > 0 and cx > 0)
                        resources[ident[:4]].append((depth, cx))
                    # The 17th query is a monitor, excluded from the update.
                    uv, psi, expected = replay_step(readout, i, uv, psi, np.array(costs[:16]))
                    error = np.max(abs(expected - np.array([pars(r) for r in batch])))
                    self.assertLess(error, 2e-7, f"Probe or update mismatch at step {i+1}")
                    checkpoint = trace[i + 1]
                    self.close(checkpoint["cost"], costs[-1], 1e-14)
                    self.assertEqual(checkpoint["k"], batch[-1]["k"])
                    self.assertLess(np.max(abs(pars(checkpoint) - pars(batch[-1]))), 1e-12)
        self.assertFalse(unseen)
        self.assertEqual(shots, 752_025_600)
        self.assertEqual(len(streams), 9600)
        # Prior tests audit the two preceding ranges, which end below this one.
        self.assertGreater(min(streams), 2_060_000_000 + 256*9600 - 1)
        self.assertLess(max(streams) + 255, 2**31)
        for r in records("summary"):
            depth, cx = zip(*resources[cell(r)])
            self.assertEqual(len(depth), 3400)
            for name, vec in (("depth", depth), ("cx", cx)):
                self.assertEqual(int(r[name + "_min"]), min(vec))
                self.assertEqual(int(r[name + "_max"]), max(vec))
        # This binomial check uses all vote histograms in the condition.
        n = len(SEEDS) * len(MODES) * BUDGET
        for d, f in product(DEP, FLIP):
            p = disagreement(d, f)
            self.assertLessEqual(abs(mixed[d, f] - n*p), 6 * sqrt(n*p*(1-p)))

    def test_scoring_and_endpoints(self):
        refs = discovery.references()
        starts = {int(r["mode"]): r for r in discovery.records("baseline_history")
                  if int(r["step"]) == 0}
        self.assertEqual(set(self.traces), set(SEARCHES))
        self.assertEqual(set(self.groups), set(CELLS))
        for condition, runs in self.groups.items():
            mode = condition[1]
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
                        self.assertEqual(int(row["shots"]), 17 * i * SHOTS)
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
                sample = [float(r["cost"]) for r in checkpoints[step(row)]]
                self.close(row["median_cost"], median(sample))
            else:
                self.assertEqual(row["median_cost"], "")

    def test_all_independent_contrasts(self):
        expected = set()
        for readout, mode, d, f in CELLS:
            first = (readout, mode, d, f)
            if readout == "vote":
                expected.add((first, ("ancilla", mode, d, f)))
            if d > 0:
                expected.add((first, (readout, mode, 0., f)))
            if f > 0:
                expected.add((first, (readout, mode, d, 0.)))
        self.assertEqual(len(expected), 40)

        def rates(condition):
            runs = self.groups[condition]
            wins = sum(int(r["success"]) for r in runs)
            return wins / len(runs), *discovery.wilson(wins, len(runs))

        for row in records("contrasts"):
            first = cell(row)
            other = (row["other_readout"], first[1],
                     float(row["other_dep"]), float(row["other_flip"]))
            expected.remove((first, other))
            p, left_p, right_p = rates(first)
            q, left_q, right_q = rates(other)
            self.close(row["delta"], p - q, 1e-12)
            self.close(row["low"], p - q - hypot(p - left_p, right_q - q), 1e-12)
            self.close(row["high"], p - q + hypot(right_p - p, q - left_q), 1e-12)
        self.assertFalse(expected)

    def test_monitor_perturbation_and_reference_guards(self):
        # Alter every monitor while preserving all sixteen probe histograms.
        # Any use of monitor values for subsequent updates could change the path.
        for ident, rows in audit_sample().items():
            readout, mode, d, f, seed = ident
            with self.subTest(run=ident), counts_only(readout), \
                    patch.object(gate_search, "simulator", lambda *_: None):
                index = 0

                def oracle(backend, kind, proposals, stream):
                    nonlocal index
                    self.assertIsNone(backend)
                    self.assertEqual(kind, readout)
                    out = []
                    for j, x in enumerate(proposals):
                        saved = rows[index]
                        self.assertEqual(stream, int(saved["job_seed"]))
                        self.assertEqual(j, int(saved["job_index"]))
                        self.assertLess(np.max(abs(x - pars(saved))), 2e-7)
                        if saved["role"] == "monitor":
                            k = SHOTS if int(saved["k"]) != SHOTS else 0
                        else:
                            k = round(SHOTS * measured(dict(saved, arm=readout)) / 4)
                        out.append(dict(k=k, one=SHOTS-k, cost=4*k/SHOTS))
                        index += 1
                    return out

                hist, raw, _ = gate_search.run(*ident, oracle=oracle)
                self.assertEqual(index, 170)
                self.assertEqual(len(raw), index)
                self.assertEqual(len(hist), 11)
                for q, h in zip(self.traces[ident][1:], hist[1:], strict=True):
                    self.assertNotEqual(int(q["k"]), h["k"])
                    self.assertLess(np.max(abs(pars(h) - pars(q))), 2e-7)

    def test_aer_and_compiled_channel(self):
        # Recompile one final monitor independently for every cell. Rerun two
        # complete probe batches to check the simulator's within-job streams.
        self.assertCountEqual([ident[:4] for ident in audit_sample()], CELLS)
        for ident, rows in audit_sample().items():
            kind, mode, d, f, seed = ident
            with self.subTest(condition=ident):
                sim = gate_search.simulator(d, f)
                self.assertEqual(sim.options.method, "density_matrix")
                self.assertFalse(sim.options.fusion_enable)
                self.assertFalse(sim.options.enable_truncation)
                errors = sim.options.noise_model.to_dict().get("errors", [])
                model = {item["type"]: item for item in errors}
                self.assertEqual(len(errors), int(d > 0) + int(f > 0))
                if d:
                    self.assertEqual(model["qerror"]["operations"], ["cx"])
                    np.testing.assert_allclose(sorted(model["qerror"]["probabilities"]),
                                               [d/16]*15 + [1 - 15*d/16], atol=1e-14, rtol=0)
                if f:
                    self.assertEqual(model["roerror"]["operations"], ["measure"])
                    np.testing.assert_allclose(model["roerror"]["probabilities"],
                                               [[1-f, f], [f, 1-f]], atol=1e-14, rtol=0)
                saved = rows[-1]
                x = pars(saved)
                source = (gate_search.vote_circuit(x) if kind == "vote"
                          else gate_search.ancilla_circuit(gate_search.matrix(x), x[2:]))
                qc = transpile(source, basis_gates=["rz", "sx", "x", "cx"],
                               seed_transpiler=19, optimization_level=1)
                self.assertFalse(set(qc.count_ops()) - {"rz", "sx", "x", "cx", "measure"})
                self.assertEqual(qc.depth(), int(saved["depth"]))
                self.assertEqual(qc.count_ops()["cx"], int(saved["cx"]))
                width = 3 if kind == "vote" else 1
                self.assertEqual(qc.num_qubits, width + 2)
                measured_bits = [(qc.find_bit(inst.qubits[0]).index,
                                  qc.find_bit(inst.clbits[0]).index)
                                 for inst in qc.data if inst.operation.name == "measure"]
                self.assertCountEqual(measured_bits, [(j + 2, j) for j in range(width)])
                # An exact channel check only after the archived fit is complete.
                prob, before = explicit_channel(qc, d)
                bare = qc.remove_final_measurements(inplace=False)
                bare.save_probabilities(list(range(2, qc.num_qubits)), label="pre_readout")
                exact = sim.run(bare, shots=None).result().data(0)["pre_readout"]
                np.testing.assert_allclose(exact, prob, atol=2e-11, rtol=0)
                expected = assign(prob, f)
                self.close(expected.sum(), 1., 2e-11)
                if kind == "vote":
                    self.close(expected[[0, 1, 2, 4]].sum(), vote_zero(before, d, f), 2e-11)
                    self.close(expected[1:7].sum(), disagreement(d, f), 2e-11)
                else:
                    self.close(expected[0], f + (1 - 2*f) * prob[0], 2e-11)
                # Same seed and identical measured histograms on fresh Aer calls.
                stream = int(saved["job_seed"])
                live = sim.run(qc, shots=SHOTS, seed_simulator=stream).result().get_counts()
                if kind == "vote":
                    for i in range(8):
                        self.assertEqual(live.get(f"{i:03b}", 0), int(saved[f"v{i:03b}"]))
                else:
                    self.assertEqual(live.get("0", 0), int(saved["k"]))
                    self.assertEqual(live.get("1", 0), int(saved["one"]))
                if mode == 221 and d == .005 and f == .01:
                    first = rows[:16]
                    fresh = gate_search.sample(sim, kind, [pars(row) for row in first],
                                               int(first[0]["job_seed"]))
                    for actual, stored in zip(fresh, first, strict=True):
                        for field, value in actual.items():
                            self.close(stored[field], value, 1e-14)


@lru_cache(maxsize=1)
def audit_sample():
    """Keep only the first seed from each of the 24 experimental conditions."""
    return {ident: rows for ident, rows in searches() if ident[-1] == SEEDS.start}


if __name__ == "__main__":
    unittest.main()
