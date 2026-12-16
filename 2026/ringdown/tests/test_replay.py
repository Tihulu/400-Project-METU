"""Re-run the optimizer on recorded histograms with reference routines disabled.

This replay checks the sufficiency of the archived measurements for the search.
It is separate from the seeded, live Aer checks below.
"""

from contextlib import contextmanager, ExitStack
from functools import lru_cache
import unittest
from unittest.mock import patch

import numpy as np
from qiskit.quantum_info import Statevector

from test_counts import estimate, PARAMETERS, searches
from test_results import key, records, references
from analyze import score
from check_records import radial
import optimize
import ringdown


@lru_cache(maxsize=256)
def independent_block(z, spin):
    return np.array(radial(z, spin))


@contextmanager
def counts_only(method):
    """Replace even the qnm kernel functions, retaining only local geometry."""
    def forbidden(*args, **kwargs):
        raise AssertionError("Unexpected call in a counts-only replay")

    with ExitStack() as stack:
        stack.enter_context(patch.object(optimize, "simulator", lambda _: None))
        stack.enter_context(patch.object(optimize, "block", independent_block))
        for name in ("energy", "gradient", "variational", "reference", "classical",
                     "check_depth", "recurrence", "block", "sample"):
            stack.enter_context(patch.object(ringdown, name, forbidden))
        stack.enter_context(patch.object(ringdown.qnm, "modes_cache", forbidden))
        stack.enter_context(patch.object(Statevector, "from_instruction", forbidden))
        if method == "spsa":
            stack.enter_context(patch.object(optimize, "metric", forbidden))
        yield


def parameters(row):
    return [float(row[k]) for k in PARAMETERS]


class ReplayTests(unittest.TestCase):
    def test_scoring_can_reject_a_wrong_mode(self):
        # The local campaign has no nearest-mode changes. Exercise that branch
        # explicitly on a known alternate root, and bracket the 1% criterion.
        refs = references()
        for z, nearest, wrong, success in ((refs[222], 222, 1, 0),
                                           (refs[221] * 1.009, 221, 0, 1),
                                           (refs[221] * 1.011, 221, 0, 0)):
            scored = score(dict(mode=221, u=z.real, v=-z.imag), refs)
            self.assertEqual((scored["nearest"], scored["wrong"], scored["success"]),
                             (nearest, wrong, success))

    def test_decisions_from_raw_histograms(self):
        starts = {key(r): r for r in records("history") if int(r["step"]) == 0}
        for ident, rows in searches():
            method, mode, budget, noise, seed = ident
            with self.subTest(run=ident), counts_only(method):
                index = 0

                def oracle(backend, kind, xs, shots, job_seed):
                    nonlocal index
                    self.assertIsNone(backend)
                    self.assertEqual(kind, method)
                    out = []
                    for j, x in enumerate(xs):
                        row = rows[index]
                        index += 1
                        self.assertEqual(shots, int(row["eval_shots"]))
                        self.assertEqual(job_seed, int(row["job_seed"]))
                        self.assertEqual(j, int(row["job_index"]))
                        # The alternate kernel perturbs the finite-difference
                        # preconditioner slightly. Check every proposed probe.
                        error = np.max(np.abs(x - parameters(row)))
                        self.assertLess(error, 2e-7, f"Parameter mismatch at query {index}")
                        k = "" if kind == "pauli" else int(row["k"])
                        out.append(dict(k=k, cost=estimate(row)))
                    return out

                hist, raw, _ = optimize.run(method, mode, budget, seed, noise, oracle=oracle)
                self.assertEqual(index, 170)
                self.assertEqual(len(raw), index)
                self.assertEqual(len(hist), 11)
                np.testing.assert_allclose(parameters(hist[0]), parameters(starts.pop(ident)),
                                           rtol=0, atol=1e-12)
                for step, h in enumerate(hist[1:], 1):
                    monitor = rows[step * 17 - 1]
                    np.testing.assert_allclose(parameters(h), parameters(monitor),
                                               rtol=0, atol=2e-7)
                    self.assertEqual(h["shots"], int(monitor["shots"]))
        self.assertFalse(starts)

    def test_flat_measurements_cannot_move_a_search(self):
        # A counterfactual, synthetic oracle, excluded from the experiment.
        def flat(backend, method, xs, shots, job_seed):
            return [dict(k=0 if method != "pauli" else "", cost=0.) for _ in xs]

        for method in ("pauli", "ancilla", "adaptive", "spsa"):
            for mode in (220, 221):
                with self.subTest(method=method, mode=mode), counts_only(method):
                    history, _, _ = optimize.run(method, mode, 97920, 101, oracle=flat)
                    for row in history[1:]:
                        np.testing.assert_allclose(parameters(row), parameters(history[0]),
                                                   rtol=0, atol=1e-12)

    def test_live_aer_seeded_batches(self):
        """Reproduce first probe jobs for all method, mode, budget and noise cells."""
        covered = set()
        for ident, rows in searches():
            method, mode, budget, noise, seed = ident
            if seed != 101:
                continue
            with self.subTest(run=ident):
                batch = rows[:2 if method == "spsa" else 16]
                backend = optimize.simulator(noise)
                values = optimize.queries(
                    backend, method, [np.array(parameters(row)) for row in batch],
                    int(batch[0]["eval_shots"]), int(batch[0]["job_seed"]))
                for actual, saved in zip(values, batch, strict=True):
                    self.assertAlmostEqual(actual["cost"], float(saved["cost"]), delta=2e-11)
                    for name, value in actual.items():
                        if name != "cost":
                            self.assertEqual(str(value), saved[name])
                covered.add(ident)
        self.assertEqual(len(covered), 20)


if __name__ == "__main__":
    unittest.main()
