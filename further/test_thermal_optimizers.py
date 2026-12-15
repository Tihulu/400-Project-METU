# SPDX-License-Identifier: AGPL-3.0-only
"""Run python -m unittest discover -s further -p test_thermal_optimizers.py"""
import csv
from itertools import product
import unittest

import numpy as np
from numpy.testing import assert_allclose
from qiskit.quantum_info import Statevector

if __package__:
    from . import pair_vqe as pv, thermal_optimizers as opt
else:
    import pair_vqe as pv
    import thermal_optimizers as opt


class TestThermalOptimizers(unittest.TestCase):
    def test_grouped_shots_against_six_qubit_measurements(self):
        # Reconstruct the *joint* distribution of the three parity bits
        # from a rotated Qiskit circuit. Individual means alone could miss
        # correlations between pairs and give the wrong estimator variance.
        theta = np.array([-.81, .22, 1.77])
        indices = np.arange(64)  # |B>|A>, three bits each
        for axis, means in zip("XYZ", opt.basis_means(theta), strict=True):
            circuit = pv.circuit(theta)
            if axis == "Y":
                circuit.sdg(range(6))
            if axis != "Z":
                circuit.h(range(6))
            p = Statevector.from_instruction(circuit).probabilities()
            a, b = indices % 8, indices // 8
            if axis == "Z":
                self.assertLess(p[a != b].sum(), 1e-14)
            bits = a if axis == "Z" else a ^ b
            measured = np.bincount(bits, weights=p, minlength=8)
            signs = 1 - 2 * (np.arange(8)[:, None] >> np.arange(3) & 1)
            analytic = np.prod((1 + signs * means) / 2, axis=1)
            assert_allclose(measured, analytic, atol=1e-14, rtol=0)

    def test_budget_and_exact_score(self):
        start = None
        for method in opt.METHODS:
            budget = 0 if method == "direct" else 3456
            run = opt.trial(.12, method, budget, 400)
            if start is None:
                start = run["start"]
            assert_allclose(run["start"], start)
            self.assertEqual(run["settings"], 3 * run["calls"])
            self.assertEqual(run["settings"] * run["shots_per_setting"], budget)
            self.assertEqual(run["train_shots"], budget)
            state = Statevector.from_instruction(pv.circuit(run["theta"]))
            assert_allclose(run["cost"], state.expectation_value(pv.parent(.12)),
                            atol=1e-14, rtol=0)
            assert_allclose(run["n_fit"], state.expectation_value(pv.number_op()),
                            atol=1e-14, rtol=0)
            self.assertEqual(run["n_shots"] * opt.READOUT % 1, 0)
            self.assertTrue(0 <= run["n_shots"] <= 7)

    def test_ideal_harmonic_minima(self):
        for w in opt.FREQUENCIES:
            for method in ("direct", "rotosolve", "parallel"):
                run = opt.trial(w, method, 0, 407, ideal=True)
                self.assertLess(run["cost"], 1e-24)
                assert_allclose(run["n_fit"], pv.finite_mean(w), atol=1e-14, rtol=0)
                self.assertEqual(run["train_shots"], 0)

    def test_shift_spsa_average_equals_exact_gradient(self):
        w = .08
        f = opt.Measurements(w, 0, None).total
        theta = np.array([.81, -.12, .43])
        estimates = []
        for delta in np.array(list(product([-1, 1], repeat=3))):
            d = np.pi/2 * delta
            estimates.append(delta * (f(theta+d) - f(theta-d)) / 2)
        gradient = np.sin(theta - opt.direct_angles(w)) / 2
        assert_allclose(np.mean(estimates, axis=0), gradient, atol=1e-14, rtol=0)

    def test_csv_and_replay(self):
        with opt.OUTPUT.open(encoding="ascii", newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), len(opt.FREQUENCIES) * (1 + 4*len(opt.BUDGETS)))
        for row in rows:
            budget = int(row["budget"])
            self.assertEqual(budget, int(row["shots_per_setting"]) * int(row["settings"]))
            for metric in ("fit", "readout"):
                self.assertLessEqual(float(row[metric+"_median"]), float(row[metric+"_p90"]))
            if float(row["w"]) == .12 and budget in (0, 27648):
                replay = opt.summary(.12, row["method"], budget)
                self.assertEqual(replay.keys(), row.keys())
                for key in replay.keys() - {"method"}:
                    assert_allclose(float(row[key]), replay[key], atol=1e-13, rtol=1e-11)

    def test_invalid_budget_or_frequency(self):
        for w, method, budget in ((.1, "direct", 3456), (.1, "parallel", 0),
                                  (.1, "spsa", 3457), (.1, "other", 0),
                                  (0, "parallel", 3456), (np.nan, "direct", 0)):
            with self.assertRaises(ValueError):
                opt.trial(w, method, budget, 401)


if __name__ == "__main__":
    unittest.main()
