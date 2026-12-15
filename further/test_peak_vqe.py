# SPDX-License-Identifier: AGPL-3.0-only
"""Replay the small batch and audit saved counts for the photon peak."""
import csv
from pathlib import Path
import unittest

import numpy as np
from numpy.testing import assert_allclose
from qiskit.quantum_info import Statevector

if __package__:
    from . import peak_vqe as peak, sky
else:
    import peak_vqe as peak
    import sky


def register_probabilities(theta):
    qc = peak.field.measurement("Z").remove_final_measurements(inplace=False)
    qc.assign_parameters(dict(zip(peak.field.ANGLES, theta)), inplace=True)
    return Statevector.from_instruction(qc).probabilities([0, 1, 2])


class TestPeak(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        archive = Path(__file__).with_name("peak_vqe.csv")
        with archive.open(encoding="ascii") as fp:
            cls.rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(fp)]

    def test_primary_photon_number_maximum(self):
        w = peak.number_peak()
        self.assertAlmostEqual(w, .228, places=12)
        grid = np.genfromtxt(peak.photon_barrier.TABLE, names=True, delimiter=",")["w"]
        for mass in (2e12, 10*sky.SOLAR_KG, 4e6*sky.SOLAR_KG):
            energies = grid / sky.w(mass, 1.)
            self.assertAlmostEqual(grid[np.argmax(sky.photon_rate(mass, energies))], w)

    def test_target_and_saved_occupations(self):
        w = peak.number_peak()
        q = np.exp(-8*np.pi*w)
        levels = np.arange(8)
        geometric = q**levels / np.sum(q**levels)
        direct = 2*np.arctan(q**(peak.field.WEIGHTS/2))
        assert_allclose(register_probabilities(direct), geometric, rtol=1e-13, atol=0)
        pairs = [(r["shots"], r["trial"]) for r in self.rows]
        self.assertEqual(pairs, [(s, i) for s in peak.BUDGETS for i in range(peak.REPEATS)])
        for r in self.rows:
            self.assertEqual(r["seed"], peak.SEED)
            assert_allclose([r[k] for k in ("w", "q", "bose", "ideal")],
                            [w, q, q/(1-q), geometric @ levels], rtol=1e-13)
            theta = np.array([r[f"theta{j}"] for j in range(3)])
            self.assertAlmostEqual(register_probabilities(theta) @ levels, r["fitted"])
            self.assertAlmostEqual(peak.field.exact_cost(theta, q), r["final_cost"])
            for key, prefix in (("vqe", "c"), ("direct", "d")):
                counts = np.array([r[f"{prefix}{n}"] for n in levels])
                self.assertTrue(np.all((counts >= 0) & (counts == np.floor(counts))))
                self.assertEqual(counts.sum(), r["shots"])
                self.assertEqual(counts @ levels / r["shots"], r[key])

    def test_replay_aer(self):
        for row, original in zip(peak.run_batch(peak.BUDGETS[0]), self.rows[:peak.REPEATS], strict=True):
            self.assertEqual(row.keys(), original.keys())
            for key, value in row.items():
                self.assertAlmostEqual(value, original[key], places=13, msg=key)

    def test_bad_input(self):
        for args in [(0,), (1, 0), (1, 1, -1), (12.5,)]:
            with self.assertRaises(ValueError):
                peak.run_batch(*args)


if __name__ == "__main__":
    unittest.main()
