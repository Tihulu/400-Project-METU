# SPDX-License-Identifier: AGPL-3.0-only
"""Run python -m unittest discover -s further -p test_wave_packet.py"""
import csv
from pathlib import Path
import unittest

import numpy as np
from numpy.testing import assert_allclose
from qiskit.quantum_info import Operator, Statevector

if __package__:
    from . import wave_packet as wp
else:
    import wave_packet as wp


class WavePacketTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with Path(wp.__file__).with_suffix(".csv").open(encoding="ascii") as f:
            cls.rows = {
                (float(r["w"]), int(r["ell"]), r["case"]):
                {k: float(v) for k, v in r.items() if k != "case"}
                for r in csv.DictReader(f)
            }

    def test_gate_order_and_half_register(self):
        # A non-symmetric complex input exposes qubit ordering mistakes.
        x, k, psi = wp.packet(.30, 6, 64., 4., -12.)
        h, f = wp.phases(x, k, ell=1, dt=.50)
        qc = wp.step_circuit(h, f)
        expected = wp.step(psi, h, f)
        self.assertEqual(qc.num_qubits, 6)
        assert_allclose(Operator(qc).data @ psi, expected, atol=1e-13, rtol=0)
        state = Statevector(psi).evolve(qc)
        self.assertTrue(state.equiv(expected, atol=1e-12, rtol=0))
        assert_allclose(state.probabilities([5])[1],
                        np.sum(abs(expected[x >= 0])**2), atol=1e-13, rtol=0)

    def test_free_motion_and_reversal(self):
        x, k, psi = wp.packet()
        h, f = wp.phases(x, k, ell=0, dt=.5)
        free = wp.evolve(psi, np.ones_like(h), f, 100)
        # Auxiliary H=k^2, so the displacement in tau=50 is 2*.12*50.
        assert_allclose(x @ (abs(free)**2 - abs(psi)**2), 12, atol=1e-7)
        z = wp.evolve(psi, h, f, 100)
        back = wp.evolve(z, h.conj(), f.conj(), 100)
        assert_allclose(back, psi, atol=1e-12, rtol=0)

    def test_one_run_and_quadrature(self):
        row = wp.run(.12, 0)
        saved = self.rows[.12, 0, "base"]
        for key in ("transmitted", "reflected", "plane", "weighted"):
            assert_allclose(row[key], saved[key], atol=2e-10, rtol=0)
        # Check convergence independently of the 16-node saved quadrature.
        assert_allclose(wp.packet_reference(.12, 0, nodes=12),
                        saved["weighted"], atol=1e-9, rtol=0)
        self.assertGreater(abs(row["plane"] - row["weighted"]), 9e-4)

    def test_refinements_and_finite_bandwidth(self):
        self.assertEqual(len(self.rows), 30)
        for w in (.12, .30):
            for ell in (0, 1, 2):
                base, fine, grid, wide, narrow = [
                    self.rows[w, ell, case]
                    for case in ("base", "fine", "grid", "wide", "narrow")
                ]
                for row in (base, fine, grid, wide, narrow):
                    self.assertLess(row["edge"], 1e-9)
                    self.assertLess(row["center"], 1e-6)
                    self.assertLess(row["norm_error"], 1e-10)
                    assert_allclose(row["steps"] * row["dt"], row["tau"])
                    assert_allclose(row["transmitted"] + row["reflected"], 1,
                                    rtol=0, atol=1e-10)
                for other in (grid, wide):
                    self.assertLess(abs(other["transmitted"] - base["transmitted"]), 1e-9)
                self.assertLess(abs(narrow["weighted"] - narrow["plane"]),
                                abs(fine["weighted"] - fine["plane"]))
                self.assertLess(abs(narrow["transmitted"] - narrow["weighted"]), 1.13e-5)
                # The weakest channel visibly depends on the initial tail.
                # Other channels show the expected second-order step error.
                if (w, ell) == (.12, 2):
                    self.assertLess(abs(narrow["transmitted"]/narrow["weighted"]-1), .003)
                else:
                    ratio = abs((base["transmitted"] - base["weighted"]) /
                                (fine["transmitted"] - fine["weighted"]))
                    self.assertTrue(3.8 < ratio < 4.2, ratio)

    def test_reject_bad_grids(self):
        for config in (dict(w=0), dict(qubits=0), dict(sigma=-1), dict(x0=1025),
                       dict(w=4), dict(length=np.inf)):
            self.assertRaises(ValueError, wp.packet, **config)
        self.assertRaises(ValueError, wp.step_circuit, np.ones(3), np.ones(3))
        self.assertRaises(ValueError, wp.run, .12, 0, x0=-3)
        self.assertRaises(ValueError, wp.run, .12, 0, dt=0)
        self.assertRaises(ValueError, wp.run, .12, -1)
        self.assertRaises(ValueError, wp.quadrature, .02, 0)


if __name__ == "__main__":
    unittest.main()
