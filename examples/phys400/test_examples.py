# SPDX-License-Identifier: AGPL-3.0-only
"""From the repository root, run python -m unittest examples.phys400.test_examples."""

import unittest

import numpy as np
from numpy.testing import assert_allclose
from qiskit import QuantumCircuit
from qiskit.quantum_info import SparsePauliOp, Statevector

if __package__:
    from . import hawkingrad as rad, originals, runhamiltonian as osc
else:  # Running the file directly or discovering tests inside this folder.
    import hawkingrad as rad
    import originals
    import runhamiltonian as osc


def archived(name):
    """Parse the original Pauli table without executing historical Qiskit code."""
    return SparsePauliOp.from_list(originals.pauli_terms(name)).to_matrix()


class TestExamples(unittest.TestCase):
    def test_oscillator_normalization(self):
        h = osc.oscillator()
        assert_allclose(archived("runhamiltonian.py"), 16 * h, rtol=0, atol=1e-12)
        assert_allclose(osc.pauli_operator().to_matrix(), h, rtol=0, atol=1e-12)
        self.assertAlmostEqual(np.linalg.eigvalsh(h)[0], 0.5)

    def test_readout_uses_normalized_energies(self):
        fit = osc.fit(steps=3, shots=256, seed=50)
        h = osc.oscillator()
        state = Statevector.from_instruction(osc.ansatz().assign_parameters(fit["angles"]))
        self.assertAlmostEqual(fit["energy"], np.vdot(state.data, h @ state.data).real)
        self.assertEqual(sum(fit["counts"].values()), 256)
        sample = sum(n * h[int(b, 2), int(b, 2)] for b, n in fit["counts"].items())
        self.assertAlmostEqual(fit["readout"], sample / 256)

    def test_kinetic_normalization(self):
        k = rad.kinetic()
        assert_allclose(archived("hawkingrad.py"), 2 * k, rtol=0, atol=1e-12)
        assert_allclose(rad.pauli(k).to_matrix(), k, rtol=0, atol=1e-12)
        self.assertAlmostEqual(np.linalg.eigvalsh(k)[0], np.pi / 16)

    def test_readout_bit_order(self):
        # Prepare |+ - + -⟩ in q3 ... q0 order. Every shot must give 0101.
        circuit = QuantumCircuit(4)
        circuit.x([0, 2])
        circuit.h(range(4))
        counts, energy = rad.sample_x(circuit, shots=64)
        self.assertEqual(counts, {"0101": 64})
        self.assertAlmostEqual(energy, np.pi / 16)

    def test_repeated_radius_and_old_loop(self):
        fit = rad.fit_vqe(seed=50)
        self.assertTrue(fit.success)
        first, _, last = rad.sweep([1, 0.1, 1], fit.energy)
        for key in ("exact", "vqe", "doubled"):
            self.assertEqual(first[key], last[key])
        self.assertAlmostEqual(first["vqe"], np.pi / 32 * 3.5**0.25, places=8)
        self.assertNotAlmostEqual(first["legacy_min"], last["legacy_min"])
        tenth = rad.sweep(rad.RADII, fit.energy)[9]
        self.assertAlmostEqual(tenth["legacy_min"], 0.044639149678)
        self.assertEqual(tenth["vqe"], first["vqe"])

    def test_invalid_inputs(self):
        for radii in ([], [[1]], [0], [-1], [np.nan], [np.inf]):
            with self.assertRaises(ValueError):
                rad.sweep(radii, 0.2)
        for mass in (-5, np.nan, np.inf):
            with self.assertRaises(ValueError):
                rad.scale(1, mass)


if __name__ == "__main__":
    unittest.main()
