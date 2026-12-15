# SPDX-License-Identifier: AGPL-3.0-only
"""Run python -m unittest discover -s further -p test_pair_vqe.py"""
import csv
import unittest

import numpy as np
from numpy.testing import assert_allclose
from qiskit.quantum_info import Statevector, partial_trace

if __package__:
    from . import pair_vqe as pv
else:
    import pair_vqe as pv


class TestPairVQE(unittest.TestCase):
    def test_projector_and_register_order(self):
        # Build a projector independently of the Pauli formula.
        w = 0.02
        phi = np.array([1., 0., 0., np.exp(-4 * np.pi * w)])
        phi /= np.linalg.norm(phi)
        assert_allclose(pv.parent(w, 1).to_matrix(),
                        np.eye(4) - np.outer(phi, phi), atol=1e-14)
        # Each pair has one zero eigenvalue and three unit eigenvalues.
        # For three pairs the multiplicities are the coefficients of (1+3x)^3.
        vals = np.linalg.eigvalsh(pv.parent(w).to_matrix())
        assert_allclose(vals, np.repeat([0, 1, 2, 3], [1, 9, 27, 27]), atol=1e-13)
        # Reading the wrong register could pass on perfectly correlated pairs.
        # Test all computational basis states, including unequal A and B.
        assert_allclose(pv.number_op().to_matrix(), np.diag(np.tile(np.arange(8), 8)))

    def test_fit_and_reduced_density(self):
        for bits in (1, 2, 3, 4):
            w = 0.02
            angles, costs = pv.optimize(pv.parent(w, bits))
            self.assertEqual(len(costs), bits + 1)
            self.assertTrue(np.all(np.diff(costs) <= 1e-14))
            self.assertGreater(costs[0], 0.01)
            self.assertLess(abs(costs[-1]), 1e-14)
            # Known angles provide an independent check after training.
            expected = 2 * np.arctan(np.exp(-4 * np.pi * w * 2**np.arange(bits)))
            assert_allclose(angles, expected, atol=1e-13, rtol=0)
            state = Statevector.from_instruction(pv.circuit(angles))
            rho_a = partial_trace(state, list(range(bits, 2 * bits))).data
            p = np.exp(-8 * np.pi * w * np.arange(2**bits))
            assert_allclose(rho_a, np.diag(p / p.sum()), atol=1e-14)

    def test_cutoff_and_sampling(self):
        w = 0.02
        previous = 0
        for bits in (1, 2, 3, 4):
            row = pv.solve(w, bits)
            D = 2**bits
            q = np.exp(-8 * np.pi * w)
            deficit = D * q**D / (1 - q**D)
            self.assertTrue(previous < row["n_cutoff"] < row["n_exact"])
            assert_allclose(row["n_exact"] - row["n_cutoff"], deficit, atol=1e-14)
            assert_allclose(row["n_vqe"], row["n_cutoff"], atol=1e-14)
            previous = row["n_cutoff"]
        # Exact variance of a truncated geometric distribution, q d<n>/dq.
        variance = q / (1 - q)**2 - D**2 * q**D / (1 - q**D)**2
        assert_allclose(row["shot_se"]**2 * row["shots"], variance, atol=1e-13)
        more = pv.solve(w, bits, shots=4 * row["shots"], seed=1)
        assert_allclose(more["shot_se"], row["shot_se"] / 2)
        assert_allclose(more["n_vqe"], row["n_vqe"])
        self.assertEqual(pv.solve(w, bits)["n_shots"], row["n_shots"])

    def test_grid_flux_and_saved_results(self):
        # Check both spectra against the existing independent calculation.
        with pv.OUTPUT.open(encoding="ascii", newline="") as stream:
            saved = list(csv.DictReader(stream))
        self.assertEqual(len(saved), 30)
        for row, ref, csv_row in zip(pv.spectrum(), pv.hawking.spectrum(), saved,
                                     strict=True):
            self.assertEqual(row["w"], ref["w"])
            assert_allclose([row["cost"], row["fidelity"]], [0, 1], atol=1e-13, rtol=0)
            assert_allclose(row["n_vqe"], row["n_cutoff"], atol=1e-13, rtol=0)
            assert_allclose(row["n_exact"], ref["occupation"], rtol=1e-13)
            for column in ("number", "power"):
                assert_allclose(row[column + "_exact"], ref[column], rtol=1e-13)
                expected = ref[column] * row["n_cutoff"] / ref["occupation"]
                assert_allclose(row[column + "_vqe"], expected, atol=1e-13, rtol=0)
            self.assertEqual(row.keys(), csv_row.keys())
            for key, value in row.items():
                assert_allclose(float(csv_row[key]), value, atol=1e-13, rtol=1e-12)

    def test_invalid_inputs(self):
        for w in (0, -0.02, np.inf, np.nan):
            with self.assertRaises(ValueError):
                pv.solve(w)
        for kw in (dict(bits=0), dict(bits=1.5), dict(shots=0), dict(seed=-1)):
            with self.assertRaises(ValueError):
                pv.solve(0.1, **kw)


if __name__ == "__main__":
    unittest.main()
