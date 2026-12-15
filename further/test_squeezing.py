# SPDX-License-Identifier: AGPL-3.0-only
"""Run python -m unittest discover -s further -p test_squeezing.py"""
import csv
import unittest

import numpy as np
from numpy.testing import assert_allclose
from qiskit.quantum_info import Operator, Statevector, entropy, partial_trace
from scipy.linalg import expm

if __package__:
    from . import squeezing as sq
else:
    import squeezing as sq


def split_unitary(bits, w, steps):
    """Dense product reference in binary order, independent of Gray gates."""
    D = 2**bits
    shift = np.diag(np.arange(1., D), k=-1)
    even, odd = shift.copy(), shift.copy()
    even[:, 1::2] = 0
    odd[:, ::2] = 0
    h = np.arctanh(np.exp(-4 * np.pi * w)) / steps
    half = expm((even - even.T) * h / 2)
    full = expm((odd - odd.T) * h)
    return np.linalg.matrix_power(half @ full @ half, steps)


class TestSqueezing(unittest.TestCase):
    def test_invariant_pair_subspace(self):
        # Build both D-level oscillators separately and verify that the
        # full generator maps the encoded sector back into itself.
        for bits in (1, 2, 3, 4):
            D = 2**bits
            a = np.diag(np.sqrt(np.arange(1, D)), k=1)
            lower = np.kron(a, a)
            embed = np.eye(D * D)[:, ::D + 1]
            G = sq.generator(bits)
            assert_allclose(G.T, -G, atol=1e-14)
            assert_allclose((lower.T - lower) @ embed, embed @ G, atol=1e-14)

    def test_gray_order_and_signs(self):
        # Start each basis column with register B in vacuum and A in
        # Gray code. Every output lies in the decoded binary pair space.
        for bits in (1, 2, 3):
            D = 2**bits
            n = np.arange(D)
            gray = n ^ (n >> 1)
            actual = Operator(sq.circuit(0.02, bits, 3)).data[:, gray]
            want = np.zeros_like(actual)
            want[n * (D + 1)] = split_unitary(bits, 0.02, 3)
            assert_allclose(actual, want, atol=1e-13)
        assert_allclose(sq.amplitudes(0.12, 4, 8),
                        split_unitary(4, 0.12, 8)[:, 0], atol=1e-13)

    def test_partner_entropy(self):
        state = Statevector.from_instruction(sq.circuit(0.02))
        a, b = partial_trace(state, [3, 4, 5]), partial_trace(state, [0, 1, 2])
        assert_allclose(a.data, b.data, atol=1e-14)
        assert_allclose(a.data, np.diag(a.probabilities()), atol=1e-14)
        assert_allclose(entropy(a, base=2), sq.run(0.02)["entropy_bits"],
                        atol=1e-12)

    def test_step_error_and_boundary_error(self):
        # Halving the step size should quarter the state error once
        # the second-order product formula reaches its asymptotic regime.
        ref = expm(sq.strength(0.02) * sq.generator(3))[:, 0]
        errors = [np.linalg.norm(sq.amplitudes(0.02, 3, k) - ref)
                  for k in (8, 16, 32)]
        assert_allclose(np.array(errors[:2]) / errors[1:], 4, rtol=0.05)
        row = sq.run(0.02, 3, 32)
        self.assertGreater(row["fidelity_generator"], 0.99999)
        self.assertLess(row["fidelity_cutoff"], 0.99)
        self.assertTrue(row["n_cutoff"] < row["n_generator"] < row["n_exact"])

    def test_saved_grid(self):
        with sq.OUTPUT.open(encoding="ascii", newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(len(rows), 90)
        settings = [(float(d["w"]), int(d["bits"]), int(d["steps"])) for d in rows]
        self.assertEqual(settings, [(w, b, k) for w in sq.FREQUENCIES
                                   for b in sq.BITS for k in sq.STEPS])
        for (w, bits, steps), d in zip(settings, rows, strict=True):
            D = 2**bits
            u = split_unitary(bits, w, steps)[:, 0]
            x = 8 * np.pi * w
            exact = 1 / np.expm1(x)
            conditioned = exact - D / np.expm1(x * D)
            assert_allclose(float(d["n_exact"]), exact, atol=1e-14)
            assert_allclose(float(d["n_cutoff"]), conditioned, atol=1e-14)
            assert_allclose(float(d["n_circuit"]), np.arange(D) @ u**2,
                            atol=1e-13, rtol=1e-12)
            if w == 0.02 and steps == 8:
                for key, value in sq.run(w, bits, steps).items():
                    assert_allclose(float(d[key]), value, atol=1e-13, rtol=1e-12)

    def test_bad_arguments(self):
        for w in (0, -0.02, np.inf, np.nan):
            with self.assertRaises(ValueError):
                sq.strength(w)
        for kw in (dict(bits=0), dict(bits=1.5), dict(steps=0), dict(steps=True)):
            with self.assertRaises(ValueError):
                sq.circuit(0.08, **kw)


if __name__ == "__main__":
    unittest.main()
