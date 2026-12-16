"""Independent finite-section audit of the s=-2, l=m=2 Kerr reduction.

The comparison matrix uses explicit multiplication by cos(theta), a separate
form of the radial coefficients and a dense solve with partial pivoting.
Only the external reference test needs the qnm mode cache. No zero search
uses the reference value as its initial guess.
"""

from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
from scipy.optimize import root

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import kernel
import qnm

SIZES = (4, 8, 16, 32, 64, 128)
START = {220: .5-.08j, 221: .5-.24j}


def angular(z, spin, L):
    """Project the angular operator after forming cos² with the L+1 term."""
    j = np.arange(2, L+2, dtype=float)
    k = j[1:]
    off = (k*k-4)/(k*np.sqrt(4*k*k-1))
    X = np.diag(4/(j*(j+1))) + np.diag(off, 1) + np.diag(off, -1)
    c = spin*z
    A = np.diag(j*(j+1)-2) - 4*c*X - c*c*(X@X)
    spectrum = np.linalg.eigvals(A[:-1, :-1])
    return min(spectrum, key=lambda a: abs(a-4))


def coefficients(z, spin=.68, N=192, L=12):
    """Cook and Zalutskiy (2014), radial coefficients in factored form."""
    b = np.sqrt(1-spin**2)
    x, p = (z-spin)/b, 1j*b*z
    d, g = 3-2j*(x+z), -1-2j*(x-z)
    h, mu = d-4, 1-2j*x
    sigma = angular(z, spin, L)+(spin**2-8)*z*z+p*(2*h+g-d)+(1+mu)*(2-mu)
    k = np.arange(N+1)
    return ((k+1)*(k+d), k*(-2*k+4*p-2*h+g-d)+h*(4*p-d)-sigma,
            (k+h-1)*(k+h-g))


def section(*args, **kwargs):
    a, b, c = coefficients(*args, **kwargs)
    return np.diag(b) + np.diag(a[:-1], 1) + np.diag(c[1:], -1)


def normalize(A):
    return A / np.linalg.norm(A, axis=1, keepdims=True)


def schur(A, d):
    head = A[:d, :d]
    if len(A) == d:
        return head
    return head - A[:d, d:] @ np.linalg.solve(A[d:, d:], A[d:, :d])


def continuant(z, **config):
    """Full leading minors, scaled by prod_{i=1}^{k+1} i² to avoid overflow.

    This polynomial recurrence never divides by a radial pivot. It checks
    that a candidate zero is not a pole of a backward continued fraction.
    """
    a, b, c = coefficients(z, **config)
    prev, val = 1., b[0]
    for k in range(1, len(b)):
        prev, val = val, (b[k]*val - a[k-1]*c[k]*prev/k**2)/(k+1)**2
    return val


def polish(guess, **config):
    """Solve for the residual in row zero by pivoted dense elimination."""
    def fun(pair):
        f = schur(section(complex(*pair), **config), 1)[0, 0]
        return [f.real, f.imag]

    fit = root(fun, [guess.real, guess.imag], tol=1e-12)
    if np.linalg.norm(fun(fit.x)) > 1e-10:
        raise ArithmeticError(fit.message)
    return complex(*fit.x)


class ReductionTests(unittest.TestCase):
    def test_explicit_recurrence_and_dense_schur(self):
        for z, spin, N, L in ((START[220], .68, 192, 12), (START[221], .68, 192, 12),
                              (.374-.089j, 0., 131, 8), (.65-.24j, .9, 160, 14)):
            config = dict(spin=spin, N=N, L=L)
            exact = coefficients(z, **config)
            for x, y in zip(kernel.recurrence(z, **config), exact, strict=True):
                self.assertEqual(len(x), N+1)
                np.testing.assert_allclose(x, y, atol=1e-12, rtol=2e-14)
            A = section(z, **config)
            for i in (0, 1):
                rest = np.arange(N+1) != i
                y = np.linalg.solve(A[np.ix_(rest, rest)], A[rest, i])
                expected = A[i, i] - A[i, rest] @ y
                self.assertLess(abs(kernel.scalar(z, inversion=i, **config)-expected), 2e-11)
            for d in SIZES:
                with self.subTest(z=z, d=d, spin=spin, N=N):
                    T = kernel.matrix(z, d, **config)
                    expected = normalize(schur(A, d))
                    self.assertEqual(T.shape, (d, d))
                    self.assertTrue(np.all(np.isfinite(T)))
                    self.assertEqual(np.count_nonzero(T), 3*d - 2)
                    np.testing.assert_allclose(T, expected, atol=2e-12, rtol=0)
                    np.testing.assert_allclose(np.linalg.norm(T, axis=1), 1., atol=5e-15, rtol=0)
                    self.assertAlmostEqual(np.vdot(T, T).real, d, delta=1e-12)

    def test_reference_roots_and_lifted_null_vectors(self):
        self.assertEqual(kernel.START, START)
        for mode, guess in START.items():
            z = kernel.solve(guess)
            dense = polish(guess)
            reference = qnm.modes_cache(s=-2, l=2, m=2, n=mode-220)(a=.68)[0]
            self.assertLess(abs(z-reference), 1e-10)
            self.assertLess(abs(z-dense), 2e-11)
            self.assertLess(abs(z-kernel.solve(guess, N=256, L=16)), 1e-10)
            self.assertLess(abs(continuant(z) / continuant(guess)), 1e-9)
            A = section(z)
            for d in SIZES:
                with self.subTest(mode=mode, d=d):
                    T = kernel.matrix(z, d)
                    _, sig, vh = np.linalg.svd(T)
                    self.assertLess(sig[-1], 2e-11)
                    self.assertGreater(sig[-2], 1e-7)
                    v = vh[-1].conj()
                    tail = np.linalg.solve(A[d:, d:], -A[d:, :d] @ v)
                    residual = normalize(A) @ np.r_[v, tail]
                    self.assertLess(np.linalg.norm(residual), 2e-10)

    def test_cutoff_boundary(self):
        for d in SIZES:
            A = section(START[221], N=d-1)
            np.testing.assert_allclose(kernel.matrix(START[221], d, N=d-1),
                                       normalize(A), atol=2e-12, rtol=0)
            with self.assertRaises(ValueError):
                kernel.matrix(START[221], d, N=d-2)

    def test_poles_are_not_modes(self):
        # A zero elimination denominator can occur at a nonsingular section.
        # At a=0, beta_4 = 32 z² + 72 i z - 43. Use the analytic zero
        # and explicitly set its floating-point roundoff to zero.
        pole = np.sqrt(5)/8 - 1.125j
        a, b, c = coefficients(pole, spin=0, N=4)
        self.assertLess(abs(b[4]), 1e-13)
        self.assertGreater(abs(continuant(pole, spin=0, N=4)), 1.)
        b[4] = 0.
        with self.assertRaises(ArithmeticError):
            kernel.tail(a, b, c, 3)
        # The first inversion also divides by the head coefficient.
        aa, bb, cc = coefficients(START[221], N=8)
        bb[0] = 0.
        with patch.object(kernel, "recurrence", return_value=(aa, bb, cc)):
            with self.assertRaises(ArithmeticError):
                kernel.scalar(START[221], N=8, inversion=1)
        # A tiny pivot must not be interpreted as a zero residual.
        for dz in (-1e-6, 1e-6):
            T = kernel.matrix(pole + dz, 4, N=4, spin=0)
            self.assertGreater(np.linalg.svd(T, compute_uv=False)[-1], 1e-4)


if __name__ == "__main__":
    unittest.main()
