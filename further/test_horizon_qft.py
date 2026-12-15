# SPDX-License-Identifier: AGPL-3.0-only
"""Independent sign, state preparation, convergence and readout checks."""
import csv
from pathlib import Path
import unittest

import numpy as np
from numpy.testing import assert_allclose

if __package__:
    from . import horizon_qft as h
else:
    import horizon_qft as h


class TestRayMap(unittest.TestCase):
    def test_frequency_sign(self):
        for bits in (4, 7):
            n = 2**bits
            for k in (-5, 3):
                mode = np.exp(2j*np.pi*k*np.arange(n)/n)/np.sqrt(n)
                assert_allclose(h.transform(mode), np.eye(n)[k], atol=2e-14)

    def test_ray_integral(self):
        # Integrate the *whole* function independently in representative bins.
        from scipy.integrate import quad
        a, bits = .48, 14
        prob = np.abs(h.transform(h.ray_mode(a/4, bits)))**2
        for k in (12, 32, 64):
            nu = 2*np.pi*k/h.LENGTH
            def integrate(sign):
                def f(x):
                    return np.exp(-x+1j*(a*np.log(x)+sign*nu*x))
                return abs(quad(f, 0, h.LENGTH, complex_func=True,
                                epsabs=1e-10, limit=500)[0])**2
            limit = np.exp(-4*a*np.arctan(nu))
            assert_allclose(integrate(+1)/integrate(-1), limit, rtol=2e-7)
            assert_allclose(prob[-k]/prob[k], limit, rtol=3e-4)

    def test_temperature_and_control(self):
        for mk in (.125, .25, .5):
            row = h.estimate(.12, 14, surface_gravity=mk)
            assert_allclose(row["MT"], mk/(2*np.pi), rtol=.001)
            # A different smooth window length and set of bins.
            alt = h.estimate(.12, 14, mk, length=24, lo=18, hi=74)
            assert_allclose(row["MT"], alt["MT"], rtol=.001)
        # Without the logarithmic phase, the envelope alone is real.
        v = np.exp(-np.linspace(0,20,1024,endpoint=False))
        _, y, _, _ = h.ratios(h.transform(v/np.linalg.norm(v)))
        assert_allclose(y, 0., atol=1e-12)

    def test_vqe_uses_only_ratio(self):
        for ratio in (.007, .315, .888):
            n = np.arange(8)
            p = ratio**n
            result = h.prepare_from_ratio(ratio)
            assert_allclose(result["cost"], 0., atol=1e-12)
            assert_allclose(result["occupation"], n@p/p.sum(), atol=2e-14)

    def test_replay(self):
        with Path(h.__file__).with_suffix(".csv").open() as f:
            saved = list(csv.DictReader(f))
        self.assertEqual(len(saved), 15)
        for actual, expected in zip(h.scan(), saved, strict=True):
            for name, value in actual.items():
                assert_allclose(value, float(expected[name]), rtol=5e-8, atol=1e-12)
            self.assertLess(actual["fft_error"], 2e-13)
            if actual["bits"] == 14:
                self.assertLess(abs(actual["relative_error"]), .002)

    def test_bad_arguments(self):
        for w in (-.12, 0, np.inf, np.nan):
            self.assertRaises(ValueError, h.ray_mode, w)
        self.assertRaises(ValueError, h.estimate, .12, bits=7)
        self.assertRaises(ValueError, h.prepare_from_ratio, 1)
        self.assertRaises(ValueError, h.transform, np.array([1., 1.]))

    def test_likelihood(self):
        nu = np.linspace(2, 20, 53)
        minus = 1/(1+np.exp(1.7*np.arctan(nu)))
        self.assertAlmostEqual(h.fit_counts(nu, 1-minus, minus), 1.7)
        self.assertIsNone(h.fit_counts(nu, minus, np.zeros_like(nu)))
        self.assertIsNone(h.fit_counts(nu, minus, minus))
        with Path(h.__file__).with_name('horizon_counts.csv').open() as f:
            saved = list(csv.DictReader(f))
        self.assertEqual(len(saved), 10)
        for row in saved:
            replay = h.shot_study(float(row["w"]), shots=int(row["shots"]))
            for key, value in replay.items():
                if value is None:
                    self.assertEqual(row[key], "")
                else:
                    assert_allclose(value, float(row[key]), rtol=1e-8, atol=1e-12)

    def test_flux(self):
        root = Path(h.__file__).parent
        with (root/'horizon_flux.csv').open() as f:
            saved = list(csv.DictReader(f))
        with (root/'hawking.csv').open() as f:
            target = list(csv.DictReader(f))
        self.assertEqual(len(saved), 30)
        for row, old, computed in zip(saved, target, h.flux_scan(), strict=True):
            for key, value in computed.items():
                assert_allclose(value, float(row[key]), atol=1e-12, rtol=2e-8)
            assert_allclose(computed['power_reference'], float(old["power"]), rtol=1e-12)
            self.assertLessEqual(computed['n_vqe'], computed['n_unbounded']+2e-14)
            self.assertAlmostEqual(computed["power"], computed["number"]*computed["w"])
