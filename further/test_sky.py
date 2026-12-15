# SPDX-License-Identifier: AGPL-3.0-only
"""Cross-check the primary photon calculation in observed energy and redshift."""
import csv
import unittest

import numpy as np
from numpy.testing import assert_allclose

if __package__:
    from . import sky
else:
    import sky


class TestSky(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x, cls.g = np.polynomial.legendre.leggauss(128)
        cls.rows = sky.compare()

    def test_units_and_temperature(self):
        # Independent reference scales in K, MeV s, s^-1 and kg m^-3.
        assert_allclose(sky.temperature(sky.SOLAR_KG), 6.17026e-8, rtol=2e-6)
        assert_allclose(sky.HBAR_MEV_S, 6.58212e-22, rtol=2e-6)
        assert_allclose(sky.H0, 2.184285e-18, rtol=2e-6)
        assert_allclose(sky.RHO_DM, 2.261207e-27, rtol=2e-6)
        kt = sky.K_MEV_K*sky.temperature(1e12)
        assert_allclose(kt, 10.57261, rtol=2e-6)
        energy = np.array([0., 1., 30., 1000.])
        assert_allclose(8*np.pi*sky.w(1e12, energy), energy/kt, rtol=1e-14)
        # For a thin shell I/Q -> c (rho_DM/M) dz / (4 pi H0) in cm^-2 sr^-1.
        shell = sky.intensity(1e12, 42., zmax=1e-7)/sky.photon_rate(1e12, 42.)
        assert_allclose(shell, 2.469686e-25, rtol=2e-6)

    def test_photon_count_and_cutoff(self):
        b = sky.w(1e12, 1.)
        w = np.array([.2, 2., 2.2])
        per_pol = np.r_[sky.photon_barrier.weight(w[:2]), 27*w[2]**2]
        rate = 2*per_pol/(2*np.pi*sky.HBAR_MEV_S*np.expm1(8*np.pi*w))
        assert_allclose(sky.photon_rate(1e12, w/b), rate, rtol=1e-12)
        kt = sky.K_MEV_K*sky.temperature(1e12)
        rates = sky.photon_rate(1e12, kt*np.array([0, 99.999, 100.001, 1e5]))
        self.assertGreater(rates[1], 0.)
        np.testing.assert_array_equal(rates[[0, 2, 3]], 0.)

    def test_integrate_observed_energy(self):
        # Compare against a direct two-dimensional integral for each bin.
        # E_em = (1+z) E_obs. Clip each axis at 100 kT to resolve the
        # tiny part of the 500–1000 MeV bin still in numerical range.
        mass = 2e12
        cutoff = 100*sky.K_MEV_K*sky.temperature(mass)
        for row in self.rows:
            lo, hi = row['lo'], min(row['hi'], cutoff)
            with self.subTest(lo=lo):
                if lo >= hi:
                    self.assertEqual(row['support'], 0)
                    self.assertEqual(row['model'], 0.)
                    self.assertTrue(np.isinf(row['match']))
                    continue
                self.assertEqual(row['support'], 1)
                energy = lo + (hi-lo)*(1+self.x)/2
                direct = [sky.intensity(mass, e, 1e-7, min(5., cutoff/e-1),
                                        order=128) for e in energy]
                integral = (hi-lo)*(self.g @ direct)/2
                assert_allclose(row['model'], integral, rtol=5e-6, atol=0)

    def test_circuit_window(self):
        # In this bin, w=0.60 cuts through the energy-redshift domain.
        # Integrate directly with a moving limit z <= E_max/E - 1.
        mass, lo, hi = 2e12, 70., 100.
        limit = .60/sky.w(mass, 1.)
        energy = lo + (limit-lo)*(1+self.x[:, None])/2
        zmax = limit/energy - 1
        z = zmax*(1+self.x)/2
        w = sky.w(mass, energy*(1+z))
        hubble = sky.H0*np.sqrt(.315*(1+z)**3 + .685)
        norm = sky.C*sky.RHO_DM*1e-4/(4*np.pi*mass)
        factor = norm*sky.photon_barrier.weight(w)/(np.pi*sky.HBAR_MEV_S*hubble)
        weights = factor*zmax*(limit-lo)/4

        # Transfer only the occupations. The older tables also contain
        # scalar-field transmission data that do not apply to photons.
        v = np.genfromtxt(sky.HERE/'horizon_flux.csv', names=True, delimiter=',')
        s = np.genfromtxt(sky.HERE/'field_shots.csv', names=True, delimiter=',')
        s = s[(s['shots'] == 4096) & (s['error'] == 0)]
        occupations = [1/np.expm1(8*np.pi*w),
                       np.exp(np.interp(w, v['w'], np.log(v['n_vqe']))),
                       np.interp(w, s['w'], s['mean'])]
        direct = [self.g @ (weights*n) @ self.g for n in occupations]
        full, *curves = sky.band(mass, lo, hi)
        self.assertGreater(full, curves[0])
        assert_allclose(curves, direct, rtol=5e-6, atol=0)

    def test_scaling(self):
        # Hold M E fixed. Doubling M halves the number density and
        # the bin width, with no change in a single hole's dN/(dt dE).
        assert_allclose(sky.photon_rate(1e12, 80), sky.photon_rate(2e12, 40))
        assert_allclose(sky.intensity(1e12, 80), 2*sky.intensity(2e12, 40))
        base = sky.band(2e12, 30, 50)
        assert_allclose(sky.band(1e12, 60, 100), 4*base, rtol=1e-12)
        assert_allclose(sky.band(2e12, 30, 50, 1e-7), 1e-7*base, rtol=1e-12)

    def test_bin_additivity(self):
        # Vary the mass, redshift range and quadrature order while
        # splitting at observed energies unrelated to the frequency grid.
        for mass, zmax in ((1e12, .5), (1.7e12, 10.)):
            edges = (30., 42., 89., 150.)
            pieces = [sky.band(mass, a, b, zmax=zmax, order=32)
                      for a, b in zip(edges, edges[1:])]
            whole = sky.band(mass, 30, 150, zmax=zmax)
            assert_allclose(sum(pieces), whole, rtol=1e-10, atol=0)

    def test_coverage_and_fraction(self):
        full, shared, *_ = sky.band(1e12, 30, 50, zmax=1.)
        assert_allclose(full, shared, rtol=1e-12)
        # Below and above the circuit window the thermal model still emits.
        for lo, hi in ((.1, .2), (100, 150)):
            full, *curves = sky.band(2e12, lo, hi)
            self.assertGreater(full, 0)
            np.testing.assert_array_equal(curves, 0.)
        np.testing.assert_array_equal(sky.band(1e14, 30, 50), 0.)
        np.testing.assert_array_equal(sky.band(2e12, 30, 50, 0.), 0.)
        # Zero population does not imply a missing numerical prediction.
        empty = sky.compare(fraction=0.)[0]
        self.assertEqual(empty['support'], 1)
        self.assertEqual(empty['model'], 0.)
        assert_allclose(empty['match'], self.rows[0]['match'])
        self.assertGreater(self.rows[4]['match'], 1.)  # No clipping to f <= 1.
        for row in self.rows:
            if row['support']:
                assert_allclose(row['ratio']*row['match'], row['fraction'])

    def test_egret_table(self):
        # Strong, Moskalenko & Reimer, astro-ph/0405441, Table 2, rows
        # 1–10. Integrated intensities are in 10^-6 cm^-2 s^-1 sr^-1.
        edges = [30, 50, 70, 100, 150, 300, 500, 1000, 2000, 4000, 10000]
        expected = dict(observed=[16.8, 10.6, 6.66, 4.48, 3.92, 1.2, .76, .32, .24, .117],
                        stat=[.66, .19, .10, .07, .06, .04, .04, .03, .02, .02],
                        allsky=[16, 10.4, 6.7, 4.6, 4.2, 1.39, .93, .39, .30, .13],
                        allsky_stat=[.48, .13, .065, .045, .040, .025, .023, .018, .014, .010])
        for key, values in expected.items():
            assert_allclose([r[key]*1e6 for r in self.rows], values, rtol=1e-13)
        for i, row in enumerate(self.rows):
            self.assertEqual([row['lo'], row['hi']], edges[i:i+2])
            self.assertEqual(row['sys_frac'], ([.30, .15]+[.10]*8)[i])
            sigma = np.hypot(row['stat'], row['observed']*row['sys_frac'])
            assert_allclose(row['sigma'], sigma)

    def test_stored_vs_regenerated(self):
        with (sky.HERE/'sky.csv').open(encoding='ascii') as f:
            saved = list(csv.DictReader(f))
        self.assertEqual(len(saved), len(self.rows))
        for row, fresh in zip(saved, self.rows):
            self.assertEqual(row.keys(), fresh.keys())
            for key, value in fresh.items():
                with self.subTest(lo=row['lo'], field=key):
                    if key == 'match' and not fresh['support']:
                        self.assertEqual(row[key], '')
                    else:
                        assert_allclose(float(row[key]), value, rtol=2e-11, atol=0)

    def test_invalid_inputs(self):
        for bad in (-1, np.inf, np.nan):
            with self.assertRaises(ValueError):
                sky.temperature(bad)
            with self.assertRaises(ValueError):
                sky.photon_rate(1e12, [30., bad])
        with self.assertRaises(ValueError):
            sky.temperature(0)
        for args in ((1e11, 30, 50), (1e15, 30, 50), (1e12, 0, 50),
                     (1e12, 50, 50), (1e12, 50, 30), (1e12, 30, np.inf)):
            with self.assertRaises(ValueError):
                sky.band(*args)
        for key, values in [('zmax', (0., 11., np.nan)), ('fraction', (-.1, 1.1, np.nan)),
                            ('order', (3, 257, 16.5))]:
            for value in values:
                with self.assertRaises(ValueError):
                    sky.compare(**{key: value})


if __name__ == '__main__':
    unittest.main()
