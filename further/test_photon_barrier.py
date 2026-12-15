# SPDX-License-Identifier: AGPL-3.0-only
"""Unit, normalization and convergence checks for primary photons."""
import unittest

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import simpson

if __package__:
    from . import photon_barrier as pb
else:
    import photon_barrier as pb


class TestPhotonBarrier(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = np.genfromtxt(pb.TABLE, delimiter=',', names=True)

    def test_flux_and_bound(self):
        # Boonserm & Visser Eq. (10) for s=1 is sech²[l(l+1)/(4w)].
        w = self.rows['w']
        assert_allclose(w, pb.grid(), rtol=6e-13, atol=0)
        self.assertTrue(np.all((self.rows['flux_error'] >= 0)
                               & (self.rows['flux_error'] < 1e-8)))
        total = np.zeros_like(w)
        for ell in range(1, pb.LMAX+1):
            t = self.rows[f'T{ell}']
            a = np.exp(-ell*(ell+1)/(2*w))
            bound = 4*a/(1+a)**2
            self.assertTrue(np.all((t > 0) & (t <= 1) & (t >= bound)))
            total += (2*ell+1)*t
        assert_allclose(pb.weight(w), total, rtol=3e-12, atol=0)

    def test_dipole_limit(self):
        # Crispino et al. Eq. (25) follows from T_1 ~ 64 w^4/9.
        ratios = []
        for w in (1e-3, 1e-4, 1e-5):
            trans, _ = pb.modes(w, lmax=2)
            ratios.append(trans[0]/(64*w**4/9))
            self.assertLess(trans[1]/trans[0], 2e-8)
        self.assertGreater(ratios[0], ratios[1])
        self.assertGreater(ratios[1], ratios[2])
        self.assertAlmostEqual(ratios[2], 1, delta=7e-5)
        self.assertAlmostEqual(pb.weight(pb.LOW)/(64*pb.LOW**4/3),1,delta=.0007)

    def test_domain_and_multipoles(self):
        # Move both boundaries, tighten tolerances and add three partial waves.
        for w in (pb.LOW, .2, .5, 1., 2.):
            trans, residual = pb.modes(w, lmax=18, left=-40., phase=62.,
                                       order=25, rtol=2e-11)
            total = np.arange(3,39,2) @ trans
            self.assertLess(np.arange(33,39,2) @ trans[15:]/total, 1e-12)
            self.assertLess(residual.max(), 1e-8)
            assert_allclose(pb.weight(w), total, rtol=2e-8, atol=0)

    def test_off_grid(self):
        # Check log interpolation independently, including steep turn-ons.
        for w in (.000133, .01123, .0976, .246, .274, .454, .676, 1.244, 1.98):
            trans, _ = pb.modes(w)
            direct = np.arange(3,33,2) @ trans
            assert_allclose(pb.weight(w),direct,rtol=1.5e-3,atol=0)

    def test_photon_luminosity(self):
        # D. Page, https://arxiv.org/pdf/1301.4995#page=5, gives
        # M²P_gamma ≈ 0.000033638. Include both photon polarizations.
        w = self.rows['w']
        power = simpson(w*pb.weight(w)/(np.pi*np.expm1(8*np.pi*w)), x=w)
        assert_allclose(power, 3.3638e-5, rtol=5e-4, atol=0)
        # Integrate the same log-linear function used by the site.
        dense = np.linspace(pb.LOW, pb.HIGH, 20001)
        sampled = simpson(dense*pb.weight(dense)/(np.pi*np.expm1(8*np.pi*dense)), x=dense)
        assert_allclose(sampled, power, rtol=5e-4, atol=0)

    def test_domain(self):
        self.assertEqual(pb.weight(0),0)
        self.assertAlmostEqual(pb.weight(pb.LOW/2)/pb.weight(pb.LOW), 1/16)
        for w in (-.1, np.inf, np.nan, 2.01):
            with self.assertRaises(ValueError):
                pb.weight(w)
        with self.assertRaises(ValueError):
            pb.modes(.12, lmax=0)


if __name__ == '__main__':
    unittest.main()
