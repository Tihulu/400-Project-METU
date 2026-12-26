"""Exact endpoint identities, sampled angular momenta, and public API."""
import math
import unittest
from fractions import Fraction as Q

import bound
import refined as ref


class RefinedCertificate(unittest.TestCase):
    def test_exact_endpoint(self):
        self.assertEqual(ref.endpoint_checks(),
                         (Q(14058505147, 3186916618392),
                          Q(4010371, 65482794), Q(66709, 11388312)))
        self.assertEqual(ref.majorant(Q(512, 529)),
                         (Q(57344, 279841), Q(40659058688, 398364577299),
                          Q(6933952, 10913799)))

    def test_channel_bounds(self):
        # Spin labels are doubled to make the parity step explicit.
        c = lambda j: Q(j*(j+2), 4)
        for n in range(1, 21):
            for m in range(1, 21):
                theta = 8*c(m)/(m+1)
                budget = c(n)*theta/6
                full = low = Q(0)
                for t in range(abs(n-m), n+m+1, 2):
                    p = Q(t+1, (n+1)*(m+1))
                    term = p*abs(c(t)-c(n)-c(m))/2
                    full += term
                    if t <= 1:
                        low += term
                self.assertLessEqual(full, budget)
                self.assertLessEqual(low, budget/2)
                self.assertLessEqual(low+Q(32, 39)*(full-low), ref.BETA*budget)
                if n == 1:
                    self.assertEqual(full, budget)
                if m >= 2:
                    self.assertLessEqual(theta/(c(m)+Q(9*m, 4)), Q(32, 39))

    def test_domain(self):
        for x in [0., -1., math.inf, math.nan]:
            with self.assertRaises(ValueError):
                ref.refined_bound(x)
            with self.assertRaises(ValueError):
                ref.refined_bound(6., eta=x)
        self.assertIsNone(ref.refined_bound(math.nextafter(5.75, 0.)))
        self.assertIsNone(ref.refined_bound(8., 2))
        self.assertAlmostEqual(ref.refined_bound(5.75), 4.333839306807096)

    def test_root_and_normalization(self):
        for x in (5.75, 5.8, 6., 7., 8., 10., 16., 32.):
            gap = ref.refined_bound(x)
            self.assertGreater(gap, 13*x/18)
            if x >= 6:
                self.assertGreater(gap, bound.volume_bound(x))
            self.assertAlmostEqual(ref.refined_bound(x*math.sqrt(2), 2),
                                   math.sqrt(2)*gap)
            A = 32/x**2
            B, C, L = ref.majorant(A)
            r = (3-A-ref.K*B-2*gap/x)/ref.BETA
            self.assertTrue(0 <= r <= .5)
            self.assertLess(L+2*ref.BETA*r/3, 1)
            self.assertAlmostEqual(C+L*r+ref.BETA*r*r/3, r, places=13)


if __name__ == '__main__':
    unittest.main()
