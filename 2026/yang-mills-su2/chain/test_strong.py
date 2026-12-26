"""Tests for the strip majorant and its exact arithmetic."""
from fractions import Fraction as Q
from itertools import product
from math import inf, nan, sqrt, nextafter
import unittest

if __package__:
    from . import strong
else:
    import strong


def cas(n):
    """n is twice the spin."""
    return Q(n*(n+2), 4)


def theta(n):
    return 8*cas(n)/(n+1)


class StripStrong(unittest.TestCase):
    def test_exact_endpoint(self):
        image, derivative = strong.endpoint_checks()
        self.assertEqual(image, (Q(11, 5000), Q(87, 40000), Q(257, 390000),
                                 Q(3971, 1040000)))
        self.assertEqual(derivative, (Q(87, 1250), Q(1071, 20000),
                                      Q(701, 48750), Q(6647, 520000)))
        self.assertEqual(1-min(d/r for d, r in zip(derivative, strong.RADII)),
                         Q(54173, 55575))
        self.assertEqual(strong.exact_bound(Q(10, 3)), Q(97, 40))

    def test_strip_incidence(self):
        # Enumerate the actual ordered square pairs, including end effects.
        for length in range(1, 10):
            faces = [{('V', i), ('V', i+1), ('U', i), ('L', i)}
                     for i in range(length)]
            maxima = {'V': [0, 0], 'H': [0, 0]}
            for link in set().union(*faces):
                axis = 'V' if link[0] == 'V' else 'H'
                m = n = 0
                for a, b in product(faces, repeat=2):
                    if link not in a | b or not a & b:
                        continue
                    if a == b:
                        m += 9
                        n += 9 * theta(2) / (4*cas(2))
                        continue
                    shared, = a & b
                    for middle in (0, 2):
                        anchor = middle if link == shared else 1
                        if anchor:
                            m += 3
                            n += 3 * theta(anchor) / (6*cas(1)+cas(middle))
                maxima[axis] = [max(m, maxima[axis][0]), max(n, maxima[axis][1])]
            for axis, expected in [('V', [48, 48*Q(33, 52)]),
                                   ('H', [33, 48*Q(127, 312)])]:
                self.assertTrue(all(x <= y for x, y in zip(maxima[axis], expected)))
                if length >= 4:
                    self.assertEqual(maxima[axis], expected)

    def test_gradient_channels(self):
        for j, k in product(range(1, 17), repeat=2):
            total = low = 0
            for t in range(abs(j-k), j+k+1, 2):
                prob = Q(t+1, (j+1)*(k+1))
                cost = prob * abs(cas(t)-cas(j)-cas(k))/2
                total += cost
                low += cost if t <= 1 else 0
            budget = cas(j)*theta(k)/6
            self.assertLessEqual(total, budget)
            self.assertLessEqual(2*low, budget)
            self.assertLessEqual(low+Q(32, 39)*(total-low), strong.BETA*budget)
            if j >= 2:
                self.assertLessEqual(2*total**2, budget**2)
                if k == 1:
                    self.assertLessEqual(3*total, 2*budget)
            else:
                self.assertEqual(total, budget)

    def test_local_gauss_count(self):
        # Each bivalent boundary is represented by setting one rail spin to zero.
        for left, right in product(range(10), repeat=2):
            for rung in range(abs(left-right), left+right+1, 2):
                if rung == 1:
                    self.assertGreaterEqual(cas(left)+cas(right), cas(rung))
        _, _, b, c = strong.RADII
        self.assertGreaterEqual(3*strong.BETA/4, Q(2, 3))
        self.assertGreaterEqual(2*(strong.BETA*(b+c)/2)**2, b*b)

    def test_rescaled_radius_and_gap(self):
        for ratio in [Q(1), Q(99, 100), Q(2, 3), Q(1, 10), Q(1, 10000)]:
            radius = ratio**2
            for cap, (C, L, D) in zip(strong.RADII, strong.majorant(ratio*strong.A_MAX)):
                self.assertLess(C+L*radius+D*radius**2, cap*radius)
                self.assertLess(L+2*D*radius, cap)
        for x in [Q(10, 3), Q(7, 2), Q(4), Q(6), Q(100)]:
            exact = strong.exact_bound(x)
            self.assertGreaterEqual(exact, x*strong.SLOPE)
            self.assertEqual(strong.exact_bound(3*x, 9), 3*exact)
            self.assertAlmostEqual(strong.bound(x), float(exact))
            self.assertAlmostEqual(strong.bound(float(x)*sqrt(2), 2),
                                   float(exact)*sqrt(2))

    def test_domain(self):
        self.assertIsNone(strong.exact_bound(Q(10, 3)-Q(1, 10**8)))
        self.assertIsNone(strong.bound(nextafter(10/3, 0)))
        self.assertIsNone(strong.bound(4, eta=2))
        for value in (0, -1, inf, nan):
            with self.assertRaises(ValueError):
                strong.bound(value)
            with self.assertRaises(ValueError):
                strong.bound(4, value)
        with self.assertRaises(ValueError):
            strong.exact_bound(Q(0))


if __name__ == '__main__':
    unittest.main()
