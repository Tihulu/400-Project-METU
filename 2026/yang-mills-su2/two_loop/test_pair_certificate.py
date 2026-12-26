"""Verification and adversarial checks for the all-coupling comparison."""
from fractions import Fraction as Q
import unittest
import numpy as np
import sympy as sy
if __package__:
    from . import certify_pair as cp
else:
    import certify_pair as cp


class PairCertificate(unittest.TestCase):
    def test_full_cover(self):
        data = cp.read()
        self.assertEqual(cp.verify(data), (470, Q(6939653, 4112384)))
        self.assertEqual(cp.TARGET, Q(27, 16))
        self.assertEqual(data, list(cp.generate()))
        self.assertEqual((data[0][0], data[-1][1]), (Q(1, 8), 2))
        self.assertGreater(min(cp.analytic_checks()), cp.TARGET)

    def test_independent_reverse_inertia(self):
        if __package__:
            from . import recheck
        else:
            import recheck
        self.assertEqual(recheck.audit(), (470, Q(6939653, 4112384)))

    def test_malformed_witness(self):
        rows = cp.read()
        for bad in (rows[1:], rows[:-1], rows[:7] + rows[8:], rows[::-1]):
            with self.assertRaises(ArithmeticError):
                cp.verify(bad)
        for index, replace in [(2, 1), (3, 2), (4, 1), (5, 0), (6, 5)]:
            damaged = list(rows[0])
            damaged[index] = Q(replace)
            with self.assertRaises(ArithmeticError):
                cp.verify([damaged]+rows[1:])

    def test_sturm_signs(self):
        # Internal and final zeros must work without a division by a pivot.
        self.assertEqual(cp.count(([1, 1, 1], 1, [(1, 1)]*2), 1), 1)
        self.assertEqual(cp.count(([1, 1], 1, [(1, 1)]), 0), 0)
        self.assertEqual(cp.count(([1, 1], 1, [(1, 1)]), 2), 1)
        for x in [Q(1, 8), Q(13, 16), Q(2)]:
            for ell in (0, 1):
                for reduced in (True, False):
                    head = cp.jacobi(x, ell, reduced, 14)
                    diag, scale, weights = head
                    off = np.sqrt([a/b for a,b in weights])
                    dense = np.diag(np.asarray(diag)/scale)+np.diag(off, 1)+np.diag(off, -1)
                    spectrum = np.linalg.eigvalsh(dense)
                    for i in range(3):
                        a, b = cp.locate(head, i)
                        self.assertLessEqual(float(a), spectrum[i])
                        self.assertLess(spectrum[i], float(b))

    def test_jacobi_weights(self):
        # Use polynomial identities independent of the Sturm implementation.
        y = sy.Symbol('y')
        for ell in (0, 1):
            _, _, off = cp.jacobi(1, ell, True, 9)
            for n,(p,q) in enumerate(off):
                a = ell+1
                coeff = sy.Rational(n+1, n+a)
                reverse = sy.Rational(n+2*a, n+1+a)
                self.assertEqual(coeff*reverse, sy.Rational(p, q))
                self.assertLessEqual(p, q)
                residual = 2*y*sy.gegenbauer(n,a,y)-coeff*sy.gegenbauer(n+1,a,y)
                if n:
                    residual -= sy.Rational(n+2*a-1,n+a)*sy.gegenbauer(n-1,a,y)
                self.assertEqual(sy.expand(residual), 0)

    def test_weighted_divergence(self):
        a,b = sy.symbols('a b', real=True)
        A,B = 1-a*a, 1-b*b
        for power, factor in [(sy.Rational(1,2), (a-b)**2), (sy.Rational(3,2), 1)]:
            w = A**power*B**power*factor
            flux = sy.diff(A*w,a)+sy.diff(B*w,b)
            self.assertEqual(sy.simplify(flux/w+5*(a+b)), 0)
        op = lambda f: -A*f.diff(a,2)+3*a*f.diff(a)-B*f.diff(b,2)+3*b*f.diff(b)
        self.assertEqual(sy.expand(op(a-b)-3*(a-b)), 0)

    def test_analytic_algebra(self):
        x,m = sy.symbols('x m', positive=True)
        r = sy.sqrt(3)/2
        z = x*r
        trial = 3*sy.sqrt(2)/4+(2/x-3*sy.sqrt(2)/4)*6*x/(8*sy.sqrt(2)+x)
        self.assertEqual(sy.simplify(trial-3/sy.sqrt(2)+21*x/(4*(8+x/sy.sqrt(2)))),0)
        A = r*r/2*(3+25*m*m/(2*(1-m*m)))+sy.Rational(7,6)
        self.assertEqual(sy.simplify(16*A*(1-m)-(110+115*m*m)/(3*(1+m))), 0)
        self.assertEqual(sy.simplify(1/(1-m*m)-1/(2*(1-m))-sy.Rational(1,4)
                                     -(1-m)/(4*(1+m))), 0)
        self.assertEqual(sy.simplify(r*(-51*z/16)+7*x/6+235*x/192), 0)
        self.assertEqual(sy.simplify(r*(3*z/2-16/(25*z**3))-9*x/8+64/(75*x**3)), 0)


if __name__ == '__main__':
    unittest.main()
