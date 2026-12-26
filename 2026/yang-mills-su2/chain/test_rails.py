"""Independent reverse LDL audit, analytic margins and negative tests."""
import unittest
from fractions import Fraction as Q
from chain import rails


def inertia(x, q, ell, threshold):
    """Recompute using the full angular index and backward pivots."""
    t = q*x*x/2
    last = 31+ell
    if q < 1 and t*(last+1)*(last+3) <= threshold:
        raise ArithmeticError('unseparated tail')
    pivot = 2+t*last*(last+2)-threshold-int(q < 1)
    signs = [pivot]
    for k in reversed(range(ell, last)):
        hopping_sq = 1-Q(ell*(ell+1), (k+1)*(k+2))
        pivot = 2+t*k*(k+2)-threshold-hopping_sq/pivot
        signs.append(pivot)
    if 0 in signs:
        raise ArithmeticError('singular pivot')
    return sum(p < 0 for p in signs)


class RailTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = rails.read()

    def test_reverse_audit(self):
        previous = Q(1, 16)
        for x, y, n, a, b, c, i, j, k, v, g3, g4, gmax in self.rows:
            self.assertEqual(previous, x)
            self.assertLess(x, y)
            previous = y
            for q, r, s, t in ((Q(3,4), a,b,c), (Q(1,2), i,j,k)):
                self.assertEqual([inertia(x,q,ell,en) for ell,en in
                                  ((0,r),(0,s),(1,t))], [0,1,0])
            self.assertEqual(inertia(y,1,0,v), 1)
            for size in range(3, int(n)+1):
                # Explicitly count products with one radial or two angular sites.
                m = size-2
                costs = [a+b+m*i, 2*a+j+(m-1)*i, 2*c+m*i, a+c+k+(m-1)*i]
                if m >= 2:
                    costs.append(2*a+2*k+(m-2)*i)
                floor = (min(costs)-size*v)/y
                self.assertGreaterEqual(floor, Q(3,4) if size == 3 else Q(1,8))
                for at, claim in [(3,g3),(4,g4),(n,gmax)]:
                    if size == at:
                        self.assertEqual(claim, floor)
        self.assertEqual(previous, Q(10,3))

    def test_cells(self):
        self.assertEqual(rails.verify(self.rows),
                         (215, (Q(539063,717824), Q(199907,1435648), Q(725681,5734400))))
        self.assertEqual([(l,n) for k,(l,u,n,*_) in enumerate(self.rows)
                          if not k or self.rows[k-1][2] != n], list(rails.STEPS))

    def test_damage(self):
        for field, value in [(0,0),(2,5),(3,10),(5,10),(7,10),(9,0),(10,3)]:
            first = list(self.rows[0])
            first[field] = value
            with self.assertRaises(ArithmeticError):
                rails.verify([tuple(first)] + self.rows[1:])
        with self.assertRaises(ArithmeticError):
            rails.verify(self.rows[:-1])

    def test_weak_cost(self):
        for ell in (0,1):
            self.assertEqual(Q(ell*(ell+2),2)-Q(3*(2*ell+3)**2,32), -Q(27,32))
        self.assertEqual(-Q(51,16)+Q(7,12)+Q(27,32), -Q(169,96))
        self.assertGreater(rails.short_tail(3), Q(3,4))
        self.assertGreater(rails.short_tail(4), Q(1,8))
        with self.assertRaises(ValueError):
            rails.short_tail(5)

    def test_obstruction(self):
        # Bound the asymptotic vacuum from below and the trial from above.
        root3, root32 = Q(173205,100000), Q(122475,100000)
        self.assertLess(root3**2, 3)
        self.assertGreater(root32**2, Q(3,2))
        slope = 3*(1+root3)/4-Q(3,2)
        self.assertGreater(slope, 0)
        self.assertGreater(5*slope+1-3*root32, Q(7,100))


if __name__ == '__main__':
    unittest.main()
