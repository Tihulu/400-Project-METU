"""Cross-checks for the spin-network implementation."""
import csv
from itertools import product
from pathlib import Path
import unittest

import numpy as np
from sympy.physics.wigner import clebsch_gordan
from strip import states, dimension, operators, cg, fuse, levels


class StripTests(unittest.TestCase):
    def test_fundamental_clebsch_gordan(self):
        for j in range(7):
            for m in range(-j, j+1, 2):
                for f in (-1, 1):
                    for J in fuse(j,1,7):
                        ref = clebsch_gordan(j/2, .5, J/2, m/2, f/2, (m+f)/2)
                        self.assertAlmostEqual(cg(j,m,f,J),float(ref),places=14)

    def test_one_loop_character_recursion(self):
        # chi_{1/2} chi_j = chi_{j+1/2} + chi_{j-1/2}
        cap = 7
        c, b = operators(1,cap)
        labels = np.arange(cap+1)
        np.testing.assert_array_equal(c, labels*(labels+2))
        up = np.diag(np.ones(cap),1)
        np.testing.assert_allclose(b.toarray(), up+up.T, atol=1e-14)
        c,b = operators(1,1)
        for x in (.25, 1., 4.):
            e,_ = levels(c,b,x)
            self.assertAlmostEqual(e[1]-e[0], np.hypot(1.5*x, 2/x))

    def test_binary_limit(self):
        # At J=1/2 the physical bits are upper (also lower) horizontal
        # labels. The rungs are their XOR. Each occupied neighbor halves
        # the fundamental plaquette amplitude via a shared singlet.
        n = 6
        c,b = operators(n,1)
        basis = list(states(n,1))
        self.assertEqual(len(basis), 2**n)
        lookup = {u:i for i,(u,d,v) in enumerate(basis)}
        expected = np.zeros_like(b.toarray())
        for s in product((0,1), repeat=n):
            padded = (0,)+s+(0,)
            walls = tuple(a^b for a,b in zip(padded,padded[1:]))
            i = lookup[padded]
            self.assertEqual(basis[i], (padded,padded,walls))
            self.assertEqual(c[i], .75*(2*sum(s)+sum(walls)))
            for p in range(1,n+1):
                flipped = padded[:p]+(padded[p]^1,)+padded[p+1:]
                expected[lookup[flipped], i] = .5**(padded[p-1]+padded[p+1])
        np.testing.assert_allclose(b.toarray(), expected, atol=1e-14)

    def test_two_loop_closed_form(self):
        # Half-spin 6j reduction in the two-loop basis. Each state is
        # uniquely specified by the three vertical links j,r,k.
        cap = 4
        basis = [v for u,d,v in states(2,cap)]
        c,left = operators(2,cap,which=[0])
        expected = np.zeros_like(left.toarray())
        for i,(j,r,k) in enumerate(basis):
            s = (j+r+k)//2
            for z,(J,R,K) in enumerate(basis):
                if K != k or abs(J-j) != 1 or abs(R-r) != 1:
                    continue
                numerator = {(1,1):(s+2)*(s-k+1),
                             (-1,-1):(s+1)*(s-k),
                             (1,-1):(s-j)*(s-r+1),
                             (-1,1):(s-j+1)*(s-r)}[J-j,R-r]
                expected[i,z] = numerator/np.sqrt((j+1)*(J+1)*(r+1)*(R+1))
        np.testing.assert_allclose(left.toarray(), expected, atol=1e-14)

    def test_nested_projection_and_adjacent_loop_commutation(self):
        # Multiplication by traces commutes before projection, even for
        # shared links. One extra half-spin captures every intermediate.
        n, cap = 3, 2
        old = list(states(n,cap))
        self.assertEqual(len(old),dimension(n,cap))
        big = {s:i for i,s in enumerate(states(n,cap+1))}
        keep = [big[s] for s in old]
        c,b = operators(n,cap)
        C,B = operators(n,cap+1)
        np.testing.assert_array_equal(C[keep],c)
        np.testing.assert_allclose(B[keep,:][:,keep].toarray(),b.toarray(),atol=1e-14)
        _,l = operators(n,cap+1,which=[0])
        _,r = operators(n,cap+1,which=[1])
        comm = l@r-r@l
        self.assertGreater(abs(comm).max(),1e-3)  # cutoff affects edge of basis
        self.assertLess(abs(comm[keep,:][:,keep]).max(),1e-13)
        self.assertLessEqual(np.linalg.norm(b.toarray(),2),2*n+1e-12)

    def test_sparse_ritz(self):
        c,b = operators(3,3)
        for x in (.5, 2.):
            e,_ = levels(c,b,x)
            exact = np.linalg.eigvalsh(np.diag(c*x/2)-b.toarray()/x)[:2]
            np.testing.assert_allclose(e,exact,rtol=0.,atol=2e-11)

    def test_scan_table(self):
        from scan import GRID, X_VALUES
        expected = {(n,cap,x) for cap,lengths in GRID.items()
                    for n in lengths for x in X_VALUES}
        grouped = {}
        with Path(__file__).with_name('strip.csv').open() as f:
            for row in csv.DictReader(f):
                n,cap,x = int(row['plaquettes']),int(2*float(row['jmax'])),float(row['x'])
                expected.remove((n,cap,x))
                self.assertEqual(int(row['states']),dimension(n,cap))
                e0,e1 = float(row['aE0']),float(row['aE1'])
                self.assertAlmostEqual(e1-e0,float(row['aGap']))
                self.assertGreater(e1,e0)
                self.assertLess(max(float(row['residual0']),float(row['residual1'])),1e-8)
                grouped.setdefault((n,x),[]).append((cap,e0,e1))
        self.assertFalse(expected)
        # Interlacing applies to each eigenvalue separately, not to their gap.
        for points in grouped.values():
            points.sort()
            for (_,a,b),(_,c,d) in zip(points,points[1:]):
                self.assertLessEqual(c,a+1e-10)
                self.assertLessEqual(d,b+1e-10)


if __name__ == '__main__':
    unittest.main()
