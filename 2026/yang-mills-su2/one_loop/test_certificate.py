"""Standard-library checks. Run python -m unittest -v in this directory."""
from fractions import Fraction as Q
import csv
from math import factorial, comb
from pathlib import Path
import unittest
from certificate import (bernstein, ratio_range, verify, certify, apply_h,
                         outward, mul, derivative)
from cover import cells, enclose

HERE=Path(__file__).parent

class OneLoop(unittest.TestCase):
    def test_bernstein_identity(self):
        a=[5,-3,9,2,-1]
        for d in (4,7):
            b=bernstein(a,d)
            for t in (Q(0),Q(1,4),Q(1,3),Q(4,5),Q(1)):
                expected=sum(c*(2*t-1)**i for i,c in enumerate(a))
                actual=sum(c*comb(d,i)*t**i*(1-t)**(d-i)
                           for i,c in enumerate(b))/factorial(d)
                self.assertEqual(expected,actual)
        self.assertEqual(ratio_range([-1,2],[1]),(-3,1))
        with self.assertRaises(ArithmeticError):
            ratio_range([1],[1,2])

    def test_electric_reference(self):
        # phi=1 gives G=free operator, z=1, reference gap 3x/2 exactly.
        for x in (Q(1,8),Q(1),Q(5,2),Q(8)):
            gap=3*x/2
            self.assertEqual(verify(x,[1],[0,1]),
                             (-2/x,2/x,gap,gap,gap-4/x,gap+4/x))
            # h at x=p/q, scaled by 2pq, applied to U_1(y)=2y.
            p,q=x.numerator,x.denominator
            self.assertEqual(apply_h([0,2],x),[0,6*p*p,-8*q*q])
        with self.assertRaises(ArithmeticError):
            verify(Q(1),[1],[0,-1])

    def test_table(self):
        with (HERE/'certificate.csv').open() as f:
            rows=list(csv.reader(f))[1:]
        self.assertEqual(len(rows),8)
        for x,degree,bits,*numbers in rows:
            a,b,c,d,l,h=certify(x,int(degree),int(bits))
            self.assertEqual(numbers,[outward(a),outward(b,True),outward(b-a,True),
                                      outward(c),outward(d,True),outward(l),outward(h,True)])
            self.assertTrue(2<l<=h and h-l<Q(1,10**12))

    def test_coverage(self):
        with (HERE/'cover.csv').open() as f:
            rows=list(csv.reader(f))[1:]
        self.assertEqual(len(rows),112)
        prev=Q(2,5)
        for (l,r),row in zip(cells(),rows,strict=True):
            self.assertEqual(row,list(map(str,[l,r,(l+r)/2,*enclose(l,r)])))
            self.assertEqual(l,prev)
            self.assertGreater(r,l)
            b=(l+r)/2
            anchor=Q(row[-2])
            self.assertGreaterEqual((b*anchor-4*(r*r-b*b))/r,Q(row[-1]))
            self.assertGreaterEqual(Q(row[-1]),2)
            prev=r
        self.assertEqual(prev,8)
        self.assertGreater(3*Q(5,2)/2-4/Q(5,2),2)

    def test_weak_trial(self):
        # On z in [0,1] with t=sqrt(8) z, the trial up to scale is z(1-z²)^4.
        f=[0,1,0,-4,0,6,0,-4,0,1]
        def moment(a,k=0):
            return sum(Q(c,i+1+k) for i,c in enumerate(mul(a,a)))
        kinetic=moment(derivative(f))/(16*moment(f))
        potential=8*moment(f,2)/moment(f)
        self.assertEqual(kinetic,Q(57,56))
        self.assertEqual(potential,Q(8,7))
        # 3 < pi < 22/7, sqrt(2) < 17/12.
        self.assertGreater(Q(17,12)**2,2)
        self.assertGreaterEqual(8*(2-Q(17,12)),Q(14,3))
        self.assertGreater(14/Q(22,7)-Q(1,4)-kinetic-potential,2)

if __name__=='__main__':
    unittest.main()
