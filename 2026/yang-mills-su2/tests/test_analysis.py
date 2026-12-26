"""Unit checks on the proof constants and independent numerical constructions."""
import unittest
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from sympy import symbols, expand
import bound
import boxes
from cube_reference import cube


class Certificate(unittest.TestCase):
    def test_exact_endpoint(self):
        bound.endpoint_checks()
        self.assertAlmostEqual(bound.volume_bound(6.),13/3)
        self.assertIsNone(bound.volume_bound(5.999))
        self.assertIsNone(bound.volume_bound(8.,eta=2.))
        self.assertAlmostEqual(bound.volume_bound(10.,eta=2.),
                               np.sqrt(2.)*bound.volume_bound(10./np.sqrt(2.)))
        self.assertTrue(bound.method_obstructed(2))
        self.assertFalse(bound.method_obstructed(3))
        self.assertGreater(bound.minimum_norm(2),3)

    def test_coupling_inequality(self):
        s = symbols('s')
        self.assertEqual(expand((2*s+1)*(s*s+4*s+Q(3,4))-8*s*(s+1)
                                -(s-Q(1,2))**2*(2*s+3)),0)
        # Exact rationals. A check of the representation algebra over a sample.
        c=lambda n: Q(n*(n+2),4)
        for n in range(1,21):
            for m in range(1,21):
                probs = [(Q(t+1,(n+1)*(m+1)), (c(t)-c(n)-c(m))/2)
                         for t in range(abs(n-m),n+m+1,2)]
                cost=sum(p*abs(z) for p,z in probs)
                self.assertEqual(sum(p*z*z for p,z in probs),c(n)*c(m)/3)
                if n==1:
                    self.assertEqual(cost,c(m)/(m+1))
                self.assertLessEqual(cost, c(n)*(c(m)+Q(3*m,2)+Q(3,4))/6)

    def test_bipartite_trace(self):
        # Coefficient in U1 tensor conjugate(U2) tensor U3 tensor conjugate(U4).
        I=np.eye(2)
        B=np.outer(np.einsum('ab,cd->abcd',I,I),np.einsum('ad,bc->abcd',I,I))
        self.assertAlmostEqual(np.linalg.norm(B,ord='nuc'),4.)
        rng=np.random.default_rng(42)
        def su2():
            q=rng.normal(size=4)
            a,b,c,d=q/np.linalg.norm(q)
            return np.array([[a+1j*b,c+1j*d],[-c+1j*d,a-1j*b]])
        for _ in range(8):
            a,b,c,d=[su2() for i in range(4)]
            rep=np.kron(np.kron(a,b.conj()),np.kron(c,d.conj()))
            self.assertAlmostEqual(np.trace(B@rep),np.trace(a@b.conj().T@c@d.conj().T))

    def test_incidence(self):
        from collections import Counter
        _,faces,n=boxes.geometry((4,4,4))
        incident=[[mask for mask,_ in faces if (mask>>e)&1] for e in range(n)]
        self.assertEqual(max(map(len,incident)),4)
        counts=Counter()
        for e,ps in enumerate(incident):
            for p in ps:
                counts[e,'same']+=1
                for q,_ in faces:
                    if p==q or not p&q: continue
                    self.assertEqual((p&q).bit_count(),1)
                    if q>>e & 1: counts[e,'shared']+=1
                    else: counts[e,'other']+=2
        for key,cap in zip(('same','shared','other'),(4,12,72)):
            self.assertEqual(max(counts[e,key] for e in range(n)),cap)


class Lattice(unittest.TestCase):
    def test_basis_and_contractions(self):
        pair=boxes.SINGLET[4]
        self.assertTrue(np.allclose([[np.vdot(a,b) for a in pair] for b in pair],np.eye(2)))
        D,T=boxes.build((1,1,0))
        self.assertTrue(np.allclose(D,[0,3]))
        self.assertAlmostEqual(abs(T[0,1]),1.)
        D,T=boxes.build((2,1,1))
        self.assertEqual(len(D),868)
        self.assertEqual((T-T.T).nnz,0)
        self.assertAlmostEqual(boxes.solve(D,T,1.)[2],2.3642706757,places=8)
        D2,T2=boxes.build((1,2,1))
        self.assertAlmostEqual(boxes.solve(D2,T2,1.)[2],2.3642706757,places=8)

    def test_independent_cube(self):
        D,T=boxes.build((1,1,1))
        E,V=cube.operators(1)
        for x in [.5,1.,2.,4.,10.]:
            vals=np.linalg.eigvalsh(np.diag(D*x/2)-T.toarray()/x)
            other=np.linalg.eigvalsh(np.diag(E*x)-V.toarray()/x)
            self.assertTrue(np.allclose(vals,other,rtol=0.,atol=2e-12))

    def test_boxes_table(self):
        data = np.genfromtxt(Path(__file__).resolve().parents[1]/'data'/'boxes.csv',
                            delimiter=',',names=True,dtype=None,encoding='utf-8')
        self.assertEqual(len(data),30)
        self.assertLess(np.max(data['max_residual']),1e-8)
        self.assertTrue(np.allclose(data['E1']-data['E0'],data['a_gap']))


if __name__=='__main__':
    unittest.main()
