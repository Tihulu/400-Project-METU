"""Small exact checks from Haar integration. Run with python -m unittest -v."""
import unittest
from itertools import permutations
import numpy as np
if __package__:
    from . import cube
else:
    import cube

class TestCube(unittest.TestCase):
    def test_graph(self):
        self.assertEqual(len(set(cube.EDGES)),12)
        self.assertEqual(len(cube.FACES),6)
        for n,size in ((1,32),(2,1013),(3,14879)):
            rows = cube.states(n)
            self.assertEqual(len(rows),size)
            for legs in cube.LEGS:
                a,b,c = rows[:,legs].T
                self.assertTrue(np.all((abs(a-b)<=c)&(a+b>=c)&((a+b+c)%2==0)))

    def test_haar(self):
        rows = cube.states(2)
        vac = np.zeros(len(rows))
        vac[0] = 1
        faces = [cube.face_matrix(2,rows,f) for f in cube.FACES]
        interior = rows.max(axis=1)<2
        # The projected operators commute on states from which the first
        # operation cannot leave the cutoff.
        for A,B in permutations(faces,2):
            self.assertLess(abs((A@B-B@A)[:,interior]).max(),1e-12)
            self.assertAlmostEqual(np.linalg.norm(A@B@vac),1.)
        w = vac
        for A in faces:
            w = A@w
            self.assertAlmostEqual(np.linalg.norm(A@vac),1.)
            self.assertAlmostEqual(np.linalg.norm(A@A@vac),2**0.5)
            self.assertAlmostEqual(vac@(A@vac),0.)
        # Each of the 12 Haar integrations contributes 1/2 and each vertex
        # contributes a factor 2 to the closed surface of six characters.
        self.assertAlmostEqual(w[0],2.**(8-12))

    def test_electric_and_variational(self):
        r1,r2 = cube.states(1),cube.states(2)
        A,B = cube.operators(1),cube.operators(2)
        self.assertAlmostEqual(np.sort(A[0])[1],1.5)
        self.assertAlmostEqual(np.linalg.norm(A[1].toarray()[:,0]),6**0.5)
        mask = r2.max(axis=1)<2
        np.testing.assert_array_equal(r1,r2[mask])
        np.testing.assert_allclose(A[1].toarray(),B[1][mask,:][:,mask].toarray(),atol=1e-13)
        for x in (0.5,1.,2.,4.):
            a,b = cube.spectrum(A,x),cube.spectrum(B,x)
            ref = np.linalg.eigvalsh(np.diag(x*A[0])-A[1].toarray()/x)
            np.testing.assert_allclose([a['e0'],a['e1']],ref[:2],atol=1e-11)
            for k in ('e0','e1'):
                self.assertLessEqual(b[k],a[k]+1e-10)
            if x>=2:
                self.assertGreater(a['gap'],cube.analytic_bound(x))
                self.assertGreater(b['gap'],cube.analytic_bound(x))
        self.assertGreater(cube.analytic_bound(2.),0.44139)

if __name__=='__main__':
    unittest.main()
