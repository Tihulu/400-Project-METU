"""Numerical checks of signs, projection, branch recovery, and band storage."""
import unittest
from modal import *
from operators import nodes,radial
from witness import envelope
from scipy.special import roots_gegenbauer,eval_gegenbauer
from numpy.polynomial import chebyshev as ch

class Checks(unittest.TestCase):
    def test_denominators(self):
        for sg in (-1,1):
            z=.44-.09j if sg==1 else .54-.09j
            for tilt in (.50,.85):
                a=.35
                u=angular(z,a,Q,-1,sg,13)
                x,D=nodes(17)
                A,B,C=[np.polynomial.polynomial.polyval(x,c) for c in poly(z,a,u,tilt)]
                T=A[:,None]*(D@D)+B[:,None]*D+np.diag(C)
                T/=np.linalg.norm(T,axis=1)[:,None]
                R=radial(z,a,Q,-1,u,17,tilt)
                # Equivalent operators after row unit phases. Compare each actual row.
                phase=np.sum(T.conj()*R,axis=1)
                np.testing.assert_allclose(T*phase[:,None],R,atol=2e-11)
                np.testing.assert_allclose(abs(phase),1.,atol=2e-12)

    def test_projection(self):
        n=22;a=.45;z=.54-.09j
        u=angular(z,a,Q,-1,-1,13)
        x,w=roots_gegenbauer(n+8,2)
        U=np.stack([eval_gegenbauer(k,2,x) for k in range(n)])
        V=U*w/np.sum(U*U*w,axis=1)[:,None]
        A,B,C=[np.polynomial.polynomial.polyval(x,c) for c in poly(z,a,u)]
        E=np.eye(n)
        T=ch.chebval(x,E).T
        D=ch.chebval(x,ch.chebder(E,m=1)).T
        DD=ch.chebval(x,ch.chebder(E,m=2)).T
        projected=V@(A[:,None]*DD+B[:,None]*D+C[:,None]*T)
        projected/=np.linalg.norm(projected,axis=1)[:,None]
        np.testing.assert_allclose(projected,mat(z,a,u,n),atol=1.e-11)

    def test_banded(self):
        n=32
        z=.44-.09j;a=.30;sg=1
        lam=angular(z,a,Q,-1,sg,13)
        T=mat(z,a,lam,n);R=T[0].copy()
        i,j=np.nonzero(T)
        self.assertTrue((i-j<=LOW).all() and (j-i<=UP).all())
        T[0]=0;T[0,0]=1
        self.assertAlmostEqual(R@np.linalg.solve(T,np.eye(n)[:,0]),residual(z,a,sg,n),places=11)

    def test_root_check(self):
        d=pd.read_csv(DATA/'modal_roots.csv')
        self.assertEqual(len(d),144)
        self.assertTrue(d.success.all())
        self.assertLess(d[d.n>=32].zerr.max(),1e-10)
        for b in (-1,1):
            z,ok,res,k=solve(.44-.09j if b==1 else .54-.09j,.4,b,32)
            self.assertTrue(ok)
            self.assertLess(abs(z-refs()[.4,b][0]),1e-10)

    def test_witness(self):
        for sg in (-1,1):
            z,u=refs()[.4,sg]
            n=128
            T=mat(z,.4,u,n)
            V=envelope(n)
            np.testing.assert_allclose(V.T@V,np.eye(2),atol=1e-12)
            self.assertLessEqual(np.linalg.svd(T,compute_uv=False)[-2],np.linalg.norm(T@V,2))
if __name__=='__main__':unittest.main(verbosity=2)
