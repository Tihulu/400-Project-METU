"""Statistical and reproducibility checks for the same-point variance audit."""
from pathlib import Path
import csv
from math import comb
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gates import variance_audit as va
from adaptive_search import allocate
from optimize import init
import numpy as np


class VarianceChecks(unittest.TestCase):
    def test_variance_estimator_and_scaling(self):
        # Exhaustive finite-binomial check, separate from scientific measurements.
        for n in (2,9,24):
            for p in (0.,.001,.3,.5,1.):
                estimate=sum(comb(n,k)*p**k*(1-p)**(n-k)*k*(n-k)/(n*(n-1))
                             for k in range(n+1))
                self.assertAlmostEqual(estimate,p*(1-p))
        actual=np.full(8,va.Q)
        actual[0]+=400
        actual[4]-=400
        geo=np.roll(actual,1)
        w=np.arange(1.,9.)
        hist=[(k,n) for j,n in enumerate(actual) for k in (3+j,20-j)]
        # Build a non-diagonal matrix with known squared column norms.
        O=np.linalg.qr(np.random.default_rng(16).normal(size=(8,8)))[0]
        M=O@np.diag(np.sqrt(w))
        variances=[]
        for j in range(8):
            pair=hist[2*j:2*j+2]
            variances.append(sum((k/n)*(1-k/n)*n/(n-1.) for k,n in pair))
        for i in (1,4,9):
            V=M*.53/(1+.38*i)
            with patch.object(va,'geometry',return_value=(w,geo)):
                result=va.assess(None,i,hist)
            for value,N in zip(result[:3],(actual,geo,va.UNIFORM)):
                covariance=V@np.diag(variances/N)@V.T
                self.assertAlmostEqual(value,np.trace(covariance),delta=1e-16)
            self.assertAlmostEqual(result[3],800/(8*va.Q))
            self.assertAlmostEqual(result[4],400/(8*va.Q))

    def test_geometry_reproduces_flat_policy(self):
        for mode in va.START:
            x=init(mode)
            for i in (1,5,9):
                sizes=va.geometry(x,i)[1]
                flat=allocate('adaptive',x,i,[(va.Q//2,va.Q)]*16)
                np.testing.assert_array_equal(sizes,flat)
                np.testing.assert_array_equal(sizes,allocate("geometry",x,i,None))
                self.assertEqual(sum(sizes),8*va.Q)
                self.assertGreaterEqual(min(sizes),va.MINIMUM)

    def test_whole_path_bootstrap(self):
        # Constant ratios must survive resampling, even with unequal path totals.
        paths=[[3.*j,2.*j,6.*j,0.,0.] for j in (1,100,1000,1234)]
        d=va.summary(('compact',221,.001,.01),paths)
        for label,ratio in [('adaptive_vs_geometry',1.5),('adaptive_vs_uniform',.5),
                            ('geometry_vs_uniform',1/3)]:
            for suffix in ('','_low','_high'):
                self.assertAlmostEqual(d[label+suffix],ratio)

    def test_archive(self):
        with (va.HERE/'variance_audit.csv').open() as f:
            records=list(csv.DictReader(f))
        self.assertEqual(len(records),8)
        result=va.audit()
        for r,t in zip(records,result,strict=True):
            self.assertEqual(int(r['n_runs']),20)
            self.assertEqual(int(r['n_steps']),180)
            self.assertEqual(set(r),set(t))
            for k,v in t.items():
                if isinstance(v,str):
                    self.assertEqual(r[k],v)
                else:
                    np.testing.assert_allclose(float(r[k]),v,rtol=2e-8,atol=2e-10)
            for label,a,b in [('adaptive_vs_uniform','adaptive','uniform'),
                              ('adaptive_vs_geometry','adaptive','geometry'),
                              ('geometry_vs_uniform','geometry','uniform')]:
                self.assertAlmostEqual(t[label],t['sum_'+a]/t['sum_'+b])
                self.assertLessEqual(t[label+'_low'],t[label+'_high'])
            for k in ('mean_tv','mean_tv_uniform'):
                self.assertTrue(0<=t[k]<=1)


if __name__=='__main__':
    unittest.main(verbosity=2)
