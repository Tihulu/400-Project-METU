"""Checks of diagnostic estimands, exact paths, and all 96 supplementary count traces."""
import csv
import gzip
from collections import defaultdict
from statistics import median
import unittest
import numpy as np
from followup import simulate
from kernel import START,matrix,DATA
from score import read
from search import initialize,ask

class Audit(unittest.TestCase):
    def test_radius_and_exact(self):
        controls=read('radius')
        self.assertEqual(len(controls),80)
        exact=read('exact')
        self.assertEqual(len(exact),110)
        for mode,z0 in START.items():
            for d in (4,8,16,32,64):
                filt=lambda r:int(r['d'])==d and int(r['mode'])==mode
                trace=list(filter(filt,exact))
                z=z0
                w=initialize(z,d)
                self.assertEqual(len(trace),11)
                for i,r in enumerate(trace):
                    self.assertLess(abs(complex(float(r['u']),-float(r['v']))-z),2.e-7)
                    self.assertAlmostEqual(float(r['p']),np.linalg.norm(matrix(z,d)@w)**2/4,delta=2.e-9)
                    if i==10:break
                    (zs,ws),update=ask(z,w,i)
                    T={c:matrix(c,d) for c in set(zs)}
                    pp=np.array([np.linalg.norm(T[a]@b)**2/4 for a,b in zip(zs,ws)])
                    z,w=update(pp,1.)
                cs=list(filter(filt,controls))
                self.assertEqual([float(r['radius_factor']) for r in cs],[2.**(-j) for j in range(8)])
                # Independent matrix products associate the gain differently over ten QR steps.
                self.assertAlmostEqual(float(cs[0]['rel_error']),float(trace[-1]['rel_error']),delta=1.e-9)
                for a in cs:
                    v=np.array([float(a['raw_du']),float(a['raw_dv'])])
                    L=np.array([float(a['linear_du']),float(a['linear_dv'])])
                    self.assertAlmostEqual(np.linalg.norm(v-L)/np.linalg.norm(L),float(a['relative_vector_bias']),places=10)
                    self.assertGreater(float(a['rms_noise_9216']),0.)
                rows=list(filter(filt,read('first_step')))
                self.assertEqual(len(rows),2)
                for r in rows:
                    x,y=map(float,(r['p_plus'],r['p_minus']))
                    snr=abs(x-y)*96/(x*(1-x)+y*(1-y))**.5
                    self.assertAlmostEqual(float(r['abs_pair_snr_9216']),snr,places=10)
                    self.assertAlmostEqual(float(r['abs_delta_snr_9216'])**2*float(r['shots_snr_one']),9216.,places=7)

    def test_radius_pilot_counts(self):
        groups=defaultdict(list)
        with gzip.open(DATA/'pilot_counts.csv.gz','rt') as f:
            for r in csv.DictReader(f):groups[int(r['arm']),int(r['seed'])].append(r)
        self.assertEqual(set(groups),{(i,s) for i in [0,1] for s in range(2001,2049)})
        final={(int(r['arm']),int(r['seed'])):r for r in read('pilot_runs')}
        self.assertEqual(set(final),set(groups))
        refs={int(r['mode']):complex(float(r['z_real']),float(r['z_imag'])) for r in read('roots')}
        for (arm,seed),h in groups.items():
            self.assertEqual([int(r['step']) for r in h],list(range(1,11)))
            it=iter(h)
            pending=[]
            def oracle(zs,states,shots,rng):
                self.assertEqual(shots,9216)
                if len(zs)==1:return np.array([pending.pop()])
                row=next(it)
                pending.append(int(row['k_monitor']))
                k=np.fromstring(row['k_probes'],sep=' ',dtype=int)
                self.assertEqual(len(k),256)
                self.assertTrue(np.all((k>=0)&(k<=shots)))
                self.assertTrue(0<=pending[-1]<=shots)
                return k
            rep=simulate(arm,seed,oracle=oracle)
            self.assertFalse(pending)
            for x,y in zip(rep,h,strict=True):
                np.testing.assert_allclose([x['u'],x['v']],[float(y['u']),float(y['v'])],atol=1.e-7,rtol=0.)
            f=final[arm,seed]
            z=complex(float(h[-1]['u']),-float(h[-1]['v']))
            self.assertLess(abs(z-complex(float(f['u']),-float(f['v']))),1.e-12)
            e=abs(z-refs[221])/abs(refs[221])
            self.assertAlmostEqual(e,float(f['rel_error']),places=10)
            self.assertEqual(int(f['hit']),int(e<=.01 and min(refs,key=lambda k:abs(refs[k]-z))==221))
            self.assertEqual(int(f['shots']),23685120)
        for i,r in enumerate(read('pilot')):
            v=[a for (a0,_),a in final.items() if a0==i]
            self.assertEqual(sum(int(a['hit']) for a in v),int(r['hits']))
            self.assertAlmostEqual(median(float(a['rel_error']) for a in v),float(r['median_rel_error']),places=10)
