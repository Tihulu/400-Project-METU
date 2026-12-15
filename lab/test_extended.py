# SPDX-License-Identifier: AGPL-3.0-only
"""Read-only validation of the extended VQE study and the archived Aer results."""
import csv, sys, unittest
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose as close
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from lab import experiment as ex, shell_study as sh, radiation as rad
from further import sky
DATA=HERE/'data'
def records(path):
    with path.open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

def amplitudes(t):
    # Independent formula in q1 q0 order for a three-rotation real ansatz.
    a,b,c=np.array(t)/2
    rot=lambda x:np.array([[np.cos(x),-np.sin(x)],[np.sin(x),np.cos(x)]])
    return np.kron(rot(b),rot(c)) @ [np.cos(a),0,0,np.sin(a)]

class Extension(unittest.TestCase):
    def test_sine_and_bounds(self):
        for q in sh.Q:
            n=2**q
            V,S,T,H=sh.model(2.2,q)
            A=ex.matrix(2.2,n)
            close(S.T@S,np.eye(4),atol=2e-14)
            close(S.T@A@S,H,atol=1e-13)
            close(np.linalg.eigvalsh(A)[0],ex.lowest(2.2,n),atol=1e-12)
            self.assertTrue(np.all(np.diff(V)<0))
            self.assertLess(T[0],ex.lowest(2.2,n))
    def test_all_saved_runs(self):
        for q in sh.Q:
            n=2**q
            rows=records(DATA/f'shell{q}.csv')
            self.assertEqual(len(rows),1600)
            with np.load(DATA/f'counts{q}.npz') as raw:
                sites,modes=raw['sites'],raw['modes']
            self.assertEqual(sites.shape,(40,40,n))
            self.assertTrue((sites.sum(axis=2)==1024).all() and (modes.sum(axis=2)==1024).all())
            last=np.inf
            for i,x in enumerate(sh.X):
                V,S,T,H=sh.model(x,q)
                ref=ex.lowest(x,n)
                self.assertLess(ref,last)
                last=ref
                for j,r in enumerate(rows[i*40:i*40+40]):
                    self.assertEqual((r['method'],int(r['repeat']),float(r['x']),int(r['success'])),(sh.METHODS[j//8],j%8,x,1))
                    a=amplitudes([float(r['theta'+str(k)]) for k in range(3)])
                    fitted=a@H@a
                    self.assertGreaterEqual(fitted,ref-1e-12)
                    if j<32:
                        l=2 if j<8 else 4
                        self.assertLess(abs(fitted-np.linalg.eigvalsh(H[:l,:l])[0]),2e-12)
                    v=V@sites[i,j]/1024
                    check=[ref,fitted,T@a**2+v,T@modes[i,j]/1024+v]
                    saved=[float(r[k]) for k in ('exact','fit','hybrid','both')]
                    close(check,saved,rtol=0,atol=2e-14)
    def test_recover_noisy_training(self):
        for q in sh.Q:
            rows=records(DATA/f'shell{q}.csv')
            with np.load(DATA/f'counts{q}.npz') as raw:
                train=raw['training']
            self.assertTrue((train.sum(axis=-1)==1024).all())
            for i,x in enumerate(sh.X):
                V,S,T,H=sh.model(x,q)
                for repeat in range(8):
                    t=np.zeros(3)
                    for k,j in enumerate((2,1,0)):
                        e=[T@amplitudes(t+a*sh.SHIFTS[j])**2 + V@train[i,repeat,k*3+u]/1024
                           for u,a in enumerate((0,1,-1))]
                        t[j]=ex.optimal_angle(*e)
                    row=rows[i*40+32+repeat]
                    close(t,[float(row[f'theta{k}']) for k in range(3)],atol=1e-12,rtol=0)
    def test_thermal_and_cutoff(self):
        rows=records(DATA/'thermal.csv')
        self.assertEqual(len(rows),4320)
        for r in rows:
            c=np.fromstring(r['counts'],sep=' ',dtype=int)
            self.assertEqual(2**(int(r['q'])//2),len(c))
            self.assertEqual(c.sum(),int(r['shots']))
            self.assertEqual(c@np.arange(len(c))/c.sum(),float(r['measured']))
            law=np.exp(-8*np.pi*float(r['w'])*np.arange(len(c)))
            self.assertAlmostEqual(law@np.arange(len(c))/law.sum(),float(r['fit']),places=12)
    def test_sky_and_observations(self):
        rows=records(DATA/'bands.csv')
        self.assertEqual(len(rows),1350)
        for r in rows:
            a,b,c=map(float,(r['full'],r['window'],r['ideal']))
            self.assertTrue(0<=c<=b*(1+1e-8)<=a*(1+2e-8)+1e-30)
            self.assertAlmostEqual(np.mean([float(r[f'r{k}']) for k in range(16)]),float(r['sampled']),places=18)
        baseline=records(HERE.parent/'further/sky.csv')
        subset=[r for r in rows if float(r['mass'])==2e12 and int(r['z'])==5 and int(r['q'])==6 and int(r['shots'])==4096]
        self.assertEqual(len(subset),10)
        close([float(r['full']) for r in subset],[float(r['model']) for r in baseline],rtol=1.e-10,atol=1.e-30)
        for x in (2.2,4.0,10.):
            self.assertLess(abs(ex.lowest(x,2048)-ex.lowest(x,4096)),2e-9)
    def test_new_aer_readout(self):
        c=sh.measure([[0.,0.,0.]],4,423,False)
        self.assertEqual(c.tolist(),[[1024,0,0,0]])
        c=sh.measure([[0.,0.,0.]],4,423,True)
        self.assertEqual(c.sum(),1024)
        self.assertGreater(np.count_nonzero(c),8)
if __name__=="__main__":
    unittest.main()
