"""Check archived first-step diagnostics without needing completed searches."""
import csv
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gates import probes
from gates.test_stress import explicit
from gates.stress import compiled
from optimize import matrix, vector
import numpy as np


class FirstProbeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cells={}
        with (ROOT/'gates/probes.csv').open() as f:
            for r in csv.DictReader(f):
                key=(int(r['mode']),r['readout'],float(r['dep']),float(r['flip']))
                if key in cls.cells:
                    raise ValueError('duplicate cell')
                cls.cells[key]=r
        cls.probes={m:probes.paired(probes.init(m),0) for m in (220,221)}

    def probabilities(self,*key):
        r=self.cells[key]
        return np.array([[float(r[f'p{i}_{sign}']) for sign in ('plus','minus')]
                         for i in range(1,9)])

    def test_population_channels(self):
        self.assertEqual(len(self.cells),24)
        for mode,(xs,_) in self.probes.items():
            direct=np.array([np.linalg.norm(matrix(x)@vector(x[2:]))**2/4
                             for x in xs]).reshape(8,2)
            for readout in ('ancilla','vote'):
                p=self.probabilities(mode,readout,0.,0.)
                np.testing.assert_allclose(p,direct,atol=2e-13,rtol=0.)
                e=.01 if readout=='ancilla' else 3*.01**2-2*.01**3
                np.testing.assert_allclose(self.probabilities(mode,readout,0.,.01),
                                           e+(1-2*e)*direct,atol=2e-13,rtol=0.)
                # Independent matrix-element evolution for one noisy probe in
                # every mode/readout/channel combination, including fanout CX.
                qc=compiled(xs[0],readout)
                for dep in (.001,.005):
                    q=explicit(qc,dep)
                    for flip in (0.,.01):
                        channel=np.array([[1.-flip,flip],[flip,1.-flip]])
                        if readout=='vote':
                            channel=np.kron(channel,np.kron(channel,channel))
                            value=(channel@q)[[0,1,2,4]].sum()
                        else:
                            value=(channel@q)[0]
                        self.assertAlmostEqual(self.probabilities(mode,readout,dep,flip)[0,0],
                                               value,delta=2e-12)

    def test_noise_and_preclip_map(self):
        for mode,(_,update) in self.probes.items():
            # Infer the linear map from infinitesimal cost differences in the
            # actual update function, below the point where clipping acts.
            step=1e-7
            eye=np.eye(16)
            A=np.array([(update(4*step*eye[j])[:2]-update(4*step*eye[j+1])[:2])/(2*step)
                        for j in range(0,16,2)]).T
            np.testing.assert_allclose(A,probes.projection(probes.init(mode)),atol=1e-8,rtol=1e-9)
            base=self.probabilities(mode,'ancilla',0.,0.)@np.array([1.,-1.])
            for key,r in self.cells.items():
                if key[0]!=mode:
                    continue
                q=self.probabilities(*key)
                d=q@np.array([1.,-1.])
                sigma=np.diag((q*(1-q)).sum(axis=1)/9216)
                for prefix,B in [('',np.eye(8)/np.sqrt(8)),('freq_',A)]:
                    a,b=B@d,B@base
                    signal=np.linalg.norm(a)
                    noise=np.sqrt(np.trace(B@sigma@B.T))
                    angle=np.dot(a,b)/(np.linalg.norm(a)*np.linalg.norm(b))
                    def check(k,v):
                        self.assertAlmostEqual(float(r[prefix+k]),v,delta=1e-9)
                    check('signal' if prefix else 'signal_rms',signal)
                    check('noise' if prefix else 'noise_rms',noise)
                    check('snr',signal/noise)
                    check('alignment',angle)


if __name__=='__main__':
    unittest.main(verbosity=2)
