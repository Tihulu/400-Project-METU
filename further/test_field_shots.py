# SPDX-License-Identifier: AGPL-3.0-only
"""Checks for the measured thermal VQE and the individual held-out histograms."""
import csv
from pathlib import Path
import unittest

import numpy as np
from numpy.testing import assert_allclose
from qiskit.quantum_info import Statevector

if __package__:
    from . import field_shots as f, pair_vqe
else:
    import field_shots as f
    import pair_vqe


def table(stem):
    with Path(__file__).with_name(stem+'.csv').open(encoding='ascii') as fp:
        return list(csv.DictReader(fp))


class TestFieldShots(unittest.TestCase):
    def test_grouped_cost_and_rotation_order(self):
        for w in (.02,.12,.6):
            q, _ = f.inputs()[w]
            for angles in ([.7,1.3,-1.7], [-.2,.6,.1]):
                settings = []
                for basis in "XYZ":
                    qc = f.measurement(basis).remove_final_measurements(inplace=False)
                    qc.assign_parameters(dict(zip(f.ANGLES, angles)), inplace=True)
                    settings.append(Statevector.from_instruction(qc).probabilities())
                coeff = -np.log(q)/(8*np.pi)
                expected = Statevector.from_instruction(pair_vqe.circuit(angles))
                exact = expected.expectation_value(pair_vqe.parent(coeff)).real
                assert_allclose(f.pair_costs(np.array(settings),q).sum(),exact,atol=2e-14)
                assert_allclose(f.exact_cost(np.array(angles),q),exact,atol=2e-14)
                assert_allclose(settings[-1],expected.probabilities(),atol=1e-14)

    def test_analytic_detector(self):
        # A tensor product readout matrix must agree with the first-moment inversion.
        error=.01
        one=np.array([[1-error,error],[error,1-error]])
        response=np.kron(np.kron(one, one), one)
        means=np.arange(8)@response
        assert_allclose((means-7*error)/(1-2*error),np.arange(8),atol=1e-14)
        self.assertAlmostEqual(means[0],.07)

    def test_aer_readout_and_seeds(self):
        angles=np.zeros((1,3))
        clean=f.sample(f.simulator(0),angles,"Z",4096,23)[0,0]
        self.assertEqual(clean[0],4096)
        noisy=f.sample(f.simulator(.01),angles,"Z",4096,23)[0,0]
        self.assertGreater(noisy[1:].sum(),0)
        self.assertLess(abs(noisy.reshape(8,8).sum(axis=0)@np.arange(8)/4096-.07),.03)
        a=f.run_batch(.12,256,0,3)
        self.assertEqual(a,f.run_batch(.12,256,0,3))
        self.assertNotEqual(a,f.run_batch(.12,256,0,3,seed=137))

    def test_replay_one_sweep(self):
        for e in f.ERRORS:
            row=next(d for d in table('field_shots') if float(d['w'])==.12
                     and float(d['error'])==e and int(d['shots'])==256)
            trials=f.run_batch(.12,256,e)
            for k,v in f.summary(.12,256,e,trials).items():
                assert_allclose(v,float(row[k]),rtol=1e-10,atol=1e-14)
            self.assertLess(np.mean([x['final_cost'] for x in trials]),.03)

    def test_all_counts(self):
        rows=table('field_shots')
        raw=table('field_counts')
        self.assertEqual(len(raw),4320)
        self.assertEqual(len(rows),180)
        seen=set()
        for i,r in enumerate(rows):
            w, shots, e=float(r['w']), int(r['shots']), float(r['error'])
            seen.add((w,shots,e))
            group=raw[i*24:(i+1)*24]
            self.assertTrue(all((float(d['w']),int(d['shots']),float(d['error']),int(d['trial']))
                                ==(w,shots,e,j) for j,d in enumerate(group)))
            hist=np.array([[int(d[f'c{k}']) for k in range(8)] for d in group])
            self.assertTrue((hist>=0).all() and (hist.sum(axis=1)==shots).all())
            self.assertEqual(hist[0].tolist(),[int(r[f'c{k}']) for k in range(8)])
            n=hist@np.arange(8)/shots
            self.assertEqual(int(r['zeros']),np.count_nonzero(n==0))
            self.assertEqual(n[0],float(r['first']))
            for pre,x in [('',n),('corr_',(n-7*e)/(1-2*e))]:
                stats=[x.mean(),*np.percentile(x,[10,50,90])]
                assert_allclose(stats,[float(r[pre+k]) for k in ('mean','p10','median','p90')],atol=1e-15)
            q,scale=f.inputs()[w]
            assert_allclose([float(r['q']),float(r['power_scale']),float(r['target'])],
                            [q,scale,q/(1-q)-8*q**8/(1-q**8)],atol=1e-14)
        self.assertEqual(seen,{(w,n,e) for w in f.inputs() for n in f.BUDGETS for e in f.ERRORS})

    def test_invalid_requests(self):
        for params in [(.15,256,0),(.12,0,0),(.12,64,.5),(.12,64,-.1),(.12,64,0,0)]:
            with self.assertRaises(ValueError):
                f.run_batch(*params)
        with self.assertRaises(ValueError):
            f.measurement("A")


if __name__ == '__main__':
    unittest.main()
