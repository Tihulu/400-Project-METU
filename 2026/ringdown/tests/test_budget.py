"""Audit the separate first-step budget experiment without simulating an endpoint."""
from pathlib import Path
import csv
import lzma
from collections import defaultdict
import unittest
import numpy as np
from optimize import ANGLES, ROOT, paired, init

def rows(name):
    with (ROOT/'gates'/name).open() as f:
        return list(csv.DictReader(f))

def key(r):
    return int(r['mode']), float(r['dep']), int(r['shots']), int(r['seed'])

def parameters(row):
    return [float(row[k]) for k in ('u','v',*ANGLES)]

class BudgetChecks(unittest.TestCase):
    def test_histograms_and_replay(self):
        probes={(int(r['mode']),float(r['dep'])):r for r in rows('probes.csv')
                if float(r['flip'])==.01 and r['readout']=='vote'}
        def theory(m,d):
            r=probes[m,d]
            p=np.array([[float(r[f'p{i}_{label}']) for label in ('plus','minus')] for i in range(1,9)])
            return p[:,0]-p[:,1], np.mean((p*(1-p)).sum(axis=1))
        batches=defaultdict(list)
        fresh=rows('budget_counts.csv')
        self.assertEqual(len(fresh),640)
        self.assertEqual(sum(int(r['shots']) for r in fresh),70260800)
        for r in fresh:
            m,d,s,i=key(r)
            self.assertEqual((float(r['flip']),d),(.01,.001))
            self.assertEqual(s,{220:57693,221:161872}[m])
            self.assertIn(i,range(601,621))
            self.assertEqual(int(r['job_seed']),2100000000+256*((m-220)*20+i-601))
            self.assertEqual(int(r['job_index']),len(batches[key(r)]))
            bins=[int(r[f'v{j:03b}']) for j in range(8)]
            self.assertGreaterEqual(min(bins),0)
            self.assertEqual(sum(bins),s)
            k=sum(bins[j] for j in (0,1,2,4))
            self.assertEqual(k,int(r['k']))
            self.assertEqual(float(r['cost']),4*k/s)
            self.assertEqual(int(r['cx']),26)
            batches[key(r)].append(r)
        with lzma.open(ROOT/'gate_runs/counts-vote.csv.xz','rt') as f:
            for r in csv.DictReader(f):
                if int(r['query'])<=16 and float(r['flip'])==.01 and float(r['dep']) in (0.,.001):
                    batches[key(dict(r,shots=r['eval_shots']))].append(r)
        self.assertEqual(len(batches),120)
        trials=rows('budget_trials.csv')
        self.assertEqual(len(trials),120)
        groups=defaultdict(list)
        updates={m:paired(init(m),0) for m in (220,221)}
        for r in trials:
            m,d,s,i=key(r)
            batch=batches.pop(key(r))
            xs,update=updates[m]
            np.testing.assert_allclose([parameters(x) for x in batch],xs,rtol=0,atol=2e-8)
            p=np.array([int(a['k']) for a in batch])/s
            np.testing.assert_allclose(update(4*p),parameters(r),rtol=0,atol=2e-8)
            measured=p[::2]-p[1::2]
            expected,_=theory(m,d)
            ideal,_=theory(m,0.)
            err=np.mean((measured-expected)**2)
            angle=np.dot(measured,ideal)/np.linalg.norm(measured)/np.linalg.norm(ideal)
            self.assertAlmostEqual(float(r['cosine']),angle)
            self.assertAlmostEqual(float(r['rms_error']),np.sqrt(err))
            groups[m,d,s].append((err,angle))
        self.assertFalse(batches)
        self.assertEqual(len(groups),6)
        for r in rows('budget.csv'):
            m,d,s=int(r['mode']),float(r['dep']),int(r['shots'])
            err,angle=np.array(groups.pop((m,d,s))).T
            self.assertEqual(len(err),20)
            mu0,v0=theory(m,0.)
            mu,v=theory(m,d)
            if s!=9216:
                self.assertEqual(s,round(9216*v/v0*(mu0@mu0)/(mu@mu)))
            self.assertEqual(int(r['new_shots']),0 if s==9216 else 320*s)
            self.assertAlmostEqual(float(r['expected_snr']),np.sqrt(s*(mu@mu)/(8*v)))
            self.assertAlmostEqual(float(r['expected_rms']),np.sqrt(v/s))
            self.assertAlmostEqual(float(r['empirical_rms']),np.sqrt(np.mean(err)))
            for k,q in zip(('cosine_q25','median_cosine','cosine_q75'),(.25,.5,.75)):
                self.assertAlmostEqual(float(r[k]),np.quantile(angle,q))
        self.assertFalse(groups)
