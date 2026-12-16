"""Audit the measured root times, repeated recorded-count loop and threshold arithmetic."""
import unittest
from statistics import median
import csv
import numpy as np
from classical import CUTS,REPS,direct
from kernel import START,solve
from score import read
from host_timing import host,replay_table

class Timings(unittest.TestCase):
    def test_root_grid(self):
        raw=read('timings')
        rows=read('classical')
        refs={int(r['mode']):complex(float(r['z_real']),float(r['z_imag'])) for r in read('roots')}
        self.assertEqual(len(raw),2*REPS*len(CUTS))
        self.assertEqual(len(rows),2*len(CUTS))
        for r in rows:
            m,N=int(r['mode']),int(r['N'])
            values=[t for t in raw if int(t['mode'])==m and int(t['N'])==N]
            self.assertEqual(sorted(int(t['rep']) for t in values),list(range(1,REPS+1)))
            self.assertEqual(median(float(t['ms']) for t in values),float(r['median_ms']))
            self.assertTrue(all(float(t['ms'])>0 and int(t['ok']) and float(t['residual'])<1e-8 for t in values))
            z=complex(float(r['z_real']),float(r['z_imag']))
            self.assertLess(abs(z-direct(m,N)[0]),1e-10)
            self.assertLess(abs(z-solve(START[m],N)),1e-10)
            self.assertAlmostEqual(float(r['rel_error']),abs(z-refs[m])/abs(refs[m]),places=12)
            self.assertEqual(int(r['nearest']),min(refs,key=lambda k:abs(refs[k]-z)))

    def test_host_pairs(self):
        rows=read('host_timings')
        self.assertEqual(len(rows),210)
        ends={(int(r['mode']),int(r['q'])):complex(float(r['u']),-float(r['v']))
              for r in read('endpoints') if r['policy']=='fixed' and int(r['seed'])==1001}
        arrays=replay_table()
        self.assertEqual(len(arrays),10)
        for group in read('host'):
            m,q=int(group['mode']),int(group['q'])
            a=[r for r in rows if int(r['mode'])==m and int(r['q'])==q]
            self.assertEqual(len(a),21)
            self.assertLess(abs(host(m,q,arrays[m,q])-ends[m,q]),2.e-7)
            for k in ('host','cf','ratio'):
                p=np.percentile([float(r[k]) for r in a],[25,50,75])
                np.testing.assert_allclose(p,[float(group[k+'_'+field]) for field in ('q25','median','q75')],atol=1.e-10)
            self.assertAlmostEqual(median(float(r['host'])/float(r['cf']) for r in a),float(group['ratio_median']),places=9)

    def test_serial_shot_ceiling_and_repeats(self):
        clocks={int(r['mode']):float(r['median_ms']) for r in read('classical') if r['N']=='192'}
        for r in read('search'):
            S=int(r['shots'])
            ms=clocks[int(r['mode'])]
            self.assertAlmostEqual(float(r['ns_per_shot'])*S*1e-6,ms,places=11)
            p=int(r['hits'])/int(r['n'])
            if not p:
                self.assertEqual((r['repeats99'],r['oracle99_ns_per_shot']),('',''))
            else:
                n=int(r['repeats99'])
                self.assertLessEqual((1-p)**n,.01)
                self.assertGreater((1-p)**(n-1),.01)
                self.assertAlmostEqual(float(r['oracle99_ns_per_shot'])*n*S*1e-6,ms,places=11)
