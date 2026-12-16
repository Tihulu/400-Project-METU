# SPDX-License-Identifier: AGPL-3.0-only
"""Regression checks for the ideal planner and the published Lab 16b panels."""
import json
import math
import unittest
from decimal import Decimal as D

from lab.budget import ROOT, collect, plan


class BudgetTests(unittest.TestCase):
    def test_exact_half_ratio(self):
        # q=1/2 gives integer weights 128, 64, ..., 1 on the eight levels.
        result = plan(math.log(2)/(8*math.pi), shots=2)
        self.assertAlmostEqual(result['mean'], 247/255)
        self.assertAlmostEqual(result['variance'], 2 - 64*256/255**2)
        self.assertAlmostEqual(result['empty'], (128/255)**2)
        self.assertAlmostEqual(result['chance'], 1 - (128/255)**2)

    def test_minimal_budgets(self):
        # Use direct probability powers and second moments, including the rare tail.
        for w in (.01, .12, .228, .60, 1.):
            q = (-8 * D("3.14159265358979323846264338328") * D(str(w))).exp()
            z = sum(q**k for k in range(8))
            mean = sum(k*q**k for k in range(8))/z
            variance = sum(k*k*q**k for k in range(8))/z - mean**2
            for p, eps in ((.9, .20), (.95, .10), (.99, .05), (.999, .01)):
                with self.subTest(w=w, probability=p, relative_rms=eps):
                    result = plan(w, p, relative_rms=eps)
                    n, m = result['minimum'], result['precision']
                    self.assertLess(1 - z**(1-n), D(str(p)))
                    self.assertGreaterEqual(1 - z**(-n), D(str(p)))
                    bound = (mean * D(str(eps)))**2
                    self.assertGreater(variance, (m-1)*bound)
                    self.assertLessEqual(variance, m*bound)

    def test_peak_and_mass_scaling(self):
        a, b = plan(), plan(mass=100)
        self.assertEqual((a['minimum'], a['precision']), (922, 30806))
        self.assertAlmostEqual(a.pop('frequency'), 736.725078, places=6)
        self.assertAlmostEqual(b.pop('frequency'), 73.672508, places=6)
        self.assertEqual(a, b)

    def test_invalid_inputs(self):
        for kwargs in (dict(w=0), dict(mass=0), dict(shots=1.5), dict(shots=0),
                       dict(probability=1), dict(relative_rms=0)):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                plan(**kwargs)

    def test_archived_panels(self):
        d = collect()
        js = (ROOT / 'web/lab/benchmarks.js').read_text(encoding='utf-8')
        self.assertEqual(d, json.loads(js.split('window.PHYS400Budget=')[1].strip().rstrip(';')))
        self.assertEqual(d['poster']['ideal'][0]['name'], 'SLSQP')
        self.assertEqual(d['poster']['sampled'][0]['name'], 'Rotosolve')
        self.assertEqual({k:v[1] for k,v in d['calls'].items()}, dict(roto=27, slsqp=31, cobyla=91))
        self.assertEqual({r['S']:r['zero'] for r in d['fixed'] if r['w'] == .228},
                         {256:19, 1024:1, 4096:0, 16384:0})
        self.assertEqual(sum(len(r['vqe']['all']) for r in d['peak']), 96)
        for r in d['thermal']:
            self.assertEqual(r['settings']*r['shots_per_setting'], r['budget'])
