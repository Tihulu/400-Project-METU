"""Numerical checks of the repeated classical control. Elapsed time is never asserted."""
from pathlib import Path
import csv,unittest
import numpy as np
from benchmark import START,determinant

class TimingAudit(unittest.TestCase):
    def test_matched_benchmarks(self):
        def read(name):
            with (Path(__file__).resolve().parents[1]/name).open() as f:return list(csv.DictReader(f))
        raw=read('replication/timings.csv')
        table=read('replication/classical.csv')
        refs={int(r['mode']):complex(float(r['u']),-float(r['v'])) for r in read('experiments/references.csv')}
        self.assertEqual(len(raw),80)
        self.assertEqual(len(table),4)
        for row in table:
            mode=int(row['mode'])
            reps=[r for r in raw if r['method']==row['method'] and int(r['mode'])==mode]
            self.assertEqual([int(r['repeat']) for r in reps],list(range(1,21)))
            self.assertEqual(len({(r['u'],r['v'],r['nfev']) for r in reps}),1)
            z=complex(float(reps[0]['u']),-float(reps[0]['v']))
            self.assertAlmostEqual(abs(z-refs[mode]),float(row['abs_error']),places=12)
            self.assertLess(abs(z-refs[mode]),2e-8)
            np.testing.assert_allclose(np.quantile([float(r['ms']) for r in reps],[.25,.5,.75]),
                         [float(row[k]) for k in ('q25_ms','median_ms','q75_ms')])
            if row['method']=='determinant':
                rz,_=determinant(START[mode])
                self.assertLess(abs(rz-z),1.e-10)
