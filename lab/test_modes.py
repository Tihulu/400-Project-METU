# SPDX-License-Identifier: AGPL-3.0-only
"""Run from the checkout with python -m unittest lab.test_modes."""
import csv
import math
import unittest
import numpy as np
from lab import modes as st


class ModeTest(unittest.TestCase):
    def test_scales(self):
        a = st.source()
        self.assertAlmostEqual(a['temp_K']*1e9, 6.17026041, places=6)
        self.assertAlmostEqual(a['peak_Hz'], 736.725078, places=5)
        self.assertAlmostEqual(a['vacuum_W_m2_Hz']*1e73, 2.332461, places=5)
        self.assertEqual(st.W, .228)
        for mass in (10, 21.2, 32.7, 100, 6.5e9, 1e12):
            b = st.source(mass, 1e6)
            self.assertAlmostEqual(b['peak_Hz']*mass/a['peak_Hz'], 10)
            self.assertAlmostEqual(b['temp_K']*mass/a['temp_K'], 10)
            self.assertAlmostEqual(b['vacuum_W_m2_Hz']*mass*1e6/a['vacuum_W_m2_Hz'], 10)
            self.assertGreater(b['rae_edge_ratio'], 339)
            self.assertEqual(b['peak_passes'], 0)
        self.assertEqual(st.source(ne=0)['peak_passes'], 1)
        self.assertAlmostEqual(st.source(ne=a['ne_crit_cm3'])['plasma_Hz'], a['peak_Hz'])

    def test_catalogue(self):
        self.assertAlmostEqual(st.gaia_axis(), 27.421, places=3)
        self.assertAlmostEqual(st.angular_rg(), 3.819, places=3)
        self.assertAlmostEqual(st.source()['ogle_strict'], .011723)
        self.assertAlmostEqual(st.source(1e4)['ogle_strict'], .7096, places=4)
        self.assertIsNone(st.source(10001)['ogle_strict'])
        with (st.DATA/'modes_sources.csv').open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), len(st.CASES))
        for (key, mass, d), row in zip(st.CASES, rows):
            self.assertEqual(key, row['case'])
            for k, v in st.source(mass, d).items():
                if v is None:
                    self.assertEqual(row[k], '')
                else:
                    self.assertTrue(math.isclose(float(row[k]), v, rel_tol=1e-10))

    def test_counts(self):
        seeds = set()
        for w in (.12, st.W, .60):
            q = math.exp(-8*math.pi*w)
            finite = q/(1-q) - 8*q**8/(1-q**8)
            for i, shots in enumerate(st.BUDGETS):
                rows = st.readouts(w, shots)
                self.assertEqual(len(rows), 32)
                seeds.update(rows['seed'])
                counts = np.stack([rows[f'c{k}'] for k in range(8)], axis=1)
                np.testing.assert_equal(counts.sum(1), shots)
                np.testing.assert_equal(counts @ np.arange(8)/shots, rows['aer'])
                np.testing.assert_allclose(rows['vqe'], finite, atol=1e-12, rtol=0)
                if w == st.W:
                    self.assertEqual((counts[:, 0] == shots).sum(), [19,1,0,0][i])
        self.assertEqual(len(seeds), 384)

    def test_bad_inputs(self):
        for args in [(0,), (np.inf,), (10, 0), (10, 1e-15), (10, 1, -1), (10, 1, np.nan)]:
            with self.assertRaises(ValueError):
                st.source(*args)


if __name__ == '__main__':
    unittest.main()
