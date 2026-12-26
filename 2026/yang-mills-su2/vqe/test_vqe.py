"""Small reproducibility and circuit checks. Run with python vqe/test_vqe.py."""
import csv
from pathlib import Path
import sys
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cube_vqe import N, cost, encode, forward, pauli_terms, solve


class CubeVQE(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ops = encode()

    def test_basis_and_pauli(self):
        d, w = self.ops
        self.assertEqual(N, len(d))
        self.assertEqual(0, d[0])
        self.assertEqual(6, np.count_nonzero(d == 1.5))
        self.assertEqual(6, np.count_nonzero(w[0]))
        h = np.diag(d) - w
        terms = list(pauli_terms(h))
        self.assertEqual(len(terms), 61)
        np.testing.assert_allclose(sum(c*p for _, c, p in terms), h, atol=1e-12)

    def test_gradient(self):
        d, w = self.ops
        h = np.diag(d) - w
        theta = np.random.default_rng(128).normal(size=N-1)
        anchor = 11
        psi = forward(theta, anchor)[0]
        self.assertAlmostEqual(psi @ psi, 1)
        analytic = cost(theta, anchor, h)[1]
        delta = 2.e-6
        numeric = np.array([(cost(theta+t, anchor, h)[0] - cost(theta-t, anchor, h)[0])
                            / (2*delta) for t in delta*np.eye(N-1)])
        np.testing.assert_allclose(analytic, numeric, atol=2.e-9, rtol=2.e-8)

    def test_run(self):
        row, _, _ = solve(2., self.ops)
        for key in ('abs_err_gap', 'abs_err_e0', 'abs_err_e1'):
            self.assertLess(row[key], 1.e-9)
        self.assertLess(row['overlap_sq'], 1.e-10)

    def test_replay(self):
        d, w = self.ops
        with (HERE/'angles.csv').open() as stream:
            for row in csv.DictReader(stream):
                x = float(row['x'])
                h = np.diag(x*d) - w/x
                theta = np.array([float(row[f'theta{i}']) for i in range(N-1)])
                psi = forward(theta, int(row['anchor']))[0]
                energy = psi @ h @ psi
                self.assertAlmostEqual(energy, np.linalg.eigvalsh(h)[int(row['level'])], places=9)
                self.assertLess(np.linalg.norm(h @ psi - energy * psi), 1.e-6)


if __name__ == '__main__':
    unittest.main()
