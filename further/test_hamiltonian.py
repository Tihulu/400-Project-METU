# SPDX-License-Identifier: AGPL-3.0-only
"""Run python -m unittest discover -s further -p test_hamiltonian.py"""
import csv
import unittest

import numpy as np
from numpy.testing import assert_allclose
from qiskit.quantum_info import Statevector

import hamiltonian as h


class TestDerivation(unittest.TestCase):
    def test_paper(self):
        p, k, twelve, archived = h.paper_matrices()
        # Eq. 10 is circulant. Test the actual printed entries, including signs.
        row = np.array([-2, -2-2j, -2, -2+2j]) * np.sqrt(np.pi)/(8*np.sqrt(2))
        assert_allclose(p, [np.roll(row, j) for j in range(4)], atol=1e-14)
        assert_allclose(twelve, 2*k, atol=1e-14)
        assert_allclose(archived, twelve, atol=1e-14)
        ket = Statevector.from_label('+-+-').data
        assert_allclose(k @ ket, (np.pi/16)*ket, atol=1e-14)
        b = p @ p
        independent = sum(np.kron(np.kron(np.eye(l), b), np.eye(16//l))
                          for l in (1, 4, 16))/2
        assert_allclose(np.linalg.eigvalsh(independent)[0], 0, atol=1e-14)

    def test_geometry_and_energy(self):
        for rho in (0.2, 1, 2.5, 3, 5, 10):
            psi, R, alpha = h.geometry(rho)
            assert_allclose(h.geometry(25/(4*rho))[1], R)
            assert_allclose(alpha**2, 1-10/R, atol=1e-14)
            assert_allclose(np.linalg.inv(psi**4*np.eye(3)), np.eye(3)*psi**-4)
        for invalid in (0, -1, np.inf, np.nan):
            with self.assertRaises(ValueError):
                h.geometry(invalid)
        _, k, p12, _ = h.paper_matrices()
        row = h.at_radius(5, k, p12, mass=0)
        assert_allclose([row['E5'], row['E12'], row['T_slice'], row['E_inf']],
                        [np.pi/32, np.pi/16, np.pi/16, np.sqrt(1+np.pi/8)])
        for row in h.compare():
            if row['rho'] <= 2.5:
                self.assertIsNone(row['E_inf'])
                self.assertIsNone(row['delta_inf'])
            else:
                alpha = h.geometry(row['rho'])[2]
                assert_allclose(row['E_inf']**2, alpha**2*(1+2*row['T_slice']))
                assert_allclose(row['delta_inf'], row['E_inf']-alpha)

    def test_grid(self):
        radii = h.GRID[:39]
        forward = list(h.compare(radii))
        backward = list(h.compare(radii[::-1]))[::-1]
        for a,b in zip(forward, backward, strict=True):
            for key in ('E5', 'E12', 'T_slice'):
                self.assertEqual(a[key], b[key])
            assert_allclose(a['E12'], 2*a['E5'])
            assert_allclose(a['T_slice'], np.pi/16/a['psi']**4)
        self.assertGreater(abs(forward[9]['loop_min'] - backward[9]['loop_min']), .04)
        assert_allclose(forward[9]['loop_min'], 0.044639149678, atol=1e-10)

    def test_shell(self):
        rows = list(h.convergence())
        gap = np.array([abs(r['proper']-r['areal']) for r in rows])
        self.assertLess(gap[-1], 4e-9)
        self.assertTrue(np.all(gap[:-1]/gap[1:] > 3.5))
        s, R, d, e = h.shell(64)
        L = 65*s[0]
        assert_allclose(h.distance(R)-h.distance(12.5), s, atol=1e-11)
        # Discrete flat box and variational bounds on the curvature term.
        flat = 2*np.sin(np.pi/(2*65))**2/s[0]**2
        assert_allclose(h.lowest(d-5/(2*R**3), e), flat)
        self.assertTrue(5/(2*30**3) < h.lowest(d,e)-flat < 5/(2*12.5**3))
        self.assertGreater(h.lowest(d, e), np.pi**2/(2*L**2))
        self.assertGreater(h.lowest(*h.shell(64, outer=5)[2:]), h.lowest(d,e))

    def test_vqe(self):
        v = h.shell_vqe()
        self.assertEqual(v['terms'], 31)
        self.assertLess(v['vqe'], v['initial'])
        self.assertTrue(0 < v['vqe']-v['exact'] < 6e-8)
        assert_allclose(v['vqe'], v['projected'], atol=1e-12, rtol=0)

    def test_tables(self):
        for name, run in [('hamiltonian', h.compare), ('shell', h.convergence)]:
            with (h.HERE/(name+'.csv')).open(encoding='utf-8') as f:
                for saved, fresh in zip(csv.DictReader(f), run(), strict=True):
                    self.assertEqual(saved.keys(), fresh.keys())
                    for key, x in fresh.items():
                        if x is None:
                            self.assertEqual(saved[key], '')
                        else:
                            assert_allclose(float(saved[key]), x, rtol=1e-8, atol=1e-13)


if __name__ == '__main__':
    unittest.main()
