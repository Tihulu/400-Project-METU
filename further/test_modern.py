# SPDX-License-Identifier: AGPL-3.0-only
"""Run python -m unittest discover -s further -p test_modern.py"""
import csv
from pathlib import Path
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

if __package__:
    from . import modern as m
else:
    import modern as m


class TestSampledShell(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.H, cls.sine, cls.exact = m.shell_problem()

    def test_state_and_nested_shots(self):
        state = m.h.trial(0, self.sine)
        assert_allclose(state.probabilities(), self.sine[:, 0]**2, atol=1e-14)
        shots = m.sample_sites(state, 2048, m.SEED)
        assert_array_equal(shots[:64], m.sample_sites(state, 64, m.SEED))
        # A multi-shot histogram checks that the bitstrings were not reversed.
        assert_allclose(np.bincount(shots, minlength=16) / len(shots),
                        state.probabilities(), atol=0.03)
        prefix = [m.project(self.H, shots[:n]).energy for n in m.SHOTS]
        self.assertTrue(np.all(np.diff(prefix) <= 1e-13))

    def test_projection_and_full_residual(self):
        self.assertRaises(ValueError, m.project, self.H, [])
        self.assertRaises(ValueError, m.project, self.H, [-1])
        self.assertRaises(ValueError, m.project, self.H, [m.N])
        fit = m.project(self.H, [2, 1, 2])
        self.assertEqual(fit.dimension, 2)
        assert_array_equal(fit.indices, [1, 2])
        assert_allclose(fit.energy, np.linalg.eigvalsh(self.H[1:3, 1:3])[0])
        assert_allclose(fit.residual[fit.indices], 0, atol=1e-14)
        self.assertGreater(np.linalg.norm(fit.residual), 0.01)
        self.assertGreater(fit.energy, self.exact)
        full = m.project(self.H, list(range(m.N)))
        assert_allclose(full.energy, self.exact, atol=1e-14, rtol=0)
        assert_allclose(full.residual, 0, atol=1e-14)

    def test_adaptive_ranking_and_bounds(self):
        # The stronger edge has a larger energy denominator. The score for
        # site 1 is 1/2, versus 4/100 for site 2, starting from site 0.
        example = np.array([[0., 1., 2.], [1., 2., 0.], [2., 0., 100.]])
        steps = list(m.expand(example, [0], additions=5))
        assert_array_equal(steps[1].indices, [0, 1])
        self.assertEqual(len(steps), 3)
        path = list(m.expand(self.H, [2, 5, 6, 8, 10], additions=m.N))
        for before, after in zip(path, path[1:]):
            self.assertEqual(after.dimension, before.dimension + 1)
            self.assertLessEqual(after.energy, before.energy + 1e-13)
            self.assertGreaterEqual(after.energy, self.exact - 1e-13)
        self.assertEqual(path[-1].dimension, m.N)

    def test_modes_against_pauli_expectations(self):
        modes = list(m.mode_check())
        self.assertEqual(modes[-1]['modes'], [1, 2, 3, 4])
        assert_allclose(modes[1]['energy'], m.h.shell_vqe()['vqe'], atol=1e-13, rtol=0)
        block = m.four_mode_circuit()
        S = self.sine[:, :4]
        assert_allclose(block, S.T @ self.H @ S, atol=1e-13, rtol=0)
        result = np.linalg.eigvalsh(block)[0]
        assert_allclose(result, modes[-1]['energy'], atol=1e-13, rtol=0)
        self.assertTrue(self.exact < result < modes[1]['energy'])

    def test_saved_grid(self):
        with Path(__file__).with_name('modern.csv').open(encoding='utf-8') as f:
            for saved, fresh in zip(csv.DictReader(f), m.experiment(), strict=True):
                self.assertEqual(saved.keys(), fresh.keys())
                for key, x in fresh.items():
                    assert_allclose(float(saved[key]), x, rtol=1e-8, atol=1e-13)
                self.assertGreaterEqual(fresh['active_full'], fresh['sqd_full'])
                self.assertLessEqual(fresh['active_err'], fresh['sqd_err'] + 1e-13)


if __name__ == '__main__':
    unittest.main()
