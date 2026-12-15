# SPDX-License-Identifier: AGPL-3.0-only
"""Cross-check the archived fit scaling against the physical grid operator."""
import unittest

import numpy as np
from numpy.testing import assert_allclose
from scipy.constants import c, electron_volt, hbar, m_e, m_p

if __package__:
    from . import experiment, scale
else:
    import experiment
    import scale


class ScaleTests(unittest.TestCase):
    def test_operator(self):
        for source, x in [(10., 2.2), (32.7, 3.), (4.297e6, 10.)]:
            shell = scale.shell(source, x)
            rg = scale.GM_SUN * source / c**2
            radii = experiment.geometry(x)[1] * (rg/experiment.M)
            h = 4*rg/(experiment.N+1)
            D = np.eye(experiment.N, k=1)
            H = (2*np.eye(experiment.N)-D-D.T)/h**2 + np.diag(rg/radii**3)
            H *= hbar**2/(2*m_e*electron_volt)
            assert_allclose(shell.exact, np.linalg.eigvalsh(H)[0], rtol=2e-12, atol=0)
            sine = experiment.sine()[:, :2]
            assert_allclose(shell.ideal, np.linalg.eigvalsh(sine.T @ H @ sine)[0], rtol=2e-12, atol=0)

    def test_scaling(self):
        for x in experiment.XS:
            for n in experiment.BUDGETS:
                a = scale.shell(10., x, n)
                b = scale.shell(20., x, n, particle_kg=m_p)
                self.assertEqual(b.width_km, 2*a.width_km)
                assert_allclose(np.array(a[4:])*m_e/(4*m_p), b[4:], rtol=1e-14, atol=0)
                self.assertLessEqual(a.p10, a.median)
                self.assertLessEqual(a.median, a.p90)

    def test_inputs(self):
        for mass in (0., -1., np.nan, np.inf):
            with self.assertRaises(ValueError):
                scale.shell(mass)
            with self.assertRaises(ValueError):
                scale.shell(10., particle_kg=mass)
        with self.assertRaises(ValueError):
            scale.shell(10., 2.3)
        with self.assertRaises(ValueError):
            scale.shell(10., shots=12)


if __name__ == "__main__":
    unittest.main()
