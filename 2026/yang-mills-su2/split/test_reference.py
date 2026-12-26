"""Regression and independent checks on the fitted reference-vacuum scan."""
import csv
import unittest

import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags

if __package__:
    from . import reference as ref
else:
    import reference as ref


class ReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.expanded = ref.cube.states(2)
        cls.large = ref.cube.operators(2)
        cls.blocks = ref.subspace(1, cls.expanded, cls.large)

    def test_projection(self):
        D, B, _ = self.blocks
        d, b = ref.cube.operators(1)
        np.testing.assert_array_equal(D, d)
        np.testing.assert_allclose(B.toarray(), b.toarray(), atol=2e-14)
        trial = expm(.47 * b.toarray())[:, 0]
        expected = trial / np.linalg.norm(trial)
        np.testing.assert_allclose(ref.normalized_exp(B, .47), expected, atol=2e-13)

    def test_stationarity(self):
        D, B, _ = self.blocks
        H = diags(D) - B
        a = .35
        def rayleigh(alpha):
            z = ref.normalized_exp(B, alpha)
            return z @ (H @ z)
        finite_difference = (rayleigh(a+1e-5)-rayleigh(a-1e-5))/2e-5
        self.assertAlmostEqual(ref.slope(H, B, a), finite_difference, places=7)
        best = ref.fit(H, B, 2/3)
        self.assertLess(abs(ref.slope(H, B, best)), 1e-10)
        self.assertLess(rayleigh(best), rayleigh(best-.01))
        self.assertLess(rayleigh(best), rayleigh(best+.01))

    def test_embedding_and_fidelity(self):
        x = .5
        D, B, _ = self.blocks
        E, V = np.linalg.eigh(x * np.diag(D) - B.toarray()/x)
        trial = ref.solve(self.blocks, 1, x)[2]
        self.assertEqual(trial['trial'], 'fitted')
        self.assertAlmostEqual(trial['gap_J'], E[1]-E[0], places=10)
        z = ref.normalized_exp(B, trial['alpha'])
        self.assertAlmostEqual(trial['fidelity_J'], (z @ V[:,0])**2, places=11)
        # Check the sum of squared residuals against a single application in J+1/2.
        z_expanded = np.zeros(len(self.expanded))
        z_expanded[self.expanded.max(axis=1) <= 1] = z
        d2, b2 = self.large
        r = (x*d2 - trial['energy'])*z_expanded - (b2 @ z_expanded)/x
        self.assertAlmostEqual(np.linalg.norm(r), trial['residual_full'], places=12)

    def test_bundled_data(self):
        # Compare with the independently run cube diagonalizations on shared x.
        with (ref.HERE.parent/'cube_reference'/'cube.csv').open() as f:
            old = {(float(r['jmax']), float(r['x'])): float(r['gap'])
                   for r in csv.DictReader(f)}
        with (ref.HERE/'reference.csv').open() as f:
            runs = list(csv.DictReader(f))
        self.assertEqual(len(runs), 3*len(ref.X_VALUES)*4)
        for J in (.5, 1., 1.5):
            for x in ref.X_VALUES:
                group = {r['trial']: r for r in runs if float(r['x'])==x and float(r['jmax'])==J}
                self.assertEqual(set(group), {'electric','leading','fitted','ritz'})
                for trial, r in group.items():
                    self.assertLessEqual(float(r['eigen_residual_max']),1e-8)
                    self.assertGreaterEqual(float(r['error_J']),-1e-10)
                    self.assertAlmostEqual(float(r['residual_full']),
                          np.hypot(float(r['residual_J']),float(r['leakage'])), places=11)
                    if (J,x) in old:
                        self.assertAlmostEqual(float(r['gap_J']),old[J,x],places=9)
                self.assertAlmostEqual(float(group['electric']['residual_full']),
                                       np.sqrt(6)/x, places=11)
                for key in ('energy','residual_J','residual_full'):
                    for trial in ('electric','leading'):
                        self.assertLess(float(group['fitted'][key]),float(group[trial][key]))


if __name__ == '__main__':
    unittest.main()
