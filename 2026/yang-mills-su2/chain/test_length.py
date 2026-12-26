"""Numerical and algebraic checks of the projected length experiment."""
import csv
from fractions import Fraction as Q
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import unittest

import numpy as np

if __package__:
    from . import length as le
else:
    import length as le


ROOT = Path(__file__).resolve().parents[1]
SPEC = spec_from_file_location("independent_strip", ROOT / "strip/strip.py")
strip = module_from_spec(SPEC)
SPEC.loader.exec_module(strip)


def records(path):
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if tuple(reader.fieldnames) != le.Row._fields:
            raise ValueError("invalid scan header")
        for row in reader:
            yield le.Row(int(row["plaquettes"]), float(row["jmax"]),
                         float(row["x"]), int(row["states"]),
                         *(float(row[k]) for k in le.Row._fields[4:]))


class LengthTests(unittest.TestCase):
    def test_domain_and_single_face(self):
        for n in (False, 0, -1, 1.5, 21):
            with self.assertRaises(ValueError):
                le.bit_operators(n)
        for x in (0, -1, np.nan, np.inf):
            with self.assertRaises(ValueError):
                le.solve(1, x)
        for x in le.COUPLINGS:
            self.assertAlmostEqual(le.solve(1,x).aGap, np.hypot(1.5*x, 2/x))

    def test_independent_clebsch_gordan(self):
        # The raw bases have different orders. Match each by horizontal bits.
        for n in (1, 2, 3, 5, 7):
            d, w = le.bit_operators(n)
            ref_d, ref_w = strip.operators(n, 1)
            perm = [sum(u[i+1] << i for i in range(n))
                    for u, _, _ in strip.states(n, 1)]
            np.testing.assert_array_equal(ref_d, d[perm])
            np.testing.assert_allclose(ref_w.toarray(), w[perm, :][:, perm].toarray(),
                                       rtol=0, atol=5e-15)
            self.assertEqual(w.nnz, n*2**n)
            self.assertEqual((w-w.T).nnz, 0)

    def test_complete_grid_and_overlaps(self):
        rows = list(records(le.TABLE))
        data = {(r.plaquettes,r.x):r for r in rows}
        self.assertEqual(len(data), len(rows))
        self.assertEqual(set(data), {(n,x) for n in le.LENGTHS for x in le.COUPLINGS})
        for r in rows:
            self.assertEqual(r.states, 1 << r.plaquettes)
            self.assertEqual(r.jmax, .5)
            self.assertAlmostEqual(r.aGap, r.aE1-r.aE0, places=12)
            self.assertGreater(r.aGap, 0)
            self.assertLess(max(r.residual0,r.residual1),1e-8)
        count = 0
        for ref in records(ROOT / "strip/strip.csv"):
            key = (ref.plaquettes,ref.x)
            if ref.jmax == .5 and key in data:
                count += 1
                np.testing.assert_allclose(ref[4:7], data[key][4:7], rtol=0, atol=2e-10)
        self.assertEqual(count,48)

    def test_new_seed(self):
        data = {(r.plaquettes,r.x):r for r in records(le.TABLE)}
        for n,x in [(6,1.125),(9,.75),(10,1.5),(12,1.)]:
            alt = le.solve(n, x, seed=7919)
            np.testing.assert_allclose(data[n,x][4:7], alt[4:7], rtol=0, atol=1e-10)

    def test_fixed_cutoff_weak_limit(self):
        for n in (1,2,4,6):
            d, w = le.bit_operators(n)
            eigenvalues = np.linalg.eigvalsh(w.toarray())
            gamma = eigenvalues[-1]-eigenvalues[-2]
            self.assertGreater(gamma, 0)
            for x in (.5, .125, .03125):
                scaled = x*le.solve(n, x, (d,w)).aGap
                self.assertLessEqual(abs(scaled-gamma), 3*(3*n+1)*x*x/8+1e-12)

    def test_uniform_upper_constants(self):
        self.assertEqual(2-Q(16,3)*Q(7,12), -Q(10,9))
        self.assertEqual(Q(16,3)*Q(3,2),8)
        for n in le.LENGTHS:
            self.assertLess(Q(16*n,3*n+1),Q(16,3))


if __name__ == "__main__":
    unittest.main()
