"""Run from the project root with python -m unittest two_loop.test_spectrum."""
import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import unittest

import numpy as np
from sympy.physics.wigner import wigner_6j

if __package__:
    from . import spectrum as sp
else:
    import spectrum as sp

ROOT = Path(__file__).resolve().parents[1]


def _table():
    with sp.TABLE.open(encoding="utf-8") as f:
        reader = csv.DictReader(f)
        assert tuple(reader.fieldnames) == sp.Row._fields
        return [sp.Row(*[float(row[k]) for k in sp.Row._fields]) for row in reader]


class TwoSquareSpectrum(unittest.TestCase):
    def test_basis_and_domain(self):
        self.assertEqual([len(sp.basis(j)) for j in sp.CUTOFFS],
                         [4, 11, 42, 215, 1341, 4147, 9401])
        for j in (0., -0.5, .25, float("inf")):
            with self.assertRaises(ValueError):
                sp.basis(j)
        for x in (0., -1., float("nan")):
            with self.assertRaises(ValueError):
                list(sp.scan([.5], [x]))

    def test_exact_6j(self):
        # Compare the rational numerators with Wigner symbols computed
        # independently, including all admissible zero entries.
        states = sp.basis(2)
        _, left, _ = sp.operators(2)
        expected = np.zeros(left.shape)
        for i, (j, r, k) in enumerate(states):
            for t, (u, v, w) in enumerate(states):
                if w != k or abs(u-j) != 1 or abs(v-r) != 1:
                    continue
                symbol = wigner_6j(j/2, r/2, k/2, v/2, u/2, .5)
                d = (j+1)*(r+1)*(u+1)*(v+1)
                expected[t, i] = np.sqrt(d)*float(symbol**2)
        np.testing.assert_allclose(left.toarray(), expected, atol=2e-15, rtol=0)

    def test_strip_matrices(self):
        # Load by file to avoid ambiguity between the strip directory and
        # its module when running the test as part of another package.
        spec = spec_from_file_location("strip_cg_reference", ROOT/"strip"/"strip.py")
        strip = module_from_spec(spec)
        spec.loader.exec_module(strip)
        for cap in (1, 2, 4):
            lookup = {v: i for i, (_, _, v) in enumerate(strip.states(2, cap))}
            order = [lookup[v] for v in sp.basis(cap/2)]
            electric, left, right = sp.operators(cap/2)
            for face, loop in enumerate([left, right]):
                c, ref = strip.operators(2, cap, [face])
                np.testing.assert_array_equal(c[order], electric)
                np.testing.assert_allclose(ref[order, :][:, order].toarray(),
                                           loop.toarray(), rtol=0, atol=4e-15)

    def test_sparse_against_dense(self):
        d, l, r = sp.operators(4)
        traces = l + r
        for x in (.0625, 1., 6.):
            item = sp.levels(x, 4., d, traces)
            dense = np.diag(d*x/2) - traces.toarray()/x
            exact = np.linalg.eigvalsh(dense)[:2]
            np.testing.assert_allclose([item.aE0, item.aE1], exact,
                                       rtol=0, atol=3e-11)

    def test_grid_and_shift(self):
        rows = _table()
        grid = [(j, x) for j in sp.CUTOFFS for x in sp.COUPLINGS]
        self.assertEqual([(r.jmax, r.x) for r in rows], grid)
        size = {j: len(sp.basis(j)) for j in sp.CUTOFFS}
        prev = {}
        for row in rows:
            self.assertEqual(row.states, size[row.jmax])
            self.assertGreater(row.aE0_shifted, 0.)
            self.assertGreater(row.aGap, 0.)
            self.assertAlmostEqual(row.aE0_shifted, row.aE0+4/row.x, places=12)
            self.assertAlmostEqual(row.aE1_shifted, row.aE1+4/row.x, places=12)
            self.assertAlmostEqual(row.aE1-row.aE0, row.aGap, places=12)
            self.assertLess(max(row.residual0, row.residual1), 1e-8)
            # The nested-space min-max test applies to individual levels.
            if row.x in prev:
                old = prev[row.x]
                self.assertLessEqual(row.aE0, old.aE0+3e-10)
                self.assertLessEqual(row.aE1, old.aE1+3e-10)
            prev[row.x] = row

    def test_strip_table_overlap(self):
        records = {(r.jmax, r.x): r for r in _table()}
        matches = 0
        with (ROOT/"strip"/"strip.csv").open(encoding="utf-8") as f:
            for ref in csv.DictReader(f):
                key = float(ref["jmax"]), float(ref["x"])
                if int(ref["plaquettes"]) != 2 or key not in records:
                    continue
                row = records[key]
                matches += 1
                self.assertEqual(row.states, int(ref["states"]))
                for k in ("aE0", "aE1", "aGap"):
                    self.assertAlmostEqual(getattr(row, k), float(ref[k]), delta=2e-10)
        self.assertEqual(matches, 25)


if __name__ == "__main__":
    unittest.main()
