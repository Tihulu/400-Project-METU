# SPDX-License-Identifier: AGPL-3.0-only
"""Tests for the independent target fits and the stored raw readouts."""
import csv
import unittest
import numpy as np
from qiskit.quantum_info import Operator
if __package__:
    from . import radial_targets as rt
else:
    import radial_targets as rt


class TestTargets(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with rt.TABLE.open() as stream:
            cls.rows = list(csv.DictReader(stream))

    def test_flat_and_scan_order(self):
        for mass in (0, 5, 10):
            for back in (False, True):
                product = 1.
                for i, r in enumerate(rt.RADII[::-1] if back else rt.RADII, 1):
                    psi = 1 + mass/(2*r)
                    s = psi**.25/2
                    product *= s
                    if not mass:
                        self.assertEqual(product, 2.**-i)
                    selection = [d for d in self.rows if int(d["M"]) == mass and
                                 float(d["r"]) == r and
                                 d["direction"] in ("local", "back" if back else "forward")]
                    expected = [s, 2*s, product, 2*product, psi**-4]
                    self.assertEqual(len(selection), 5)
                    for d in selection:
                        a = expected[rt.TARGETS.index(d["target"])]
                        self.assertAlmostEqual(float(d["a"])/a, 1., places=12)

    def test_counts_and_ideal(self):
        self.assertEqual(len(self.rows), 3003)
        K = rt.make_operators(rt.ORIGINAL)[0]
        u = Operator(rt.x_circuit(np.zeros(4))).data
        signed = u @ K @ u.conj().T
        np.testing.assert_allclose(signed, np.diag(rt.UNITS*np.pi/32), atol=1e-14)
        keys = set()
        for d in self.rows:
            keys.add(tuple(d[k] for k in ("M", "r", "target", "direction")))
            n = np.array([int(d[f"c{b}"]) for b in range(16)])
            self.assertEqual(sum(n), rt.SHOTS)
            self.assertTrue(np.all(n >= 0))
            predicted = float(d["a"]) * (signed.diagonal().real @ n) / rt.SHOTS
            ref = np.pi/16*float(d["a"])
            self.assertAlmostEqual(float(d["exact"])/ref, 1., places=12)
            self.assertAlmostEqual(float(d["ideal"])/ref, 1., places=12)
            self.assertAlmostEqual(float(d["sampled"])/predicted, 1., places=12)
        self.assertEqual(len(keys), 3003)

    def test_repeat_fits(self):
        specs = list(rt.operators(5)) + list(rt.operators(5, True))
        for spec in (d for d in specs if d["r"] == 1):
            saved = next(d for d in self.rows if int(d["M"]) == 5 and float(d["r"]) == 1
                         and all(d[k] == spec[k] for k in ("target", "direction")))
            sampled, _, counts = rt.fit(spec, rt.SHOTS)
            self.assertAlmostEqual(sampled/float(saved["sampled"]), 1., places=12)
            np.testing.assert_array_equal(counts, [int(saved[f"c{i}"]) for i in range(16)])

    def test_reference_tables(self):
        def read(name):
            with rt.TABLE.with_name(name+".csv").open() as stream:
                return {float(d.get("r") or d["rho"]): d for d in csv.DictReader(stream)}
        old = read("PHYS400-39-radius")
        spatial = read("hamiltonian")
        fields = dict(fixed="fixed", once="reset_only", half="half_only", old="old_loop")
        for d in self.rows:
            if int(d["M"]) == 5 and d["direction"] != "back":
                r, name = float(d["r"]), d["target"]
                expected = spatial[r]["T_slice"] if name == "slice" else old[r][fields[name]]
                np.testing.assert_allclose(float(d["exact"]), float(expected), rtol=1e-10, atol=0)
