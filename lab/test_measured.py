# SPDX-License-Identifier: AGPL-3.0-only
"""Test the complete Aer record with python -m unittest lab.test_measured."""
from collections import defaultdict
import csv
from pathlib import Path
import unittest

import numpy as np
from numpy.testing import assert_allclose

if __package__:
    from . import measured
else:
    import measured

ex = measured.ex
HERE = Path(__file__).parent


def read(name):
    with (HERE/name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


class MeasuredTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = read("measured.csv")
        cls.summary = read("measured-summary.csv")

    def test_seed_ranges_and_measured_circuit(self):
        qc = measured.circuit(0.)
        self.assertEqual((qc.num_qubits, qc.num_clbits), (4, 4))
        self.assertEqual(qc.count_ops()["measure"], 4)
        seeds = set()
        for x in ex.XS:
            for shots in ex.BUDGETS:
                for stage, count in [(0, 3*ex.REPEATS), (1, ex.REPEATS)]:
                    base = measured.batch_seed(x, shots, stage)
                    seeds.update(base + 2113*i for i in range(count))
        self.assertEqual(len(seeds), len(self.rows)*4)

    def test_full_accounting(self):
        # Reconstruct the training curve and readout without consulting either
        # the noiseless statevector probabilities or the reference energies.
        groups = defaultdict(list)
        count = 0
        for row in self.rows:
            x, shots, seed = float(row["x"]), int(row["shots"]), int(row["seed"])
            V = ex.potential(x)
            def energy(prefix, angle):
                hist = np.array([int(row[f"{prefix}{i}"]) for i in range(ex.N)])
                self.assertEqual(hist.sum(), shots)
                self.assertGreaterEqual(hist.min(), 0)
                return ex.kinetic(angle) + (V @ hist) / shots
            probes = [energy(k, t) for k, t in zip("zpm", ex.PROBES)]
            for value, key in zip(probes, ("probe_zero", "probe_plus", "probe_minus")):
                self.assertAlmostEqual(value, float(row[key]), places=13)
            center, plus, minus = probes
            angle = np.arctan2(minus-plus, plus+minus-2*center)
            self.assertAlmostEqual(angle, float(row["theta"]), places=12)
            estimate = energy("c", angle)
            self.assertAlmostEqual(estimate, float(row["energy"]), places=13)
            self.assertEqual(seed, len(groups[x, shots]))
            groups[x, shots].append(estimate)
            count += 4*shots
        self.assertEqual(count, 27_525_120)
        self.assertEqual(len(self.rows), 3840)
        keys = [(x, s) for x in ex.XS for s in ex.BUDGETS]
        self.assertEqual(list(groups), keys)
        self.assertEqual(len(self.summary), len(keys))
        self.assertEqual([(float(r["x"]), int(r["shots"])) for r in self.summary], keys)
        for key, row in zip(keys, self.summary):
            v = np.array(groups[key])
            self.assertEqual(v.size, ex.REPEATS)
            E0 = np.linalg.eigvalsh(ex.matrix(key[0]))[0]
            stats = [E0, np.mean(v), *np.percentile(v, [50, 10, 90]),
                     np.sqrt(np.mean((v-E0)**2)), np.count_nonzero(v<E0)]
            columns = ("exact", "mean", "median", "p10", "p90", "rmse", "below")
            assert_allclose(stats, [float(row[k]) for k in columns], atol=1e-13, rtol=0)

    def test_aer_replay(self):
        # Exercise all three budgets and the two ends of the radial scan.
        seen = set()
        for x, shots in [(2.2, 4096), (5., 1024), (10., 256)]:
            saved = [r for r in self.rows if float(r["x"]) == x and int(r["shots"]) == shots]
            fresh = measured.batch(x, shots, seen=seen)
            for original, replay in zip(saved, fresh, strict=True):
                self.assertEqual(list(original), list(replay))
                assert_allclose([float(original[k]) for k in replay],
                                list(replay.values()), atol=1e-12, rtol=0)
        self.assertEqual(len(seen), 3*4*ex.REPEATS)


if __name__ == "__main__":
    unittest.main()
