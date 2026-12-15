# SPDX-License-Identifier: AGPL-3.0-only
"""Run python -m unittest discover -s further -p test_radius_shots.py"""
import csv
import unittest
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from qiskit.quantum_info import Statevector

if __package__:
    from . import hawkingrad_fixed as fixed, radius_shots as rs
else:
    import hawkingrad_fixed as fixed
    import radius_shots as rs


class TestRadiusShots(unittest.TestCase):
    def test_x_scores_vs_corrected_matrix(self):
        k, _, op = fixed.make_operators(fixed.ORIGINAL)
        h = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
        h4 = np.kron(np.kron(h, h), np.kron(h, h))
        assert_allclose(h4 @ k @ h4, np.diag(rs.UNITS*np.pi/32), atol=1e-14)
        for r in (.1, 1., 3.9):
            dense = fixed.hamiltonian(r, op).to_matrix()
            self.assertAlmostEqual(np.linalg.eigvalsh(dense)[0], fixed.scale(r)*np.pi/16)

    def test_angle_order_and_redraw_probabilities(self):
        theta = np.array([-.31, 1.2, -.8, -.4])
        probs = Statevector.from_instruction(rs.x_circuit(theta)).probabilities()
        expected = np.prod((1+rs.SIGNS[:, ::-1]*np.sin(theta))/2, axis=1)
        assert_allclose(probs, expected, atol=1e-14)
        # Each X eigenstate must put every sample in the corresponding bin.
        rng = np.random.default_rng(99)
        for k, signs in enumerate(rs.SIGNS):
            counts = rs.measure(signs[::-1]*np.pi/2, 32, rng)
            assert_array_equal(counts, 32*np.eye(16, dtype=int)[k])

    def test_integer_labels_against_qiskit_counts(self):
        rng = np.random.default_rng(42)
        for shots in rs.SHOTS:
            theta = rng.uniform(-np.pi, np.pi, 4)
            direct = rs.measure(theta, shots, np.random.default_rng(50), readout=True)
            fast = rs.measure(theta, shots, np.random.default_rng(50))
            assert_array_equal(fast, direct)

    def test_training_and_fresh_readout(self):
        with patch.object(rs, "measure", wraps=rs.measure) as sampler:
            run = rs.trial(1., 256)
        self.assertEqual(sampler.call_count, 13)
        train = sampler.call_args_list[0].args[2]
        self.assertTrue(all(call.args[2] is train for call in sampler.call_args_list[:-1]))
        self.assertIsNot(sampler.call_args_list[-1].args[2], train)
        self.assertTrue(sampler.call_args_list[-1].kwargs["readout"])
        replay = rs.trial(1., 256)
        assert_array_equal(run["counts"], replay["counts"])
        assert_array_equal(run["theta"], replay["theta"])
        self.assertFalse(np.array_equal(rs.trial(.2, 256)["theta"], run["theta"]))

    def test_table(self):
        with rs.OUTPUT.open(encoding="ascii") as f:
            rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
        self.assertEqual(len(rows), len(rs.RADII)*len(rs.SHOTS))
        self.assertEqual({(d["r"],d["shots"]) for d in rows},
                         {(r,n) for r in rs.RADII for n in rs.SHOTS})
        for d in rows:
            self.assertEqual((d["repeats"], d["seed"], d["train_settings"]),
                             (rs.REPEATS, rs.SEED, 12))
            x = np.array([d[f"c{i}"] for i in range(16)])
            self.assertTrue((x >= 0).all() and (x == x.astype(int)).all())
            self.assertEqual(sum(x), d["shots"])
            theta = np.array([d[f"theta{j}"] for j in range(4)])
            p = np.prod((1+rs.SIGNS[:, ::-1]*np.sin(theta))/2, axis=1)
            n = int(d["shots"])
            stream = np.random.SeedSequence([rs.SEED, round(10*d["r"]), n]).spawn(3)[2]
            replay = np.random.default_rng(stream).choice(16, size=n, p=p)
            assert_array_equal(np.bincount(replay, minlength=16), x)
            unit = fixed.scale(d["r"])*np.pi/32
            self.assertAlmostEqual(d["first"], unit*(x @ rs.UNITS)/sum(x))
            self.assertAlmostEqual(d["exact"], unit*2)
            self.assertTrue(d["exact"]-1e-14 <= d["p10"] <= d["median"] <= d["p90"])
            self.assertGreaterEqual(d["mean"]+1e-14, d["exact"])
            if d["r"] == 1. and d["shots"] == 256:
                regenerated = rs.summary(1., 256)
                for key in regenerated:
                    self.assertAlmostEqual(regenerated[key], d[key])

    def test_invalid_inputs(self):
        for r, shots in [(0,256), (1.01,256), (1.,0), (1.,3.2)]:
            with self.assertRaises(ValueError):
                rs.trial(r, shots)
        with self.assertRaises(ValueError):
            rs.summary(1., 16, repeats=0)
        with self.assertRaises(ValueError):
            rs.x_circuit([0., 0., 0.])


if __name__ == "__main__":
    unittest.main()
