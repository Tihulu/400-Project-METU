"""Audit finite-shot histograms and independently check the compiled anchors."""
import csv
from itertools import product
from pathlib import Path
import sys
import unittest

import numpy as np
from qiskit.quantum_info import Statevector
from scipy.stats import binomtest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kernel import START, bands, matrix
from sample_anchors import ROOT, trial


def read(name):
    with (ROOT / "data" / f"{name}.csv").open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


class AnchorTests(unittest.TestCase):
    def test_histograms(self):
        rows = read("anchors")
        design = product(("dense", "sparse"), (220, 221), range(2, 7))
        self.assertCountEqual([(r["encoding"], int(r["mode"]), int(r["q"])) for r in rows], design)
        self.assertEqual(len({r["seed"] for r in rows}), 20)
        costs = {(name, r["mode"], r["q"]): r for name in ("dense", "sparse") for r in read(name)}
        for r in rows:
            mode, q = int(r["mode"]), int(r["q"])
            name = r["encoding"]
            with self.subTest(mode=mode, q=q, encoding=name):
                width = {"dense": 1, "sparse": 2}[name]
                self.assertEqual(int(r["flags"]), width)
                self.assertEqual(int(r["qubits"]), q+width)
                expected = costs[name, r["mode"], r["q"]]
                self.assertEqual((r["cx"], r["depth"]), (expected["cx"], expected["depth"]))
                fields = [f"c{i:0{width}b}" for i in range(2**width)]
                bins = [int(r[key]) for key in fields]
                self.assertTrue(all(r[key] == "" for key in
                                    ("c0", "c1", "c00", "c01", "c10", "c11") if key not in fields))
                k, n = int(r["k"]), int(r["shots"])
                self.assertGreaterEqual(min(bins), 0)
                self.assertEqual((bins[0], sum(bins), n), (k, n, 65536))
                # Equal amplitudes reduce each row product to a sum of three bands.
                a, b, c = bands(START[mode], 2**q)
                exact = float(np.mean(abs(a+b+c)**2)/4)
                self.assertAlmostEqual(float(r["p_exact"]), exact, places=13)
                self.assertEqual(float(r["p_hat"]), k/n)
                score = (k-n*exact)/np.sqrt(n*exact*(1-exact))
                self.assertAlmostEqual(float(r["z_score"]), score, places=10)
                trial_check = binomtest(k, n, p=exact, alternative="two-sided")
                # Gross-error screen only. A 95% Wilson interval may miss its target.
                self.assertGreater(trial_check.pvalue, 1.e-8)
                interval = trial_check.proportion_ci(confidence_level=.95, method="wilson")
                np.testing.assert_allclose([float(r["low"]), float(r["high"])], interval,
                                           rtol=0, atol=1e-13)

    def test_state_preparation_and_flag_mapping(self):
        for r in read("anchors"):
            q, mode = int(r["q"]), int(r["mode"])
            with self.subTest(mode=mode, q=q, encoding=r["encoding"]):
                qc, native = trial(matrix(START[mode], 2**q), r["encoding"])
                self.assertEqual(qc.num_clbits, int(r["flags"]))
                self.assertEqual(qc.size(), q+native.size()+qc.num_clbits)
                for i, prep in enumerate(qc.data[:q]):
                    self.assertEqual((prep.operation.name, prep.qubits), ("h", (qc.qubits[i],)))
                wires = list(range(q, qc.num_qubits))
                for i, op in enumerate(qc.data[-len(wires):]):
                    self.assertEqual(op.operation.name, "measure")
                    self.assertEqual(op.qubits, (qc.qubits[q+i],))
                    self.assertEqual(op.clbits, (qc.clbits[i],))
                state = Statevector.from_instruction(qc.remove_final_measurements(inplace=False))
                p = state.probabilities(wires)[0]
                self.assertAlmostEqual(p, float(r["p_exact"]), delta=1e-10)


if __name__ == "__main__":
    unittest.main()
