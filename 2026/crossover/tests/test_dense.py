"""Reconstruct the compiled dense encoder from its elementary gates."""
import csv
from itertools import product
from pathlib import Path
import sys
import unittest

import numpy as np
from qiskit.quantum_info import Operator
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from dense_encoder import compile_encoder, encoder, errors
from kernel import START, matrix


def elementary_unitary(circuit):
    """Apply gates directly to rows of an identity matrix in little-endian order."""
    rows = np.arange(2**circuit.num_qubits)
    U = np.eye(len(rows), dtype=complex)
    for gate in circuit.data:
        bits = [1 << circuit.find_bit(q).index for q in gate.qubits]
        name = gate.operation.name
        low = rows[(rows & bits[-1]) == 0]
        if name == "cx":
            low = low[(low & bits[0]) != 0]
        high = low + bits[-1]
        if name in ("cx", "x"):
            U[low], U[high] = U[high], U[low]
        elif name == "sx":
            same, other = (1+1j)/2, (1-1j)/2
            a, b = U[low], U[high]
            U[low], U[high] = same*a + other*b, other*a + same*b
        elif name == "rz":
            phase = np.exp(.5j * float(gate.operation.params[0]))
            U[low] *= phase.conjugate()
            U[high] *= phase
        else:
            raise AssertionError(f"Unexpected operation {name}")
    return U * np.exp(1j*float(circuit.global_phase))


class DenseEncoder(unittest.TestCase):
    def test_sweep(self):
        path = Path(__file__).resolve().parents[1] / "data" / "dense.csv"
        with path.open(encoding="utf-8", newline="") as src:
            records = list(csv.DictReader(src))
        self.assertCountEqual([(int(r["mode"]), int(r["q"])) for r in records],
                              product((220, 221), range(2, 7)))
        for r in records:
            mode, q = int(r["mode"]), int(r["q"])
            with self.subTest(mode=mode, q=q):
                d = 2**q
                self.assertEqual(int(r["d"]), d)
                self.assertEqual(int(r["n_last"]), 192)
                self.assertEqual(complex(float(r["z_real"]), float(r["z_imag"])), START[mode])
                T = matrix(START[mode], d, N=192)
                np.testing.assert_allclose(np.linalg.norm(T, axis=1), 1., atol=1e-13)
                self.assertLessEqual(np.linalg.norm(T, ord=2), np.sqrt(3) + 1e-13)
                qc = encoder(T)
                compiled = compile_encoder(qc)
                self.assertEqual(compiled.num_qubits, q+1)
                self.assertEqual(int(r["qubits"]), q+1)
                self.assertEqual(compiled.depth(), int(r["depth"]))
                self.assertEqual(compiled.count_ops()["cx"], int(r["cx"]))
                self.assertEqual(compiled.size(), int(r["cx"])+int(r["single_qubit"]))
                before = Operator(qc).data
                after = elementary_unitary(compiled)
                for U in (before, after):
                    flag = U[:d, :d]
                    gram = flag.conj().T @ flag
                    np.testing.assert_allclose(gram, T.conj().T @ T / 4, atol=1e-10, rtol=0)
                # Independent phase estimate from the largest-modulus matrix element.
                i, j = np.unravel_index(abs(before).argmax(), before.shape)
                phase = np.exp(1j*np.angle(before[i, j] / after[i, j]))
                np.testing.assert_allclose(before, after*phase, atol=1e-10, rtol=0)
                for metric in ("gram_error", "compiled_error", "phase_error"):
                    self.assertTrue(0 <= float(r[metric]) < 1e-9)

    def test_phase_and_rank_deficient_input(self):
        T = np.diag([0., .3, 1., 2.]).astype(complex)
        U = Operator(encoder(T)).data
        residuals = errors(T, U, np.exp(1.7j)*U)
        self.assertLess(max(residuals.values()), 1e-12)

    def test_input_validation(self):
        for bad in (np.eye(3), np.zeros((2, 4)), np.eye(2)*2.1, np.full((2, 2), np.nan)):
            with self.assertRaises(ValueError):
                encoder(bad)


if __name__ == "__main__":
    unittest.main()
