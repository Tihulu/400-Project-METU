"""Circuit validation separate from the finite-shot search.

These tests use exact statevectors only as audit instruments. No value obtained
here is an input to an optimizer update.
"""

from pathlib import Path
import sys
import unittest

import numpy as np
from qiskit import transpile
from qiskit.quantum_info import Statevector

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from check_records import radial
from ringdown import (BASES, circuit, measurement_circuits, outcome_weights,
                      pauli, seed_angles)
from readout import dilation
import optimize
from test_results import records


def inputs():
    """Cover both starts, high spin and trial states away from an eigenmode."""
    rng = np.random.default_rng(20261216)
    for spin in (.0, .68, .90):
        for v in (.08, .24):
            T = np.array(radial(.50 - 1j*v, spin))
            yield T, seed_angles(T)
            yield T, rng.uniform(-np.pi, np.pi, 6)


def probability(circ):
    bare = circ.remove_final_measurements(inplace=False)
    return Statevector.from_instruction(bare).probabilities()


def ideal_cost(T, angles):
    psi = Statevector.from_instruction(circuit(angles)).data
    return np.linalg.norm(T @ psi)**2


class CircuitTests(unittest.TestCase):
    def assert_dilation(self, qc, T, angles):
        self.assertEqual((qc.num_qubits, qc.num_clbits), (3, 1))
        self.assertEqual(qc.count_ops()["measure"], 1)
        self.assertEqual(qc.data[-1].operation.name, "measure")
        self.assertEqual(qc.data[-1].qubits, (qc.qubits[2],))
        gates = [inst for inst in qc.data if inst.operation.name == "unitary"]
        self.assertEqual(len(gates), 1)
        self.assertEqual(tuple(qc.qubits), gates[0].qubits)
        U = gates[0].operation.to_matrix()
        np.testing.assert_allclose(U.conj().T @ U, np.eye(8), atol=2e-12, rtol=0)
        np.testing.assert_allclose(U[:4, :4], T/2, atol=1e-13, rtol=0)
        # Ancilla is q2, the most significant bit. The event is 0, not 1.
        p0 = probability(qc)[:4].sum()
        self.assertAlmostEqual(4 * p0, ideal_cost(T, angles), delta=2e-12)

    def test_original_dilation(self):
        for T, angles in inputs():
            qc, p0 = dilation(T, angles)
            self.assert_dilation(qc, T, angles)
            self.assertAlmostEqual(4*p0, ideal_cost(T, angles), delta=2e-12)

    def test_search_dilation(self):
        for T, angles in inputs():
            qc = optimize.ancilla_circuit(T, angles)
            self.assert_dilation(qc, T, angles)
            psi = Statevector.from_instruction(circuit(angles)).data
            np.testing.assert_allclose(psi, optimize.vector(angles), atol=2e-13, rtol=0)

    def test_compiled_resources(self):
        expected = {}
        for mode in (220, 221):
            x = optimize.init(mode)
            measurements = measurement_circuits(x[2:])
            for basis, qc in zip(BASES, measurements, strict=True):
                expected[mode, "pauli", basis] = qc
            expected[mode, "ancilla", "Z"] = optimize.ancilla_circuit(
                optimize.matrix(x), x[2:])
        for row in records("resources"):
            ident = (int(row["mode"]), row["readout"], row["basis"])
            qc = expected.pop(ident)
            compiled = transpile(qc, basis_gates=["rz", "sx", "x", "cx"],
                                 optimization_level=1, seed_transpiler=19)
            self.assertEqual(int(row["qubits"]), compiled.num_qubits)
            self.assertEqual(int(row["depth"]), compiled.depth())
            self.assertEqual(int(row["cx"]), compiled.count_ops()["cx"])
            np.testing.assert_allclose(probability(compiled), probability(qc),
                                       atol=1e-11, rtol=0)
        self.assertFalse(expected)

    def test_nine_joint_bases(self):
        self.assertEqual(len(set(BASES)), 9)
        for T, angles in inputs():
            circuits = measurement_circuits(angles)
            self.assertEqual(len(circuits), 9)
            weights = pauli(T)
            self.assertAlmostEqual(weights[0], 1., delta=1e-13)
            probabilities = np.array([probability(qc) for qc in circuits])
            cost = weights[0] + np.sum(outcome_weights(weights) * probabilities)
            self.assertAlmostEqual(cost, ideal_cost(T, angles), delta=2e-12)


if __name__ == "__main__":
    unittest.main()
