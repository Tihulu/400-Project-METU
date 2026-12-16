"""Quantum circuit and live first-job checks for the fresh campaign."""

import unittest
from unittest.mock import patch

import numpy as np
from qiskit import transpile
from qiskit.quantum_info import Statevector

from test_replication import (ARMS, MODES, SHOTS, SEEDS, records, searches,
                              noise, pars, kernel, measured)
from test_replay import counts_only
from test_circuits import probability
from ringdown import BASES, circuit, measurement_circuits
import optimize
import replicate


class ReplicationCircuits(unittest.TestCase):
    def test_vote_register_and_effective_flip(self):
        for mode in MODES:
            for offset in (0., .41):
                x = optimize.init(mode)
                x[2:] += offset
                qc = replicate.vote_circuit(x)
                self.assertEqual((qc.num_qubits, qc.num_clbits), (5, 3))
                for i, inst in enumerate(qc.data[-3:]):
                    self.assertEqual(inst.operation.name, "measure")
                    self.assertEqual(inst.qubits, (qc.qubits[i + 2],))
                    self.assertEqual(inst.clbits, (qc.clbits[i],))
                for i, inst in enumerate(qc.data[-5:-3]):
                    self.assertEqual(inst.operation.name, "cx")
                    self.assertEqual(inst.qubits, (qc.qubits[2], qc.qubits[i + 3]))
                bare = qc.remove_final_measurements(inplace=False)
                p = Statevector.from_instruction(bare).probabilities([2, 3, 4])
                psi = Statevector.from_instruction(circuit(x[2:])).data
                p0 = np.linalg.norm(kernel(complex(x[0], -x[1])) @ psi)**2 / 4
                np.testing.assert_allclose(p, [p0] + [0.]*6 + [1-p0], atol=2e-12, rtol=0)
                # Enumerate the readout channel on a single shared ideal bit.
                e = .01
                observed = sum(weight * e**j * (1-e)**(3-j)
                               for ideal, weight in enumerate(p)
                               for observed_bin in (0, 1, 2, 4)
                               for j in [(ideal ^ observed_bin).bit_count()])
                effective = 3*e**2 - 2*e**3
                self.assertAlmostEqual(effective, .000298, delta=1e-14)
                self.assertAlmostEqual(observed, effective + (1 - 2*effective)*p0,
                                       delta=2e-12)

    def test_replication_resources(self):
        expected = {}
        for mode in MODES:
            x = optimize.init(mode)
            for label, qc in zip(BASES, measurement_circuits(x[2:]), strict=True):
                expected[mode, "pauli", label] = qc
            expected[mode, "ancilla", "Z"] = optimize.ancilla_circuit(
                optimize.matrix(x), x[2:])
            expected[mode, "vote", "ZZZ"] = replicate.vote_circuit(x)
        for row in records("resources"):
            ident = (int(row["mode"]), row["readout"], row["basis"])
            qc = expected.pop(ident)
            compiled = transpile(qc, basis_gates=["rz", "sx", "x", "cx"],
                                 seed_transpiler=19, optimization_level=1)
            self.assertEqual(int(row["qubits"]), compiled.num_qubits)
            self.assertEqual(int(row["depth"]), compiled.depth())
            self.assertEqual(int(row["cx"]), compiled.count_ops()["cx"])
            np.testing.assert_allclose(probability(compiled), probability(qc),
                                       atol=1e-11, rtol=0)
        self.assertFalse(expected)

    def test_live_first_jobs(self):
        seen = set()
        for (arm, mode, seed), rows in searches():
            if seed != SEEDS.start:
                continue
            with self.subTest(arm=arm, mode=mode):
                batch = rows[:16]
                backend = optimize.simulator(noise(arm))
                xs = [pars(row) for row in batch]
                stream = int(batch[0]["job_seed"])
                values = (replicate.vote_query(backend, xs, SHOTS, stream) if arm == "vote"
                          else optimize.queries(backend, arm, xs, SHOTS, stream))
                for actual, saved in zip(values, batch, strict=True):
                    self.assertAlmostEqual(actual["cost"], float(saved["cost"]), delta=2e-11)
                    for k, v in actual.items():
                        if k != "cost":
                            self.assertEqual(str(v), saved[k])
                # Feed the production optimizer these fresh first probes and
                # reconstruct subsequent calls from archived histograms.
                index = 0

                def oracle(actual_arm, proposals, shots, stream):
                    nonlocal index
                    self.assertEqual(arm, actual_arm)
                    self.assertEqual(shots, SHOTS)
                    result = []
                    for j, x in enumerate(proposals):
                        saved = rows[index]
                        self.assertEqual(stream, int(saved["job_seed"]))
                        self.assertEqual(j, int(saved["job_index"]))
                        self.assertLess(np.max(abs(x - pars(saved))), 2e-7)
                        if index < 16:
                            result.append(values[index])
                        else:
                            k = "" if arm == "pauli" else int(saved["k"])
                            result.append(dict(k=k, cost=measured(saved)))
                        index += 1
                    return result

                with counts_only(arm), patch.object(replicate, "simulator", lambda _: None):
                    _, raw, _ = replicate.run(arm, mode, seed, oracle=oracle)
                    self.assertEqual(index, 170)
                    self.assertEqual(len(raw), index)
                seen.add((arm, mode))
        self.assertEqual(len(seen), 10)

    def test_production_updater_with_zero_information(self):
        # This is a counterfactual control, never included in the estimates.
        def flat(arm, xs, shots, stream):
            return [dict(k="" if arm == "pauli" else 0, cost=0.) for _ in xs]

        with patch.object(replicate, "simulator", lambda _: None):
            for arm in ARMS:
                for mode in MODES:
                    with self.subTest(arm=arm, mode=mode), counts_only(arm):
                        with patch.object(optimize, "metric", wraps=optimize.metric) as metric:
                            hist, _, _ = replicate.run(arm, mode, SEEDS.start, oracle=flat)
                            self.assertEqual(metric.call_count, 0 if arm == "identity" else 10)
                        for row in hist[1:]:
                            np.testing.assert_allclose(pars(row), pars(hist[0]),
                                                       rtol=0, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
