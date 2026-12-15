# SPDX-License-Identifier: AGPL-3.0-only
"""Offline checks. Even the optional IBM Runtime check uses a fake backend."""
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose
from qiskit.quantum_info import Statevector
from scipy.constants import c, e, h

if __package__:
    from . import particle, quantum_bridge as bridge
else:
    import particle
    import quantum_bridge as bridge


PACKET = dict(kind="packet", mass_kg=10*particle.SOLAR_KG, x=2.,
              rest_eV=particle.MASSES["electron"], pr=-100000., pt=50000.,
              box_pm=50., k0=-2, shots=8192, seed=400)
HAWKING = dict(kind="hawking", w=.10, shots=4096, seed=400)


class TestBridge(unittest.TestCase):
    def test_packet_position_to_momentum(self):
        qc = bridge.circuit(PACKET)
        self.assertEqual((qc.num_qubits, qc.num_clbits), (4, 4))
        state = Statevector.from_instruction(qc.remove_final_measurements(inplace=False))
        j = np.arange(16)
        psi = np.exp(-(j-7.5)**2/16 - 2j*np.pi*2*j/16)
        fourier = np.exp(2j*np.pi*np.outer(j, j)/16)/4
        prob = abs(fourier.conj().T @ (psi / np.linalg.norm(psi)))**2
        assert_allclose(state.probabilities(), prob, atol=1e-14)
        self.assertEqual(prob.argmax(), 14)  # 1110 is mode -2
        k = np.r_[0:8, -8:0]
        energies = [particle.at_radius(PACKET["mass_kg"], 2., "electron",
                                      -100000.+i*h*c/(e*50e-12), 50000.)["H_eV"] for i in k]
        ref = dict(settings=PACKET, counts={"1110": PACKET["shots"]})
        stats = bridge.summary(ref)
        self.assertEqual(stats["unit"], "eV")
        assert_allclose([stats["mean"], stats["exact"]], [energies[14], prob @ energies], rtol=1e-13)
        self.assertEqual(stats["stderr"], 0)

    def test_hawking_pairs_and_measured_register(self):
        for w in (.02, .10, .6):
            s = dict(HAWKING, w=w)
            qc = bridge.circuit(s)
            self.assertEqual((qc.num_qubits, qc.num_clbits), (6, 3))
            state = Statevector.from_instruction(qc.remove_final_measurements(inplace=False))
            q = np.exp(-8*np.pi*w)
            weights = q**np.arange(8)
            # Rows are the partner and columns the measured occupation.
            assert_allclose(state.probabilities().reshape(8, 8),
                            np.diag(weights/weights.sum()), atol=1e-16)
            stats = bridge.summary(dict(settings=s, counts={"000": 4096}))
            self.assertEqual(stats["unit"], "quanta")
            assert_allclose(stats["exact"], q/(1-q) - 8*q**8/(1-q**8), rtol=1e-13)

    def test_local_reproducibility_and_error(self):
        for s in (PACKET, HAWKING):
            result = bridge.run(s)
            self.assertEqual(result, bridge.run(s))
            self.assertEqual(result["backend"], "StatevectorSampler")
            self.assertIsNone(result["job_id"])
            self.assertEqual(result["settings"], s)
            self.assertEqual(sum(result["counts"].values()), s["shots"])
            stats = bridge.summary(result)
            self.assertLess(abs(stats["mean"]-stats["exact"]), 5*stats["stderr"])
        data = dict(settings=dict(HAWKING, shots=4), counts={"000": 2, "001": 1, "111": 1})
        stats = bridge.summary(data)
        self.assertEqual(stats["mean"], 2.)
        assert_allclose(stats["stderr"], np.std([0, 0, 1, 7], ddof=1)/2)

    def test_invalid_inputs(self):
        for s in (dict(HAWKING, w=.61), dict(HAWKING, w=.01), dict(PACKET, x=1),
                  dict(PACKET, rest_eV=-1), dict(PACKET, box_pm=0), dict(PACKET, k0=5),
                  dict(PACKET, k0=1.5), dict(PACKET, pt=np.nan), dict(PACKET, mass_kg=1e12),
                  dict(PACKET, mass_kg=1e19),  # epsilon too large even though B < D
                  dict(HAWKING, shots=1), dict(HAWKING, seed=True), dict(HAWKING, ibm="fake"),
                  dict(HAWKING, seed=-1), {}, []):
            with self.subTest(settings=s), self.assertRaises(ValueError):
                bridge.circuit(s)
        for counts in ({"000": 4095}, {"0000": 4096}, {"010": -1, "111": 4097}, {"001": 4096.}):
            with self.assertRaises(ValueError):
                bridge.summary(dict(settings=HAWKING, counts=counts))

    def test_cli_round_trip(self):
        with tempfile.TemporaryDirectory() as d:
            src, dest = Path(d)/"experiment.json", Path(d)/"counts.json"
            src.write_text(json.dumps(HAWKING), encoding="utf-8")
            with patch("sys.argv", ["quantum_bridge.py", str(src), "--out", str(dest)]), \
                    patch("sys.stdout", new=io.StringIO()):
                bridge.main()
            self.assertEqual(json.loads(dest.read_text(encoding="utf-8")), bridge.run(HAWKING))

    @unittest.skipUnless(importlib.util.find_spec("qiskit_ibm_runtime"),
                         "Use the optional IBM environment to test the fake backend")
    def test_ibm_runtime_without_network(self):
        from qiskit_ibm_runtime.fake_provider import FakeJakartaV2
        backend = FakeJakartaV2()
        with patch("qiskit_ibm_runtime.QiskitRuntimeService") as service:
            service.return_value.backend.return_value = backend
            for s in (PACKET, HAWKING):
                result = bridge.run(dict(s, shots=128), ibm=backend.name)
                service.return_value.backend.assert_called_with(backend.name)
                self.assertEqual(result["backend"], backend.name)
                self.assertTrue(result["job_id"])
                self.assertEqual(sum(result["counts"].values()), 128)
                self.assertTrue(np.isfinite(bridge.summary(result)["mean"]))


if __name__ == "__main__":
    unittest.main()
