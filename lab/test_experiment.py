# SPDX-License-Identifier: AGPL-3.0-only
"""Cross-check both coordinate systems, the Qiskit trial and every saved readout.

Run from the root with: python -m unittest lab.test_experiment
"""
from collections import defaultdict
import csv
from pathlib import Path
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector
from scipy.linalg import eigh_tridiagonal

if __package__:
    from . import experiment as ex
else:
    import experiment as ex

HERE = Path(__file__).parent


def areal_reference(x, n):
    """Solve the original weighted equation in R without rescaling its state.

    The radial s-wave stiffness is R² sqrt(1−2M/R) and the volume weight
    is R²/sqrt(1−2M/R). Sample the fluxes midway between adjacent sites.
    The symmetric tridiagonal matrix uses the inverse square root of the
    volume weight on either side of the stiffness matrix.
    """
    outer = ex.geometry(x, n)[2]
    R, h = np.linspace(ex.M*x, outer, n+2, retstep=True)
    mid = (R[1:] + R[:-1]) / 2
    flux = mid**2 * np.sqrt(1 - 2*ex.M/mid)
    w = R[1:-1]**2 / np.sqrt(1 - 2*ex.M/R[1:-1])
    d = (flux[1:]+flux[:-1]) / w
    o = -flux[1:-1] / np.sqrt(w[1:]*w[:-1])
    return eigh_tridiagonal(d, o, select='i', select_range=(0, 0),
                            eigvals_only=True)[0] / (2*ex.MASS*h*h)


def table(name):
    with (HERE / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


class ShellTests(unittest.TestCase):
    def test_domain_and_coordinates(self):
        for x in (2., .1, float("inf")):
            with self.assertRaises(ValueError):
                ex.geometry(x)
        with self.assertRaises(ValueError):
            ex.circuit(.2, 15)
        with self.assertRaises(ValueError):
            ex.run(2.2, 0, 1)
        for x in (2.2, 4., 10.):
            s, R, outer = ex.geometry(x)
            origin = ex.distance(x*ex.M)
            assert_allclose(ex.distance(R)-origin, s, atol=1e-11, rtol=0)
            self.assertAlmostEqual(ex.distance(outer)-origin, ex.L, places=10)
            coarse = ex.lowest(x, ex.N)
            fine = ex.lowest(x, ex.REFINED)
            other = areal_reference(x, ex.REFINED)
            self.assertLess(abs(fine-other), abs(coarse-other))
            assert_allclose(fine, other, rtol=3.1e-6, atol=0)

    def test_circuit_equals_sine_modes(self):
        H = ex.matrix(2.2)
        T = H - np.diag(ex.potential(2.2))
        paulis = SparsePauliOp.from_operator(Operator(H), atol=1e-14, rtol=0)
        self.assertEqual(len(paulis), 31)
        assert_allclose(paulis.to_matrix(), H, atol=1e-13)
        self.assertGreater(np.linalg.norm(T @ H - H @ T), 1e-6)
        U = ex.sine()
        assert_allclose(U.T @ U, np.eye(ex.N), atol=1e-14)
        for angle in [0., -.123, np.pi/2, np.pi]:
            state = Statevector.from_instruction(ex.circuit(angle))
            u = U[:, 0]*np.cos(angle/2) + U[:, 1]*np.sin(angle/2)
            assert_allclose(state.data, u, atol=1e-14)
            self.assertAlmostEqual(u @ T @ u, ex.kinetic(angle), places=13)
            self.assertAlmostEqual(state.expectation_value(paulis).real,
                                   ex.kinetic(angle) + ex.probabilities(angle) @ ex.potential(2.2),
                                   places=13)

    def test_saved_runs_and_statistics(self):
        # Recover each noisy readout from the known kinetic operator and
        # its raw position histogram. Also check the underlying exact mean.
        samples = defaultdict(dict)
        for row in table("runs.csv"):
            x, shots, seed = float(row["x"]), int(row["shots"]), int(row["seed"])
            theta, energy = float(row["theta"]), float(row["energy"])
            e0, ep, em = (float(row["probe_"+k]) for k in ("zero", "plus", "minus"))
            self.assertAlmostEqual(theta, np.arctan2(em-ep, ep+em-2*e0), places=13)
            counts = np.array([int(row[f"c{i}"]) for i in range(ex.N)])
            self.assertEqual(counts.sum(), shots)
            self.assertTrue((counts >= 0).all())
            V = ex.potential(x)
            measured = ex.kinetic(theta) + counts @ V / shots
            self.assertAlmostEqual(energy, measured, places=13)
            if x in (2.2, 4., 10.) and seed in (0, 31):
                t, value, histogram = ex.run(x, shots, seed)
                assert_allclose((t, value), (theta, energy), atol=1e-12)
                assert_array_equal(histogram, counts)
            self.assertNotIn(seed, samples[x, shots])
            samples[x, shots][seed] = measured
        expected = {(x, b) for x in ex.XS for b in ex.BUDGETS}
        self.assertEqual(set(samples), expected)
        records = table("results.csv")
        self.assertEqual(len(records), len(expected))
        U = ex.sine()[:, :2]
        for row in records:
            x, shots = float(row["x"]), int(row["shots"])
            expected.remove((x, shots))
            group = samples[x, shots]
            self.assertEqual(set(group), set(range(ex.REPEATS)))
            self.assertEqual(int(row["repeats"]), ex.REPEATS)
            v = np.array(list(group.values()))
            H = ex.matrix(x)
            E0 = np.linalg.eigvalsh(H)[0]
            compressed = np.linalg.eigvalsh(U.T @ H @ U)[0]
            theta, ideal = ex.ideal_fit(x)
            self.assertGreaterEqual(ideal + 1e-14, E0)
            self.assertAlmostEqual(ideal, compressed, places=13)
            p10, median, p90 = np.percentile(v, [10, 50, 90])
            pauli, position = ex.readout_se(x, theta, shots)
            ref = dict(R_in=x*ex.M, R_out=ex.geometry(x)[2], exact=E0, flat=ex.kinetic(0.),
                       refined=ex.lowest(x, ex.REFINED), theta=theta, ideal=ideal,
                       mean=v.mean(), median=median, p10=p10, p90=p90,
                       rmse=np.sqrt(np.mean((v-E0)**2)), below=np.count_nonzero(v<E0),
                       pauli_se=pauli, position_se=position)
            for column, value in ref.items():
                assert_allclose(float(row[column]), value, atol=1e-12, rtol=1e-11,
                                err_msg=f"{column} at x={x}, S={shots}")
        self.assertFalse(expected)


if __name__ == "__main__":
    unittest.main()
