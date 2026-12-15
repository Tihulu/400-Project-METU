# SPDX-License-Identifier: AGPL-3.0-only
"""Checks against the archived source text, the X basis and the poster model."""

import itertools
import json
from pathlib import Path
import re
import unittest

import numpy as np
from numpy.testing import assert_allclose
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector

from model import RADII, kinetic, oscillator, scale, sweep

ROOT = Path(__file__).resolve().parents[1]
TOL = 1e-12


class TestModel(unittest.TestCase):
    def test_truncated_oscillator(self):
        h1, h2 = oscillator()
        expected = np.arange(16) + 0.5
        expected[-1] = 7.5
        assert_allclose(h1, np.diag(expected), atol=TOL, rtol=0)
        self.assertAlmostEqual(np.linalg.eigvalsh(h2)[0], 1.0)

    def test_pauli_coefficients(self):
        op = SparsePauliOp.from_operator(Operator(kinetic()))
        expected = {'IIII': 9, 'XIII': 1, 'IXII': 3, 'IIXI': 3, 'IIIX': 2,
                    'XXII': 2, 'IXXI': 2, 'IIXX': 2}
        self.assertEqual(len(op), len(expected))
        for word, c in op.to_list():
            assert_allclose(c, expected[word] * np.pi / 32, rtol=0, atol=TOL)

    def test_archived_operator(self):
        # Read the literal Opflow coefficients. Never run notebook code.
        nb = json.loads((ROOT / 'hawkingradipytsim.ipynb').read_text(encoding='utf-8'))
        cells = [''.join(c['source']) for c in nb['cells']]
        sources = [(ROOT / 'hawkingrad.py').read_text(encoding='utf-8'),
                   next(c for c in cells if 'Hp = ((' in c)]
        for source in sources:
            block = source.split('Hp = ', 1)[1].split('\n\n', 1)[0]
            terms = re.findall(r'\(([0-9.]+)\)\s*\*\s*([IX](?:\s*\^\s*[IX]){3})', block)
            self.assertEqual(len(terms), 8)
            pairs = [(re.sub('[^IX]', '', word), float(c)) for c, word in terms]
            assert_allclose(SparsePauliOp.from_list(pairs).to_matrix(), 2 * kinetic(),
                            rtol=0, atol=TOL)

    def test_x_basis(self):
        k = kinetic()
        assert_allclose(k, k.conj().T, atol=TOL, rtol=0)
        energies = {}
        for signs in itertools.product('+-', repeat=4):
            label = ''.join(signs)
            vector = Statevector.from_label(label).data
            energies[label] = np.vdot(vector, k @ vector).real
            assert_allclose(k @ vector, energies[label] * vector, atol=TOL, rtol=0)
        self.assertEqual(min(energies, key=energies.get), '+-+-')
        self.assertAlmostEqual(min(energies.values()), np.pi / 16)
        assert_allclose(sorted(energies.values()), np.linalg.eigvalsh(k), atol=TOL, rtol=0)

    def test_sweep(self):
        ref, old = sweep(kinetic())
        backwards, old_backwards = sweep(kinetic(), RADII[::-1])
        self.assertEqual(len(ref), 39)
        assert_allclose(ref, scale(RADII) * np.pi / 16, atol=TOL, rtol=0)
        assert_allclose(ref, backwards[::-1], atol=TOL, rtol=0)
        self.assertFalse(np.allclose(old, old_backwards[::-1]))
        assert_allclose(old[[0, 9, -1]], [0.44337706791, 0.04463914968, 1.7975732234e-8],
                        atol=0, rtol=1e-9)

    def test_invalid_radii(self):
        for r in (0, -1, np.nan, np.inf):
            with self.assertRaises(ValueError):
                scale(r)


if __name__ == '__main__':
    unittest.main()
