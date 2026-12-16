"""Independent statevector checks for the two-label tridiagonal encoder."""
import csv
from pathlib import Path
import sys
import unittest

import numpy as np
from qiskit.quantum_info import Statevector

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import kernel
import sparse_encoder as sparse


class SparseTest(unittest.TestCase):
    def test_shift_superposition(self):
        rng=np.random.default_rng(81459)
        for q in range(2,7):
            with self.subTest(q=q):
                x=rng.normal(size=(4,1<<q))+1j*rng.normal(size=(4,1<<q))
                x/=np.linalg.norm(x)
                expect=np.stack([np.roll(v,k) for v,k in zip(x,[0,1,-1,0])])
                observed=Statevector(x.ravel()).evolve(sparse.shift(q)).data
                np.testing.assert_allclose(observed,expect.ravel(),atol=1e-12,rtol=0)

    def test_arbitrary_complex_rows(self):
        rng=np.random.default_rng(3785)
        for d in (4,16,64):
            T=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
            T[np.abs(np.subtract.outer(np.arange(d),np.arange(d)))>1]=0
            # Test a zero lower/diagonal pair, complex phases at the edges
            # and two rows supported on the same column.
            T[0,:2]=[0,1j]
            T[1,:3]=[0,1,0]
            T[-1,-2:]=[-1j,0]
            T/=np.linalg.norm(T,axis=1)[:,None]
            enc=sparse.encoder(T)
            self.assertNotIn('unitary',enc.count_ops())
            np.testing.assert_allclose(sparse.top_block(enc),T/2,atol=1e-11,rtol=0)
            native=sparse.compile_encoder(enc)
            np.testing.assert_allclose(sparse.top_block(native),T/2,atol=1e-11,rtol=0)
            x=rng.normal(size=d)+1j*rng.normal(size=d)
            x/=np.linalg.norm(x)
            self.assertAlmostEqual(sparse.statevector_probability(native,x),
                                   np.linalg.norm(T@x)**2/4,places=11)

    def test_validation(self):
        for T in (np.eye(3),np.eye(4)*2,np.ones((4,5)),np.eye(4)[::-1],
                  np.full((4,4),np.nan)):
            with self.assertRaises(ValueError):
                sparse.encoder(T)
        with self.assertRaises(ValueError):
            sparse.encoder_bands(np.r_[0,0,0,1],np.ones(4),np.zeros(4))
        with self.assertRaises(ValueError):
            sparse.statevector_probability(sparse.encoder(np.eye(4)),np.ones(4))

    def test_recorded_controls(self):
        with (ROOT/'data/sparse.csv').open() as f:
            rows=list(csv.DictReader(f))
        self.assertEqual(len(rows),10)
        self.assertEqual({(int(r['mode']),int(r['q'])) for r in rows},
                         {(m,q) for m in kernel.START for q in range(2,7)})
        for r in rows:
            mode,q=int(r['mode']),int(r['q'])
            with self.subTest(mode=mode,q=q):
                rerun=sparse.controls(mode,kernel.START[mode],q)
                for key in ('cx','depth','qubits','seed','n_vectors','d','shots'):
                    self.assertEqual(rerun[key],int(r[key]))
                for key in ('random_expected','random_observed','u','v'):
                    self.assertAlmostEqual(rerun[key],float(r[key]),places=11)
                for key in ('block_error','compiled_error','probability_error','boundary_error'):
                    self.assertLess(float(r[key]),1e-10)
                    self.assertLess(rerun[key],1e-10)


if __name__=='__main__':
    unittest.main()
