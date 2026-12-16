"""Independent controls for the literal block and compact probability query."""
import csv
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))

from compact import encoder, compact_circuit
from gate_search import compiler
from gates.compact_checks import phase_match
from gates.test_stress import explicit
from gates.stress import parameters
from optimize import matrix, init, vector
from qiskit import qasm2
from qiskit.quantum_info import Operator
import numpy as np


def data(name):
    with (ROOT/'gates'/name).open() as f:
        return list(csv.DictReader(f))


def exact_phase(A,B):
    # Independent reference phase from a single large coefficient.
    j=np.unravel_index(abs(B).argmax(),B.shape)
    return A*np.exp(1j*np.angle(B[j]/A[j]))


def unitary(qc):
    return Operator(qc.remove_final_measurements(inplace=False)).data


class CompactBlocks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.checks=data('compact_checks.csv')
        cls.stress=data('compact_stress.csv')
        cls.points=dict(parameters())

    def test_literal_and_cost_for_all_inputs(self):
        # Include rank deficiency, degeneracy and a generic non-normal contraction.
        rng=np.random.default_rng(945)
        G=rng.standard_normal((4,4))+1j*rng.standard_normal((4,4))
        matrices=[np.diag([0.,.5,.5,2.]),2*np.eye(4),np.zeros((4,4)),
                  G/np.linalg.norm(G,ord=2)]
        matrices.extend(matrix(x) for pts in self.points.values() for x in pts.values())
        for T in matrices:
            B=T/2
            F=Operator(encoder(T,full=True)).data
            M=Operator(encoder(T,full=False)).data
            np.testing.assert_allclose(F[:4,:4],B,atol=1.e-12,rtol=0.)
            for W in (F,M):
                np.testing.assert_allclose(W.conj().T@W,np.eye(8),atol=2.e-12,rtol=0.)
                block=W[:4,:4]
                np.testing.assert_allclose(block.conj().T@block,B.conj().T@B,
                                           atol=2.e-12,rtol=0.)
            # The complete and trimmed 8-by-8 operators differ only by a unitary
            # acting separately but identically in both flag sectors.
            local=F@M.conj().T
            np.testing.assert_allclose(local,np.kron(np.eye(2),local[:4,:4]),
                                       atol=2.e-12,rtol=0.)
        with self.assertRaises(ValueError):
            encoder(2.01*np.eye(4))

    def test_common_phase_and_compilation(self):
        for mode,pts in self.points.items():
            for x in pts.values():
                T=matrix(x)
                for full in (True,False):
                    c=encoder(T,full=full)
                    A=Operator(c).data
                    B=np.exp(1j*.74)*Operator(compiler().run(c)).data
                    C=phase_match(B,A)
                    np.testing.assert_allclose(C,exact_phase(B,A),atol=3e-12,rtol=0.)
                    self.assertLess(np.linalg.norm(C-A),1e-10)
                    V=C[:4,:4]
                    if full:
                        self.assertLess(np.linalg.norm(V-T/2),1e-10)
                    else:
                        self.assertGreater(np.linalg.norm(V-T/2),1.)
                    np.testing.assert_allclose(V.conj().T@V,T.conj().T@T/4,
                                               atol=2.e-12,rtol=0.)
        # Opposite phases on one sector cannot be removed by one global phase.
        wrong=np.diag([1,1,1,1,-1,-1,1,1])
        self.assertGreater(np.linalg.norm(phase_match(wrong,np.eye(8))-np.eye(8)),1.)

    def test_export_and_noisy_start(self):
        self.assertEqual(len(self.checks),36)
        seen=set()
        for row in self.checks:
            key=(int(row['mode']),row['point'],row['encoding'],row['readout'])
            self.assertNotIn(key,seen)
            seen.add(key)
            mode,point,enc,readout=key
            for field in ('operator_error','query_error','block_error','gram_error','probability_error'):
                self.assertLess(float(row[field]),1e-10)
            enc_cx={'dense':18,'full':10,'flag':7}[enc]
            self.assertEqual(int(row['encoder_cx']),enc_cx)
            self.assertEqual(int(row['cx']),6+enc_cx+2*(readout=='vote'))
            if point!='start':
                self.assertEqual(row['file'],'')
                continue
            if enc=='dense':
                continue
            x=init(mode)
            probe=compact_circuit(x,vote=readout=='vote',full=enc=='full')
            qc=qasm2.load(str(ROOT/'gates'/row['file']),strict=True)
            self.assertEqual(int(row['depth']),qc.depth())
            self.assertEqual(qc.count_ops()['cx'],int(row['cx']))
            target=unitary(probe)
            self.assertLess(np.linalg.norm(exact_phase(unitary(qc),target)-target),1e-10)
            measured=sorted((qc.find_bit(inst.qubits[0]).index,qc.find_bit(inst.clbits[0]).index)
                            for inst in qc.data if inst.operation.name=='measure')
            self.assertEqual(measured,[(j+2,j) for j in range(qc.num_qubits-2)])
            for dep in (0.,.001,.005):
                # Apply the partial-trace channel gate by gate outside Aer.
                p=explicit(qc,dep)
                for flip in (0.,.01):
                    channel=np.array([[1.-flip,flip],[flip,1.-flip]])
                    if readout=='vote':
                        prob=(np.kron(channel,np.kron(channel,channel))@p)[[0,1,2,4]].sum()
                    else:
                        prob=(channel@p)[0]
                    record,=[r for r in self.stress if (int(r['mode']),r['encoding'],r['readout'],
                               float(r['dep']),float(r['flip']))==(mode,enc,readout,dep,flip)]
                    self.assertAlmostEqual(prob,float(record['p_start']),delta=1.e-12)

    def test_grid_partial_trace_and_ideal(self):
        rows={}
        for r in self.stress:
            mode,e,kind,d,f=int(r['mode']),r['encoding'],r['readout'],float(r['dep']),float(r['flip'])
            key=(mode,kind,d,f)
            p=np.array([float(r['p_'+k]) for k in ('start','fit','detuned')])
            self.assertTrue(((p>=0.)&(p<=1.)).all())
            gap=p[2]-p[1]
            sd=np.sqrt(np.sum(p[1:]*(1-p[1:]))/9216)
            self.assertAlmostEqual(float(r['gap']),gap,delta=1e-14)
            self.assertAlmostEqual(float(r['z_9216']),gap/sd,delta=1e-10)
            if not d:
                err=f if kind=='ancilla' else 3*f*f-2*f**3
                for point,prob in zip(('start','fit','detuned'),p):
                    x=self.points[mode][point]
                    direct=np.linalg.norm(matrix(x)@vector(x[2:]))**2/4
                    self.assertAlmostEqual(prob,err+(1-2*err)*direct,delta=1e-12)
            self.assertNotIn(e,rows.setdefault(key,{}))
            rows[key][e]=p
        self.assertEqual(len(rows),24)
        for group in rows.values():
            self.assertEqual(set(group),{'dense','full','flag'})
            np.testing.assert_allclose(group['full'],group['flag'],atol=1e-12,rtol=0.)
        for r in data('stress.csv'):
            key=(int(r['mode']),r['readout'],float(r['dep']),float(r['flip']))
            np.testing.assert_allclose(rows[key]['dense'],
                [float(r['p_'+k]) for k in ('start','fit','detuned')],atol=1e-12,rtol=0.)


if __name__=='__main__':
    unittest.main(verbosity=2)
