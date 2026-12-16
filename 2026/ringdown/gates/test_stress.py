"""Verify packaged OpenQASM 2 and noise results independently of the Aer channel."""
import csv
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import stress
from decode import decode
import numpy as np
from qiskit import qasm2
from qiskit.quantum_info import Operator
from optimize import vector
from replicate import vote_circuit


def table(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))


def explicit(qc, dep):
    """Apply gates directly and insert the local partial-trace channel after each CX."""
    size=2**qc.num_qubits
    rho=np.zeros((size,size),complex)
    rho[0,0]=1.
    for inst in qc.remove_final_measurements(inplace=False).data:
        qs=[qc.find_bit(q).index for q in inst.qubits]
        active=sum(1<<q for q in qs)
        bases=[i for i in range(size) if not i&active]
        offsets=[sum(((j>>k)&1)<<q for k,q in enumerate(qs)) for j in range(2**len(qs))]
        order=np.add.outer(bases,offsets).ravel()
        perm=np.ix_(order,order)
        mat=np.kron(np.eye(len(bases)),inst.operation.to_matrix())
        y=mat@rho[perm]@mat.conj().T
        if inst.operation.name=='cx' and dep:
            reduced=np.trace(y.reshape(size//4,4,size//4,4),axis1=1,axis2=3)
            y=(1-dep)*y+dep*np.kron(reduced,np.eye(4)/4.)
        rho[perm]=y
    return np.diag(rho).real.reshape(-1,4).sum(axis=1)


class StressTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.probes=table('circuits.csv')
        cls.records=table('stress.csv')

    def test_strict_roundtrip_and_parameters(self):
        self.assertEqual(len(self.probes),12)
        pars=dict(stress.parameters())
        seen=set()
        for row in self.probes:
            mode,readout,point=int(row['mode']),row['readout'],row['point']
            seen.add((mode,readout,point))
            x=np.array([float(row[k]) for k in ('u','v',*stress.ANGLES)])
            self.assertAlmostEqual(x[0],pars[mode][point][0])
            self.assertAlmostEqual(x[1],pars[mode][point][1])
            # Compare states up to global phase, including alternative SVD signs.
            self.assertAlmostEqual(abs(np.vdot(vector(x[2:]),vector(pars[mode][point][2:]))),1.)
            qc=qasm2.load(str(HERE/row['file']),strict=True)
            orig=(vote_circuit(x) if readout=='vote' else
                  stress.ancilla_circuit(stress.matrix(x),x[2:]))
            self.assertTrue(Operator(qc.remove_final_measurements(inplace=False)).equiv(
                Operator(orig.remove_final_measurements(inplace=False))))
            self.assertEqual(qc.depth(),int(row['depth']))
            self.assertEqual(qc.num_qubits,int(row['qubits']))
            self.assertEqual(qc.count_ops()['cx'],int(row['cx']))
            mapping=[(qc.find_bit(op.qubits[0]).index,qc.find_bit(op.clbits[0]).index)
                     for op in qc.data if op.operation.name=='measure']
            self.assertEqual(sorted(mapping),[(i+2,i) for i in range(qc.num_qubits-2)])
            self.assertAlmostEqual(explicit(qc,0.)[0],
                np.linalg.norm(stress.matrix(x)@vector(x[2:]))**2/4,delta=2e-13)
        self.assertEqual(len(seen),12)

    def test_populations_and_separation(self):
        expected={}
        for probe in self.probes:
            qc=qasm2.load(str(HERE/probe['file']),strict=True)
            for dep in stress.DEP:
                probs=explicit(qc,dep)
                self.assertAlmostEqual(probs.sum(),1.,delta=5e-13)
                for flip in stress.FLIP:
                    channel=np.array([[1.-flip,flip],[flip,1.-flip]])
                    if probe['readout']=='vote':
                        channel=np.kron(channel,np.kron(channel,channel))
                        p=(channel@probs)[[0,1,2,4]].sum()
                    else:
                        p=(channel@probs)[0]
                    key=(probe['mode'],probe['readout'],dep,flip)
                    expected.setdefault(key,{})[probe['point']]=p
        self.assertEqual(len(self.records),24)
        for row in self.records:
            k=(row['mode'],row['readout'],float(row['dep']),float(row['flip']))
            p=expected.pop(k)
            for key in p:
                self.assertAlmostEqual(float(row['p_'+key]),p[key],delta=1e-12)
            gap=p['detuned']-p['fit']
            sd=np.sqrt((p['fit']*(1-p['fit'])+p['detuned']*(1-p['detuned']))/9216)
            self.assertAlmostEqual(float(row['gap']),gap,delta=1e-12)
            self.assertAlmostEqual(float(row['z_9216']),gap/sd,delta=1e-9)
        self.assertFalse(expected)

    def test_external_decoder(self):
        self.assertEqual(decode({'000':3,'001':4,'110':5,'111':7},'vote')['decoded_zero_count'],7)
        self.assertEqual(decode({'0':1,'1':3},'ancilla')['uncorrected_cost'],1)
        self.assertGreater(decode({'1':20},'ancilla')['wilson95_high'],0.)
        for invalid in ({},{'1':3},{'110':-1},{'010':True},{'001':.5},{'10x':4}):
            with self.assertRaises(ValueError):
                decode(invalid,'vote')


if __name__=='__main__':
    unittest.main(verbosity=2)
