import unittest
from trial import *
from transfer import NEW
from classical import fastband
from basis import tables
from modal.modal import mat,band
from compare import reference
from exports import simulate,parse,OUT
class Audit(unittest.TestCase):
    def test_spectra(self):
        new=pd.read_csv(DATA/'basis_scan.csv')
        base=pd.read_csv(DATA/'scaling.csv')
        for m in ['nodal','orthogonal']:
            t=new[new.method==m].merge(base,on=['spin','sign','n','shift'])
            self.assertEqual(len(t),144)
            np.testing.assert_allclose(t.x_x,t.x_y,rtol=1e-6,atol=2e-14)
        q=pd.read_csv(DATA.parent/'precision/results.csv')
        self.assertEqual(len(q),16)
        self.assertLess(q.rel_probe_difference.max(),2e-11)
        self.assertLess(pd.read_csv(DATA.parent/'precision/precision_check.csv').probe_sv_rel_change.max(),1e-22)
    def test_coordinates(self):
        for n in (8,16,32):
            z=.44-.09j;u=4.25+.01j
            M=operator('nodal',z,.35,u,n)
            for meth in ['orthogonal','scaled','integral']:
                B=tables(n,meth)[0]
                self.assertEqual(np.linalg.matrix_rank(B),n)
                R=M@B
                np.testing.assert_allclose(R/np.linalg.norm(R,axis=1)[:,None],operator(meth,z,.35,u,n),rtol=0,atol=2e-10)
    def test_assembly(self):
        for n in [8,16,64,256]:
            for a in [.20,.45]:
                for sg in (-1,1):
                    z,u,_=start('K',sg)
                    T=mat(z,a,u,n)
                    np.testing.assert_allclose(T,modal_fast(z,a,u,n),atol=3e-10)
                    np.testing.assert_allclose(band(z,a,u,n),fastband(z,a,u,n),atol=3e-10)
    def test_gates(self):
        g=pd.read_csv(DATA/'examples.csv')
        self.assertEqual(len(g),12)
        for r in g.itertuples():
            seq=parse(OUT/(r.name+'.qasm'))
            self.assertAlmostEqual(r.model_probability,simulate(seq),places=8)
            self.assertEqual(r.cx,112*r.degree+6*(r.degree-1))
    def test_no_root_or_svd_in_trials(self):
        from unittest.mock import patch
        import operators
        with patch.object(operators,'eigvals',side_effect=AssertionError),patch.object(operators,'solve',side_effect=AssertionError),patch.object(np.linalg,'svd',side_effect=AssertionError),patch.object(np.linalg,'solve',side_effect=AssertionError),patch.object(np.linalg,'inv',side_effect=AssertionError):
            pzero.cache_clear()
            for arm in ARMS:trajectory(arm,.32,-1,205,64,111)
    def test_contrast(self):
        d=pd.read_csv(DATA/'contrast.csv.gz')
        self.assertTrue(d.ref_p.between(-1e-6,1+1e-6).all() and d.offset_p.between(-1e-6,1+1e-6).all())
        self.assertEqual(len(d),6*2*6*4*24)
        self.assertEqual(len(d.query("method=='scaled' and n==256 and contrast>=0.1").groupby(['spin','sign'])),12)
    def test_classical(self):
        d=pd.read_csv(DATA/'transfer_ref.csv')
        self.assertTrue(d.success.all())
        self.assertLess(d.ref_diff.max(),1e-10)
        self.assertLess(d.lambda_diff.max(),1e-10)
        self.assertEqual(len(d[d.method=='modal']),12)
        c=pd.read_csv(DATA/'classical.csv')
        self.assertEqual(len(c),360)
        self.assertLess(c.freq_err.max(),1e-4)
    def test_all_counts(self):
        for prefix,total,tag in [('main',1728,7320),('transfer',1152,7321)]:
            f=pd.read_csv(DATA/(prefix+'_runs.csv'),float_precision='round_trip')
            d=pd.read_csv(DATA/(prefix+'_counts.csv.gz'),float_precision='round_trip')
            self.assertEqual(len(d),total*100);self.assertEqual(len(f),total)
            if prefix=='main':refs=reference()
            else:
                t=pd.read_csv(DATA/'transfer_ref.csv').query('n==64')
                refs={(r.spin,r.sign):(complex(r.re,r.im),complex(r.lr,r.li)) for r in t.itertuples()}
            it=iter(d.itertuples())
            for row in f.itertuples():
                z,u,r=start('K',row.sign);costsum=0
                for j in range(10):
                    for op in r:
                        vals=[]
                        for i,v in enumerate(DIR):
                            x=next(it);costsum+=x.cx
                            self.assertEqual((row.id,j,op,i,row.shots,schedule(row.arm,op,row.sign,j)),(x.id,x.step,x.op,x.index,x.shots,x.L))
                            self.assertAlmostEqual(complex(x.re,x.im),z+(r[op]*v if op=='R' else 0),places=13)
                            self.assertAlmostEqual(complex(x.lr,x.li),u+(r[op]*v if op=='A' else 0),places=13)
                            self.assertEqual(x.cx,(118*x.degree-6)*x.shots)
                            self.assertTrue(0<=x.clicks<=x.shots);vals.append(x.clicks)
                        delta,r[op]=move(vals,r[op],0)
                        if op=='A':u+=delta
                        else:z+=delta
                self.assertAlmostEqual(complex(row.re,row.im),z,places=13)
                self.assertAlmostEqual(complex(row.lr,row.li),u,places=13)
                self.assertEqual(costsum,row.cx)
                Z,U=refs[row.spin,row.sign]
                err=max(abs(z-Z)/abs(Z),abs(u-U)/abs(U))
                nearer=abs(z-Z)<=abs(z-refs[row.spin,-row.sign][0])
                self.assertEqual(row.hit,int(nearer and err<=.01))
                self.assertEqual(row.strict,int(nearer and err<=.001))
            for row in f.groupby(['arm','spin','sign']).head(1).itertuples():
                h=trajectory(row.arm,row.spin,row.sign,row.seed,row.shots,tag)[-1]
                self.assertEqual([x[-3] for x in h],d[d.id==row.id].clicks.tolist())
            print(prefix,total,'searches',d.shots.sum(),'ideal shots',d.cx.sum(),'logical CNOTs')
if __name__=='__main__':unittest.main(verbosity=2)
