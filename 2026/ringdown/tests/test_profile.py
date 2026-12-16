"""Reproduce the grid and timing with the checked GWOSC segments."""
import unittest,csv
from pathlib import Path
import numpy as np
from strain.check_strain import FS,OFFSETS,load
import fit_strain as fit
from recovery import recovery
ROOT=Path(__file__).resolve().parents[1]
def table(fn):
    with (ROOT/fn).open() as f:return list(csv.DictReader(f))

class StrainProfile(unittest.TestCase):
    def compare_rows(self,run,file):
        saved=table('strain/'+file)
        self.assertEqual(len(run),len(saved))
        for a,b in zip(run,saved):
            self.assertEqual(set(a),set(b))
            for key in a:
                if key=='detector':self.assertEqual(a[key],b[key])
                else:self.assertAlmostEqual(float(b[key]),float(a[key]),delta=1e-6)
    def test_onsets(self):
        for d in fit.PEAK:
            for delay in fit.DELAY:
                gps=(fit.start(d,delay)-32768+round(317.2*FS))/FS-317
                residual=gps-(fit.PEAK[d]+delay*.000337)
                self.assertGreaterEqual(residual,0)
                self.assertLess(residual,1/FS)
    def test_rebuild_profiles(self):
        rows,ctrl=fit.analyze()
        self.assertEqual((len(rows),len(ctrl)),(36,36*22))
        self.compare_rows(rows,'profile.csv')
        self.compare_rows(ctrl,'profile_controls.csv')
        self.assertTrue(all(not r['edge'] for r in rows if r['detector']=='network'))
    def test_least_squares(self):
        # Independent direct residual evaluation at the reported network peak.
        row=next(r for r in table('strain/profile.csv') if r['detector']=='network' and r['samples']=='128' and r['delay']=='10.5')
        f,g=map(float,(row['f'],row['gamma']))
        t=np.arange(128)/FS
        A=np.exp(-g*t[:,None])*np.column_stack([np.cos(2*np.pi*f*t),np.sin(2*np.pi*f*t)])
        gain=0.
        for d in fit.PEAK:
            x=load('GW250114',d)*1e21
            i=fit.start(d,10.5)
            L=fit.whitening(x,128)
            y=np.linalg.solve(L,np.diff(x[i:i+128],n=2))
            m=np.linalg.solve(L,np.diff(A,n=2,axis=0))
            coef=np.linalg.lstsq(m,y,rcond=None)[0]
            gain+=np.linalg.norm(y)**2-np.linalg.norm(y-m@coef)**2
        self.assertAlmostEqual(gain,float(row['gain']),places=7)
    def test_recoveries(self):
        rows=recovery()
        self.compare_rows(rows,'injection.csv')
        nominal=next(r for r in table('strain/profile.csv') if r['detector']=='network' and r['samples']=='128' and r['delay']=='10.5')
        self.assertEqual(len(rows),22)
        for out in rows:
            self.assertEqual((float(nominal['f']),float(nominal['gamma'])),(out['injected_f'],out['injected_gamma']))
    def test_noise_free_signal(self):
        # A purely synthetic signal, a regression test outside both campaigns.
        n=64
        t=np.arange(n)/FS
        x=load('GW250114','H1')*1e21
        i=fit.start('H1',10.5)
        x[i:i+n]=np.cos(2*np.pi*284*t+.44)*np.exp(-310*t)+4*t+2
        scores=fit.profile(x,'H1',n)
        j=scores[:,1,0].argmax()
        self.assertEqual((fit.F[j],fit.G[j]),(284.,310.))
