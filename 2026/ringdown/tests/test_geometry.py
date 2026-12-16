"""Audit the post-hoc geometry control separately from the factorial design."""
import csv
from collections import defaultdict
from itertools import groupby
import lzma
from math import hypot
from statistics import median
import unittest
import numpy as np
from test_allocation import decoded, direction_scale, digest, key
from test_replication import start, replay_step, pars
from test_results import ROOT, references, wilson
from adaptive_search import allocate
from optimize import init

DIR=ROOT/'geometry'

def table(name,base=DIR):
    with (base/(name+'.csv')).open() as f:return list(csv.DictReader(f))

def quota(i,uv,psi):
    if i==0:return [9216]*8
    w=direction_scale(i,uv,psi)
    q=55296*w/w.sum()
    sizes=[2304+int(x) for x in q]
    for j in sorted(range(8),key=lambda j:-(q[j]%1))[:73728-sum(sizes)]:sizes[j]+=1
    return sizes

class TestGeometry(unittest.TestCase):
    def test_constant_variance(self):
        for m in (220,221):
            x=init(m)
            low=[(0,9216)]*16
            high=[(4000 if i%4==0 else 0,9216) for i in range(16)]
            a=allocate('geometry',x,1,low)
            self.assertEqual(a,allocate('geometry',x,1,high))
            self.assertNotEqual(a,allocate('adaptive',x,1,high))
            self.assertEqual(a,quota(1,*start(m)))

    def test_independent_paths_and_rates(self):
        refs=references()
        seen=set()
        jobs=set()
        rates=defaultdict(list)
        hist={(key(r),int(r['step'])):r for r in table('history')}
        sched={(key(r),int(r['step']),int(r['direction'])):int(r['shots']) for r in table('schedule')}
        runs={key(r):r for r in table('runs')}
        self.assertEqual(len(hist),440)
        coords=None
        if (DIR/'coordinates.csv.xz').exists():
            with lzma.open(DIR/'coordinates.csv.xz','rt') as f:coords=iter(list(csv.DictReader(f)))
        with lzma.open(DIR/'counts.csv.xz','rt') as f:
            for ident,group in groupby(csv.DictReader(f),key):
                a,b,m,d,e,seed=ident
                self.assertEqual((a,b,d,e),('compact','geometry',.001,.01))
                self.assertIn(m,(220,221))
                self.assertIn(seed,range(801,821))
                self.assertNotIn(ident,seen)
                seen.add(ident)
                rows=list(group)
                self.assertEqual(len(rows),170)
                self.assertEqual(sum(int(r['eval_shots']) for r in rows),1566720)
                actual=[next(coords) for _ in rows] if coords is not None else []
                uv,psi=start(m)
                r=runs.pop(ident)
                if actual:self.assertEqual(digest([pars(v) for v in actual]),r['params_sha256'])
                for i in range(10):
                    sizes=quota(i,uv,psi)
                    block=rows[17*i:17*i+17]
                    self.assertEqual([sched.pop((ident,i+1,j+1)) for j in range(8)],sizes)
                    cost=[]
                    for j,q in enumerate(block):
                        S=sizes[j//2] if j<16 else 9216
                        self.assertEqual(int(q['eval_shots']),S)
                        self.assertEqual(int(q['cx']),15)
                        self.assertEqual(q['role'],'probe' if j<16 else 'monitor')
                        self.assertEqual(int(q['query']),17*i+j+1)
                        self.assertEqual(int(q['step']),i+1)
                        group_id=9 if j==16 else sorted(set(sizes)).index(S)
                        idx=0 if j==16 else 2*sizes[:j//2].count(S)+j%2
                        js=2130000000+256*(100*((seed-801)*2+m-220)+10*i+group_id)
                        self.assertEqual((int(q['job_seed']),int(q['job_index'])),(js,idx))
                        if idx==0:
                            self.assertNotIn(js,jobs)
                            jobs.add(js)
                        k=decoded(q)
                        self.assertEqual(int(q['k']),k)
                        self.assertEqual(float(q['cost']),4*k/S)
                        cost.append(4*k/S)
                    uv,psi,params=replay_step('vote',i,uv,psi,np.array(cost[:16]))
                    if actual:np.testing.assert_allclose([pars(v) for v in actual[17*i:17*i+17]],params,atol=2e-7,rtol=0.)
                    point=hist[ident,i+1]
                    self.assertEqual(float(point['cost']),cost[-1])
                    np.testing.assert_allclose(pars(point),params[-1],atol=2e-7,rtol=0.)
                z=complex(uv[0],-uv[1])
                z0=refs[m]
                error=abs(z-z0)/abs(z0)
                nearest=min(refs,key=lambda k:abs(refs[k]-z))
                hit=int(error<=.01 and nearest==m)
                self.assertAlmostEqual(float(r['rel_error']),error,delta=2e-7)
                self.assertEqual((hit,nearest),(int(r['success']),int(r['nearest'])))
                rates[m].append((hit,error))
        self.assertEqual(len(seen),40)
        self.assertFalse(sched or runs)
        if coords is not None:self.assertIsNone(next(coords,None))
        for r in table('summary'):
            hits,err=zip(*rates[int(r['mode'])])
            self.assertEqual(len(hits),20)
            self.assertEqual(sum(hits),int(r['wins']))
            self.assertAlmostEqual(float(r['median_rel_error']),median(err),delta=2e-7)
        controls={int(s['mode']):int(s['wins']) for s in table('summary',ROOT/'allocation')
                  if s['encoding']=='compact' and s['allocation']=='adaptive' and float(s['dep'])==.001}
        comparisons=table('contrasts')
        self.assertEqual(len(comparisons),2)
        for r in comparisons:
            m=int(r['mode'])
            x=controls[m]; y=sum(i[0] for i in rates[m])
            pl,pu=wilson(x,20);ql,qu=wilson(y,20)
            p=x/20;q=y/20
            self.assertAlmostEqual(float(r['delta']),p-q)
            self.assertAlmostEqual(float(r['low']),p-q-hypot(p-pl,qu-q))
            self.assertAlmostEqual(float(r['high']),p-q+hypot(pu-p,q-ql))
