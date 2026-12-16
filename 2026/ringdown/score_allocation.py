"""Score the four fresh adaptive-search cells per noise setting and target."""
import argparse
import csv
import gzip
import hashlib
import math
import struct
from pathlib import Path
from statistics import median
from adaptive_search import (ROOT, START, SEEDS, Q, BUDGET, ENCODINGS, POLICIES, KEY,
                             ANGLES, settings, stem, save)
from analyze import ref_modes, score, summarize
from score_gates import write_xz, FLAGS

OUT=ROOT/'allocation'
COORDS=('u','v',*ANGLES)
ACTIONS=(('compact','adaptive','dense','adaptive'),
         ('compact','uniform','dense','uniform'),
         ('compact','adaptive','compact','uniform'),
         ('dense','adaptive','dense','uniform'),
         ('compact','adaptive','dense','uniform'))

def group(r):
    return r['encoding'],r['allocation'],int(r['mode']),float(r['dep']),float(r['flip'])

def aggregate(rows,step=False):
    adapted=[dict(r,method=(r['encoding'],r['allocation'],r['dep']),noise=r['flip']) for r in rows]
    results=[]
    for row in summarize(adapted,step):
        a,b,d=row.pop('method')
        r=dict(encoding=a,allocation=b,mode=row.pop('mode'),dep=d,flip=row.pop('noise'),**row)
        members=[x for x in rows if group(x)==group(r) and (not step or int(x['step'])==r['step'])]
        assert len(members)==len(SEEDS)==r['n']
        r['median_cost']=median(float(x['cost' if step else 'final_cost']) for x in members) if not step or r['step'] else ''
        if not step:
            for k in FLAGS:r[k]=sum(x[k] for x in members)
            for k in ('depth','cx','probe_shots'):
                for label,fn in [('min',min),('max',max)]:
                    name=k+'_'+label
                    r[name]=fn(x[name] for x in members)
            r['median_final_cost']=r.pop('median_cost')
            r['shots_per_success']=r['total_shots']/r['wins'] if r['wins'] else ''
            r['median_jobs']=median(x['jobs'] for x in members)
            r['median_spectral_share']=median(x['spectral_share'] for x in members)
        results.append(r)
    return results

def contrasts(summary):
    lookup={group(r):r for r in summary}
    out=[]
    for m,d,e in sorted({k[2:] for k in lookup}):
        for a,b,c,f in ACTIONS:
            r,s=lookup[a,b,m,d,e],lookup[c,f,m,d,e]
            p,q=r['success_rate'],s['success_rate']
            delta=p-q
            lo=delta-math.hypot(p-r['ci_low'],s['ci_high']-q)
            hi=delta+math.hypot(r['ci_high']-p,q-s['ci_low'])
            out.append(dict(mode=m,dep=d,flip=e,encoding=a,allocation=b,
                            other_encoding=c,other_allocation=f,delta=delta,low=lo,high=hi))
    return out

def digest(coordinates):
    return hashlib.sha256(b''.join(struct.pack('<8d',*(float(row[k]) for k in COORDS))
                                   for row in coordinates)).hexdigest()

def score_all(folder,out=OUT,design=settings):
    for key in design():
        for suffix in ('.csv','.csv.gz'):
            if not (folder/(stem(key)+suffix)).is_file():
                raise FileNotFoundError(f'Incomplete campaign. Missing {stem(key)}{suffix}')
    refs=ref_modes()
    finals=[]
    hist=[]
    schedule=[]
    raw=[]
    coords=[]
    out.mkdir(exist_ok=True,parents=True)
    for key in design():
        with open(folder/(stem(key)+'.csv')) as f:h=list(csv.DictReader(f))
        with gzip.open(folder/(stem(key)+'.csv.gz'),'rt') as f:qs=list(csv.DictReader(f))
        assert len(qs)==170 and len(h)==11 and sum(int(q['eval_shots']) for q in qs)==BUDGET
        assert int(h[-1]['shots'])==BUDGET
        meta={k:h[0][k] for k in KEY}
        for row in qs+h:assert all(row[k]==meta[k] for k in KEY)
        for row in h:
            row.update(score(row,refs))
            row['budget']=BUDGET
        hist.extend(h)
        r=h[-1].copy()
        r['final_k']=r.pop('k')
        r['final_cost']=r.pop('cost')
        r.update(final_shots=Q,queries=170,circuits=170)
        r['improved']=int(h[-1]['rel_error']<h[0]['rel_error'])
        r['ever']=int(any(v['success'] for v in h))
        r['lost']=r['ever']-r['success']
        r['zero']=int(int(r['final_k'])==0)
        r['zero_failed']=int(r['zero'] and not r['success'])
        r['jobs']=len({q['job_seed'] for q in qs})
        spent=[]
        for i in range(10):
            g=qs[17*i:17*i+17]
            assert g[-1]['role']=='monitor' and int(g[-1]['eval_shots'])==Q
            assert sum(int(x['eval_shots']) for x in g)==17*Q
            for j in range(8):
                size=int(g[2*j]['eval_shots'])
                assert int(g[2*j+1]['eval_shots'])==size
                schedule.append(dict(**meta,step=i+1,direction=j+1,shots=size))
                spent.append(size)
        r['spectral_share']=sum(s for j,s in enumerate(spent) if j%8>=6)/sum(spent)
        r['probe_shots_min']=min(spent)
        r['probe_shots_max']=max(spent)
        for k in ('depth','cx'):
            r[k+'_min']=min(int(x[k]) for x in qs)
            r[k+'_max']=max(int(x[k]) for x in qs)
        r['params_sha256']=digest(qs)
        finals.append(r)
        for q in qs:coords.append({k:q.pop(k) for k in COORDS})
        raw.extend(qs)
    write_xz(out/'counts.csv.xz',raw)
    write_xz(out/'coordinates.csv.xz',coords)
    save(out/'history.csv',hist)
    save(out/'runs.csv',finals)
    save(out/'schedule.csv',schedule)
    s=aggregate(finals)
    save(out/'summary.csv',s)
    save(out/'convergence.csv',aggregate(hist,True))
    if design is settings:save(out/'contrasts.csv',contrasts(s))
    for r in s:
        print(group(r),r['wins'],r['wrong'],round(r['median_rel_error']*100,3),flush=True)
    print(len(finals),'runs',sum(int(r['shots']) for r in finals),'shots')

    return s

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--directory',type=Path,default=ROOT/'allocation_jobs')
    args=parser.parse_args()
    score_all(args.directory)
