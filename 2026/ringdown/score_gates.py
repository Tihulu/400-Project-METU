"""Score the completed compiled searches, with no feedback to gate_search.py."""
import argparse
import csv
import gzip
import lzma
import math
from pathlib import Path
from statistics import median
from gate_search import ROOT, START, SEEDS, Q, BUDGET, READOUTS, DEP, FLIP, KEY, settings, stem, save
from analyze import ref_modes, score, summarize

OUT = ROOT / 'gate_runs'
FLAGS = ('improved','ever','lost','zero','zero_failed')

def group(r):
    return r['readout'],int(r['mode']),float(r['dep']),float(r['flip'])

def aggregate(rows,step=False):
    adapted = [dict(r,method=(r['readout'],r['dep']),noise=r['flip']) for r in rows]
    results = []
    for row in summarize(adapted,step):
        readout,dep = row.pop('method')
        r = dict(readout=readout,mode=row.pop('mode'),dep=dep,flip=row.pop('noise'),**row)
        members = [x for x in rows if group(x)==group(r) and (not step or x['step']==str(r['step']))]
        assert len(members)==len(SEEDS)==r['n']
        r['median_cost'] = median(float(x['cost' if step else 'final_cost']) for x in members) if not step or r['step'] else ''
        if not step:
            for k in FLAGS:r[k]=sum(x[k] for x in members)
            for k in ('depth','cx'):
                for label,fn in [('min',min),('max',max)]:
                    name = k+'_'+label
                    r[name] = fn(x[name] for x in members)
            r['median_final_cost']=r.pop('median_cost')
            r['shots_per_success']=r['total_shots']/r['wins'] if r['wins'] else ''
        results.append(r)
    return results

def contrasts(summary):
    """Independent samples. Unadjusted Newcombe intervals for probability differences."""
    lookup = {group(r):r for r in summary}
    out = []
    for (a,m,d,e),r in lookup.items():
        comp = []
        if a=='vote': comp.append(('ancilla',d,e))
        if d: comp.append((a,0.,e))
        if e: comp.append((a,d,0.))
        for b,t,f in comp:
            s = lookup[b,m,t,f]
            p,q = r['success_rate'],s['success_rate']
            delta = p-q
            lo = delta-math.hypot(p-r['ci_low'],s['ci_high']-q)
            hi = delta+math.hypot(r['ci_high']-p,q-s['ci_low'])
            out.append(dict(mode=m,readout=a,dep=d,flip=e,other_readout=b,other_dep=t,other_flip=f,
                            delta=delta,low=lo,high=hi))
    return out

def write_xz(file,rows):
    with lzma.open(file,'wt',newline='',preset=6,encoding='utf-8') as f:
        dest=csv.DictWriter(f, fieldnames=list(rows[0]))
        dest.writeheader()
        dest.writerows(rows)

def score_all(folder):
    for key in settings():
        for suffix in ('.csv','.csv.gz'):
            if not (folder/(stem(key)+suffix)).is_file():
                raise FileNotFoundError(f'Incomplete campaign. Missing {stem(key)}{suffix}')
    refs=ref_modes()
    finals=[]
    hist=[]
    OUT.mkdir(exist_ok=True,parents=True)
    for readout in READOUTS:
        raw=[]
        for key in settings():
            if key[0]!=readout:continue
            with open(folder/(stem(key)+'.csv')) as f:h=list(csv.DictReader(f))
            with gzip.open(folder/(stem(key)+'.csv.gz'),'rt') as f:qs=list(csv.DictReader(f))
            assert len(qs)==170 and len(h)==11 and sum(int(q['eval_shots']) for q in qs)==BUDGET
            assert int(h[-1]['shots'])==BUDGET
            for row in h+qs:assert tuple(row[k] for k in KEY)==tuple(map(str,key))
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
            for k in ('depth','cx'):
                r[k+'_min']=min(int(x[k]) for x in qs)
                r[k+'_max']=max(int(x[k]) for x in qs)
            finals.append(r)
            raw.extend(qs)
        write_xz(OUT/f'counts-{readout}.csv.xz',raw)
    save(OUT/'history.csv',hist)
    save(OUT/'runs.csv',finals)
    s=aggregate(finals)
    save(OUT/'summary.csv',s)
    save(OUT/'convergence.csv',aggregate(hist,True))
    save(OUT/'contrasts.csv',contrasts(s))
    for r in s:
        print(group(r),r['wins'],r['wrong'],round(r['median_rel_error']*100,3),flush=True)
    print(len(finals),'runs',sum(int(r['shots']) for r in finals),'shots')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--directory',type=Path,default=ROOT/'gate_jobs')
    args=parser.parse_args()
    score_all(args.directory)
