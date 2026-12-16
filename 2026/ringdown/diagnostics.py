"""Descriptive post hoc checks. No simulator calls and no changes to the chosen endpoints."""
from collections import defaultdict
import csv
from pathlib import Path
from statistics import median

OUT=Path(__file__).resolve().parent/'experiments'

def derive():
    with (OUT/'history.csv').open() as f:
        groups=defaultdict(list)
        for r in csv.DictReader(f):
            groups[tuple(r[k] for k in ('method','mode','budget','noise','seed'))].append(r)
    by=defaultdict(list)
    for key,rs in groups.items():
        assert [int(r['step']) for r in rs]==list(range(11))
        method,mode,budget,noise,seed=key
        first,last=rs[0],rs[-1]
        initial=float(first['rel_error'])
        zero=last['k']=='0'
        hit=any(int(r['success']) for r in rs)
        by[key[:4]].append(dict(initial=initial,improved=int(float(last['rel_error'])<initial),
            ever=int(hit),lost=int(hit and not int(last['success'])),
            zero=int(zero),zero_failed=int(zero and not int(last['success'])),
            success=int(last['success']),terminal=float(last['rel_error'])))
    assert len(groups)==240 and len(by)==20
    for (m,n,b,e),rs in by.items():
        wins=sum(d['success'] for d in rs)
        assert len(rs)==12 and len({d['initial'] for d in rs})==1
        yield dict(method=m,mode=n,budget=b,noise=e,n=len(rs),initial_rel_error=rs[0]['initial'],
            median_final_rel_error=median(d['terminal'] for d in rs),
            **{name:sum(d[name] for d in rs) for name in ('improved','ever','lost','success')},
            **{name:sum(d[name] for d in rs) if m!='pauli' else '' for name in ('zero','zero_failed')},
            shots_per_observed_success=(len(rs)*int(b)/wins if wins else ''))

if __name__=='__main__':
    rows=list(derive())
    with (OUT/'diagnostics.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
