"""Score the separate control and compare it with compact adaptive runs."""
import argparse
import csv
import math
from pathlib import Path
from geometry_control import settings
from score_allocation import ROOT, OUT, score_all, save

CONTROL=ROOT/'geometry'

def compare():
    with (OUT/'summary.csv').open() as f:
        primary={int(r['mode']):r for r in csv.DictReader(f) if r['encoding']=='compact'
                and r['allocation']=='adaptive' and float(r['dep'])==.001}
    with (CONTROL/'summary.csv').open() as f:
        other={int(r['mode']):r for r in csv.DictReader(f)}
    pairs=[]
    for mode in (220,221):
        a,b=primary[mode],other[mode]
        p,q=float(a['success_rate']),float(b['success_rate'])
        delta=p-q
        low=delta-math.hypot(p-float(a['ci_low']),float(b['ci_high'])-q)
        high=delta+math.hypot(float(a['ci_high'])-p,q-float(b['ci_low']))
        pairs.append(dict(mode=mode,dep=.001,flip=.01,encoding='compact',allocation='adaptive',
                          other_encoding='compact',other_allocation='geometry',delta=delta,low=low,high=high))
        print(mode,'adaptive',a['wins'],'geometry',b['wins'],delta,low,high)
    save(CONTROL/'contrasts.csv',pairs)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--directory',type=Path,default=ROOT/'geometry_jobs')
    parser.add_argument('--compare-only',action='store_true')
    args=parser.parse_args()
    if not args.compare_only:score_all(args.directory,CONTROL,settings)
    if (OUT/'contrasts.csv').exists():compare()
