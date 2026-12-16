"""Exploratory follow-up, separate from the four-arm experiment.

Retains classical QR scaling and drops only explicit lagged histogram variance
from allocation. Probe counts still drive every step and hence later geometry.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from adaptive_search import ROOT, START, init, worker

def settings():
    for s in range(801,821):
        for m in START:
            yield 'compact','geometry',m,.001,s

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--directory',type=Path,default=ROOT/'geometry_jobs')
    args=parser.parse_args()
    args.directory.mkdir(exist_ok=True,parents=True)
    for m in START:init(m)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for label,elapsed in pool.map(worker,[(c,args.directory) for c in settings()]):
            print(label,elapsed,flush=True)
