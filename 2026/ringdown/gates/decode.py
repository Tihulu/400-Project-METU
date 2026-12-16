"""Decode one optional external histogram locally, without contacting any service."""
import argparse
import json
from pathlib import Path
from statistics import NormalDist


def decode(counts, readout):
    """Count zeros or majority zeros, reporting a Wilson interval even at k=0."""
    width = {'ancilla':1, 'vote':3}[readout]
    if not isinstance(counts,dict):
        raise ValueError('Expected a JSON object mapping measured strings to counts')
    if any(len(s)!=width or set(s)-{'0','1'} or type(n) is not int or n<0
           for s,n in counts.items()):
        raise ValueError('Invalid bit string or count. Use one register and nonnegative integers.')
    shots=sum(counts.values())
    if not shots:
        raise ValueError('No measurements')
    k=sum(n for s,n in counts.items() if s.count('0')>width//2)
    p=k/shots
    z=NormalDist().inv_cdf(.975)
    h=z*(p*(1-p)/shots+z*z/(4*shots*shots))**.5
    a=p+z*z/(2*shots)
    d=1+z*z/shots
    return {'shots':shots,'decoded_zero_count':k,'decoded_zero_fraction':p,
            'wilson95_low':max(0.,(a-h)/d),'wilson95_high':min(1.,(a+h)/d),
            'uncorrected_cost':4*p}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('readout',choices=['ancilla','vote'])
    parser.add_argument('histogram',type=Path)
    opt=parser.parse_args()
    print(json.dumps(decode(json.loads(opt.histogram.read_text()),opt.readout),indent=2))
