"""One-update follow-up. Estimate a shot budget from a known noise model.

This offline design study samples only the 16 first probes. No monitor, search
endpoint or hardware data. Its extra shots are accounted for separately.
"""
from pathlib import Path
import csv
import sys
import lzma
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from gate_search import ROOT, Q, init, vote_circuit, compiler, simulator, paired, save
from optimize import ANGLES
from gates.probes import alignment
import numpy as np

E, D = .01, .001
N = 20

def lookup():
    with (HERE/'probes.csv').open() as f:
        return {(int(r['mode']),float(r['dep'])):r for r in csv.DictReader(f)
                if r['readout']=='vote' and float(r['flip'])==E}

def allocation(table, mode):
    return round(Q*(float(table[mode,0.]['snr'])/float(table[mode,D]['snr']))**2)

def sample(table):
    backend = simulator(D,E)
    records = []
    for mode in (220,221):
        xs, _ = paired(init(mode),0)
        cs = compiler().run([vote_circuit(y) for y in xs],num_processes=1)
        shots = allocation(table,mode)
        for i in range(N):
            job_seed = 2_100_000_000 + 256*((mode-220)*N+i)
            result=backend.run(cs,shots=shots,seed_simulator=job_seed).result()
            if not result.success: raise RuntimeError(result.status)
            for j,(counts,y,c) in enumerate(zip(result.get_counts(),xs,cs,strict=True)):
                if sum(counts.values())!=shots:raise ArithmeticError('incomplete counts')
                k=sum(n for b,n in counts.items() if b.count('0')>=2)
                records.append(dict(mode=mode,seed=601+i,dep=D,flip=E,shots=shots,job_seed=job_seed,
                    job_index=j,k=k,cost=4*k/shots,cx=c.count_ops()['cx'],depth=c.depth(),
                    **dict(zip(('u','v',*ANGLES),y)),**{f'v{z:03b}':counts.get(f'{z:03b}',0) for z in range(8)}))
            print(mode,i+1,shots,flush=True)
    save(HERE/'budget_counts.csv',records)

def evaluate(table):
    batches = {}
    with lzma.open(ROOT/'gate_runs/counts-vote.csv.xz','rt') as f:
        for r in csv.DictReader(f):
            d = float(r['dep'])
            if int(r['query'])<=16 and float(r['flip'])==E and d in (0.,D):
                key = (int(r['mode']),d,Q,int(r['seed']))
                batches.setdefault(key,[]).append(int(r['k']))
    with (HERE/'budget_counts.csv').open() as f:
        for r in csv.DictReader(f):
            key = (int(r['mode']),D,int(r['shots']),int(r['seed']))
            batches.setdefault(key,[]).append(int(r['k']))
    assert len(batches)==N*6
    def expected(mode,dep):
        t=table[mode,dep]
        return np.array([float(t[f'p{i}_plus'])-float(t[f'p{i}_minus']) for i in range(1,9)])
    trials=[]
    for (mode,dep,S,seed),ks in sorted(batches.items()):
        assert len(ks)==16
        p = np.array(ks)/S
        contrast=p[::2]-p[1::2]
        _,update=paired(init(mode),0)
        y=update(4*p)
        trials.append(dict(mode=mode,dep=dep,flip=E,shots=S,seed=seed,
           rms_error=np.sqrt(np.mean((contrast-expected(mode,dep))**2)),
           cosine=alignment(contrast,expected(mode,0.)) if np.linalg.norm(contrast)>0 else '',
           **dict(zip(('u','v',*ANGLES),y))))
    save(HERE/'budget_trials.csv',trials)
    results=[]
    for mode in (220,221):
        for d,S in [(0.,Q),(D,Q),(D,allocation(table,mode))]:
            r=[x for x in trials if x['mode']==mode and x['dep']==d and x['shots']==S]
            assert len(r)==N
            vals=[x['cosine'] for x in r if x['cosine']!='']
            noise=float(table[mode,d]['noise_rms'])*np.sqrt(Q/S)
            signal=float(table[mode,d]['signal_rms'])
            results.append(dict(mode=mode,dep=d,flip=E,shots=S,n=N,
                new_shots=N*16*S if S!=Q else 0,expected_rms=noise,
                empirical_rms=np.sqrt(np.mean([x['rms_error']**2 for x in r])),
                expected_snr=signal/noise,cosine_q25=np.quantile(vals,.25),
                median_cosine=np.median(vals),cosine_q75=np.quantile(vals,.75),undefined=N-len(vals)))
    save(HERE/'budget.csv',results)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['sample','evaluate'])
    if parser.parse_args().stage=='sample':sample(lookup())
    else:evaluate(lookup())
