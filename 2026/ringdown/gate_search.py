"""Finite-shot optimization after compilation, with CX and assignment noise.

No scoring or noiseless probability interface is used here. Every step uses Aer
histograms from all sixteen probes. The monitor never selects the next step.
"""
import argparse
import time
from functools import lru_cache
from pathlib import Path
from optimize import START, ANGLES, ROOT, init, matrix, paired, ancilla_circuit, save
from replicate import Q, BUDGET, vote_circuit, stem
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error, ReadoutError

READOUTS = ('ancilla','vote')
DEP = (0., .001, .005)
FLIP = (0., .01)
SEEDS = range(501, 521)
KEY = ('readout','mode','dep','flip','seed')

def settings():
    for s in SEEDS:
        for mode in START:
            for d in DEP:
                for e in FLIP:
                    for readout in READOUTS:
                        yield readout,mode,d,e,s

def seed_for(readout, mode, dep, flip, seed, job):
    index = (((seed-501)*2 + mode-220)*3 + DEP.index(dep))*2 + FLIP.index(flip)
    index = 2*index + READOUTS.index(readout)
    return 2_080_000_000 + (index*20+job)*256

@lru_cache(maxsize=1)
def compiler():
    return generate_preset_pass_manager(optimization_level=1, basis_gates=['rz','sx','x','cx'],
                                        seed_transpiler=19)

def simulator(dep,flip):
    nm = NoiseModel()
    if dep:
        nm.add_all_qubit_quantum_error(depolarizing_error(dep,2), ['cx'])
    if flip:
        nm.add_all_qubit_readout_error(ReadoutError([[1-flip,flip],[flip,1-flip]]))
    return AerSimulator(method='density_matrix', noise_model=nm, max_parallel_threads=1,
                        fusion_enable=False, enable_truncation=False)

def sample(backend, readout, xs, job_seed):
    vote = readout == 'vote'
    circuits = [vote_circuit(y) if vote else ancilla_circuit(matrix(y),y[2:]) for y in xs]
    cs = compiler().run(circuits, num_processes=1)
    if not isinstance(cs,list): cs=[cs]
    result = backend.run(cs, shots=Q, seed_simulator=job_seed).result()
    if not result.success: raise RuntimeError(result.status)
    counts = result.get_counts()
    if isinstance(counts,dict): counts=[counts]
    rows = []
    for c,dist in zip(cs,counts,strict=True):
        if sum(dist.values())!=Q: raise ArithmeticError('Incomplete histogram')
        k = sum(n for bits,n in dist.items() if bits.count('0')>len(bits)//2)
        bins = {f'v{i:03b}':dist.get(f'{i:03b}',0) for i in range(8)} if vote else {}
        rows.append(dict(depth=c.depth(),cx=c.count_ops()['cx'],k=k,one=Q-k,cost=4*k/Q,**bins))
    return rows

def run(readout,mode,dep,flip,seed,oracle=sample):
    if readout not in READOUTS or mode not in START or dep not in DEP or flip not in FLIP or seed not in SEEDS:
        raise ValueError('unknown setting')
    start = time.perf_counter()
    meta = dict(zip(KEY,(readout,mode,dep,flip,seed)))
    backend = simulator(dep,flip)
    x = init(mode)
    def state(y): return dict(zip(('u','v',*ANGLES),y))
    history = [dict(**meta,step=0,shots=0,**state(x),k='',cost='')]
    raw = []
    def measure(xs,j):
        js = seed_for(readout,mode,dep,flip,seed,j)
        results = oracle(backend,readout,xs,js)
        for i,(y,r) in enumerate(zip(xs,results,strict=True)):
            raw.append(dict(**meta,step=j//2+1,query=len(raw)+1,job_seed=js,job_index=i,
                            eval_shots=Q,role='monitor' if j%2 else 'probe',**state(y),**r))
        return [r['cost'] for r in results]
    for i in range(10):
        probes,update = paired(x,i)
        x = update(measure(probes,2*i))
        cost = measure([x],2*i+1)[0]
        history.append(dict(**meta,step=i+1,shots=len(raw)*Q,**state(x),k=raw[-1]['k'],cost=cost))
    assert len(raw)*Q == BUDGET
    return history,raw,time.perf_counter()-start

def worker(job):
    key,folder = job
    h,r,t = run(*key)
    for row in h:row['seconds']=t
    save(folder/(stem(key)+'.csv.gz'),r)
    save(folder/(stem(key)+'.csv'),h)
    return stem(key), round(t,3)

if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=7)
    parser.add_argument('--directory',type=Path,default=ROOT/'gate_jobs')
    args=parser.parse_args()
    args.directory.mkdir(exist_ok=True,parents=True)
    for mode in START:init(mode)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for label,elapsed in pool.map(worker,[(c,args.directory) for c in settings()]):
            print(label,elapsed,flush=True)
