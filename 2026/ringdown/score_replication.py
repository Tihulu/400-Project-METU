"""Score the fixed 48-seed cohort only after the last iterates have been recorded."""
import argparse,csv,gzip,math
from pathlib import Path
from qiskit import transpile
from analyze import ref_modes,score,summarize
from replicate import ARMS,ROOT,START,Q,BUDGET,SEEDS,settings,stem,init,vote_circuit,save
from ringdown import measurement_circuits,BASES
from optimize import ancilla_circuit,matrix
OUT=ROOT/'replication'
PAIRS=(('ancilla','pauli'),('ancilla','identity'),('ancilla','flip'),('vote','flip'),('ancilla','vote'))

def resources():
    rows=[]
    for mode in START:
        x=init(mode)
        circuits=[('ancilla','Z',ancilla_circuit(matrix(x),x[2:])),('vote','ZZZ',vote_circuit(x))]
        circuits.extend(('pauli',b,c) for b,c in zip(BASES,measurement_circuits(x[2:])))
        for method,basis,circuit in circuits:
            q=transpile(circuit,basis_gates=['rz','sx','x','cx'],optimization_level=1,seed_transpiler=19)
            rows.append(dict(mode=mode,readout=method,basis=basis,qubits=circuit.num_qubits,
                         depth=q.depth(),cx=q.count_ops().get('cx',0)))
    save(OUT/'resources.csv',rows)

def contrasts(rows):
    results=[]
    for m in START:
        g={d['arm']:d for d in rows if int(d['mode'])==m}
        for a,b in PAIRS:
            x,y=g[a],g[b]
            p,q=x['success_rate'],y['success_rate']
            d=p-q
            lo=d-math.hypot(p-x['ci_low'],y['ci_high']-q)
            hi=d+math.hypot(x['ci_high']-p,q-y['ci_low'])
            results.append(dict(mode=m,a=a,b=b,delta=d,low=lo,high=hi))
    return results

def aggregate(rows,step=False):
    # Reuse exactly the first campaign's scoring conventions.
    summary=summarize([dict(r,method=r['arm']) for r in rows],step)
    return [dict(arm=d.pop('method'),**d) for d in summary]

def score_all(folder):
    refs=ref_modes()
    finals=[];hist=[]
    for arm in ARMS:
        raw=[]
        for key in settings():
            if key[0]!=arm:continue
            with open(folder/(stem(key)+'.csv')) as f:h=list(csv.DictReader(f))
            with gzip.open(folder/(stem(key)+'.csv.gz'),'rt') as f:qs=list(csv.DictReader(f))
            assert len(qs)==170 and len(h)==11 and sum(int(q['eval_shots']) for q in qs)==BUDGET
            assert int(h[-1]['shots'])==BUDGET
            for r in h:
                r.update(score(r,refs))
                r['budget']=BUDGET
            hist+=h
            r=h[-1].copy()
            r['final_k']=r.pop('k')
            r['final_cost']=r.pop('cost')
            r.update(final_shots=Q,queries=170,circuits=170*(9 if arm=='pauli' else 1))
            r['improved']=int(h[-1]['rel_error']<h[0]['rel_error'])
            r['ever']=int(any(v['success'] for v in h))
            r['lost']=r['ever']-r['success']
            r['zero']=int(r['final_k']=='0') if arm!='pauli' else ''
            r['zero_failed']=int(r['zero'] and not r['success']) if arm!='pauli' else ''
            finals.append(r)
            raw+=qs
        save(OUT/f'counts-{arm}.csv.gz',raw)
    save(OUT/'history.csv',hist)
    save(OUT/'runs.csv',finals)
    s=aggregate(finals)
    for d in s:
        rows=[r for r in finals if r['arm']==d['arm'] and r['mode']==d['mode']]
        assert len(rows)==len(SEEDS)
        for k in ('improved','ever','lost','zero','zero_failed'):
            d[k]=sum(r[k] for r in rows) if rows[0][k]!='' else ''
        print(d['arm'],d['mode'],d['wins'],d['wrong'],round(d['median_rel_error']*100,3),flush=True)
    save(OUT/'summary.csv',s)
    save(OUT/'convergence.csv',aggregate(hist,True))
    save(OUT/'contrasts.csv',contrasts(s))
    print(len(finals),'runs',sum(int(r['shots']) for r in finals),'shots')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--directory',type=Path,default=ROOT/'replication_jobs')
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    resources()
    score_all(args.directory)
