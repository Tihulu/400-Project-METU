"""Reproduce the English archive from the checked study folder."""
import argparse, base64, hashlib, zipfile
from pathlib import Path

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
CACHES=('allocation/coordinates.csv.xz','geometry/coordinates.csv.xz')
FILES="""ALLOCATION.md adaptive_search.py score_allocation.py check_allocation.py compact.py
geometry_control.py score_geometry.py export_coordinates.py
GATE_RUNS.md check_compiled.py gate_search.py score_gates.py PROFILE.md REPLICATION.md replicate.py score_replication.py benchmark.py fit_strain.py recovery.py README.md SECOND_EVENT.md METHODS.md Ringdown.html Ringdown.ipynb
analyze.py build_site.py check_records.py diagnostics.py figures.py make_notebook.py
optimize.py package_release.py readout.py requirements.txt requirements-lock.txt ringdown.py
second_event.py study.py template.html validation.txt verify.py
paper/Ringdown.pdf paper/Ringdown.tex paper/paper_assets.py paper/outcomes.tex
legacy/Kerr-Ringdown.zip legacy/ARCHIVE.md
interactive/app.js interactive/check_site.cjs interactive/circuits.html
interactive/optimizer.html interactive/radial.html interactive/style.css""".split()
TABLES="""baseline baseline_history convergence diagnostics history references resources
runs second_event second_event_history summary""".split()
LEGACY="""modes convergence branches observations sampling ordering ancilla trace
ancilla_counts counts pauli""".split()
ADDITIONS=('allocation/*.csv','allocation/*.csv.xz','geometry/*.csv','geometry/*.csv.xz',
           'gates/compact_qasm/*.qasm','gate_runs/*.csv','gate_runs/counts-*.csv.xz',
           'paper/*.tex','paper/*.py','paper/figures/*.pdf',
           'replication/*.csv','replication/counts-*.csv.gz',
           'interactive/*.js','interactive/*.cjs','interactive/*.html','interactive/*.css',
           'gates/*.py','gates/*.md','gates/*.csv','gates/qasm/*.qasm',
           'strain/*.py','strain/*.csv','strain/*.npz','strain/*.md')
def members():
    names=FILES+['experiments/'+s+'.csv' for s in TABLES]+['experiments/counts.csv.gz']
    names+=['data/'+s+'.csv' for s in LEGACY]
    for pattern in ADDITIONS:
        names.extend(s.relative_to(HERE).as_posix() for s in HERE.glob(pattern)
                     if not s.name.startswith(('tmp','testbuild','preview-')) and s.is_file())
    for folder in ('allocation','geometry'):
        for item in ('runs.csv','summary.csv','counts.csv.xz','history.csv','contrasts.csv',
                     'schedule.csv','convergence.csv'):
            if folder+'/'+item not in names:raise ValueError('Missing '+folder+'/'+item)
    for name in ('gates/compact_checks.csv','gates/compact_stress.csv','gates/COMPACT.md',
                 'gates/variance_audit.csv','gates/VARIANCE.md','gates/error_contrasts.csv','gates/ERRORS.md','gate_runs/summary.csv','gate_runs/contrasts.csv','gate_runs/history.csv',
                 'gate_runs/counts-vote.csv.xz','gate_runs/counts-ancilla.csv.xz',
                 'gate_runs/convergence.csv','gate_runs/runs.csv','gates/probes.csv',
                 'gates/budget.csv','gates/budget_counts.csv','gates/budget_trials.csv','gates/BUDGET.md',
                 'gates/HANDOFF.md','gates/roundtrip.py','gates/PROBES.md','replication/summary.csv','replication/contrasts.csv','replication/classical.csv',
                 'gates/stress.csv','strain/profile.csv','strain/injection.csv','strain/README.md'):
        if name not in names:raise ValueError('Missing '+name)
    if sum(s.endswith('.npz') for s in names)!=4 or sum(s.endswith('.qasm') for s in names)!=20:
        raise ValueError('Missing strain segments or device probes')
    if sum(s.startswith('replication/counts-') for s in names)!=5:raise ValueError('Missing counts')
    names+=['tests/'+s.name for s in sorted((HERE/'tests').glob('test_*.py'))]
    return [BASE/'LICENSE']+[HERE/n for n in sorted(set(names))]

def release(path,portable=False):
    if path.resolve() in members():raise ValueError("Choose a destination outside the archive inputs")
    path.parent.mkdir(parents=True,exist_ok=True)
    if base64.b64encode((HERE/'paper/Ringdown.pdf').read_bytes()) not in (HERE/'Ringdown.html').read_bytes():
        raise ValueError('Run build_site.py with the finished PDF')
    if not portable and not all((HERE/n).is_file() for n in CACHES):
        raise ValueError("Restore the probe caches with export_coordinates.py or use --portable")
    excluded={HERE/n for n in CACHES} if portable else set()
    entries={p.relative_to(BASE).as_posix():p.read_bytes() for p in members() if p not in excluded}
    entries['SHA256SUMS.txt']=''.join(hashlib.sha256(b).hexdigest()+'  '+n+'\n' for n,b in entries.items()).encode()
    with zipfile.ZipFile(path,'w') as archive:
        for name,value in entries.items():
            zi=zipfile.ZipInfo(name,(2026,12,16,0,0,0))
            zi.external_attr=0o100644 << 16
            archive.writestr(zi,value,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    with zipfile.ZipFile(path) as a:
        if a.testzip() is not None or any(a.read(k)!=v for k,v in entries.items()):
            raise ValueError('Archive verification failed')
    print(path, len(entries),'files',path.stat().st_size,'bytes')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('destination',type=Path,nargs='?',default=BASE/'Kerr-Ringdown.zip')
    p.add_argument('--portable',action='store_true',help='Omit the two regenerable probe coordinate caches')
    args=p.parse_args()
    release(args.destination,args.portable)
