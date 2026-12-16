"""Refresh the static site from the notebooks' CSV outputs. Run with Python 3."""
import csv, json, shutil
from pathlib import Path
here = Path(__file__).resolve().parent
study = here.parents[1] / '2026/kerr'
def record(row):
    def number(x):
        try:
            return float(x)
        except ValueError:
            return x
    return {k:number(x) for k,x in row.items()}
result = {}
for key in ('scan','trials','summary','aer','basis'):
    with (study/'kerr-results'/f'{key}.csv').open(encoding='utf-8') as f:
        result[key] = [record(row) for row in csv.DictReader(f)]
assert len(result['trials'])==192 and len(result['scan'])==96
(here/'data.js').write_text('// Generated from 2026/kerr/kerr-results by build.py\nconst runs='+
    json.dumps(result,separators=(',',':'))+'\nif(typeof module!=="undefined")module.exports=runs\n',encoding='utf-8')
shutil.copyfile(study/'paper/Kerr-VQE.pdf',here/'Kerr-VQE.pdf')

