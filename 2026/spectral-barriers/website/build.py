"""Rebuild the standalone study page from the recorded data and finite-size bounds."""
import base64, json
from pathlib import Path
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parents[1]
src = root / 'crosscheck' / 'data'
def table(name): return pd.read_csv(src / name)
def arr(df): return df.to_numpy().tolist()
weights=table('weights.csv').query('shift > 0').copy()
weights['signal']=weights.sv1/np.sqrt(weights.n)
med=weights.groupby(['method','n'])[['signal','weight1']].median()
spectrum={k:arr(med.loc[k]) for k in ('nodal','scaled','modal','integral')}
bounds=pd.read_csv(root/'weighted_bound.csv')
contrast=table('contrast.csv.gz')
pairs={}
for row in bounds.itertuples():
    cell=contrast[(contrast.spin==row.spin)&(contrast.sign==row.sign)&(contrast.n==row.n)&(contrast.method==row.method)].sort_values('degree')
    assert (cell.degree.to_numpy()==2**np.arange(2,26)-1).all()
    pairs[f'{row.spin:.2f}/{row.sign}/{row.method}/{row.n}']=[row.necessary_calls, *cell.contrast.round(9).values]
assert len(pairs)==288
tt=table('transfer_cells.csv')
tt['order']=(tt.policy=='hybrid')*1000+tt.spin*100-tt.sign*.25
cells=arr(tt.sort_values('order')[['hit','strict','cx']])
ref=table('transfer_ref.csv').query('n == 64 and spin > 0.2').sort_values(['spin','sign'],ascending=[True,False])
refs=arr(ref[['re','im','lr','li']])
runs=table('transfer_runs.csv').sort_values('id')
raw=table('transfer_counts.csv.gz')
assert np.array_equal(raw.id,np.repeat(np.arange(1152),100))
assert (raw.shots==64).all() and (raw.clicks<=64).all() and (raw.clicks>=0).all()
assert np.array_equal(raw['index'],np.tile(np.arange(5),23040))
clicks=base64.b64encode(raw.clicks.to_numpy(dtype=np.uint8)).decode()
degrees=[raw[raw.id==i].degree.values[::5].tolist() for i in (0,48,576,624)]
assert len(cells)==24 and len(refs)==12
data=dict(spectrum=spectrum,pairs=pairs,refs=refs,cells=cells,clicks=clicks,degrees=degrees)
tpl=(root/'website/template.html').read_text(encoding='utf8')
assert tpl.count('DATA_PLACEHOLDER')==1
page=tpl.replace('DATA_PLACEHOLDER',json.dumps(data,ensure_ascii=False,separators=(',',':'),allow_nan=False))
(root/'Spectral-Barriers.html').write_text(page,encoding='utf8')
