# SPDX-License-Identifier: AGPL-3.0-only
"""Prepare offline browser arrays. No remote requests. Run after generating lab/data."""
from pathlib import Path
from base64 import b64encode
import numpy as np
import csv,json,sys
D=Path(__file__).resolve().parent
DATA=D/'data'
F=D.parent/'further'
def rows(file):
    with file.open(encoding='utf-8') as f:return list(csv.DictReader(f))

def bundle():
    out={'shell':{},'thermal':{},'sky':{}}
    encode=lambda counts:b64encode(counts.astype('<u2').tobytes()).decode()
    for q in range(3,9):
        counts=np.load(DATA/f'counts{q}.npz')
        sites=counts['sites']
        modes=counts['modes']
        table=rows(DATA/f'shell{q}.csv')
        assert len(table)==1600 and sites.shape==(40,40,2**q)
        group=[]
        for i in range(40):
            r=table[i*40]
            point={k:float(r[k]) for k in ('x','flat','exact','refined','projected')}
            fits=[]
            for j,name in enumerate(('two','roto','slsqp','cobyla','aer')):
                sample=[]
                for b in range(8):
                    idx=j*8+b
                    v=table[i*40+idx]
                    assert v['method']==name and v['x']==r['x'] and int(v['repeat'])==b
                    a=[float(v[key]) for key in ('fit','hybrid','both','kinetic','theta0','theta1','theta2','calls','success')]
                    a.extend([encode(sites[i,idx]),modes[i,idx].tolist()])
                    sample.append(a)
                fits.append(sample)
            point['fits']=fits
            group.append(point)
        out['shell'][q]=group
    for v in rows(DATA/'thermal.csv'):
        key=v['q']+'-'+v['shots']
        a=out['thermal'].setdefault(key,[])
        if int(v['repeat'])==0:
            a.append(dict(w=float(v['w']),fit=float(v['fit']),cut=float(v['cutoff']),
                          theta=list(map(float,v['theta'].split())),counts=[],read=[]))
        a[-1]['counts'].append(list(map(int,v['counts'].split())))
        a[-1]['read'].append(float(v['measured']))
    for v in rows(DATA/'bands.csv'):
        key='-'.join((v['q'],v['shots'],str(float(v['mass'])/1e12).removesuffix('.0'),v['z']))
        a=out['sky'].setdefault(key,[])
        a.append({k:float(v[k]) for k in ('kT','full','window','ideal','sampled','p10','p90')})
    out['obs']=[{k:float(z) for k,z in r.items()} for r in rows(F/'egret.csv')]
    out['flux']=[{k:float(z) for k,z in r.items()} for r in rows(F/'hawking.csv')]
    out['grey']=[[float(r['T']) for r in rows(F/'scattering.csv') if int(r['ell'])==ell] for ell in (0,1,2)]
    out['ray']=[{k:float(v) for k,v in r.items()} for r in rows(F/'horizon_qft.csv')]
    out['noise']=[{k:float(v) for k,v in r.items()} for r in rows(F/'field_shots.csv')]
    out['packet']=[{k:v for k,v in r.items()} for r in rows(F/'wave_packet.csv')]
    assert len(out['sky'])==135 and all(len(r)==10 for r in out['sky'].values())
    path=D.parent/'web'/'lab'/'extension.js'
    path.write_text('window.PhysData='+json.dumps(out,separators=(',',':'),allow_nan=False)+';\n',encoding='utf-8')
    print(path.name,path.stat().st_size)
if __name__=='__main__':bundle()
