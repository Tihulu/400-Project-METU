"""Make a single offline HTML file from the template, data, and paper."""
from pathlib import Path
import base64,csv,json
from ringdown import block,pauli,LABELS

def load(stem):
    def as_number(t):
        try:return float(t)
        except ValueError:return t
    with open('data/'+stem+'.csv') as f:
        return [{k:as_number(v) for k,v in row.items()} for row in csv.DictReader(f)]

def render(embed=True):
    data={s:load(s) for s in ('modes','convergence','branches','observations','sampling','ordering','ancilla','trace')}
    data['coeff']={}
    for r in data['modes']:
        key='%d_%g'%(r['mode'],r['spin'])
        T=block(complex(r['u_vqe'],-r['v_vqe']),r['spin'])
        data['coeff'][key]=list(zip(LABELS,pauli(T)))
    data['notes']={'mass_detector_solar':68.4,'event_spin':.68,'reference':'qnm 0.4.4',
        'vqe':'Qiskit statevector with BFGS and classical gradients',
        'units':'f Hz, gamma inverse seconds, tau ms. Angles u,v,w,p,q,r in radians. u_ref and v_ref are dimensionless frequencies.',
        'observations':'GW250114, marginal published summaries, no strain refit. See observation DOI fields.'}
    assert all(r['positive']==0 for r in data['ancilla'] if not r['detune'])
    text=Path("template.html").read_text().replace('__DATA__',json.dumps(data,separators=(',',':'),allow_nan=False))
    if embed:
        pdf=base64.b64encode(Path("paper/Ringdown.pdf").read_bytes()).decode('ascii')
        text=text.replace('</script></body>',"const pdfBytes=Uint8Array.from(atob('"+pdf+"'),x=>x.charCodeAt(0));const url=URL.createObjectURL(new Blob([pdfBytes],{type:'application/pdf'}));document.querySelectorAll('a.paper').forEach(x=>x.href=url);</script></body>")
    Path('Ringdown.html').write_text(text)
if __name__=='__main__': render()

