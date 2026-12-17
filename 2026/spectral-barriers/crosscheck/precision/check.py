"""Recompute the four 64-node probes at a second precision."""
from highprecision import runjob,BASE,mp,Pool,csv

def main():
    with (BASE/'results.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==16
    assert {int(r['dps']) for r in rows}=={55}
    jobs=[(s,h,35,[64]) for s in (1,-1) for h in ('0.0','0.01')]
    with Pool(4) as pool:
        result=sum(pool.map(runjob,jobs),[])
    mp.mp.dps=55
    out=[]
    for r in result:
        original=next(d for d in rows if d['sign']==str(r['sign']) and d['shift']==r['shift'] and d['n']=='64')
        entry={'sign':r['sign'],'shift':r['shift']}
        for key in ('smallest','probe_sv'):
            err=abs(mp.mpf(r[key])/mp.mpf(original[key])-1)
            assert err < (mp.mpf('1e-14') if key=='smallest' else mp.mpf('1e-22'))
            entry[key+'_rel_change']=mp.nstr(err,8)
        out.append(entry)
    with (BASE/'precision_check.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=out[0].keys());writer.writeheader();writer.writerows(out)
    print(out)
if __name__=='__main__':main()
