"""Generate and gate-simulate representative radial probes. Each file is a single probe."""
from trial import *
from compile_kn import export,rowencoder,OUT
import re
def parse(path):
    defs={};seq=[];where=None
    for line in path.read_text().splitlines():
        line=line.strip()
        if line.startswith('gate '):
            where=line.split()[1];defs[where]=[];continue
        if line=='}':where=None;continue
        if line.startswith(('OPENQASM','include','qreg','creg','measure','//')):continue
        name=line.split()[0]
        if name in defs:seq.extend(defs[name]);continue
        q=tuple(map(int,re.findall(r'[qw]\[?(\d+)',line)))
        expr=name.split('(')
        gates=defs[where] if where else seq
        gates.append((expr[0],q,float(expr[1][:-1]) if len(expr)>1 else 0.))
    return seq
def simulate(seq):
    w=np.eye(64,dtype=complex)[:,0]
    idx=np.arange(64)
    for g,q,x in seq:
        i=idx[(idx&(1<<q[-1]))==0]
        if g=='cx':i=i[(i&(1<<q[0]))>0]
        k=i+(1<<q[-1])
        if g in ('cx','x'):w[i],w[k]=w[k],w[i]
        elif g=='h':w[i],w[k]=(w[i]+w[k])/np.sqrt(2),(w[i]-w[k])/np.sqrt(2)
        elif g=='rz':w[i]*=np.exp(-.5j*x);w[k]*=np.exp(.5j*x)
        elif g=='ry':
            c,s=np.cos(x/2),np.sin(x/2)
            w[i],w[k]=c*w[i]-s*w[k],s*w[i]+c*w[k]
        else:raise ValueError(g)
    return np.linalg.norm(w[idx%8!=0])**2

def examples():
    rows=[]
    for arm in ARMS:
      for sg in (-1,1):
        a=.4;z,u,_=start('K',sg);kind=arm.split('_')[0]
        T=trial_matrix(kind,z,a,u)
        L=schedule(arm,'R',sg,0);m=settings('qsp_row',L)[2]
        name=arm+('_em' if sg==-1 else '_g')
        export(rowencoder(T),6,'R',sg,m,name)
        dest=OUT/(name+'.qasm')
        if kind!='nodal':
            # Coordinate zero represents a constant input in all coefficient bases.
            qasm=dest.read_text()
            qasm=qasm.replace('h q[0];\nh q[1];\nh q[2];\n','')
            dest.write_text(qasm)
        seq=parse(dest)
        cx=sum(g=='cx' for g,_,_ in seq)
        prob=simulate(seq);model=pzero(kind,z,u,a,sg,L)
        assert abs(prob-model)<1e-8 and cx==cost('qsp_row',L)[1]
        rows.append(dict(name=name,spin=a,degree=m,cx=cx,gate_probability=prob,model_probability=model,delta=abs(prob-model)))
    d=pd.DataFrame(rows);d.to_csv(DATA/'examples.csv',index=False)
    print(d.to_string(index=False))
if __name__=='__main__':examples()
