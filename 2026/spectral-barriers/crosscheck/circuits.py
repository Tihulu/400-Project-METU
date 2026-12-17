"""Generate executable OpenQASM 2 zero-bin filters and verify elementary gates."""
from search import *
from pathlib import Path
CIR=Path(__file__).parent/'circuits'
CIR.mkdir(exist_ok=True)
def mux(theta,kind):
    # cyclic Gray walk implementing a Walsh expansion on 2d controls
    theta=theta.ravel()
    N=theta.size
    anc=N.bit_length()-1
    k=np.arange(N)
    gray=k^(k>>1)
    for i,g in enumerate(gray):
        angles=np.array([(-1)**int(g&j).bit_count() for j in k])
        yield (kind,(anc,),float(angles@theta/N))
        bit=int(g^gray[(i+1)%N]).bit_length()-1
        yield ('cx',(bit,anc),0.)

def encoder(T):
    d=len(T).bit_length()-1
    assert len(T)==1<<d
    return ([('h',(q,),0.) for q in range(d,2*d)]+
            list(mux(2*np.arccos(np.clip(abs(T),0,1)),'ry'))+
            list(mux(-2*np.angle(T),'rz'))+
            [('h',(q,),0.) for q in range(d)])

def flip(clock,zero):
    # Apply minus iff control = 1 and every signal ancilla is 0.
    qlist=[clock]+list(zero)
    for j in zero:yield ('x',(j,),0.)
    for mask in range(1,1<<len(qlist)):
        ids=[j for i,j in enumerate(qlist) if (mask>>i)&1]
        for j in ids[:-1]:yield ('cx',(j,ids[-1]),0.)
        yield ('u1',(ids[-1],),np.pi*(-1)**(len(ids)-1)/2**(len(qlist)-1))
        for j in ids[:-1][::-1]:yield ('cx',(j,ids[-1]),0.)
    for j in zero:yield ('x',(j,),0.)
def cwalk(U,d):
    f=2*d;c=f+1
    return (U+list(flip(c,[*range(d),f]))+
            [(g,q,-a) for g,q,a in U[::-1]]+
            list(flip(c,[*range(d,2*d),f]))+[('z',(c,),0.)])
def simulate(gates,n):
    # Each column is a computational-basis input, little-endian qubit numbering.
    out=np.eye(2**n,dtype=complex)
    ids=np.arange(2**n)
    for name,q,t in gates:
        idx=ids[ids&(1<<q[-1])==0]
        if name=='cx':idx=idx[idx&(1<<q[0])!=0]
        j=idx+(1<<q[-1])
        if name in ('cx','x'):out[idx],out[j]=out[j],out[idx]
        elif name=='h':out[idx],out[j]=(out[idx]+out[j])/np.sqrt(2),(out[idx]-out[j])/np.sqrt(2)
        elif name=='ry':
            a,b=np.cos(t/2),np.sin(t/2)
            out[idx],out[j]=a*out[idx]-b*out[j],b*out[idx]+a*out[j]
        elif name=='rz':out[idx]*=np.exp(-.5j*t);out[j]*=np.exp(.5j*t)
        elif name=='u1':out[j]*=np.exp(1j*t)
        elif name=='z':out[j]*=-1
        else:raise ValueError(name)
    return out

def write_qasm(op,T,L,tag):
    d=len(T).bit_length()-1
    n=2*d+1;k=L.bit_length()-1
    gates=cwalk(encoder(T),d)
    wire=[f'w{i}' for i in range(n+1)]
    lines=['OPENQASM 2.0;','include "qelib1.inc";','gate walk '+','.join(wire)+' {']
    for name,q,theta in gates:
        par=f'({theta:.17f})' if name in ('rz','ry','u1') else ''
        lines.append('  '+name+par+' '+','.join(wire[j] for j in q)+';')
    lines+=['}',f'qreg q[{n+k}];',f'creg outbits[{k}];']
    if op=='R':lines.extend(f'h q[{i}];' for i in range(d))
    else:lines.append('// For the mixed ensemble use all column inputs with equal probability. Here j = 0.')
    for j in range(k):
        lines+=[f'h q[{n+j}];']
        lines+=['walk '+','.join(f'q[{i}]' for i in [*range(n),n+j])+';']*(1<<j)
        lines+=[f'h q[{n+j}];']
    lines+=[f'measure q[{n+j}] -> outbits[{j}];' for j in range(k)]
    (CIR/(tag+'.qasm')).write_text('\n'.join(lines)+'\n')
    depth=np.zeros(n+1,int)
    for _,q,_ in gates:depth[list(q)]=max(depth[list(q)])+1
    return dict(block_cx=sum(g=='cx' for g,_,_ in encoder(T)),walk_cx=sum(g=='cx' for g,_,_ in gates),
                walk_depth=int(depth.max()),walk_gates=len(gates),qubits=n+k)
def verify(T,L,op):
    D=len(T);d=D.bit_length()-1;n=2*d+1;N=1<<n
    U=encoder(T)
    V=simulate(U,n)
    block_err=abs(V[np.arange(D)*D,:D]-T/D).max()
    W=simulate(cwalk(U,d),n+1)
    F=V.copy();F[np.arange(D)*D]*=-1
    F=V.conj().T@F;F[D:]*=-1
    err=max(abs(W[:N,:N]-np.eye(N)).max(),abs(W[N:,N:]-F).max(),abs(W[N:,:N]).max(),abs(W[:N,N:]).max())
    P=W[N:,N:].copy()
    state=np.eye(N,dtype=complex)[:,:D]
    if op=='R':state=state.sum(axis=1,keepdims=True)/np.sqrt(D)
    for j in range(L.bit_length()-1):
        state=(state+P@state)/2
        if j<L.bit_length()-2:P=P@P
    prob=np.linalg.norm(state)**2/state.shape[1]
    ref=filter_prob(T,L,'plus' if op=='R' else 'mixed')
    return dict(block_error=block_err,walk_error=err,gate_probability=prob,model_probability=ref,abs_error=abs(prob-ref))

def main():
    out=[]
    for sign in [1,-1]:
        z,u,_=start('K',sign)
        for op in ('A','R'):
            L=length(op,sign,0)
            T=matrix(op,z,u,.4,0,sign)
            tag=op+('_gravity' if sign==1 else '_em')
            out.append(dict(op=op,sign=sign,L=L,**write_qasm(op,T,L,tag),**verify(T,L,op)))
    t=pd.DataFrame(out)
    print(t.to_string(index=False))
    t.to_csv(DATA/'gates.csv',index=False)
if __name__=='__main__':main()

def ensembles():
    # A mixed ensemble is executed by randomizing the three computational input bits.
    for sign,label in [(1,'gravity'),(-1,'em')]:
        src=(CIR/('A_'+label+'.qasm')).read_text()
        marker='// For the mixed ensemble use all column inputs with equal probability. Here j = 0.'
        for i in range(1,8):
            gates='\n'.join(f'x q[{q}];' for q in range(3) if (i>>q)&1)
            (CIR/f'A_{label}_j{i}.qasm').write_text(src.replace(marker,gates))
        gates=('x q[2];\n' if sign==1 else '')+'h q[0];\nh q[1];'
        (CIR/f'A_{label}_component.qasm').write_text(src.replace(marker,gates))

if __name__=='__main__':ensembles()
