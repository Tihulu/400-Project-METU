"""Logical dense and normalized-row encoders, fixed-point QSP and random powers."""
from compare import *
from circuits import mux,encoder,simulate
OUT=DATA.parent/'circuits'
OUT.mkdir(exist_ok=True)
def inv(g):
    return [(name,q,-t) for name,q,t in g[::-1]]
def uni(vals,kind,ctrl,tgt):
    if not ctrl: return [(kind,(tgt,),float(vals[0]))]
    wiring=ctrl+[tgt]
    return [(name,tuple(wiring[j] for j in q),t) for name,q,t in mux(vals,kind)]
def phase(ids,angle):
    seq=[]
    for j,k in enumerate(ids):
        x=np.zeros(1<<(len(ids)-j-1));x[0]=-angle/2**j
        seq+=uni(x,'rz',ids[j+1:],k)
    return seq
def rowencoder(T,pad=False):
    # Prepare the conjugate of each unit row, up to a row phase, then invert.
    g=[]
    for k in (2,1,0):
        norm=np.linalg.norm(T.reshape(-1,2,1<<k),axis=2)
        g+=uni(2*np.arctan2(norm[:,1],norm[:,0]),'ry',list(range(k+1,6)),k)
    theta=-np.angle(T).ravel()
    for k in range(3):
        g+=uni(theta[1::2]-theta[::2],'rz',list(range(k+1,6)),k)
        theta=(theta[1::2]+theta[::2])/2
    return [('h',(i,),0.) for i in range(3,7 if pad else 6)]+inv(g)

def phases(m):
    j=np.arange(1,m//2+1)
    alpha=2*np.arctan2(1.,np.tan(2*np.pi*j/m)*tanh(C/m))
    return -alpha[::-1],-alpha

def signal(n):
    return [3,4,5]+([6] if n==7 else []),[0,1,2]+([6] if n==7 else [])
def masks(n):
    i=np.arange(2**n)
    return i<8,(i%8==0)&(i<64)

def probabilities(U,n,v,arm,L,k=None):
    # Run an entire phase sequence in the full workspace using elementary-gate encoder matrices.
    pi,po=masks(n)
    mode,_,m=settings(arm,L)
    w=np.zeros(2**n,complex);w[:8]=v
    if mode=='clock':
        P=U.copy();P[po]*=-1
        W=U.conj().T@P; W[~pi]*=-1
        for j in range(m.bit_length()-1):
            w=(w+W@w)/2
            W=W@W
        return float(np.linalg.norm(w)**2)
    if mode=='qsp':
        beta,alpha=phases(m)
        w=U@w
        for x,y in zip(beta,alpha):
            w[po]*=np.exp(1j*x)
            w=U.conj().T@w
            w[pi]*=np.exp(1j*y)
            w=U@w
        return float(np.linalg.norm(w[~po])**2)
    for j in range(k):
        w=(U if j%2==0 else U.conj().T)@w
        if j+1<k:w[po if j%2==0 else pi]*=-1
    return float(np.linalg.norm(w[~po if k%2 else pi])**2)
def toqasm(seq):
    return ['  '+g+(f'({x:.17f})' if g in ('rz','ry') else '')+' '+','.join('w'+str(i) for i in ids)+';' for g,ids,x in seq]
def export(g,n,op,sg,m,tag,k=None):
    p,q=signal(n)
    w=','.join(f'w{j}' for j in range(n)); reg=','.join(f'q[{j}]' for j in range(n))
    out=['OPENQASM 2.0;','include "qelib1.inc";']
    for label,seq in [('encode',g),('undo',inv(g))]:
        out+=['gate '+label+' '+w+' {']+toqasm(seq)+['}']
    out+=[f'qreg q[{n}];',f'creg bits[{len(p)}];','h q[0];','h q[1];']
    if op=='R':out+=['h q[2];']
    elif sg==1:out+=['x q[2];']
    size=m if k is None else k
    if k is None:
        beta,alpha=phases(m)
        angles=np.column_stack([beta,alpha]).ravel()
    else:angles=[np.pi]*(k-1)
    for j in range(size):
        out+=[('undo ' if j%2 else 'encode ')+reg+';']
        if j+1<size:
            for line in toqasm(phase(p if j%2 else q,angles[j])):
                for t in range(n):line=line.replace(f'w{t}',f'q[{t}]')
                out.append(line.strip())
    out+=['// Count '+('nonzero' if size%2 else 'zero')+' bit strings.']
    out+=[f'measure q[{val}] -> bits[{i}];' for i,val in enumerate(q if size%2 else p)]
    (OUT/f'{tag}.qasm').write_text('\n'.join(out)+'\n')

def verify():
    rows=[]
    for sg in (1,-1):
        z,u,_=start('K',sg)
        for op in ('A','R'):
            L=length(op,sg,0);T=matrix(op,z,u,.4,0,sg);v=component(op,sg)
            for arm in ARMS:
                mode,alpha,m=settings(arm,L)
                g=encoder(T) if alpha==8 else rowencoder(T,pad=alpha==4)
                n=7 if alpha>=4 else 6
                U=simulate(g,n)
                block=U[np.arange(8)*8,:8]
                gram=abs(block.conj().T@block-T.conj().T@T/(alpha**2)).max()
                target=born(op,z,u,.4,sg,L,arm)
                if mode=='rational':
                    # Independent sum of the Poisson kernel using the physical two-reflection walk.
                    pi,po=masks(n)
                    W=U.copy();W[po]*=-1; W=U.conj().T@W;W[~pi]*=-1
                    # E W^(g1-g2), with g_i independent geometric random variables.
                    S=np.eye(len(W),dtype=complex)*m;R=(1-m)*W
                    for j in range(ceil(log2(40/m))):
                        S+=S@R;R=R@R
                    calc=.5*(1+np.linalg.norm(S[:,:8]@v)**2)
                    for k in (11,24):
                        p=probabilities(U,n,v,arm,L,k)
                        aa,br=np.linalg.eigh(T.conj().T@T)
                        comp=abs(br.conj().T@v)**2
                        ref=comp@(np.cos(k*np.arcsin(np.sqrt(np.clip(aa,0,None))/alpha))**2)
                        assert abs(p-ref)<1e-10
                else:calc=probabilities(U,n,v,arm,L)
                if alpha==sqrt(8):
                    export(g,n,op,sg,m,f'{arm}_{op}_{"g" if sg==1 else "e"}',None if mode=='qsp' else 11)
                rows.append(dict(sign=sg,op=op,arm=arm,L=L,gram_error=gram,model=target,gates=calc,delta=abs(calc-target),encoder_cx=sum(gg=='cx' for gg,_,_ in g)))
    df=pd.DataFrame(rows);df.to_csv(DATA/'gate_check.csv',index=False)
    print(df.to_string(index=False))
if __name__=='__main__':verify()
