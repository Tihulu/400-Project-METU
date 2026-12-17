"""Constructive two-dimensional high-mode witness, with no dense angular or radial solve."""
from modal import band,bandpos,refs,DATA,np,pd
from scipy.sparse import csr_matrix
def envelope(n):
    k=np.arange(n)
    out=[]
    for lo,hi in [(.12,.48),(.52,.88)]:
        u=(k/n-lo)/(hi-lo)
        v=(-1.)**k*np.maximum(u*(1-u),0.)**6
        out.append(v/np.linalg.norm(v))
    return np.column_stack(out)
def run():
    t=refs();out=[]
    for sg in (1,-1):
        a=.40
        z,lam=t[a,sg]
        for n in [64,128,256,512,1024,2048,4096,8192]:
            ab=band(z,a,lam,n)
            k,j,i=bandpos(n)
            A=csr_matrix((ab[k,j],(i,j)),shape=(n,n))
            V=envelope(n)
            residual=np.linalg.norm(A@V,2)
            out.append(dict(spin=a,sign=sg,n=n,bound=residual,scaled=n*n*residual))
    d=pd.DataFrame(out)
    print(d.to_string(index=False))
    d.to_csv(DATA/'modal_witness.csv',index=False)
if __name__=='__main__':run()
