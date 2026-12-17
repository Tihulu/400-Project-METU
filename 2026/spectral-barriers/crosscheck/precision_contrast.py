"""Cross-check the large-degree formula at fixed binary64 singular values."""
from contrast import prob
import numpy as np
import mpmath as mp
import pandas as pd
from compare import DATA
mp.mp.dps=65
def main():
    rows=[]
    for n in (8,256):
        for sv in [0.,1e-14,1e-8,3.17e-6,.01,.5,1.4]:
            for m in (31,2047,4194303,33554431):
                s=mp.mpf(sv);c=mp.mpf('2.5')
                y=mp.sqrt(1-s*s/n)*mp.cosh(c/m)
                exact=float(mp.re(mp.cos(m*mp.acos(y)))**2/mp.cosh(c)**2)
                stable=prob(np.array([sv]),np.ones(1),n,np.array([m]))[0]
                naive=(np.cos(m*np.arccos(complex(np.sqrt(1-sv*sv/n)*np.cosh(2.5/m)))).real/np.cosh(2.5))**2
                rows.append(dict(n=n,singular=sv,m=m,ref=exact,stable=stable,naive=naive,stable_err=abs(stable-exact),naive_err=abs(naive-exact)))
    d=pd.DataFrame(rows);d.to_csv(DATA/'contrast_validation.csv',index=False)
    print(d[['stable_err','naive_err']].max())
    assert d.stable_err.max()<1e-8
if __name__=='__main__':main()
