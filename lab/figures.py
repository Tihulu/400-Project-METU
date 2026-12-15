# SPDX-License-Identifier: AGPL-3.0-only
"""Read the full scan and draw the selected slices, without refitting a curve."""
import csv
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
from functools import lru_cache

D=Path(__file__).resolve().parent
BLUE='#1B518B'
TEAL='#007969'
ORANGE='#BD491E'
INK='#122F46'
GRAY='#50677B'
VIOLET='#764394'
@lru_cache(None)
def read(name):
    with (D/name).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

def get(r,k):
    return np.array([float(v[k]) for v in r])

def curves(q,m):
    r=[v for v in read(f'data/shell{q}.csv') if v['method']==m]
    return {k:get(r,k).reshape(-1,8) for k in ('x','fit','hybrid','both','projected','exact','refined','calls')}

def style():
    plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.labelcolor':INK,
       'axes.titlelocation':'left','axes.titleweight':'bold','axes.titlepad':13,'axes.titlesize':12,
       'axes.edgecolor':'#A3B4BE','axes.spines.right':False,'axes.spines.top':False,
       'text.color':INK,'xtick.color':GRAY,'ytick.color':GRAY,'legend.frameon':False,
       'legend.fontsize':8.6,'lines.linewidth':1.9,'figure.facecolor':'white','savefig.facecolor':'white'})
def draw(panel,a,tr=False,q=4,xi=0,tq=6,shots=4096,method="roto",mass=2e12,zmax=5,fraction=1e-7):
    t=lambda en,tur:tur if tr else en
    fit=curves(q,method)
    label={'two':'Rotosolve · 2','roto':'Rotosolve · 4','slsqp':'SLSQP · 4','cobyla':'COBYLA · 4','aer':'Aer Rotosolve · 4'}[method]
    x=fit['x'][:,0]
    qlabel=f'q = {q}'
    if panel==0:
        a.set_title(t('01   Moving the walls','01   Duvarları birlikte taşımak')+'   ·   '+qlabel)
        a.plot(x,fit['refined'][:,0],'--',color=VIOLET,label=t('2,048 sites','2.048 nokta'))
        a.plot(x,fit['exact'][:,0],color=BLUE,label=t('Exact grid','Izgara minimumu'))
        a.scatter(x,fit['fit'].mean(1),s=22,facecolors='none',edgecolors=TEAL,label=label+' '+t('modes','mod'))
        a.scatter(x,fit['hybrid'].mean(1),color=ORANGE,s=9,label='Aer · 8 × 1 024')
        a.set(xlabel=r'$R_{\rm in}/M$',ylabel=t('Energy','Enerji'))
    if panel==1:
        a.set_title(t('02   Grid or optimizer?','02   Izgara mı, optimizer mı?')+f'   ·   R/M = {x[xi]:g}')
        z=np.arange(3,9)
        def error(m,k):
            return [abs(curves(j,m)[k][xi,0]-curves(j,m)['exact'][xi,0]) for j in z]
        a.semilogy(z,error('roto','refined'),'o-',color=BLUE,label=t('Grid vs 2,048','Izgara – 2.048'))
        a.semilogy(z,error('two','fit'),'s-',color=ORANGE,label='Rotosolve · 2 '+t('modes','mod'))
        a.semilogy(z,error('roto','fit'),'o-',color=TEAL,label='Rotosolve · 4 '+t('modes','mod'))
        a.set(xlabel=t('Qubits','Kübit'),ylabel=t('Absolute difference','Mutlak fark'),xticks=z)
    if panel==2:
        a.set_title(t('03   Cost per fit','03   Çözüm maliyeti')+'   ·   q = 3–8')
        for j,(m,v,c) in enumerate([('roto','Rotosolve',TEAL),('slsqp','SLSQP',BLUE),('cobyla','COBYLA',VIOLET)]):
            d=np.concatenate([curves(k,m)['calls'][:,0] for k in range(3,9)])
            lo,mid,hi=np.percentile(d,[10,50,90])
            a.barh(j,mid,height=.43,color=c)
            a.plot([lo,hi],[j,j],color=INK,lw=1.5,marker='|')
            a.text(hi+3,j,str(int(mid)),va='center',color=INK)
        a.set(yticks=[0,1,2],yticklabels=['Rotosolve','SLSQP','COBYLA'],xlim=(0,120),xlabel=t('Median calls and 10–90% range · 240 fits each','Ortanca çağrı ve %10–90 aralığı · yöntem başına 240 çözüm'))
    if panel==3:
        a.set_title(t('04   Eight readouts','04   Sekiz son okuma')+'   ·   '+qlabel+' · '+label)
        refs=fit['exact'][xi]
        for k,name,color,dy in [('hybrid',t('Analytic T','Analitik T'),TEAL,-.08),('both',t('Sampled T','Ölçülen T'),ORANGE,.08)]:
            a.scatter(np.arange(1,9)+dy,(fit[k][xi]-refs)*1e6,label=name,s=30,color=color)
        a.axhline(0,lw=1,color=GRAY)
        a.set(xlabel=t('Repeat · Aer · 1,024 shots per basis','Tekrar · Aer · baz başına 1.024 ölçüm'),ylabel=r'$10^6(\hat E-E_N)$',xticks=range(1,9))
    if panel==4:
        a.set_title(t('05   Scalar Hawking power','05   Skaler Hawking gücü')+f'   ·   q = {tq}')
        thermal=[v for v in read('data/thermal.csv') if int(v['q'])==tq and int(v['shots'])==shots]
        V=read('../further/hawking.csv')
        w=get(V,'w')
        law=get(V,'power')
        a.plot(w,law,color=BLUE,label=t('Bose law','Bose yasası'))
        a.plot(w,law*get(thermal,'fit')[::16]/get(thermal,'bose')[::16],'--',color=TEAL,label='Rotosolve')
        a.scatter(w,law*get(thermal,'measured').reshape(-1,16).mean(1)/get(thermal,'bose')[::16],s=17,color=ORANGE,label=f'Aer · 16 × {shots}')
        a.set(xlabel=r'$w=M\omega$  ·  $\ell=0,1,2$',ylabel=r'$M\, d^2E/(dt\,d\omega)$')
    if panel==5:
        a.set_title(t('06   A population test','06   Topluluk testi')+f'   ·   q = {tq} · Rotosolve')
        r=[v for v in read('data/bands.csv') if int(v['q'])==tq and int(v['shots'])==shots and float(v['mass'])==mass and int(v['z'])==zmax][:3]
        o=read('../further/egret.csv')[:3]
        obs=get(o,'observed')
        u=np.arange(3)
        a.errorbar(u-.13,obs,np.hypot(get(o,'stat'),get(o,'sys_frac')*obs),fmt='o',color=INK,label=t('EGRET residual','EGRET artığı'),capsize=4)
        scale=fraction/float(r[0]['f'])
        a.scatter(u,scale*get(r,'full'),color=VIOLET,marker='D',label=t('Full model','Tam model'))
        for key,dx,name,color in [('ideal',.12,'VQE',TEAL),('sampled',.25,'Aer',ORANGE)]:
            values=scale*get(r,key)
            a.scatter((u+dx)[values>0],values[values>0],s=27,color=color,label=name+t(' · window',' · pencere'))
        a.set(yscale='log',ylabel=r'$\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}}$',xticks=u,xticklabels=['30–50','50–70','70–100'],xlim=(-.48,2.52),xlabel=t('Band','Bant')+f' · MeV · M={mass:.1e} kg · f={fraction:.2g} · z≤{zmax}')
        if mass==2e12 and zmax==5 and fraction==1e-7:
            a.set_ylim(3.e-12,9.e-5)
        else:
            lo,hi=a.get_ylim()
            a.set_ylim(lo*(lo/hi)**.33,hi)
    a.grid(axis='y',alpha=.21)
    a.set_axisbelow(True)
    if panel!=2:a.legend(loc='lower left' if panel==5 else 'best',ncol=2 if panel==5 else 1)

def pair(i,tr=False,q=4,xi=0,tq=6,shots=4096,method="roto",mass=2e12,zmax=5,fraction=1e-7):
    style()
    fig,axes=plt.subplots(1,2,figsize=(12,4),layout='constrained')
    for j,a in enumerate(axes):draw(i+j,a,tr,q,xi,tq,shots,method,mass,zmax,fraction)
    return fig

def overview(tr=False):
    style()
    fig,axes=plt.subplots(3,2,figsize=(13.5,13))
    fig.subplots_adjust(left=.094,right=.96,top=.835,bottom=.108,hspace=.67,wspace=.31)
    t=lambda en,tur:tur if tr else en
    fig.text(.094,.963,t('ÇAĞIL BENİBOL    •    MSc student in Physics, University of Cologne          METU  /  PHYS 400  /  2022    •    Qiskit Aer', 'ÇAĞIL BENİBOL    •    Köln Üniversitesi · Fizik yüksek lisans öğrencisi          ODTÜ  /  PHYS 400  /  2022    •    Qiskit Aer'),color=TEAL,size=11,weight='bold')
    fig.text(.094,.918,t('From a spherical shell to the gamma-ray sky','Küresel kabuktan gama ışını gökyüzüne'),size=24,weight='bold')
    fig.text(.094,.885,t('01–04   One particle in a fixed-width box.       05–06   A separate field calculation with a thermal input.','01–04   Sabit öz genişlikli kutuda bir parçacık.       05–06   Isıl girdi kullanan ayrı bir alan hesabı.'),color=GRAY,size=11)
    for i,a in enumerate(axes.flat):draw(i,a,tr)
    fig.text(.094,.04,t('04   Inner wall at 2.2 M.      06   Primary photons, 2 × 10¹² kg, f = 10⁻⁷, z ≤ 5. Circuit window 0.02–0.60. Zero counts omitted on the log scale.','04   İç duvar 2,2 M.      06   Birincil fotonlar, 2 × 10¹² kg, f = 10⁻⁷, z ≤ 5. Devre aralığı 0,02–0,60. Logaritmik eksende sıfırlar gösterilmiyor.'),size=9.6,color=GRAY)
    fig.text(.094,.019,t('EGRET data from Strong, Moskalenko & Reimer (2004), Table 2. The residual includes other sources. No detection or population bound is inferred.','EGRET verisi Strong, Moskalenko ve Reimer (2004), Tablo 2. Artık başka kaynakları da içeriyor. Buradan bir keşif veya bolluk sınırı çıkarılmıyor.'),size=9.6,color=GRAY)
    return fig
if __name__=='__main__':
    for tr in (False,True):
        f=overview(tr)
        f.savefig(D/('Shell-Hawking.tr.png' if tr else 'Shell-Hawking.png'),dpi=155)
        plt.close(f)
