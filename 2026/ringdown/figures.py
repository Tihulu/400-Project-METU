"""Rebuild vector figures from recorded data. Run in the study directory."""
import csv
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

C=['#006556','#ae4926']; ink='#1c3038'
plt.rcParams.update({'font.size':8.6,'axes.labelsize':8.3,'axes.titlesize':9,
   'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
   'axes.edgecolor':'#91a7a5','axes.spines.right':False,'axes.spines.top':False,
   'axes.titleweight':'bold','axes.titlepad':8,'axes.linewidth':.6,'pdf.fonttype':42,
   'xtick.labelsize':7.7,'ytick.labelsize':7.7,'lines.linewidth':1.7})

def get(name):
    with open('data/'+name+'.csv') as f:return list(csv.DictReader(f))
def val(rows,k):return np.array([float(r[k]) for r in rows])
def part(rows,n):return [r for r in rows if int(r['mode'])==n]
def style(ax):
    ax.grid(axis='y',color='#d8e2de',lw=.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=2.5)
def wave():
    rows=[r for r in get('modes') if float(r['spin'])==.68]
    obs=get('observations')
    f,ax=plt.subplots(1,2,figsize=(7.1,2.25),gridspec_kw={'width_ratios':[1.15,1]})
    f.subplots_adjust(left=.085,right=.977,top=.81,bottom=.21,wspace=.47)
    a,b=ax
    for i,r in enumerate(rows):
        t=np.linspace(0,14,700)
        h=np.exp(-t/float(r['tau_ref']))*np.cos(2*np.pi*float(r['f_ref'])*t/1000)
        a.plot(t,h,color=C[i],ls=['-','--'][i],label=str(220+i))
    a.set(xlim=(0,14),ylim=(-.82,1.08),xlabel='Model time (ms)',ylabel='Unit amplitude',yticks=[-.5,0,.5,1])
    style(a)
    a.legend(frameon=False,ncol=2,loc='upper right',handlelength=1.5,columnspacing=1)
    a.set_title('A    Two lifetimes',loc='left')
    for j,d in enumerate([obs[0],obs[2],obs[4]]):
        r=rows[1 if j==1 else 0]
        lo,mid,hi=[float(d[k]) for k in ['low','median','high']]
        y=2-j
        b.plot([lo,hi],[y,y],color=ink,lw=2.4)
        b.plot(mid,y,'o',mfc='white',mec=ink,ms=5)
        b.plot(float(r['f_ref']),y+.13,'D',ms=4.8,color=C[j==1])
    b.set(xlim=(238,259),ylim=(-.47,2.49),yticks=[2,1,0],yticklabels=['220 late','221 early','220 full'],xlabel='Detector frequency (Hz)',xticks=[240,245,250,255])
    b.set_title('B    GW250114',loc='left')
    b.grid(axis='x',lw=.6,color='#d8e2de');b.set_axisbelow(True)
    return f

def sweep():
    f,ax=plt.subplots(1,3,figsize=(7.1,2.26))
    f.subplots_adjust(left=.075,right=.989,top=.8,bottom=.21,wspace=.49)
    for i in [0,1]:
        rows=part(get('modes'),i+220);x=val(rows,'spin')
        for a,k in zip(ax[:2],['u','v']):
            a.plot(x,val(rows,k+'_ref'),color=C[i],label=str(220+i))
            a.plot(x,val(rows,k+'_vqe'),ls='none',marker=('o','s')[i],ms=3,mec=C[i],mfc='white',mew=.7)
        ax[2].semilogy(x,val(rows,'abs_error'),ls='none',marker=('o','s')[i],ms=3.1,mec=C[i],mfc=C[i],mew=.6)
    for a,title in zip(ax,['A    Oscillation, u','B    Decay, v','C    |ΔΩ|']):
        style(a);a.set_title(title,loc='left');a.set(xlabel='Spin χ',xticks=[0,.3,.6,.9],xlim=(-.035,.94))
        a.axvline(.68,color='#8d9a95',ls=':',lw=.8,zorder=-2)
    ax[0].legend(frameon=False,fontsize=7.6,handlelength=1.4)
    ax[2].set_ylim(1e-11,1e-8)
    return f

def shots():
    f,ax=plt.subplots(1,2,figsize=(7.1,2.36),sharey=True)
    f.subplots_adjust(left=.092,right=.982,top=.76,bottom=.22,wspace=.14)
    for i,a in enumerate(ax):
        rows=part(get('ordering'),i+220)
        anc=[r for r in part(get('ancilla'),i+220) if float(r['detune'])]
        x=val(rows,'shots')*9
        q=np.geomspace(min(x),max(x),250)
        a.plot(q,100*(1-(1-float(anc[0]['p0']))**q),color=C[1],lw=1.2,ls='--',label='Ancilla prediction')
        a.plot(x,val(anc,'positive'),'s',ms=4.6,color=C[1],label='Ancilla counts')
        a.plot(x,val(rows,'ordered'),'-o',ms=4.2,lw=1,color=C[0],label='Pauli sum')
        a.set_xscale('log');a.set_xticks(x,['2,304','9,216','36,864','147,456'])
        a.minorticks_off();a.set_ylim(0,107);a.set_xlim(1550,217000)
        a.set_xlabel('Shots per frequency')
        a.set_title(['A    Fundamental (220)','B    First overtone (221)'][i],loc='left')
        style(a)
    ax[0].set_ylabel('Strict wins out of 100')
    f.legend(*ax[0].get_legend_handles_labels(),loc='upper center',frameon=False,ncol=3,fontsize=8)
    return f

if __name__=='__main__':
    Path('paper/figures').mkdir(parents=True,exist_ok=True)
    for draw in [wave,sweep,shots]:
        f=draw()
        f.savefig('paper/figures/'+draw.__name__+'.pdf')
        plt.close(f)

