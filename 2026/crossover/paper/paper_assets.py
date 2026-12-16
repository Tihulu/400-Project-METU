"""Rebuild all figures and table bodies. Run in the pinned Python environment.

No optimizations or quantum circuits are run here. The data directory contains
the archived records. Lines join observations and do not generate new trials.
"""
import csv
from collections import defaultdict
from statistics import median
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

ROOT=Path(__file__).resolve().parent
DATA=ROOT.parent/'data'
FIG=ROOT/'figures'
FIG.mkdir(exist_ok=True)
INK,TEAL,RUST,PURPLE,GRAY,GOLD='#14314a','#007572','#B74720','#6553AA','#506478','#a37017'
D=(4,8,16,32,64)
M=(220,221)
COL=(TEAL,RUST)
POL=('fixed','per_probe')
plt.rcParams.update({
    'font.size':8.3,'font.family':'DejaVu Sans','pdf.fonttype':42,
    'text.color':INK,'axes.titlelocation':'left','axes.titlesize':8.5,
    'axes.titleweight':'bold','axes.labelcolor':INK,
    'xtick.color':GRAY,'ytick.color':GRAY,'axes.edgecolor':'#d8e2e8',
    'axes.spines.top':False,'axes.spines.right':False,
    'axes.spines.left':False,'axes.linewidth':.7,'axes.axisbelow':True,
    'grid.color':'#d8e2e8','grid.linewidth':.55,'lines.linewidth':1.4,
    'xtick.major.size':2.5,'ytick.major.size':0,'xtick.labelsize':7.6,
    'ytick.labelsize':7.6,'legend.frameon':False,'legend.fontsize':7.9,
    'axes.labelsize':8.1,'axes.labelpad':3,'mathtext.fontset':'dejavusans'
})

def read(name):
    with (DATA/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def save(fig,label):
    fig.savefig(FIG/(label+'.pdf'),bbox_inches='tight',pad_inches=.026,
                metadata={'CreationDate':None,'ModDate':None,'Title':label})
    plt.close(fig)

def table(label,lines):
    (ROOT/(label+'.tex')).write_text('\n'.join(lines)+'\n',encoding='utf-8')

def indexed(name,fields=('mode','d')):
    data=read(name)
    out={tuple(int(r[k]) if r[k].isdigit() else r[k] for k in fields):r for r in data}
    assert len(data)==len(out)
    return out

def traces(a):
    a.set_xticks(range(len(D)),D)
    a.set_xlim(-.15,4.15)
    a.grid(axis='y',which='major')
    a.minorticks_off()

def encoder_costs():
    data=[indexed(name) for name in ('dense','sparse')]
    fig,axes=plt.subplots(1,2,figsize=(6.75,1.63),gridspec_kw={'wspace':.25})
    for a,key,title,j in zip(axes,('cx','depth'),('A    CNOT count','B    Circuit depth'),(2,1)):
        a.axvspan(j,j+1,color='#f7eddb',zorder=-1)
        a.set_yscale('log')
        a.set_ylim((4,4000) if key=='cx' else (20,12000))
        a.set_title(title,pad=5)
        for series,col,marker,label in zip(data,(PURPLE,TEAL),('s','o'),('Dense SVD','Tridiagonal')):
            y=[int(series[220,d][key]) for d in D]
            assert y==[int(series[221,d][key]) for d in D]
            a.plot(range(5),y,color=col,marker=marker,ms=3.3,lw=1.45,label=label)
        traces(a)
        a.text(j+.5,.94,'Reversal',ha='center',va='top',color='#88601b',fontsize=7.1,
               transform=a.get_xaxis_transform())
        a.set_xlabel(r'Retained rows  $d$')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',
               bbox_to_anchor=(.505,-.40),ncol=2,columnspacing=2.8)
    save(fig,'crossings')
    lines=[]
    for d in D:
        t=[x[220,d] for x in data]
        assert int(t[1]['cx'])==6*d+2*int(t[1]['q'])**2+2*int(t[1]['q'])-4
        row=[str(d),str(t[0]['q'])]+[r[k] for r in t for k in ('qubits','cx','depth')]
        lines.append(' & '.join(row)+r'\\')
    table('costs',lines)

def classical():
    rows=read('classical')
    assert len(rows)==24
    fig,axes=plt.subplots(1,2,figsize=(6.8,1.65),gridspec_kw={'wspace':.27})
    for m,c,mark in zip(M,COL,('o','s')):
        runs=sorted([x for x in rows if int(x['mode'])==m],key=lambda x:int(x['N']))
        assert len(runs)==12 and sum(int(r['repeats']) for r in runs)==492
        assert all(int(r['all_converged'])==1 and int(r['nearest'])==m for r in runs)
        for j,key in enumerate(('rel_error','median_ms')):
            a=axes[j]
            x=np.array([int(r['rows']) for r in runs])
            y=np.array([float(r[key]) for r in runs])
            if j:
                x=x*(.976 if m==220 else 1.024)
                lo=np.array([float(r['q25_ms']) for r in runs])
                hi=np.array([float(r['q75_ms']) for r in runs])
                a.errorbar(x,y,yerr=[y-lo,hi-y],color=c,capsize=1.8,lw=.82,ls='none')
            a.plot(x,y,color=c,ms=3.35,marker=mark,mew=.85,
                   mfc=('white' if m==221 else c),lw=1.12,label=str(m))
    for j,a in enumerate(axes):
        a.set_title(('A    Relative root error','B    Wall time  (ms)')[j],pad=5)
        a.set_xscale('log',base=2)
        a.set_xticks([4,16,64,193,512,4096],['4','16','64','193','512','4096'])
        a.axvline(193,lw=.85,color=INK,ls=(0,(1.8,2)))
        a.grid(axis='y')
        a.set_xlabel(r'Full recurrence length  $N+1$')
        a.tick_params(axis='x',labelsize=7.05)
    axes[0].set_yscale('log')
    axes[0].set_yticks(10.**np.arange(-16,0,4))
    axes[0].set_ylim(1.e-16,2.e-1)
    axes[0].minorticks_off()
    axes[0].legend(loc='upper right',ncol=2,columnspacing=.85,handlelength=1.25,handletextpad=.36)
    axes[1].set_ylim(.5,2.55)
    save(fig,'recurrence')

def logical():
    fig,axes=plt.subplots(1,2,figsize=(6.75,1.26),gridspec_kw={'width_ratios':[1.,1.22],'wspace':.115})
    for a,n,t in zip(axes,(2,3),('A    Dense readout','B    Tridiagonal block')):
        a.set(xlim=(0,12.1),ylim=(3.18,-.56))
        a.axis('off')
        a.set_title(t,pad=4)
        color=PURPLE if n==2 else TEAL
        shade='#f2effa' if n==2 else '#e4f4f3'
        def box(x,y,w,h,lab,col=color,face=shade):
            a.add_patch(Rectangle((x-w/2,y-h/2),w,h,facecolor=face,ec=col,lw=.85,zorder=3))
            a.text(x,y,lab,ha='center',va='center',fontsize=8.1,color=col,zorder=4)
        for i in range(n):
            a.text(.03,i,[r'$|\psi\rangle$',r'$|0\rangle_l$' if n==3 else r'$|0\rangle$',r'$|0\rangle_h$'][i],
                   ha='left',va='center',color=INK,fontsize=8)
            a.plot([2.33,8.48 if i==0 else 10.1],[i,i],color=INK,lw=.91,zorder=1)
            if i==0:
                a.plot([2.94,3.2],[-.15,.15],color=INK,lw=.83)
                a.text(3.08,-.42,r'$q$',ha='center',va='center',color=GRAY,fontsize=7.2)
            else:
                box(9.42,i,.89,.73,r'$Z$',INK,'#ecf1f5')
            if n==3 and i:box(3.07,i,1.10,.77,'H')
        if n==2:
            box(4.63,.0,1.65,.78,r'$V^\dagger$')
            box(7.10,1,2.68,.78,r'$R_y(\theta_j)$')
            a.plot([7.10,7.10],[0,.68],color=color,lw=.92)
            a.plot(7.10,0,marker='s',mfc='white',mec=color,ms=4.2)
            a.text(10.5,1,'0',ha='left',va='center',fontsize=8.2,color=color,weight='bold')
            a.text(0,2.84,r'$A=\Sigma V^\dagger$',fontsize=8.7,va='center',color=color)
        else:
            box(5.36,1,2.28,2.76,'Shift',INK,'#ecf1f5')
            box(7.79,1,1.54,2.76,r'$R_i^\dagger$')
            a.text(10.56,1.52,'00',ha='left',va='center',fontsize=8.2,color=color,weight='bold')
            a.text(0,2.84,r'$A=T/2$',fontsize=8.7,va='center',color=color)
        a.text(11.9,2.84,f'{n-1} flag'+('s' if n==3 else ''),ha='right',va='center',
               color=GRAY,fontsize=7.5)
    save(fig,'logical')

def anchors():
    rows=indexed('anchors',('mode','d','encoding'))
    assert len(rows)==20 and sum(int(r['shots']) for r in rows.values())==1_310_720
    fig,a=plt.subplots(figsize=(3.22,1.26))
    a.axhspan(-1.96,1.96,color='#eaf2f4',zorder=-2)
    a.axhline(0,color=GRAY,lw=.72)
    x=np.arange(10)
    for name,color,marker,offset in [('dense',PURPLE,'s',-.11),('sparse',TEAL,'o',.11)]:
        vals=[float(rows[m,d,name]['z_score']) for m in M for d in D]
        a.plot(x+offset,vals,ls='none',marker=marker,color=color,ms=3.15)
    a.axvline(4.5,color='#8498a2',lw=.8,ls='--')
    a.set_xticks(x,D*2)
    a.set(ylim=(-2.97,3.01),xlim=(-.5,9.5),yticks=[-2,0,2],ylabel='Residual  (SD)')
    for j,m in enumerate(M):
        a.text(2+j*5,2.52,str(m),ha='center',va='center',fontsize=8,weight='bold')
    save(fig,'fixed')

def paths():
    roots={int(x['mode']):complex(float(x['z_real']),float(x['z_imag'])) for x in read('roots')}
    values=defaultdict(list)
    for x in read('paths'):
        m,d,i=int(x['mode']),int(x['d']),int(x['step'])
        z=complex(float(x['u']),-float(x['v']))
        values[m,d,x['policy'],i].append(100*abs(z-roots[m])/abs(roots[m]))
    fig,axes=plt.subplots(1,4,figsize=(6.8,1.57),sharey=True,gridspec_kw={'wspace':.10})
    for a,(m,p) in zip(axes,[(m,p) for m in M for p in POL]):
        title='Fixed run' if p=='fixed' else 'Fixed probe'
        a.set_title(f'{m}  /  {title}',fontsize=7.8,pad=5)
        for d,c,mark in zip(D,(TEAL,RUST,GOLD,PURPLE,INK),('o','s','^','D','v')):
            sets=[values[m,d,'fixed' if d==4 else p,i] for i in range(11)]
            assert all(len(s)==48 for s in sets)
            med=[median(s) for s in sets]
            a.plot(range(11),med,ms=2.7,lw=1.08,color=c,marker=mark,label=f'{d}')
        a.axhline(1,lw=.85,ls=(0,(2,1.6)),color=GRAY)
        a.grid(axis='y')
        a.set(xlim=(-.28,10.28),xticks=[0,5,10],ylim=(0,6.1),yticks=[0,2,4,6])
    axes[0].set_ylabel('Relative error  (%)')
    fig.text(.51,-.14,'Completed updates',ha='center',fontsize=8)
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,[f'd = {v}' for v in labels],loc='lower center',
               bbox_to_anchor=(.51,-.405),ncol=5,columnspacing=2.,handlelength=1.65)
    save(fig,'trajectories')

def endpoints():
    data=indexed('search',('mode','d','policy'))
    rows=[]
    fig,axes=plt.subplots(1,2,figsize=(6.78,1.35),sharey=True,gridspec_kw={'wspace':.12})
    for a,m in zip(axes,M):
        a.set_title(f'Mode {m}',pad=4)
        a.set(xlim=(-.44,4.44),ylim=(-.8,89),yticks=[0,20,40,60,80])
        a.set_xticks(range(5),D)
        a.grid(axis='y')
        for p,col,marker,offset in zip(POL,(TEAL,RUST),('o','s'),(-.11,.11)):
            for idx,d in enumerate(D):
                if idx==0 and p=='per_probe':continue
                r=data[m,d,p]
                y=100*int(r['hits'])/48
                low=100*float(r['lo']);high=100*float(r['hi'])
                a.errorbar(idx+offset if idx else 0,y,yerr=[[max(0,y-low)],[high-y]],
                           color=col if idx else INK,fmt=marker if idx else 'D',
                           lw=1.16,capsize=2,ms=3.6)
        for idx,d in enumerate(D):
            if rows and idx==0:rows.append(r'\midrule')
            if idx>0:rows.append(r'\addlinespace[1.6pt]')
            for p in POL:
                if d==4 and p=='per_probe':continue
                r=data[m,d,p]
                assert int(r['n'])==48 and int(r['hits'])==int(r['ever'])-int(r['lost'])
                assert int(r['calls'])==10*(4*d+1)
                label='Both' if d==4 else 'Run' if p=='fixed' else 'Probe'
                line=[str(m) if d==4 else '',str(d) if p=='fixed' else '',label,
                      f'{int(r["shots"]):,}',f'{float(r["median_f_error"]):.2f}',
                      f'{float(r["median_tau_error"]):.3f}',f'{100*float(r["median_rel_error"]):.2f}',
                      f'{r["hits"]}/48',f'{100*float(r["lo"]):.1f}--{100*float(r["hi"]):.1f}',
                      r['ever'],r['lost'],f'{float(r["median_ms"]):.1f}',f'{float(r["ns_per_shot"]):.3f}']
                rows.append(' & '.join(line)+r'\\')
    axes[0].set_ylabel('Final hits  (%)')
    h=[Line2D([],[],c=col,marker=marker,ls='none',ms=4)
       for col,marker in zip((INK,TEAL,RUST),('D','o','s'))]
    fig.legend(h,['Shared','Fixed run','Fixed probe'],loc='upper center',
               bbox_to_anchor=(.566,1.225),ncol=3,handletextpad=.2,columnspacing=1.6)
    fig.text(.51,-.18,r'Retained rows  $d$',ha='center',fontsize=8)
    save(fig,'hits')
    assert len([r for r in rows if '&' in r])==18
    table('outcomes',rows)

def diagnostics():
    exact=indexed('exact',('mode','d','step'))
    first=indexed('first_step',('mode','d','axis'))
    fig,(a,b,c)=plt.subplots(1,3,figsize=(6.8,1.62),gridspec_kw={'wspace':.35})
    for axis,t in zip((a,b,c),('A    Exact error  (%)','B    First step  /  220','C    First step  /  221')):
        axis.set_title(t,pad=5,fontsize=8.05)
        axis.set_yscale('log')
        traces(axis)
    for m,col,mark,ax in zip(M,COL,('o','s'),(b,c)):
        a.plot(range(5),[100*float(exact[m,d,10]['rel_error']) for d in D],color=col,
               ms=3.2,marker=mark,label=str(m),lw=1.26)
        for k,clr,mk in [('u',PURPLE,'o'),('v',GOLD,'s')]:
            ax.plot(range(5),[float(first[m,d,k]['abs_delta_snr_9216']) for d in D],
                    color=clr,ms=3.3,marker=mk,label=k,lw=1.25)
        ax.set_ylim(.00095,1.58)
    a.set_ylim(.099,18)
    a.axhline(1,ls=(0,(2,2)),lw=.83,color=GRAY)
    a.legend(loc='upper left',bbox_to_anchor=(0,1.),borderaxespad=.12,handlelength=.86,
             handletextpad=.35,labelspacing=.19,fontsize=7.2)
    b.legend(loc='upper right',borderaxespad=.1,handlelength=1.25,handletextpad=.35,ncol=2,columnspacing=.6)
    fig.text(.51,-.155,r'Retained rows  $d$',ha='center',fontsize=8)
    save(fig,'diagnostics')

if __name__=='__main__':
    encoder_costs()
    classical()
    logical()
    anchors()
    paths()
    endpoints()
    diagnostics()
