"""Rebuild the manuscript's vector figures and table rows from saved records.

Run with Python from the local project environment. All paths are relative to
this file. These plots do not rerun optimizers or interpolate new experiments.
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
FIG = ROOT / 'figures'
FIG.mkdir(exist_ok=True)
DATA = ROOT.parent / 'data'
EXP = ROOT.parent / 'experiments'
INK = '#17334A'
TEAL = '#007c79'
RUST = '#BA4B24'
MUTE = '#536574'
GOLD = '#996516'
PURPLE = '#6455AC'
GRID = '#dae2e5'
plt.rcParams.update({
    'font.size': 8.3, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42,
    'text.color': INK, 'axes.titlelocation': 'left', 'axes.titlesize': 8.6,
    'axes.titleweight': 'bold', 'axes.labelcolor': INK,
    'xtick.color': MUTE, 'ytick.color': MUTE, 'axes.edgecolor': GRID,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.spines.left': False, 'axes.linewidth': .7, 'axes.axisbelow': True,
    'grid.color': GRID, 'grid.linewidth': .55, 'lines.linewidth': 1.4,
    'xtick.major.size': 2.5, 'ytick.major.size': 0, 'xtick.labelsize': 7.7,
    'ytick.labelsize': 7.7, 'legend.frameon': False, 'legend.fontsize': 7.8,
    'axes.labelsize': 8.2, 'axes.labelpad': 3, 'mathtext.fontset': 'dejavusans'
})
def read(file):
    with open(file, encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

def select(records, **kwargs):
    return [r for r in records if all(
        r[k] == v if isinstance(v,str) else float(r[k]) == v
        for k,v in kwargs.items())]

def arr(rows, key):
    return np.array([float(r[key]) for r in rows])

def one(records, **kwargs):
    result = select(records, **kwargs)
    assert len(result)==1, (kwargs,len(result))
    return result[0]

def save(fig, name):
    fig.savefig(FIG/(name+'.pdf'), bbox_inches='tight', pad_inches=.025,
                metadata={'CreationDate':None,'ModDate':None,'Title':name})
    plt.close(fig)

modes = read(DATA/'modes.csv')
def physical_modes():
    fig,ax = plt.subplots(1,3,figsize=(6.65,1.52),width_ratios=[1.43,1,1],
                            gridspec_kw={'wspace':.31})
    for a,title in zip(ax,('A   Strain  /  initial amplitude',
                           r'B   Oscillation  $u$',
                           r'C   Damping  $v$')):
        a.set_title(title, pad=6)
        a.grid(axis='y')
    for a in ax[1:]:
        a.axvline(.68,color=MUTE,alpha=.75,ls=':',lw=.9)
        a.set(xlim=(-.015,.916),xticks=[0,.3,.6,.9],xlabel=r'Spin  $\chi$')
    time = np.linspace(0,12,601)
    for mode,c,mk in [(220,TEAL,'o'),(221,RUST,'s')]:
        vals = select(modes, mode=mode)
        row = one(vals,spin=.68)
        f,tau = float(row['f_ref']),float(row['tau_ref'])
        wave = np.exp(-time/tau)*np.cos(2*np.pi*f*time/1000)
        ax[0].plot(time,wave,color=c,label=str(mode))
        for a,k in zip(ax[1:],('u','v')):
            a.plot(arr(vals,'spin'),arr(vals,k+'_ref'),color=c,lw=1.25)
            a.plot(arr(vals,'spin'),arr(vals,k+'_vqe'),color=c,marker=mk,
                linestyle='none',mec=c,mfc='white',mew=.8,ms=3)
    ax[0].set(xlim=(0,12),xticks=[0,3,6,9,12],ylim=(-.70,1.10),
              yticks=[-.5,0,.5,1.0],xlabel='Time from onset  (ms)')
    ax[0].legend(loc='upper right',handletextpad=.45,borderaxespad=.12)
    ax[1].set(ylim=(.31,.71),yticks=[.35,.45,.55,.65])
    ax[2].set(ylim=(.04,.30),yticks=[.05,.10,.15,.20,.25,.30])
    save(fig,'spectrum')

def ordering():
    obs,anc=read(DATA/'ordering.csv'),read(DATA/'ancilla.csv')
    fig,ax=plt.subplots(1,2,figsize=(3.22,1.20),sharey=True,
                   gridspec_kw={'wspace':.17})
    for a,mode in zip(ax,[220,221]):
        x=select(obs,mode=mode)
        y=select(anc,mode=mode,detune=.05)
        shots=arr(y,'budget')
        assert np.all(shots==9*arr(x,'shots'))
        a.set_title(str(mode), pad=4)
        a.grid(axis='y')
        a.plot(shots,arr(x,'ordered'),'s-',ms=3,c=RUST,label='Pauli')
        a.plot(shots,arr(y,'positive'),'o-',ms=3,c=TEAL,label='Ancilla')
        a.set_xscale('log',base=4)
        a.set_xticks(shots,labels=['2.3','9.2','36.9','147'])
        a.set(xlim=(1800,189000),ylim=(0,107),yticks=[0,25,50,75,100])
    ax[0].set_ylabel('Wins  /  100',fontsize=8)
    fig.text(.53,-.19,'Shots per candidate  (thousands)',ha='center',fontsize=8)
    ax[0].legend(loc='lower center',bbox_to_anchor=(.50,-.07),framealpha=1,
                 borderpad=0,handlelength=1,handletextpad=.4,labelspacing=.25,
                 fontsize=7.1)
    save(fig,'ordering')

METHODS = ('pauli','ancilla','adaptive','spsa')
LABELS = ('Pauli · 2q', 'Ancilla · 3q', 'Adaptive · 3q', 'SPSA · 3q')
COLORS = (RUST, TEAL, PURPLE, GOLD)
MARKS = ('s','o','D','^')
LOW, HIGH = 97920, 1566720
def convergence(history):
    fig,axes = plt.subplots(1,4,figsize=(6.58,1.51),sharey=True,
                       gridspec_kw={'wspace':.16})
    for a,(mode,budget) in zip(axes,[(m,b) for m in (220,221) for b in (LOW,HIGH)]):
        a.set_title(f'{mode}  /  {budget:,}',fontsize=8.3,pad=6)
        a.set_yscale('log')
        a.axhline(1,lw=.85,color=MUTE,ls='--')
        a.grid(axis='y',which='major')
        a.set(xlim=(-.03,1.03),xticks=[0,.5,1],xticklabels=['0','50','100'])
        for method,color,mk in zip(METHODS,COLORS,MARKS):
            sub = select(history, mode=mode,budget=budget,noise=0,method=method)
            x=[]; y=[]
            for step in range(11):
                rows=select(sub,step=step)
                assert len(rows)==12
                x.append(np.median(arr(rows,'shots'))/budget)
                y.append(np.percentile(arr(rows,'rel_error')*100,[25,50,75]))
            lo,mid,hi=np.asarray(y).T
            a.fill_between(x,lo,hi,color=color,alpha=.10,lw=0)
            a.plot(x,mid,marker=mk,mfc='white',mew=.85,ms=2.6,c=color,lw=1.1)
    axes[0].set_ylabel('Relative error  (%)')
    fig.text(.512,-.145,'Fraction of shot budget used  (%)',ha='center',fontsize=8)
    fig.legend([Line2D([],[],c=col,marker=mk,mfc='white',mew=1,ms=4)
               for col,mk in zip(COLORS,MARKS)],LABELS,ncol=4,loc='lower center',
               bbox_to_anchor=(.507,-.40),handlelength=1.8,columnspacing=2.4)
    save(fig,'progress')

def event_plot(summary):
    fresh=read(REPL/'summary.csv')
    obs=read(DATA/'observations.csv') + read(EXP/'second_event.csv')
    fig,axes=plt.subplots(1,3,figsize=(6.65,1.62),gridspec_kw={'wspace':.51},
                          width_ratios=[1.95,1,1.03])
    # Match the ordering of the source records, including the second event last.
    labels=['220 · late', '221 · early', '220 · full', '220 · 2015']
    for a,key,title,ticks,labs in zip(axes,('f','gamma','tau'),
         (r'A   $f$  (Hz)', r'B   $\gamma$  (s$^{-1}$)',r'C   $\tau$  (ms)'),
         ([240,250,260,270],[200,500,800],[3.5,4.5,5.5]),
         (labels,labels[:2],labels[2:])):
        rows=select(obs,quantity=key)
        a.set_title(title,pad=7)
        a.grid(axis='x')
        a.spines['bottom'].set_visible(False)
        a.set_yticks(range(len(rows)),labels=labs,fontsize=7.0)
        a.set_xticks(ticks)
        a.set_ylim(len(rows)-.46,-.42)
        for i,row in enumerate(rows):
            mode=int(row['mode'])
            med,low,hi = map(float,(row['median'],row['low'],row['high']))
            a.errorbar(med,i, xerr=[[med-low],[hi-med]],fmt='o',ms=3.25,
                      color=INK,lw=1.1,capsize=2,capthick=1)
            if row.get('event','')=='GW150914':
                ref=float(row['ref'])
            else:
                ref=float(one(modes,mode=mode,spin=.68)[key+'_ref'])
                fit=one(summary,mode=mode,budget=HIGH,noise=0,method='ancilla')
                a.plot(float(fit['median_'+key]),i+.175,'^',ms=3.7,color=RUST)
                extra=one(fresh,mode=mode,arm='ancilla')
                a.plot(float(extra['median_'+key]),i+.345,'s',ms=3.2,color=PURPLE)
            a.plot(ref,i-.18,'D',mfc='white',mec=TEAL,ms=3.5,mew=1.05)
    fig.legend([Line2D([],[],color=INK,marker='o',ms=3.4,lw=1.1),
                Line2D([],[],color=TEAL,mfc='white',marker='D',ms=3.5,lw=0),
                Line2D([],[],color=RUST,marker='^',ms=4.0,lw=0),
                Line2D([],[],color=PURPLE,marker='s',ms=3.5,lw=0)],
                ['Published 90% interval','Kerr / exact VQE',
                 'Ancilla · 12 runs','Ancilla · 48 runs'],ncol=4,loc='lower center',
                bbox_to_anchor=(.49,-.29),columnspacing=1.7,handletextpad=.35)
    save(fig,'events')

def table(summary):
    rows=[]
    for budget,noise,label in ((LOW,0,'97,920'),(HIGH,0,'1,566,720'),(HIGH,.01,'1,566,720$^*$')):
        if rows:
            rows.append(r'\midrule')
        for mode in (220,221):
            for j,method in enumerate(METHODS[:2] if noise else METHODS):
                r=one(summary,method=method,mode=mode,budget=budget,noise=noise)
                assert int(r['n'])==12
                if mode==221 and j==0:
                    rows.append(r'\addlinespace[2pt]')
                def med(key):
                    return float(r['median_'+key])
                vals=[label if j==0 and mode==220 else '',str(mode) if j==0 else '',
                      ('Pauli','Ancilla','Adaptive','SPSA')[j],
                      f'{med("f_error"):.2f}',f'{med("tau_error"):.3f}',
                      f'{1000*med("abs_error"):.2f}',f'{100*med("rel_error"):.2f}',
                      f'{r["wins"]}/12',
                      '$'+f'{100*float(r["ci_low"]):.0f}' +r'\text{--}'+
                      f'{100*float(r["ci_high"]):.0f}$',
                      r['wrong'],f'{med("seconds"):.2f}']
                rows.append(' & '.join(vals)+r'\\')
    (ROOT/'outcomes.tex').write_text('\n'.join(rows)+'\n',encoding='utf-8')

REPL = ROOT.parent/'replication'
NAMES = {'ancilla':'Ancilla','pauli':'Pauli','identity':'Identity',
         'flip':'Flip','vote':'Vote'}
ARMS = list(NAMES)
REPL_PAIRS = [('ancilla','pauli'),('ancilla','identity'),('ancilla','flip'),
              ('vote','flip'),('ancilla','vote')]

def replication_assets():
    """Generated rows and absolute success-rate contrasts, excluding discovery."""
    contrasts=read(REPL/'contrasts.csv')
    summary=read(REPL/'summary.csv')
    assert len(summary)==len(contrasts)==10
    assert sum(int(x['total_shots']) for x in summary)==752_025_600
    fig,axes=plt.subplots(1,2,figsize=(6.55,1.35),sharey=True,
                          gridspec_kw={'wspace':.15})
    rows=[]
    for a,mode,color,marker in zip(axes,(220,221),(TEAL,RUST),('o','s')):
        a.set_title(f'{mode}   /   difference in success rate',fontsize=8.4)
        a.axvline(0,c=INK,lw=.85,ls='--',zorder=1)
        a.grid(axis='x')
        a.spines['bottom'].set_visible(False)
        a.tick_params(axis='x',length=0)
        a.set(xlim=(-24,161),xticks=[0,40,80],ylim=(4.5,-.5))
        a.set_yticks(range(5),labels=[NAMES[x]+' − '+NAMES[y] for x,y in REPL_PAIRS])
        for j,(x,y) in enumerate(REPL_PAIRS):
            row=one(contrasts,mode=mode,a=x,b=y)
            mid,lo,hi=[100*float(row[k]) for k in ('delta','low','high')]
            assert lo<=mid<=hi
            first,second=(one(summary,arm=k,mode=mode) for k in [x,y])
            truth=(float(first['wins'])-float(second['wins']))/48
            assert np.isclose(mid/100,truth)
            a.errorbar(mid,j,xerr=[[mid-lo],[hi-mid]],fmt=marker,
                     ms=3.8,c=color,lw=1.3,capsize=2,capthick=1)
            lab=f'{mid:+.1f} [{lo:.1f}, {hi:.1f}]'.replace('-','−')
            a.text(95,j,lab,ha='left',va='center',fontsize=7.1)
        if rows:
            rows.append(r'\midrule')
        for arm in ARMS:
            r=one(summary,mode=mode,arm=arm)
            assert int(r['n'])==48 and int(r['budget'])==HIGH
            def med(k):
                return float(r['median_'+k])
            vals=[str(mode) if arm=='ancilla' else '',NAMES[arm],
                  {'pauli':'2','vote':'5'}.get(arm,'3'),
                  f'{med("f_error"):.2f}',f'{med("tau_error"):.3f}',
                  f'{1000*med("abs_error"):.2f}',f'{100*med("rel_error"):.2f}',
                  f'{r["wins"]}/48',f'{100*float(r["success_rate"]):.1f}',
                  f'{100*float(r["ci_low"]):.0f}--{100*float(r["ci_high"]):.0f}',
                  str(r['ever']),str(r['lost']),str(r['wrong'])]
            rows.append(' & '.join(vals)+r'\\')
    fig.text(.53,-.147,'Percentage points   /   positive values favor the first protocol',
             ha='center',fontsize=8)
    save(fig,'contrasts')
    (ROOT/'replication.tex').write_text('\n'.join(rows)+'\n',encoding='utf-8')

def strain_plot():
    traces=read(ROOT.parent/'strain'/'trace.csv')
    fig,axes=plt.subplots(2,2,figsize=(6.55,1.47),sharex=True,sharey=True,
                          gridspec_kw={'wspace':.09,'hspace':.16})
    for j,event in enumerate(('GW250114','GW150914')):
        rows=select(traces,event=event)
        assert len(rows)==1024
        x=arr(rows,'time_ms')
        for i,(detector,col) in enumerate((('H1',TEAL),('L1',RUST))):
            a=axes[i,j]
            if not i:
                a.set_title(event,pad=4)
            if not j:
                a.set_ylabel(detector,color=col,labelpad=2)
            a.axvline(0,c=MUTE,ls=':',lw=.85)
            a.grid(axis='y')
            a.plot(x,arr(rows,detector),lw=.68,c=col)
            a.set_xlim(-125,125)
            a.set_xticks([-100,-50,0,50,100])
            if not i:
                a.tick_params(axis='x',length=0)
    fig.text(.49,-.195,'Time relative to the catalog event sample  (ms)',
             ha='center',fontsize=8)
    save(fig,'strain')

def gate_plot():
    records=read(ROOT.parent/'gates'/'stress.csv')
    fig,axes=plt.subplots(1,2,figsize=(3.31,1.06),sharey=True,
                         gridspec_kw={'wspace':.10})
    for j,(a,mode) in enumerate(zip(axes,[220,221])):
        a.set_title(str(mode),pad=4)
        a.grid(axis='y')
        a.axhline(0,lw=.6,color=MUTE)
        for k,(key,col) in enumerate((('ancilla',TEAL),('vote',PURPLE))):
            signal=[float(one(records,mode=mode,readout=key,dep=l,flip=.01)['z_9216'])
                    for l in [0,.001,.005]]
            a.bar(np.arange(3)+.19*(2*k-1),signal,width=.35,color=col)
        a.set_xticks([0,1,2],labels=['0','0.1','0.5'])
        a.set_xlim(-.5,2.5)
    axes[0].set_ylabel('Gap  /  SD')
    fig.text(.512,-.25,'CNOT depolarization  (%)',ha='center',fontsize=8)
    save(fig,'gates')

def matched_benchmarks():
    timings=read(REPL/'classical.csv')
    lines=[]
    for mode in [220,221]:
        for key in ['determinant','bfgs']:
            r=one(timings,mode=mode,method=key)
            line=[str(mode) if key=='determinant' else '',
                  'Determinant' if key=='determinant' else 'BFGS',
                  str(int(float(r['nfev']))),f'{float(r["median_ms"]):.1f}',
                  f'{float(r["q25_ms"]):.1f}--{float(r["q75_ms"]):.1f}']
            lines.append(' & '.join(line)+r'\\')
    (ROOT/'benchmarks.tex').write_text('\n'.join(lines)+'\n',encoding='utf-8')

def event_rows(summary):
    rows=[]
    fresh=read(REPL/'summary.csv')
    for mode in (220,221):
        if rows:
            rows.append(r'\addlinespace[2pt]')
        kerr=one(modes,mode=mode,spin=.68)
        old=one(summary,mode=mode,method='ancilla',noise=0,budget=HIGH)
        rep=one(fresh,mode=mode,arm='ancilla')
        for label,r in (('Kerr',kerr),('Ancilla 12',old),('Ancilla 48',rep)):
            def value(k):
                return float(r[k+'_ref' if label=='Kerr' else 'median_'+k])
            vals=[str(mode) if label=='Kerr' else '',label,
                  f'{value("f"):.6f}',f'{value("gamma"):.2f}',f'{value("tau"):.6f}']
            rows.append(' & '.join(vals)+r'\\')
    (ROOT/'event_rows.tex').write_text('\n'.join(rows)+'\n',encoding='utf-8')

def profile_plot():
    rows=read(ROOT.parent/'strain'/'profile.csv')
    fig,axes=plt.subplots(1,2,figsize=(3.25,1.08),sharex=True,
                           gridspec_kw={'wspace':.34})
    for a,key,title in zip(axes,('f','gamma'),(r'$f$ (Hz)',r'$\gamma$ (s$^{-1}$)')):
        a.set_title(title,pad=4)
        a.grid(axis='y')
        for n,color,marker,offset in [(64,TEAL,'o',-.1),(128,RUST,'s',0),(256,PURPLE,'^',.1)]:
            data=select(rows,detector='network',samples=n)
            assert len(data)==4 and (arr(data,'delay')==[6,10.5,15,20]).all()
            a.plot(np.arange(4)+offset,arr(data,key),ls='none',marker=marker,
                   c=color,ms=3.25,mew=.4)
        a.set_xlim(-.36,3.36)
        a.set_xticks(np.arange(4),labels=['6','10.5','15','20'])
        a.tick_params(axis='both',labelsize=7.1)
    axes[0].set(ylim=(230,256),yticks=[230,240,250])
    axes[1].set(ylim=(180,290),yticks=[200,240,280])
    fig.text(.51,-.25,r'Start delay  /  $t_M$',ha='center',fontsize=8)
    save(fig,'profile')

GATE=ROOT.parent/'gate_runs'
CHANNELS=(0.,.001,.005)
ASSIGNMENTS=(0.,.01)
METHOD_NAMES={'ancilla':'3q','vote':'5q'}

def readout_diagram():
    """Logical circuits with a single ancilla or a three-bit decoded outcome."""
    from matplotlib.patches import Rectangle, Circle
    fig,axes=plt.subplots(1,2,figsize=(6.55,1.36),gridspec_kw={
        'width_ratios':[.89,1.11], 'wspace':.055})
    for a,vote in zip(axes,[False,True]):
        end=10.4 if vote else 8.35
        n=5 if vote else 3
        ink=PURPLE if vote else TEAL
        bg='#f0eef9' if vote else '#e4f4f3'
        a.set(xlim=(0,end),ylim=(4.46,-.60))
        a.set_aspect('equal')
        a.axis('off')
        title='B    Majority vote  /  5 qubits' if vote else 'A    Single flag  /  3 qubits'
        a.text(0,-.87,title,color=INK,fontsize=8.4,weight='bold',ha='left')
        def block(x,y,w,h,lab,col=ink,face=bg,fs=8):
            a.add_patch(Rectangle((x-w/2,y-h/2),w,h,facecolor=face,ec=col,lw=.85,zorder=3))
            a.text(x,y,lab,ha='center',va='center',fontsize=fs,color=col,zorder=4)
        for q in range(n):
            col=INK if q<2 else ink
            a.text(.03,q,rf'$q_{q}\,|0\rangle$',ha='left',va='center',color=col,fontsize=7.65)
            a.plot([1.37,5.25 if q<2 else end-2.55],[q,q],lw=.95,c=col)
        block(2.40,.50,1.40,1.64,r'$P(\theta)$',INK,'#ecf1f5')
        block(4.10,1,1.22,2.64,r'$U$')
        if vote:
            for j in (3,4):
                x=5.28+.86*(j-3)
                a.plot([x,x],[2,j],c=ink,lw=.95)
                a.add_patch(Circle((x,2),radius=.106,color=ink,zorder=4))
                a.add_patch(Circle((x,j),radius=.214,facecolor='white',ec=ink,lw=.9,zorder=4))
                for dx,dy in [(0,.214),(.214,0)]:
                    a.plot([x-dx,x+dx],[j-dy,j+dy],lw=.9,c=ink,zorder=5)
        for q in range(2,n):
            x=end-(3.20 if vote else 2.90)
            block(x,q,.67,.67,r'$Z$',fs=7.2)
            for offset in (-.045,.045):
                a.plot([x+.335,end-2.24],[q+offset,q+offset],c=ink,lw=.65)
        if vote:
            block(end-1.42,3,1.65,2.64,'2 of 3',ink,bg,7.2)
            a.annotate('',xy=(end-.015,3),xytext=(end-.59,3),arrowprops={
                'arrowstyle':'->','color':ink,'lw':.8,'shrinkA':0,'shrinkB':0})
        else:
            a.text(end-2.04,2,'1 bit',color=ink,ha='left',va='center',fontsize=7.6)
            a.text(.04,3.54,r'$k$ counts the shots decoded as zero.',
                fontsize=7.6,color=MUTE,ha='left',va='center')
    save(fig,'readouts')

def gate_table(summary):
    """Report all 24 pre-specified per-cell endpoints and monitor diagnostics."""
    rows=[]
    for mode in (220,221):
        for j,e in enumerate(ASSIGNMENTS):
            if rows:
                rows.append(r'\midrule')
            for d in CHANNELS:
                if d:
                    rows.append(r'\addlinespace[1.3pt]')
                for rname in METHOD_NAMES:
                    r=one(summary,mode=mode,readout=rname,dep=d,flip=e)
                    assert int(r['n'])==20 and int(r['budget'])==HIGH
                    assert int(r['ever'])-int(r['lost'])==int(r['wins'])
                    def med(k):
                        return float(r['median_'+k])
                    first=(rname=='ancilla')
                    start=first and d==0.
                    vals=[str(mode) if start else '',f'{e*100:.0f}' if start else '',
                          f'{100*d:g}' if first else '',METHOD_NAMES[rname],
                          f'{med("f_error"):.2f}',f'{med("tau_error"):.3f}',
                          f'{1000*med("abs_error"):.2f}',f'{100*med("rel_error"):.2f}',
                          f'{r["wins"]}/20',
                          f'{100*float(r["ci_low"]):.0f}--{100*float(r["ci_high"]):.0f}',
                          str(r['ever']),str(r['lost']),str(r['wrong']),
                          f'{1000*med("final_cost"):.2f}',f'{med("seconds"):.1f}']
                    rows.append(' & '.join(vals)+r'\\')
    (ROOT/'gate_results.tex').write_text('\n'.join(rows)+'\n',encoding='utf-8')

def gate_progress(history):
    """Median checkpoint errors for each mode, readout and channel setting."""
    fig,axes=plt.subplots(1,4,figsize=(6.75,1.41),sharey=True,
                          gridspec_kw={'wspace':.11})
    colors=(TEAL,PURPLE,RUST)
    for a,(mode,e) in zip(axes,[(m,e) for m in (220,221) for e in ASSIGNMENTS]):
        a.set_title(rf'{mode}  /  $e={100*e:.0f}\%$',pad=5)
        a.axhline(1,lw=.95,color=INK,ls=(0,(1.8,2)))
        a.grid(axis='y',which='major')
        a.set(xlim=(-.28,10.28),xticks=[0,5,10],xticklabels=['0','50','100'])
        subset=select(history,mode=mode,flip=e)
        for idx,(readout,ls,mark) in enumerate([('ancilla','-','o'),('vote','--','s')]):
            for d,c in zip(CHANNELS,colors):
                traces=select(subset,readout=readout,dep=d)
                assert len(traces)==11*20
                med=[]
                for step in range(11):
                    samples=select(traces,step=step)
                    assert len(samples)==20
                    med.append(np.median(arr(samples,'rel_error'))*100)
                a.plot(range(11),med,ls=ls,marker=mark,mfc=('white' if idx else c),
                       mew=.8,ms=2.40,color=c,lw=1.05)
    axes[0].set_ylabel('Relative error  (%)')
    axes[0].set_ylim(bottom=0.)
    fig.text(.51,-.175,'Total shots used  (%)',ha='center',fontsize=8)
    legs=[Line2D([],[],c=col,lw=1.6) for col in colors]+[
          Line2D([],[],c=INK,lw=1.1,marker='o',ms=3.0),
          Line2D([],[],c=INK,lw=1.1,ls='--',marker='s',mfc='white',ms=3.0)]
    labels=[rf'$\lambda={d*100:g}\%$' for d in CHANNELS]+['Single · 3q','Vote · 5q']
    fig.legend(legs,labels,ncol=5,loc='lower center',bbox_to_anchor=(.512,-.45),
               handlelength=2.0,columnspacing=1.75,handletextpad=.56)
    save(fig,'gate_progress')

def gate_changes(summary,comparisons):
    """All pre-specified independent differences in endpoint hit proportions."""
    fig,axes=plt.subplots(1,3,figsize=(6.55,1.69),sharex=True,
                        gridspec_kw={'wspace':.66})
    # One row corresponds to one noise setting with two separate mode estimates.
    specs=[
        ('A   Vote − single',r'$\lambda$ / $e$',
          [(f'{100*d:g} / {100*e:g}',('vote',d,e),('ancilla',d,e))
            for e in ASSIGNMENTS for d in CHANNELS]),
        ('B   CNOT mixing',r'$q$ / $\lambda$ / $e$',
          [(f'{METHOD_NAMES[k][0]} / {100*d:g} / {100*e:g}',(k,d,e),(k,0.,e))
            for k in METHOD_NAMES for e in ASSIGNMENTS for d in CHANNELS[1:]]),
        ('C   Bit flips',r'$q$ / $\lambda$',
          [(f'{METHOD_NAMES[k][0]} / {100*d:g}',(k,d,.01),(k,d,0.))
            for k in METHOD_NAMES for d in CHANNELS])]
    used=0
    for a,(title,keys,pairs) in zip(axes,specs):
        a.set_title(title,pad=5,fontsize=7.9)
        a.text(-.058,1.044,keys,transform=a.transAxes,color=MUTE,fontsize=7.3,ha='right')
        a.axvline(0,color=INK,lw=.85,ls='--',zorder=1)
        a.grid(axis='x')
        a.spines['bottom'].set_visible(False)
        a.tick_params(axis='x',length=0,labelsize=7.2)
        a.set(xlim=(-102,102),xticks=[-100,-50,0,50,100],ylim=(len(pairs)-.5,-.5))
        a.set_yticks(range(len(pairs)),labels=[row[0] for row in pairs],fontsize=7.1)
        for j,(_,u,v) in enumerate(pairs):
            k1,d1,e1=u
            k2,d2,e2=v
            if j%2==0:
                a.axhspan(j-.5,j+.5,facecolor='#f0f4f6',zorder=-2)
            for mode,col,mark,off in [(220,TEAL,'o',-.157),(221,RUST,'s',.157)]:
                row=one(comparisons,mode=mode,readout=k1,dep=d1,flip=e1,
                        other_readout=k2,other_dep=d2,other_flip=e2)
                used+=1
                mid,lo,hi=[100*float(row[k]) for k in ('delta','low','high')]
                assert lo<=mid<=hi
                v1=one(summary,mode=mode,readout=k1,dep=d1,flip=e1)
                v2=one(summary,mode=mode,readout=k2,dep=d2,flip=e2)
                assert np.isclose(mid,5*(float(v1['wins'])-float(v2['wins'])))
                a.errorbar(mid,j+off,xerr=[[mid-lo],[hi-mid]],fmt=mark,
                    ms=2.8,c=col,lw=.95,capsize=1.2,capthick=.9)
    assert used==len(comparisons)==40
    fig.text(.505,-.16,'Change in success rate  (percentage points)',ha='center',fontsize=8)
    save(fig,'gate_changes')

def compiled_assets():
    summary=read(GATE/'summary.csv')
    assert len(summary)==24
    assert sum(int(x['total_shots']) for x in summary)==752_025_600
    readout_diagram()
    gate_table(summary)
    gate_progress(read(GATE/'history.csv'))
    gate_changes(summary,read(GATE/'contrasts.csv'))

def main():
    compiled_assets()
    profile_plot()
    strain_plot()
    gate_plot()
    matched_benchmarks()
    replication_assets()
    summary=read(EXP/'summary.csv')
    history=read(EXP/'history.csv')
    physical_modes()
    ordering()
    convergence(history)
    event_plot(summary)
    event_rows(summary)
    table(summary)

if __name__=='__main__':
    main()
