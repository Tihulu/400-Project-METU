"""Vector figures for the note. Run in the directory containing bound.py."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np
from pathlib import Path
from bound import volume_bound
from refined import refined_bound

HERE=Path(__file__).parent
OUT=HERE/'figures'
OUT.mkdir(exist_ok=True)
navy='#172f46'
teal='#00786d'
orange='#b34b19'
blue='#365cab'
gray='#566877'
plt.rcParams.update({'font.size':9,'text.color':navy, 'axes.labelcolor':navy,
                     'axes.spines.right':False,'axes.spines.top':False,
                     'axes.edgecolor':'#9daeb6','xtick.color':gray,'ytick.color':gray,
                     'axes.titleweight':'bold','axes.titlelocation':'left',
                     'axes.titlesize':10,'axes.titlepad':9,'pdf.fonttype':42})


def region():
    fig,ax=plt.subplots(figsize=(6.55,2.1))
    x=np.linspace(5.75,10,400)
    old=np.linspace(6,10,400)
    ax.axvspan(5.75,6,color='#fcecd7')
    ax.text(5.88,.73,'New range',rotation=90,ha='center',va='center',color=orange,fontsize=8)
    ax.plot(x,[refined_bound(t)/(1.5*t) for t in x],lw=2.3,c=teal,label='Two terms in the reference')
    ax.plot(old,[volume_bound(t)/(1.5*t) for t in old],lw=1.65,ls='--',c=blue,label='One term')
    for t,f,c in [(5.75,refined_bound,teal),(6,volume_bound,blue)]:
        ax.scatter([t],[f(t)/(1.5*t)],s=22,zorder=3,c=c)
    ax.legend(loc='lower right',frameon=False,fontsize=8)
    ax.set(ylim=(.44,.925),xlim=(5.6,10.1),yticks=[.5,.6,.7,.8,.9],
           ylabel='Bound / electric gap',xlabel=r'Bare coupling parameter  $x=g_0^2$')
    ax.set_xticks([5.75,6,7,8,9,10],['5.75','6','7','8','9','10'])
    ax.grid(axis='y',lw=.5,c='#dde4ee')
    ax.tick_params(length=3)
    fig.subplots_adjust(left=.085,right=.977,top=.95,bottom=.28)
    fig.savefig(OUT/'regimes.pdf')
    plt.close(fig)


def cutoff():
    rows=np.genfromtxt(HERE/'cube_reference'/'cube.csv',names=True,delimiter=',')
    fig,axes=plt.subplots(1,2,figsize=(6.6,2.38))
    for ax, series,title,limits in [(axes[0],[.5,1.],'A    Smaller couplings',(1.4,4.35)),
                                    (axes[1],[2.,4.],'B    Larger couplings',(2.5,6.6))]:
        for x,col,mark in zip(series,[blue,teal],['o','s']):
            a=rows[rows['x']==x]
            ax.plot(a['jmax'],a['gap'],lw=1.6,c=col,marker=mark,markersize=4.5)
            ax.text(2.08,a['gap'][-1],f'x = {x:g}',color=col,size=8.5,va='center')
        ax.set(xticks=[.5,1,1.5,2],xlabel=r'Link cutoff $J$',title=title,ylim=limits,xlim=(.4,2.55))
        ax.grid(axis='y',color='#dce2e5',lw=.7)
        ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    axes[0].set_ylabel(r'Cube gap $a\Delta_J$')
    fig.subplots_adjust(left=.09,right=.99,top=.84,bottom=.23,wspace=.22)
    fig.savefig(OUT/'cutoff.pdf')
    plt.close(fig)


if __name__=='__main__':
    region()
    cutoff()
