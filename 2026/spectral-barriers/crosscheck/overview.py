from trial import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ink='#172c42'; green='#087867'; blue='#3f5e99'; coral='#b64f30'
plt.rcParams.update({'text.color':ink,'font.size':10,'axes.labelcolor':ink,'axes.titleweight':'bold','axes.titlepad':13,'axes.edgecolor':'#c6cfd5','axes.spines.top':False,'axes.spines.right':False,'xtick.color':ink,'ytick.color':ink})
fig,axs=plt.subplots(2,2,figsize=(12,8.8))
fig.subplots_adjust(left=.095,right=.96,top=.835,bottom=.15,hspace=.61,wspace=.31)
fig.text(.04,.934,'Kerr–Newman modes in different radial bases',weight='bold',size=21)
fig.text(.04,.892,'A–B   Spectral diagnostics at a 1% complex frequency offset.     C–D   Fresh spins with 64 ideal shots per probe.',size=11)
a,b,c,d=axs.flat
def style(ax,title,y):
    ax.set_title(title,loc='left',size=12)
    ax.set_ylabel(y)
    ax.grid(axis='y',alpha=.21)
    ax.set_axisbelow(True)
style(a,'A   Normalized smallest singular value','Median σ₁ / √n')
style(b,'B   Weight on that singular direction','Median squared overlap')
df=pd.read_csv(DATA/'weights.csv').query('shift>0').copy()
df['probe']=df.sv1/np.sqrt(df.n)
for ax,key in [(a,'probe'),(b,'weight1')]:
    for meth,col,tag in [('nodal',ink,'Nodal'),('scaled',green,'Degree scaling'),('modal',blue,'Ultraspherical'),('integral',coral,'Integration')]:
        v=df[df.method==meth].groupby('n')[key].median()
        ax.plot(np.log2(v.index),v.values,'o-',color=col,label=tag)
    ax.set_yscale('log')
    ax.set_xticks(np.arange(3,9),[8,16,32,64,128,256]);ax.set_xlabel('Radial dimension n')
a.legend(loc='lower left',ncol=2,frameon=False,fontsize=8)
style(c,'C   Joint success at 1%','Successful runs out of 288')
style(d,'D   Logical gates per search','CNOTs (millions)')
s=pd.read_csv(DATA/'transfer_runs.csv')
for i,(policy,colour,tag) in enumerate([('baseline',ink,'Nodal'),('hybrid',green,'Branch-specific')]):
    v=s[s.policy==policy].groupby('sign').agg(hits=('hit','sum'),cx=('cx','mean')).loc[[1,-1]]
    for ax,val,fmt in [(c,v.hits,'%.0f'),(d,v.cx/1e6,'%.1f')]:
        rect=ax.bar(np.arange(2)+(i-.5)*.37,val,width=.34,color=colour,label=tag)
        ax.bar_label(rect,fmt=fmt,padding=3,fontsize=10)
        ax.set_xticks(range(2),['Gravity-led','Electromagnetic-led'])
        ax.legend(ncol=2,loc='upper center',frameon=False,fontsize=9)
c.set_ylim(0,350);c.set_yticks([0,72,144,216,288]);d.set_ylim(0,735);d.set_yticks([0,150,300,450,600])
fig.text(.04,.075,'The same colors identify the representations in A and B. Weight can move to other singular directions as the grid grows.',size=10)
fig.text(.04,.046,'C–D   The new policy uses shorter filters with degree scaling for gravity and full-length ultraspherical projection for EM.',size=10)
fig.text(.04,.019,'Both Mω and λ must match the fine-grid numerical targets. Gate costs exclude routing and error correction.',size=10)
fig.savefig(DATA.parent/'Summary.png',dpi=180)
