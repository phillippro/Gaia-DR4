import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
plt.rcParams.update({'text.color':'#183549','axes.labelcolor':'#183549','xtick.color':'#183549','ytick.color':'#183549','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def early():
 a=pd.read_csv('main/windows.csv');a=a[a.qc>10].sort_values(['qc','phase','B'])
 f,ax=plt.subplots(figsize=(8,3.35),layout='constrained')
 for k,(i,g) in enumerate(a.groupby('id',sort=False)):
  for b,color in enumerate(['#456883','#058679']):
   v=g[g.B==b].qmin_c
   x=k+(.14 if b else -.14)
   ax.vlines(x,v.min(),v.max(),lw=2,color=color)
   ax.scatter(x,v.mean(),s=28,c=color,label=(['Without B','With B'][b] if not k else None),zorder=3)
 ax.axhline(10,color='#c05b26',ls='--',label='10 au')
 ax.set_xticks(range(14),a.id.unique());ax.set_xlabel('System ID, ordered by initial pericentre of c');ax.set_ylabel('Minimum pericentre of c (au)');ax.legend(frameon=False,ncol=3,loc='upper left');ax.grid(axis='y',alpha=.18)
 f.savefig('early.png',dpi=195);plt.close()
def fate():
 a=pd.read_csv('outcomes.csv').sort_values(['id','B','phase'])
 names=['screen','bound','HJ','disruption','lost','wide','encounter']
 labels=['Screen to 1 Myr','IAS15 to 1 Myr','Hot Jupiter','Disruption','Unbound exit','Wide exit','Other encounter']
 colors=['#d9e7ea','#81b1c4','#038070','#e38147','#344961','#8a76ae','#c23b5c']
 z=np.array([names.index(t) for t in a.status]).reshape(24,8).T
 f,ax=plt.subplots(figsize=(8.3,3.85),layout='constrained')
 ax.imshow(z,aspect='auto',cmap=ListedColormap(colors),vmin=0,vmax=6)
 ax.set_xticks(range(24),range(50,74),fontsize=9);ax.set_yticks(range(8),[str(i%4) for i in range(8)])
 ax.set_xticks(np.arange(23)+.5,minor=True);ax.set_yticks(np.arange(7)+.5,minor=True);ax.grid(which='minor',color='white',lw=1);ax.tick_params(which='both',length=0)
 for sp in ax.spines.values():sp.set_visible(False)
 ax.axhline(3.5,lw=3,c='white');ax.set_xlabel('System ID')
 for b,label in enumerate(['No B','With B']):ax.text(-.05,.75-.5*b,label,rotation=90,ha='center',va='center',transform=ax.transAxes,weight='bold')
 ax.legend(handles=[Patch(color=colors[k],label=labels[k]) for k in range(7) if k in z],loc='lower center',bbox_to_anchor=(.5,1.005),ncol=4,frameon=False,fontsize=9)
 f.savefig('fates.png',dpi=200);plt.close()
if __name__=='__main__':
 early()
 if __import__('os').path.exists('outcomes.csv'):fate()
