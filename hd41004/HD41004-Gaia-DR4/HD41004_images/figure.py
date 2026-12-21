import numpy as np, matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
r=np.load('results.npz')
navy='#163451';teal='#00786c';red='#ba4a2c'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#aabbcc','text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy})
fig=plt.figure(figsize=(10,7.5),layout='constrained')
gs=fig.add_gridspec(3,3,height_ratios=[1,.16,1.42])
i=0
for k,(a,label) in enumerate([(r['Z'][i],'Observed window'),(r['Z'][i]-r['single'][i],'One-star residual'),(r['Z'][i]-r['binary'][i],'Two-star residual')]):
 ax=fig.add_subplot(gs[0,k]);ax.set_title(label,weight='bold')
 im=ax.imshow(a.T*100,origin='lower',cmap='inferno' if k==0 else 'RdBu_r',norm=SymLogNorm(.15,vmin=0,vmax=30) if k==0 else None,**({} if k==0 else dict(vmin=-1,vmax=1)))
 ax.set_xlabel('Along-scan sample');ax.set_xticks([0,4,8,12,16])
 if k==0:ax.set_ylabel('Across-scan sample')
 if k!=1:fig.colorbar(im,cax=fig.add_subplot(gs[1,0] if k==0 else gs[1,1:]),orientation='horizontal',label='Window flux (%)' if k==0 else 'Observed minus fitted flux (% of window, clipped at ±1%)')
ax=fig.add_subplot(gs[2,:])
p=np.loadtxt('sensitivity.csv',delimiter=',',skiprows=1)
for j,col in [(2,navy),(3,teal),(4,red)]:
 ax.plot(p[:,0],p[:,j],color=col,lw=1.65,label='B/A = '+['0.045','0.054','0.065'][j-2])
ax.axvline(963,color='#555',ls='--',lw=1,label='963 days');ax.set(xlim=(400,1600),xlabel='Trial period (days)',ylabel='Along-scan RMS (mas)')
ax.legend(ncol=4,loc='upper center',frameon=False)
ax.set_title('Gaia centroids with differential correction from the 2D fits',weight='bold',pad=10)
ax.set_ylim(top=ax.get_ylim()[1]+.014)
fig.suptitle('HD 41004   /   Gaia DR4 image deblending',fontsize=16,weight='bold')
fig.savefig('HD41004_deblending.png',dpi=180)
