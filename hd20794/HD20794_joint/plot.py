import matplotlib.pyplot as plt,numpy as np
fig,axes=plt.subplots(1,3,figsize=(13,4.2),layout='constrained')
for red,color,label in [("0","#bd7742","White noise"),("0.45","#81949e","Stronger correlation + RV split"),("0.22","#005c73","Reference")]:
 a=np.loadtxt('incl'+red+'_0.6.csv',delimiter=',')
 o=np.loadtxt('outer'+red+'.csv',delimiter=',')
 for ax,x,y in zip(axes,[a[:,0],o[:,0],o[:,1]],[a[:,1],o[:,2],o[:,3]]):
  ax.plot(x,y,color=color,lw=2 if red=="0.22" else 1.4,label=label)
  ax.set_xscale('log')
for ax,title,xl,yl in zip(axes,['Inclination leverage','Circular companion search','Conditional mass limits'],['Folded inclination (deg)','Period (years)','Semimajor axis (au)'],['Likelihood relative to edge-on','Bayes factor at fixed period','95th percentile (Jupiter masses)']):
 ax.set(title=title,xlabel=xl,ylabel=yl)
 ax.grid(alpha=.18);ax.spines[['right','top']].set_visible(False)
axes[0].legend(loc='lower right',frameon=False,fontsize=8)
axes[1].set_yscale('log');axes[1].axhline(1,ls=':',c='black')
axes[2].set_ylim(bottom=0)
for a,t in zip(axes,[[.5,1,2,5,10,30,90],[3,5,10,20,50],[2,3,5,10]]):
 a.set_xticks(t,labels=list(map(str,t)))
fig.suptitle('HD 20794   /   Gaia DR4 + Hipparcos-2 + HARPS + ESPRESSO',fontsize=15)
fig.savefig('HD20794.png',dpi=170)
