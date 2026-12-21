import numpy as np,glob
from scipy.special import logsumexp
import matplotlib.pyplot as plt
D=np.array([list(map(float,l.split()[:4])) for f in ['log','log2'] for l in open(f)])
def meanlog(y):return logsumexp(y)-np.log(len(y))
z0=meanlog(D[D[:,0]==0,3]);rows=[]
for j in range(1,6):
 d=D[D[:,0]==j];m=meanlog(d[:,3]);r=[];p=[]
 for seed in d[:,1]:
  a=np.load(f'b{j}_{int(seed)}.npy');r.append(np.mean((a[:,11]+.2)*np.log(101)/20));p.append((a[:,11]>3).mean())
 rows.append([j,meanlog(d[:,2])-z0,m-z0,d[:,3].std(ddof=1),meanlog(d[:,3]+np.log(r))-z0,np.average(p,weights=np.exp(d[:,3]-m))])
print(np.round(rows,3));np.savetxt('evidence.csv',rows,delimiter=',',header='band,RV_lnBF,joint_lnBF,sd_logZ,uniform_K_lnBF,prob_K_gt_3',comments='')
fig,axs=plt.subplots(1,2,figsize=(10.8,4.5),layout='constrained')
for ax,(file,title) in zip(axs,[('recovery.csv','A    Signal detected'),('recovery.csv','B    Period recovered within 25%')]):
 d=np.loadtxt(file,delimiter=',',skiprows=1)
 for mass,color in zip([1,.5,.3],['#105d77','#de713a','#8d68a7']):
  a=d[(d[:,0]==1)&(d[:,2]==mass)]
  ax.plot(a[:,1],a[:,3 if title.startswith('A') else 4]*100,'o-',color=color,lw=2,label=f'{mass} $M_J$')
 ax.set(ylim=(-3,105),xticks=a[:,1],xlabel='Injected period (years)',ylabel='Fraction of trials (%)')
 ax.set_title(title,loc='left',weight='bold');ax.grid(alpha=.18);ax.spines[['top','right']].set_visible(False)
axs[0].legend(frameon=False,loc='lower left')
fig.suptitle('GJ 710    /    Circular orbits injected into observed data   •   1,000 trials per point',fontsize=13)
fig.savefig('GJ710_recovery.png',dpi=165)
