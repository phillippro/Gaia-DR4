import matplotlib.pyplot as plt,numpy as np
from scipy.stats import binomtest
A=np.loadtxt('all_direct.csv',delimiter=',',skiprows=1);B=np.loadtxt('stress.csv',delimiter=',',skiprows=1)
navy='#14354c';teal='#00776a';rust='#b64a2c'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9badbd','text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy})
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.65),layout='constrained')
rng=np.random.default_rng(4)
for j,m in enumerate(np.unique(A[:,8])):
 g=A[A[:,8]==m,9];p,q,r=np.percentile(g,[5,50,95]);print(m,len(g),p,q,r)
 a.scatter(j+rng.uniform(-.16,.16,len(g)),g,s=6,alpha=.24,color=navy)
 a.plot([j,j],[p,r],lw=2,color=teal);a.scatter(j,q,color=teal,s=38)
a.axhline(1,color=rust,ls='--',lw=1)
a.set(xticks=np.arange(7),xticklabels=['963 d*','3.3','5','5.88','7','10','13'],ylabel='Recovered / injected motion',xlabel='Injected mass (Jupiter masses)')
a.set_title('Direct image injections  |  median and 5–95%',fontsize=11,weight='bold')
for k,col,lab in [(0,navy,'Independent noise'),(1,teal,'Grouped residuals')]:
 xx=[];yy=[];lo=[];hi=[]
 for m in np.unique(B[:,9]):
  s=B[(B[:,0]==k)&(B[:,9]==m),10];n=sum(s<=.05);p=n/len(s);l,h=binomtest(n,len(s)).proportion_ci(method='wilson')
  xx.append(m+(.05 if k else -.05));yy.append(p*100);lo.append((p-l)*100);hi.append((h-p)*100)
 b.errorbar(xx,yy,yerr=[lo,hi],color=col,fmt='o-',capsize=3,label=lab)
b.axhline(5,color=rust,ls='--',lw=1);b.set(xticks=[5.88,7,8,9,10],xticklabels=['5.88','7','8','9','10'],ylabel='Trials with upper bound ≤ 5.88 MJ (%)',xlabel='Injected mass (Jupiter masses)',ylim=(0,22))
b.legend(frameon=False);b.set_title('RV-conditioned simulations  |  400 per mass',fontsize=11,weight='bold')
fig.suptitle('HD 41004 Ab    /    Signal transmission and mass-limit tests',weight='bold',fontsize=15)
fig.supxlabel('* Fixed-period amplitude tests. Right panel uses the measured image response and 95% Wilson intervals.',fontsize=9,color=navy)
fig.savefig('HD41004_recovery.png',dpi=190)
