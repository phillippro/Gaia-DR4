from summary import *
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
import pandas as pd
fig,ax=plt.subplots(1,2,figsize=(10,3.1),layout='constrained')
for n,col,label in [('old','#89939e','Original RVs'),('base','#006f79','With 13 more HIRES epochs')]:
 a=load(n);w=a[0]*((a[1]>2)&(a[1]<800))
 for p,x,edge,title in zip(ax,a[1:3],[np.linspace(0,800,64),np.linspace(0,180,62)],['Companion mass (Jupiter masses)','Inclination (degrees)']):
  h,_=np.histogram(x,bins=edge,weights=w,density=True)
  p.plot((edge[1:]+edge[:-1])/2,gaussian_filter1d(h,1.3),color=col,label=label,lw=2)
  p.set(xlabel=title,yticks=[],xlim=(0,edge[-1]),ylim=(0,None));p.spines[['left','top','right']].set_visible(False)
ax[0].axvspan(0,80,color='#fce3cc',alpha=.7);ax[0].legend(frameon=False,fontsize=9)
ax[1].axvline(90,ls=':',color='#a67a55');ax[1].set_xticks(np.arange(0,181,30))
fig.savefig('posterior.png',dpi=170)
from combine import *
pd.DataFrame(dict(BJD=tr*365.25+ref,rv_ms=rv,sigma_total_ms=rerr,inst=np.array(['HARPN','HDS','HIRES','SOPHIE'])[j],origin=['provided']*117+['Yang_Fig1']*13)).to_csv('rv_combined.csv',index=False)
pd.DataFrame(dict(BJD=new[:,0].round(3),rv_fig_ms=new[:,1].round(2),bar_ms=new[:,2].round(2),rv_aligned_ms=(new[:,1]-offset).round(2),sigma_used_ms=rerr[-13:].round(2))).to_csv('HIRES_13.csv',index=False)
