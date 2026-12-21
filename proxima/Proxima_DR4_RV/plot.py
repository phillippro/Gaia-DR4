from summarize import *
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
fig,axs=plt.subplots(1,3,figsize=(12,3.85))
sets=['newcorr*.npz','corr19.npz','newslow31.npz']
for pat,color,label in zip(sets,['#006860','#ca6524','#61529a'],['722 RVs + Gaia','279 RVs + Gaia (early sample)','722 RVs + Gaia with 100 d covariance']):
 ds=[load(f) for f in sorted(glob.glob(pat))]
 x=np.hstack([d[0] for d in ds]);w=np.hstack([d[1] for d in ds])/len(ds)
 print(pat, [np.round(quant(v,w),2).tolist() for v in x])
 print('m sini',quant(x[1]*np.sin(np.radians(x[2])),w))
 for ax,i,lim,title in zip(axs,[0,1,2],[(1200,3000),(0,10),(0,130)],['Period (days)','Mass (Earth masses)','Inclination (degrees)']):
  y,b=np.histogram(x[i],bins=65,range=lim,weights=w)
  ax.plot((b[:-1]+b[1:])/2,gaussian_filter1d(y,1.3)/np.diff(b),color=color,label=label,lw=2)
  ax.set(xlim=lim,xlabel=title,yticks=[]);ax.spines[['top','right','left']].set_visible(False)
for v in [35,70]:
 axs[2].axvline(v,ls=':',color='#555555');axs[2].text(v+1,.96,str(v)+'°',transform=axs[2].get_xaxis_transform())
fig.suptitle('Proxima c  |  Marginal posteriors conditional on one outer companion',fontweight='bold',y=.97)
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',frameon=False,ncol=3)
fig.subplots_adjust(top=.81,bottom=.24,left=.03,right=.97)
fig.savefig('Proxima.png',dpi=175)
