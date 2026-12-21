import numpy as np,pandas as pd,matplotlib.pyplot as plt
z=np.load('raw10.npz');b=np.load('bayes10.npz')
fig,ax=plt.subplots(3,1,figsize=(8,7.6),layout='constrained')
for k,(lab,title) in enumerate([('M09','Mullally et al. (2009)   /   302 s'),('D13','Dalessio (2013)   /   E2 and D')]):
 a=ax[k];a.set_title(title,loc='left',fontsize=11,fontweight='bold')
 for name,col in ([('M09','#1c6487')] if k==0 else [('D13','#1c6487'),('D','#c14e23')]):
  t,y,s=pd.read_csv(name+'.csv').values.T;x=t-2008
  def design(v):
   if not k:return np.array([np.ones_like(v),v,np.sin(2*np.pi*v/5.69),np.cos(2*np.pi*v/5.69)]).T
   return np.array([np.ones_like(v),v,v*v,np.sin(2*np.pi*v/4.15),np.cos(2*np.pi*v/4.15)]).T
  m=np.linalg.lstsq(design(x)/s[:,None],y/s,rcond=None)[0]
  if k:y-=design(x)[:,:3]@m[:3];m[:3]=0
  grid=np.linspace(x.min(),x.max(),500)
  a.errorbar(t,y,yerr=s,fmt='o',ms=3,color=col,label='E2' if name=='D13' else name)
  a.plot(2008+grid,design(grid)@m,color=col,lw=1.6)
 a.set_ylabel('Detrended O-C (s)' if k else 'O-C (s)');a.set_xlabel('Year');a.ticklabel_format(useOffset=False)
 if k:a.legend(ncol=2,fontsize=9)
a=ax[-1];a.set_title('Common light-time amplitude at 5.69 yr   /   four modes + Gaia',loc='left',fontsize=11,fontweight='bold')
for l,txt,col in [(sum(b.values()),'White noise','#1c6487'),(np.load('red1.5.npy'),'1.5 s correlated','#128973'),(np.load('red3.0.npy'),'3 s correlated','#794a99')]:
 y=(np.exp(l[-1])*z['bf'][-1]).mean(1);a.plot(z['a'],10*y/y.sum(),label=txt,color=col,lw=2)
a.axvline(4.814,color='#c14e23',ls='--',label='2009 candidate');a.set_xlim(0,6);a.set_xlabel('Light-time semiamplitude (s)');a.set_ylabel('Posterior density (1/s)');a.legend(fontsize=8)
for a in ax:a.grid(alpha=.15);a.spines[['right','top']].set_visible(False)
fig.savefig('GD66_joint.png',dpi=210)
