import pandas as pd,numpy as np,glob
import matplotlib.pyplot as plt
a=[]
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for name in ['gaia','single','joint','joint10','joint100','joint60','jointcheck','jointsingle']:
 b=np.load(name+'.npy')
 for j,label in enumerate(['P_yr','e','i_deg','a_mas','M_cond_solar','plx_mas','jitter_mas']+([] if 'single' in name else ['P_in_days','e_in'])):
  a.append([name,label,*np.percentile(b[:,j],[16,50,84])])
 if name in ['joint10','joint','joint100']:
  for x,j,limits,label in zip(ax,[0,4],[(4,100),(.03,5)],['Outer period (yr)','Conditional mass (solar units)']):
   x.hist(np.log10(b[:,j]),bins=np.linspace(*np.log10(limits),36),weights=np.ones(len(b))/len(b),histtype='step',lw=2,label={'joint10':'10 mas','joint':'30 mas','joint100':'100 mas'}[name])
   ticks=[5,10,20,40,80] if j==0 else [.05,.1,.2,.5,1,2,5]
   x.set_xticks(np.log10(ticks),ticks);x.set_xlabel(label);x.set_ylabel('Posterior fraction per log bin');x.set_ylim(bottom=0)
ax[0].legend(title='Coefficient prior SD');fig.savefig('sensitivity.png',dpi=150)
pd.DataFrame(a,columns=['run','param','p16','p50','p84']).to_csv('summary.csv',index=False)
