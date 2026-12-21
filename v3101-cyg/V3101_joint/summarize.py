import pandas as pd,numpy as np,matplotlib.pyplot as plt
from pathlib import Path
names='integrated full replica trim tight loose earlyIR noDonor power uncorrected noGaiaPhot sep nov fix47 fix60'.split()
out=[]
for m in names:
 d=pd.read_csv(m+'.csv');d['cooling']=d.Tsep-d.Tnov
 for k in ['mass','radius','logg','Tq','Tsep','Tnov','cooling','Rscale']:
  if (m=='nov' and k in ['Tsep','cooling']) or (m=='sep' and k in ['Tnov','cooling']):continue
  out.append([m,k,*d[k].quantile([.025,.16,.5,.84,.975])])
s=pd.DataFrame(out,columns=['run','parameter','q025','q16','q50','q84','q975']);s.to_csv('summary.csv',index=False)
print(s.iloc[:8].to_string(index=False))
a=pd.read_csv('gaia_phot.csv');u=pd.read_csv('fullUV.csv');p=pd.read_csv('integrated.csv')
plt.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.titlelocation':'left','axes.titleweight':'bold'})
fig,ax=plt.subplots(2,2,figsize=(12,7.8));fig.subplots_adjust(top=.85,wspace=.23,hspace=.41,left=.075,right=.97,bottom=.09)
fig.text(.075,.94,'V3101 Cyg  /  White dwarf constraints',weight='bold',size=19,color='#152a44')
fig.text(.075,.895,'Gaia DR4   •   Pan-STARRS DR2   •   UKIDSS GPS   •   HST/COS 16069',color='#486078',size=12)
c='#006f75';b='#294b82';r='#be512d'
x=ax[0,0];x.set_title('Pre-outburst brightening');v=a.iloc[:92];x.scatter(2010+v.g_obs_time/365.25,v.g_mag,s=16,color=b);x.invert_yaxis();x.set_ylabel('Gaia G (mag)');x.set_xlabel('Year');x.text(.03,.93,'92 transits',transform=x.transAxes,va='top')
x=ax[0,1];x.set_title('Post-outburst spectra and joint MAP fit')
for col,fit,color,l in [('sep','fit1',b,'Sep 2020'),('nov','fit2',r,'Nov 2020')]:
 x.scatter(u.wave[u.use],u[col][u.use],s=12,color=color,label=l);x.plot(u.wave,u[fit],color=color,lw=1.4)
x.set_xlabel('Wavelength (Å)');x.set_ylabel('Flux ($10^{-14}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)');x.legend(frameon=False,fontsize=9,loc='upper left')
x=ax[1,0];x.set_title('Joint posterior with variable accretion light')
x.hexbin(p.mass,p.Tq,gridsize=43,mincnt=1,cmap='Blues');x.scatter(.47,6954,marker='*',s=135,color=r,label='Ramírez et al. (2026)');x.legend(frameon=False,fontsize=9,loc='lower right');x.set_xlabel('White dwarf mass ($M_\\odot$)');x.set_ylabel('Quiescent temperature (K)')
x=ax[1,1];x.set_title('Mass sensitivity to modelling choices')
for j,(m,label) in enumerate(zip(['integrated','trim','power','tight','earlyIR','uncorrected'],['Reference','Narrower UV range','Power-law continuum','1% radius prior','Early Gaia only','Raw parallax'])):
 t=s[(s.run==m)&(s.parameter=='mass')].iloc[0];x.plot([t.q16,t.q84],[j,j],lw=2,color=c);x.scatter(t.q50,j,color=c);x.text(.69,j,label,va='center',fontsize=9)
x.set_xlim(.2,1.04);x.set_xticks([.2,.3,.4,.5,.6,.7]);x.set_yticks([]);x.invert_yaxis();x.axvline(.47,color=r,ls='--',lw=1);x.set_xlabel('White dwarf mass ($M_\\odot$), median and central 68%')
fig.savefig('V3101_Cyg.png',dpi=170)
