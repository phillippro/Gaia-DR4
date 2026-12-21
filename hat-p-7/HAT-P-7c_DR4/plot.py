from future import *
import matplotlib.pyplot as plt
setup(exact=True)
a=np.loadtxt('main.txt')
f,ax=plt.subplots(2,2,figsize=(11,7.3),layout='constrained')
for p in ax.flat:
 p.spines[['right','top']].set_visible(False);p.grid(alpha=.16)
for p,i,title,label in zip(ax[0],[1,5],['Mass profile','Inclination profile'],['Companion mass (Jupiter masses)','Inclination (degrees)']):
 b=a[a[:,0]==i];b=b[b[:,1].argsort()]
 p.plot(b[:,1],b[:,2]-a[0,2],'o-',color='#176078',ms=4)
 if i==1:p.set_xscale('log');p.set_xticks([13,30,50,100,200,490],['13','30','50','100','200','490'])
 p.set(ylim=(-.4,10),title=title,xlabel=label,ylabel=r'$\Delta\chi^2$')
 p.axhline(3.84,ls=':',color='gray')
x=np.linspace(2007,2029,1600)
out=[]
for k,(row,c) in enumerate(zip([a[a[:,1].__eq__(40)&(a[:,0]==1)][0],a[0],a[(a[:,1]==150)&(a[:,0]==1)][0]],['#009685','#254a84','#ce5b21'])):
 q=row[3:];v,al,y=orbit(q)
 wgt=np.hypot(sr,np.array([5,10,9,40])[j])
 beta=np.linalg.lstsq(R[:,:5]/wgt[:,None],(rv-v)/wgt,rcond=None)[0]
 if k==1:
  ax[1,0].errorbar(tr+2017.5,rv-R[:,:5]@beta-vel(q,2017.5),wgt,fmt='.',color='0.4',alpha=.65)
  pd.DataFrame(dict(bjd=tr*365.25+ref,inst=j,rv=rv,error=wgt,residual=ra(v)*wgt)).to_csv('rv_res.csv',index=False)
  pd.DataFrame(dict(bjd=t,oc_s=dt,err_s=s,residual_s=ta(y)*s)).to_csv('timing_res.csv',index=False)
  pd.DataFrame(dict(year=tg+2017.5,visit=idg,al_mas=g,err_mas=sg,residual_mas=ga(al)*sg)).to_csv('gaia_res.csv',index=False)
 z=vel(q,x)-vel(q,2017.5)
 for p in ax[1]:p.plot(x,z,color=c,label=f'{np.exp(q[1]):.1f} MJ',lw=1.7)
 out.append([np.exp(q[1]),np.exp(q[0]),q[2],np.degrees(np.arccos(q[5])),row[2]-a[0,2],vel(q,2028.5)-vel(q,2027.5)])
pd.DataFrame(out,columns=['mass_MJ','period_yr','e','i_deg','delta_chi2','delta_RV_2028.5_minus_2027.5_ms']).to_csv('examples.csv',index=False)
for p in ax[1]:p.set(xlabel='Julian year',ylabel='Outer RV relative to 2017.5 (m/s)')
ax[1,0].set(title='Observed span • offsets from best fit',xlim=(2007,2018),ylim=(-390,60))
ax[1,1].set(title='Extrapolation • three possible orbits',xlim=(2023,2029));ax[1,1].legend(frameon=False)
f.suptitle('HAT-P-7 c   |   Gaia DR4 + radial velocities + transit times',fontsize=16)
f.savefig('HAT-P-7c.png',dpi=155)
