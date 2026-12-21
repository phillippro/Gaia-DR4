from ccdcheck import arr
import numpy as np,pandas as pd
from scipy.optimize import differential_evolution
def overlap(z,k):
 a=np.clip(z,abs(1-k)+1e-10,1+k-1e-10)
 u=np.arccos(np.clip((a*a+1-k*k)/(2*a),-1,1))
 v=np.arccos(np.clip((a*a+k*k-1)/(2*a*k),-1,1))
 return np.where(z>=1+k,0,np.where(z<=abs(1-k),min(k,1)**2,(u+k*k*v-a*np.sin(u))/np.pi))
def fit(r,star,curve):
 d=pd.read_csv('ccd'+r.source_id+'.csv',dtype={'transit_id':str})
 x=d[d.transit_id==r.transit_id].iloc[0]
 def array(field):
  return np.column_stack([d['sm_'+field].to_numpy(),np.stack(d['af_'+field].map(arr)),*[curve.set_index('transit_id').reindex(d.transit_id)[b+'_'+field] for b in ['bp','rp']]])
 t=array('obs_time');f=array('flux');e=array('flux_error')
 mask=(d.transit_id==r.transit_id).to_numpy()
 base=np.nanmedian(f[~mask],axis=0)
 scatter=1.4826*np.nanmedian(abs(f[~mask]-base),axis=0)
 yy=1-f[mask][0]/base
 err=np.maximum(e[mask][0],scatter)/base
 tt=(t[mask][0]-r.g_obs_time)*86400
 ok=np.isfinite(yy+tt+err)&(err>0)
 af=(np.arange(12)>0)&(np.arange(12)<10)
 out=pd.DataFrame(dict(source_id=r.source_id,transit_id=r.transit_id,channel=['SM']+['AF'+str(i) for i in range(1,10)]+['BP','RP'],seconds=tt,loss=yy,error=err))
 tt,yy,err,af=[a[ok] for a in (tt,yy,err,af)]
 mass=float(star.gaia_mass);logg=float(star.gaia_logg)
 if not np.isfinite(mass+logg) or mass<=0:mass=.60;logg=8.06
 R=np.sqrt(1.3271244e11*mass/(10**logg/1e5))
 offset=np.average(yy[af],weights=err[af]**-2)
 null=sum((yy/err)**2);step=sum(((yy-offset*af)/err)**2)
 tx=tt[:,None]+np.linspace(-1.8,1.8,5)
 def loss(par):
  rp,p,bf,c=par;k=rp*6371/R;speed=(2*np.pi*1.3271244e11*mass/(86400*p))**(1/3)
  z=np.hypot(bf*(1+k),speed*(tx-c)/R)
  return overlap(z,k).mean(axis=1)
 def obj(par):return np.sum(((yy-loss(par))/err)**2)
 ret=differential_evolution(obj,[(.05,2),(1/6,10),(0,1),(-300,300)],seed=9,maxiter=140,popsize=12,tol=1e-6)
 out.loc[ok,'model']=loss(ret.x)
 out.loc[ok,'step']=af*offset
 return [r.source_id,r.transit_id,R,len(yy),null,step,ret.fun,ret.fun-step,*ret.x],out
if __name__=='__main__':
 s=pd.read_csv('scores.csv.gz',dtype={'source_id':str,'transit_id':str})
 v=pd.read_csv('vetted.csv',dtype={'source_id':str,'transit_id':str})
 t=pd.read_csv('targets.csv',dtype={'source_id':str}).set_index('source_id')
 fits=[];plots=[]
 for _,r in v.dropna(subset=['af_n']).iterrows():
  row,plot=fit(r,t.loc[r.source_id],s[s.source_id==r.source_id]);fits.append(row);plots.append(plot)
 o=pd.DataFrame(fits,columns=['source_id','transit_id','radius_km','n','flat_chi','step_chi','transit_chi','delta','Rp_earth','period_d','b_fraction','mid_seconds'])
 o.to_csv('fits.csv',index=False);pd.concat(plots).to_csv('profiles.csv',index=False)
 print(o.round(2).to_string(index=False)[:2600])
