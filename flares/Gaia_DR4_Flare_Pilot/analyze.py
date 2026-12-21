from astropy.table import Table
from dl import rows
import numpy as np,pandas as pd,os,glob,warnings
warnings.filterwarnings('ignore')
data={r['source_id']:r for r in rows('stars')+rows('extra')}
def read(tag,k):
 for f in [tag+k+'.zip',tag+'f'+k+'.zip']:
  if os.path.isfile(f) and os.stat(f).st_size>5000:
   return Table.read(f,format=('fits' if open(f,'rb').read(6)==b'SIMPLE' else 'votable'))
def arr(v):return np.ma.filled(np.ma.array(v,dtype=float),np.nan)
def vec(s):return np.fromstring(s.strip('()'),sep=',')
def mad(y):return np.median(abs(y-np.median(y)))*1.4826
def fit(X,y,idx):
 a=X[idx];b=y[idx];w=np.ones(len(b))
 for _ in range(7):
  c=np.linalg.lstsq(a*w[:,None],b*w,rcond=None)[0]
  r=b-a@c; w=np.sqrt(np.minimum(1.,1.5*max(.001,mad(r))/np.maximum(abs(r),1e-10)))
 return c
def resid(X,y,quiet):
 out=y-X@fit(X,y,quiet)
 for j in np.where(quiet)[0]:
  ii=quiet.copy();ii[j]=False
  out[j]=y[j]-X[j]@fit(X,y,ii)
 return out
out=[];ccd=[];seen=set()
def process(s,a,p,c):
 meta=data[s];times=vec(meta['flares_time']);amps=vec(meta['relative_flux_g'])
 pt={int(i['transit_id']):i for i in p};ct={int(i['transit_id']):i for i in c}
 tab=[]
 for row in a:
  tid=int(row['transit_id'])
  if tid not in pt or tid not in ct:continue
  pp=pt[tid];cc=ct[tid];t=float(pp['g_obs_time'])
  dt=(arr(row['obs_time_tcb'])[1:]+float(row['obs_time_bary_corr']))/8.64e13
  td=(dt-arr(cc['af_obs_time']))*86400
  w,er,psi,used,gates=[arr(row[k])[1:] for k in ['centroid_pos_al','centroid_pos_error_al','scan_pos_angle','used_by_agis_al','gates']]
  flux=arr(cc['af_flux']);ok=np.isfinite(w+er+psi+td+flux)&(abs(td)<.2)&(er>0)&(flux>0)&(abs(w)<1e5)
  j=np.argmin(abs(times-t));ds=abs(times[j]-t)*86400;flare=ds<10
  if not np.isfinite(t) or ok.sum()<5:
   if flare:print('skip',s,t,ok.sum(),td)
   continue
  z=dict(source_id=s,tid=str(tid),t=t,flare=flare,A=amps[j] if flare else 0,dt_s=ds,theta=np.median(psi[ok]),P=float(row['parallax_factor_al']),w=np.median(w[ok]),n=ok.sum(),used=int(np.sum(used[ok]==1)),gate=np.median(gates[ok]),blend=int(row['blended']),multi=int(row['multipeak']),flux=float(pp['g_flux']),fscatter=mad(flux[ok])/np.median(flux[ok]),ws=mad(w[ok]),dtmax=max(abs(td[ok])))
  if not np.isfinite(z['P']+z['flux']):continue
  tab.append(z)
  for l in np.where(ok)[0]:ccd.append([s,str(tid),l+1,dt[l],td[l],flux[l],w[l],er[l],psi[l],used[l],gates[l]])
 d=pd.DataFrame(tab)
 if len(d)<25:return
 q=(d.dt_s.values>86400);y=d.w.values;u=np.deg2rad(d.theta.values);T=(d.t.values-2700)/365.25
 X=np.c_[np.sin(u),np.cos(u)];X5=np.c_[X,T[:,None]*X,d.P.values];X7=np.c_[X5,T[:,None]**2*X]
 for name,xx in [('5',X5),('7',X7)]:
  r=resid(xx,y,q);d['r'+name]=r;d['Z'+name]=(r-np.median(r[q]))/mad(r[q]);d['p'+name]=[(1+sum(abs(r[q])>=abs(rr)))/(1+q.sum()) for rr in r]
 d['quiet']=q;d['ratio']=d.flux/np.median(d.flux[q]);d['G']=meta['phot_g_mean_mag']
 out.append(d);seen.add(s)
 print(s,len(d),len(times),sum(d.flare),np.round(mad(d.r5.values[q]),3),np.round(d.loc[d.flare,'Z5'].values,2),flush=True)
for tag in ['p','e']:
 a,p,c=[read("p" if tag.startswith("a") and k!="ASTROMETRY" else tag,k) for k in ['ASTROMETRY','PHOTOMETRY','PHOTOMETRY_CCD']]
 if any(x is None for x in [a,p,c]):continue
 for n in np.unique(a['source_id']):
  if str(n) not in seen:process(str(n),*[x[x['source_id']==n] for x in [a,p,c]])
d=pd.concat(out);d.to_csv('transits.csv',index=False);d[d.flare].to_csv('events.csv',index=False)
pd.DataFrame(ccd,columns='source_id tid AF t dt_s flux w err theta used gate'.split()).to_csv('ccd.csv',index=False)
