import model as mod
from model import *
import pandas as pd,glob
from scipy.special import logsumexp
from derive import stats
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
iers.conf.auto_download=False
def prepare():
 z=[s.split('\t') for s in open('vizier.cfa.harvard.edu.tsv') if s.startswith('2M16375183+2831560') and 'apogee.apo25m.dr17' in s]
 d=pd.DataFrame(z).iloc[:,[1,10,14,13]];d.columns=['visit','jd','rv','err']
 j=Time(d.jd.astype(float).values,format='jd',scale='utc',location=EarthLocation.from_geodetic(-105.82,32.78,2788))
 d['t']=(j.tdb+j.light_travel_time(SkyCoord(249.4664,28.53228,unit='deg'))).tcb.jd-2457936.875
 d.to_csv('apogee.csv',index=False)
def extra(q):
 d=pd.read_csv('apogee.csv');tmp=mod.T
 mod.T=np.r_[tmp[:n],d.t.values]
 res=d.rv.values-mod.model(q)[:,n:]
 mod.T=tmp
 vals=[]
 for j in np.exp(np.linspace(np.log(.03),np.log(2),65)):
  h=1/(d.err.values**2+j*j)
  r=res-(res@h)[:,None]/h.sum()
  vals.append(.5*(np.log(h).sum()-np.log(h.sum())-r**2@h))
 return logsumexp(vals,axis=0)-np.log(len(vals)),res.std(1)
if __name__=='__main__':
 if not __import__('os').path.exists('apogee.csv'):prepare()
 rows=[]
 for k in [0,12,41]:
  Q=[];W=[]
  for f in sorted(glob.glob(f'chain{k}_*.npz')):
   h=np.load(f);q=h['q'];logw,r=extra(q)
   delta=logsumexp(logw)-np.log(len(q));w=np.exp(logw-logsumexp(logw));ess=1/(w@w)
   print(k,f,round(ess),round(delta,3),np.median(r),round(h['logZ']+delta,3),flush=True)
   rows.append([k,f,len(q),float(h['logZ']),delta,float(h['logZ'])+delta,ess])
   Q.append(q);W.append(w*len(q))
  q=np.vstack(Q);w=np.concatenate(W);w=w/w.sum()
  rng=np.random.default_rng(1482+k)
  x=q[rng.choice(len(q),8192,replace=True,p=w)]
  np.savez('joint%d.npz'%k,q=x,raw=q,weights=w)
  df=pd.concat([stats(k,z) for z in np.array_split(x,8)])
  df['apo_rms']=extra(x)[1]
  df.quantile([.025,.16,.5,.84,.975]).T.to_csv('joint%d.csv'%k)
  if k:print('overlap',np.mean(df.radial_gap<0))
 pd.DataFrame(rows,columns=['model','file','N','logZ_offset','apo_increment','joint_offset','ESS']).to_csv('evidence.csv',index=False)
