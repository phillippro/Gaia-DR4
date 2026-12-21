import csv,glob,os
import numpy as np,pandas as pd
from scipy.optimize import minimize_scalar
def arrays(r,k):return r[k].strip('()').split(',')
def transits(file):
 data=[]
 for r in csv.DictReader(open(file)):
  ok=np.array([i.strip()=='true' for i in arrays(r,'used_by_agis_al')])
  if not ok.any() or r['blended']=='true' or r['multipeak']=='true':continue
  def v(k):return np.array(arrays(r,k),float)[ok]
  t=v('obs_time_tcb');y=v('centroid_pos_al');s=v('centroid_pos_error_al');angle=np.deg2rad(v('scan_pos_angle'));w=1/s**2
  if not np.all(np.isfinite(t+y+s+angle+w)):continue
  avg=lambda val:np.average(val,weights=w)
  data.append([avg(t)/86400e9/365.25-7.5,avg(np.sin(angle)),avg(np.cos(angle)),float(r['parallax_factor_al']),avg(y),1/np.sqrt(sum(w))])
 return np.array(data).T
def fit(path):
 t,s,c,p,y,e=transits(path)
 X=np.stack([s,c,s*t,c*t,p],axis=1)
 def rem(j):
  v=e**2+j**2;wx=X/np.sqrt(v)[:,None];coef=np.linalg.lstsq(wx,y/np.sqrt(v),rcond=None)[0];err=y-X@coef
  return sum(err**2/v+np.log(v))+np.linalg.slogdet(wx.T@wx)[1],coef[-1],err
 j=minimize_scalar(lambda j:rem(j)[0],bounds=(0,1),method='bounded').x
 _,pi,err=rem(j)
 return [len(y),j,pi,np.sqrt(np.mean(err**2)),np.median(e)]
if __name__=='__main__':
 out=[]
 for p in glob.glob('epochs/*.csv'):
  try: out.append([os.path.basename(p)[:-4],*fit(p)])
  except Exception as e:print(p,e)
 d=pd.DataFrame(out,columns=['source_id','n','floor','pi_fit','rms','err']);d=d.merge(pd.read_csv('sample.csv',dtype={'source_id':str}),on='source_id');d.to_csv('cal.csv',index=False)
 print(d.describe().T)
 print('quantiles floor',d.floor.quantile([.16,.5,.84]),'zp',d.tentative_parallax_bias.median(),'pi-fit minus cat',np.median(d.pi_fit-d.parallax))
