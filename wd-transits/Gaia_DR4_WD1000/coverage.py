import numpy as np,pandas as pd
from astropy.time import Time
def fractions(t,p,width):
 # Circular interval sweep for phase drawn uniformly in one period.
 a=t%p;b=(a+width)%p
 v=np.r_[a,b,0.,p];w=np.r_[np.ones(len(t)), -np.ones(len(t)),0.,0.]
 j=v.argsort();length=np.diff(v[j]);k=np.cumsum(w[j])[:-1]+sum(b<a)
 return [length[k>=i].sum()/p for i in [1,2,3]]
def run(s):
 s['tdb']=Time(2455197.5+s.g_obs_time.to_numpy(),scale='tcb',format='jd').tdb.jd
 rows=[]
 for P in [.25,.5,1,2,4,8]:
  q=(8348.4+6371)/2469317.1775756064/P**(2/3);width=P*np.arcsin(q)/np.pi
  f=np.array([fractions(x.tdb.to_numpy(),P,width) for _,x in s.groupby('source_id')])
  rows.append([P,1440*width,*np.mean(f,axis=0),q*f[:,0].sum()])
 d=pd.DataFrame(rows,columns=['P_days','duration_min','p1','p2','p3','expected_if_all_central_duration'])
 d.to_csv('window.csv',index=False);print(d.to_string(index=False))
if __name__=='__main__':run(pd.read_csv('scores.csv.gz'))
