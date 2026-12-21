import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from matplotlib.path import Path
a=pd.read_csv('nearby.csv',dtype={'source_id':str})
f=pd.read_csv('frames.csv')
def xyz(x,y):
 x,y=np.deg2rad([x,y]);return np.stack([np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)],axis=-1)
tree=cKDTree(xyz(f.s_ra,f.s_dec))
rows=[]
for s in a.itertuples():
 for i in tree.query_ball_point(xyz(s.ra,s.dec),np.deg2rad(.85)):
  r=f.iloc[i];dt=(r.t_min-51544.5)/365.25-17.5
  x=s.ra+s.pmra*dt/3.6e6/np.cos(np.deg2rad(s.dec));y=s.dec+s.pmdec*dt/3.6e6
  z=xyz(x,y);e=xyz(x+90,0);n=np.cross(z,e)
  v=xyz(*np.fromstring(r.s_region.split(' ',1)[1],sep=' ').reshape(-1,2).T)
  if Path((v@np.array([e,n]).T)/(v@z)[:,None]).contains_point([0,0]):
   rows.append([s.source_id,r.obs_id,r.file_name,r.t_min,r.t_exptime,x,y])
m=pd.DataFrame(rows,columns=['source_id','obs_id','file_name','mjd','seconds','ra_pred','dec_pred'])
m.to_csv('matches.csv',index=False)
b=a.merge(m.groupby('source_id').agg(n=('mjd','size'),short=('seconds',lambda v:sum(v<150)),span_d=('mjd',np.ptp),first_mjd=('mjd','min')).reset_index())
b['acc_masyr2']=np.hypot(b.acceleration_ra,b.acceleration_dec)
b=b.sort_values(['short','phot_g_mean_mag'],ascending=False)
b.to_csv('targets.csv',index=False)
print(len(b),len(m),m.seconds.value_counts(),b.span_d.describe(),sum(b.short>0))
print(b[['source_id','phot_g_mean_mag','bp_rp','gof','short','n','acc_masyr2']].head(12));print(m.head(1).to_string())
