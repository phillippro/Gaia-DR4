import numpy as np,pandas as pd
from astropy.time import Time
s=pd.read_csv('scores.csv.gz',dtype={'source_id':str,'transit_id':str})
x=s[s.source_id=='4237555506083389568'].copy()
x['t']=Time(2455197.5+x.g_obs_time.to_numpy(),scale='tcb',format='jd').tdb.jd
u=x[x.hit].sort_values('t').t.to_numpy();dt=u[1]-u[0]
n=np.arange(np.ceil(dt/10),np.floor(dt*6)+1,dtype=int)
p=dt/n
y=x[~x.hit]
r=abs((y.t.to_numpy()[None,:]-u[0]+p[:,None]*.5)%p[:,None]-p[:,None]*.5)
out=pd.DataFrame({'cycles':n,'period_d':p,'closest_other_sec':r.min(axis=1)*86400})
print(u,dt,len(p),sum(out.closest_other_sec>60));out.to_csv('aliases.csv',index=False)
a=pd.read_csv('ast2004',dtype={'transit_id':str})
x=x.merge(a,on='transit_id')
x['angle']=x.scan_pos_angle.map(lambda v:np.nanmedian(np.fromstring(v[1:-1],sep=','))%180)
print(x.nlargest(6,'depth')[['g_obs_time','depth','angle','multipeak','blended']])
