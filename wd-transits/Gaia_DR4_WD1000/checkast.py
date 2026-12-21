import numpy as np,pandas as pd
from astropy.time import Time
from ccdcheck import arr
a=pd.read_csv('ast1850')
d=pd.read_csv('scores.csv.gz');d=d[d.source_id==6761581964903088256].merge(a,on='transit_id')
d['pa']=d.scan_pos_angle.map(lambda x:np.nanmedian(arr(x)))
r=d[d.hit].iloc[0];print(r[['g_obs_time','pa','multipeak','blended','used_by_agis_al','centroid_pos_al','centroid_pos_error_al']].to_string())
d['dif']=abs((d.pa-r.pa+90)%180-90)
print(d.nsmallest(7,'dif')[['g_obs_time','pa','depth','multipeak','blended']])
print(Time(r.g_obs_time+2455197.5,format='jd',scale='tcb').tdb.jd)
e=pd.read_csv('env1850');e['sep']=np.hypot((e.ra-e.ra[0])*np.cos(np.deg2rad(e.dec[0])),e.dec-e.dec[0])*3600;print(e[['sep','phot_g_mean_mag']])
