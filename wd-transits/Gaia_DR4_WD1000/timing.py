import pandas as pd,numpy as np
from astropy.time import Time
w=pd.read_csv('control').dropna(subset=['g_flux','g_obs_time'])
t=Time(w.g_obs_time.to_numpy()+2455197.5,format='jd',scale='tcb').tdb.jd
P=1.407939211
w['dt_min']=((t-2459204.572725+P/2)%P-P/2)*1440
w['loss']=1-w.g_flux/w.g_flux.median()
print(len(w),w.iloc[np.argsort(abs(w.dt_min))[:4]][['g_obs_time','dt_min','loss']],w.loss.max())
