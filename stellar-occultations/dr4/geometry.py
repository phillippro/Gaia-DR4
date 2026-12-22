"""Stellar propagation, finite-track distances, and displaced tracks."""
import numpy as np
import pandas as pd
from pathlib import Path
import glob
def pairs(a, files, mode='A'):
    p=pd.concat([pd.read_csv(fn) for fn in files],ignore_index=True)
    assert not p.duplicated(['idx','star']).any()
    s=p.rename(columns={'ra':'rs','dec':'ds','phot_g_mean_mag':'mag'}).join(a,on='idx')
    s['ref_epoch']=2017.5
    dt=(s.epoch-(2457936.875-2455197.5))/365.25
    r,d=np.deg2rad(s.rs),np.deg2rad(s.ds)
    X,Y,Z=s.x_gaia,s.y_gaia,s.z_gaia
    pe=X*np.sin(r)-Y*np.cos(r)
    pn=(X*np.cos(r)+Y*np.sin(r))*np.sin(d)-Z*np.cos(d)
    # Barycentre as approximate Sun position, only for coarse solar bending.
    dot=((X*np.cos(r)+Y*np.sin(r))*np.cos(d)+Z*np.sin(d))
    norm=np.sqrt(X*X+Y*Y+Z*Z)
    bend=4.072/(norm*(norm+dot)) if mode=='A' else 0.
    s['pm_ok']=s[['pmra','pmdec','parallax']].notna().all(axis=1)
    s['star_sigma_mas']=np.sqrt(s.ra_error**2+s.dec_error**2+dt**2*(s.pmra_error**2+s.pmdec_error**2)+s.parallax_error**2*(pe**2+pn**2))
    x=((s.ra-s.rs+180)%360-180)*3.6e6*np.cos(d)-s.pmra.fillna(0)*dt-pe*(s.parallax.fillna(0)-bend)
    y=(s.dec-s.ds)*3.6e6-s.pmdec.fillna(0)*dt-pn*(s.parallax.fillna(0)-bend)
    s['x']=x;s['y']=y
    s['speed']=np.hypot(s.vx,s.vy)
    s['tc']=-(x*s.vx+y*s.vy)/s.speed**2
    s['b']=(x*s.vy-y*s.vx)/s.speed
    s['t0']=s.epoch
    if mode=='A': s['f']=10**(-0.4*(s.g_mag-s.mag))
    else:s['tmin']=-35.;s['tmax']=11.
    s['t_edge']=s.tc.clip(s.tmin-2.21,s.tmax+2.21)
    s['near']=np.hypot(s.b,(s.tc-s.t_edge)*s.speed)
    return s.sort_values('near')

def load(root='tracks'):
    root=Path(root); out=[]
    for path in sorted(root.glob('tracks*.parquet')):
        fs=sorted(root.glob(path.stem.replace('tracks','pairs')+'_*.csv'))
        if fs:
            x=pairs(pd.read_parquet(path),fs)
            x['file']=path.stem;out.append(x)
    return pd.concat(out,ignore_index=True).sort_values('near')
if __name__=='__main__':
    s=load()
    s.head(250).to_csv('top.csv',index=False)
    print(len(s),s.transit_id.nunique(),s.pm_ok.sum(),s.near.lt(100).sum())
    print(s[['number_mp','star','epoch','g_mag','mag','b','near','tc','speed','pm_ok','ruwe','star_sigma_mas']].head(18).round(3).to_string(index=False))
