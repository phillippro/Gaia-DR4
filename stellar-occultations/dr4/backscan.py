"""Route B. Search commanded scan directions for Gaia-centred JPL ephemerides.
No detection of this specific asteroid is required. Refine any candidate
with exact Horizons and stellar times before contact testing.
"""
from pathlib import Path
import glob
import pyarrow.parquet as pq
import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
from io import StringIO

def xyz(ra,dec):
    a,d = np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],axis=-1)
def sky(v):
    return np.degrees(np.arctan2(v[:,1],v[:,0]))%360,np.degrees(np.arctan2(v[:,2],np.hypot(v[:,0],v[:,1])))
def body(f):
    txt=Path(f).read_text().split('$$SOE')[1].split('$$EOE')[0]
    jd,ra,dec,dist,mag = np.genfromtxt(StringIO(txt),usecols=(0,3,4,5,7),delimiter=',',unpack=True)
    t=Time(jd,scale='tt',format='jd').tcb.jd-2455197.5
    return CubicSpline(t,xyz(ra,dec)),CubicSpline(t,dist),CubicSpline(t,mag)

def search(trackdir='tracks'):
    # Only use any available SSO for spacecraft XYZ and for validating the
    # predicted time on overlapping objects, never for the body direction.
    s=pd.concat([pd.read_parquet(f,columns=['number_mp','epoch','x_gaia','y_gaia','z_gaia','fov','ra','dec']) for f in sorted(Path(trackdir).glob('tracks_00_001.parquet'))]).sort_values('epoch')
    sol={int(p[1:-4]):body(p) for p in glob.glob('b[0-9]*.txt') if p[1:-4].isdigit()}
    frames=[]
    for fn in sorted(glob.glob('scan??.parquet')):
        for bat in pq.ParquetFile(fn).iter_batches(batch_size=180000,use_threads=False):
            a=bat.to_pandas(); t=a.jd_time.to_numpy()
            for k in (1,2):
                # 100 s coarse step, 1.6 degree cone exceeds half-step AL
                # displacement plus AC width. Refine to full cadence.
                p=xyz(a[f'ra_fov{k}'].to_numpy(),a[f'dec_fov{k}'].to_numpy())
                step=np.arange(0,len(t),10)
                for n,(pos,rng,mag) in sol.items():
                    approx=pos(t[step])
                    idx=step[np.sum((p[step]-approx)**2,axis=1)<np.deg2rad(1.6)**2]
                    i=np.unique((idx[:,None]+np.arange(-10,11)).clip(1,len(t)-2))
                    if not i.size:continue
                    dif=pos(t[i])-p[i]; v=(p[i+1]-p[i-1])/((t[i+1]-t[i-1])*86400)[:,None]
                    dt=np.sum(dif*v,axis=1)/np.sum(v*v,axis=1)
                    ac=np.linalg.norm(dif-v*dt[:,None],axis=1)*180/np.pi
                    ok=(np.abs(dt)<5.1)&(ac<0.36)&(np.linalg.norm(dif,axis=1)<0.01)
                    j=i[ok]; tc=t[j]+dt[ok]/86400
                    if not j.size:continue
                    ra,dec=sky(pos(tc))
                    r1,d1=sky(pos(tc-5/86400));r2,d2=sky(pos(tc+5/86400))
                    vx=((r2-r1+180)%360-180)*3.6e5*np.cos(np.radians(dec)); vy=(d2-d1)*3.6e5
                    frames.append(pd.DataFrame(dict(number_mp=n,epoch=tc,ra=ra,dec=dec,vx=vx,vy=vy,range_au=rng(tc),v_mag=mag(tc),ac_deg=ac[ok],fov=k-1)))
        print(fn,sum(map(len,frames)),flush=True)
    b=pd.concat(frames).sort_values(['number_mp','epoch']).reset_index(drop=True)
    b=b.loc[~((b.number_mp.diff()==0)&(b.epoch.diff()*86400<60))].reset_index(drop=True)
    for c in ['x_gaia','y_gaia','z_gaia']:
        b[c]=np.interp(b.epoch,s.epoch,s[c])
    b['dr4_dt_s']=np.nan
    for n,g in b.groupby('number_mp'):
        ss=s[s.number_mp==n]
        if ss.empty:continue
        d,i=cKDTree(ss.epoch.to_numpy()[:,None]).query(g.epoch.to_numpy()[:,None])
        dt=(ss.epoch.to_numpy()[i]-g.epoch.to_numpy())*86400
        b.loc[g.index,'dr4_dt_s']=np.where(d<60/86400,dt,np.nan)
    print('Time check',b.dr4_dt_s.describe(),flush=True)
    b.to_csv("backscan.csv",index=False)
if __name__=='__main__':search()
