import os,sys
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,pandas as pd
from pathlib import Path
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d,median_filter
from scipy.interpolate import CubicSpline
from scipy.signal import find_peaks
from scipy.optimize import least_squares
ROOT=Path(__file__).resolve().parents[1]
ded=ROOT.parents[3]/'field-test'
follow=ded.parent/'nbody/follow'
tpl=pd.concat([pd.read_csv(follow/'tpl.csv'),pd.read_csv(follow/'red.csv',comment='#').head(3)],ignore_index=True)
def spectrum_path(name):
    local = ROOT / 'raw' / name
    if local.is_file():
        return local
    if (follow / name).is_file():
        return follow / name
    raise FileNotFoundError(f'{name} is missing. Run python3 src/get_spectra.py from deep/.')
C=299792.458
grid=C*np.log(10)*(4.179+np.arange(8575)*6e-6)
dv=grid[1]-grid[0]
def hp(f):
    f=np.nan_to_num(f).astype(float)
    return f/np.maximum(1,gaussian_filter1d(median_filter(f,21),33))-1
def template(n,width=0):
    s=hp(fits.getdata(spectrum_path(tpl.file[n]),1)[0])
    s=np.clip(s,-.62,.4)
    if width:s=gaussian_filter1d(s,width/dv)
    return CubicSpline(grid,s)
def spectra(name):
    v=pd.read_csv(ROOT/'../raw/apogee.csv',comment='#')
    v=v[v.apogee_id==name].sort_values('mjd')
    star=name.startswith("2M0413")
    assert len(v)==(10 if star else 4)
    out=[]
    for a in v.itertuples():
        with fits.open(spectrum_path(a.file)) as hd:
            r=hd[11].data[0]
            assert r[0]==a.apogee_id and r[6]==a.mjd and r[3]==a.fiberid and int(r[5])==a.plate
            assert abs(a.vrel+a.bc-a.vhelio)<.01
            y=np.zeros_like(grid); keep=np.zeros(len(grid),bool)
            for j in range(3):
                f,err,b,w,sky,_,tr=[k.data[j,::-1].astype(float) for k in hd[1:8]]
                x=C*np.log(w)+a.bc
                ok=(b==0)&(tr>.93)&(err>0)&(err<.035*f)&(abs(sky)<.045*f)&(f>0)
                sel=(grid>x.min()+180)&(grid<x.max()-180)
                y[sel]=CubicSpline(x,hp(f))(grid[sel])
                keep[sel]=np.interp(grid[sel],x,ok.astype(float))>.999
            w=np.exp(grid/C)
            keep&=(abs(y)<.46)&(((w>15170)&(w<15775))|((w>15900)&(w<16395))|((w>16510)&(w<16905)))
            out.append((y,keep))
    return v,np.array([o[0] for o in out]),np.array([o[1] for o in out])
if __name__=='__main__':
    v,y,mask=spectra('2M04132722+2816247')
    x=np.arange(-150,171,1.)
    T=template(0)(grid[None,:]-x[:,None])
    cc=[]
    for a,z,m in zip(v.itertuples(),y,mask):
        W=T[:,m]-T[:,m].mean(axis=1,keepdims=True)
        c=(W@(z[m]-z[m].mean()))/np.linalg.norm(W,axis=1)/np.linalg.norm(z[m]-z[m].mean())
        pk=find_peaks(c,prominence=.007,distance=10)[0]
        print(a.mjd,m.sum(),round(a.vhelio,1),[(x[j],round(c[j],3)) for j in pk[np.argsort(-c[pk])[:4]]])
        cc.append(c)
    np.savez('results/v1096.npz',x=x,cc=cc,y=y,mask=mask,t=v.jd.to_numpy(),mjd=v.mjd.to_numpy())
