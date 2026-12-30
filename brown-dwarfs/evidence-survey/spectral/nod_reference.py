"""Wavelength determination for *individual* raw CRIRES+ nod beams.
Detector wavelength grids from the archive are starting coordinates only.
Fit a separate offset, slope and curvature in each order and beam from
SkyCalc with dry/wet absorption and a local line-spread width. Use no
stellar velocities. Beam B has a geometric displacement across the slit.
"""
from pathlib import Path
import hashlib,sys
import numpy as np
from nodes_api import *
from nods import nod_atm as atm
from scipy.ndimage import gaussian_filter1d,median_filter
from scipy.interpolate import CubicSpline
class Atmosphere:
    def __init__(self):
        self.a=np.load(D/'profiles'/'earth_inputs.npz')['grid']
        self.h=np.median(np.diff(atm.C*np.log(self.a[:,0])))
    def cut(self,x,margin):
        w=self.a[:,0]
        return self.a[(w>x[0]*(1.-margin/atm.C))&(w<x[-1]*(1.+margin/atm.C))]
# Rounded detector geometry measured on one pair, used to start an
# independent atmospheric optimization with +/-6.0 km/s capture range.
THROW=np.array([-7,-9,-10,-6,-7,-8,-4,-5,-6,-3,-4,-5,-2,-3,-3,-1,-2,-2,0,0,-1])
def clean(v,e):
    mask=(e<=0)|~np.isfinite(v+e)
    if sum(~mask)<600:return
    med=median_filter(np.where(mask,np.median(v[~mask]),v),7,mode='nearest')
    # Make the formal spatial errors consistent with the high-frequency
    # pixel fluctuations, allowing for unmodelled flats and detector noise.
    t=np.diff(v,n=2)/(np.maximum(e[1:-1],1.)*np.sqrt(6.))
    keep=~(mask[:-2]|mask[1:-1]|mask[2:])
    if keep.sum()<350:return
    a=max(1.,np.median(abs(t[keep]))*1.4826)
    q=atm.pixels(v,np.maximum(a*e,.01),mask.astype(int))
    if q:return q,a
def extract(ix,grid,sky):
    files=read(O/('metadata_%02d.csv'%ix))
    p=O/('raw_%02d.npz'%ix)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==files[0]['extraction_sha']
    z=np.load(p);raw=z['raw'].astype(float)
    assert z['ix']==ix and raw.shape[:3]==(2,21,3)
    assert len(files)==2
    ref={r['dp']:r for r in read(O/'frames.csv') if int(r['ix'])==ix}
    rows=[];out=np.zeros((2,21,8,2048),dtype=np.float32)
    wm=grid['ref']
    yref=np.cumsum(np.column_stack([grid['x0'][ix],grid['dx'][ix]]),axis=-1)*1.e-4
    berv=[]
    for j,f in enumerate(files):
        meta=ref[f['name']];assert int(f['beam'])==j and abs(float(f['mjd'])-float(meta['mjd']))<.000001
        berv.append(float(meta['berv']))
        for h in range(21):
            y,e,g=raw[j,h]
            q=clean(y,e)
            if not q:continue
            (v,err,mask,sn),a=q
            x=np.arange(len(y),dtype=float)
            init=CubicSpline(x,yref[h])(x-THROW[h]*j)
            w=wm[h]*np.exp(init/atm.C)
            res=atm.fit_tau(w,v,err,mask,sky,air=float(meta['airmass']),inflate=.068)
            if res is None:continue
            coeff,se,lam,tr,dv,rms=res
            amp=atm.C*np.log(lam/wm[h]);assert np.max(abs(amp.astype('f4')-amp))<.00013
            sec=clean(g,e)
            if sec:
                f1,e1,ok,s1=sec[0]
                f1=np.where(ok,f1,0.);e1=np.where(ok,e1,0.)
            else:f1=e1=np.zeros_like(x)
            sel=mask&(tr>.9)&(abs(dv)<.07)
            out[j,h]=np.stack([amp,v,err,mask,tr,dv,f1,e1])
            rows.append(dict(ix=ix,beam=j,h=h,shift=coeff[0],slope=coeff[1],curve=coeff[2],
                    dry=coeff[3],water=coeff[4],width=coeff[5],se=se[0],slope_se=se[1],curve_se=se[2],
                    rms=rms,berv=berv[-1],air=meta['airmass'],n=sum(sel),sn=sn,factor=a))
    assert rows
    save(O/('cal_%02d.csv'%ix),rows)
    np.savez_compressed(O/('pixel_%02d.npz'%ix),data=out,ix=ix,berv=berv,ref=wm)
    for j in (0,1):
        a=[r for r in rows if r['beam']==j];ok=[r for r in a if r['se']<.7 and r['n']>=200]
        print(ix,j,len(a),len(ok),[(k,round(float(np.median([r[k]for r in a])),3)) for k in ['shift','se','slope','curve','sn','rms','width','factor']],flush=True)
if __name__=='__main__':
    grid=np.load(O/'wave.npz');sky=Atmosphere()
    for i in map(int,sys.argv[1:]):extract(i,grid,sky)
