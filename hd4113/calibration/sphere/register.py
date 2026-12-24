"""Register dual-band stellar images with respect to occulted stellar photocentre."""
import argparse
import json
from datetime import datetime
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter
from archive import OUT,NIGHTS
from detector import groups,detector,reduce,center_guess,spots,daophot,WAVE
from extract import X0,Y0,paths

# North angle shifts from public HC-DC epochs and contemporaneous H23 calibration
# headers. Approximate differential scales from Maire et al., 2016, table 2.
NORTH={2015:-1.75,2016:-1.791,2017:-1.771,2018:-1.774,2019:-1.806}
NORTH_ERR={2015:.25,2016:.052,2017:.069,2018:.063,2019:.051}
SCALE={'H23':(12.255,12.250),'K12':(12.267,12.263),'J23':(12.266,12.261),'Y23':(12.283,12.283)}
PUPIL=135.99
STRETCH=1.006
HALF=80
DIR=OUT/'outputs'

def dms(value):
    x=abs(value)
    return np.sign(value)*(int(x//10000)+int((x%10000)//100)/60+(x%100)/3600)

def frames(h,n):
    if h['ESO INS4 DROT2 MODE']!='ELEV' or h['ESO INS4 COMB ROT']!='PUPIL':raise ValueError('not pupil tracking')
    lat=np.deg2rad(h['ESO TEL GEOLAT'])
    dec=np.deg2rad(dms(h['ESO INS4 DROT2 DEC']))
    hours0=h['LST']/3600-dms(h['ESO INS4 DROT2 RA'])
    def stamp_time(k): return datetime.strptime(h[k],"%Y-%m-%dT%H:%M:%S.%f")
    dt=(stamp_time("ESO DET FRAM UTC")-stamp_time("DATE-OBS")).total_seconds()
    if dt <= 0 or dt/n<h['EXPTIME']*.95 or dt/n>h['EXPTIME']*1.15+4:raise ValueError((dt,n,h['EXPTIME']))
    frac=(np.arange(n)+.5)/n
    t=np.r_[0.,frac,1.]*dt
    H=np.deg2rad(15*(hours0+1.00273790935*t/3600))
    pa=np.unwrap(np.arctan2(np.sin(H),np.tan(lat)*np.cos(dec)-np.sin(dec)*np.cos(H)))*180/np.pi
    start,end=h['ESO TEL PARANG START'],h['ESO TEL PARANG END']
    check=(np.array([start,end])-pa[[0,-1]]+180)%360-180
    if np.max(np.abs(check))>.3:raise ValueError(('check time or coordinates',check))
    # Keep the curvature across the DITs and pin to header start and end readings.
    q=pa[1:-1]+(1-frac)*check[0]+frac*check[1]
    # Equation 1 of Maire et al. (2021) for pupil tracking. The clock
    # synchronization repair was installed 2016-07-13.
    if h['DATE-OBS'][:10]<'2016-07-13':
        q+=(h['ESO TEL ALT']-2*h['ESO INS4 DROT2 BEGIN']+90)%180-90
    return h['MJD-OBS']+frac*dt/86400,q,check

def stellar_position(a,w,h,fast=False):
    init=center_guess(a)
    angle=h['ESO OCS WAFFLE ORIENT']
    c,dc,p=spots(a,init,angle,w,search=9)
    # One geometrical refinement around the four opposite satellite spots.
    c,dc,p=spots(a,c,angle,w,search=3)
    if np.linalg.norm(dc)>1.2 or np.min(p[:,2]/p[:,4])<3:
        print('inspect',h['DATE-OBS'],'centre, pair diff',c,dc,'spot metrics',p,flush=True)
    return c,dc,p

def gauss_shift(z,c,p,w):
    # Sub-pixel pointing changes in continuous-waffle data measured by a local
    # linearized PSF fit, a plane and amplitude re-fitted independently per spot.
    # Basis at the exposure median. Absolute zero point comes from that median.
    r=max(4,round(3*w))
    y,x=np.mgrid[-r:r+1,-r:r+1]
    xy=[]
    for cx,cy,amp,sig,_ in p:
        u,v=int(round(cx)),int(round(cy))
        xx=x.ravel()+u-cx;yy=y.ravel()+v-cy
        g=np.exp(-.5*(xx**2+yy**2)/sig**2)
        M=np.array([np.ones_like(g),xx,yy,g,g*xx/sig**2,g*yy/sig**2])
        param=np.linalg.pinv(M.T)@z[:,v+y,u+x].reshape(len(z),-1).T
        xy.append((param[4:]/np.maximum(param[3],.25*amp)).T)
    delta=np.array(xy)
    delta-=np.median(delta,axis=1,keepdims=True)
    return c+np.median(delta,axis=0),delta

def stamp(im,center,half,stretch=STRETCH):
    y,x=np.mgrid[-half:half+1,-half:half+1]
    return map_coordinates(im,[center[1]+y/stretch,center[0]+x],order=3,mode='nearest')

def psf_frames(rows,ch,w):
    stamps=[];params=[]
    for row in rows:
        h,z=reduce(row,ch)
        img=np.median(z,axis=0)
        guess=center_guess(img)
        x,y,amp,sigma,noise=daophot(img,guess,6,rad=round(w*4),scale=1.1*w)
        crop=stamp(img,[x,y],16)
        grid=np.arange(-16,17)**2
        rr=np.sqrt(grid[:,None]+grid)
        crop-=np.median(crop[rr>13])
        height=crop.max()
        params.append([x+X0,y+Y0,amp,sigma,noise,height])
        stamps.append(crop/height)
    if not stamps:raise ValueError('need measured PSF')
    return np.median(stamps,axis=0),np.array(params)

def dither(h):
    return np.array([h['ESO INS1 DITH POSX'],h['ESO INS1 DITH POSY']])

def build(night,ch,replace=False):
    output=DIR/f'{night}_{ch}.npz'
    if output.exists() and not replace:raise FileExistsError(output)
    d=groups(night)
    tracked=not d['OBJECT']
    center_data=[];cent=[];t0=[];errors=[];sn=[];anchors=[];residuals=[]
    rows=d['OBJECT,CENTER']
    filt=rows[0]['filter_path'].split('D_')[-1]
    w=WAVE[filt][ch]
    for r in rows:
        h,z=reduce(r,ch)
        time,par,err=frames(h,len(z))
        c,dc,p=stellar_position(np.median(z,axis=0),w,h)
        zc,res=gauss_shift(z,c,p,w)
        errors.append(dc);sn.append(p[:,2]/p[:,4])
        cent.append(c-dither(h));t0.append(time.mean());anchors.append(p)
        center_data.append((h,z,zc))
        residuals.extend(np.moveaxis(res,0,1))
    cent=np.asarray(cent)
    if np.max(np.linalg.norm(errors,axis=1))>1.2 or np.min(sn)<3:
        raise ValueError('Unreliable spot solution')
    psf,psf_pars=psf_frames(d['OBJECT,FLUX'],ch,w)
    records=[];cube=[];checks=[]
    for j,r in enumerate(rows if tracked else d['OBJECT']):
        if tracked:
            h,z,zc=center_data[j]
        else:
            h,z=reduce(r,ch)
        time,par,err=frames(h,len(z))
        checks.append(err)
        # Interpolate brackets only across neighbouring centering observations.
        if not tracked:
            zc=dither(h)+np.stack([np.interp(time,t0,x) for x in cent.T],axis=1)
        for i,(im,c) in enumerate(zip(z,zc)):
            stamp0=stamp(im,c,HALF)
            records.append([time[i],par[i],c[0],c[1],*dither(h),j,i])
            cube.append(stamp0)
    x=np.array(records)
    if not np.all(np.diff(x[:,0])>0):raise ValueError('time order')
    year=int(night[:4])
    field=np.unwrap(np.deg2rad(x[:,1]))*180/np.pi
    ang=field+PUPIL+NORTH[year]
    s=SCALE[filt][ch]
    # Explicitly separate applied scales, header cross-checks, and measured centering.
    info=dict(night=night,channel=ch,filter=filt,band=filt[0]+filt[ch+1],n=len(x),duration_minutes=np.ptp(x[:,0])*1440,
        rotation_deg=np.ptp(field),mean_mjd=x[:,0].mean(),scale=s,wavelength=w,north_deg=NORTH[year],
        north_err_deg=NORTH_ERR[year],pupil_deg=PUPIL,stretch=STRETCH,continuous=tracked,
        max_timing_check_deg=np.max(np.abs(checks)),max_pair_diff_px=np.max(np.linalg.norm(errors,axis=1)),
        centering_range_px=np.ptp(cent,axis=0).tolist(),min_spot_quality=float(np.min(sn)),psf=psf_pars.tolist(),
        bad_fraction=float(np.mean(detector(night)[1][ch])))
    DIR.mkdir(exist_ok=True,parents=True)
    np.savez(output,cube=np.array(cube,dtype='f4'),angles=ang,psf=psf,record=x,centers=cent,
        center_t=t0,spot_pairs=errors,spot_pars=anchors,spot_changes=residuals,info=json.dumps(info))
    output.with_suffix('.json').write_text(json.dumps(info,indent=2)+'\n')
    print(night,info['band'],len(x),'rot',round(info['rotation_deg'],1),'max pair diff',round(info['max_pair_diff_px'],2),
          'center range',np.ptp(cent,axis=0).round(2),'PSF',psf_pars[:,3].round(2),'timing',round(info['max_timing_check_deg'],3),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('night',choices=NIGHTS);p.add_argument('channel',type=int,choices=[0,1]);p.add_argument('--replace',action='store_true')
    args=p.parse_args();build(args.night,args.channel,args.replace)
