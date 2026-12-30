"""Auditable sensitivity diagnostic from raw H1567 files. Not the HiRISE pipeline.
The bright stellar trace defines the extraction coordinates. The other fibres
are measured at fixed offsets. Off-trace controls and backgrounds go through
the same extraction. Fluxes here are in raw detector units, without a flat.
"""
from frames import *
from astropy.time import Time
from astropy.coordinates import EarthLocation,SkyCoord
from astropy.utils import iers
from astropy import units as u
iers.conf.auto_download=False
site=EarthLocation.from_geodetic(-70.40499,-24.62724,2635.)
x=np.arange(2048);x0=(x-1024.)/1024.
fiber=np.array([0.,18.2,-18.3,-36.7,36.7,-55.,55.])
def key(s):return 'CRIRE.'+s
def group(tag):
    rows=list(csv.DictReader(open(D.parent/'gravity'/'survey_raw.csv')))
    yy=lambda sel:[r['dp_id'] for r in rows if sel(r)]
    if tag.startswith('sep'):
        tr=key('2025-09-11T00:56:52.114')
        sky=[key('2025-09-11T'+t) for t in ('08:48:47.779','09:08:51.418','09:28:54.845')]
        science=yy(lambda r:r['ob_id']==('4558160' if tag=='sepB' else '4561422') and float(r['exposure'])==1200.)
    elif tag in ('apr4','apr5'):
        tr=key('2025-04-04T00:43:09.323' if tag=='apr4' else '2025-04-04T23:34:57.038')
        sky=[key('2025-04-04T'+t) for t in ('09:01:42.373','09:21:45.734','09:41:49.321')]
        science=yy(lambda r:r['ob_id']=='4239094' and float(r['exposure'])==1200. and r['dp_id'].startswith('CRIRE.2025-04-0'+tag[-1]))
    elif tag in ('aug22','aug23'):
        tr=key('2024-08-22T03:06:17.630' if tag=='aug22' else '2024-08-23T02:45:45.706')
        sky=[r['dp_id'] for r in csv.DictReader(open(D/'calibration_raw.csv')) if r['dp_id'].startswith('CRIRE.2024-08-23') and float(r['exposure'])==1200. and (r['dp_type']=='DARK' or 'BACKGROUND' in r['object'] or r['object']=='NO NAME')][:3]
        science=yy(lambda r:r['ob_id']=='4002955' and float(r['exposure'])==1200. and r['dp_id'].startswith('CRIRE.2024-08-'+tag[-2:]))
    else:raise ValueError(tag)
    assert len(science)>0 and len(sky)==3,(tag,sky,science)
    return tr,sky,science
def read(k):
    h,dat=frame(k)
    dark=h.get('ESO DPR TYPE','')=='DARK'
    ra,dec=(np.nan,np.nan) if dark else (h['RA'],h['DEC'])
    assert dark or h['ESO INS WLEN ID']=='H1567'
    mjd=h['MJD-OBS']+h['ESO DET SEQ1 DIT']/(2.*86400.)
    t=Time(mjd,format='mjd',scale='utc',location=site)
    if -90<dec<90:
        sky=SkyCoord(ra*u.deg,dec*u.deg)
        bary=float(sky.radial_velocity_correction(obstime=t).to_value(u.km/u.s))
    else:bary=np.nan
    row=dict(dp_id=k,name=h.get('ESO OBS NAME','DARK'),dit=h['ESO DET SEQ1 DIT'],tpl=h.get('ESO TPL EXPNO',''),fsel=h.get('ESO INS1 FSEL ABSPOSY'),mjd=mjd,
              ra=ra,dec=dec,berv_km_s=bary,air=h.get('ESO TEL AIRM START'),sha256=hashlib.sha256((R/(k+'.part')).read_bytes()).hexdigest())
    return row,dat
def traces(a):
    # Robust median in 64 spectral bins to fit a smooth trace on each detector.
    centers=[315,605,875,1127,1367,1590,1805]
    out=[];ch=[]
    for order,y0 in enumerate(centers):
        for det,im in enumerate(a):
            region=im[y0-78:y0+79]
            z=np.nanmedian(region.reshape(len(region),64,-1),axis=2)
            g=gaussian_filter1d(np.nan_to_num(z-np.nanmedian(z,axis=0)),.8,axis=0)
            q=np.argmax(g,axis=0);dx=np.arange(-4,5)[:,None]
            yy=np.clip(q+dx,0,len(region)-1)
            u=np.maximum(g[yy,np.arange(64)]-.04*g.max(axis=0),0)
            pos=(u*yy).sum(0)/np.maximum(.01,u.sum(0))+y0-78
            sub=np.sqrt((u*(yy+y0-78-pos)**2).sum(0)/np.maximum(.01,u.sum(0)))
            good=(g.max(axis=0)>0.08*np.median(g.max(axis=0)))&(q>4)&(q<len(region)-5)
            xc=x0.reshape(64,-1).mean(1)
            for tol in [8.,2.,.7,.4]:
                p=np.polyfit(xc[good],pos[good],4)
                er=pos-np.polyval(p,xc);good&=abs(er)<tol
            assert good.sum()>26,(order,det,good.sum())
            out.append(np.polyval(p,x0));ch.append(dict(segment=len(out)-1,order=order+2,detector=det+1,y_center=out[-1][1024],
                sigma_conv=np.median(sub[good]),rms=np.std(er[good]),n=sum(good)))
    return np.array(out),ch
def align(dat,trace):
    # Measure subpixel spatial motion without using wavelength information.
    u=np.arange(-85,86);P=[]
    for h,y in enumerate(trace[3:18],3):
        z=dat[h%3][np.rint(y[::5]).astype(int)+u[:,None],x[::5]]
        f=np.nanmedian(z,axis=1)
        P.append(f-np.nanmedian(f))
    p=np.median(P,axis=0);j=np.argmax(p)
    if j<4 or j>=len(p)-4:return float(u[j]),0.
    rel=np.arange(-3,4);v=np.maximum(p[j+rel],0)
    return float(u[j]+v@rel/max(1.e-5,v.sum())),float(p[j])
def extract(a,trace,shift):
    result=[]
    for i,y in enumerate(trace):
        centers=y+shift+fiber[:,None]
        yy=np.rint(centers).astype(int)[:,None]+np.arange(-8,9)[None,:,None]
        dist=yy-centers[:,None]
        valid=(yy>3)&(yy<2045)
        z=a[i%3][np.clip(yy,0,2047),x].astype(float)
        # Local background. Ignore light from the other fibres.
        outer=z[:,[0,1,2,3,13,14,15,16],:]
        loc=np.nanmedian(outer,axis=1)
        f=z-loc[:,None];f=np.nan_to_num(f,nan=0.,posinf=0.,neginf=0.)
        scale=1.4826*np.nanmedian(abs(outer-loc[:,None]))
        sd=max(float(scale),1.)
        profile=np.exp(-.5*(dist/1.12)**2)
        profile/=profile.sum(axis=1,keepdims=True)
        w=valid&(np.abs(f)<1.e5)&np.isfinite(z)
        for a1 in range(3):
            denom=np.maximum((profile**2*w).sum(axis=1),.001)
            raw=(f*profile*w).sum(axis=1)/denom
            dev=abs(f-raw[:,None]*profile)
            lim=6*sd+.35*np.abs(raw[:,None])*profile
            if a1<2:w=w&(dev<lim)
        # Empirical detector noise and a simple Poisson term, used as weights.
        noise=np.sqrt(sd**2*(1./denom+np.pi/16.*(profile.sum(axis=1)/denom)**2)+np.maximum(raw,0.)/2.)
        ok=(denom>.15)&(abs(raw-median_filter(raw,(1,7)))<np.maximum(9.*noise,.9*abs(raw)))
        result.append(np.stack([raw,noise,ok.astype(float)],axis=1))
    return np.stack(result,axis=1).astype(np.float32)
def go(tag,trial=False):
    tr,sky,science=group(tag)
    if trial:sky=[sky[1]];science=science[:1]
    h,v=read(tr);trace,ch=traces(v);rows=[dict(h,role='trace')]
    star=extract(v,trace,0.)[0];del v
    print(tag,'trace',np.median([r['rms'] for r in ch]),np.median([r['sigma_conv'] for r in ch]),np.median(star[:,0]),flush=True)
    back=[]
    for k in sky:
        h,v=read(k);rows.append(dict(h,role='background'));back.append(v)
    # Row-wise median avoids a second full detector cube held in memory.
    if len(back)==3:
        b=back.pop()
        for d in range(3):
            b[d]=np.median(np.stack([b[d],back[0][d],back[1][d]]),axis=0)
        del back
    else:b=back[0]
    arr=[];stats=[]
    for k in science:
        h,v=read(k);v-=b
        dy,peak=align(v,trace)
        u=extract(v,trace,dy);del v
        rows.append(dict(h,role='offset',dy=dy,peak=peak))
        arr.append(u)
        for j,y in enumerate(u):
            for s,(a,e,g) in enumerate(y):
                ok=g>0
                stats.append(dict(dp_id=k,fiber_delta=fiber[j],channel=s,flux=np.median(a[ok]),error=np.median(e[ok]),
                    robust_sd=np.median(abs(a[ok]-np.median(a[ok])))*1.4826,fraction=np.mean(ok),sn=np.median((a/e)[ok])))
        print(h['dp_id'],h['name'],dy,peak,'flux',np.round(np.median(u[:,:,0],axis=(1,2)),1),flush=True)
    stem=('trial_' if trial else '')+tag
    out=R if trial else D
    save(out/(stem+'_info.csv'),rows);save(out/(stem+'_traces.csv'),ch);save(out/(stem+'_channels.csv'),stats)
    np.savez_compressed(out/(stem+'.npz'),star=star,science=np.array(arr),trace=trace,fiber=fiber)
if __name__=='__main__':go(sys.argv[1],len(sys.argv)>2)

