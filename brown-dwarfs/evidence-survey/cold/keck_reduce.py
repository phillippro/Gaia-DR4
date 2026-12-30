"""Reproducible, empirical extraction of public NIRSPEC K observations.

Use pairs of AB or BA nods. Wavelength runs in detector y. Work on each
trace independently, retaining the observed sky frame, local slit position,
and alternative aperture sums. Raw products are not stored with the survey.
"""
from select_list import *
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
from astropy import units as uu
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d
import numpy as np
import datetime,sys,os,hashlib
iers.conf.auto_download=False
KDIR=P/'nirspec'
tab=rd(D/'surveys'/'keck.csv')+rd(D/'surveys'/'comparison.csv')
def get(j,path):
    f=path/('levZ'+str(j))
    h,v=fits.getheader(f),fits.getdata(f)
    assert h['KOAID']==tab[j]['koaid'] and v.shape==(2048,2048)
    assert h['NODPOS']in ('A','B') and int(h['COADDS'])==1
    return h,v
def geometry(r):
    p=float(r['mjd'])
    if p<60600.:
        x0=np.array([81,268,462,666,881,1108,1349,1606,1883])
        sep=45.
    elif p<60700.:
        x0=np.array([84,270,465,669,884,1112,1353,1610,1887])
        sep=93.
    else:
        x0=np.array([134,320,515,719,933,1160,1402,1659,1936])
        sep=45.
    # First guess only. An empirical quadratic is fitted per trace.
    slope=np.array([-31.,-24.,-17.,-8.,0.,8.,18.,26.,36.])
    u=(np.arange(2048.)-992.)[:,None]*.001
    return x0+slope*u+1.4*u*u,sep
def times():
    table=iers.IERS_A.open(str(D/'surveys'/'eop.txt'))
    assert len(table)>=207 and max(table['MJD'].value)>60750
    iers.earth_orientation_table.set(table)
    loc=EarthLocation.from_geodetic(-155.4783*uu.deg,19.8283*uu.deg,4160.*uu.m)
    src={a['key']:a for a in rd(P/'targets.csv')}
    cat={a['source_id']:a for a in rd(P/'input'/'perspective.csv')}
    d=[]
    for i,r in enumerate(tab):
        if i<56:
            k='w04' if i<4 else 'w12'
            v=cat[src[k]['a_id' if 4<=i<8 or 32<=i<36 else 'b_id']]
        else:v=r
        d.append((float(v['ra']),float(v['dec'])))
    ra,dec=np.array(d).T
    t=Time([float(a['mjd'])+float(a['elaptime'])/172800. for a in tab],format='mjd',scale='utc',location=loc)
    a=SkyCoord(ra,dec,unit=uu.deg)
    return a.radial_velocity_correction('barycentric',obstime=t).to_value(uu.km/uu.s),t.tdb.jd+t.light_travel_time(a).to_value(uu.day)
def group(a,n=32):
    return a.reshape(n,len(a)//n,*a.shape[1:])
def extract(d,im1,im2,nom):
    h=np.arange(2048)[:,None,None];b=np.arange(9)
    x0=nom.round().astype(int);u=(h[:,0,0]-992.)/1000.
    ix=np.arange(-21,22)
    x=x0[:,:,None]+ix
    ok=(x>=5)&(x<2043)
    x=np.clip(x,5,2042)
    R=d[h,x]
    S=np.clip((im1[h,x]+im2[h,x])/2.85+2.*5.0**2,12.,1.e7)
    ok&=(np.isfinite(R)&np.isfinite(S)&(np.maximum(im1[h,x],im2[h,x])<27000.)&(np.minimum(im1[h,x],im2[h,x])>-200.))
    F=np.where(ok,R,0.)
    # Find a trace on the median of wavelength blocks. Common sky and
    # residual background are removed from a local off-trace aperture.
    g=np.median(group(F),axis=1)
    g-=np.median(g,axis=2)[:,:,None]
    G=gaussian_filter1d(g,1.75,axis=2)
    stacked=np.median(G,axis=0)
    peaks=ix[stacked[:,4:-4].argmax(axis=1)+4]
    center=np.median(peaks)
    lo=int(center)+21
    eligible=abs(ix-center)<=6
    T0=G[:,:,eligible].argmax(axis=2);rough=ix[eligible][T0]
    s1=np.where(abs(ix-rough[:,:,None])<=5,np.maximum(0.,G),0.)
    area=s1.sum(2)
    xc=(s1@ix)/np.maximum(area,1.e-8)
    xp=xc+group(x0-nom).mean(1)
    tm=group(u).mean(1)
    a=np.vstack([np.ones_like(u),u,u*u]).T;A=group(a).mean(1)
    T=np.zeros((3,9));w0=np.sqrt(np.clip(area/np.median(area).clip(1.,None),.05,4.))
    # Shrink weak segments weakly toward the common slit offset.
    for j in b:
        prior=np.diag([1.,.48,.32]);offset=np.array([center,0.,0.])
        w=w0[:,j]**2
        for k in range(5):
            B=A.T*w
            y=np.linalg.solve(B@A+prior,B@xp[:,j]+prior@offset)
            w=w0[:,j]**2/(1.+((A@y-xp[:,j])/1.45)**2)
        T[:,j]=y
    m=nom+a@T;z=x-m[:,:,None]
    ring=ok&(abs(z)>10.)&(abs(z)<19.)
    # Fit a mean sky per row from a symmetric local window, clip gross outliers.
    def collapse(g,w):return np.where(w,g,0.).sum(2)/w.sum(2).clip(1,None)
    E0=collapse(F,ring)
    ring&=np.abs(F-E0[:,:,None])<4.5*np.sqrt(S)
    E0=collapse(F,ring)
    Y=F-E0[:,:,None]
    # Non-parametric profile width estimate on the median spectrum.
    cut=ok&(abs(z)<8.5)
    w=np.where(cut,np.clip(Y,-3.*np.sqrt(S),8.*np.sqrt(S)),0.)
    w=np.where(cut&(Y>8.*np.sqrt(S)),np.minimum(Y,1.e4),w)
    R0=np.sum(w,2);R2=np.sum(w*z*z,2)
    v=np.median(group(R2),axis=1)/(np.median(group(R0),axis=1).clip(5.,None))
    sw=np.sqrt(np.nanmedian(v,axis=0).clip(1.45,21.))
    sigma=np.median(sw)
    sig=(sw*.65+sigma*.35).clip(1.5,4.5)
    model=np.exp(-.5*(z/sig[None,:,None])**2)
    model/=np.maximum(model.sum(2,keepdims=True),1.e-12)
    good=ok&(abs(z)<9.25)
    inv=np.where(good,1./S,0.)
    for k in range(3):
        tot=(model*model*inv).sum(2).clip(1.e-15,None)
        FI=np.sum(Y*model*inv,2)/tot
        if k==2:break
        e=Y-model*FI[:,:,None]
        keep=abs(e)<np.hypot(5.*np.sqrt(S),.24*abs(FI[:,:,None])*model)
        inv=np.where(keep,inv,0.)
    # Independent of profile-subtraction weights, use a direct aperture sum.
    aperture=np.where((inv>0)&(abs(z)<6.5),Y,0.).sum(2)
    vs=1./tot+S[:,:,21]/ring.sum(2).clip(1,None)*(2.*np.sqrt(np.pi)*sig[None,:])**2
    bad=(model*(inv>0)).sum(2)<.72
    bad|=(ring.sum(2)<7)|(FI>500000.)|(np.arange(2048)[:,None]<8)|(np.arange(2048)[:,None]>2038)
    bad|=(abs(m-nom)>16.)|~np.isfinite(vs+FI+aperture)
    off=collapse(im1[h,x],ring)
    res={k:np.where(bad,np.nan,v).T.astype('f4') for k,v in [('flux',FI),('var',vs),('aperture',aperture),('sky',off)]}
    info=dict(guess=center,offset=np.median(T[0]),width=sigma,valid=1.-bad.mean(),
              trace_scatter=np.median(abs(A@T-xp)),trace_range=np.ptp(T[0]),peak=np.median(stacked.max(1)),
              snr=np.nanmedian(res['flux']/np.sqrt(res['var'])),counts=np.nanmedian(res['flux']))
    res.update(T=T,psf=sig)
    return res,info
def sha(p):
    h=hashlib.sha256()
    with p.open('rb')as f:
        for x in iter(lambda:f.read(1048576),b''):h.update(x)
    return h.hexdigest()
def work(i,path,S):
    u,v=get(i,path),get(i+1,path)
    if u[0]['NODPOS']=='B':u,v=v,u
    assert u[0]['NODPOS']=='A' and v[0]['NODPOS']=='B'
    x,sep=geometry(tab[i])
    out=[];parts=[]
    for k,(obj,other) in enumerate(((u,v),(v,u))):
        h,F=obj;G=other[1];t=h['TRUITIME'];j=i+int(h['KOAID']!=tab[i]['koaid'])
        assert t>0 and h['KOAID']==tab[j]['koaid']
        assert abs(t-other[0]['TRUITIME'])<.1
        r,info=extract(F-G,F,G,x+k*sep*(1.+np.arange(-992,1056)[:,None]*.000032))
        sh=sha(path/('levZ'+str(j)))
        out.append(dict(i=j,pair=i,name=h['KOAID'],obj=h['TARGNAME'],mjd=h['MJD'],nod=h['NODPOS'],res=h['SPECRES'],
            air=h['AIRMASS'],itime=t,bary=S[0][j],bjd=S[1][j],sha=sh,**info))
        parts.append(r)
        print(j,h['NODPOS'],*(round(info[k],2)for k in ('offset','width','trace_scatter','trace_range','peak','snr','counts','valid')),flush=True)
    np.savez_compressed(KDIR/f'nod{i:02d}.npz',i=[p['i']for p in out],**{k:np.array([r[k]for r in parts])for k in parts[0]})
    save(KDIR/f'nod{i:02d}.csv',out)
def main(path,idx):
    KDIR.mkdir(exist_ok=True)
    s=times()
    for j in idx:
        if j==70:continue # header has no A/B nod
        if not all((path/('levZ'+str(i))).is_file()and(path/('levZ'+str(i))).stat().st_size==16804800 for i in [j,j+1]):continue
        work(j,path,s)
if __name__=='__main__':
    main(Path(sys.argv[1]),list(map(int,sys.argv[2:]))if len(sys.argv)>2 else range(0,len(tab),2))
