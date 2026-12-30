"""Localize the 0.303-day TESS signal without assigning it to the pointing.
Use the Gaia eclipsing binary ephemerides, calibrated full-frame cutouts,
and the independent TESS pipeline aperture light curves. A difference map
is the fitted amplitude of each eclipse model, in e-/s, pixel by pixel.
"""
from rotation import *
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from scipy.optimize import least_squares
import io,zipfile
A='1857525458053641344';B='1857525389328342784'
S='1857525462354436352'
FIELD={r['source_id']:r for r in read(F/'g210_field.csv')}
EB={r['source_id']:r for r in read(F/'g210_eb.csv')}
def phase(t,h):
    r=EB[h]
    jd=Time(t+2457000.,format='jd',scale='tdb').tcb.jd
    return ((jd-(2455197.5+float(r['reference_time'])))*float(r['frequency']))%1.
def bands(p,h):
    r=EB[h];bl=[]
    for j in (1,2):
        a,b,d=(float(r['geom_model_gaussian%d_'%j+key]) for key in ('phase','sigma','depth'))
        x=((p-a+.5)%1.-.5)/b
        bl.append(np.exp(-.5*x**2)*d)
    # Positive outside eclipse. A positive slope implies the identified
    # object is dimming on the predicted schedule.
    return 10.**(-.4*sum(bl))
def coords(t,key):
    v=FIELD[key];epoch=Time(t+2457000.,format='jd',scale='tdb').jyear-float(v['ref_epoch'])
    a,d=float(v['ra']),float(v['dec'])
    return [a+epoch*float(v['pmra'])/3.6e6/np.cos(np.deg2rad(d)),d+epoch*float(v['pmdec'])/3.6e6]
def median_plane(X):
    return X-np.nanmedian(X[:,[0,1,9,10],:].reshape(len(X),-1),axis=1)[:,None,None]
def center(image,c,rmax=1.9):
    x0,y0=c;Y,X=np.indices(image.shape)
    d=np.hypot(X-x0,Y-y0)
    # Numerical centroid from a local Gaussian PSF. The much larger
    # systematic is pixel-response variation. Compare detector distances.
    j=d<2.4
    low=np.median(image[(d>2.55)&(d<3.5)])
    im=(image-low)/max(1.e-6,(image-low)[j].max())
    index=np.argmax(np.where(d<rmax,image,-1.e10))
    init=[X.ravel()[index],Y.ravel()[index],1.,.75,.75,.0]
    x,y=X[j],Y[j]
    def resid(q):
        x1,y1,w,a,b,z=q
        return w*np.exp(-.5*(((x-x1)/a)**2+((y-y1)/b)**2))+z-im[j]
    bnds=([x0-rmax,y0-rmax,.10,.35,.35,-.65],[x0+rmax,y0+rmax,2.,1.45,1.45,.65])
    res=least_squares(resid,init,bounds=bnds,loss='soft_l1',f_scale=.10)
    return res.x[:2],np.sqrt(np.mean(res.fun**2))
def measure(t,Y,h):
    p=phase(t,h);f=bands(p,h)
    v=np.arange(t.min(),t.max()+1.,1.)
    day=np.floor(t-t.min()).astype(int)
    X=block(t,day,0)
    extra=np.column_stack([bands(phase(t,k),k) for k in EB if k!=h])
    M=np.column_stack([X,extra]);z=f-M@np.linalg.lstsq(M,f,rcond=None)[0]
    beta=z@Y/(z@z)
    # Retain one residual cross product per day. Reestimate the amplitude
    # leaving each daily block out. The scatter does not include WCS error.
    Yc=Y-M@np.linalg.lstsq(M,Y,rcond=None)[0]
    kk=X.T@(z[:,None]*Yc);weights=X.T@(z*z)
    loo=(kk.sum(axis=0)-kk)/(weights.sum()-weights)[:,None]
    return beta,loo
def locate(sector):
    path=F/('g210_cut_%d.zip'%sector)
    with zipfile.ZipFile(path) as ar:
        assert ar.testzip() is None
        with fits.open(io.BytesIO(ar.read(ar.namelist()[0]))) as h:
            d=h[1].data
            t=d['TIME'].astype(float);flux=d['FLUX'].astype(float)
            ok=(d['QUALITY']==0)&np.isfinite(t)&np.all(np.isfinite(flux),axis=(1,2))
            assert h[1].header['TIMESYS']=='TDB'
            w=WCS(h[2].header)
    assert ok.sum()>600
    t,F1=t[ok],median_plane(flux[ok]);M=np.nanmedian(F1,axis=0)
    ct=np.mean(t)
    a,b,s=w.all_world2pix([coords(ct,k) for k in [A,B,S]],0)
    res,jack=measure(t,F1.reshape(len(t),-1),S)
    m=res.reshape(11,11)
    # Center the difference fit at the brightest pixel in the full map.
    u,v=np.unravel_index(np.argmax(m),m.shape)
    at=[float(v),float(u)]
    c,rms=center(m,at)
    ca,rmsa=center(M,a,1.35)
    j=np.vstack([center(x.reshape(11,11),at)[0] for x in jack])
    scale=np.sqrt((len(j)-1)*np.var(j,axis=0))
    result=dict(sector=sector,file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),n=len(t),time=ct,
        x_A=a[0],y_A=a[1],x_B=b[0],y_B=b[1],x_EB=s[0],y_EB=s[1],
        x_A_peak=ca[0],y_A_peak=ca[1],x_peak=v,y_peak=u,x_fit=c[0],y_fit=c[1],dx=scale[0],dy=scale[1],
        rms=rms,rms_A=rmsa,sep_A=np.linalg.norm(c-a),sep_B=np.linalg.norm(c-b),sep_EB=np.linalg.norm(c-s),
        sep_Apeak=np.linalg.norm(c-ca),sep_relative=np.linalg.norm((c-ca)-(s-a)),EB_per=1./float(EB[S]['frequency']))
    return result,[dict(sector=sector,x=i,y=k,flux=M[k,i],eclipse=m[k,i]) for i in range(11) for k in range(11)]
def subtract():
    data=read(Q/'g210_photometry.csv')
    labels=[];normed=[]
    # Independent archived aperture data. Gaia phase predicts the shape
    # and dilution is a free scale. Remove both geometric templates, then
    # allow a short Fourier representation if colours distort the eclipse.
    for sector in (14,15,41,55,81,82):
        s=[v for v in data if int(v['sector'])==sector];t=c(s,'btjd')
        p=phase(t,S);g=np.array([bands(phase(t,k),k) for k in EB]).T
        th=2.*np.pi*p
        h=np.column_stack([f(k*th) for k in range(1,7) for f in [np.sin,np.cos]])
        mainpeak=float(EB[S]['frequency'])*2.
        a=block(t,np.zeros(len(t)),0)
        for name in ['sap','pdc']:
            y=c(s,name+'_ppt')
            X=np.column_stack([a,g])
            q=np.linalg.lstsq(X,y,rcond=None)[0]
            h0=np.column_stack([a,h,g[:,[j for j,k in enumerate(EB) if k!=S]]])
            fit=np.linalg.lstsq(h0,y,rcond=None)[0]
            u=y-X@q;d=y-h0@fit
            obs=[power(t,r,a,np.array([mainpeak,1/32.3659359]))[1] for r in (y,u,d)]
            q1=q[1+list(EB).index(S)]
            labels.append(dict(sector=sector,ts=name,n=len(t),f=mainpeak,period=1./mainpeak,scale=q1,
                          initial_mad=mad(y),after_mad=mad(u),adjusted_mad=mad(d),template_gain=1.-np.var(u)/np.var(y),
                          harmonic_gain=1.-np.var(d)/np.var(y),amp0=obs[0][0],amp_eb=obs[1][0],amp_harm=obs[2][0],
                          long_before=obs[0][1],long_after=obs[2][1]))
            for j,v in enumerate(s):normed.append(dict(series=name,sector=sector,btjd=t[j],phase=p[j],input=y[j],model=y[j]-u[j],residual=u[j],adjusted=d[j]))
    return labels,normed
if __name__=='__main__':
    a=[];b=[]
    for s in (14,15,41):
        r,z=locate(s);print(s,*(round(r[key],3) for key in ['sep_A','sep_B','sep_EB','sep_relative']),flush=True)
        a.append(r);b.extend(z)
    save(R/'g210_tess_pixels.csv',b);save(R/'g210_tess_location.csv',a)
    x,y=subtract()
    save(R/'g210_eclipse.csv',x);save(Q/'g210_adjusted.csv',y)
