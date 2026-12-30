"""Use the fixed TESS periods on separate Gaia and ZTF detections.

No optimization on external epochs. Preserve timing shifts and repeated
measurements in one conjunction explicitly. Photometry is conditional on
a catalogue measurement. Missing observations do not exclude eclipses.
"""
from select_list import *
import numpy as np
from collections import defaultdict
U=P/'ffi';R=S/'results'
P14=14.32655645580973
E14=1721.735486794152
W14=.15187162320646355
def trial():
    a=rd(U/'dv_ephemeris.csv')[0]
    return {'box':(P14,E14,W14,0.),'tce':(float(a['TPERIOD']),float(a['TEPOCH']),float(a['TDUR'])/24.,float(a['INDUR'])/24.)}
def response(h,dt,width,ramp):
    # Analytic average of a trapezoid or box using a clipped integral.
    half=width/2.
    t1=np.clip(h-dt/2.,-half,half);t2=np.clip(h+dt/2.,-half,half)
    if ramp==0.:return np.clip((t2-t1)/dt,0.,1.)
    def f(t):
        return .5/ramp*((t+half)**2-np.maximum(0.,t+half-ramp)**2-np.maximum(0.,t-half+ramp)**2)
    return np.clip((f(t2)-f(t1))/dt,0.,1.)
def external(site,gaia):
    g=[z for z in gaia if z['key']=='w33'and z['body']==site]
    for col in (['g','bp','rp']if g else []):
        x=[r for r in g if all(r[col+'_'+k] for k in ('bjd','flux','flux_error'))]
        if not x:continue
        t,y,e=map(lambda k:np.array([float(a[col+'_'+k])for a in x]),('bjd','flux','flux_error'))
        ok=np.isfinite(t+y+e)&(y>0.)&(e>0.)
        v=-2.5*np.log10(y[ok]);s=2.5/np.log(10.)*e[ok]/y[ok]
        m=len(s)
        yield 'Gaia',col,t[ok]-2457000.,v,s,np.full(m,4.42*(9 if col=='g'else 1)/86400.),np.full(m,col),np.array([a['transit']for a in x])[ok],np.full(m,np.nan)
    with np.load(U/'pack/ground.npz')as z:
        f=lambda k:z['w33'+site+'_'+k]
        b=f('band')
        for tag in ['zi','zr','zg','all']:
            keep=b==tag if tag!='all'else np.ones(len(b),bool)
            if not keep.any():continue
            y=lambda k:f(k)[keep]
            yield 'ZTF',tag,y('t'),y('m'),y('e'),y('exposure')/86400.,y('oid'),y('expid'),y('limitmag')-y('m')
def measure(o,mode,p,e,w,g,tag,site):
    source,band,t,m,err,dt,oid,date,maglim=o
    v=(t-e)/p;n=np.rint(v).astype(int);h=(v-n)*p
    wave=response(h,dt,w,g)
    use=wave>.00001
    # Fit only detector intercepts. Inflate the noise floor if the
    # robust out-of-eclipse scatter exceeds the reported precision.
    m0=np.zeros(len(t));sd=err.copy()
    for j in set(oid):
        a=oid==j;b=a&(~use)
        if sum(b)<6:
            sd[a]=np.inf
            m0[a]=np.median(m[a])
            continue
        mu=np.median(m[b])
        s=1.4826*np.median(abs(m[b]-mu))
        floor=np.sqrt(max(.003**2,s*s-np.median(err[b])**2))
        sd[a]=np.sqrt(err[a]**2+floor**2+.5*np.pi*s*s/sum(b))
        m0[a]=mu
    wt=(1./sd)**2
    y=m-m0
    k=wave**2@wt;b=wave@(y*wt)
    sub=dict(name=tag,site=site,source=source,band=band,test=mode,period=p,epoch=e,width_h=24*w,
             n=len(t),nearest_h=min(abs(h))*24.,inside=sum(use),groups=len(set(n[use])),valid=sum(use&np.isfinite(sd)))
    if k>0.:
        vals=[(b/k-1./np.sqrt(k)),b/k,b/k+1./np.sqrt(k)]
        lo,val,hi=1.-10**(-.4*np.array(vals))
        # Conservative common-mode alternative within a single event.
        w2=wave*wt
        gerr=np.sqrt(sum(sum(w2[(n==i)&use]*sd[(n==i)&use])**2 for i in set(n[use]) if np.isfinite(sd[(n==i)&use]).all()))/k
        sub.update(depth_mag=b/k,err_mag=1./np.sqrt(k),z=b/np.sqrt(k),depth=val,lo=lo,hi=hi,cluster_mag=gerr)
    keep=(abs(h)*24.<6.)|use
    det=[]
    for j in np.flatnonzero(keep):
        det.append(dict(name=tag,site=site,source=source,band=band,id=date[j],channel=oid[j],t=t[j],cycle=n[j],offset_h=h[j]*24.,
                        in_event=int(use[j]),weight=wave[j],loss_mag=y[j],loss=1.-10**(-.4*y[j]),sigma=err[j],noise=sd[j],
                        margin=maglim[j]if np.isfinite(maglim[j])else ''))
    return sub,det
def write(name,v):
    save(R/f'dip_{name}.csv',v,list(dict.fromkeys(k for r in v for k in r)))
def main():
    dat=rd(P/'input/epoch_flux.csv');a=[];d=[];b=[]
    for tag,(p,e,w,g) in trial().items():
        for site in 'ABCD':
            for o in external(site,dat):
                z,h=measure(o,'fixed',p,e,w,g,tag,site)
                a.append(z)
                if z['band']!='all':d+=h
                if site=='B'and z['band']in ('g','all','zi'):
                    print(tag,z['source'],z['band'],z['n'],z['inside'],z['groups'],*[round(v,5)for v in [z['nearest_h'],z.get('depth_mag',0.),z.get('err_mag',0.),z.get('cluster_mag',0.)]])
                if site in 'AB'and tag=='box'and z['band']in ('g','zi','all'):
                    # Uniform diagnostic grid in first and last event
                    # offsets. No chosen shifts and no implied posterior.
                    for a0 in np.arange(-1.5,1.51,.25):
                        for a1 in np.arange(-1.5,1.51,.25):
                            for dur in [w,2./24.]:
                                x,_=measure(o,'grid',p+(a1-a0)/(116*24.),e+a0/24.,dur,0.,tag,site)
                                x.update(first_h=a0,last_h=a1)
                                b.append(x)
    assert len(b)==2*3*13*13*2
    assert sum(q['inside'] for q in a if q['site']=='B'and q['source']=='Gaia'and q['band']=='g')==0
    write('external',a);write('visits',d);write('timing',b)
if __name__=='__main__':main()

