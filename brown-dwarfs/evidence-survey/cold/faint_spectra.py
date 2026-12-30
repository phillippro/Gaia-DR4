"""Prepare per-exposure spectral sufficient statistics for red controls.

All inputs use the DR4 release. Neither a star's archive velocities nor
a coaddition of the same star's spectra sets its velocity or template.
The NSS astrometric orbit gives the frequency, phase and reference scale
of the Doppler motion. Its sign is left ambiguous.
"""
from rv_response import H,rd,P,save,observation,orbit,pack,matrix,sha,Y,flag
from kspectrum import pixels
from rvs_pixel import noise,prep,template,design,W
from functools import lru_cache
from scipy.interpolate import CubicSpline
from pathlib import Path
import numpy as np
import sys
LABELS='w21 gl752 gj406'.split()
RED='R48 R7 R2 R34 R4 R3 R14 R10 R49 R32 R17 R38 R36 R58 R1 R44 R0'.split()
FAINT=['F'+str(i)for i in range(16)]
V=np.arange(-252.,252.01,3.)
@lru_cache(None)
def cached(name):return rd(H/name)
def read(key):
    meta='Red'if key[0]=='R'else 'Faint'
    j=int(key[1:]);nss=cached(meta+'.csv')[j]
    sid=nss['source_id']
    file=H/('epoch_'+key+'.vot')
    t,y,e,m,n,s,snr,g,use=pixels(sid,file)
    a=[u for x in cached(f'{meta}_a_{j//10}.csv')if x['source_id']==sid and (u:=observation(x))is not None]
    vel=[x for x in cached(f'{meta}_v_{j//10}.csv')if x['source_id']==sid]
    bits={flag(r)for r in vel};assert len(bits)==1
    processed=next(iter(bits))
    assert processed==int(next(r['astrometric_motion_corrected']for r in cached('disRed.csv')if r['source_id']==sid)=='true')
    valid={x['transit_id']:x for x in vel if x['rv_validity_flag']=='true'}
    b=[dict(tid=x['transit_id'],source_id=sid,processed=processed,solution=x['solution_id'],vday=float(x['obs_time_rv']))for x in vel]
    pts,lab=pack(nss,{},a,b)
    q={str(t['transit_id'][i]):i for i in np.flatnonzero(use)}
    r=[x for x in pts if x['tid']in q]
    if not r:raise ValueError((key,'no overlap'))
    idx=np.array([q[x['tid']]for x in r])
    def v(k):return np.array([float(x[k])for x in r])
    # Transit epochs can differ by a few seconds if the CCDs retained
    # in a spectral product and in the velocity product differ. Use
    # the time printed in the spectrum, joined by exact source/transit.
    dt=(v('vday')-np.asarray(t['obs_time_rv'][idx],float))*86400.
    assert max(abs(dt))<15.,(key,np.max(abs(dt)))
    for x,i in zip(r,idx):x['vday']=float(t['obs_time_rv'][i])
    _,A,_=matrix(r)
    _,h=orbit(nss,v('vday')-7.5*Y,A[:,0],A[:,1])
    j,ecc,per,j0,inc,arg=[float(nss[k])for k in
        ['semi_major_axis','eccentricity','period','parallax','inclination','arg_periastron']]
    w=np.deg2rad(arg)
    K=2.*np.pi*4.74047*j/j0*Y/per*np.sin(np.deg2rad(inc))/np.sqrt(1.-ecc**2)
    d=h@np.array([np.cos(w),np.sin(w)])
    assert max(abs(d))<1.+ecc+1.e-8
    url='https://gea.esac.esa.int/data-server/data?ID='+sid+'&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_SPECTRUM_RVS&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
    meta=dict(key=key,source_id=sid,file=file.name,url=url,sha256=sha(file),bytes=file.stat().st_size,epochs=len(t),
        valid=len(valid),clean=sum(use),matched=len(r),nRV=sum(x['tid']in valid for x in r),bit=processed,
        snr=np.median(snr[idx]),expected=nss['rv_expected_sig_to_noise'],grvs=nss['grvs_mag'],colour=nss['bp_rp'],
        K=K,period=per,semi_major=j,sky_scale=lab['physical'],scatter=lab['sky_error'],dt=max(abs(v('dt_s'))),spec_delta=max(abs(dt)),spec_offset=sum(abs(dt)>.1))
    pars=dict(day=v('vday'),tid=np.array([int(x['tid'])for x in r],dtype='i8'),al=v('al'),model=v('model_al'),
        rv_shape=d,orbit_K=K,sky=A,omega=h)
    return y[idx],e[idx],m[idx],meta,pars
def pack16(d):
    z=(d.max(-1)+d.min(-1))*.5
    s=np.maximum(1.e-15,(d.max(-1)-d.min(-1))/65000.)
    j=np.rint((d-z[...,None])/s[...,None])
    assert max(abs(j.ravel()))<=32501.
    return z,s,j.astype('i2')
def products(y,e,m,V,spec):
    # Treat irregular masks exactly. Gaps break the lag-one filter.
    sigma,rho=noise('main',prep(y,e,m))
    out=np.zeros((len(spec),2,len(y),len(V)))
    check=0.
    for mask in np.unique(m,axis=0):
        ii=np.flatnonzero((m==mask).all(1));r=mask&(W>847.)&(W<869.)
        weights=sigma[ii]**-2
        a=np.r_[0.,rho*(np.diff(np.flatnonzero(r))==1)]
        def project(X):
            z=X[...,r];return (z-a*np.roll(z,1,axis=-1))/np.sqrt(1.-a*a)
        H=project(np.polynomial.legendre.legvander((W-858.)/12.,4).T)
        Q=np.linalg.qr(H.T)[0]
        def residual(X):
            z=project(X);return z-(z@Q)@Q.T
        b=residual(y[ii])
        for j,x in enumerate(spec):
            g=residual(x)
            p=(b@g.T)*weights[:,None];v=np.sum(g*g,axis=1)[None]*weights[:,None]
            out[j,0,ii]=p;out[j,1,ii]=v
            i=ii[0]
            _,dot=design(y[i],r,sigma[i],rho,'all')
            ix=np.arange(0,len(V),23);u,w=dot(x[ix])
            check=max(check,np.max(abs(u-p[0,ix])),np.max(abs(w-v[0,ix])))
    assert check<1.e-6 and np.isfinite(out).all()
    return out,sigma,rho,check
def compress(key,D):
    y,e,m,meta,p=read(key)
    raw,s,rho,c=products(y,e,m,V,D)
    z,g,j=pack16(raw)
    x=z[...,None]+j*g[...,None]
    u=V[2:-2:8]+1.49
    t,_,_,_=products(y,e,m,u,[template(k,6.,u) for k in LABELS])
    interpolate=CubicSpline(V,x,axis=-1)(u)
    q=abs(t-interpolate)
    meta.update(rho=rho,calc=c,pack=np.max(abs(raw-x)),test=np.max(q),rms=np.sqrt(np.mean(q*q)),
          rel=np.max(q/np.maximum(np.sqrt(t[:,1:2]),.01)),relrms=np.std(q/np.maximum(np.sqrt(t[:,1:2]),.01)))
    info=[dict(key=key,source_id=meta['source_id'],tid=tid,day=p['day'][i],al=p['al'][i],model=p['model'][i],
        rv_shape=p['rv_shape'][i],sigma=s[i]) for i,tid in enumerate(p['tid'])]
    return meta,info,dict(center=z,scale=g,quantized=j,grid=V,unc=s,**p)
def reduce(ids):
    D=[template(k,6.,V)for k in LABELS]
    (H/'curves').mkdir(exist_ok=True)
    for key in ids:
        meta,visits,values=compress(key,D)
        path=H/'curves'/key
        np.savez_compressed(path.with_suffix('.npz'),**values)
        meta.update(reduced=sha(path.with_suffix('.npz')))
        save(path.with_suffix('.csv'),[meta])
        save(H/f'spectra_{key}.csv',visits)
        print(key,meta['matched'],meta['nRV'],*[round(float(meta[k]),6)for k in ('snr','calc','pack','test','rms','rel','relrms')],flush=True)
if __name__=='__main__':
    keys=sys.argv[1]
    reduce(RED if keys=='red' else FAINT if keys=='faint' else keys.split(','))
