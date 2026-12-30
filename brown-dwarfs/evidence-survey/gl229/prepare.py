"""Create slit spectra on each exposure's own log-wavelength grid.
Do not use component velocities for wavelength corrections. QCs and the
primary-star comparison are independent of all inner and outer orbit fits.
"""
from calibrate import *
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
def load_sky():
    fields=['std_v','std_v1','std_v2','std_v3','dry','wet','sigma','std_err','sky_r','delta','delta_s','delta_err','gas','water','corr','scatter']
    q=np.empty((30,12,len(fields)))
    for j in range(12):
        for r in read(D/('sky_%02d.csv'%j)):
            q[int(r['id']),j]=[float(r[k]) for k in fields]
    return {k:q[...,i] for i,k in enumerate(fields)}
def corrections(f):
    # The slit can have a different centering in a faint spectrum than in 10 Lep.
    # Estimate this offset from the 12 telluric solutions, excluding weak segments.
    keep=(f['std_err']<.28)&(f['delta_err']<.21)&(f['sky_r']>.6)
    keep&=np.abs(f['delta'])<1.8
    def combine(ok):
        a=np.where(ok,f['delta'],np.nan)
        med=np.nanmedian(a,axis=1)[:,None]
        err=np.nanmedian(np.abs(a-med),axis=1)*1.48
        w=ok/(f['delta_err']**2+.075**2+np.square(f['delta']-med))
        return np.sum(w*f['delta'],axis=1)/w.sum(1),err
    shift,err=combine(keep)
    w=.20**2/(.20**2+f['delta_err']**2)
    return dict(mixed=shift[:,None]+w*(f['delta']-shift[:,None]),
           common=np.broadcast_to(shift[:,None],keep.shape),standard=np.zeros(keep.shape),
           local=f['delta'],n=keep.sum(1),rms=err)
def project(y,w,t):
    n=len(t);p=np.linspace(-1.,1.,n)
    x=np.array([np.ones(n),p,t])
    wx=x*w
    beta=np.linalg.lstsq(wx@x.T,wx@y,rcond=1.e-9)[0]
    return y-beta@x,beta
def processed(tag,variant='mixed',threshold=.78):
    f=load_sky();shift=corrections(f)
    assert np.all(shift['n']>=2) and np.isfinite(shift[variant]).all()
    with np.load(D/('order%d.npz'%tag)) as z:a=dict(z)
    wave=a['cf'][:30]@np.polynomial.chebyshev.chebvander(t,7).T
    raw=[]
    for j in range(6):
        xs,skyfunc=sky(a,wave[0,j])
        row=[]
        k=tag*6+j
        # Use common wavelength shifts and the pooled smoothly varying coefficients
        # where a segment of 10 Lep contains essentially no anchoring lines.
        std=np.stack([f[kk][:,k] for kk in ('std_v','std_v1','std_v2','std_v3')],axis=1)
        median=np.median(std,axis=0)
        medstd=np.nanmedian(np.where(f['std_err']<.20,f['std_v'],np.nan),axis=1)
        stdweak=(f['std_err'][:,k]>.35)|(f['sky_r'][:,k]<.32)
        std[stdweak,0]=median[0]+medstd[stdweak]-np.median(medstd)
        std[stdweak,1:]=median[1:]
        for i in range(30):
            xsci=wave[i,j]+std[i]@basis.T+shift[variant][i,k]
            if variant=='local':xsci+=t*f['delta_s'][i,k]
            gas=f['gas'][i,k];water=f['water'][i,k];sigma=f['sigma'][i,k]
            trans=np.interp(xsci,xs,skyfunc(gas,water,sigma))
            y,e,g=clean(a['flux'][i,j].astype(float),a['error'][i,j].astype(float))
            # Work in a common *barycentric* frame, retaining independent samples.
            x=xsci+C*np.log1p(BERV[i]/C)
            ok=g&(trans>threshold)&(abs(t)<.939)
            den=np.maximum(.2,trans)
            y/=den;e/=den
            # Remove slowly varying throughput. Re-infer the local continuum
            # from accepted pixels after the atmospheric correction.
            c=smooth(np.where(ok,y,0.),26.)/np.maximum(smooth(ok.astype(float),26.),.06)
            good=ok&(c>.35)
            den=np.maximum(.35,c)
            y=np.where(good,y/den-1.,0.)
            e=np.maximum(.005,e/den)
            good&=abs(y)<.88
            good[:2]=False;good[-2:]=False
            e=np.sqrt(e*e+(.018 if ROLE[i]=='B' else .006)**2+(.06*(1.-trans))**2)
            w=np.where(good,1./e**2,0.)
            row.append([x,y,w,trans])
        raw.append(np.array(row))
    return np.array(raw)
def compare(x,y,w,template):
    u,f,q,t=template
    use=q>0.
    h=CubicSpline(u[use],f[use])
    def cost(v):
        pred=h(x-v)
        ok=(np.interp(x-v,u,use.astype(float),left=0.,right=0.)>.90)
        a=w*ok
        r,b=project(y,a,pred)
        return a@(r*r)/a.sum()
    tt=np.arange(-1.6,1.61,.08)
    vals=[cost(v) for v in tt]
    j=int(np.argmin(vals))
    v=tt[j]
    # Finer interpolation without changing masks around the optimum.
    ok=(np.interp(x-v,u,use.astype(float),left=0.,right=0.)>.88)
    a=w*ok
    def test(z):
        r,b=project(y,a,h(x-z))
        return a@(r*r)/a.sum()
    v=minimize_scalar(test,bounds=(v-.14,v+.14),method='bounded').x
    res,b=project(y,a,h(x-v))
    return v,np.sqrt(a@(res**2)/a.sum()),b[2],int((a>0).sum())
def control(task):
    var,tag=divmod(task,2);variant=['mixed','standard','common','local'][var]
    d=processed(tag,variant)
    rows=[];shift=corrections(load_sky())
    ids=np.flatnonzero(ROLE=='A')
    for j,seg in enumerate(d):
        for x,id in enumerate(ids):
            for i in ids[x+1:]:
                v,r,b,n=compare(*seg[i,:3],seg[id])
                rows.append(dict(variant=variant,segment=j+tag*6+3,ref=E[id],epoch=E[i],v=v,rms=r,scale=b,n=n))
    write('control_%d'%task,rows)
    if task==0:
        write('offsets',[dict(id=i,role=ROLE[i],ep=E[i],n=shift['n'][i],offset=shift['common'][i,0],mad=shift['rms'][i]) for i in range(30)])
    print(variant,tag,np.median([abs(q['v']) for q in rows]))
if __name__=='__main__':control(int(sys.argv[1]))

