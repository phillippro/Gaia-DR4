"""Follow the single reported J1316 TCE through all six sectors.

All fits are diagnostics conditional on the published trial. The
pipeline discovery events are not confirmations. Retain the sign of
a flux loss and allow a flare, rotation, and curvature of the baseline.
"""
from ffi_extract import *
import hashlib
TP=OUT/'tp'
DVT=rd(OUT/'dv_ephemeris.csv')[0]
PER,T0,DEP,DUR,ING=map(lambda k:float(DVT[k]),('TPERIOD','TEPOCH','TDEPTH','TDUR','INDUR'))
def exposure(t,dt):
    # Exact exposure integral of a unit-depth trapezoid. Input in days.
    b=DUR/48.;u=ING/24.
    def cum(z):
        v=np.clip(z,-b,b)
        return .5*(np.maximum(0.,v+b)**2-np.maximum(0.,v+b-u)**2-np.maximum(0.,v-b+u)**2)/u
    return np.clip((cum(t+dt/2.)-cum(t-dt/2.))/dt,0.,1.)
def clock(sec):
    a=next(v for v in rd(OUT/'w33_downloads.csv') if v['sector']==str(sec))
    t=.5*(float(a['start'])+float(a['end']))
    n=round((t-T0)/PER)
    return n,T0+n*PER
def series(sec):
    if sec in (15,22):
        with np.load(TP/f'flux_w33_{sec}.npz')as q:
            data=q['f'];t=q['t'];dt=float(q['dt'])
        for j,tag in enumerate(('A','B','C','H','SAP','PDC')):
            yield 'TP',tag,t,np.full(len(t),dt),data[:,j],data[:,5]
    with np.load(OUT/f'pack/w33_full.npz')as h:
        def get(k):return h[f'{sec}_full_'+k].astype(float)
        t=get('t');y=get('a');dt=get('nn')*get('dt')
        f=np.c_[y,y[:,0]+y[:,2]]
        for j,name in enumerate(('A','B','C','H')):
            yield 'FFI',name,t,dt,f[:,j],f[:,3]
    with np.load(OUT/'pack/archive.npz')as z:
        for service in ('SPOC','QLP'):
            name=f'w33_{service}_{sec}_'
            if name+'t'not in z.files:continue
            t=z[name+'t'];dt=z[name+'dt']*z[name+'n'];v=z[name+'z'].astype(float)*1000.
            for j,site in enumerate(('cal','raw')):yield service,site,t,dt,v[:,j],v[:,0]
def flare(sec,goal):
    # Average observed flux near the pronounced rise, using data from
    # both sides immediately before onset for an empirical noise check.
    n,t0=clock(sec)
    with np.load(TP/f'flux_w33_{sec}.npz')as d:
        t=d['t'];x=d['f'];origin=d['origin'];ap=d['ap']
        y=d['pos'];C=int(d['C']);f=d['flux'];z=d['z']
        H=d['H'];G=d['profile'];j=int(d['nlive'])
    with np.load(TP/f'pixels_w33_{sec}.npz')as d:
        v=d['y'].reshape(len(d['t']),121).astype(float);I=np.searchsorted(t,d['t'])
        assert np.all(t[I]==d['t'])
        e=d['e'].reshape(len(I),121)
    with np.load(OUT/'w33_response.npz')as d:p=spline_filter(d[str(sec)],order=3)
    secmeta=next(r for r in rd(OUT/'archive_data.csv')if r['source']=='SPOC' and r['key']=='w33'and int(r['sector'])==sec)
    # Compare physical aperture throughput to the depth in a corrected
    # light curve. Also report a conservative pixel-centre perturbation.
    F=float(secmeta['median']);eta=float(secmeta['fraction'])
    probes=[]
    for dx in [-.08,0.,.08]:
        for dy in [-.08,0.,.08]:
            for u in [z,np.r_[z[:2],0.,0.,0.]]:
                probes.append(response(p,y[[1]]+np.array([dx,dy]),u)[ap].sum())
    B0=F*10**(-.4*(17.017-12.8677))
    depth=DEP*1.e-6*F*eta
    # An independent estimate from the catalogue T magnitude is
    # conditional on mean flux, aperture calibration, and no flares.
    d=dict(sector=sec,n=n,time=t0,pdc=F,apA=G[ap,0].sum(),apB=G[ap,1].sum(),fraction=eta,
           nominal_B=B0,fit_B=f[1],required_B=depth/G[ap,1].sum(),at_most=max(probes),
           min_required_B=depth/max(probes),need_ratio=depth/max(probes)/B0,
           missing_ppm=DEP,all_B_ppm=1.e6*B0*G[ap,1].sum()/(F*eta),fit_B_ppm=1.e6*f[1]*G[ap,1].sum()/(F*eta))
    goal.append(d)
    if sec!=15:return []
    tt=(t[I]-t0)*1440.
    out=[]
    for low,high in [(57.,67.),(55.,73.),(58.,65.),(60.,63.),(65.,85.)]:
        s=(tt>low)&(tt<high)
        bg=(tt>14.)&(tt<48.)
        delta=v[s].mean(0)-v[bg].mean(0)
        err=np.sqrt((e[s]**2).mean(0)/sum(s)+(e[bg]**2).mean(0)/sum(bg))
        noise=np.std(v[bg],axis=0,ddof=1)*np.sqrt(1./sum(s)+1./sum(bg))
        err=np.maximum(err,noise)
        for name in ('sky','motion','full'):
            # Remove unrelated field stars and allow a moving field.
            h=H[:,3:j+{'sky':3,'motion':5,'full':8}[name]]
            q=np.linalg.qr(h/err[:,None],mode='reduced')[0]
            project=lambda vec:vec-q@(q.T@vec)
            r=project(delta/err)
            def match(pos):
                m=project(response(p,np.atleast_2d(pos),z)[:,0]/err)
                flux=(m@r)/(m@m)
                return r-flux*m,flux,m
            res=least_squares(lambda pos:match(pos)[0],y[0],bounds=(y[0]-1.4,y[0]+1.4),xtol=1.e-9)
            cov=np.linalg.inv(res.jac.T@res.jac)
            pos=res.x
            gain=r@r-2.*res.cost
            row=dict(sector=sec,low=low,high=high,n=sum(s),points=sum(bg),basis=name,
                     x=pos[0],y=pos[1],se_x=np.sqrt(cov[0,0]),se_y=np.sqrt(cov[1,1]),
                     flux=match(pos)[1],gain=gain,loss=2.*res.cost,signal=np.sqrt(max(0.,gain)),
                     direct=np.sum(delta[ap]),test=np.max(abs(delta[ap].sum()-(x[I[s],4].mean()-x[I[bg],4].mean()))))
            assert row['test']<.002
            for lab,i in zip('ABC',[0,1,C]):
                a,w,m=match(y[i])
                row[lab+'_dist']=np.linalg.norm(y[i]-pos)
                row[lab+'_delta']=a@a-2.*res.cost
                row[lab+'_flux']=w
            if name=='motion'and low==57.:
                np.savez_compressed(TP/'difference_15.npz',delta=delta,sigma=err,loc=pos,pos=y[[0,1,C]],aperture=ap,
                                    z=z,model=response(p,pos[None],z)[:,0]*row['flux'],origin=origin)
            out.append(row)
    return out
def estimate(sec,t0,source,tag,t,dt,y,h,half,degree,option):
    x=t-t0
    pick=abs(x)<half
    v=x[pick];a=y[pick];exp=dt[pick]
    b=exposure(v,exp)
    keep=np.ones(len(v),bool)
    # The mask interval is defined relative to the observed 2-min
    # brightening. It is used only as a sensitivity analysis.
    if option=='mask' and sec==15:keep&=~((v*1440.>51.)&(v*1440.<155.))
    if keep.sum()<8 or sum(b[keep])<1.8:return
    if (sum((v<-.052)&keep)<2 or sum((v>.052)&keep)<2):return
    X=np.polynomial.legendre.legvander(v/half,degree)
    if option=='flare'and sec==15:
        tm=v*1440.
        # Empirical rise and a two-scale post-flare tail. Replace the
        # exposure by evenly spaced sub-exposures for long cadences.
        tm=tm[:,None]+(np.arange(60.)-29.5)*exp[:,None]*24.
        for life in (4.5,19.,70.):
            z=tm-60.5
            s=np.where(z<0.,np.exp(-.5*(np.minimum(z,0.)/3.4)**2),np.exp(-np.maximum(z,0.)/life))
            X=np.column_stack([X,s.mean(1)])
    if option=='rotation':
        phase=2.*np.pi*v/1.03011357534
        X=np.column_stack([X,np.cos(phase),np.sin(phase),np.cos(2*phase),np.sin(2*phase)])
    U=np.column_stack([X,-b])
    ok=np.flatnonzero(keep);M=U[ok]
    if np.linalg.matrix_rank(M)<M.shape[1]or len(ok)<M.shape[1]+4:return
    w=np.ones(len(ok))
    for ii in range(6 if option!='plain' else 1):
        A=M.T*w
        B=np.linalg.solve(A@M,A)
        beta=B@a[ok]
        e=a[ok]-M@beta
        sd=mad(e)
        w=np.minimum(1.,3.*sd/np.maximum(abs(e),1.e-10))
    # Diagnostics from this linearized fit conditional on the mask
    # and robust weights. Include block-residual standard errors.
    c=B[-1]
    f=(c*e)**2
    white=sd*np.linalg.norm(c)
    def bloc(m):
        q=np.floor(v[ok]*1440./m).astype(int)
        u=np.unique(q,return_inverse=True)[1]
        z=np.bincount(u,c*e)
        return np.sqrt(sum(z*z))
    f0=abs(v)<DUR/48.
    side=(abs(v)>.065)&(abs(v)<.25)
    fixed=(np.mean(a[side])-np.mean(a[f0]))if side.any()else ''
    mid=(np.median(a[side])-np.median(a[f0]))if side.any()else ''
    return dict(sector=sec,number=clock(sec)[0],time=t0,source=source,site=tag,half=half,degree=degree,mode=option,
                n=len(ok),inside=sum((b[ok]>.1)),minutes=b[ok]@exp[ok]*1440.,scatter=sd,
                depth=beta[-1],white=white,err15=bloc(15.),err45=bloc(45.),fixed=fixed,median=mid,
                leverage=max(abs(c)),model_check=np.max(abs(B@M-np.eye(len(beta)))))
def run():
    fits=[];coverage=[];ap=[];fl=[]
    for s in (15,22,48,49,75,76):
        n,t0=clock(s)
        if s in (15,22):fl+=flare(s,ap)
        for src,tag,t,dt,y,h in series(s):
            v=exposure(t-t0,dt)
            coverage.append(dict(sector=s,number=n,time=t0,source=src,site=tag,first=t[0],last=t[-1],
                                 nearest=min(abs(t-t0)),n=sum(v>.1),minutes=v@dt*1440.))
            for h1,p,opt in [(.25,0,'plain'),(.25,1,'robust'),(.25,2,'robust'),(.36,2,'robust'),(.5,3,'robust'),(.65,1,'rotation'),
                             (.25,2,'mask'),(.25,2,'flare'),(.5,3,'flare')]:
                if opt in ('mask','flare') and s!=15:continue
                a=estimate(s,t0,src,tag,t,dt,y,h,h1,p,opt)
                if a is not None:fits.append(a)
    save(OUT/'dv_throughput.csv',ap)
    save(OUT/'dv_coverage.csv',coverage)
    save(OUT/'dv_depths.csv',fits)
    save(OUT/'dv_flare.csv',fl)
    print(len(fits),len(coverage),len(fl),ap,flush=True)
if __name__=='__main__':run()
