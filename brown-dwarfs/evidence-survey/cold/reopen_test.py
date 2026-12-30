"""Independent high-sky visits at the J1316 box ephemeris.

Train on sky and stellar channels outside all candidate masks.
For every matched control remove the entire test interval as well.
Analytic linear transfer checks include both image and time nuisance
projections. No ranking here accounts for the original period search.
"""
from dip_validate import explicit
from dip_external import *
from scipy.interpolate import BSpline
from scipy.linalg import solve
from itertools import product
from types import SimpleNamespace
import time,os,sys
R=U/'reopen';SECT=(15,22,48,49,75,76)
BASIS=['joint','stellar','outer','point','stiff','quiet']
SITES=['A','B','C','D','N','Bboth','Dboth','Bsmall','Dsmall','Bcurve','Dcurve']
SHAPES=['box','circular','slow','long']
def options():return list(product(SECT,BASIS))
def get(s):
    with np.load(R/f'use_{s}.npz')as f:
        d=SimpleNamespace(t=f['t'],dt=float(f['dt']),o=f['original'],q=f['quiet'],
                x=f['X'].astype(float),y=f['Y'].astype(float),mon=f['monitor'].astype(float))
    assert d.x.shape==(len(d.t),23) and d.y.shape==(len(d.t),11)
    return d
def design(a,mode):
    t=a.t
    knots=np.r_[[t[0]]*4,np.arange(t[0]+2.4,t[-1]-1.3,2.4),[t[-1]]*4]
    T=BSpline(knots,np.eye(len(knots)-4),3)(t)
    Z=[]
    for p,n in [(1.0302603352086,4),(.26681877991595415,1),(.545861608711826,1)]:
        for j in range(1,n+1):
            s=2.*np.pi*j*(t-2500.)/p;Z+= [np.cos(s),np.sin(s)]
    for i in np.flatnonzero(np.diff(t)>.42):
        if min(i+1,len(t)-1-i)>26:Z.append((t>t[i]).astype(float))
    X=np.column_stack([T]+Z)
    base=X.shape[1]
    if mode!='stellar':
        z={'point':a.x[:,:11],'outer':a.x[:,11:]}.get(mode,a.x)
        z=z-np.median(z[a.q],axis=0)
        # Keep high sky observations. Use a weighted ridge penalty
        # whose scale follows the weighted *rms* of each column.
        X=np.c_[X,z]
    level,blank,sky,err=a.mon.T
    f=err/np.median(err[a.o])
    assert min(f)>.05
    if mode=='quiet':
        f=f*np.sqrt(1.+.15*(np.maximum(0.,blank-1.))**2)
    w=1./f**2
    d=(X[a.q]**2).T@w[a.q]
    X=X/np.sqrt(np.maximum(d,1.e-9))
    G=X[a.q].T*w[a.q]
    ridge=np.diag(np.r_[np.full(base,.0002),np.full(X.shape[1]-base,.10 if mode!='stiff'else 2.)])
    A=G@X[a.q];D=G@a.y[a.q]
    return X,A,D,ridge,w
def profiles(t,dt,period=P14,width=W14):
    # Unit depth is the central value, independent of duration.
    box=np.clip((width/2.+.5*dt-abs(t))/dt,0.,1.)
    a=(1.2668653e8*50.*(period*86400./(2.*np.pi))**2)**(1./3.)/71492.
    d=np.full_like(t,dt);col=[box]
    for e,b in [(0.,0.),(.69,0.),(.85,.32)]:
        x,h,l=explicit(t,d,e,period,a,b,.2,14)
        col.append(x/.04)
    return np.column_stack(col)
def fit(a,mat,t0,b,k,strict=False,control=False,min_information=1.e-5):
    # Strict is used for the new controls only. The observed comparisons
    # retain partial windows and report their coverage explicitly.
    l,h=np.searchsorted(a.t,[t0-b,t0+b])
    if h-l<k+6:return
    X,A,D,Rg,w=mat
    t=a.t[l:h]-t0;u=t/b
    old=a.o[l:h];data=a.y[l:h];W=w[l:h]
    pre=sum(t<-.1)*a.dt;post=sum(t>.1)*a.dt
    T=np.column_stack([u**i for i in range(k+1)])
    x=X[l:h]
    period,width=getattr(a,'template',(P14,W14))
    S=profiles(t,a.dt,period,width)
    cover=S[:,0].sum()*a.dt/width
    orig=S[old,0].sum()*a.dt/width
    if cover<.20 or min(pre,post)<.06:return
    if strict and (cover<.74 or min(pre,post)<.22*b):return
    # For variable exposure errors, fit the baseline and template in
    # the same weighted coordinates. Derive the flux-loss operator.
    H=T.T*W
    T0=H@T
    if np.linalg.cond(T0)>1.e7:return
    wave=S-T@np.linalg.solve(T0,H@S)
    nm=(wave*W[:,None]*wave).sum(0)
    ok=nm>min_information
    if not any(ok):return
    coef=-(wave.T*W)/np.where(ok,nm,1.)[:,None]
    q=a.q[l:h];p=x[q]
    A0=A-(p.T*W[q])@p
    D0=D-(p.T*W[q])@data[q]
    if control:
        g=solve(A0+Rg,(coef@x).T,assume_a='pos',check_finite=False)
        values=coef@data-g.T@D0
    else:
        sol=solve(A0+Rg,np.column_stack([D0,(coef@x).T]),assume_a='pos',check_finite=False)
        g=sol[:,len(SITES):];beta=sol[:,:len(SITES)]
        resid=data-x@beta
        values=coef@resid
    norm=1./np.where(ok,nm,1.)+np.sum(g*(A0@g),axis=0)
    assert min(norm)>0
    ref=a.mon[l:h,2];use=S[:,0]>0.
    r=SimpleNamespace(pre=pre,post=post,obs=sum(use),old=sum(use&old),loss=values,
        sig=np.sqrt(norm),valid=ok,coverage=cover,base=orig,sky=np.median(ref[use]),noise=np.median(W[use]**(-.5)))
    if control:return r
    # Dynamic operator check for a loss of 1 e/s on B in every extraction.
    # The control channels have zero signal. Off-window trend fitting
    # must preserve the template on the target in the test window.
    hit=np.array([float(q.startswith('B'))for q in SITES])
    keep=a.q.copy();keep[l:h]=False
    yy=X[keep]@g
    shift=(yy.T*w[keep])
    test=np.max(abs(values-(coef@data-shift@a.y[keep])))
    test=max(test,np.max(abs(norm[ok]-(coef[ok]**2/W).sum(1)-(shift[ok]**2/w[keep]).sum(1))))
    white=np.zeros_like(values)
    for j in np.flatnonzero(ok):
        vec=coef[j]@(data-S[:,j,None]*hit)-shift[j]@a.y[keep]
        test=max(test,max(abs(vec-values[j]-hit)))
        model=np.c_[T,-S[:,j]]
        B=np.linalg.lstsq(model*W[:,None]**.5,resid*W[:,None]**.5,rcond=None)[0]
        test=max(test,max(abs(B[-1]-values[j])))
        white[j]=np.sqrt(((resid-model@B)**2).T@W/(len(W)-k-2))*r.sig[j]
    assert test<2.e-5,test
    r.check=test;r.white=white
    r.t=t;r.S=S;r.W=W;r.data=resid
    return r
def regress(m,v):
    # Empirical subtraction of correlated variability in neighbouring
    # light curves, after normalizing by the predicted shot noise.
    C=v-np.median(v,axis=0)
    scale=np.maximum(1.e-6,np.std(C,axis=0))
    Z=C/scale
    b=m-np.median(m)
    reg=np.linalg.solve(Z.T@Z+np.eye(len(scale))*len(Z)*.05,Z.T@b)/scale
    return reg
def go(tag,id0,clock=None):
    start=time.perf_counter()
    s,mode=options()[id0];a=get(s);t=a.t
    if clock is None:
        events=[r for r in rd(R/f'mask_{s}.csv')if r['name']=='box']
        assert len(events)==2
    else:
        p,e,w=clock
        a.template=(p,w)
        phase=(t-e+p/2.)%p-p/2.
        a.q&=abs(phase)>.32
        events=[dict(centre=e+j*p,cycle=j)for j in range(int(np.floor((t[0]-e)/p)),int(np.ceil((t[-1]-e)/p))+1)
            if np.min(abs(t-e-j*p))<.5*(w+a.dt)]
        assert events
    mat=design(a,mode)
    bad=t[~a.q]
    rows=[];ctrl=[];terms=[]
    for baseline,b,p in [('line',.52,1),('curve',.64,2)]:
        centres=np.arange(t[0],t[-1],1./32.)
        ps=[];dates=[]
        for c0 in centres:
            if min(abs(bad-c0))<b:continue
            q=fit(a,mat,c0,b,p,True,True)
            if q is not None and all(q.valid):
                ps.append(q);dates.append(c0)
        assert len(ps)>55,(len(ps),s,mode)
        vals=np.stack([q.loss/q.sig[:,None]for q in ps])
        factors=np.stack([q.sig for q in ps])
        for r in events:
            centre=float(r['centre']);cycle=int(r['cycle'])
            obs=fit(a,mat,centre,b,p)
            if obs is None:
                print('low support',s,mode,cycle,baseline,flush=True)
                continue
            label=dict(sector=s,mode=mode,baseline=baseline,cycle=cycle,centre=centre,frames=obs.obs,old=obs.old,
                 used=obs.coverage,discovery=obs.base,before=obs.pre*24.,after=obs.post*24.,injection=obs.check,
                 sky=obs.sky,noise=obs.noise,controls=len(ps))
            targets=[('B',1,3),('D',3,1),('N',4,3),('A',0,3),('Bboth',5,6),('Bsmall',7,8),('Bcurve',9,10)]
            for j,name in enumerate(SHAPES):
                if not obs.valid[j]:continue
                yy=vals[:,j]
                for site,ii,jj in targets:
                    pairs=[('raw',[])]
                    if site in ('B','D','Bboth','Bsmall','Bcurve'):pairs.append(('other',[jj]))
                    if site=='B':pairs.append(('field',[0,2,3]))
                    for cond,nuis in pairs:
                        y=yy[:,ii];z=obs.loss[j,ii];st=obs.sig[j]
                        slope=0.;offset=0.;scatter=obs.white[j,ii]
                        if nuis:
                            beta=regress(y,yy[:,nuis])
                            slope=beta[-1];offset=obs.loss[j,nuis]@beta
                            y=y-yy[:,nuis]@beta;z-=offset
                            # Propagate covariance in conditional white
                            # noise using a direct refit to the contrast.
                            x=obs.data[:,ii]-obs.data[:,nuis]@beta
                            xx=obs.t/b
                            T0=np.column_stack([xx**m for m in range(p+1)]+[-obs.S[:,j]])
                            sw=obs.W**.5
                            coef=np.linalg.lstsq(T0*sw[:,None],x*sw,rcond=None)[0]
                            assert abs(coef[-1]-z)<1.e-6
                            scatter=np.sqrt(np.sum(obs.W*(x-T0@coef)**2)/(len(x)-p-2))*st
                        mu=np.median(y);std=np.std(y)
                        rms=np.sqrt(np.mean((y-mu)**2))
                        val=z-mu*st
                        power=max(scatter,rms*st)
                        s0=np.array([u.noise for u in ps]);similar=np.nonzero(abs(np.log(s0/obs.noise))<.23)[0]
                        spec=dict(**label,shape=name,site=site,condition=cond,contrast=slope,subtracted=offset,
                                    transfer=st,raw=obs.loss[j,ii],median=mu*st,loss=val,sigma=power,white=scatter,
                                    snr=val/power,control_rms=rms*st,tail=np.mean(y*st>=z),similar=len(similar),
                                    comparable=np.std(y[similar])*st if len(similar)>5 else '',
                                    corr=np.corrcoef(yy[:,ii],yy[:,jj])[0,1])
                        rows.append(spec)
                if baseline=='line':
                    for i,v in enumerate(ps):
                        if r!=events[0]:continue
                        ctrl.append(dict(sector=s,mode=mode,shape=name,c=dates[i],transfer=factors[i,j],sky=v.sky,
                                   noise=v.noise,B=yy[i,1],D=yy[i,3],A=yy[i,0],C=yy[i,2],N=yy[i,4]))
    root=R/tag;root.mkdir(exist_ok=True,parents=True)
    save(root/f'events_{id0}.csv',rows)
    if ctrl:save(root/f'control_{id0}.csv',ctrl)
    print(s,mode,len(rows),max(r['injection']for r in rows),time.perf_counter()-start)
if __name__=='__main__':go(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
