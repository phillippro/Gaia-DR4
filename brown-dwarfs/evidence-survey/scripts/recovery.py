"""Blind, calibrated two-stage recovery with simultaneous local nuisance projection.
The screen is deliberately separate from the much more costly Bayesian model fits.
"""
from draws import *
from scipy.linalg import orth
from scipy.optimize import least_squares
from scipy.stats import norm
import time
from refine_star import refine,extrapolate,derivative_check
PERIODS=np.array([20.,50.,100.,171.4,277.59,600.,900.])
MASSES=np.array([.05,.10,.20,.30,.50,.75,1.,1.5,2.,3.,5.,7.])
SCHEDULES=[('current',None,None,'two'),('sky100',.1,None,'two'),('rv100',None,100.,'two'),
    ('pair300',.3,300.,'two'),('pair100',.1,100.,'two'),('dense100',.1,100.,'one')]
def basis(A):
    n=np.linalg.norm(A,axis=0)
    return orth(A[:,n>1.e-12]/n[n>1.e-12],rcond=2.e-9)
def residualize(W,A):
    U=basis(W@A)
    return W-U@(U.T@W),np.einsum('ij,ij->i',U,U)
def setup_model(k,testing=False,data=None,folders=('main','slice')):
    from condition import reference_noise
    m=Model(k,data=data);u=12 if m.known else 6
    if testing:s=reference_noise(m)
    else:
        x,M,w,z,_,_=load(k,0,folders,minruns=2)
        s=np.array([quant(col,w,.5) for col in x[:,m.nw:].T])
    W,_=m.whiten(s)
    def resid(x):
        try:r=m.predict(x)[0]-m.y
        except ValueError:return np.full(len(W)+1,1.e6)
        return np.r_[W@r,(x[u]-m.d['ma'])/m.d['sma']]
    f=least_squares(resid,m.w0,x_scale='jac',max_nfev=700)
    assert f.success
    x=f.x
    J=derivative(lambda x:m.predict(x)[0],x)
    A=np.c_[J,m.A]
    A=np.vstack([A,np.eye(len(A.T))[u]])
    C=block_diag(m.covariance(s),np.array([[float(m.d['sma'])**2]]))
    # The row with a missing coordinate is omitted by assigning zero information.
    keep=np.r_[m.keep,True];K=chol(C[np.ix_(keep,keep)])
    W=np.zeros_like(C);W[np.ix_(keep,keep)]=K
    y=np.r_[m.y-m.predict(x)[0],m.d['ma']-x[u]]
    H,leverage=residualize(W,A);rw=H@y
    np.testing.assert_allclose(rw@rw,f.fun@f.fun,rtol=1.e-7)
    comps=m.predict(x)[1]
    return dict(m=m,x=x,s=s,C=C,A=A,W=W,y=y,rw=rw,leverage=leverage,meta=comps)
def derivative(fn,x):
    steps=1.e-6*np.maximum(1.,abs(x))
    return np.column_stack([(fn(x+u)-fn(x-u))/(2*h) for u,h in zip(np.diag(steps),steps)])
def ids(m):
    # AL visits are grouped in four-day blocks, Hip separately. Keep east and north together.
    d=m.d;g1=m.group
    g2=np.cumsum(np.r_[0,abs(np.diff(d['tg'][m.ng:]))>4])
    g3=np.cumsum(np.r_[0,(np.diff(d['tr'])>5.)|(np.diff(d['ii'])!=0)])
    img=np.unique(np.floor(d['ti']+.5),return_inverse=True)[1]
    groups=[np.repeat(img,2),g1,g2,g3,np.zeros(1,int)]
    return np.concatenate([g+x for g,x in zip(groups,np.cumsum([0]+[v.max()+1 for v in groups]))]).astype(int)
def dispersion(x,axis=1):
    return np.einsum('ij,ij->i',x,x)
def trial_grid(t,sparse):
    n=max(300,int(np.ceil((.1-.001)*np.ptp(t)*3.)))
    if sparse:n=192
    return np.linspace(.001,.1,n+1)
def scan(F,Y,template,chunk=96):
    # template(f) is an array of shape (n_freq, n_channels, n_coefficients).
    # Use BLAS in float32 only for the large bank/data product.
    score=np.full(len(Y),-1.);where=np.zeros(len(Y),int)
    Y=np.ascontiguousarray(Y,dtype='f')
    for lo in range(0,len(F),chunk):
        f=F[lo:lo+chunk];Q=template(f)
        n,u,v=Q.shape
        T=np.ascontiguousarray(Q.transpose(0,2,1).reshape(n*v,u),dtype='f')
        for l in range(0,len(Y),3072):
            b=slice(l,min(l+3072,len(Y)))
            V=(Y[b]@T.T).reshape(len(Y[b]),n,v)
            a=np.einsum('ijh,ijh->ij',V,V)
            ix=a.argmax(1);mx=a[np.arange(len(ix)),ix]
            take=mx>score[b];score[b][take]=mx[take];where[b][take]=ix[take]+lo
    return score,where
def wave(t,f,ref):
    phi=2*np.pi*f[:,None]*(t[None,:]-ref)
    return np.stack([np.cos(phi),np.sin(phi)],-1)
def images(coords,na):
    D=np.zeros((*coords.shape[:1],2*coords.shape[1],na))
    D[:,0::2,:2]=coords;D[:,1::2,2:4]=coords
    return D
def rawstar(m,f):
    n=len(f);d=m.d
    T=np.zeros((n,m.N+1,6))
    T[:,m.icol]=images(wave(d['ti'],f,m.ref),6)
    W=wave(d['tg'],f,m.ref)
    T[:,m.acol,:2]=-W*d['s'][None,:,None]
    T[:,m.acol,2:4]=-W*d['c'][None,:,None]
    T[:,2*m.ni+len(d['tg']):-1,4:]=-wave(d['tr'],f,m.ref)
    return T
def make_planets(z,rng,n):
    m=z['m'];d=m.d;x=z['x'];ma=x[12 if m.known else 6]
    p=np.exp(rng.uniform(np.log(10.),np.log(1000.),n))
    a=np.exp(rng.uniform(np.log(.03),np.log(13.),n))
    o=orbits(rng,n,p,a)
    r=np.zeros((n,m.N+1))
    for b in range(0,n,512):
        u=slice(b,b+512)
        t=np.r_[d['ti'],d['tg'],d['tr']]
        y=additional(t-m.ref,o[u],ma,x[-1],True)
        r[u,m.icol]=y[:,:m.ni,:2].reshape(len(y),-1)
        r[u,m.acol]=-np.einsum('ijk,jk->ij',y[:,m.ni:-m.nr,:2],d['H'][:,:2])
        r[u,-1-m.nr:-1]=-y[:,-m.nr:,2]
    return r,p,a,o
def orbits(rng,n,p,mass):
    return np.column_stack([np.log(p),np.log(mass),rng.uniform(0.,.8,n),rng.uniform(-1.,1.,n),rng.uniform(0.,2*np.pi,(n,3))])
def conservative(v,p=.99):
    return np.sort(v)[min(len(v)-1,int(np.ceil((len(v)+1)*p))-1)]
def star_search(z,Y,N,small):
    m=z['m'];d=m.d
    sel=np.r_[~np.repeat(d['bb'],2),np.ones(m.N-2*m.ni+1,bool)]
    sel&=np.r_[m.keep,True]
    # Use only A-side data to choose the stellar period. No B-sensitive rows enter.
    W=chol(z['C'][np.ix_(sel,sel)])
    H,_=residualize(W,z['A'][sel]);HA=np.zeros((len(W),m.N+1));HA[:,sel]=H
    assert not HA[:,:2*m.ni][:,np.repeat(d['bb'],2)].any()
    F=trial_grid(np.r_[d['tg'],d['tr']],small)
    hY=Y@HA.T
    def template(f):
        b=rawstar(m,f)[:,sel]
        U=np.matmul(H,b)
        return np.linalg.qr(U)[0]
    power,ii=scan(F,hY,template,chunk=48)
    cut=max(conservative(power[:N//2]),conservative(power[N:N+N//2]))
    # First refine the peak, then fit eccentric orbits only to A-side rows.
    remaining=np.zeros(len(Y));extra=np.zeros((len(Y),3));coef=np.zeros((len(Y),6))
    result=Y.copy();period=np.zeros(len(Y));target=np.flatnonzero(power>cut)
    x=z['x'];mass=x[12 if m.known else 6]
    for lo in range(0,len(target),112):
        ids=target[lo:lo+112];w=hY[ids];f=F[ii[ids]].copy()
        def value(fr):
            T=template(fr);q=np.einsum('ijk,ij->ik',T,w)
            return dispersion(q)
        base=value(f)
        for h in (.65,.22,.065):
            df=h*(F[1]-F[0]);u=value(f+df);v=value(f-df)
            add=df*np.clip(.5*(u-v)/np.maximum(1.e-8,2*base-u-v),-1.,1.)
            trial=np.clip(f+add,F[0],F[-1]);test=value(trial)
            b=test>base;f[b]=trial[b];base[b]=test[b]
        cap=x[-1]*13./MJ*mass**(-2/3)
        pars,a,fit=refine(m,HA,w,f,cap,small)
        result[ids]-=fit
        extra[ids]=pars;coef[ids]=a
        period[ids]=1./pars[:,0]
    remaining=dispersion(result@HA.T)
    # A lack-of-fit veto is fixed by held-out null distributions, independent of B.
    chi_cut=max(conservative(remaining[:N//2],.995),conservative(remaining[N:N+N//2],.995))
    veto=remaining>chi_cut
    return result,period,power,float(cut),len(F),extra,coef,remaining,float(chi_cut),veto

def filter_B(z,schedule,small=False):
    name,sky,rv,mode=schedule
    m=z['m'];x=z['x'];d=m.d
    t=cadence(m.k,mode)
    if not sky and not rv:t=t[:0]
    def new_data(p):
        rel,A,B=predict(m,p,'',t)
        return np.r_[rel[:,:2].ravel() if sky else [],B[:,2] if rv else []]
    W=z['W'];A=z['A']
    if len(t):
        Dn=derivative(new_data,x)
        L=np.zeros((len(Dn),A.shape[1]));L[:,:m.nw]=Dn
        grouping=np.ones((len(t),1))
        if mode.startswith('blocks:'):
            key=mode.split(':',1)[1]
            s=[q['season'] for q in csv.DictReader(open(D/'inputs'/z.get('calendar','campaigns.csv'))) if q['hd']==m.k and q['mode']==key]
            assert len(s)==len(t)
            labels,indices=np.unique(s,return_inverse=True)
            grouping=np.eye(len(labels))[indices]
        ii=np.kron(grouping,np.eye(2)) if sky else np.empty((0,0))
        rr=grouping if rv else np.empty((0,0))
        E=block_diag(ii,rr)
        A=np.block([[A,np.zeros((len(A),E.shape[1]))],[L,E]])
        dn=np.r_[np.full(len(t)*2,sky) if sky else [],np.full(len(t),rv) if rv else []]
        W=block_diag(W,np.diag(1./dn))
    else:dn=np.zeros(0)
    H,_=residualize(W,A)
    select=np.flatnonzero(np.repeat(d['bb'],2)&d['keep'])
    cols=np.r_[select,np.arange(m.N+1,len(W))]
    U=basis(H[:,cols])
    # Orthogonal coordinates of the B signal space include the covariance with star and orbit data.
    F=U.T@H;B=F[:,cols]
    test=F@block_diag(z['C'],np.diag(dn*dn))@F.T
    np.testing.assert_allclose(test,np.eye(len(F)),atol=1.e-6)
    assert np.max(abs(F@A))<.01
    be=d['bb'];keep=d['keep'][np.repeat(be,2)]
    timg=np.r_[d['ti'][be],t if sky else []]
    tr=t if rv else []
    grid=trial_grid(np.r_[timg,tr],small)
    L=np.r_[keep,np.ones(len(t)*2 if sky else 0,bool)]
    def bank(f):
        Z=images(wave(timg,f,m.ref),6 if rv else 4)[:,L]
        if rv:
            p=np.zeros((len(f),len(t),6))
            p[:,:,4:]=wave(t,f,m.ref)
            Z=np.concatenate([Z,p],axis=1)
        Y=B@Z
        Y/=np.maximum(np.linalg.norm(Y,axis=1,keepdims=True),1.e-15)
        Q,R=np.linalg.qr(Y)
        diag=abs(np.diagonal(R,axis1=1,axis2=2))
        Q*=np.where(diag[:,None,:]>1.e-8,1.,0.)
        return Q
    def injection(extra):
        raw=additional(timg-m.ref,extra,z['meta'][5]/MJ,x[-1],False)
        design=raw[:,:,:2].reshape(len(extra),-1)[:,L]
        if rv:design=np.c_[design,additional(t-m.ref,extra,z['meta'][5]/MJ,x[-1],False)[:,:,2]]
        return design@B.T
    def future(raw,stellar_residual):
        n=len(t);b=raw.shape[1]//3*2
        u=np.c_[raw[:,:2*n]*sky+stellar_residual if sky else np.empty((len(raw),0)),
                raw[:,b:b+n]*rv if rv else np.empty((len(raw),0))]
        return u@F[:,m.N+1:].T
    return F[:,:m.N+1],bank,grid,injection,future
def run(k,N=8192,n=512,small=False,prefix='',seed=921511,z=None):
    start=time.time();rng=np.random.default_rng(seed+int(k))
    if z is None:z=setup_model(k,testing=small)
    m=z['m'];mb=z['meta'][5]
    ns=len(PERIODS);nm=len(MASSES);nall=N+ns*n
    C=np.linalg.cholesky(z['C']);G=rng.standard_normal((nall,m.N+1))@C.T
    tag=ids(m);assert len(tag)==m.N+1
    wild=(2*rng.integers(0,2,size=(N,tag.max()+1),dtype=np.int16)-1)[:,tag]
    v=wild*z['rw']/np.sqrt(np.maximum(1.-z['leverage'],.05))
    v[:,-1]=rng.standard_normal(N);emp=v@C.T
    planet,fp,mp,true_orbit=make_planets(z,rng,nall)
    derivative_check(m)
    # Matched noise, independent phases. Four held-out null populations.
    # Separate injection rows for present/absent stellar planets across the mass grid.
    Y=np.vstack([G[:N],emp,G[:N]+planet[:N],emp+planet[:N],z['y'],G[N:],G[N:]+planet[N:]])
    del G,v,emp,planet,wild
    print(k,'recovery data',Y.shape,'elapsed',int(time.time()-start),flush=True)
    star,phat,power,ca,nf,extra,coef,rem,chi_cut,veto=star_search(z,Y,N,small)
    # Include A's actual motion and its estimated residual at every NEW relative visit.
    forecasts={}
    for mode in dict.fromkeys(v[3] for v in SCHEDULES):
        times=cadence(k,mode)-m.ref
        sig=additional(times,true_orbit,z['meta'][4],z['x'][-1],True)[:,:,:2].reshape(nall,-1)
        new=np.zeros((len(Y),len(times)*2))
        new[2*N:4*N]=np.tile(sig[:N],(2,1));new[-ns*n:]=sig[N:]
        new-=extrapolate(times,extra,coef)
        forecasts[mode]=new
        test_t=m.d['ti']-m.ref
        assert np.allclose(extrapolate(test_t,extra,coef),Y[:,m.icol]-star[:,m.icol],atol=1.e-6)
    del Y
    print(k,'star',ca,nf,'elapsed',int(time.time()-start),flush=True)
    names=['Gaussian','grouped','planet','grouped_planet']
    p0=PERIODS.repeat(n)
    O=orbits(rng,len(p0),p0,np.full(len(p0),1./mb))
    # Relative visits use a common new zero point in each axis. RV has one new zero point.
    count=max(r.shape[1]//2 for r in forecasts.values())*3
    rand0=rng.normal(size=(N,count));rand1=rng.normal(size=(ns*n,count))
    rnd=np.vstack([np.tile(rand0,(4,1)),np.zeros((1,count)),rand1,rand1])
    results=[];checks=[];planes=[]
    rho=z['meta'][0]*(1-z['meta'][1])
    hill=.4*rho*np.cbrt((mb/MJ)/(3.*(z['meta'][4]+z['meta'][6]/MJ)))
    tail=4*N+1
    userow=dict(hd=k,n_Alines=nf,n0=N//2,n_inj=n,alpha=.01,star_threshold=ca,n_groups=int(tag.max()+1),
        star_score=power[4*N],star_peak=phat[4*N],chi_limit=chi_cut,obs_chi=rem[4*N],obs_veto=int(veto[4*N]),m_B=mb,hill_au=hill)
    for cfg in SCHEDULES:
        F,bank,grid,inject,future=filter_B(z,cfg,small)
        base=star@F.T+future(rnd,forecasts[cfg[3]])
        shift=inject(O)
        out,ids0=scan(grid,base[:tail],bank,chunk=104)
        # Separate threshold tuning and evaluation draws. Use the largest training threshold.
        rawout=out.copy();out[veto[:tail]]=-1.
        cuts=[conservative(out[j*N:j*N+N//2]) for j in range(4)]
        cut=max(cuts)
        common=dict(userow,schedule=cfg[0],n_Blines=len(grid),rank=len(F),threshold=cut)
        for i,s in enumerate(names):
            held=slice(i*N+N//2,(i+1)*N)
            b=out[held]>cut;a=phat[held]>0.
            q=dict(common,catalog=s,own_threshold=cuts[i],blocked=veto[held].mean(),B_raw_false=(rawout[held]>cut).mean(),A_detect=a.mean(),B_false=b.mean(),B_false_count=int(b.sum()),
                B_false_gaussian_cut=(out[held]>cuts[0]).mean(),Aonly=(a&~b).mean(),Bonly=(b&~a).mean(),both=(a&b).mean(),
                recovery_A=np.mean(abs(phat[held]/fp[N//2:N]-1.)<.10) if i>=2 else '')
            if cfg[0]=='current':
                q.update(observed_score=rawout[4*N],observed_peak=1./grid[ids0[4*N]],
                    p_observed=(1.+np.sum(out[held]>=out[4*N]))/(N//2+1))
            checks.append(q)
        for a in range(2):
            be=tail+a*ns*n
            idx=slice(be,be+ns*n);B=base[idx]
            Y=(B[None,:,:]+MASSES[:,None,None]*shift[None,:,:]).reshape(nm*len(B),-1)
            score,ids1=scan(grid,Y,bank,chunk=128)
            score=score.reshape(nm,ns,n);pred=1./grid[ids1].reshape(nm,ns,n)
            for j,p in enumerate(PERIODS):
                chosen=slice(j*n,(j+1)*n)
                e=O[chosen,2];so=np.sqrt(1.-O[chosen,3]**2)
                safe=np.cbrt(mb/MJ*(p/YR)**2)*(1.+e)<=hill
                a_ok=(phat[idx][chosen]>0.)
                for i,mass in enumerate(MASSES):
                    r=score[i,j];meas=pred[i,j]
                    mask=~veto[idx][chosen]
                    b=(r>cut)&mask;g=(r>cuts[0])&mask;periodok=abs(meas/p-1.)<.10
                    row=dict(hd=k,schedule=cfg[0],planet=a,p=p,m=mass,n=n,q=mass/(mb-mass),hill_fraction=safe.mean(),
                        unvetoed=int(mask.sum()),stable_n=int(safe.sum()),detected=int(b.sum()),recovered=int((b&periodok).sum()),detect=b.mean(),
                        recover=(b&periodok).mean(),only_B=(b&~a_ok).mean(),both=(b&a_ok).mean(),A_seen=a_ok.mean(),
                        incl_face=b[so<.5].mean() if (so<.5).any() else '',incl_edge=b[so>.9].mean() if (so>.9).any() else '',
                        ecc_low=b[e<.25].mean() if (e<.25).any() else '',ecc_high=b[e>.55].mean() if (e>.55).any() else '',
                        detect_nominal=g.mean(),recover_nominal=(g&periodok).mean(),p_median=np.median(meas),
                        stable_detect=b[safe].mean() if safe.any() else '',stable_recover=(b&periodok)[safe].mean() if safe.any() else '')
                    results.append(row)
        print(k,cfg[0],'rank',len(F),'threshold',np.round(cuts,2),'elapsed',int(time.time()-start),flush=True)
    folder='test_' if small else prefix
    write(folder+'recovery_'+k,results);write(folder+'checks_'+k,checks)
if __name__=='__main__':
    import sys
    run(IDS[int(sys.argv[1])],*([128,12,True] if len(sys.argv)>2 else []))

