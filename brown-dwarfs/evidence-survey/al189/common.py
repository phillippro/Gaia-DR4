"""Condition AL 189 on a field solution from other sources, with no AL 189 data in calibration.
All offsets refer to projected mas on the B transits. Control noise scales are plug-in
estimates from independent no-period fits, fixed across field models.
"""
from fit import *
from collections import defaultdict
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline
F=P/'field'/os.environ.get('AL_SAMPLE','')
def load(mode):
    meta={r['source_id']:r for r in read(F/'sample.csv') if r['mode']==mode}
    ids=[k for k,r in meta.items() if r['target']=='1'];assert len(ids)==1
    a=defaultdict(list)
    for r in read(F/'measurements.csv'):
        if r['mode']==mode:a[r['source_id']].append(r)
    z={r['source_id']:r for f in sorted(F.glob('filtered_[0-9][0-9].csv')) for r in read(f) if r['mode']==mode}
    t=ids[0]
    return a[t],[(a[j],meta[j],z[j]) for j in sorted(z) if j!=t and meta[j]['near']=='1']
def setup(row,J):
    t,u,v,c,y,pf,s=[col(row,k) for k in ('day','u','v','colour','y','pf','scaled')]
    dt=(t-EPOCH)/YEAR;psi=np.arctan2(u,v)
    X=np.column_stack([u,v,u*dt,v*dt,c,pf])
    d=np.diag(s*s)+sum(np.cos(k*(psi[:,None]-psi)) for k in [3.,5.])
    gr=groups(t);g=.65*np.eye(len(t))+.35*(gr[:,None]==gr)
    z,e,_=projector(X,d,g)
    r=y-X@np.linalg.lstsq(X,y,rcond=None)[0];prec=z.T@(z/(1+J*J*e[:,None]))
    assert np.max(abs(prec@X))<1e-7
    return t,psi,r,prec
def terms(star,controls,subset):
    t,psi,_,_=setup(star,0.)
    n=len(t);g=np.zeros((n,n));b=np.zeros(n);count=np.zeros(n);use=[];dt=[]
    for rows,r,w in controls:
        if subset=='color' and not (abs(float(r['G'])-20.478067)<.45 and abs(float(r['G_RP'])-1.565765)<.65):continue
        if subset in ('odd','even') and int(r['source_id'])//128%2!=int(subset=='odd'):continue
        if subset=='trim' and (float(w['ln'])>1. or not w['ruwe'] or not (float(w['ruwe'])<=1.4)):continue
        if subset=='floor':J=np.hypot(1.,float(w['jitter']))
        else:J=float(w['jitter'])
        ti,ang,res,Q=setup(rows,J)
        delta=abs(ti[:,None]-t)*86400.
        ok=(delta<(16. if F.name=='red' else 10.))&(np.cos(ang[:,None]-psi)>.999)
        assert ok.sum(0).max()<=1 and ok.sum(1).max()<=1
        H=ok*1.
        if np.any(ok):
            use.append(r['source_id'])
            g+=H.T@Q@H;b+=H.T@(Q@res);dt+=list(delta[ok]);count+=H.sum(0)
    return g,b,count,len(use),max(dt)
def predict(star,G,b,L,order=56):
    # S = L h. h has independent zero-centred Gaussian priors with one common
    # standard deviation, marginalized under a log-uniform scale prior.
    h=L.T@G@L;dd,U=eigh(h);V=L@U
    assert min(dd)>-1.e-7;dd=np.maximum(dd,0.)
    u,w=leggauss(order);sigma=logrange((u+1)/2,.01,12.)
    r=sigma[:,None]**2/(1.+sigma[:,None]**2*dd[None])
    z=V.T@b
    terms=.5*(r@(z*z)-np.log1p(sigma[:,None]**2*dd).sum(1))
    ln=logsumexp(terms+np.log(.5*w))
    pr=np.exp(terms+np.log(.5*w)-ln)
    m=(r*z[None])@V.T;mu=pr@m;d=m-mu
    cov=V@np.diag(pr@r)@V.T+d.T@(d*pr[:,None])
    return mu,cov,qtile(sigma,pr),ln,pr,m,r,V
def products(mode):
    t0,controls=load(mode);t=col(t0,'day')
    track=read(P/'field'/'posterior_grid.csv')
    xy=CubicSpline(col(track,'day'),np.column_stack([col(track,k) for k in ('east','north')]),extrapolate=False)(t)
    u=col(t0,'u');v=col(t0,'v')
    phi=TAU*(t-EPOCH)/(YEAR*2.)
    design=np.column_stack([f(phi)*a for f in (np.sin,np.cos) for a in (u,v)])
    xy=xy[:,0]*u+xy[:,1]*v
    options=dict(epoch=np.eye(len(t)),two=design)
    out=[];history=[]
    for sample in ('all','trim','color','floor','odd','even'):
        G,b,n,N,delta=terms(t0,controls,sample)
        w=xy@G@xy;a=(xy@b)/w
        assert w>0
        for name,L in options.items():
            mu,cov,q,ln,pr,m,r,V=predict(t0,G,b,L)
            cm=predict(t0,G,b,L,112)
            assert abs(ln-cm[3])<1e-5
            z=dict(mode=mode,sample=sample,model=name,N=N,nmatch=sum(n),min_count=min(n),median_count=np.median(n),
                max_count=max(n),max_dt=delta,corr_amplitude=a,corr_error=w**-.5,corr_z=a*np.sqrt(w),
                ln_full_signal=w*(a-.5),ln_common=ln,sig05=q[0],sig50=q[2],sig95=q[4],rms=np.std(mu),
                max_corr=abs(mu).max(),median_sd=np.median(np.sqrt(np.diag(cov))))
            out.append(z)
            if sample in ('all','trim','color'):
                # A small positive quadrature for the conditional prediction of B.
                # Equal posterior-probability bins, using exact conditional moments
                # inside each bin. Check the log ratios at 1, 4 and 12 bins.
                np.savez_compressed(F/f'solve_{mode}_{sample}_{name}.npz',day=t,p=pr,m=m,r=r,V=V)
            for j,h in enumerate(t):
                history.append(dict(mode=mode,sample=sample,model=name,day=h,peers=n[j],pred=xy[j],shift=mu[j],sd=np.sqrt(cov[j,j])))
    return out,history
def mixture(m,r,V,pr,num):
    a=pr.cumsum();b=a-pr
    for x in range(num):
        w=np.maximum(0.,np.minimum(a,(x+1.)/num)-np.maximum(b,x/num))*num
        assert abs(w.sum()-1)<1e-10
        mu=w@m;d=m-mu
        yield mu,V@np.diag(w@r)@V.T+d.T@(d*w[:,None])
def rebuilt(obj,mu,k):
    buf=[]
    for j,b in enumerate(obj.dat):
        d=b['d'].copy();y=b['y'].copy()
        if j==1:
            n=b['n'];d[:n,:n]+=k;y[:n]-=mu
        Z,a,off=projector(b['x'],d,b['g'])
        buf.extend([np.array([Z.shape[1],Z.shape[0],off]),np.column_stack([b['t'],b['u'],b['v'],b['ir']]).ravel(),
                    np.column_stack([Z@y,Z@b['pf'],a]).ravel(),Z.ravel()])
    obj.buf=np.ascontiguousarray(np.r_[PI,len(obj.dat),np.concatenate(buf)])
    obj.a=obj.buf.ctypes.data
def update(tag,j,rep,test=False):
    mode='strict' if tag=='strict' else 'standard'
    o=Model(tag,j);f=file(tag,j,rep)
    with np.load(f) as z:
        x=z['x'];w=z['w'];ell=z['ll'];z0=float(z['logz']);obs=z['out']
    keep=w>1.e-10
    assert sum(w[~keep])<2.e-5
    x,w,ell,obs=x[keep],w[keep],ell[keep],obs[keep]
    if test:
        x,w,ell,obs=x[::9],w[::9],ell[::9],obs[::9]
    w=w/w.sum()
    rebuilt(o,0.,0.)
    assert max(abs(np.array([o(a) for a in x[::23]])-ell[::23]))<1.e-6
    rows=[]
    for sample in ('all','trim','color'):
        for name in ('epoch','two'):
            with np.load(F/f'solve_{mode}_{sample}_{name}.npz') as a:
                assert np.max(abs(a['day']-EPOCH-o.dat[1]['t'][:o.dat[1]['n']]))<1e-8
                for num in ([1,4,12] if sample=='all' else [4]):
                    d=[]
                    for mu,cov in mixture(a['m'],a['r'],a['V'],a['p'],num):
                        rebuilt(o,mu,cov)
                        d.append(np.array([o(h) for h in x])-ell)
                    lw=logsumexp(d,axis=0)-np.log(num)+np.log(w)
                    gain=logsumexp(lw);ww=np.exp(lw-gain)
                    z=dict(tag=tag,j=j,rep=rep,model=name,sample=sample,bins=num,gain=gain,logz=z0+gain,
                           ess=1./sum(ww*ww),peak=max(ww),base=z0)
                    if j in (2,4):
                        for k,dat in [('period',x[:,o.names.index('PB')]),('mass',obs[:,7])]:
                            z[k]=qtile(dat,ww)[2]
                    rows.append(z)
                    if test:print(z,flush=True)
    if not test:save(F/f'condition_{tag}_{j}_{rep}.csv',rows)
if __name__=='__main__':
    if len(sys.argv)==1:
        x,y=zip(*[products(md) for md in ['standard','strict']])
        save(F/'common.csv',sum(x,[]));save(F/'corrections.csv',sum(y,[]))
    else:
        i=int(sys.argv[1]);update(sys.argv[2],(0,2,4)[i%3],i//3,len(sys.argv)>3)
