"""Resolve a very narrow fringe before smoothing with the registration law.

Used only if the dominant mode is isolated on the complete search field.
Integrate a dense patch with two offset meshes. Compute the convolution
by direct separable Gaussian sums in the patch. Check random queries with
a separate, non-interpolated continuous-width sum, retaining the same
explicit outlier probability used in all fields. No orbit selects a peak.
"""
from field_tiles import *
def registered(s,info,a,var):
    x=np.array([float(info[k]) for k in ['east','north']])
    e,n,r=[float(info[k]) for k in ['formal_E','formal_N','formal_rho']]
    U=np.linalg.eigvalsh([[e*e,e*n*r],[e*n*r,n*n]])*var
    short,longest=np.sqrt(U)
    # Limit the quadrature to bright, isolated cases. Full-field tables
    # remain available as an independent estimate and for ambiguous visits.
    assert short>0. and longest<.18 and float(info['gain'])/var>500.
    def ll(x):
        N,B=totals(s,x);return logbf(N,B,a,var)
    ma=ll(x[None])[0]
    grids,h=build(s,.116,[('main',a,var)])
    z=grids[0];axis=(np.arange(len(z))+.5)*h-s.radius
    off=abs(axis[:,None]+s.origin[1]-x[1]);ax=abs(axis[None,:]+s.origin[0]-x[0])
    size=max(.105,13*longest)
    # A fine scan supplies an independent guard against a missed alias.
    # Earlier per-file, per-baseline and full-field searches are retained.
    far=(off>max(size,.32))|(ax>max(size,.32))
    maxima=z==maximum_filter(z,3)
    y,xx=np.where(far&maxima)
    idx=np.argsort(z[y,xx])[::-1][:32]
    candidates=np.c_[axis[xx[idx]],axis[y[idx]]]+s.origin
    rng=np.random.default_rng(192421)
    test=[]
    for p in candidates:
        # Refine a candidate *locally*, keeping it outside this patch.
        a0=p+np.stack(np.meshgrid(np.linspace(-h,h,13),np.linspace(-h,h,13)),axis=-1).reshape(-1,2)
        a0=a0[(abs(a0-x).max(1)>size)&(abs(a0-s.origin).max(1)<s.radius)]
        if len(a0):test.append(ll(a0).max())
    gap=ma-max([z[far].max()]+test)
    assert gap>max(50.,2.*(ma-z.max())),(gap,ma,z.max())
    assert abs(x-s.origin).max()+size+1<s.radius
    def patch(cnt):
        hh=size*2./cnt
        g=(np.arange(cnt)+.5)*hh-size
        xx,yy=np.meshgrid(g+x[0],g+x[1])
        pts=np.c_[xx.ravel(),yy.ravel()]
        z=np.concatenate([ll(pts[i:i+768]) for i in range(0,len(pts),768)]).reshape(cnt,cnt)
        p=np.exp(z-logsumexp(z))
        diff=pts-p.ravel()@pts
        C=(diff*p.ravel()[:,None]).T@diff
        return logsumexp(z)+2.*np.log(hh),p.ravel()@pts,C,g,p,pts[np.argmax(z)],hh
    m=max(56,int(np.ceil(2.*size/(.76*short))))
    assert m<480,(m,short,longest)
    rough=patch(m)
    mass,mu,C,grid,w,peak,delta=patch(2*m+1)
    boundary=w.sum()-w[1:-1,1:-1].sum()
    err=abs(mass-rough[0]);center=np.linalg.norm(mu-rough[1]);cov=np.linalg.norm(C-rough[2])/np.linalg.norm(C)
    assert boundary<1e-8 and err<2e-5 and center<1e-6 and cov<1e-4,(boundary,err,center,cov)
    # Preserve the full measured mass within the closed patch to ~1e-12.
    take=(w.sum(0)+w.sum(1))>2.e-15
    g=grid[take];density=w[np.ix_(take,take)];density/=density.sum()
    meta=dict(xpeak=peak[0],ypeak=peak[1],mean_E=mu[0],mean_N=mu[1],sd_E=np.sqrt(C[0,0]),sd_N=np.sqrt(C[1,1]),
        corr=C[0,1]/np.sqrt(C[0,0]*C[1,1]),width=size,edge1=boundary,mesh=delta,side_fine=len(grid),kept=len(g),
        field_gap=gap,coarse_loss=ma-z.max(),lognorm=mass,field_ln=mass-2*np.log(2*s.radius),
        int_delta=err,centroid_change=center,relative_C=cov)
    return x,g,density,meta
def process(hd,night,cases):
    start=time.time()
    label,s=model(hd,night,0)
    info=read(OUT/('solutions_%s_%s.csv'%(night,label)))[0]
    assert info['test']=='all' and info['hd']==hd and int(info['boundary'])==0
    dof=2*sum(t.n-t.Q.shape[1]//2 for t in s.r)-len(s.labels)-2
    v=max(1.,(s.total-float(info['gain']))/dof)
    use,a,var=spec(hd,v)[0]
    x,g,w,meta=registered(s,info,a,var)
    print(meta,flush=True)
    for case in cases:
        bottom={'adapt':.20,'resolve':.06,'floors':.10}[case]
        box=2*s.radius
        n=int(np.ceil(box/(bottom*.415)))
        step=box/n;assert n<=3200
        axis=(np.arange(n)+.5)*step-s.radius
        zero=axis[0]+s.origin
        ng=1+int(np.ceil(np.log(np.hypot(bottom,3.)/bottom)/.084))
        l,h=np.log([bottom,np.hypot(bottom,3.)])
        ls=l+np.arange(-3,ng+3)*(h-l)/(ng-1)
        shape=(len(ls),n,n)
        coeff=np.full(shape,-24.,dtype=np.float32)
        norms=[]
        def kern(r,b):return np.exp(-.5*((r[...,None]-g)/b[...,None])**2)/np.sqrt(2.*np.pi)/b[...,None]
        for i,sigma in enumerate(np.exp(ls)):
            d=axis[:,None]+s.origin-x
            east,north=[np.flatnonzero(abs(y)<10*sigma+np.max(abs(g))) for y in d.T]
            m=kern(d[north,1],sigma)@w@kern(d[east,0],sigma).T
            norms.append(m.sum()*step**2)
            coeff[i][np.ix_(north,east)]=np.log(np.maximum(m*box**2,np.exp(-24.)))
        spline_filter(coeff,order=3,output=coeff,mode='reflect')
        rng=np.random.default_rng(3853052)
        q=np.r_[rng.uniform(l,h,520),np.repeat([l,h],100)]
        t=np.exp(q)
        pts=x+rng.normal(size=(len(q),2))*t[:,None]*rng.uniform(.1,4.1,(len(q),1))
        pts[:75]=s.origin+rng.uniform(-.92*s.radius,.92*s.radius,(75,2))
        ok=abs(pts-s.origin).max(1)<s.radius-.5
        t=t[ok];p=pts[ok]
        ix=np.c_[(q[ok]-ls[0])/(ls[1]-ls[0]),((p-zero)/step)[:,::-1]]
        y=map_coordinates(coeff,ix.T,order=3,mode='reflect',prefilter=False,output=np.float64)
        truth=np.sum((kern(p[:,1]-x[1],t)@w)*kern(p[:,0]-x[0],t),axis=1)*box**2
        delta=abs(np.log(.01+.99*truth)-np.logaddexp(np.log(.01),np.log(.99)+y))
        assert np.quantile(delta,.99)<.01 and delta.max()<.035,(case,delta.max(),np.quantile(delta,.99))
        stamp=dict(hd=hd,night=night,case=case,label=label,prior=use,variance=var,scale=a,
             mjd=float(info['avg_epoch']),radius=s.radius,**meta,E0=zero[0],N0=zero[1],E=s.origin[0],N=s.origin[1],
             step=step,side=n,sw=len(ls),logmin=ls[0],dlog=ls[1]-ls[0],minimum=bottom,
             mass_min=min(norms),mass_max=max(norms),n=len(t),p95=np.quantile(delta,.95),
             p99=np.quantile(delta,.99),worst=max(delta),mean_abs=delta.mean(),dt=time.time()-start)
        name=token(hd,night,case)
        tmp=ROOT/(name+'.part')
        with open(tmp,'wb') as f:np.save(f,coeff)
        tmp.replace(ROOT/(name+'.npy'))
        save('tile_'+name,[stamp])
        print(stamp,flush=True)
        del coeff
if __name__=='__main__':process(sys.argv[1],sys.argv[2],sys.argv[3:])
