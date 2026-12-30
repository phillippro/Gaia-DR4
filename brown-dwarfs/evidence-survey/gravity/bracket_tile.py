"""Integrate calibration errors within a visit without selecting a fringe.

Each bracket (science files sharing the two reference observations) has a
2D shift about the common registration, plus an unrelated, uniform-position
branch. Each file has its own positive contrast. All variables here are
conditioned solely on interferometry. The common visit offset and shared
year error still belong in the orbit likelihood, applied once. A reference
can recur in adjacent brackets, so these are sensitivity tests.
"""
from field_tiles import *
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp
from scipy.ndimage import gaussian_filter
import argparse
def nodes(sizes,base,q,axis,step,degree,cut=70.):
    """Composite Gauss integration for peaks narrower than a fine pixel.

    The cutoff is applied after subdivision of the log map. Each small
    rectangle enclosing candidate pixels is integrated only once. Work in
    coordinates relative to the field centre. Each weight includes dx dy.
    """
    x,w=leggauss(degree)
    grid=np.arange(len(axis))
    reference=sizes.max()
    ld=sizes-reference
    u,v=np.where(ld>-cut)
    blocks=sorted(set(zip(u//14,v//14)))
    for by,bx in blocks:
        yy,xx=[grid[a*14:(a+1)*14] for a in [by,bx]]
        inds=[(a[:,None]+x[None,:]*.5).reshape(-1) for a in [xx,yy]]
        sx,sy=[(b+.5)/q-.5 for b in inds]
        X,Y=np.meshgrid(sx,sy)
        t=at(base,np.stack([X,Y]))-reference
        val=np.exp(t)*np.outer(np.tile(w,len(yy)),np.tile(w,len(xx)))*(.5*step)**2
        yield tuple(axis[0]+b*step for b in inds),val
def integrate(z,q,axis,step,widths,degree,cut=70.,coarse=None):
    fine=resample(z,q) if coarse is None else coarse
    n=len(axis);box=n*step
    A={w:np.zeros((n,n)) for w in widths};S=0.
    for (X,Y),W in nodes(fine,z,q,axis,step,degree,cut):
        S+=W.sum()
        for w in widths:
            reg=[];kern=[]
            for x in [X,Y]:
                u,v=np.searchsorted(axis,[x[0]-9.8*w,x[-1]+9.8*w])
                reg.append(slice(u,v))
                kern.append(np.exp(-.5*((axis[u:v,None]-x)/w)**2)*(box/np.sqrt(2.*np.pi)/w))
            A[w][reg[1],reg[0]]+=kern[1]@W@kern[0].T
    assert S>0 and np.isfinite(S)
    for w in widths:A[w]/=S
    return np.log(S)+fine.max(),A
def expectation(a,axis):
    tot=a.sum()
    return np.array([a.sum(0)@axis,a.sum(1)@axis])/tot
def register(z,q,axis,h,widths):
    step=h/q;n=len(axis)
    fine=resample(z,q)
    # For diffuse maps first compare the midpoint rule on two grid sizes.
    # Resolve any sharp structure by explicitly integrating the exponential.
    support=(fine>fine.max()-70.).sum()
    if support>120000:
        mass=logsumexp(fine)
        d=np.exp(fine-mass)
        R={w:gaussian_filter(d,w/step,mode='constant',truncate=10.)*d.size for w in widths}
        s=resample(z,q*2);other=logsumexp(s)
        sub=np.exp(s-other).reshape(n,2,n,2).sum(axis=(1,3))
        # Bound integrated mass error, after summing both axes per pixel.
        eps=np.abs(d-sub).sum()
        if eps<.005 and abs(other-mass-np.log(4.))<.00005:
            return R,dict(method='midpoint',order=2,support=support,quad=abs(other-mass-np.log(4.)),
                       quad_l1=eps,quad_max=np.nan,logint=mass+2*np.log(step))
        del R,s,sub,d
    coarse,A=integrate(z,q,axis,step,widths,3,coarse=fine)
    for order in [6,10,16,24]:
        mass,R=integrate(z,q,axis,step,widths,order,coarse=fine)
        err=abs(mass-coarse)
        delta=max(abs(R[w]-A[w]).mean() for w in widths)
        worst=max(np.max(abs(np.log(.05+R[w])-np.log(.05+A[w]))) for w in widths)
        if max(err,delta)<2.e-5 and worst<.001:break
        A=R;coarse=mass
    assert max(err,delta)<2.e-5 and worst<.001,(err,delta,worst)
    return R,dict(method='legendre',order=order,support=support,quad=err,quad_l1=delta,
               quad_max=worst,logint=mass)
def surface(s,groups,amp,var,pitch):
    n=int(np.ceil(2*s.radius/pitch/12))*12;h=2*s.radius/n
    axis=(np.arange(n)+.5)*h-s.radius
    d=np.empty((len(groups),n*n))
    for j in range(0,n*n,640):
        ix=np.arange(j,min(j+640,n*n))
        xy=s.origin+np.c_[axis[ix%n],axis[ix//n]]
        N,B=totals(s,xy)
        assert np.isfinite(N).all() and (B>0.).all()
        for i,g in enumerate(groups):d[i,j:j+len(ix)]=logbf(N[g],B[g],amp,var)
    return d.reshape(-1,n,n),h
def index(a,axis):
    y,x=np.unravel_index(a.argmax(),a.shape)
    return np.array([axis[x],axis[y]])
def facts(A,axis,x0):
    peak=x0+index(A,axis)
    r=(axis[None,:]-peak[0]+x0[0])**2+(axis[:,None]-peak[1]+x0[1])**2
    support=A[r<1.**2].sum()/A.sum()
    mu=expectation(A,axis)+x0
    return dict(E=peak[0],N=peak[1],meanE=mu[0],meanN=mu[1],within1=support)
def combine(arrays,p,axis,origin):
    logs=[np.log(p+(1.-p)*a) for a in arrays]
    total=sum(logs);ln=logsumexp(total)
    n=len(arrays);C=p**n
    priorlog=ln-2.*np.log(len(axis))
    # Conditional probabilities for zero, one, or >=2 common brackets.
    # Preserve the constant term when forming the normalized field map.
    p0=C*np.exp(-priorlog)
    p1=C/p*(1.-p)*sum(a.mean() for a in arrays)*np.exp(-priorlog)
    assert min(p0,1.-p0-p1)>-1.e-7,(p0,p1)
    joint=np.exp(total-ln);peak=index(total,axis)
    gstats=[]
    for a,b in zip(arrays,logs):
        leave=total-b if n>1 else np.zeros_like(total)
        j=np.exp(leave-logsumexp(leave))
        score=(j*a).sum()
        fail=(joint*p*np.exp(-b)).sum()
        np.testing.assert_allclose(fail,p/(p+(1-p)*score),rtol=1.e-7)
        gstats.append(dict(support_held=score,p_bad=fail,drop_distance=np.linalg.norm(index(j,axis)-peak) if n>1 else np.nan,
             mass_fraction=a.mean(),**facts(a,axis,origin)))
    return joint,ln,dict(ngroups=n,coherence=priorlog,pnone=p0,pone=p1,pge2=max(0.,1-p0-p1),
            sum_bad=sum(q['p_bad'] for q in gstats),**facts(joint,axis,origin)),gstats

def measurement(hd,night,mode='pair',dense=False,test=False,savecase=None):
    tic=time.time()
    ROOT.mkdir(exist_ok=True,parents=True)
    label,s=model(hd,night,0)
    info=read(OUT/('solutions_%s_%s.csv'%(night,label)))[0]
    assert info['test']=='all' and info['hd']==hd
    dof=2*sum(t.n-t.Q.shape[1]//2 for t in s.r)-len(s.labels)-2
    v=max(1.,(s.total-float(info['gain']))/dof)
    use,a,var=spec(hd,v)[0];radius=s.radius
    ids=[s.refpairs[k] if mode=='pair' else (k,) for k in s.labels]
    keys=sorted(set(ids))
    groups=[np.flatnonzero([y==x for y in ids]) for x in keys]
    pitch=.075 if dense else .108
    sets=[('brackets',.25,.15)]
    if mode=='pair' and not dense:sets+= [('careful',.50,.30),('close',.12,.05)]
    if mode=='file':sets=[('files',.25,.15)]
    if dense:sets=[('refined',.25,.15)]
    if savecase:
        assert not test
        sets=[z for z in sets if z[0]==savecase];assert len(sets)==1
    widths=sorted(set(w for lab,w,p in sets))
    print('brackets',hd,night,s.labels,keys,groups,len(s.r),v,flush=True)
    z,h=surface(s,groups,a,var,pitch)
    ng=len(z[0]);q=3 if not dense else 4
    n=ng*q;step=h/q;axis=(np.arange(n)+.5)*step-radius
    print('mapped',n,h,step,time.time()-tic,flush=True)
    rng=np.random.default_rng(33981235)
    areas=[];quality=[];resid=[]
    for key,g,d in zip(keys,groups,z):
        cf=smooth(d);maps,meta=register(cf,q,axis,h,widths)
        off=index(maps[widths[0]],axis)
        # Check the interpolated log likelihood both at arbitrary positions
        # and around the strongest disconnected maxima before smoothing.
        maxima=np.flatnonzero(d==maximum_filter(d,5))
        maxima=maxima[d.ravel()[maxima].argsort()[::-1][:24]]
        xy=np.stack(np.unravel_index(maxima,d.shape),axis=1)[:,::-1]
        pts=np.repeat((xy+.5)*h-radius,20,axis=0)
        pts+=rng.uniform(-.6*h,.6*h,pts.shape)
        pts=np.r_[pts,rng.uniform(-radius+.5,radius-.5,(256,2)),off+rng.normal(0.,.2,(64,2))]
        good=(abs(pts).max(1)<radius-.4)
        pts=pts[good]
        N,B=totals(s,pts+s.origin)
        true=logbf(N[g],B[g],a,var)
        err=abs(true-at(cf,(pts/h+.5*ng-.5).T))
        strong=np.abs(true-d.max())<20.
        meta.update(files=' '.join(map(str,s.labels[g])),references=' '.join(map(str,key)),
                    err_p95=np.quantile(err,.95),errmax=max(err),peak_err=max(err[strong],default=np.nan),
                    ngood=int(strong.sum()),pergroup_ln=meta['logint']-2.*np.log(2*radius))
        print('group',meta,time.time()-tic,flush=True)
        resid.extend(err);quality.append(meta)
        areas.append(maps)
    for case,width,bad in sets:
        series=[m[width] for m in areas]
        joint,ln,meta,rows=combine(series,bad,axis,s.origin)
        name=token(hd,night,case)
        fields=dict(hd=hd,night=night,case=case,mode=mode,width=width,outlier=bad,h=h,step=step,variance=var)
        save('bracket_'+name,[dict(fields,**meta)])
        save('subs_'+name,[dict(fields,**u,**r) for u,r in zip(quality,rows)])
        print(name,meta,time.time()-tic,flush=True)
        if test or (not savecase and case not in ('brackets','refined')):continue
        # Include the integrated constants, to make field_ln comparable
        # with the ordinary half-normal field likelihood as a diagnostic.
        ln+=sum(u['pergroup_ln'] for u in quality)
        tabulate(hd,night,case,label,s,info,use,var,a,.20,27,2 if not dense else 3,axis,
                 joint,ln,resid,tic,rng,dict(ngroups=len(keys),width=width,outlier=bad,
                     quad=max(u['quad'] for u in quality),quad_l1=max(u['quad_l1'] for u in quality)))
def unit():
    # Gaussian test with a very narrow rotated peak and a distant mode.
    # Compare to the exact convolution and joint association probability.
    n=144;q=3;radius=5.;h=2*radius/n;axis=(np.arange(n*q)+.5)*h/q-radius
    def gaussian(u,ctr,C):
        x,y=np.meshgrid(u-ctr[0],u-ctr[1]);A=np.linalg.inv(C)
        return -.5*(x*x*A[0,0]+y*y*A[1,1]+2.*x*y*A[0,1])-np.log(2*np.pi*np.sqrt(np.linalg.det(C)))
    c=np.array([.033,-.213]);C=np.array([[.00034,.00028],[.00028,.0003]])
    d=np.array([1.35,.87]);D=np.diag([.06,.04])**2
    widths=[.12,.25,.50]
    A=[]
    for x,T in [(c,C),(d,D)]:
        z=smooth(gaussian(axis[1::3],x,T))
        f,meta=register(z,q,axis,h,widths)
        assert abs(meta['logint'])<.00001,meta
        for w in widths:
            ref=np.exp(gaussian(axis,x,T+w**2*np.eye(2)))*(2*radius)**2
            np.testing.assert_allclose(f[w],ref,rtol=3.e-5,atol=1.e-8)
        A.append(f[.25])
    cov=C+D+np.eye(2)*2*.25**2
    overlap=np.exp(-.5*(d-c)@np.linalg.solve(cov,d-c))*(2*radius)**2/(2*np.pi*np.sqrt(np.linalg.det(cov)))
    p=.15;Z=p*p+2*p*(1-p)+(1-p)**2*overlap
    joint,ln,summary,groups=combine(A,p,axis,np.zeros(2))
    np.testing.assert_allclose([summary['coherence'],summary['pge2'],groups[0]['support_held']],
             [np.log(Z),(1-p)**2*overlap/Z,p+(1-p)*overlap],atol=1.e-8)
    print('Gaussian quadrature and mixture passed',summary,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':unit()
    else:
        u=argparse.ArgumentParser();u.add_argument('hd');u.add_argument('night')
        u.add_argument('--mode',choices=['file','pair'],default='pair')
        u.add_argument('--dense',action='store_true');u.add_argument('--test',action='store_true')
        u.add_argument('--savecase',choices=['files','careful','close','refined','brackets'])
        measurement(**vars(u.parse_args()))
