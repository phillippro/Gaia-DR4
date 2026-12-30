"""Matched physical wobble amplitudes with all GRAVITY likelihoods.

All endpoints have the same relative track for B minus A. The velocity,
Gaia, Hipparcos, and (for HD 206893) second-image terms can be linked
independently. Intermediate masks are controls for the response of the
likelihood to locating the orbit on A. Full and empty masks are physical
stellar and substellar hosts under a common apparent orbit prior.
"""
import sys,os,time,math,hashlib
os.environ['BD_LOCATION']='1'
task,token=sys.argv[1:3];key,which=token.split('.')
special=which.startswith(('clean','both','act','year'))
if special:
    if 'bad' in which:os.environ['BD_BADNIGHT']='1'
    from season137 import *
    from map_fit import setup
else:
    from map_fit import *
    import sample
from scipy.special import expit
from scipy.stats import qmc
from ratio import drop,insert,ratio
from numpy.polynomial.legendre import leggauss
from pathlib import Path
import dynesty
lib.set_intersection.argtypes=lib.link_motion.argtypes=[ptr,ct.c_int]
lib.set_intersection.restype=lib.link_motion.restype=None
K,nights=setup(key)
TAG=token.replace('.','_')
def access(which,rep):
    if special:
        code=which+'+'+key
        path,z=source(code,'n',rep)
        m=build(make(code,rep%3))
        lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
        lib.set_hill(m.ptr,0.)
    else:
        path,z=list(list_results(K,0,[folder(key,which)]))[rep]
        assert int(z['task'])==5*rep
        m=Model(K,data=config_map(key,which,rep%3))
    return path,z,m
def pin(m,mask,subset):
    lib.link_motion(m.ptr,int(mask))
    lib.set_intersection(m.ptr,int(subset))
def support(X,M,n,which):
    # Independent calculation of the ratio to a full B-fraction proposal.
    p,q=np.exp(X[:,n:n+2].T);e=X[:,n+2]
    ma=M[:,4];mb=M[:,5]
    L=np.cbrt((ma*MJ)**2*mb)
    lo=np.maximum(.03/L,.001);hi=np.minimum(.10,13./L)
    ok=(lo<=q)&(q<=hi)
    u=np.log(100.)/np.log(hi/lo)
    d=M[:,0]*(1.-M[:,1])
    a=.30*np.where(M[:,6]>0,M[:,2]*(1.-M[:,3]),d)/(1.+e)
    b=.40*d*np.cbrt(mb/(3.*(ma*MJ+M[:,6])))/(1.+e)
    endA=YR*np.sqrt(a**3/ma);endB=YR*np.sqrt(b**3/(mb/MJ))
    if which in fixed_size:
        left,right=fixed_size[which]
        assert np.all((q>=left-1.e-12)&(q<=right+1.e-12))
        # The seven unit coordinates already describe the normalized
        # conditional prior. In this experiment A can exceed 13 M_J.
        return np.ones(len(u)),endA,endB,L
    if which=='common':
        end=np.minimum(1000.,np.minimum(endA,endB));ok&=(p<=end)&(end>10.)
        with np.errstate(divide='ignore'):u*=np.log(100.)/np.log(end/10.)
    return np.where(ok,u,0.),endA,endB,L
windows={'track':(10.,1000.),'common':(10.,1000.),'long':(470.,540.),'short':(260.,300.),'paper':(141.,144.)}
fixed_size=dict.fromkeys(('fixed','focus','exact','around100'),(.012,.026))
fixed_size.update(q1=(.001,.003),q2=(.003,.006),q3=(.006,.012),qall=(.001,.026))
windows.update(dict.fromkeys(('q1','q2','q3','qall'),(470.,540.)))
windows.update(fixed=(10.,1000.),focus=(470.,540.),exact=(277.59,277.59),around100=(90.,110.))
def adjust(core,window):
    a,b=windows[window];core.zero[0]=np.log(a);core.span[0]=np.log(b/a)
    if window in fixed_size:
        low,high=fixed_size[window]
        core.zero[1]=np.log(low);core.span[1]=np.log(high/low)
        return 0
    return 2 if window=='common' else 1
def draw(path,n,rng):
    with np.load(path) as f:
        ix=resamp(probability(f['lw']),n,rng)
        good=f['logwt']-logsumexp(f['logwt'])>-70.
        return f['u'][ix],f['x'][ix],f['logl'][good][ix],f['chart']
class Target:
    def __init__(self,core,mask,window,eps):
        self.p=core;self.dim=core.dim;self.mask=mask;self.m=core.m
        self.eps=eps;self.tau=math.log1p(1./eps)
        self.log=math.log(self.tau*eps)
        self.ix=core.n+3;self.window=window
        self.cut=adjust(core,window)
        assert core.h=='B'
    def base(self,u):
        # Both poles enter one monotone map with a density correction. t
        # denotes distance from a pole in auxiliary coordinates, not sin i.
        p=u.copy();a=2.*u[...,self.ix]-1.
        t=self.tau*(1.-np.abs(a))
        p[...,self.ix]=.5*(1.+np.sign(a)*(1.-self.eps*np.expm1(t)))
        return p,self.log+t
    def __call__(self,u):
        a=2.*u[self.ix]-1.;t=self.tau*(1.-abs(a))
        v=u.copy()
        v[self.ix]=.5*(1.+math.copysign(1.-self.eps*math.expm1(t),a))
        return self.p(v)+self.log+t
    def batch(self,u,ret=False):
        pin(self.m,self.mask,self.cut)
        z,j=self.base(u);L,x=self.p.batch(z,True)
        return (L+j,x) if ret else L+j
    def check(self,v,rng):
        z,w=leggauss(80)
        u=np.full((len(z),self.dim),.5)
        errors=[]
        for sign in [-1.,1.]:
            u[:,self.ix]=.5+sign*.25*(z+1.)
            a,l=self.base(u)
            c=2*a[:,self.ix]-1.
            for j in (0,1,2,4,10):
                errors.append(abs(.5*w@(np.exp(l)*(c*sign)**j)-1./(j+1)))
        assert max(errors)<1.e-10
        actual=self.p.n
        r=insert(v[:240],rng.random((240,7)),0,actual)
        full,x=self.batch(r,True)
        sc=np.array([self(u) for u in r]);ok=np.isfinite(full)
        np.testing.assert_allclose(sc,full,atol=1.e-5,rtol=1.e-10)
        pin(self.m,self.mask,0)
        q,j=self.base(r);orig,y=self.p.batch(q,True)
        f=np.isfinite(orig);params=y[f]
        values,info=self.m.batch(params,'B')
        assert np.isfinite(values).all()
        u,endA,endB,L=support(params,info,actual,self.window)
        with np.errstate(divide='ignore'):expected=orig[f]+np.log(u)+j[f]
        np.testing.assert_allclose(expected,full[f],rtol=1.e-9,atol=1.e-6)
        # Independent equivalence with the ordinary physical stellar
        # model at the transformed mass. All comparisons use the *same*
        # nuisance, shared offsets, positions and covariance matrices.
        pin(self.m,15,0)
        host0=self.m.batch(params,'B')[0]
        direct=params.copy();direct[:,actual+1]+=np.log(L)
        host1=self.m.batch(direct,'A')[0]
        np.testing.assert_allclose(host0,host1,rtol=1.e-9,atol=1.e-5)
        pin(self.m,0,0)
        zz=[];aa=[]
        for row,star in zip(params[:6],direct[:6]):
            a=star[:actual+7];b=row[:actual+7]
            k=self.m.predict(a,'A')[0];h=self.m.predict(b,'B')[0]
            bb=np.repeat(self.m.d['bb'],2)
            zz.append(np.max(abs((k[:2*self.m.ni]-h[:2*self.m.ni])[bb])))
            aa.append(np.max(abs((k-h)[self.m.acol])))
        assert max(zz)<1.e-9 and max(aa)>1.e-10
        assert sum(ok)>5
        pin(self.m,self.mask,self.cut)
        return dict(worst_moment=max(errors),n_ok=int(sum(ok)),n_fit=int(sum(f)),same_mask=np.max(abs(host0-host1)),
                    same_track=max(zz),absolute=max(aa),check=np.max(abs(full[ok]-sc[ok])))
def evaluate(v):
    return logsumexp(v)-np.log(len(v))
def benchmark(x,y):
    delta,b=ratio(x,y)
    f=expit(x-delta);g=expit(delta-y)
    assert abs(f.mean()-g.mean())<1.e-6
    cuts=[ratio(a,c)[0] for a,c in zip(np.array_split(x,8),np.array_split(y,8))]
    return dict(bridge=delta,overlap=b,split=np.std(cuts,ddof=1)/np.sqrt(8.),ess_f=ess(f),ess_r=ess(g),
                max_f=f.max()/f.sum(),max_r=g.max()/g.sum(),forward=evaluate(x),reverse=-evaluate(-y))
def case(rep,mask,window,live=700,n=12288,verify=False):
    path,z,m=access(which,rep)
    seed=int.from_bytes(hashlib.sha256(('field3_'+token+window+'_'+str(mask)+'_'+str(rep)).encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    V,X0,L0,chart=draw(path,n,rng)
    base=sample.Posterior(m,'',z['scale'],chart=chart)
    Ln,xc=base.batch(V,True)
    np.testing.assert_allclose(Ln,L0,rtol=1.e-9,atol=2.e-5)
    np.testing.assert_allclose(xc,X0,rtol=1.e-9,atol=1.e-6)
    # The cap transform matters when stellar velocities have high precision.
    # Keep it mild for other endpoints and vary it across independent runs.
    eps=([.0003,.000006,.0015][rep%3] if mask&4 else [.2,.6,1.][rep%3])
    target=Target(sample.Posterior(m,'B',z['scale'],chart=chart),mask,window,eps)
    check=target.check(V,rng)
    record=dict(key=key,hd=K,case=which,window=window,mask=mask,rep=rep,seed=seed,eps=eps,
                z0=z['logz'],err0=z['err'],live=live,n=n,**check)
    if verify:return record
    start=time.time()
    method='rwalk' if rep!=1 else 'rslice'
    kw=dict(nlive=live,rstate=rng,bound='multi',sample=method,bootstrap=0,enlarge=1.38)
    if method=='rwalk':kw.update(walks=57)
    else:kw.update(slices=6)
    sampler=dynesty.NestedSampler(target,sample.identity,target.dim,**kw)
    last=[0.]
    def brief(res,z,num,**kw):
        if time.time()-last[0]>105:
            print(token,window,mask,rep,z,num,res.logz,res.delta_logz,flush=True)
            last[0]=time.time()
    sampler.run_nested(dlogz=.09,print_func=brief)
    r=sampler.results;sel=r.logwt-logsumexp(r.logwt)>-70.
    U=r.samples[sel];w=probability(r.logwt[sel])
    L,X=target.batch(U,True)
    np.testing.assert_allclose(L,r.logl[sel],rtol=1.e-10,atol=1.e-5)
    k=resamp(w,n,rng)
    # Draw in a randomized quasi-uniform design over the seven new
    # directions. Keep exact support, Jacobians and imported chart.
    S=qmc.Sobol(7,scramble=True,seed=seed)
    ext=S.random_base2(int(math.ceil(math.log2(3*n))))[:3*n]
    a=target.batch(insert(np.tile(V,(3,1)),ext,0,m.nw))-np.tile(Ln,3)
    b=L[k]-base.batch(drop(U[k],0,m.nw))
    data=benchmark(a,b)
    pin(m,mask,target.cut);ell,M=m.batch(X,'B')
    assert np.isfinite(ell).all()
    c,pa,pb,limit=support(X,M,m.nw,window)
    assert (c>0).all()
    o=orbit_values(X,M,'B',m.nw,0);p=o['p'];q=o['m']/M[:,5]
    if window=='common':assert np.all((p<=pa)&(p<=pb))
    record.update(method=method,nested=r.logz[-1]-z['logz'],logZ=r.logz[-1],err=r.logzerr[-1],
          ess=ess(w),maxw=max(w),calls=sum(r.ncall),elapsed=time.time()-start,
          mA_above13=w@((q*limit)>13.),allowed_A=w@(p<=pa),allowed_B=w@(p<=pb),allowed_both=w@((p<=pa)&(p<=pb)),**data)
    for key0,x in [('P',p),('f',q),('mB',o['m']),('mA',limit*q),('RV',o['K']),
                   ('incl',o['i']),('length',o['alpha']),('maxA',pa),('maxB',pb)]:
        for field,d in zip(('05','50','95'),quant(x,w,[.05,.50,.95])):record[key0+field]=d
    prefix=f'{TAG}_{window}_{rep}_{mask}'
    dest=D/'outputs'/'where';dest.mkdir(exist_ok=True)
    sample.save(dest/(prefix+'.npz'),u=U,x=X,lw=np.log(w),lnL=L,mask=mask,seed=seed)
    write('locfit_'+prefix,[record]);print(record,flush=True)
    return record
if __name__=='__main__':
    if task=='check':
        rows=[case(0,mask,w,n=1536,verify=True) for mask,w in [(0,'track'),(15,'track'),(7,'common'),(4,'long')]]
        write('loccheck_'+TAG,rows);print(rows[-1],flush=True)
    elif task=='fit':
        masks=list(map(int,sys.argv[3].split(',')));windows0=sys.argv[4].split(',')
        v,i=divmod(int(os.environ['SLURM_ARRAY_TASK_ID']),len(masks))
        rep,j=divmod(v,len(windows0));case(rep,masks[i],windows0[j],int(sys.argv[5]))
    else:raise ValueError(task)
