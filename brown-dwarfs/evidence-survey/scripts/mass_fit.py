"""Physical Jupiter-mass constraints with explicit, normalized priors.

Mass enters as a fraction of the *fitted* total mass of subsystem B. A
frozen mass in the transport only preconditions the sampler. Check the full
Jacobian in (wide state, log q) against a numerical Jacobian in (uniforms,
log m); the unit-slope mass transform adds no term. The flat-m and the
log-m scenarios use the same finite range. Intervals condition on the
existence of a satellite. Separate interval odds compare with no satellite.
"""
from conditional_cells import insert,drop,write,overlap_ratio
from draws import *
from scipy.special import expit
from scipy.stats import qmc
import sample,os,time,sys
from sample import Posterior,addr,lib
assert os.environ.get('BD_MJ')=='1'
k='206893';mmin=.015;mmax=1.5
bands=[(10.,1000.),(277.59,277.59),(470.,540.),(263.7105,291.4695),
       (10.,30.),(30.,100.),(100.,300.),(300.,1000.)]
def config_of(case,j):
    if case in ('season','newseason','order6'):
        assert os.environ['BD_LINKS']=='flex'
        from conditional_cells import configure
        p,_,_,_,_,folder,_=configure(k,case,j,0)
        return p.m.d,folder
    elif case in ('jul','both','noB'):
        import fringe
        return fringe.data(case)[0],fringe.directory(case,'main','free')
    else:raise ValueError(case)
class Physical(Posterior):
    band=0
    def __init__(self,*args,**kw):
        super().__init__(*args,**kw)
        if 'B' not in self.h:return
        self.idx=self.n+7*self.h.index('B')
        l=self.idx-self.n
        self.bi=13 if self.m.known else 7
        self.center=self.chart[self.bi]
        self.a,self.b=bands[self.band]
        self.zero[l:l+2]=np.log([self.a,mmin/self.center])
        self.span[l:l+2]=np.log([self.b/self.a,mmax/mmin])
    def verify(self,n=18,rng=None):
        e=super().verify(n,rng)
        if 'B' not in self.h:return e
        rnd=np.random.default_rng(38853+self.band)
        U=rnd.uniform(.23,.77,(20,self.dim))
        h,X=self.batch(U,True)
        v=np.isfinite(h);assert sum(v)>1
        im=self.idx+1;n=self.n
        Z=X[v];a=U[v]
        r=Z[:,im]+np.log(Z[:,self.bi])
        np.testing.assert_allclose(r,np.log(mmin)+np.log(mmax/mmin)*a[:,im],atol=1.e-10)
        np.testing.assert_allclose(Z[:,im-1],np.log(self.a)+np.log(self.b/self.a)*a[:,im-1],atol=1.e-10)
        L,M=self.m.batch(Z,self.h)
        np.testing.assert_allclose(M[:,9+3*self.h.index('B')],np.exp(r),atol=1.e-10)
        errs=[e]
        for u,y in zip(a[:4],h[v][:4]):
            unit=np.eye(self.dim)[np.r_[:n,im]]*1.e-5
            delta=np.vstack([u+unit,u-unit])
            out=self.batch(delta,True)[1][:,np.r_[:n,im]]
            J=((out[:n+1]-out[n+1:])/.00002).T
            J[:,-1]/=np.log(mmax/mmin)
            den=self.maps(u[None])[0];z=np.empty(self.q)
            j1=lib.propose(self.prop,addr(den),self.code,den[self.q:].ctypes.data,addr(z),self.s)
            errs.append(abs(np.linalg.slogdet(J)[1]-j1))
        assert max(errs)<.0003
        return max(errs)
def dirname(case,b):return 'physical_'+case+'_b'+str(b)
def task(i):
    b=i//6;j=i%2;rep=i//2%3
    return b,j,rep
def setup(case,b,j):
    d,folder=config_of(case,j)
    sample.Posterior=Physical;Physical.band=b
    return d,folder
def check(case):
    rows=[]
    for b in range(len(bands)):
        for j in [0,1]:
            d,folder=setup(case,b,j);m=Model(k,data=d)
            p=Physical(m,HOSTS[j+2]);e=p.verify()
            rows.append(dict(case=case,band=b,j=j,errs=e,ref=p.center,folder=folder))
    write('mass_check_'+case,rows)
    print(case,'max Jacobian error',max(t['errs'] for t in rows))
def fit(case,i,live):
    b,j,rep=task(i)
    d,_=setup(case,b,j)
    seed=2941180+['season','newseason','order6','jul','both','noB'].index(case)*1000+i
    sample.run(k,j+2,seed,live+75*rep,['rwalk','rslice','rwalk'][rep],[.96,1.01,1.04][rep],
         'base',None,dirname(case,b),.065,73+rep*5,d)
def posterior(m,folder,j,rep):
    f,s=list(list_results(k,j,[folder]))[rep]
    with np.load(f) as d:
        a=Physical(m,HOSTS[j],scale=s['scale'],chart=d['chart'])
        use=d['lw']>-33.
        X=d['x'][use];u=d['u'][use];w=probability(d['lw'][use])
        l,V=a.batch(u,True)
        np.testing.assert_allclose(V,X,atol=1.e-7,rtol=1.e-9)
        assert np.isfinite(l).all()
        return a,w,u,l,X,d['meta'][use],s
def summary(case,i,N=32768):
    b,j,rep=task(i)
    d,folder=setup(case,b,j);m=Model(k,data=d)
    p,w,U,lo,_,_,z0=posterior(m,folder,j,rep)
    q,r,V,hi,X,M,z1=posterior(m,dirname(case,b),j+2,rep)
    t0=time.time();seed=236353+101*i
    rng=np.random.default_rng(seed)
    # Integrate over unused orbit coordinates in the null branch.
    loc=np.searchsorted(np.cumsum(w),rng.uniform(size=N));net=qmc.Sobol(7,scramble=True,seed=seed).random_base2(int(np.log2(N)))
    g=insert(U[loc],net,j,p.n);a,Y=q.batch(g,True)
    cf=a-lo[loc];cr=hi-p.batch(drop(V,j,p.n))
    assert np.isfinite(cf).any() and np.isfinite(cr).any()
    x=orbit_values(X,M,HOSTS[j+2],m.nw,j)
    mass=x['m'];f=mmin*np.exp(np.log(mmax/mmin)*net[:,1])
    np.testing.assert_allclose(mass,np.exp(X[:,q.idx+1])*M[:,5],atol=1.e-9)
    mask=np.isfinite(a)
    np.testing.assert_allclose(f[mask],np.exp(Y[mask,q.idx+1])*Y[mask,q.bi],atol=1.e-9)
    assert np.isclose(sum(r),1.)
    base=dict(case=case,band=b,j=j,rep=rep,pmin=q.a,pmax=q.b,draws=N,seed=seed,seed0=z0['seed'],
              seed1=z1['seed'],logz0=z0['logz'],logz1=z1['logz'],fit_error=z1['err'],prior_log_ratio=np.log(mmax/mmin),
              null_size=ess(w),large_size=ess(r))
    out=[]
    def piece(l,h,prior):
        use=(mass>=l)&(mass<=h);il=(f>=l)&(f<=h)
        sub=r[use];m0=mass[use];fs=f[il]
        u=dict(**base,prior=prior,lo=l,hi=h,post=sub.sum(),n0=sum(il),n1=sum(use),usable=0)
        out.append(u)
        if not len(sub):return
        # Given these data, restrict the coordinates of BOTH distributions
        # to the same sub-domain. Weight posterior and null using the same
        # alternate mass prior so the density ratio stays unchanged.
        norm=np.log(mmax/mmin)/np.log(h/l)
        v=sub.copy()*norm;t=np.ones(len(fs))
        if prior=='flat':
            v*=m0*np.log(h/l)/(h-l);t=fs*np.log(h/l)/(h-l)
        lnZ=z1['logz']-z0['logz']+np.log(v.sum());v/=v.sum();t/=t.sum()
        a=cf[il];c=cr[use]
        u.update(ln_nested=lnZ,ess=ess(v),max_weight=v.max())
        if not np.isfinite(a).any() or not np.isfinite(c).any():return
        from scipy.optimize import brentq
        def zero(s):return t@expit(a-s)-v@expit(s-c)
        if zero(-250.)<=0. or zero(250.)>=0.:return
        lnr=brentq(zero,-250.,250.)
        u0=t*expit(a-lnr);u1=v*expit(lnr-c)
        if u0.sum()<=0. or u1.sum()<=0.:return
        overlap=2.*u0.sum();ming=min(ess(u0),ess(u1))
        u.update(ln_bar=lnr,overlap=overlap,bar_size=ming,usable=int(ming>80 and ess(v)>100 and overlap>.01),
                 stable=v@(x['apo'][use]<x['limit'][use]),frac_above_1=v@(m0>1.),frac_above_04=v@(m0>.4),
                 frac_gt_10pct=v@(m0>.1*M[use,5]),frac_gt_05pct=v@(m0>.05*M[use,5]))
        for tag,y in [('mass',mass),('alpha',x['alpha']),('K',x['K']),('period',x['p'])]:
            for suffix,res in zip(['05','16','50','84','90','95','99'],quant(y[use],v,[.05,.16,.5,.84,.90,.95,.99])):u[tag+suffix]=res
    for pr in ('log','flat'):
        for l,h in [(mmin,mmax),(.1,1.5),(.1,.2),(.2,.4),(.4,.8),(.8,1.5)]:piece(l,h,pr)
    write('mass_result_%s_%02d'%(case,i),out)
    print(case,i,q.a,q.b,[(v0['prior'],round(v0.get('ln_bar',np.nan),3),round(v0['mass95'],3)) for v0 in out if v0['lo']==mmin],time.time()-t0,flush=True)
if __name__=='__main__':
    taskname=sys.argv[1]
    if taskname=='check':check(sys.argv[2])
    else:globals()[taskname](sys.argv[2],*map(int,sys.argv[3:]))

