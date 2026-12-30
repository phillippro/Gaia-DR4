"""Directly fit the high mass fractions of Luhman 16.

An absence of surviving samples in a tail of a broad prior is not a
measured Bayes factor. Use an explicit log-uniform prior on that tail
for *one* component. The other component has no extra orbit, or is
marginalised over the original full prior. Retain all the data, wide
parameters, covariance structure, nuisance priors and both RV nodes.
"""
import search as core
from likelihood import *
from scipy.special import expit
from scipy.optimize import brentq
from scipy.stats import qmc
import sys,time,os
EDGES=[(0,2),(1,3),(0,1),(2,3)]
Q=[.005,.010,.020,.030]
ROOT=P.parent/'outputs'/'twintails'
class Tail(Likelihood):
    def __init__(self,c,j,k,q):
        super().__init__(c,k)
        self.host=int(k-j==2)
        self.q=q
        assert q>=.001 and q<.1 and (j,k) in EDGES
        block=self.planets.index(self.host);self.position=11+bool(self.law)*6+7*block
        index,L,w=self.bound[block]
        assert index==14+7*self.host
        lo=L*q/.001
        w2=w-math.log(q/.001)
        assert w2>0.
        self.bound[block]=(index,lo,w2)
        # Each log-amplitude proposal contains the full physical range.
        # At fixed wide mass and distance dlog(alpha)=dlog(fraction).
        self.shift=math.log(w2/w*math.log(100.)/math.log(.1/q))
        self.u[28]+=self.shift
        self.w,self.lo,self.width=w,L,w2
    def __call__(self,z):
        v=super().__call__(z)
        if v<=-1.e80:return -1.e99
        if self.o[6+self.host] < self.o[4+self.host]*self.q:return -1.e99
        return v
    def back(self,z):
        u=z.copy();l=self.position+3
        u[l]=(math.log(self.q/.001)+self.width*z[l])/self.w
        return u
    def validate(self,src,n=36):
        rng=np.random.default_rng(74779)
        h=Likelihood(self.which,self.model)
        keep=low=0;error=0.
        for z in src[rng.choice(len(src),size=n*4,replace=False)]:
            z=z.copy();z[self.position+3]=rng.random()
            ll,u,m=self.get(z)
            old,p,d=h.get(self.back(z))
            if old<=-1.e80:
                assert ll<=-1.e80
                continue
            i=self.host
            frac=d[6+i]/d[4+i]
            assert (ll<=-1.e80)==(frac<self.q)
            low+=int(ll<=-1.e80)
            if ll<=-1.e80:continue
            keep+=1
            error=max(error,abs(ll-old-self.shift))
            np.testing.assert_allclose(u[:28],p[:28],atol=1.e-10,rtol=1.e-12)
            np.testing.assert_allclose(m[2:8],d[2:8],atol=1.e-8,rtol=1.e-10)
        assert keep>4 and error<.00001,(keep,error)
        worst=0.
        for mass,plx in zip(rng.uniform(.035,.10,n),rng.uniform(475.,525.,n)):
            ratio=rng.uniform(.45,1.50)
            M=mass/(1.+ratio)*(ratio if self.host else 1.)
            t=plx*M**(1./3)
            # Analytic support in the *new* amplitude coordinate.
            f=lambda x:math.log(x*t/(self.lo*self.q/.001))/self.width
            bottom=f(self.q);top=f(.10)
            assert 0.<bottom<top<1.
            area=(top-bottom)*self.width/math.log(.10/self.q)
            worst=max(worst,abs(area-1.))
        assert worst<1.e-12
        return dict(good=keep,low=low,identity=error,normalization=worst)

def description(c,q,j,k,r):
    return dict(case=c,side='B' if k-j==2 else 'A',j=j,k=k,rep=r,qmin=q,qmax=.10)
def tag(c,q,j,k,r):return '%s_%d%d_q%03d_%d'%(c,j,k,round(1000*q),r)
def path(c,q,j,k,r):return ROOT/(tag(c,q,j,k,r)+'.npz')
def check(c='robust'):
    out=[]
    for j,k in EDGES:
        with np.load(core.root(c,k,0)) as m:src=m['U']
        for q in [.001]+Q:
            h=Tail(c,j,k,q)
            out.append(dict(**description(c,q,j,k,0),**h.validate(src)))
    write(P/('tailcheck_'+c+'.csv'),out)
    print(len(out),max(a['identity'] for a in out),max(a['normalization'] for a in out),flush=True)
def fit(c,q,j,k,r,live):
    import dynesty
    tic=time.time();ROOT.mkdir(exist_ok=True)
    h=Tail(c,j,k,q)
    seed=3988301+core.CASES.index(c)*5000+round(q*1000)*100+EDGES.index((j,k))*10+r
    def go(z):
        y=h(z)
        return y if y>-1.e80 else -np.inf
    def announce(a,i,n,**kw):
        if i%2000==0:print(i,n,a.logz,a.delta_logz,time.time()-tic,flush=True)
    method=dict(sample='rwalk',walks=78) if r%2==0 else dict(sample='rslice',slices=7)
    sampler=dynesty.NestedSampler(go,core.identity,h.dim,nlive=live,bound='multi',rstate=np.random.default_rng(seed),**method)
    sampler.run_nested(dlogz=.065,print_func=announce)
    res=sampler.results
    a=res.logwt-logsumexp(res.logwt);sel=a>-65.
    u=res.samples[sel];ll=res.logl[sel];w=np.exp(a[sel]);w/=w.sum()
    pairs=[]
    for z,l in zip(u,ll):
        y,p,m=h.get(z)
        assert abs(l-y)<1.e-6
        b=h.host
        pairs.append([p[14+7*b],m[6+b]/m[4+b],m[6+b],p[17+7*b],p[15+7*b],p[18+7*b]])
    theta=np.array(pairs)
    assert theta[:,1].min()>=q-1.e-10 and theta[:,1].max()<=.1+1.e-10
    row=dict(**description(c,q,j,k,r),seed=seed,live=live,dim=h.dim,method=method['sample'],n=len(u),
             **h.validate(u),logZ=res.logz[-1],error=res.logzerr[-1],ess=1./(w@w),
             ncall=sum(res.ncall),seconds=time.time()-tic)
    for l,v in zip(['P','f','mass','amp','ecc','cosi'],theta.T):
        for suf,stat in zip(['05','16','50','84','95'],core.quantile(v,w)):row[l+suf]=stat
    np.savez_compressed(path(c,q,j,k,r),U=u,ll=ll,w=w,theta=theta,z=row['logZ'],err=row['error'],seed=seed)
    write(P/('tailfit_'+tag(c,q,j,k,r)+'.csv'),[row])
    print(row,flush=True)
def bridge(c,j,k,r,n=65536):
    # Independent calculation for each restricted region. Compare to the
    # tail probability measured in a fit of the closest broader region.
    seed=52154003+r*10+EDGES.index((j,k))+100*core.CASES.index(c)
    rng=np.random.default_rng(seed)
    with np.load(core.root(c,j,r)) as m:
        w=m['w'];ii=np.searchsorted(np.cumsum(w),(np.arange(n)+rng.random())/n);rng.shuffle(ii)
        u=m['U'][ii];f=m['ll'][ii];z=float(m['logz'])
    with np.load(core.root(c,k,r)) as m:
        w=m['w'];i=int(k-j==2)
        p=m['meta'][:,6+i]/m['meta'][:,4+i];last=float(m['logz'])
    a=Likelihood(c,j)
    rows=[];previous=.001;prior_ln=last-z
    for low in Q:
        h=Tail(c,j,k,low)
        sky=qmc.Sobol(7,scramble=True,seed=rng).random_base2(int(math.log2(n)))
        ell=core.logvalues(h,core.add_block(u,sky,h.position))-f
        with np.load(path(c,low,j,k,r)) as t:
            old=t['U'];use=t['w']>1.e-15
            back=np.delete(old[use],np.arange(h.position,h.position+7),axis=1)
            den=core.logvalues(a,back)
            rev=t['ll'][use]-den
            wt=t['w'][use];wt/=wt.sum()
            direct=float(t['z'])-z
            def root(x):
                def law(s):return expit(x-s).mean()-wt@expit(s-rev)
                if not (law(-400.)>0. and law(400.)<0.):return None
                return brentq(law,-400.,400.,xtol=1.e-10)
            s=root(ell)
            row=dict(**description(c,low,j,k,r),seed=seed,previous=previous,ln_direct=direct,ln_last=prior_ln,
                     n=n,nrev=use.sum(),ess=1./(wt@wt))
            mask=p>=low
            if mask.any():
                ww=w[mask];pp=ww.sum();ll=math.log(pp*math.log(.1/previous)/math.log(.1/low))
                row.update(prob=pp,tail_ess=pp*pp/(ww@ww),step=ll,direct_delta=direct-prior_ln-ll,
                           ln_predicted=prior_ln+ll)
            if s is not None:
                x=expit(ell-s)
                X=np.bincount(ii,weights=x)
                y=expit(s-rev)*wt
                assert abs(x.mean()-y.sum())<1.e-7
                row.update(ln_bar=s,overlap=2.*x.mean(),eff_fwd=X.sum()**2/(X@X),eff_rev=y.sum()**2/(y@y),
                           peak_fwd=X.max()/X.sum(),peak_rev=y.max()/y.sum())
                halves=list(map(root,np.split(ell,2)))
                if None not in halves:row['split']=abs(halves[0]-halves[1])
            p=t['theta'][:,1];w=t['w'];previous=low;prior_ln=direct
        rows.append(row);print(row,flush=True)
    write(P/('tailedge_%s_%d%d_%d.csv'%(c,j,k,r)),rows)
if __name__=='__main__':
    act,c=sys.argv[1:3]
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    if act=='check':check(c)
    elif act=='bridge':
        r,link=divmod(i,4);bridge(c,*EDGES[link],r)
    else:
        assert act=='fit'
        i,k=divmod(i,len(Q));r,link=divmod(i,4)
        fit(c,Q[k],*EDGES[link],r,int(sys.argv[3]))

