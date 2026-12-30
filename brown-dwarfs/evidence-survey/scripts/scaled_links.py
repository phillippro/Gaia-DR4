"""Locate the same sky orbit with differing access to absolute stellar motion.

The apparent semimajor axis is drawn from the log-uniform intersection
of the physically allowed planet and satellite intervals conditional on
the subsystem masses in each draw. We retain template-independent priors.
The first six imaging targets already have an SMC path. Re-evaluate the
endpoint comparisons against the null for those targets as well.
"""
import sys,os
more=['13724','33632','19467','174429','176535','112863','206505','4113']
original=['206893','4747','984','182488','72946','190406']
keys=more+original
idx=int(sys.argv[2]) if __name__=='__main__' else 0
def library(k):
    return '1' if k in original or k=='13724' else 'more'
if __name__=='__main__':os.environ['BD_LINKS']=library(keys[idx%len(keys)] if sys.argv[1]!='path' else more[idx%len(more)])
from links import *
from known4113 import Planet
from ratio import insert,drop,ratio
import warnings

def source(k,i):
    if k in original:return ['main','slice','bridge'][i],0
    elif k in ('33632','19467','174429'):return 'added',i
    elif k in ('176535','112863','206505'):return 'shortarc',i
    elif k=='4113':return 'planet4113',i
    elif k=='13724':return 'supplement',i
    raise KeyError(k)
class Joint:
    def __init__(self,m,rep,j):
        self.m=m
        self.k=k=m.k
        assert library(k)==os.environ['BD_LINKS']
        self.n=m.nw+7*int(k=='4113')
        self.h=('A' if k=='4113' else '')+['','A','B'][j]
        self.side=self.h[-1] if j else ''
        folder,num=source(k,rep)
        self.folder=folder
        paths=list(list_results(k,HOSTS.index(self.h),[folder]))
        path,self.info=paths[num]
        assert self.info.get('preset','base')=='base'
        with np.load(path) as d:
            cls=Planet if k=='4113' else Posterior
            self.post=cls(m,self.h,self.info.get('scale',.96),chart=d['chart'].copy())
            self.dim=self.post.dim
            self.w=probability(d['lw'])
            self.U=d['u'];self.X=d['x']
            self.q=self.density(self.X)
            assert (self.w@self.q)>0.
            self.weight=self.w*self.q/(self.w@self.q)
            self.z=self.info['logz']+np.log(self.w@self.q)
            self.ess=ess(self.weight)
            self.qnorm=self.w@self.q
    def density(self,X):
        if not self.side:return np.ones(len(X))
        scale1=scale(X,self.m.nw)
        lo=np.maximum(.03,.001*scale1)
        hi=np.minimum(13.,.1*scale1)
        mass=np.exp(X[:,self.n+1])*(1. if self.side=='A' else scale1)
        out=np.zeros(len(X))
        ok=(mass>=lo)&(mass<=hi)&(hi>lo)
        length=np.log(13./.03 if self.side=='A' else 100.)
        out[ok]=length/np.log(hi[ok]/lo[ok])
        if self.n==self.m.nw and np.all((scale1>0)&np.isfinite(scale1)):
            np.testing.assert_allclose(out,prior(X,self.n,self.side))
        return out
    def get(self,U,ret=False):
        setlinks(self.m,0)
        l,x=self.post.batch(U,True)
        ok=np.isfinite(l);out=np.full(len(U),-np.inf)
        with np.errstate(divide='ignore'):out[ok]=l[ok]+np.log(self.density(x[ok]))
        return (out,x) if ret else out
    def draw(self,n,rng):
        ii=resamp(self.weight,n,rng)
        u=self.U[ii]
        l,x=self.get(u,True)
        assert np.isfinite(l).all()
        np.testing.assert_allclose(x,self.X[ii],rtol=3.e-9,atol=2.e-6)
        return u,l,x,len(np.unique(ii))
    def evaluate(self,U,i,j):
        assert self.side=='B'
        l,x=self.get(U,True)
        t=np.isfinite(l)
        u=np.full(len(U),-np.inf)
        if t.any():
            setlinks(self.m,i);v=self.m.batch(x[t],self.h,False)[0]
            setlinks(self.m,j);q=self.m.batch(x[t],self.h,False)[0]
            u[t]=q-v
        setlinks(self.m,0)
        return l,u
    def check(self,U,L,X):
        m=self.m
        assert self.side=='B'
        n=self.n
        alt=self.h[:-1]+'A'
        y=X.copy();y[:,n+1]+=np.log(scale(X,m.nw))
        assert np.exp(y[:,n+1]).min()>=.03 and np.exp(y[:,n+1]).max()<=13.
        direct=m.batch(y,alt,False)[0]
        b,r=self.evaluate(U,0,15)
        np.testing.assert_allclose(b,L,rtol=4.e-9,atol=2.e-6)
        ref=m.batch(X,self.h,False)[0]
        err=max(abs(direct-ref-r))
        assert err<.0001,err
        # Check that each channel equals the appropriate physical endpoint.
        # The angular reversion for A is implicit in this engine's U vector.
        channel=np.r_[np.where(np.repeat(m.d['bb'],2),0,8),np.ones(m.ng),np.full(m.nh,2),np.full(m.nr,4)].astype(int)
        dev=0.
        for a,v in zip(y[:5],X[:5]):
            setlinks(m,0)
            high=m.predict(a[:n+7],alt)[0];low=m.predict(v[:n+7],self.h)[0]
            for i in range(16):
                setlinks(m,i)
                p=m.predict(v[:n+7],self.h)[0]
                dev=max(dev,max(abs(p-np.where(i&channel,high,low))))
        setlinks(m,0)
        assert dev<1.e-6
        return dev,err

def path(i,n=3584,moves=24):
    rep,j=divmod(i,len(more));k=more[j]
    order=list(permutations([1,2,4]))[rep%6]
    start=time.time();m=Model(k)
    seed=3720000+i;rng=np.random.default_rng(seed)
    g=Joint(m,rep%3,2)
    u,l,x,unique=g.draw(n,rng)
    dev,err=g.check(u[:60],l[:60],x[:60])
    Z=ndtri(u);assert np.isfinite(Z).all()
    a=0;gain=0.;rows=[]
    for h in order:
        Z,v,steps,survive=transit(g,Z,a,a+h,moves,rng)
        gain+=v
        md=dict(hd=k,folder=g.folder,rep=rep,seed=seed,origin=g.info['seed'],start=a,end=a+h,channel=h,
                n=n,moves=moves,steps=steps,increment=v,lnZrel=gain,ancestors=survive,initial_unique=unique,
                initial_ess=g.ess,max_error=dev,logL_error=err,elapsed=time.time()-start)
        rows.append(md);a+=h
        print(i,a,v,gain,survive,round(md['elapsed'],2),flush=True)
    write('scaled_path_%s_%d'%(k,rep),rows)


def edge(j,n=8192,reps=6,trial=False):
    k=keys[j];m=Model(k);out=[]
    assert m.nw==(16 if k=='206893' else 9)
    for rep in range(3):
        rng=np.random.default_rng(6677000+100*j+rep)
        g=Joint(m,rep,0)
        V,A,_,distinct=g.draw(n,rng)
        for i in (2,1):
            y=Joint(m,rep,i)
            U,B,X,num=y.draw(n,rng)
            np.testing.assert_allclose(y.post.chart,g.post.chart,atol=1.e-6)
            assert g.post.s==y.post.s
            if i==2:
                dev,err=y.check(U[:100],B[:100],X[:100])
            # In the null, add iid coordinates drawn uniformly on the
            # original cube. Apply the common-range density only in y.
            fwd=np.concatenate([y.get(insert(V,rng.random((n,7)),len(g.h),m.nw))-A for _ in range(reps)])
            rev=B-g.get(drop(U,len(g.h),m.nw))
            if trial:
                val=over=se=0.
            else:
                val,over=ratio(fwd,rev)
                se=np.std([ratio(a,b)[0] for a,b in zip(np.array_split(fwd,8),np.array_split(rev,8))],ddof=1)/np.sqrt(8.)
            a=scale(X,m.nw);u=np.exp(X[:,y.n+1])
            mA=u if i==1 else u*a
            mB=mA/a*X[:,13 if m.nw==16 else 7]
            assert mA.min()>=.03 and mA.max()<=13.
            assert (mA/a).min()>=.001 and (mA/a).max()<=.1
            row=dict(hd=k,rep=rep,source=g.folder,side=y.side,n=n,n0=distinct,n1=num,ess=y.ess,ess0=g.ess,
                     correction=np.log(y.qnorm),total=y.z,log_null=g.z,lnBF=val,overlap=over,split_error=se,
                     log_nested=y.z-g.z,log_forward=logsumexp(fwd)-np.log(len(fwd)),allowed0=np.mean(np.isfinite(fwd)),
                     clone_error=dev,score_error=err,seed=g.info['seed'])
            for name,a in [('P',np.exp(X[:,y.n])),('q',mA/a),('mA',mA),('mB',mB)]:
                for tag,v in zip(['05','50','95'],np.percentile(a,[5,50,95])):row[name+tag]=v
            out.append(row)
            print(k,rep,y.side,over,round(y.ess,1),round(val,3),dev,err,flush=True)
    write(('scaled_test_' if trial else 'scaled_edge_')+k,out)
if __name__=='__main__':
    action=sys.argv[1]
    if action=='check':edge(idx,90,1,True)
    elif action=='edge':edge(idx,*map(int,sys.argv[3:]))
    elif action=='path':path(idx,*map(int,sys.argv[3:]))
    else:raise ValueError(action)
