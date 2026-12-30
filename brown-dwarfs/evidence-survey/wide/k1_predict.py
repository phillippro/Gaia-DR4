"""Königstuhl 1 B withheld observations with nonlinear physical alternatives."""
from kfold import *
from verify import direct
from scipy.special import logsumexp
FOLDS=[(f,'full',j) for j in (4,2) for f in range(7)]
CONTROL=[(0,t,j) for t in ('step','turn','depth') for j in (2,4)]
EXTRA=[(f,t,j) for t in TAGS for j in (2,4) for f in range(7) if (f,t,j) not in FOLDS+CONTROL]
import os
more=os.environ.get('K1_MORE')=='1'
if more:
    FOLDS=EXTRA;CONTROL=[]
    assert len(EXTRA)==106
def settings(k):
    # Each array index holds out a contiguous interval, identically for all repeats.
    return (FOLDS+CONTROL)[k]
class Held(Model):
    def __init__(self,fold,tag,j):
        super().__init__('k1','full8k',j)
        self.dat=data(tag,fold);self.fold=fold
        a=[]
        for r in self.dat:
            Z,l,off=projector(r['x'],r['d'],r['g'])
            a.extend([np.array([Z.shape[1],Z.shape[0],off,r['k']]),np.column_stack([r['t'],r['u'],r['v']]).ravel(),
                np.column_stack([Z@r['y'],Z@r['pf'],l]).ravel(),Z.ravel()])
        buf=np.ascontiguousarray(np.r_[parallax('k1'),len(self.dat),np.concatenate(a)])
        if tag=='full' and fold==0:np.testing.assert_allclose(buf,self.buf,atol=1.e-11)
        self.buf=buf;self.a=self.buf.ctypes.data
def check():
    rows=[]
    for k in range(len(FOLDS)+len(CONTROL)):
        f,t,j=settings(k)
        rng=np.random.default_rng(181732+k)
        m=Held(f,t,j);delta=[]
        for _ in range(18):
            x=m.transform(rng.random(m.dim))
            y,z=m.result(x);u,v=direct(m,x)
            delta.append(max(np.max(abs(z-v)),abs(y-u)))
        assert max(delta)<.00003,(k,f,t,j,max(delta))
        rows.append(dict(fold=f,tag=t,j=j,kept=len(m.dat[1]['t']),n=len(delta),difference=max(delta)))
    save(DEST/('check_extended.csv' if more else 'check_k1.csv'),rows)
    print('verified',sum(r['n'] for r in rows),max(r['difference'] for r in rows))
def fit(k,n=754):
    import dynesty,time
    rep,index=divmod(k,len(FOLDS)+len(CONTROL))
    f,t,j=settings(index)
    m=Held(f,t,j)
    seed=2398401+k+int(more)*10000
    args={'sample':'rslice','slices':6} if rep%3==1 else {'sample':'rwalk','walks':61+5*rep}
    start=time.time();live=n+38*rep
    ns=dynesty.NestedSampler(m,m.transform,m.dim,nlive=live,bound='multi',rstate=np.random.default_rng(seed),**args)
    ns.run_nested(dlogz=.045,print_progress=False)
    a=ns.results;w=np.exp(a.logwt-logsumexp(a.logwt));p=a.samples[:,m.start]
    s=np.argsort(p)
    q=np.interp([.05,.16,.5,.84,.95],np.cumsum(w[s])-.5*w[s],p[s])
    r=dict(fold=f,tag=t,model=j,rep=rep,seed=seed,nlive=live,sampler=args['sample'],nB=len(m.dat[1]['t']),
        logz=a.logz[-1],error=a.logzerr[-1],ess=1./(w@w),ncall=sum(a.ncall),peak=max(a.logl),seconds=time.time()-start,
        P05=q[0],P16=q[1],P50=q[2],P84=q[3],P95=q[4])
    print(r,flush=True)
    save(DEST/('pred_%s_%d_%d_%d.csv'%(t,f,j,rep)),[r])
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:fit(int(sys.argv[1]),*(map(int,sys.argv[2:])))

