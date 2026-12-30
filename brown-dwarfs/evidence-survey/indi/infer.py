"""Independent nested fits with the original observation groups intact."""
from model import *
import time,dynesty
from scipy.stats import qmc
def seed(tag):return int(hashlib.sha256(('epsilon_'+tag).encode()).hexdigest()[:8],16)
def quant(x,w):
    j=np.argsort(x);u=w[j];return np.interp([.05,.16,.5,.84,.95],np.cumsum(u)-.5*u,x[j])
def populate(u,j):
    a=np.tile(np.r_[np.zeros(dim),idle,idle],(len(u),1))
    a[:,:dim]=u[:,:dim]
    if j&1:a[:,13:20]=u[:,13:20]
    if j&2:a[:,20:27]=u[:,-7:]
    return a
def inspect(x,m,j,w):
    row={}
    # Two useful priors. The reference weight scales with mass fraction
    # on the tested component. The common amplitude is identical on both.
    for label in ['physical','common']:
        good=np.ones(len(w),dtype=bool)
        if label=='common':l,h=.001,.08
        else:l,h=.001,1./11.
        for k in range(2):
            if j&(1<<k):
                val=x[:,16+7*k] if label=='common' else m[:,8+k]
                good&=(val>=l)&(val<h)
        post=w*good;prob=post.sum()
        factor=(np.log(a1/a0)/np.log(h/l))**int(bool(j&1)+bool(j&2))
        assert prob>.001
        v=post/prob
        row.update({label+'_mass':prob,label+'_corr':np.log(prob*factor),label+'_ess':1./(v@v)})
        fields={'Ma':m[:,4],'Mb':m[:,5],'plx':m[:,14],'q':np.exp(x[:,3]),'years':np.exp(x[:,0]),
            'ebin':x[:,1],'axis':m[:,10],'j_a':x[:,4],'j_b':x[:,5],'shared':x[:,6],'j_naco':x[:,7]}
        for k,key in enumerate(['a','b']):
            if j&(1<<k):
                h0=13+7*k
                fields.update({key+'_'+name:y for name,y in
                  [('P',x[:,h0]),('ecc',x[:,h0+1]),('alpha',m[:,12+k]),
                   ('m',m[:,6+k]),('frac',m[:,8+k]),('cosi',x[:,h0+4])]})
        for tag,y in fields.items():
            for s,q in zip(['05','16','50','84','95'],quant(y,v)):
                row[label+'_'+tag+s]=q
    return row
def fit(key,j,rep,live):
    h=Setup(key);ndim=dim+7*(bool(j&1)+bool(j&2));tag=f'{key}_{rep}_{j}'
    rng=np.random.default_rng(seed(tag));tic=time.time()
    def f(x):
        z=h.single(expand(x,j),j)
        return z if z>-1.e80 else -np.inf
    opt=dict(sample='rwalk',walks=68) if rep%2==0 else dict(sample='rslice',slices=6)
    def show(r,n,k,**kwargs):
        if n%2500==0:print(tag,n,k,r.logz,r.delta_logz,round(time.time()-tic,2),flush=True)
    s=dynesty.NestedSampler(f,h.draw,ndim,nlive=live,rstate=rng,bound='multi',bootstrap=0,enlarge=1.4,**opt)
    s.run_nested(dlogz=.035,print_func=show)
    res=s.results
    take=res.logwt>res.logz[-1]-42.
    w=np.exp(res.logwt[take]-logsumexp(res.logwt[take]))
    p=populate(res.samples[take],j);u=res.samples_u[take]
    a,b=h.many(p,j)
    np.testing.assert_allclose(res.logl[take],a,atol=1.e-6,rtol=0.)
    err=[]
    for i in np.argsort(-w)[:6]:
        y=h.check(p[i],j)
        err.append(np.max(abs(y-b[i])))
        assert err[-1]<.00006
    r=dict(case=key,model=j,rep=rep,dof=ndim,nobs=len(h.d),
        live=live,algorithm=opt['sample'],seed=seed(tag),n=len(w),ess=1./(w@w),
        maxw=w.max(),check=max(err),ncall=sum(res.ncall),seconds=time.time()-tic,lnZ=res.logz[-1],err=res.logzerr[-1])
    r.update(inspect(p,b,j,w))
    O.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(pos(key,rep,j),p=p,u=u,w=w,meta=b,ll=a,lnZ=r['lnZ'],
            proposal=h.args,observations=digest(h.d))
    save('fits/'+tag,[r])
    print(tag,r['lnZ'],r['err'],r['seconds'],flush=True)
if __name__=='__main__':
    a,tag,live=sys.argv[1:4]
    i,j=divmod(int(a),4)
    names0=tag.split(',')
    rep,k=divmod(i,len(names0))
    fit(names0[k],j,rep,int(live))
