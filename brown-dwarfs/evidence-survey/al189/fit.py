"""Nested integrations over AL 189. Retain samples for external tests and forecasts."""
from model import *
import sys,time
from scipy.special import logsumexp
ROOT=P.parent/'outputs'/'al189'
def file(tag,j,r):return ROOT/('fit_%s_%d_%d.npz'%(tag,j,r))
def summary(tag,j,r):return P/('fit_%s_%d_%d.csv'%(tag,j,r))
def qtile(v,w,levels=(.05,.16,.50,.84,.95)):
    k=np.argsort(v);z=w[k]/w.sum()
    return np.interp(levels,z.cumsum()-.5*z,v[k])
def parameters(obj,X,Y):
    cols=dict(zip(obj.names,X.T))
    cols.update(dict(zip('pi spi chi chiA chiB chiRV mA mB alphaA alphaB KA KB lightG lightK'.split(),Y.T)))
    return cols
def one(tag,j,i,nlive):
    import dynesty
    obj=Model(tag,j);start=time.time();ROOT.mkdir(exist_ok=True,parents=True)
    seed=932030+TAGS.index(tag)*1000+j*30+i
    def progress(z,n,k,**kw):
        if n%2000==0:print(tag,j,i,n,k,z.loglstar,z.logz,z.delta_logz,time.time()-start,flush=True)
    sample=({'sample':'rslice','slices':6} if i%3==1 else {'sample':'rwalk','walks':60+6*(i%3)})
    print(tag,j,i,seed,obj.dim,nlive,sample,dynesty.__version__,flush=True)
    ns=dynesty.NestedSampler(obj,obj.transform,obj.dim,nlive=nlive,bound='multi',
             rstate=np.random.default_rng(seed),**sample)
    ns.run_nested(dlogz=.04,print_progress=True,print_func=progress)
    out=ns.results
    lp=out.logwt-logsumexp(out.logwt);m=lp>-64.
    X=out.samples[m];U=out.samples_u[m];w=np.exp(lp[m]);w/=w.sum()
    ll=out.logl[m];raw=[obj.result(a) for a in X]
    assert np.max(abs(np.array([a[0] for a in raw])-ll))<1e-7
    Y=np.stack([a[1] for a in raw])
    np.savez_compressed(file(tag,j,i),x=X,u=U,w=w,ll=ll,out=Y,logz=out.logz[-1],seed=seed)
    r=dict(tag=tag,model=j,name=MODELS[j],rep=i,live=nlive,seed=seed,algorithm=sample['sample'],ndim=obj.dim,
           calls=sum(out.ncall),time=time.time()-start,n=len(X),logz=out.logz[-1],error=out.logzerr[-1],ess=1./(w@w),peak=ll.max(),
           nA=obj.dat[0]['n'],nB=obj.dat[1]['n'],nIR=(len(obj.dat[1]['t'])-obj.dat[1]['n'])//2,nRV=obj.dat[2]['n'] if len(obj.dat)==3 else 0)
    cols=parameters(obj,X,Y)
    for name,v in cols.items():
        if not np.any(v):continue
        for lab,t in zip('05 16 50 84 95'.split(),qtile(v,w)):r[name+'_'+lab]=t
    if 1 in obj.slots:
        for m in (1.,5.,13.,20.):r['below%d'%m]=w@(cols['mB']<m)
        p=cols['PB']
        r['f650_800']=w@((p>=650.)&(p<800.))
        r['f705_755']=w@((p>=705.)&(p<755.))
    save(summary(tag,j,i),[r])
    print(tag,j,i,r['logz'],r['error'],r['ess'],r['time'],flush=True)
if __name__=='__main__':
    tags=sys.argv[1].split(',');js=list(map(int,sys.argv[2].split(',')))
    i,n,r0=map(int,sys.argv[3:])
    r,k=divmod(i,len(tags)*len(js));t,j=divmod(k,len(js))
    one(tags[t],js[j],r+r0,n+50*r)
