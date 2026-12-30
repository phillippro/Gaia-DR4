"""Condition a full GRAVITY field on the pre-GRAVITY astrometric and RV posterior.
No peak is extracted into the orbital likelihood. The priors for unseen-image
registration below are explicit per-visit sensitivity choices in mas.
"""
from held_c import *
sys.path.insert(0,str(D/'scripts'))
import draws as fit
CACHE=D/'outputs'/'fields'
def key(hd,n,i):return f'{hd}_{n}_{i}'
def visits(hd):
    if hd=='13724':return ['59840','60131','60132','60154']
    raise ValueError(hd)
def init(hd):
    o=fit.Model(hd)
    assert not np.any(o.isgr)
    return o
def post(hd,m,j,extra=False):
    folder='supplement' if not extra else 'planet2full'
    for rep,(a,w) in enumerate(fit.list_results(hd,j,[folder])):
        with np.load(a) as d:
            mask=d['lw']>-45.
            X=d['x'][mask];p=d['lw'][mask];p-=logsumexp(p)
        if rep==0:
            # C++ predictions and independent propagation at the training dates.
            fit.check(m,X,fit.HOSTS[j])
        yield rep,w,p,X
def forecast(hd):
    m=init(hd);ds=visits(hd);times=np.array([int(n)+.35 for n in ds])
    rows=[]
    for j in range(5):
        h=fit.HOSTS[j]
        for rep,w,l,x in post(hd,m,j):
            y=fit.predict(m,x,h,times)[0][:,:,:2]
            for i,n in enumerate(ds):
                u=dict(hd=hd,night=n,j=j,rep=rep,mjd=times[i],folder=w['folder'],n=len(l),ess=fit.ess(np.exp(l)))
                for k,s in enumerate(('east','north')):
                    u.update({s+c:z for c,z in zip(('025','16','50','84','975'),fit.quant(y[:,i,k],np.exp(l)))})
                rows.append(u)
    fit.write('b_prior_'+hd,rows)
    print(rows[0],flush=True)
def field(hd,night,i):
    target=key(hd,night,i)
    CACHE.mkdir(exist_ok=True,parents=True)
    var,ds,q=opts(hd)[i];label,s=model(hd,night,var)
    info=read(OUT/('solutions_%s_%s.csv'%(night,label)))[0]
    dof=2*sum(t.n-t.Q.shape[1]//2 for t in s.r)-len(s.labels)-2
    v=max(1.,(s.total-float(info['gain']))/dof)
    choices=[c for c in spec(hd,v) if c[0] in (('main','quoted','hot','narrow','wide') if i==0 else ('main','hot'))]
    begin=time.time();maps,h=build(s,ds,choices)
    print(hd,night,i,label,len(s.r),h,time.time()-begin,flush=True)
    m=init(hd);time0=float(info['avg_epoch'])
    models=[]
    for extra in (False,True):
        for j in ((1,3) if extra else range(5)):
            for rep,w,l,x in post(hd,m,j,extra):
                sky=fit.predict(m,x,fit.HOSTS[j],[time0])[0][:,0,:2]
                models.append((dict(folder=w['folder'],rep=rep,j=j,seed=w['seed'],z=w['logz']),l,sky))
    assert len(models)>=15
    tests=[];score=[];checks=np.random.default_rng(24671)
    xx=checks.uniform(-s.radius+2.,s.radius-2.,size=(128,2))
    for _,p,y in models[:2]:
        z=y[checks.choice(len(y),200,p=np.exp(p))]-s.origin
        xx=np.r_[xx,z[(abs(z)<s.radius-1.).all(axis=1)]]
    N,B=totals(s,xx+s.origin)
    for (name,amp,var),ld in zip(choices,maps):
        z=smooth(ld);n=len(z);dh=h/q
        diff=at(z,(xx/h+.5*n-.5).T)-logbf(N,B,amp,var)
        d=resample(z,q);ln=logsumexp(d)+2*np.log(dh);area=(2*s.radius)**2
        peak=s.origin+(np.array(np.unravel_index(d.argmax(),d.shape))[::-1]+.5)*dh-s.radius
        edge=int(1./dh)
        missed=-np.expm1(logsumexp(d[edge:-edge,edge:-edge])+2*np.log(dh)-ln)
        d-=ln;np.exp(d,out=d)
        meta=dict(hd=hd,night=night,task=i,variant=label,prior=name,amp=amp,var=var,grid=h,q=q,radius=s.radius,
              norm=ln,xpeak=peak[0],ypeak=peak[1],edge1=missed,max_err=max(abs(diff)),p95=np.quantile(abs(diff),.95))
        tests.append(meta);print(meta,flush=True)
        for scale in (0.,.2,1.,3.):
            tile,step=density(d,dh,scale) if scale else (z-ln,h)
            bundle={}
            for obj,p,y in models:
                a=((y-s.origin)/step+(.5*len(tile)-.5)).T
                inside=np.all((a>=-.5)&(a<len(tile)-.5),axis=0)
                value=at(tile,a)+np.log(area);value[~inside]=-np.inf
                # A broad uniform image branch absorbs failed detections. It
                # always has unit predictive density in the chosen footprint.
                if not np.any(inside):
                    raise ValueError('orbit does not intersect image likelihood')
                f=logsumexp(value+p);weight=np.exp(value+p-f)
                base=dict(**meta,**obj,registration=scale,n=len(p),lnrel=f,field_ln=ln-np.log(area),ess=1./(weight@weight),
                          max_weight=max(weight),outside=np.exp(p[~inside]).sum(),off1=np.exp(p[np.linalg.norm(y-peak,axis=1)<1.]).sum())
                for k in (.50,.90,.99):
                    base['mix%d'%round(k*100)]=np.logaddexp(np.log1p(-k),np.log(k)+f)
                score.append(base)
                if name in ('main','hot'):
                    token=obj['folder']+'_'+str(obj['seed'])
                    bundle[token]=value.astype(np.float32)
            if bundle:np.savez_compressed(CACHE/(target+'_'+name+'_'+str(scale)+'.npz'),**bundle)
        print(name,time.time()-begin,flush=True)
    fit.write('b_grid_'+target,tests);fit.write('b_score_'+target,score)
if __name__=='__main__':
    if sys.argv[1]=='prior':forecast(sys.argv[2])
    else:field(sys.argv[1],sys.argv[2],int(sys.argv[3]))
