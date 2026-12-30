"""External r+i timing controls at equal orbital period.

Integrate the same finite-exposure, TESS-conditioned timing draws at
each shifted zero point. Repeat the phase test simultaneously on field
stars and compare nightly drift and calibration changes. The ranks are
diagnostics, not independent trials or a blind false-alarm probability.
"""
from forced_posterior import *
from scipy.sparse import csr_matrix
import zlib
CODES={'p9':'B','p14':'small'}
def make(variant,test,star,src):
    out=[]
    for band in ['zi','zr']:
        v=prepare(src,band,star,variant,test)
        if v is not None:out.append(v)
    assert len(out)==2
    return out
def draws(key,m,kind='mix',channel=None):
    channel=channel or CODES[key]
    with np.load(R.parent/'tessLocal'/f'{key}_{channel}_{kind}.npz')as v:
        return v['t125'][:m]
def offsets(key,ns):
    p,e,w,_=clocks()[key]
    return np.r_[0.,np.linspace(w+.16,p-w-.16,ns)]
def score_table(q,z,draw,key):
    nt=len(z);m=len(draw)
    p0,e0,w0,_=clocks()[key]
    p,e,d,r,g=draw.T
    assert min(r)>0.
    # Find the union of exposures with a possible hit per shifted
    # window. A fixed integer cycle per possible observation suffices.
    x=q.t[None]-z[:,None]-e0
    k=np.rint(x/p0)
    s=x-p0*k
    bound=.5*(np.max(d)+q.dt[None])+max(abs(e-e0))+max(abs(p-p0))*abs(k)+.0005
    assert np.max(bound)<.45*p0
    j,i=np.where(abs(s)<bound)
    if not len(i):return tuple(np.zeros((nt,m))for _ in range(3))
    pstep=(p-p0)[None,:];estep=(e-e0)[None,:]
    h=s[j,i,None]-(k[j,i,None]*pstep+estep)
    ell=.5*d
    delta=.5*q.dt[i,None]
    # Same ramp integral as forced_posterior, symmetric at egress.
    def prim(h):
        y=np.clip(h+ell,0.,d)
        return .5/r*(y**2-np.maximum(0.,y-r)**2-np.maximum(0.,y-d+r)**2)
    weight=(prim(h+delta)-prim(h-delta))/(2.*delta)
    assert np.min(weight)>-1.e-6 and np.max(weight)<1.00001
    weight=np.clip(weight,0.,1.)
    def sum0(y):
        # repeat the index of every nonzero sample at all timing draws
        A=csr_matrix((np.ones(len(i)),(j,np.arange(len(i)))),shape=(nt,len(i)))
        return A@y
    a=weight*(q.level*q.w[i,None])
    Z=np.column_stack([-q.res,q.Q])
    B=csr_matrix((a.ravel(),((m*j[:,None]+np.arange(m)).ravel(),np.repeat(i,m))),shape=(nt*m,len(q.t)))@Z
    B=B.reshape(nt,m,-1)
    b=B[:,:,0]
    c=sum0(a*a)-(B[:,:,1:]**2).sum(-1)
    exposure=sum0(weight)
    assert min(c.ravel())>-1.e-6
    return b/q.scale**2,np.maximum(c,0.)/q.scale**2,exposure
def likelihood(b,c,signal):
    inv=1./np.sqrt(c+400.)
    v=b*inv
    free=.5*v*v+np.log(40.*inv)+log_ndtr(v)
    tied=signal*(b-.5*signal*c)
    avg=lambda x:logsumexp(x,axis=-1)-np.log(x.shape[-1])
    return dict(free=avg(free),tied=avg(tied),depth=b.mean(-1)/np.maximum(1.e-12,c.mean(-1)),
       info=c.mean(-1),mean=b.mean(-1),half=avg(tied[:,:tied.shape[1]//2])-avg(tied[:,tied.shape[1]//2:]))
def calc(groups,key,draw,ns):
    z=offsets(key,ns)
    scores=[];tol=0.
    tile=min(48,max(4,49152//len(draw)))
    for off in np.array_split(z,(len(z)+tile-1)//tile):
        vals=[]
        for q in groups:
            x=score_table(q,off,draw,key)
            if off[0]==0.:
                h,*rest=predict(q,draw)
                for j in range(3):
                    tol=max(tol,np.max(abs(h[:,j]-x[j][0])/np.maximum(1.,abs(h[:,j]))))
                assert tol<.00002,(tol,q.site,q.band)
            vals.append(x[:2])
        b,c=np.sum(vals,axis=0)
        scores.append(likelihood(b,c,draw[:,-1]/24.))
    out={k:np.concatenate([r[k]for r in scores])for k in scores[0]}
    return out,tol
def rank(y,k):
    n=sum(k);g=sum(y[k]>=y[0])
    return dict(n=n,ge=g,p=(g+1.)/(n+1.),q95=np.percentile(y[k],95.),max=max(y[k]))
def settings(full=False):
    out=[('main',k)for k in ('default','annual','season','detector')]
    if full:
        out.extend((q,'default')for q in ['noA','refsilent','refnoM','refnoAM','refnoJ','refnoL','refnoD','refnoH','refnone','ap20','ap30','ap45'])
        out.extend([('main','centre'),('main','reference'),('refnoM','annual')])
    return out
def main(tag,src,key,site,variant,test,ns,nd):
    z=offsets(key,ns);q=make(variant,test,site,src)
    d=draws(key,8192)
    a,error=calc(q,key,d[:nd],ns)
    lab=dict(tag=tag,source=src,key=key,site=site,variant=variant,test=test,shifts=ns,draws=nd,
             ni=q[0].n,nr=q[1].n,check=error)
    big=np.sum([predict(w,d)[0]for w in q],axis=0)
    obs=collapse(big,d[:,-1]/24.,lab)
    totals=[]
    for label in ('free','tied'):
        name='ln_'+('free'if label=='free'else 'flux')
        for mode in ('all','similar'):
            ix=(a['info']>1.e-6)
            ix[0]=False
            if mode=='similar':ix&=(a['info']>.5*a['info'][0])&(a['info']<2.*a['info'][0])
            y=a[label]
            if sum(ix)==0:continue
            x=rank(y,ix)
            g=sum(y[ix]>=obs[name])
            totals.append(dict(**lab,model=label,subset=mode,score=y[0],exact=obs[name],change=y[0]-obs[name],ge_exact=g,
                    rank_exact=(1.+g)/(1.+x['n']),half=a['half'][0],rms_half=np.sqrt(np.mean(a['half'][ix]**2)),
                    depth=a['depth'][0],measured=obs['nominal'],error=obs['sigma'],**x))
    path=R/tag;path.mkdir(exist_ok=True)
    stem=key+'_'+site+'_'+variant+'_'+test
    np.savez_compressed(path/f'phase_{stem}.npz',shift=z,**a)
    save(path/f'checks_{stem}.csv',totals)
    save(path/f'value_{stem}.csv',[obs])
    print(stem,round(error,9),[(r['model'],round(r['score'],3),round(r['exact'],3),round(r['p'],4))for r in totals],flush=True)
def pool(tag,source,sites,key,option):
    variant,test=settings()[option]
    path=R/source
    data=[np.load(path/f'phase_{key}_{site}_{variant}_{test}.npz')for site in sites]
    d=[]
    for k in ['free','tied']:
        x=np.array([z[k]for z in data])
        assert x.shape[0]==len(sites)
        z=np.max(x,axis=0)
        label=dict(tag=tag,source=source,key=key,variant=variant,test=test,model=k,sites=sites)
        for j,site in enumerate(sites):
            own=x[j]
            u=np.arange(len(z))>0
            n=(own[u]>=own[0]).sum()
            g=(z[u]>=own[0]).sum()
            d.append(dict(**label,site=site,observed=own[0],n=sum(u),same=n,p=(n+1.)/len(z),
                other=g,any=(g+1.)/len(z),winner=sites[np.argmax(x[:,0])],score=z[0]))
    dest=R/tag;dest.mkdir(exist_ok=True)
    save(dest/f'max_{key}_{variant}_{test}.csv',d)
if __name__=='__main__':
    tag,src,sites,keys,test,ns,n=sys.argv[1:8]
    j=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    if test=='pool':
        a,b=divmod(j,len(settings()))
        pool(tag,src,sites,keys.split(',')[a],b)
    elif test=='select':
        tasks=[(key,site,v,t) for key in keys.split(',') for site in sites
               for v,t in settings(True) if ((v=='main'and t in ('default','annual'))or
                 (site=='B'and key=='p9'and t=='default'and v in ('noA','ap30','refnoM','refnoAM')))]
        c,s,v,t=tasks[j]
        main(tag,src,c,s,v,t,int(ns),int(n))
    else:
        tasks=list(product(keys.split(','),sites,[settings()[0]]if test=='trial'else settings(test=='full')))
        c,s,(v,t)=tasks[j]
        main(tag,src,c,s,v,t,int(ns),int(n))
