"""Blind box search after restoring the high-background exposures.

Only the static spatial projection and simultaneous detector terms
are supplied to the time fit. No event mask, selected period, TCE,
matched control rank or event-trained principal component enters the
period search. Reserve the original timing for a diagnostic evaluated
after fitting. Use the identical scan for losses, brightenings and
the block-multiplier null.
"""
from ffi_boxes import *
from dip_external import P14,E14,W14,response
from itertools import product
R=U/'reopen'
def blocks(visit,site,source,noise):
    # source='every' retains all archive quality-zero complete images.
    # source='masked' is a control applying the discovery-quality cuts.
    with np.load(R/f'use_{visit}.npz')as h:
        t=h['t'];dt=float(h['dt']);x=h['X'][:,:11];Y=h['Y']
        error=h['monitor'][:,3]
        mask=h['original']if source=='masked'else np.ones(len(t),dtype=bool)
        old=h['original']
    # Combine contiguous exposures. In particular never bridge gaps in
    # Sector 49, even when an event falls across the removed samples.
    ids=np.flatnonzero(mask)
    split=np.flatnonzero(np.diff(t[ids])>1.15*dt)+1
    stride=max(1,round(600./(dt*86400.)))
    index=np.concatenate([np.arange(a,b,stride)for a,b in zip(np.r_[0,split],np.r_[split,len(ids)])])
    n=np.diff(np.r_[index,len(ids)])
    assert np.all(ids[np.r_[index[1:]-1,len(ids)-1]]+1==ids[index]+n)
    def mean(v):return (np.add.reduceat(v[ids],index,axis=0).T/n).T
    # Detector translations and three sky terms enter the linear model.
    # Additional optical terms are available in the full time model.
    p=mean(x[:,[0,1,5,6,7,2,3,4,8,9,10]])
    column={'A':0,'B':1,'C':2,'D':3,'N':4,'both':5,'small':7,'curve':9}[site]
    ref=24. if site in ('B','both','small','curve')else 1.
    raw=mean(Y[:,column]);sig=np.sqrt(mean(error**2)/n)
    q=SimpleNamespace(s=visit,key='w33',site=site,case=source,t=mean(t),dt=dt*n,
              y=raw.astype(float),p=p.astype(float),n=n,sig=sig.astype(float),ref=ref,old=mean(old.astype(float)))
    return q
def build(site,source,method,sel):
    sectors=[15,22,48,49,75,76]
    if sel=='mid':sectors=[48,49]
    if sel=='nomid':sectors=[15,22,75,76]
    if sel=='no76':sectors=sectors[:-1]
    if sel=='early':sectors=sectors[:2]
    if sel=='late':sectors=sectors[-2:]
    data=[blocks(s,site,source,method)for s in sectors]
    v=[process(x,method,True)for x in data]
    gid=np.repeat(np.arange(len(v)),[len(a.t)for a in v])
    cat=lambda k:np.concatenate([getattr(u,k)for u in v])
    y=cat('y');w=cat('w');t=cat('t')
    assert np.min(np.diff(t))>0.
    lab=dict(key='w33',case=source,site=site,method=method,selection=sel,fast=1)
    return SimpleNamespace(lab=lab,t=t,dt=cat('dt'),w=w/w.mean(),y=y,sd=w.mean()**(-.5),blocks=v,
                  gid=gid,freq=1./np.ptp(t),old=np.concatenate([a.d.old[a.ok]for a in v]))
def at_clock(h,t,y,box):
    if box=='exact':
        v=response(t,h.dt,W14,0.)
    else:v=(abs(t)<W14/2.).astype(float)
    w=h.w
    H=w.sum()
    u=v-(w@v/H)
    k=w*u;q=u@k
    depth=-k@y/q;err=h.sd/np.sqrt(q)
    return depth,err,v
def saved(h,tag):
    cycles=np.rint((h.t-E14)/P14).astype(int)
    time0=(h.t-E14)-P14*cycles
    out=[]
    for shape in ('exact','bins'):
        dep,err,w=at_clock(h,time0,h.y,shape)
        part=[]
        for n in np.unique(cycles[w>0]):
            sel=(cycles==n)&(w>0);d=w[sel]
            x=h.w[sel]
            g=x@d**2
            j=np.unique(h.gid[sel])
            assert len(j)==1
            part.append(dict(cycle=n,sector=h.blocks[j[0]].s,nbin=sum(sel),active=x@d,
               loss=-np.sum(x*d*h.y[sel])/g,error=h.sd/g**.5,discovery=(x*d)@h.old[sel]/(x@d),support=g))
        for r in part:out.append(dict(**h.lab,shape=shape,depth=dep,unc=err,z=dep/err,total=len(part),**r))
    root=U/tag;root.mkdir(exist_ok=True)
    path='_'.join(h.lab[g]for g in ('case','site','method','selection'))
    save(root/f'fixed_{path}.csv',out)
def settings():
    a=[('B','every','main',k)for k in ['all','no76','mid','nomid','early','late']]
    a.extend([(k,'every','main','all')for k in ('A','C','D','N','both','small','curve')])
    a.extend([('B','every',m,'all')for m in ('time','linear','long')])
    a.extend([('B','masked','main','all'),('small','masked','main','all')])
    return a
def permutation(h,tag,scheme,rep,num):
    root=U/tag;root.mkdir(exist_ok=True)
    lab=h.lab
    label='_'.join(map(str,[*lab.values(),scheme,rep]))
    sd=seed('openSearch_'+label)
    rng=np.random.default_rng(sd)
    y=h.y[:,None]*block_sign(h.t,num,rng,scheme)
    rows=[];t0=(h.t-E14+.5*P14)%P14-.5*P14
    val,err,_=at_clock(h,t0,h.y,'bins')
    for a in range(0,num,16):
        v=y[:,a:a+16]
        r,f,b,c=boxes(h.t,v,h.w,1,1,'moon')
        for j,g in enumerate(r[0]):
            d,_=assess(h,v[:,j],f,b,g)
            obs,unc,_=at_clock(h,t0,v[:,j],'bins')
            rows.append(dict(**lab,scheme=scheme,rep=rep,draw=a+j,seed=sd,**d,
                             bank=len(f),elapsed=c,fixed=val/err,test=obs/unc))
    save(root/f'null_{label}.csv',rows)
    print(label,num,sum(r['normal']>=r['fixed']for r in rows))
if __name__=='__main__':
    tag,job=sys.argv[1:3]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    if job=='peak':
        h=build(*settings()[i]);search(h,1,'moon',tag);saved(h,tag)
    else:
        menu=list(product(map(int,sys.argv[3].split(',')),['0.45','2']))
        r,j=divmod(i,len(menu));k,w=menu[j]
        h=build(*settings()[k]);permutation(h,tag,w,r,int(sys.argv[4]))
