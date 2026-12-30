"""Physical integrations for three wide pairs, with no detections assumed."""
from wide import *
from scipy.special import logsumexp
from fit import qtile
import time,sys
ROOT=W.parent/'outputs'/'wide'
def fitfile(n,t,j,r):return ROOT/('%s_%s_%d_%d.npz'%(n,t,j,r))
def name(n,t,j,r):return W/('fit_%s_%s_%d_%d.csv'%(n,t,j,r))
def params(obj,x,y):
    a=dict(zip(obj.names,x.T))
    a.update(dict(zip('pi spi chi chi0 chi1 chi2 chi3 chi4 chi5 mA mB alphaA alphaB KA KB lightG lightK'.split(),y.T)))
    return a
def estimate(n,tag,j,i,live):
    import dynesty
    ROOT.mkdir(exist_ok=True,parents=True);m=Model(n,tag,j);start=time.time()
    seed=1346000+100000*systems.index(n)+1000*choices.index(tag)+30*j+i
    def update(z,ii,count,**kw):
        if ii%2500==0:print(n,tag,j,i,ii,count,z.logz,z.delta_logz,time.time()-start,flush=True)
    kw={'sample':'rslice','slices':7} if i%3==1 else {'sample':'rwalk','walks':68+6*(i%3)}
    print(n,tag,j,i,live,m.dim,seed,kw,flush=True)
    ns=dynesty.NestedSampler(m,m.transform,m.dim,nlive=live,bound='multi',rstate=np.random.default_rng(seed),**kw)
    ns.run_nested(dlogz=.05,print_progress=True,print_func=update)
    f=ns.results;lp=f.logwt-logsumexp(f.logwt);sel=lp>-64.
    x=f.samples[sel];u=f.samples_u[sel];ll=f.logl[sel];w=np.exp(lp[sel]);w/=sum(w)
    b=[m.result(z) for z in x];y=np.stack([a[1] for a in b])
    assert np.max(abs(ll-np.array([a[0] for a in b])))<5e-7
    p=params(m,x,y)
    row=dict(pair=n,tag=tag,model=j,name=MODELS[j],rep=i,seed=seed,live=live,sample=kw['sample'],dim=m.dim,
         logz=f.logz[-1],error=f.logzerr[-1],peak=max(ll),ess=1./(w@w),calls=sum(f.ncall),seconds=time.time()-start)
    for a in m.dat:row['n'+a['name']]=len(a['y']) if a['k']!=4 else len(a['y'])//2
    for key,v in p.items():
        if np.any(v):row.update({key+'_'+k:q for k,q in zip('05 16 50 84 95'.split(),qtile(v,w))})
    if 1 in m.slots:
        for low,high in [(28,34),(39,42),(78,86),(300,445),(445,550),(650,810)]:
            row['p%d_%d'%(low,high)]=w@((p['PB']>=low)&(p['PB']<high))
        for mass in (1.,5.,13.,20.):row['below%d'%mass]=w@(p['mB']<mass)
    np.savez_compressed(fitfile(n,tag,j,i),x=x,u=u,ll=ll,out=y,w=w,logz=f.logz[-1],seed=seed)
    save(name(n,tag,j,i),[row]);print('finished',n,tag,j,i,row['logz'],row['error'],row['ess'],row['seconds'])
if __name__=='__main__':
    a,b,c=(z.split(',') for z in sys.argv[1:4]);i,n,r0=map(int,sys.argv[4:])
    r,t=divmod(i,len(a)*len(b)*len(c));i,j=divmod(t,len(c));k,h=divmod(i,len(b))
    estimate(a[k],b[h],int(c[j]),r0+r,n+r*45)
