"""Anneal a common new signal in paired astrometry with the original RV
data, reusing only the output on the starting side of the comparison.

Reversible particle moves run on a unit cube. The orientation and q
maps are importance proposals and have an explicit Jacobian. In the
close system a full end-point sweep estimates the support correction.
"""
from renew import *
from scipy.special import logsumexp
EDGES={'A0':(0,1),'B0':(0,2),'AB_B':(2,3),'AB_A':(1,3)}
def polar(x,e,undo=False):
    if e==0:return x,0.*x
    u=2.*x-1.;a=np.log1p(1./e)
    if undo:
        v=np.log1p((1.-abs(u))/e);y=(1.-v/a)*np.sign(u)
    else:
        v=a*(1.-abs(u));y=(1.-e*np.expm1(v))*np.sign(u)
    return (y+1.)*.5,np.log(a*e)+v
def light(x,e,undo=False):
    if not e:return x,x*0.
    a=np.log1p(1./e)
    u=np.log1p(x/e) if undo else a*x
    return (u/a if undo else e*np.expm1(u)),np.log(a*e)+u
def insert(X,Z,k):
    return np.concatenate([X[:,:k],Z,X[:,k:]],axis=1)
def drop(U,k):return np.c_[U[:,:k],U[:,k+7:]]
def normal(y):return np.exp(y-logsumexp(y))
def families(ids,w=None):
    v=np.bincount(ids,weights=w);v=v/v.sum()
    return (v>0.).sum(),1./(v@v),max(v)
def next_t(d,t,q):
    def step(b):return (1./(normal((b-t)*d)**2).sum())/len(d)-q
    return 1. if step(1.)>=0. else brentq(step,t,1.,xtol=2.e-13)
def resamp(n,w,rng):
    x=(np.arange(n)+rng.random())/n
    c=np.cumsum(w);c[-1]=1.
    assert np.all(w>=0.)
    return rng.permutation(np.searchsorted(c,x))
def compare(v,u):
    f=lambda x:expit(v-x).mean()-expit(x-u).mean()
    if f(-500.)<=0. or f(500.)>=0.:return np.nan,0.
    r=brentq(f,-500.,500.,xtol=1.e-10)
    return r,2*expit(v-r).mean()
class Move:
    def __init__(self,key,edge,kind):
        j,b=EDGES[edge]
        self.n=Eval(key,j)
        self.m=Eval(key,b)
        self.key=key;self.edge=edge
        self.c=self.n.k if b-j==1 else self.n.d
        self.host=b-j-1
        self.i=self.c+np.arange(7);d=self.m.d
        self.q=self.incl=0.
        if self.host==0:
            if self.m.bc:
                self.incl=[.00025,.00001,.004][kind]
                self.q=[0.,.10,.03][kind]
            elif key!='j15':
                self.q=[0.,.10,.025][kind]
                self.incl=[0.,.065,0.][kind]
        self.angle=list(self.c+np.array([2,5,6]))
        if self.n.j:self.angle+=list((self.m.k+7 if self.host==0 else self.m.k)+np.array([2,5,6]))
        if key=='j15':self.angle+=[2]
        if self.m.bc:self.angle+=[12,16,19,20] # b node, c phase/node/peri
        # All values live in a cube. Periodic wrapping is used only on
        # coordinates with periodic physical support.
        self.rest=np.setdiff1d(np.arange(d),self.i)
        self.small=np.arange(7 if self.m.bc else (6 if self.key=='j15' else self.n.k))
        self.band={'env':self.rest,'sweep':self.i,'entire':np.arange(d),
                   'base':self.small,'theta':self.c+np.array([2,4,5,6]),
                   'active':np.arange(self.n.k,d)}
        if self.m.bc:self.band.update(b=np.arange(7,14),c=np.arange(14,21))
        elif self.key=='j15':self.band.update(b=np.arange(4),c=np.arange(6,11))
        else:self.band.update(b=self.small,c=self.i)
    def warp(self,U,undo=False):
        V=U.copy();k=self.c
        V[:,k+4],lp=polar(U[:,k+4],self.incl,undo)
        V[:,k+3],lq=light(U[:,k+3],self.q,undo)
        return V,lp+lq
    def high(self,U):
        V,w=self.warp(U)
        return self.m(V)+w
    def prior_check(self,U):
        a,w=self.warp(U);b,v=self.warp(a,True)
        x=max(abs(U-b).max(),abs(v-w).max())
        assert x<2.e-7
        return x
    def suggest(self,U,other,z,rng):
        n,d=U.shape;X=U.copy();k=self.c
        if z=='new':X[:,k:k+7]=rng.random((n,7))
        elif z=='single':
            X[np.arange(n),rng.choice(self.i,n)]=rng.random(n)
        elif z in ('normal','all','sky'):
            i=self.i if z=='normal' else np.arange(d) if z=='all' else self.rest
            s=rng.choice([.006,.02,.08,.24,.58],(n,1))
            X[:,i]=ndtr(np.sqrt(1.-s*s)*ndtri(X[:,i])+s*rng.normal(size=(n,len(i))))
        elif z=='freq':
            s=np.exp(rng.uniform(np.log(.0003),np.log(.15),n))
            X[:,k]+=s*rng.normal(size=n)
        elif z=='orbit':
            s=np.exp(rng.uniform(np.log(.004),np.log(.30),(n,1)))
            X[:,k:k+7]+=s*rng.normal(size=(n,7))*[.105,1.,1.,.8,.7,1.,1.]
        elif z=='flip':
            # Reversing both angles preserves the sky track.
            X[:,k+5:k+7]+=.5
        else:
            i=self.band[z];m=len(other)
            a=rng.integers(0,m,n);b=(a+rng.integers(1,m,n))%m
            step=rng.choice([.14,.45,.87,1.33],(n,1))*(2.38/np.sqrt(2.*len(i)))
            X[:,i]+=step*(other[a][:,i]-other[b][:,i])+rng.normal(size=(n,len(i)))*2.e-7
        X[:,self.angle]%=1.
        return X
    def refresh(self,U,lo,hi,t,moves,rng):
        codes=['new','sweep','env','normal','base','orbit','single','b','sweep','freq','c','entire',
               'flip','theta','base','sky','active','all','orbit','normal','new','single','env','sweep']
        order=rng.integers(len(codes))
        acc=defaultdict(int);calls=defaultdict(int)
        for step in range(moves):
            z=codes[(order+step)%len(codes)]
            dep=z in self.band
            stays=(z in ('freq','orbit','sweep','theta','new','normal','flip','single') or
                   (z=='active' and not self.n.j))
            ix=np.array_split(rng.permutation(len(U)),2) if dep else [np.arange(len(U))]
            for s,I in enumerate(ix):
                V=self.suggest(U[I],U[ix[1-s]] if dep else None,z,rng)
                ok=((V>0.)&(V<1.)).all(1)
                calls[z]+=len(I)
                if not ok.any():continue
                I=I[ok];V=V[ok]
                H=self.high(V)
                if t<1.:
                    G=lo[I] if stays else self.n(drop(V,self.c))
                    loga=(G-lo[I])*(1.-t)+(H-hi[I])*t
                else:loga=H-hi[I]
                use=np.log(rng.random(len(I)))<loga
                p=I[use];U[p]=V[use];hi[p]=H[use]
                if t<1.:lo[p]=G[use]
                acc[z]+=len(p)
        return {'acc_'+k:acc[k]/calls[k] for k in calls}
def metrics(p,m,h,j,key):
    D0={}
    def add(name,val):
        for tag,v in zip(['05','16','50','84','95'],np.quantile(val,[.05,.16,.5,.84,.95])):D0[name+tag]=v
    add('sA',p[:,4]);add('sB',p[:,5]);add('MA',m[:,0]);add('MB',m[:,1]);add('plx',m[:,4]);add('rvlog',m[:,-1])
    if h.h.close:add('Pwide',p[:,0]);D0['starB']=(m[:,1]>80.).mean()
    if h.bc:
        add('Pb',p[:,80]);add('Pc',p[:,88]);add('eb',p[:,81])
        add('mc',p[:,91]*(h.h.meta[2]*J)/(h.h.meta[2]*(p[:,88]/Y)**2)**(1./3.))
    for v in h.h.planets:
        k=14+7*v;a='AB'[v];u=p[:,k:k+7];t=u[:,0]
        add('P'+a,t);add('m'+a,m[:,2+v]);add('e'+a,u[:,1])
        add('i'+a,np.rad2deg(np.arccos(u[:,4])))
        add('q'+a,m[:,9+v]);add('alpha'+a,u[:,3]*(1. if h.h.close else m[:,4]))
        add('K'+a,1.e3*T*ll.KV*u[:,3]/(m[:,4] if h.h.close else 1.)/t*np.sqrt((1.-u[:,4]**2)/(1.-u[:,1]**2)))
        D0[a+'_pole5']=(abs(u[:,4])>np.cos(np.deg2rad(5.))).mean()
        D0[a+'_pole15']=(abs(u[:,4])>np.cos(np.deg2rad(15.))).mean()
        D0[a+'_pro']=(u[:,4]>0.).mean()
        edges=np.geomspace(h.h.period[0],h.h.period[1],18)
        for i,x in enumerate(np.histogram(t,edges)[0]):D0[a+'_cell'+str(i)]=x/len(t)
        for center in (23.,53.,90.,122.,170.,256.):D0[a+'_near'+str(int(center))]=(abs(np.log(t/center))<.06).mean()
        if h.bc and v==0:
            D0['radial']=(((1.+u[:,1])*t**(2./3.)>(1.-p[:,81])*p[:,80]**(2./3.))&
                          ((1.-u[:,1])*t**(2./3.)<(1.+p[:,81])*p[:,80]**(2./3.))).mean()
    return D0
def choose(low,edge,rep,n,rng,source):
    if edge=='AB_A' and source!='old':
        prefix=OUT/f'{source}_{low.key}_A0_{rep}.npz'
        with np.load(prefix) as data:
            U,L,v,ids=data['U'],data['L'],float(data['ln']),data['family']
            z=0.;w=np.ones(len(L))/len(L)
    else:
        U,L,w,z=low.archive(rep)
        v=0.;ids=np.arange(len(U))
    ix=resamp(n,w,rng)
    return U[ix],L[ix],ids[ix],z,v
def fit(key,edge,rep,n,moves,run,source,test=False,kernel=Move):
    start=time.time();kind=(rep//3 if key in ('bc','inner','faint') else rep)%3
    seed=sr.seed(key+edge+run,int(test),rep,371821)
    rng=np.random.default_rng(seed)
    path=kernel(key,edge,kind);h=path.m;g=path.n
    X,L,ids,z,v=choose(g,edge,rep,n,rng,source)
    use=rng.choice(n,min(240,n),replace=False)
    e0=max(abs(L[use]-g(X[use])))
    assert e0<.00003
    U=insert(X,rng.uniform(size=(n,7)),path.c);dx=path.prior_check(U)
    hi=path.high(U)
    p=hi-L
    w=normal(p);live=np.isfinite(p)
    retained=live.mean()
    s0,eff0,peak0=families(ids,w)
    assert retained>.08
    startpart=np.flatnonzero(live)
    ridx=resamp(n,np.where(live,1./live.sum(),0.),rng)
    U=U[ridx].copy();hi=hi[ridx];lo=L[ridx];ids=ids[ridx]
    delta=np.log(retained)
    t=0.;ledger=[]
    print('start',key,edge,rep,n,moves,dx,e0,eff0,retained,time.time()-start,flush=True)
    while t<1.:
        d=hi-lo
        target=next_t(d,t,.80)
        v0=(target-t)*d;w=normal(v0)
        add=logsumexp(v0)-np.log(n);delta+=add
        if len(ledger)>110:raise RuntimeError('no convergence')
        ix=resamp(n,w,rng)
        U=U[ix];ids=ids[ix];hi=hi[ix];lo=lo[ix]
        c=path.refresh(U,lo,hi,target,moves,rng)
        par,a,b=families(ids)
        item=dict(seed=seed,stage=len(ledger)+1,t0=t,t1=target,add=add,ln=delta,ess=1./(w@w),parents=par,
             groups=a,peak=b,elapsed=time.time()-start,**c)
        ledger.append(item)
        print(len(ledger),round(target,7),round(delta,5),round(a,1),round(b,4),round(time.time()-start,2),flush=True)
        t=target
    V,jac=path.warp(U)
    last,P,M,_=h(V,True)
    back=g(drop(U,path.c))
    assert np.isfinite(hi).all()
    err=max(abs(hi-last-jac))
    assert err<1.e-5
    ov=np.isfinite(back).mean()
    if key!='j15':assert ov==1.
    assert ov>.70
    val=delta-np.log(ov)
    d=hi-back
    bar,overlap=compare(p,d)
    x=dict(key=key,case=g.case,edge=edge,rep=rep,kind=kind,run=run,source=source,seed=seed,n=n,moves=moves,
           g=g.j,h=h.j,steps=len(ledger),eps=path.incl,low=path.q,err0=e0,err=err,inv=dx,retained=retained,coverage=ov,
           bar=bar,overlap=overlap,ln=val,BF=np.exp(val),ln_start=v,log0=z,enter=np.log(retained),
           direct=logsumexp(p)-np.log(n),direct_parents=eff0,direct_peak=peak0,parents=par,groups=a,peak=b,
           high_calls=h.called,low_calls=g.called,elapsed=time.time()-start)
    x.update(metrics(P,M,h,g.j,key))
    if hasattr(path,'extra'):x.update(path.extra(V,P,M))
    D.mkdir(parents=True,exist_ok=True);OUT.mkdir(parents=True,exist_ok=True)
    mark=f'{run}_{key}_{edge}_{rep}'
    if not test:
        np.savez_compressed(OUT/(mark+'.npz'),U=V,L=last,ln=val,family=ids)
    ll.write(D/('level_'+mark+'.csv'),ledger);ll.write(D/('end_'+mark+'.csv'),[x])
    print('result',round(val,6),round(bar,6),round(overlap,4),time.time()-start,flush=True)
if __name__=='__main__':
    mode,run,keys,edges,count,moves,offset,source=sys.argv[1:9]
    slots=[(a,b)for a in keys.split(',')for b in edges.split(',')]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    key,edge=slots[i%len(slots)]
    fit(key,edge,i//len(slots)+int(offset),int(count),int(moves),run,source,mode=='test')

