"""Direct high-mass fits in ε Indi B.

Tiny posterior content in a cell does not set its Bayes factor reliably.
Do new fits restricted in physical mass and period. Also ask how a
prior uniform in physical mass fraction changes the broad result.
"""
from bridge import *
spec={
    'sub':('full',60.,130.,'mass',.3,1.),
    'jovian':('full',60.,130.,'mass',1.,1.8),
    'early':('full',10.,40.,'mass',1.,1.8),
    'flat':('full',10.,180.,'flat',.001,1./11.),
    'weighted':('weighted',60.,130.,'mass',1.,1.8),
    'plates':('plates',60.,130.,'mass',1.,1.8),
    'gaia':('gaia',60.,130.,'mass',1.,1.8),
    'local':('full',60.,130.,'log',.001,1./11.),
    'naco':('base',60.,130.,'mass',1.,1.8),
}
D0=O/'targets'
def natural(key):
    tag,a,b,law,l,h=spec[key]
    mmin=J*.075*.35/1.35;mmax=J*.16/1.35
    assert mmin>19. and mmax<126.
    if law=='mass':
        # A rectangular mass interval fits inside the original prior
        # for every allowed binary. This is why 1.8 is considered here.
        assert l/mmax>.001 and h/mmin<1./11.
        k=250./275.*l/(60.*mmax*mmax)**(1./3.)
        t=300./275.*h/(60.*mmin*mmin)**(1./3.)
        assert k>a0 and t<a1
        return k,t
    return a0,a1
def adjust(key,y,side):
    _,_,_,mode,m0,m1=spec[key]
    l,h=natural(key);v=np.log(h/l)
    m=y[...,5+side] if mode=='mass' else y[...,7+side]
    z=np.log(v/np.log(m1/m0)) if mode!='flat' else np.log(v*np.maximum(m,1.e-80)/(m1-m0))
    return np.where((m>=m0)&(m<m1),z,-1.e105)
class Run(Setup):
    def __init__(self,key,side):
        self.zone=key;self.side=side;case,low,high,*_=spec[key]
        super().__init__(case)
        self.range=(low,high);self.amplitude=natural(key)
        self.u=np.zeros(32);self.height=np.log(np.log(self.amplitude[1]/self.amplitude[0])/np.log(spec[key][5]/spec[key][4]))
    def draw(self,u):
        x=super().draw(u)
        k,t=self.amplitude;x[16]=k*(t/k)**u[16]
        return x
    def f(self,q):
        p=expand(q,self.side)
        z=self.lib.ind_one(self.ptr,p.ctypes.data,self.side,self.u.ctypes.data)
        if z<-1.e80:return -np.inf
        a,b,kind,l,h=spec[self.zone][1:]
        m=self.u[(5 if kind=='mass' else 7)+self.side]
        if m<l or m>=h:return -np.inf
        if kind=='flat':return z+self.height+np.log(m*np.log(h/l)/(h-l))
        return z+self.height
    def draw_sky(self,p):
        return self.many(p,self.side)
def check():
    rec=[]
    for key in spec:
        for k in [1,2]:
            v=Run(key,k)
            r=np.random.default_rng(seed('probe'+key+str(k)))
            u=r.uniform(.000001,.999999,(1500,20))
            draws=np.array([v.draw(z) for z in u])
            p=populate(draws,k)
            l,m=v.draw_sky(p)
            y=np.array([v.f(a) for a in draws])
            z=l+adjust(key,m,k)
            sel=(z>-1.e80)
            assert sum(sel)>120 and np.array_equal(sel,np.isfinite(y))
            err=max(abs(z[sel]-y[sel]))
            assert err<1.e-5
            # With binary mass, distance fixed, log amplitude has constant
            # density in log q. Test the prior integral analytically.
            q,h=v.amplitude;mode,a,b=spec[key][3:]
            G=(m[sel,14]/275.)*np.cbrt(m[sel,3+k]/60.)
            if mode=='mass':G/=m[sel,3+k]
            assert np.all(G*a>=q) and np.all(G*b<=h)
            test=np.max(np.abs(np.log(b*G/(a*G))/np.log(h/q)*np.exp(v.height)-1.))
            assert test<1.e-8
            rec.append(dict(key=key,side=k,n=len(u),kept=sel.sum(),err=err,prior=test,lo=q,hi=h))
    save('targets_check',rec);print(len(rec),max(r['err'] for r in rec),flush=True)
def job(key,k,rep,live):
    run=Run(key,k);tag='indi_'+key+'_'+str(rep)+'_'+str(k)
    method='rwalk' if rep%2==0 else 'rslice'
    opts=dict(walks=77) if method=='rwalk' else dict(slices=7)
    tic=time.time()
    def show(r,n,a,**kwargs):
        if n%4000==0:print(tag,n,a,r.logz,r.delta_logz,round(time.time()-tic,2),flush=True)
    sl=dynesty.NestedSampler(run.f,run.draw,20,nlive=live,sample=method,**opts,
          bound='multi',bootstrap=0,enlarge=1.4,rstate=np.random.default_rng(seed(tag)))
    sl.run_nested(dlogz=.03,print_func=show)
    z=sl.results
    take=z.logwt>z.logz[-1]-42.;w=np.exp(z.logwt[take]-logsumexp(z.logwt[take]))
    p=populate(z.samples[take],k);ll,m=run.draw_sky(p)
    np.testing.assert_allclose(ll+adjust(key,m,k),z.logl[take],rtol=0.,atol=1.e-5)
    case,lo,hi,law,l,h=spec[key]
    r0=rep if case=='full' else rep%2
    null,=read(f'fits/{case}_{r0}_0')
    assert int(null['nobs'])==len(run.d)
    dif=z.logz[-1]-float(null['lnZ'])
    row=dict(setting=key,case=case,rep=rep,side=k,lo=lo,hi=hi,law=law,l=l,h=h,
             live=live,method=method,seed=seed(tag),n=len(p),ncall=sum(z.ncall),
             ess=1./(w@w),maxw=max(w),seconds=time.time()-tic,
             lnZ=z.logz[-1],error=z.logzerr[-1],ref=r0,null=null['lnZ'],lnBF=dif,bf=np.exp(dif))
    j=13+7*(k-1)
    values=dict(P=p[:,j],ecc=p[:,j+1],cosi=p[:,j+4],mass=m[:,5+k],
            frac=m[:,7+k],alpha=m[:,11+k],host=m[:,3+k],plx=m[:,14],
            shared=p[:,6],ja=p[:,4],jb=p[:,5],jimg=p[:,7])
    for lab,a in values.items():
        for s,v in zip(['05','16','50','84','95'],quant(a,w)):row[lab+s]=v
    D0.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(D0/(tag+'.npz'),p=p,w=w,ll=ll,m=m,logz=z.logz[-1],observations=digest(run.d))
    save('targets/'+tag,[row])
    print(tag,round(row['lnBF'],4),round(row['seconds'],2),flush=True)
if __name__=='__main__':
    if sys.argv[2]=='check':check()
    else:
        keys=sys.argv[2].split(',');idx,k=divmod(int(sys.argv[1]),2)
        rep,i=divmod(idx,len(keys))
        job(keys[i],1+k,rep,int(sys.argv[3]))
