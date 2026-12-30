"""Independent continuous sampling for GQ Lup. This second implementation
uses a separate C++ linear solver with a Student proposal and an analytic
Jacobian. No posterior information from the low-discrepancy run is required.
All estimates condition on one stated activity/offset treatment at a time.
"""
from scan import *
from scipy.special import expit
from scipy.optimize import brentq
import os,json,dynesty
native=ct.CDLL(str(D/'gq.so'))
native.newgq.argtypes=[ptr];native.newgq.restype=ptr
native.freegq.argtypes=[ptr];native.freegq.restype=None
native.seriesgq.argtypes=[ptr,it,it,ct.c_char_p,ptr,ptr,ptr,ptr,ptr,ptr];native.seriesgq.restype=None
def pack(m):
    assert m.gq and m.cc==0.
    n=m.n;ni=len(m.image);ng=sum(m.ga);nr=sum(m.dv);nt=n-ni-ng-nr
    assert all(m.cat[ni:ni+ng]==2) and all(m.cat[ni+ng:ni+ng+nr]==6)
    assert np.all(m.cat[ni+ng+nr:]>=7)
    H=np.zeros((n,10));id=np.zeros(n)
    nh=[]
    for x,group in [(m.ga,m.group),(m.dv,m.nights)]:
        sel=(m.H[x]!=0).any(0)
        assert np.all(m.H[~x][:,sel]==0.)
        nh.append(sum(sel));H[x,:sum(sel)]=m.H[x][:,sel]
        id[x]=np.unique(group,axis=0,return_inverse=True)[1].ravel() if sum(x) else 0.
        assert np.array_equal(id[x][:,None]==id[x],group)
    id[m.jC]=1.
    C=m.C+m.extra
    assert np.all(C[ni:,:ni]==0.) and np.all(C[ni:,ni:]==np.diag(np.diag(C)[ni:]))
    assert not np.any(m.T[ni+ng:])
    y=m.y-m.H@np.linalg.lstsq(m.H,m.y,rcond=None)[0]
    rows=np.c_[y,np.diag(C),id,m.T,H]
    return np.r_[n,ni,ng,nr,nt,5 if ng else 4,nh,m.packed,rows.ravel(),C[:ni,:ni].ravel(),4718.].astype(float)
def cuts():
    d=Short('gqlup')
    return ['base','tight','noRV','noCross','relative400','flat','noAL','relative200','relative800']+[
        'skiprv%d'%a for a in np.unique(d.d['rv_days'][d.dv])]+['skipim%d'%a for a in range(8,12)]
class Density:
    def __init__(self,case,h):
        m=self.m=Short('gqlup',case);self.case=case;self.h=h;self.code=h.encode()
        self.n=14+7*len(h)
        self.grid=pack(m);self.ptr=native.newgq(ad(self.grid));self.free=native.freegq
        self.x=m.xref
        d=m.d
        self.loc=np.array([d['ma'],d['mb']])
        self.dev=np.array([d['sma'],d['smb']])
        self.low,self.high=ndtr((np.array([[.3,3.],[4.,150.]])-self.loc)/self.dev)
        lo=[];width=[]
        for t in h:
            lo.extend([np.log(10.),np.log(.03 if t=='A' else .001),0.,-1.,0.,0.,0.])
            width.extend([np.log(100.),np.log(13./.03 if t=='A' else 100.),.8,2.,TAU,TAU,TAU])
        self.start=np.array(lo);self.span=np.array(width)
    def __del__(self):
        if getattr(self,'ptr',None):self.free(self.ptr)
    def convert(self,U):
        n=len(U);m=self.m;h=self.h
        u=U[:,5:];d=m.d;Q=10+7*len(h)
        a=np.exp(m.lo+U[:,:5]*m.span)
        x=np.empty((n,Q));x[:,:10]=self.x
        x[:,4]=.82*np.tan(np.pi*(u[:,0]-.5));x[:,5]=2.*u[:,1]-1.
        x[:,6:8]=self.loc+self.dev*ndtri(self.low+u[:,2:4]*(self.high-self.low))
        if self.case=='flat':x[:,7]=3.*np.exp(np.log(50.)*u[:,3])
        x[:,10:]=self.start+u[:,4:-5]*self.span
        log=np.log(2.*np.pi*.82*(1.+(x[:,4]/.82)**2))
        if self.case=='noAL':x[:,8]=2.+23.*u[:,-1];log+=np.log(23.)
        return x,a,np.ascontiguousarray(u[:,-5:]),log
    def batch(self,U,full=False):
        if not U.ndim==2 or U.shape[1]!=self.n:raise ValueError(U.shape)
        x,a,t,log=self.convert(U);n=len(U)
        z=np.empty(n);meta=np.zeros((n,8));parts=np.zeros((n,4))
        native.seriesgq(self.ptr,n,x.shape[1],self.code,ad(x),ad(a),ad(t),ad(meta),ad(z),ad(parts))
        z+=log;z[z<-1.e90]=-np.inf
        if full:return z,x,meta,a,parts
        return z
    def __call__(self,x):return self.batch(x[None])[0]
    def reference(self,u):
        m=self.m;h=self.h;d=4 if self.case=='noAL' else 5
        m.cauchy=True
        a=np.exp(m.lo+m.span*u[:5]);x,w=m.sample(np.r_[u[5:-5],.5,u[-5:]][None],h)
        if d==4:x[:,8]=2.+23.*u[-1];w+=np.log(23.)
        P,ld=proj(m.covariance(a),m.H)
        J=P@m.T[:,:d]
        G=J.T@J+np.eye(d)*1.e-10
        L=np.linalg.cholesky(np.linalg.inv(G))
        y=m.evaluate(x,h,1)[0][0]
        center=m.guess[:d]-L@L.T@J.T@P@(y-m.y)
        t=2.*u[-5:][:d]-1.
        step=t/np.sqrt(1.-t*t)
        jac=np.log(2.*np.diag(L)).sum()-1.5*np.log1p(-t*t).sum()
        x[0,m.coord[:d]]=center+L@step
        q,v,f=m.evaluate(x,h)
        if f[0]<-1.e90:return None
        b=P@(q[0]-m.y)
        return float(w[0]+jac+f[0]-ld-.5*b@b),x[0],v[0],np.array([f[0],jac,ld,b@b])
def validate():
    rng=np.random.default_rng(548503)
    rows=[]
    for case in cuts():
        for h in hosts:
            p=Density(case,h)
            u=rng.uniform(.14,.86,(32,p.n))
            res,x,m,a,t=p.batch(u,True)
            errors=[]
            for i,y in enumerate(u[:19]):
                ref=p.reference(y)
                assert (ref is None)==(not np.isfinite(res[i]))
                if ref is None:continue
                r,l,v,parts=ref
                np.testing.assert_allclose(x[i],l,atol=2.e-7,rtol=1.e-10)
                np.testing.assert_allclose(m[i],v,atol=3.e-6,rtol=1.e-8)
                np.testing.assert_allclose(t[i],parts,atol=1.e-5,rtol=2.e-8)
                np.testing.assert_allclose(p(y),res[i],atol=1.e-8)
                errors.append([abs(res[i]-r),np.max(abs(x[i]-l)),abs(parts[1]-t[i,1]),abs(parts[2]-t[i,2])])
            assert errors,(case,h)
            l,s,j,t=np.max(errors,axis=0)
            rows.append(dict(case=case,h=h,n=len(errors),rows=p.m.n,err=l,transform=s,jac=j,det=t))
        print(case,max(a['err'] for a in rows),flush=True)
    write('gq_integrand',rows)
    p=Density('base','AB');u=rng.uniform(size=(4096,p.n))
    st=time.time();p.batch(u);print('batched us',(time.time()-st)*1.e6/len(u),flush=True)
    st=time.time();res=[p(i) for i in u];print('single us',(time.time()-st)*1.e6/len(u),flush=True)
def plan():
    old=[(i,j) for i in range(len(cuts())) for j in (range(5) if i==0 else (range(4) if i<7 else [0,2]))]
    assert len(old)==63 and cuts()[old[57][0]]=='skipim9'
    return old+[(old[57][0],1),(old[57][0],3)]
def path(i,rep):return O/('gq_%02d_%d.npz'%(i,rep))
def nested(i,rep,live):
    idx,j=plan()[i];case=cuts()[idx];h=hosts[j]
    p=Density(case,h)
    seed=751627+1000*rep+i
    method=['rwalk','rslice','rwalk'][rep]
    opts=dict(nlive=live,rstate=np.random.default_rng(seed),sample=method,bound='multi',bootstrap=0,enlarge=1.3)
    if method=='rwalk':opts['walks']=64+8*rep
    else:opts['slices']=6
    t0=time.time();print(case,h,i,seed,live,p.n,plan()[i],flush=True)
    def progress(r,n,c,**kw):
        if n and n%2000==0:print(n,c,round(r.logz,3),round(r.delta_logz,2),round(time.time()-t0,2),flush=True)
    s=dynesty.NestedSampler(p,lambda u:u,p.n,**opts)
    s.run_nested(dlogz=.055,print_func=progress)
    r=s.results
    lw=r.logwt-logsumexp(r.logwt);ok=lw>-50.
    u=r.samples[ok];z,x,m,a,parts=p.batch(u,True)
    np.testing.assert_allclose(z,r.logl[ok],atol=1.e-7,rtol=1.e-11)
    w=np.exp(lw[ok]);w/=w.sum()
    v=stats(p.m,h,x,m,a,w)
    row=dict(index=i,target='gqlup',case=case,h=h,j=j,rep=rep,seed=seed,live=live,n=p.n,lnZ=r.logz[-1],
             err=r.logzerr[-1],ncall=r.ncall.sum(),time=time.time()-t0,ess=1./(w@w),maxw=w.max(),**v)
    O.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(path(i,rep),u=u,x=x,m=m,a=a,z=z,w=w,logz=r.logz[-1],error=r.logzerr[-1])
    write('gq_%02d_%d'%(i,rep),[row])
    print('done',i,rep,row['lnZ'],row['err'],row['ess'],row['time'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':validate()
    else:nested(*map(int,sys.argv[1:]))
