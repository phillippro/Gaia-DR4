"""Nuisance-projected period searches on the TESS scene channels.

The FFT only accelerates evaluation on the scan grid. Validate the
normal matrix with direct sums. Refit the peaks with the actual
integration duration, unrounded times, and additional harmonics.
"""
from ffi_series import *
from scipy.fft import next_fast_len,rfft
from scipy.optimize import minimize_scalar
from scipy.sparse import csc_matrix
from itertools import product
SPOT=1.2607845077307545
TESTS=dict(rv1=SPOT,rv2=1.7798614280380036,rv3=2.657368972429797,rv4=2.022,
           near=1.02953080030404,star=1.0315,spot=1.0302,combined=1.2946)
def spread(t,dx,n):
    # Interpolate the complex exponential on a fine grid. The half
    # wavelength at the largest second harmonic spans 2.8 cells.
    h=t/dx
    start=np.floor(h).astype(int)-8
    nodes=np.arange(18)
    z=(h-start)[:,None]-nodes
    w=np.prod(nodes[:,None]-nodes+np.eye(len(nodes)),axis=1)
    a=np.cumprod(z[:,:-1],axis=1)
    b=np.cumprod(z[:,::-1][:,:-1],axis=1)[:,::-1]
    A=np.c_[np.ones(len(t)),a]*np.c_[b,np.ones(len(t))]/w
    assert max(abs(A.sum(1)-1.))<1.e-9
    return csc_matrix((A.ravel(),((start[:,None]+nodes)%n).ravel(),len(nodes)*np.arange(len(t)+1)),shape=(n,len(t)))
class Period:
    def __init__(self,h,fmin=1./12.,fmax=10.,res=7):
        self.h=h
        self.lab=h.lab
        self.epoch=float(np.floor(h.t.min()))
        self.t=h.t-self.epoch;self.dt=h.dt
        self.n=n=next_fast_len(int(np.ceil(np.ptp(h.t)*res/.0084)),real=True)
        self.step=.0084
        df=1./(n*self.step)
        j0=int(np.ceil(fmin/df));j1=int(np.floor(fmax/df))+1
        self.f=np.arange(j0,j1)*df
        self.j=slice(j0,j1);self.k=slice(2*j0,2*j1,2)
        self.B=spread(self.t,self.step,n)
        self.w=h.w/h.sd**2;self.sw=np.sqrt(self.w)
        self.axis=[np.flatnonzero(h.gid==k)for k in range(len(h.blocks))]
        self.Q=[np.linalg.qr(self.sw[i,None]*a.X,mode='reduced')[0] for i,a in zip(self.axis,h.blocks)]
        self.r=self.project(self.sw*h.y)
        self.chi0=sum(self.r**2)
        # cos^2, sin^2, sin*cos at every trial frequency.
        u=self.transform(self.w,second=True)
        self.h11=.5*(self.w.sum()+u.real)
        self.h22=.5*(self.w.sum()-u.real)
        self.h12=.5*u.imag
        for i,Q in zip(self.axis,self.Q):
            z=np.zeros(len(self.t))
            for v in Q.T:
                z[i]=self.sw[i]*v
                b=self.transform(z)
                self.h11-=b.real*b.real;self.h22-=b.imag*b.imag;self.h12-=b.real*b.imag
            z[i]=0.
        self.det=self.h11*self.h22-self.h12**2
        assert min(self.det)>1.e-8
        self.pow,self.a,self.b=self.evaluate(self.r)
        self.norm=max(self.pow)
        self.check()
    def transform(self,z,second=False):
        return rfft(self.B@z,workers=1)[self.k if second else self.j].conj()
    def project(self,X):
        u=X.copy()
        for i,Q in zip(self.axis,self.Q):u[i]-=Q@(Q.T@X[i])
        return u
    def evaluate(self,r):
        s=self.transform(self.sw*r)
        x=(s.real*self.h22-s.imag*self.h12)/self.det
        y=(s.imag*self.h11-s.real*self.h12)/self.det
        return s.real*x+s.imag*y,x,y
    def explicit(self,f,m=1,smear=True):
        q=f*np.arange(1,m+1)
        theta=TWO*self.t[:,None]*q
        w=self.sw[:,None]*(np.sinc(self.dt[:,None]*q)if smear else 1.)
        X=self.project(np.column_stack([w[:,j]*func(theta[:,j])for j in range(m)for func in (np.cos,np.sin)])) if smear else self.project(np.c_[w*np.cos(theta),w*np.sin(theta)])
        H=X.T@X;rhs=X.T@self.r
        c=np.linalg.solve(H,rhs)
        d=rhs@c
        return d,c,H,X
    def check(self):
        err=[];errH=[];n=len(self.f)
        for i in [0,3,n//2,n-2,n-1,int(np.argmax(self.pow))]:
            d,c,H,X=self.explicit(self.f[i],1,False)
            err.append(abs(d-self.pow[i])/max(1.,abs(d)))
            errH.append(np.max(abs(H-np.array([[self.h11[i],self.h12[i]],[self.h12[i],self.h22[i]]])))/np.trace(H))
        self.prec=max(err);self.mat=max(errH)
        assert self.prec<1.e-6 and self.mat<2.e-6,(self.prec,self.mat)
    def row(self,name,f0,f,m=1):
        d,c,H,X=self.explicit(f,m)
        amp=np.hypot(*c[:2])
        v=c[:2]/amp
        C=np.linalg.inv(H)
        se=np.sqrt(v@C[:2,:2]@v)
        main=dict(**self.lab,label=name,period=1./f,reference=1./f0,harmonics=m,n=len(X),epoch=self.epoch,
              span=np.ptp(self.t),power=d,chi=self.chi0,amplitude=amp,se=se,cos=c[0],sin=c[1],
              phase_max=np.arctan2(c[1],c[0])/TWO,grid=len(self.f),step=self.f[1]-self.f[0],
              check=self.prec,matrix=self.mat)
        for j in range(1,4):
            main['K'+str(j+1)]=np.hypot(*c[2*j:2*j+2])if m>j else ''
        out=[];ind=0.;cv=0.
        for i,a in zip(self.axis,self.h.blocks):
            B=X[i];u=self.r[i]
            G=B.T@B;r=B.T@u;z=np.linalg.solve(G,r)
            pred=B@c
            train=np.linalg.solve(H-G,X.T@self.r-r) if len(self.axis)>1 else None
            free=z@r
            if train is not None:
                p=B@train
                test=p@(2.*u-p)
                cv+=test
            else:test=''
            ind+=free
            out.append(dict(**self.lab,label=name,harmonics=m,period=1./f,sector=a.s,n=len(i),epoch=self.epoch,
                            amplitude=np.hypot(*z[:2]),phase_max=np.arctan2(z[1],z[0])/TWO,
                            cos=z[0],sin=z[1],se_cos=np.sqrt(np.linalg.inv(G)[0,0]),
                            gain=pred@(2.*u-pred),own=free,test=test))
        assert abs(sum(x['gain']for x in out)-d)<1.e-5
        main.update(free=ind,holdout=cv if len(self.axis)>1 else '',npos=sum(r['gain']>0. for r in out),
                    ntest=sum(r['test']!=''and r['test']>0. for r in out))
        return main,out
    def report(self):
        peaks=[];sectors=[];used=[]
        ix=np.where((self.pow>=np.roll(self.pow,1))&(self.pow>=np.roll(self.pow,-1)))[0]
        dt=self.f[1]-self.f[0]
        for i in ix[np.argsort(-self.pow[ix])]:
            f=self.f[i]
            if any(abs(f-g)<.70/np.ptp(self.t) for g in used):continue
            used.append(f)
            df=lambda u:-self.explicit(f+u)[0]
            z=minimize_scalar(df,method='bounded',bounds=(-dt,dt),options=dict(xatol=dt*1.e-5))
            name='peak'+str(len(used))
            for m in ([1,2,4] if len(used)<=2 else [1]):
                a,b=self.row(name,f,f+z.x,m)
                peaks.append(a)
                if len(used)<=5:sectors+=b
            if len(used)==12:break
        for name,p in TESTS.items():
            for m in (1,2):
                a,b=self.row(name,1./p,1./p,m);peaks.append(a);sectors+=b
        return peaks,sectors
    def null(self,scheme,n,rep):
        sd=seed(str([self.lab,'harmonic',scheme,rep]))
        y=block_sign(self.t,n,np.random.default_rng(sd),scheme)
        out=[]
        for j,z in enumerate(y.T):
            a,_,_=self.evaluate(self.project(z*self.r))
            i=np.argmax(a)
            t=dict(**self.lab,scheme=scheme,rep=rep,seed=sd,draw=j,obs=self.norm,power=a[i],period=1./self.f[i])
            for k,p in TESTS.items():
                # Include a narrow frequency interval for prospective
                # velocity/photometry comparisons. This is conditional
                # on a frequency picked outside the light curve.
                u=abs(self.f-1./p)<1.5/np.ptp(self.t)
                t[k]=max(a[u]);t[k+'_obs']=max(self.pow[u])
            out.append(t)
        return out
def main():
    tag,keys,cases,sites,methods,sel,schemes,num=sys.argv[1:9]
    raw=list(product(*[v.split(',')for v in (keys,cases,sites,methods,sel)]))
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    key,case,site,method,select=raw[i%len(raw)];rep=i//len(raw)
    if site=='host':site={'w23':'M','w33':'H','w30':'T'}[key]
    start=time.perf_counter()
    h=series(key,case,site,method,False,select)
    q=Period(h)
    out=U/tag;out.mkdir(exist_ok=True)
    tag0='_'.join([key,case,site,method,select])
    if rep==0:
        a,b=q.report()
        print(tag0,len(q.f),q.prec,q.mat,max(q.pow),a[0]['period'],a[0]['amplitude'],a[0]['holdout'],time.perf_counter()-start,flush=True)
        save(out/f'power_{tag0}.csv',a);save(out/f'coherence_{tag0}.csv',b)
        save(out/f'scale_{tag0}.csv',[u.info for u in h.blocks])
    if int(num)>0:
        y=[]
        for scheme in schemes.split(','):
            v=q.null(scheme,int(num),rep)
            print(tag0,scheme,np.mean([r['power']>=r['obs']for r in v]),time.perf_counter()-start,flush=True)
            y.extend(v)
        save(out/f'null_{tag0}_{rep}.csv',y)
if __name__=='__main__':main()
