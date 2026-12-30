"""Link the resolved stars on A, the absolute position of B and Doppler data.

The raw detector sequence is A's sole astrometric likelihood. Only B
uses Gaia's published transit positions. The models share a parallax
with an explicit systematic uncertainty. Integrate the zero point and
dispersion in the radial velocities. Both signs of each velocity orbit
are retained. No catalogue proper motion is an extra observation.
"""
from host_arc import host
from paired_signal import *
from ao_motion import ellipse
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp

def zproj(h):
    # Complete the two projected unit vectors of the orbital plane.
    # The 2x2 positive semidefinite remainder has rank one.
    A=h[:,3:].reshape(-1,2,2)
    M=A@A.transpose(0,2,1)
    s,t=np.linalg.eigh(M)
    z=t[:,:,0]*np.sqrt(np.maximum(0.,s[:,1]-s[:,0]))[:,None]
    check=np.max(abs(M+z[:,:,None]*z[:,None,:]-s[:,1,None,None]*np.eye(2)))
    assert check<1.e-6
    return z
def velocity(h,plx,t):
    z=zproj(h)
    v=ellipse(t,h[:,0],h[:,1],h[:,2],True)
    return 4.74047*np.sum(v*z[:,None],axis=2)/np.broadcast_to(plx,(len(h),))[:,None]
class Linear:
    def __init__(self,A,s,jlo,jhi,S=None,nj=30):
        # Flat priors on the same location terms in every contrast.
        # The optional last column has an independent zero-mean prior.
        z,wt=leggauss(nj)
        self.j=jlo*(jhi/jlo)**(.5*(1.+z))
        self.w=w=1./(s[None,:]**2+self.j[:,None]**2)
        b=(A.T[None]*w[:,None,:])
        f=b@A
        if S is not None:f[:,-1,-1]+=S**-2
        self.c=np.linalg.inv(f)
        assert np.all(np.linalg.eigvalsh(f)>0.)
        self.M=self.c@b
        self.ln=.5*((np.log(w)).sum(1)-np.linalg.slogdet(f)[1])+np.log(.5*wt)
        if S is not None:self.ln-=np.log(S)
        self.K=w[:,:,None]*np.eye(len(s))[None]-b.transpose(0,2,1)@self.M
        self.A=A;self.S=S
        self.L=np.linalg.cholesky(self.c)
        self.B=b
        self.W=np.concatenate([b[j].T@self.L[j]for j in range(nj)],1)
    def terms(self,u):
        re=(u@self.W).reshape(len(u),len(self.j),self.A.shape[1])
        return self.ln+.5*((re**2).sum(2)-u**2@self.w.T)
    def test(self,u):
        error=0.
        p=self.terms(u)
        for j in range(0,len(self.j),5):
            G=self.A*np.sqrt(self.w[j])[:,None]
            y=u*np.sqrt(self.w[j])
            if self.S is not None:
                G=np.vstack([G,np.eye(G.shape[1])[-1]/self.S])
                y=np.c_[y,np.zeros(len(y))]
            C=np.linalg.lstsq(G,y.T,rcond=1.e-11)[0]
            s=((y.T-G@C)**2).sum(0)
            error=max(error,max(abs(p[:,j]-(self.ln[j]-.5*s))))
        assert error<1.e-6,error
        return error
    def draw(self,u,g,rng):
        w=np.exp(g-logsumexp(g,axis=1,keepdims=True))
        j=np.minimum(len(self.j)-1,(w.cumsum(1)<rng.random((len(w),1))).sum(1))
        b=rng.normal(size=(len(j),self.A.shape[1]))
        # Group by noise node to avoid a large expanded matrix.
        out=np.empty_like(b)
        for i in set(j):
            ix=j==i
            out[ix]=u[ix]@self.M[i].T+b[ix]@self.L[i].T
        return out,self.j[j]
class Companion:
    def __init__(self,a,key,method='standard',sigma=.2,scaled=False,nj=30):
        self.key=key;self.plx=a.plx
        r=[v for v in rd(P/'input'/f'{key}.csv')if v['mode']==method and v['body']=='B']
        col=lambda k:np.array([float(v[k])for v in r])
        self.n=len(r);self.t=col('t')/Y;self.U=np.c_[col('u'),col('v')]
        self.sigma=np.maximum(col('sigma'),col('scaled')) if scaled else col('sigma')
        self.pf=col('pf')
        self.flags=sum((col('multi')+col('blended'))>0)
        self.paired=int(sum(np.min(abs(a.t[:,None]-self.t[None]),axis=0)<20./86400./Y))
        assert max(abs(norm(self.U)-1.))<5.e-6
        A=np.c_[self.U,self.t[:,None]*self.U,col('colour'),self.pf]
        self.reference=np.r_[np.linalg.lstsq(A[:,:5],col('y')-self.pf*a.plx,rcond=None)[0],a.plx]
        self.u=col('y')-A@self.reference
        self.linear=Linear(A,self.sigma,.025,12.,sigma,nj)
        self.error=self.linear.test(np.vstack([self.u,self.u+np.sin(self.t)]))
    def project(self,h):return np.einsum('ijk,jk->ij',predict(h,self.t),self.U)
    def value(self,pa,signal=0.,rng=None):
        u=self.u-signal-(pa-self.plx)[:,None]*self.pf
        q=self.linear.terms(u)
        l=logsumexp(q,axis=1)
        if rng is None:return l
        x,j=self.linear.draw(u,q,rng);x+=self.reference;x[:,-1]+=pa-self.plx
        return l,x,j
class Doppler:
    def __init__(self,key,nj=24):
        r=[z for z in rd(P/'input/stellar_rv.csv')if z['key']==key and z['rv_outlier']=='no' and z['rv_validity_flag']=='true']
        self.n=len(r);self.error=0.
        if not r:return
        assert key=='w23' and len(r)==70
        col=lambda k:np.array([float(z[k])for z in r])
        self.t=col('obs_time_rv')/Y-7.5
        assert max(abs(col('bjd_tcb')-2455197.5-col('obs_time_rv')))<1.e-7
        self.y=col('rv_kms');self.y-=np.mean(self.y)
        self.linear=Linear(np.ones((len(r),1)),col('sigma_kms'),.01,20.,None,nj)
        self.error=self.linear.test(self.y[None])
        self.ref=logsumexp(self.linear.terms(self.y[None])[0])
    def score(self,r):
        if not self.n:return np.zeros(len(r))
        q=np.logaddexp(self.linear.terms(self.y+r),self.linear.terms(self.y-r))
        return logsumexp(q,axis=1)-np.log(2.)-self.ref
    def both(self,long,fast):
        if not self.n:return np.zeros(len(long))
        return np.logaddexp(self.score(long+fast),self.score(long-fast))-np.log(2.)
class Primary:
    def __init__(self,tag,code,form,rep,N,rng):
        self.a=a=host(code,form)
        f=BASE/'state'/f'{tag}_{code}_{form}_{rep}.npz'
        with np.load(f)as z:
            assert len(z['h'])>=N
            idx=rng.permutation(len(z['j']))[:N]
            d={k:z[k][idx]for k in ('mass','h','frac','ln','j','orig','cal')}
        x=a.vector(a.c.project(predict(d['h'],a.t)),d['frac'])
        self.test=max(abs(a.met.solve(x)-d['ln']))
        assert self.test<2.e-6,self.test
        self.d=d;self.x=x;self.j=d['j'];self.N=N;self.m=a.met
        self.Q=self.j[:,None]**2/(1.+self.j[:,None]**2*self.m.e)
        self.gradient=x@self.m.K+self.m.g
        self.inner=self.gradient@self.m.V
        # Conditional Gaussian update for the jitter and all other
        # optical and astrometric parameters, with the same random draw.
        self.M=a.c.M[:6];self.KV=self.m.K@self.m.V
        self.B=self.m.V.T@self.M.T
        self.r0=d['cal'][:,:6]
    def change(self,v):
        h=v@self.m.K
        w=h@self.m.V
        s=np.sum(-v*(self.gradient+.5*h),1)+np.sum(w*self.Q*(self.inner+.5*w),1)
        b=-v@self.M.T+(w*self.Q)@self.B
        return s,self.r0+b
    def check(self,v):
        # Explicitly solve the full calibration + jitter Gaussian
        # system on several physical draws, including the log ratio.
        c=self.a.c;a=self.a
        gain,pos=self.change(v);err=self.test
        for i in (0,len(v)//2,len(v)-1):
            nj=a.met.L.shape[1]
            L=np.zeros((c.u,c.b+nj));L[:c.b,:c.b]=np.eye(c.b);L[c.b:,c.b:]=a.met.L
            J=L.T@c.K@L;J[c.b:,c.b:]+=np.eye(nj)/self.j[i]**2
            def fit(t):
                y=np.r_[np.zeros(c.b),t]
                db=-np.linalg.solve(J,L.T@(c.K@y+c.f));s=y+L@db
                return -s@(.5*c.K@s+c.f)-.5*sum(db[c.b:]**2)/self.j[i]**2,db[:6]
            z,u=fit(self.x[i]);w,x=fit(self.x[i]+v[i])
            err=max(err,abs(w-z-gain[i]),max(abs(x-u-(pos[i]-self.r0[i]))))
        assert err<3.e-6,err
        return err

