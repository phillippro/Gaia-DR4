"""G 239-25. Integrate the independent velocity noise scales at each
point of the physical prior. The same node reflection applies to every
instrument. SOPHIE scores have the units of the held-out calculation, m/s.
"""
import anchors as an
from anchors import *
import heldout as hd
from scipy.linalg import null_space
from scipy.special import ndtri,expit
from numpy.polynomial.legendre import leggauss
from functools import lru_cache
import ctypes as ct
ll.lib=lambda:fn('marginal.so')
out=HERE/'marginal'
bad=hd.ids.index('1345530')
d=ct.c_void_p
@lru_cache(None)
def rule(n,space):
    u,w=leggauss(n)
    a,b=(.005,10.) if space else (.0004,1.)
    return a*np.exp(.5*(1.+u)*np.log(b/a)),np.log(w*.5)
class Channel:
    """An orthogonal contrast to the fitted offsets, rotated once to
    diagonalize the known, heteroscedastic noise. Jitter adds J^2 I.
    """
    def __init__(self,s,y,sigma,C,space=False):
        self.s=s;self.y=y
        Q=null_space(C.T)
        H=Q.T@((sigma*sigma)[:,None]*Q)
        self.d,Z=np.linalg.eigh(H)
        assert self.d.min()>0.
        self.X=Q@Z
        self.offset=-.5*((len(y)-C.shape[1])*np.log(T)+np.linalg.slogdet(C.T@C)[1])
        self.space=space
        self.diag={}
    def quad(self,n):
        if n not in self.diag:
            j,w=rule(n,self.space)
            D=self.d[:,None]+j*j
            ln=w+self.offset-.5*np.log(D).sum(0)
            self.diag[n]=(-.5/D,ln,j)
        return self.diag[n]
    def score(self,pred,n=96,fixed=None,mean=False):
        R=self.y-pred[:,:,self.s]
        Z=(R.reshape(-1,len(self.y))@self.X)**2
        if fixed is not None:
            D=self.d+np.repeat(fixed**2,2)[:,None]
            return (self.offset-.5*(Z/D+np.log(D)).sum(1)).reshape(len(R),2)
        inv,w,j=self.quad(n)
        z=Z@inv+w
        a=logsumexp(z,axis=1)
        if mean:return a.reshape(len(R),2),(1.e3*np.exp(z-a[:,None])@j).reshape(len(R),2)
        return a.reshape(len(R),2)
class Score:
    def __init__(self,c,j,lag=0.,add=False):
        self.c=c;self.j=j
        assert c in hd.bases and j in (0,1,2,3)
        h=self.h=Anchored(c,j)
        assert h.src==['Gaia','K1','K2'] and not h.law and h.iSig==14 and h.close and h.extra==4
        self.u=h.u.copy()
        self.dim=h.dim-3
        t,y,e,k=h.rv.T
        self.N=len(t)
        self.t=np.ascontiguousarray(np.r_[t,hd.ts+lag])
        self.vel=[]
        for i in range(3):
            q=np.where(k==i)[0]
            assert len(q)>3
            self.vel.append(Channel(q,y[q],e[q],np.ones((len(q),1)),not i))
        self.sop={}
        for flag in ['all','trim','bad200','bad50','bad1000']:
            q=np.arange(len(hd.ts))
            E=hd.es.copy()
            if flag=='trim':q=q[q!=bad]
            elif flag.startswith('bad'):E[bad]=np.hypot(E[bad],float(flag[3:]))
            self.sop[flag]=Channel(self.N+q,hd.ys[q]*.001,E[q]*.001,hd.O[q])
        self.func=h.engine.sky_stellar
        self.func.argtypes=[d,ct.c_int,d,ct.c_int,ct.c_int,d,d,d];self.func.restype=None
    def param(self,U):
        assert U.shape[1]==self.dim
        p=np.tile(self.u,(len(U),1))
        p[:,0]=50.*np.exp(np.log(60.)*U[:,0]);p[:,1]=.85*U[:,1];p[:,2]=U[:,2]-.5
        p[:,3]=.05*np.exp(np.log(19.)*U[:,3])
        p[:,4:6]=.012*np.exp(np.log(50./.012)*U[:,4:6])
        p[:,36:41]=ndtri(U[:,6:11])
        for k,(pos,a,w) in enumerate(self.h.bound):
            f,e,l,q,i,o,u=U[:,11+7*k:18+7*k].T
            P=10.*np.exp(np.log(30.)*f)
            p[:,pos:pos+7]=np.column_stack((P,.8*e,l,a*(P/Y)**(2./3.)*np.exp(q*w),2.*i-1.,T*o,T*u))
        return p
    def sky(self,U):
        p=self.param(U)
        A=np.zeros((len(p),13));V=np.zeros((len(p),2,len(self.t)))
        self.func(self.h.ptr,len(p),p.ctypes.data,self.j,len(self.t),self.t.ctypes.data,A.ctypes.data,V.ctypes.data)
        return p,A,V
    def held(self,V,law,n):
        if law=='none':return 0.
        l=self.sop[law].score(V,n)-(len(self.sop[law].y)-3)*np.log(1.e3)
        if law.startswith('bad'):l-=np.log(2.*len(hd.ts))
        return l
    def vel0(self,V,n):
        return sum(z.score(V,n) for z in self.vel)
    @staticmethod
    def common(c,n=1):
        return np.logaddexp(c[:,0],c[:,1])-np.log(2.)
    def __call__(self,U,law='none',n=96,full=False):
        p,A,V=self.sky(U)
        ok=np.flatnonzero(A[:,0]>-1.e80)
        w=np.full(len(U),-np.inf)
        if len(ok):
            b=self.vel0(V[ok],n)
            if law!='none':b+=self.held(V[ok],law,n)
            w[ok]=A[ok,0]+self.common(b)
        return w if not full else (w,p,A,V)
def compact(U):
    return np.concatenate((U[:,:6],U[:,9:]),axis=1)
def stripA(U):
    return np.concatenate((U[:,:11],U[:,18:]),axis=1)
def validate(c,j,rep):
    g=Score(c,j);rng=np.random.default_rng(sr.seed(c,j,0,240269))
    h=g.h;count=0;Z=[];l=[];params=[];meta=[];missing=0.
    if rep>=0:
        with np.load(sr.root(c,j,rep)) as w:
            m=w['meta'];samples=w['U'];wt=w['w']
            ix=rng.choice(len(wt),100,p=wt)
            Z=samples[ix];l=w['ll'][ix];params=w['p'][ix];meta=m[ix]
            if j&1:
                b=Score(c,j-1);test=stripA(compact(samples));keep=wt>1.e-16
                for u,v in zip(np.array_split(test[keep],12),np.array_split(wt[keep],12)):
                    if len(u):missing+=v[b.sky(u)[1][:,0]<-1.e80].sum()
    else:
        for z in rng.uniform(.08,.92,(48000,h.dim)):
            v,p,m=h.get(z)
            if v<-1.e80:continue
            Z.append(z);params.append(p);meta.append(m);l.append(v)
            if len(Z)>=36:break
        assert len(Z)==36
    Z=np.asarray(Z);params=np.asarray(params);meta=np.asarray(meta)
    z=compact(Z)
    f,p,A,V=g(z,full=True)
    assert np.isfinite(f).all()
    p[:,49:52]=params[:,49:52]
    vref=hd.orbit(g.t,params,meta,j)
    fixed=sum(ch.score(V,fixed=params[:,49+s]) for s,ch in enumerate(g.vel))
    def err(x,y):return np.max(abs(x-y))
    diff=(A[:,0]+g.common(fixed)-l)
    fields={'par':err(params,p),'state':err(A[:,1:],meta[:,[4,5,6,7,36,37,38,39,40,50,51,8]]),
          'v':err(V,vref),'fixed':max(abs(diff)),'rel':max(abs(diff)/np.maximum(1.,abs(np.asarray(l)))),
          'branch':err(expit(fixed[:,0]-fixed[:,1]),meta[:,61])}
    assert fields['v']<3.e-7 and fields['state']<1.e-6 and fields['par']<1.e-9
    assert fields['rel']<2.e-7 and fields['branch']<2.e-6
    assert max(abs(diff))<(2.e-5 if rep>=0 else .4),fields
    a=g.vel0(V,96);b=g.vel0(V,160)
    for law in ['none','all','trim','bad200']:
        fields[law]=err(g.common(a+g.held(V,law,96)),g.common(b+g.held(V,law,160)))
        if rep>=0:assert fields[law]<2.e-4,(law,fields)
    direct,u=hd.score(V[:12,:,g.N:].reshape(-1,37)*1.e3,96)
    for law,k in [('trim','trim'),('all','all'),('bad200','named')]:
        e=err(g.held(V[:12],law,96).ravel(),direct[k])
        fields['direct_'+k]=e
        assert e<1.e-4+1.e-9*max(abs(direct[k])),(law,e)
    if rep>=0:
        b0=g.common(a+g.held(V,'bad200',96))[:12]
        b1=g.common(a[:12]+direct['bad200'].reshape(-1,2))
        fields['other_visits']=err(b0,b1)
    print(c,j,rep,len(Z),missing,fields,flush=True)
    return dict(case=c,j=j,rep=rep,n=len(Z),outside=missing,**fields)
if __name__=='__main__':
    out.mkdir(exist_ok=True)
    rows=[validate(c,j,r) for c in hd.bases for j in range(4) for r in ([-1,0,1,2] if sys.argv[1]=='check' else [-1])]
    write(out/sys.argv[2],rows)

