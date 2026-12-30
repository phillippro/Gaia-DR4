"""Empirical AL profiles from other stars, without astrometric centroids.

Use cubic B splines on a subpixel grid. Profiles can vary with the
detector, direction of view, colour, brightness and observing season.
Fit one position, amplitude, sky and tilt per CCD. Estimate the common
profile by robust penalized least squares on *other* sources. Never use
the target to set its own calibration. Retain residual profiles and
a local estimate of the second moment for independent diagnostics.
"""
from pair_shape import *
from collections import Counter
from pathlib import Path

def controls(code,series='kernel'):
    v=[];ix=[];y=[]
    for f in sorted(WIN.glob(series+'_'+code+'_??.npz')):
        with np.load(f)as h:
            v.append(h['Z']);ix.append(h['tid']);y.append(h['y'])
    Z=np.vstack(v)
    s=np.concatenate(ix)
    stable=np.lexsort((Z[:,3],s,Z[:,0]))
    return Z[stable],s[stable],np.vstack(y).astype(float)[stable]
def science(code,key=None):
    key=key or ('a'+code[1:]if code[0]=='A'else 'w'+code[1:])
    raw=rd(WIN/f'{key}_images.csv')
    length,ac={'B33':(12,1),'A33':(18,1),'A34':(18,12)}[code]
    p=[r for r in raw if int(r['imageflag'])==0 and int(r.get('length','12'))==length and int(r.get('ac','1'))==ac]
    def col(k):return np.array([float(r[k]) for r in p])
    s=np.array([int(r['tid'])for r in p])
    Z=np.c_[-1.+col('row')*0.,col('fov'),col('row'),col('j'),col('time')/8.64e13,col('image_angle'),
           col('offset'),col('width'),col('sky'),col('row')*0.,col('row')*0.]
    return Z,s,np.array([col('p'+str(i))for i in range(length)]).T.copy()
def cats(code):
    return {'A33':32,'A34':20,'B33':32}[code]
def features(Z,method):
    v=Z[:,1].astype(int)-1
    j=(Z[:,2].astype(int)-1)*8+Z[:,3].astype(int)-2
    assert min(v)>=0 and max(v)<=1 and min(j)>=0 and max(j)<56
    season=np.clip(((Z[:,4]-1620.)/187.).astype(int),0,12)
    one=np.ones(len(v));zero=v*0
    groups=[(1,zero,one,.002,3.)]
    if method=='shared':return groups
    groups.extend([(2,v,one,.4,6.),(56,j,one,4.,16.),
                   (112,v*56+j,one,10.,24.)])
    if method=='camera':return groups
    groups.append((26,v*13+season,one,7.,20.))
    if method=='season':return groups
    groups.append((1,zero,Z[:,10]/.23,8.,24.))
    groups.append((1,zero,Z[:,9]/.75,12.,30.))
    assert method=='field'
    return groups

def spline(x,num=65,h=3.):
    I=np.clip(x*h+num//2,1.,num-2.-1.e-9)
    a=I.astype(np.int32)
    p=I-a;q=1.-p
    b=np.stack([q**3,4.-6.*p*p+3.*p**3,4.-6.*q*q+3.*q**3,p**3],-1)/6.
    return a-1,b
def spline_eval(theta,x,level=1,h=3.):
    N=theta.shape[1]
    I=x*h+N//2
    y=np.clip(I,1.,N-2.-1.e-9)
    a=y.astype(int);p=y-a
    row=np.arange(len(x))[:,None]
    f=theta[row,a-1];g=theta[row,a];k=theta[row,a+1];l=theta[row,a+2]
    c0=(f+4.*g+k)/6.;c1=(k-f)*.5;c2=(f-2.*g+k)*.5;c3=(-f+3.*g-3.*k+l)/6.
    val=c0+p*(c1+p*(c2+p*c3))
    if level==0:return val
    der=h*(c1+p*(2.*c2+3.*p*c3))
    der[I!=y]=0.
    if level==1:return val,der
    d2=(2.*h*h)*(c2+3.*p*c3)
    d2[I!=y]=0.
    return val,der,d2
def contract(M,y):return np.einsum('ijk,ij->ik',M,y)
def gram(X):return X.transpose(0,2,1)@X
def stsolve(M,b):
    val=np.max(abs(np.diagonal(M,axis1=1,axis2=2)),axis=1)
    A=M+np.maximum(val,1.e-12)[:,None,None]*np.eye(M.shape[1])[None]*1.e-11
    return np.linalg.solve(A,b[:,:,None])[:,:,0]

class Training:
    def __init__(self,Z,ids,y,code,method='field',floor=None):
        self.Z=Z;self.ids=ids;self.group=Z[:,0].astype(int)
        self.code=code;self.method=method
        self.y=y
        self.n,self.m=y.shape
        self.grid=np.arange(self.m)[None,:]
        self.sky=self.grid-(self.m-1)*.5
        self.design=np.c_[np.ones(self.m),self.sky.ravel()/self.m]
        self.num=65
        self.groups=features(Z,method)
        self.rows=np.arange(len(Z))
        self.coeff=[np.zeros((g,self.num))for g,*_ in self.groups]
        t=(np.arange(self.num)-self.num//2)/3.
        self.coeff[0][0]=(1.+(t/.786)**2/9.)**(-4.5)
        self.read=18. if code=='A34'else 7.5
        self.floor=(.012 if code[0]=='A'else .021)if floor is None else floor
        self.peak=np.max(y,axis=1)-np.median(y[:,[0,1,-2,-1]],axis=1)
        self.high=np.maximum(5.,self.peak)
        self.variance=self.read**2+np.maximum(5.,y)+(self.floor*y)**2
        self.w=1./np.sqrt(self.variance)
        self.L=self.design[None]*self.w[:,:,None]
        self.T=gram(self.L)
        self.loc=None
        self.reset()
    def reset(self):
        j=np.clip(np.argmax(self.y,axis=1),1,self.m-2)
        a,b,c=[self.y[self.rows,j+k]for k in (-1,0,1)]
        self.loc=self.seed=j+np.clip(.5*(c-a)/np.maximum(2.*b-a-c,1.),-.5,.5)
        self.moving=self.seed.copy()
    def set(self,theta):
        assert len(theta)==len(self.coeff)
        self.coeff=[np.asarray(t)for t in theta]
        self.rebuild()
    def rebuild(self):
        self.profile=np.zeros((self.n,self.num))
        for (_,ix,x,*_),t in zip(self.groups,self.coeff):
            self.profile+=x[:,None]*t[ix]
    def full(self):
        # Template and shape derivative on the weighted native grid.
        val,d,d2=spline_eval(self.profile,self.grid-self.loc[:,None],2)
        M=np.concatenate([self.L,(val*self.w)[:,:,None]],2)
        t=gram(M);coef=stsolve(t,contract(M,self.w*self.y))
        pred=np.sum(M*coef[:,None,:],axis=2)
        r=self.w*self.y-pred
        H=d*self.w
        H-=np.sum(M*stsolve(t,contract(M,H))[:,None,:],axis=2)
        dc=-np.sum(H*r,axis=1)/(np.maximum(np.sum(H*H,axis=1),1.e-10)*np.maximum(coef[:,-1],.10*self.high))
        return val,d,d2,M,coef,r,H,dc
    def fit(self,k=6):
        self.rebuild()
        for i in range(k):
            *_,dc=self.full()
            new=self.loc+np.clip(dc,-.38,.38)*.88
            self.loc=np.clip(new,np.maximum(self.seed-1.9,.3),np.minimum(self.seed+1.9,self.m-1.3))
        self.S,self.D,self.D2,self.M,self.q,self.r,self.H,self.dc=self.full()
        self.flux=self.q[:,2]
        self.chi=np.sum(self.r**2,axis=1)
        self.snr=self.flux/np.sqrt(np.maximum(np.linalg.inv(gram(self.M)+1.e-14*np.eye(3))[:,2,2],1.e-9))
        self.std=np.sqrt(self.chi/(self.m-4.))
        self.ok=(self.snr>6.)&(self.loc>1.7)&(self.loc<self.m-2.7)&(self.flux>.35*self.high)&(self.flux<2.5*self.high)&(abs(self.dc)<.05)
        assert np.isfinite(self.r).all()
    def robust(self):
        z=self.std
        base=max(.75,np.median(z[self.ok]))
        glob={k:np.median(z[(self.group==k)&self.ok])if np.any((self.group==k)&self.ok)else np.inf for k in set(self.group)}
        scale=np.array([glob[k]for k in self.group])
        t=1./(1.+(z/(1.65*base))**6)
        g=1./(1.+(scale/(1.52*base))**6)
        self.robustness=self.ok*t*g
        self.damp=self.robustness[:,None]/np.sqrt(1.+(self.r/(3.*base))**2)
    def train(self,steps=10,show=True):
        num=self.num
        J=np.diff(np.eye(num),n=2,axis=0)
        smooth=J.T@J
        hist=[]
        for it in range(steps):
            self.fit(k=5 if not it else 2)
            self.robust()
            if show:print(self.code,it,self.n,self.ok.sum(),*np.round(np.quantile(self.std,[.5,.9]),4),
                              round(sum(self.robustness),2),flush=True)
            hist.append(dict(step=it,n=self.n,nuse=self.ok.sum(),med=np.median(self.std),p90=np.quantile(self.std,.90),
                             med_snr=np.median(self.snr),wt=sum(self.robustness)))
            if it==steps-1:break
            pos,M=spline(self.grid-self.loc[:,None],num)
            W=(self.w*self.flux[:,None])**2
            W/=max(np.median(np.min(W[self.ok],axis=1)),1.)
            W*=self.damp
            B=self.r/(np.maximum(self.flux[:,None],5.)*self.w)
            # Penalized profile increments on each camera group.
            # The common effect is always learned first.
            for i,(g,b,x,r,t)in enumerate(self.groups):
                if not it and i>1:continue
                if it<2 and i>=4:continue
                K=g*num
                j=pos+num*b[:,None]
                v1=W*x[:,None];v2=v1*x[:,None]
                y=(W*x[:,None])*B
                def summ(u):return np.bincount(j.ravel(),weights=u.ravel(),minlength=K).reshape(g,num)
                R=np.zeros((g,num));C=np.zeros((g,num,num));a=np.arange(num-3)
                for p in range(4):
                    m=M[:,:,p]
                    R[:,a+p]+=summ(y*m)[:,:-3]
                    for q in range(p,4):
                        h=summ(v2*m*M[:,:,q])[:,:-3]
                        C[:,a+p,a+q]+=h
                        if p!=q:C[:,a+q,a+p]+=h
                old=self.coeff[i]
                reg=r*np.eye(num)+t*smooth
                if i:
                    R-=old@reg
                else:
                    R-=old@(t*smooth)
                delta=.88*stsolve(C+reg,R)
                self.coeff[i]=old+delta
                f=delta[b]
                B-=x[:,None]*sum(M[:,:,k]*f[self.rows[:,None],pos+k]for k in range(4))
        return hist
    def residual(self):
        # Unit for a small centroid-preserving double source is
        # f/(1+f)^2 * (separation_AL / width)^2 in squared pixels.
        M=np.concatenate([self.M,self.H[:,:,None]],axis=2)
        x=.5*self.D2*self.flux[:,None]*self.w
        H=x-np.sum(M*stsolve(gram(M),contract(M,x))[:,None,:],axis=2)
        h=np.sum(H**2,axis=1)
        a=np.sum(H*self.r,axis=1)/np.maximum(h,1.e-15)
        err=1./np.sqrt(np.maximum(h,1.e-15))
        return a,err
def check(T):
    t=T.profile
    X=T.grid-T.loc[:,None]
    f,d,d2=spline_eval(t,X,2)
    dx=1.e-5
    a,b=spline(X)
    z=sum(b[:,:,k]*t[T.rows[:,None],a+k]for k in range(4))
    err=np.max(abs(z-f))
    smooth=(abs(X)<9.7)
    l,h=spline_eval(t,X+dx)
    r,u=spline_eval(t,X-dx)
    g=np.max(abs(((l-r)/(2.*dx)-d)[smooth]))
    gg=np.max(abs(((h-u)/(2.*dx)-d2)[smooth]))
    print('spline checks',err,g,gg,flush=True)
    assert err<1.e-8 and g<1.e-6 and gg<5.e-4
    return err,g,gg

