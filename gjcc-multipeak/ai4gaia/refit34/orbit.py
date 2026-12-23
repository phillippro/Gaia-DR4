"""Independent marginal Bayesian Kepler fits. Days, years from J2017.5, radians, mas.
Run from here. No ranks, periods, or fit parameters from either search are read.
"""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import json, gzip, time, argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.special import logsumexp, gammaincc, gammainccinv
from scipy.stats import qmc
from sklearn.mixture import GaussianMixture
from gaiamock.dr4 import field_template
DATA=json.load(gzip.open('epoch.json.gz','rt'))
LO,HI=10.,36525.
OLD=3343.78265413
def elements(u):
    P=LO*np.exp(np.log(HI/LO)*u[:,0])
    return P,.90*u[:,1],2*np.pi*u[:,2],.01*np.exp(np.log(3000.)*u[:,3])
def kepler(M,e):
    E=M+.85*e*np.sign(np.sin(M))
    for _ in range(7):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def ellipse(par,t):
    P,e,M,_=elements(par)
    e=e[:,None]
    E=kepler(2*np.pi*(t*365.25)[None,:]/P[:,None]+M[:,None],e)
    return np.cos(E)-e,np.sqrt(1-e**2)*np.sin(E)
def read(sid):
    r=DATA[sid]; m=r['metadata'];ep=r['epochs']
    t,p,f,y,d,tid=[np.array(ep[k]) for k in ['t_ast_yr','psi','plx_factor','ast_obs','ast_err','transit_id']]
    d*=r['summary']['k']
    T=field_template(t,tid,m['bp_rp'])
    return t,p,f,y,d,T
class Data:
    def __init__(self,sid,rho=.25,keep=None):
        t,p,f,y,d,T=read(sid)
        if keep is not None:t,p,f,y,d,T=[a[keep] for a in (t,p,f,y,d,T)]
        self.t=t;self.s=s=np.sin(p);self.c=c=np.cos(p);self.d=d
        self.X=X=np.c_[s,c,t*s,t*c,f,np.sin(3*p),np.cos(3*p),T]
        self.y=y
        g=np.cumsum(np.r_[False,np.diff(t)>.3/365.25])
        V=np.diag(d*d)*(1-rho)+rho*(g[:,None]==g[None,:])*d[:,None]*d
        W=np.linalg.inv(np.linalg.cholesky(V))
        self.wh=W
        self.n=len(t)-X.shape[1]
        # Project the common (flat prior) nuisance subspace out of both data and orbits.
        Q,R=np.linalg.qr(W@X)
        self.Xback=np.linalg.solve(R,Q.T@W)
        self.F=W-Q@(Q.T@W)
        self.yr=self.F@y; self.chi=self.yr@self.yr
        self.zero=float(self.robust(self.chi))
        self.span=np.ptp(t)*365.25
    def robust(self,v):
        # Integrate d(kappa)/kappa between .65 and 30. All models use the same bounds.
        a=self.n/2.
        z=gammaincc(a,v/1800.)-gammaincc(a,v/(2*.65**2))
        return -a*np.log(v)+np.log(np.maximum(z,1e-300))
    def design(self,u):
        x,y=ellipse(u,self.t)
        return np.stack([x*self.c,x*self.s,y*self.c,y*self.s],axis=1)
    def like(self,H,r,full=False):
        # H: batches of p x n. b | kappa,r ~ N(0, (kappa r)^2 I).
        if H.shape[0]==1 and len(r)>1:H=np.broadcast_to(H,(len(r),)+H.shape[1:])
        h=H@self.F.T
        G=h@h.transpose(0,2,1)
        j=np.arange(H.shape[1]);G[:,j,j]+=1./r[:,None]**2
        b=h@self.yr
        mu=np.linalg.solve(G,b[...,None])[...,0]
        chi=self.chi-(mu*b).sum(axis=1)
        if np.min(chi)<=0:raise FloatingPointError('nonpositive residual')
        logdet=np.linalg.slogdet(G)[1]+2*len(j)*np.log(r)
        l=self.robust(chi)-.5*logdet-self.zero
        if full:return l,chi,mu,G
        return l
    def controls(self):
        t,c,s=self.t,self.c,self.s
        A=np.array([t*t*c/2,t*t*s/2])
        J=np.vstack([A,t**3*c/6,t**3*s/6])
        r=np.exp(np.log(.01)+np.log(3000)*(np.arange(512)+.5)/512)
        return [float(logsumexp(self.like(H[None],r))-np.log(len(r))) for H in [A,J]]
    def loglike(self,u):
        return np.concatenate([self.like(self.design(v),elements(v)[3]) for v in np.array_split(u,(len(u)+1023)//1024)])
    def draw(self,u,rng):
        ans=[]
        for v in np.array_split(u,(len(u)+1023)//1024):
            P,e,M,r=elements(v)
            H=self.design(v)
            ll,chi,mu,G=self.like(H,r,True)
            z=rng.uniform(size=len(v))
            a=self.n/2.
            k=np.sqrt(chi/(2*gammainccinv(a,(1-z)*gammaincc(a,chi/1800.)+z*gammaincc(a,chi/(2*.65**2)))))
            b=mu+k[:,None]*np.linalg.solve(np.linalg.cholesky(G).transpose(0,2,1),rng.normal(size=mu.shape+(1,)))[...,0]
            A,B,F,G=b.T
            plus=np.hypot(A+G,B-F);minus=np.hypot(A-G,B+F)
            alpha=(plus+minus)/2
            ci=(plus-minus)/(plus+minus)
            p1=np.arctan2(B-F,A+G);p2=np.arctan2(B+F,A-G)
            omega=(p1-p2)/2;node=(p1+p2)/2
            resto=self.y-np.einsum('bi,bij->bj',b,H)
            mean=resto@self.Xback.T
            L=np.linalg.cholesky(np.linalg.inv((self.wh@self.X).T@(self.wh@self.X)))
            base=mean+(rng.normal(size=mean.shape)@L.T)*k[:,None]
            ans.append(np.c_[P,e,M,r,k,alpha,ci,omega,node,base[:,:5],b])
        return np.vstack(ans)
KEYS='P e M r kappa alpha cosi omega node x0 y0 mux muy plx A B F G'.split()
def resample(logw,n,rng):
    probs=np.exp(logw-logsumexp(logw))
    ix=np.searchsorted(np.cumsum(probs),(np.arange(n)+rng.random())/n)
    return rng.permutation(ix.clip(0,len(probs)-1))
def fit(sid,rep,base=16,ndraw=8192):
    start=time.time();seed=1729+rep*1000+list(DATA).index(sid)
    rng=np.random.default_rng(seed)
    d=Data(sid); za,zj=d.controls()
    u=qmc.Sobol(4,scramble=True,seed=seed).random_base2(base)
    lw=d.loglike(u)
    track=[]
    for stage in range(3):
        # Each proposal is normalized in R^4. Count draws outside the cube as zero.
        fitu=u[resample(lw,4500,rng)]
        mix=GaussianMixture(9,reg_covar=2e-5 if stage==0 else 2e-6,
             n_init=1,max_iter=120,random_state=seed+stage).fit(fitu)
        n=2**(base-1 if stage<2 else base)
        # Inflate components for defensive importance sampling, retain 12.5% prior.
        z,cls=mix.sample(n-n//8)
        z=mix.means_[cls]+(z-mix.means_[cls])*(1.45 if stage==0 else 1.22)
        z=np.vstack([rng.random((n//8,4)),z])
        u=z[((z>0)&(z<1)).all(axis=1)]
        f=1.45 if stage==0 else 1.22
        lq=np.logaddexp(np.log(.125),np.log(.875)+logsumexp(np.stack([
            np.log(w)-4*np.log(f)-2*np.log(2*np.pi)-.5*np.linalg.slogdet(C)[1]-
            .5*np.sum(((u-m)@np.linalg.inv(C))*(u-m),axis=1)/f**2 for w,m,C in zip(mix.weights_,mix.means_,mix.covariances_)]),axis=0))
        lw=d.loglike(u)-lq
        z=float(logsumexp(lw)-np.log(n))
        w=np.exp(lw-logsumexp(lw));ess=float(1./(w@w))
        track.append([z,ess,float(w.max())])
    # Only independent final-stage draws enter the evidence and posterior.
    sel=resample(lw,ndraw,rng)
    draw=d.draw(u[sel],rng)
    dest=Path('cache')/(sid+'_'+str(rep)+'.npz')
    np.savez_compressed(dest,draw=draw,logz=z,acc=za,jerk=zj,track=track,span=d.span,n=len(d.t),seed=seed,base=base)
    print('%02d run%d lnB %5.1f A%5.1f J%5.1f ESS%6.0f P %6.0f %6.0f %6.0f (%.1fs)'%(list(DATA).index(sid)+1,rep,z,za,zj,ess,*np.percentile(draw[:,0],[16,50,84]),time.time()-start),flush=True)
def run(q):return fit(*q)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=4)
    p.add_argument('--rows',nargs='+',type=int,default=range(1,35))
    p.add_argument('--runs',nargs='+',type=int,default=[0,1]);p.add_argument('--power',type=int,default=16)
    args=p.parse_args();Path('cache').mkdir(exist_ok=True)
    todo=[(list(DATA)[i-1],j,args.power) for j in args.runs for i in args.rows]
    with ProcessPoolExecutor(args.jobs) as pool:list(pool.map(run,todo))
