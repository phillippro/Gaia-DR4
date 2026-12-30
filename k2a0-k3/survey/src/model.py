"""Variable projection for AL and shared-ephemeris velocity fits. Time in days from J2017.5."""
import numpy as np,pandas as pd
from scipy.optimize import least_squares
from types import SimpleNamespace
TAU=2*np.pi
controls=pd.read_csv("input/controls.csv")
def kepler(M,e):
 E=M+.85*e*np.sign(np.sin(M))
 for j in range(10):
    delta=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    E-=delta
    if np.max(np.abs(delta))<2.e-11:break
 return np.cos(E),np.sin(E)
def coordinates(t,els,rv=False):
 P,e,ph=els.T[:,:,None]
 M=TAU*((t[None,:]/P+ph+.5)%1-.5)
 c,s=kepler(M,e)
 y=np.sqrt(1-e*e)*s
 if rv:return (1-e*e)*c/(1-e*c),y/(1-e*c)
 return c-e,y
def solve(A,b):
 w,_,rank,s=np.linalg.lstsq(A,b,rcond=1e-11)
 return b-A@w,w,rank,s[-1]/s[0]
def orth(A):
 u,s,_=np.linalg.svd(A,full_matrices=False)
 return u[:,s>s[0]*1.e-9]
def calib(r,v):
 ref=controls
 gate=int(v.gate.mode().iat[0])
 dist=((ref.G-r.phot_g_mean_mag)/.5)**2+((ref.c-r.bp_rp)/.4)**2+4*(ref.gate!=gate)
 q=ref.loc[dist.nsmallest(20).index]
 z=q[['s4','c4','s6','c6']].to_numpy()
 mu=np.median(z,0)
 sd=np.maximum(.002,1.4826*np.median(abs(z-mu),0))
 return mu,sd,dict(gate=gate,nearby=int((dist<2).sum()),median_match=float(np.sqrt(dist[q.index].median())),prior_max=float(max(sd)))
class Model:
 def __init__(self,r,v,rv=None,mode='control'):
    self.r=r
    self.t=t=v.t.values
    self.n=n=len(t)
    self.span=T=np.ptp(t)
    self.pmin=10.
    self.pmax=min(1500.,.8*T)
    self.a=a=v.a.values
    self.s,self.c=np.sin(a),np.cos(a)
    self.w=w=1/np.hypot(v.se.values,max(.08,r.astrometric_jitter))
    self.base=np.column_stack([self.s,self.c,v.pf.values,t*self.s/365.25,t*self.c/365.25]+[f(k*a) for k in (3,5) for f in (np.sin,np.cos)])
    H=np.column_stack([f(k*a) for k in (4,6) for f in (np.sin,np.cos)])
    y=v.y.values.copy()
    mu,sd,self.cal=calib(r,v)
    mat=np.eye(n)
    if mode=='control':
        y-=H@mu
        u,d,_=np.linalg.svd(w[:,None]*H*sd,full_matrices=False)
        mat-=(u*(1-1/np.sqrt(1+d*d)))@u.T
    elif mode=='free':self.base=np.c_[self.base,H]
    self.L=mat*w
    self.y=self.L@y
    self.P=P=np.array([r.period,r.period2])
    self.off=-np.array([r.t_periastron,r.t_periastron2])/P
    self.init=np.r_[0.,0.,r.eccentricity,r.eccentricity2,0.,0.]
    b=np.minimum(.35,.3*T/P)
    self.lo=np.r_[-b,0.,0.,-.45,-.45]
    self.hi=np.r_[b,.985,.985,.45,.45]
    self.nr=0 if rv is None else len(rv)
    if self.nr:
        self.rt=rv.t.values
        self.rw=1/np.hypot(rv.radial_velocity_error.values,.2)
        self.ry=rv.radial_velocity.values*self.rw
 def elements(self,z):
    els=np.column_stack([1/(1/self.P+z[:2]/self.span),z[2:4],self.off+z[4:6]])
    if len(z)>6:els=np.vstack((els,[self.span/z[6],z[7],z[8]]))
    return els
 def design(self,z):
    x,y=coordinates(self.t,self.elements(z))
    D=np.stack([x*self.s,x*self.c,y*self.s,y*self.c],axis=1).reshape(-1,self.n).T
    return self.L@np.column_stack((self.base,D))
 def rvdesign(self,z):
    x,y=coordinates(self.rt,self.elements(z),True)
    return self.rw[:,None]*np.column_stack((np.ones(self.nr),np.stack([x,y],1).reshape(-1,self.nr).T))
 def parts(self,z):
    a=solve(self.design(z),self.y)
    b=solve(self.rvdesign(z),self.ry) if self.nr else None
    return a,b
 def fit(self,start=None,ref=None,maxeval=140):
    z=self.init if start is None else start
    lo,hi=self.lo,self.hi
    if len(z)>6:
        lo=np.r_[lo,max(self.span/self.pmax,z[6]-.5),0.,z[8]-.55]
        hi=np.r_[hi,min(self.span/self.pmin,z[6]+.5),.88,z[8]+.55]
    z=np.clip(z,lo,hi)
    sa,sr=1.,1.
    if self.nr:
        a,b=self.parts(z if ref is None else ref)
        sa=max(1.e-4,np.linalg.norm(a[0])/np.sqrt(self.n))
        sr=max(1.e-4,np.linalg.norm(b[0])/np.sqrt(self.nr))
    def fun(z):
        a,b=self.parts(z)
        if self.nr:return np.concatenate((a[0]/sa,b[0]/sr))
        return a[0]
    opt=least_squares(fun,z,bounds=(lo,hi),max_nfev=maxeval,ftol=2e-7,xtol=2e-7,gtol=2e-7)
    a,b=self.parts(opt.x)
    A=self.design(opt.x)
    pars=dict(z=opt.x,els=self.elements(opt.x),R=a[0],beta=a[1],rank=a[2],cond=a[3],rss=a[0]@a[0],ok=bool(opt.success),nfev=opt.nfev,jac=opt.jac,A=A,bound=bool(np.any((hi-opt.x<1.e-5)|(opt.x-lo<1.e-5))))
    if self.nr:pars.update(rv_rss=b[0]@b[0],rv_beta=b[1],rv_rank=b[2])
    return SimpleNamespace(**pars)
 def baseline(self):
    b=self.fit(maxeval=225)
    if not b.ok or not (self.r.converged and self.r.conv3):
        alt=self.init.copy();alt[2:4]=np.clip(alt[2:4],.08,.74);alt[4:]=[.025,-.025]
        v=self.fit(alt,maxeval=360)
        if (v.ok and (not b.ok or v.rss<b.rss)) or (not b.ok and v.rss<b.rss):b=v
    return b
def delta(m,b,d):
 if m.nr:return m.n*np.log(b.rss/d.rss)+m.nr*np.log(b.rv_rss/d.rv_rss)-9*np.log(m.n+m.nr)
 return m.n*np.log(b.rss/d.rss)-7*np.log(m.n)
def amp(d):return np.linalg.svd(d.beta[-4:].reshape(2,2),compute_uv=False)[0]

