"""Gaussian epoch covariance and Keplerian radial velocities for the K data.

Use both targets with their original times and signs. Each source gets an
independent constant spectral zero (unless explicitly weakly tied). A
shared change of setup can affect both. A further change local to B is an
explicit competing model. No differenced velocity is counted a second time.
"""
import numpy as np
from kseries import Star
from scipy.linalg import block_diag,solve_triangular
from kcounter import tcb,KV,T,L_B,shape
class Spectra:
    def __init__(self,op='main',noise='std'):
        self.A=a=Star('w12A',op,noise)
        self.B=b=Star('w12B',op,noise)
        self.na=len(a.i)
        self.z=np.r_[a.y,b.y]
        self.C=block_diag(a.cov,b.cov)
        self.m=np.r_[a.m,b.m]
        self.k=(np.arange(len(self.m))>=self.na).astype(float)
        self.time=tcb(np.r_[a.t,b.t])
        self.dt=np.where(self.k>0.,299.48184,179.98416)/86400./(1.-L_B)
        assert len(self.time)==len(self.z)
        self.design=np.c_[1.-self.k,self.k]
        self.gauss={}
        self.peak=None
    def initialize(self,err=1.5,drift=0.,tie=0.,common=.35,ea=.4):
        # The common, A-only, B-only and alternative 'drift' variances
        # below refer to March minus November, not to each observation.
        c=self.C.copy()
        for a,s in [(self.m-.5,common),((self.m-.5)*(1.-self.k),ea),((self.m-.5)*self.k,np.hypot(err,drift))]:
            c+=np.outer(a,a)*(s*s)
        Z=self.design
        if tie:
            c+=tie*tie*np.outer(self.k,self.k)
            Z=np.ones((len(self.z),1))
        # Integrate over spectral offsets. Near-orthogonal contrast space
        # is also computed as an independent check of the log determinant.
        L=np.linalg.cholesky(c)
        K=solve_triangular(L,np.eye(len(c)),lower=True)
        Q,R=np.linalg.qr(K@Z,mode='complete')
        W=Q[:,Z.shape[1]:].T@K
        norm=-np.log(np.diag(L)).sum()-np.log(np.abs(np.diag(R))).sum()-.5*len(W)*np.log(T)
        J=np.linalg.inv(c)
        J=J-J@Z@np.linalg.inv(Z.T@J@Z)@Z.T@J
        assert np.max(abs(J-W.T@W))<1.e-8 and np.max(abs(W@Z))<1.e-10
        H=np.linalg.qr(Z,mode='complete')[0][:,Z.shape[1]:]
        a=-.5*(np.linalg.slogdet(H.T@c@H)[1]+np.linalg.slogdet(Z.T@Z)[1]+np.log(T)*len(W))
        assert abs(a-norm)<1.e-8
        return W,norm
    def density(self,x,err,drift=0.,tie=0.,common=.35,ea=.4):
        key=(err,drift,tie,common,ea)
        if key not in self.gauss:self.gauss[key]=self.initialize(*key)
        W,norm=self.gauss[key]
        r=(self.z[None,:]-x)@W.T
        return norm-.5*np.sum(r*r,axis=1)
    def moments(self,x):
        # Stellar and substellar velocities using equal times per epoch for
        # visual summaries only. The likelihood never uses this compression.
        u=self.m;z=self.k;out=[]
        for b in (0,1):
            n,w=[x[:,(u==a)&(z==b)].mean(axis=1) for a in (0,1)]
            out.append(w-n)
        return out
def displacement(t,p):
    # Star/BD displacement in AU along the observer-to-source direction.
    P,e,f,L,C,node,w=p.T
    x=shape(t,P,e,-f*P)
    return L*np.sqrt((1.-C)*(1.+C))*(np.sin(w)*x[:,0]+np.cos(w)*x[:,1])
def avgvelocity(t,dt,p):
    return KV*(displacement(t+dt*.5,p)-displacement(t-dt*.5,p))/(dt*(1.-L_B))
def orbit_rv(t,dt,p):
    # Exposure-averaged motion using endpoint differences, even at periastron.
    P,e,f,L,C,node,w=p.T
    t=t[None,:];d=dt[None,:]
    def x(t):
        r=t/P[:,None]+f[:,None]
        m=T*(r-np.floor(r+.5))
        E=m+.85*np.copysign(e[:,None],m)
        for k in range(12):
            y=(E-e[:,None]*np.sin(E)-m)/(1.-e[:,None]*np.cos(E))
            E-=y
            if np.max(abs(y))<1.e-12:break
        assert np.max(abs(E-e[:,None]*np.sin(E)-m))<1.e-10
        return (np.sin(w)[:,None]*(np.cos(E)-e[:,None])+
                (np.cos(w)*np.sqrt(1.-e*e))[:,None]*np.sin(E))
    return KV*(L*np.sqrt((1.-C)*(1.+C)))[:,None]*(x(t+.5*d)-x(t-.5*d))/d/(1.-L_B)
def check_rv(t,dt,p):
    # Independent interval quadrature using the full 3-D rotation and the
    # reference implementation shared with scan validation.
    import check
    w,v=np.polynomial.legendre.leggauss(12)
    a=orbit_rv(t,dt,p)
    errors=[]
    for j,t0 in enumerate(t):
        assert np.max(abs(avgvelocity(t0,dt[j],p)-a[:,j]))<.00001
        for row,H in zip(p,a[:,j]):
            q=t0+dt[j]*.5*w
            A,B=check.orbit(q,*row[:3])
            x=B@check.matrix(row)[2]*KV/(1.-L_B)
            errors.append(abs(x@v*.5-H))
    assert max(errors)<1.e-5,max(errors)
    return max(errors)
