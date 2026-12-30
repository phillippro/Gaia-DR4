"""Independent optical positions combined with the Gaia likelihoods.

The optical epochs are shared with no Gaia image. Integrate over the
same position, proper motion and parallax as the Gaia data. Treat the
flux ratio separately in every Pan-STARRS band for the resolved B pair.
Retain the correlated errors of a whole night and a whole filter.
"""
from plates_data import plate,SETTINGS
from host_link import Companion,Primary,predict
from scipy.linalg import block_diag
from scipy.special import logsumexp
import numpy as np
class PlateCompanion:
    """Exact extension of the conditional B-position elimination."""
    def __init__(self,g,p):
        self.g=g;self.p=p
        x=g.linear
        self.shift=p.obs-p.X@g.reference
        self.vec=p.X[:,-1]
        self.X=X=p.X
        self.K=K=p.K
        c=np.linalg.inv(np.linalg.inv(x.c)+(X.T@K@X))
        self.C=c;self.L=np.linalg.cholesky(c)
        self.error=0.
        # Use the same flat-prior normalization throughout. The added
        # constant is the normalized Gaussian factor for the optical data.
        self.ln=x.ln+.5*(np.linalg.slogdet(c)[1]-np.linalg.slogdet(x.c)[1]-p.logdet)-p.n*np.log(2.*np.pi)
        # Contract the two normal matrices separately at each noise node.
        self.H=X.T@K
        self.raw=x.B.transpose(0,2,1)
        self.weight0=np.concatenate(list(self.raw@self.L),axis=1)
    def project(self,h):
        return self.g.project(h),predict(h,self.p.t).reshape(len(h),-1)
    def terms(self,pa,signal=0.):
        if isinstance(signal,tuple):short,sky=signal
        else:
            assert signal==0.
            short=sky=0.
        g=self.g
        d=pa-g.plx
        u=g.u-short-d[:,None]*g.pf
        v=self.shift-sky-d[:,None]*self.vec
        x=g.linear
        n=len(x.j)
        q=(u@self.weight0).reshape(len(u),n,-1)
        q+=np.einsum('ni,kij->nkj',v@self.H.T,self.L)
        l=self.ln+.5*((q*q).sum(-1)-u**2@x.w.T-np.sum(v*(v@self.K),1)[:,None])
        return l,u,v,q
    def value(self,pa,signal=0.,rng=None):
        l,u,v,z=self.terms(pa,signal);g=self.g;x=g.linear
        h=logsumexp(l,axis=1)
        if rng is None:return h
        j=np.minimum(len(x.j)-1,(np.exp(l-h[:,None]).cumsum(1)<rng.random((len(l),1))).sum(1))
        a=np.arange(len(h))
        c=np.einsum('nij,nj->ni',self.L[j],z[a,j]+rng.standard_normal((len(h),6)))
        c+=g.reference;c[:,-1]+=pa-g.plx
        return h,c,x.j[j]
    def test(self,pa,signal=0.):
        # Compare to an independent prediction in observation space
        # using the Gaia-only conditional posterior covariance.
        h,u,v,_=self.terms(pa,signal)
        g=self.g;x=g.linear
        prior=x.terms(u)
        idx=np.unique(np.r_[0,len(h)-1,np.argmax(h.max(1))])
        for j in range(0,len(self.L),4):
            G=self.p.C+self.X@x.c[j]@self.X.T
            D=v[idx]-(u[idx]@x.M[j].T)@self.X.T
            y=np.linalg.solve(np.linalg.cholesky(G),D.T).T
            ln=prior[idx,j]-.5*(np.sum(y*y,axis=1)+np.linalg.slogdet(G)[1]+len(G)*np.log(2.*np.pi))
            self.error=max(self.error,max(abs(h[idx,j]-ln)))
        assert self.error<2.e-6,self.error
        return self.error
def coordinates(cal):
    return np.c_[cal[:,:4],np.zeros(len(cal)),cal[:,4]]
def change(arc,d,x,delta):
    """Shift a conditional Gaussian sky draw, preserving its noise draw.

    This operation uses independent pointing (rho=0) in the detector
    fit. At fixed image orbit and jitter the covariance is unchanged.
    """
    m=arc.met;z=d['j'][:,None]**2
    M=arc.c.M[:6]
    diff=((delta@m.K)@m.V)*(z/(1.+m.e*z))
    return d['cal'][:,:6]-delta@M.T+diff@(m.V.T@M.T)
class ColorPosition:
    """Marginalize band-specific light fractions in an unresolved pair."""
    def __init__(self,obj,p,common=.05,independent=.04):
        self.obj=obj
        self.p=p
        self.f=obj['arc'].L
        assert 0.<self.f<1.
        self.mass=obj['d']['frac']
        self.r=predict(obj['d']['h'],p.t)
        self.O=p.X@coordinates(obj['d']['cal']).T
        self.O=self.O.T.reshape(self.r.shape)
        self.y=(p.obs[None]-self.O.reshape(len(self.r),-1)).reshape(self.r.shape)
        self.G=np.repeat(p.U,2,axis=0)
        self.w=common;self.g=independent
        self.ln=-.5*p.logdet-p.n*np.log(2.*np.pi)
        self.ch=0.
        self.root=np.linalg.cholesky(independent**2*np.eye(p.U.shape[1])+common**2*np.ones((p.U.shape[1],p.U.shape[1]))) if independent else None
        self.ncol=self.G.shape[1]
    def evaluate(self,cal=None,signal=None,check=False):
        p=self.p
        G=self.G
        y=self.y.copy() if cal is None else (p.obs[None]-coordinates(cal)@p.X.T).reshape(self.r.shape)
        R=self.r
        y-=(self.f-self.mass)[:,None,None]*R
        if signal is not None:
            q=predict(signal,p.t)
            if self.obj['which']==1:
                y-=(1.-self.f)*q
                R=R-q
            else:
                y-=self.f*q
                R=R+q
        # At each epoch the derivative w.r.t. the unresolved flux
        # fraction is the full separation, including any extra body.
        v=y.reshape(len(y),-1);w=R.reshape(len(y),-1)
        dc=v@p.K
        base=self.ln-.5*np.sum(dc*v,axis=1)
        mean=np.zeros((len(v),self.ncol))
        out=base.copy()
        if self.root is not None:
            D=G@self.root
            for j in range(0,len(y),512):
                s=slice(j,j+512)
                X=w[s,:,None]*D[None]
                H=X.transpose(0,2,1)
                b=(dc[s]*w[s])@D
                K=np.eye(self.ncol)[None]+(H@p.K)@X
                sol=np.linalg.solve(K,b[:,:,None])[:,:,0]
                logdet=np.linalg.slogdet(K)[1]
                out[s]+=.5*(np.sum(b*sol,axis=1)-logdet)
                mean[s]=sol@self.root.T
                if check and not j:
                    for i in [0,len(b)-1,int(np.argmax(logdet))]:
                        W=p.C+X[i]@X[i].T
                        z=np.linalg.solve(W,v[i])
                        value=-.5*(np.linalg.slogdet(W)[1]+z@v[i])-p.n*np.log(2.*np.pi)
                        self.ch=max(self.ch,abs(out[i]-value),max(abs(mean[i]-self.root@X[i].T@z)))
                    assert self.ch<1.e-6,self.ch
        self.raw=base
        self.mean=self.f+mean
        self.residual=v-(w*(mean@G.T))
        return out
def reweight(l):
    q=logsumexp(l)
    w=np.exp(l-q)
    return q,w
def gain(a,b):
    return logsumexp(a)-logsumexp(b)
