"""Analytic Ba/Bb common-offset and mass-fraction integrals at fixed
relative velocities. Handles same-exposure covariance. One normalized
Gauss-Legendre quadrature over log jitter. Includes an exact conditional
proposal for f,J in the interacting model where the relative orbit can
itself change with f.
"""
from phase_orbit import *
from scipy.special import ndtr,ndtri,logsumexp
from numpy.polynomial.legendre import leggauss
from scipy.linalg import block_diag
class Pair:
    def __init__(self,shared=0.,nodes=20,mask=None):
        self.shared=float(shared)
        self.ok=np.ones(7,bool) if mask is None else mask
        self.n=len(tr[self.ok])
        y,u=leggauss(nodes);self.jitter=30.*np.exp((y+1.)*.5*np.log(1000./30.))
        self.logw=np.log(.5*u)
        self.y=rv_y[self.ok].ravel()
        self.low=.30;self.high=.60
        mats=[];const=[]
        for j in self.jitter:
            C=np.diag(rv_e[self.ok].ravel()**2+j*j)+np.kron(np.eye(self.n),np.full((2,2),self.shared**2))
            Ai=np.linalg.inv(C);v=Ai.sum(0)
            mats.append(Ai-np.outer(v,v)/v.sum())
            const.append(-.5*(np.linalg.slogdet(C)[1]+np.log(v.sum())))
        self.M=np.asarray(mats);self.ld=np.asarray(const)
    def solve(self,vel,cm):
        v=np.atleast_2d(vel)[:,self.ok]
        g=np.atleast_2d(cm)[:,self.ok]
        # Remove any large common zero point, exactly invisible to a free gamma.
        g=g-g.mean(axis=1,keepdims=True)
        b=self.y-(v[:,:,None]*[0.,1.]+g[:,:,None]).reshape(len(g),-1)
        u=np.repeat(v,2,axis=1)
        h=self.M@u.T
        aa=(h*u.T[None,:,:]).sum(1)
        bb=(h*b.T[None,:,:]).sum(1)
        cc=((self.M@b.T)*b.T[None,:,:]).sum(1)
        f=-bb/aa;s=1./np.sqrt(aa)
        a=ndtr((self.low-f)/s);z=ndtr((self.high-f)/s)
        norm=np.maximum(z-a,1.e-300)
        vals=-.5*(cc+bb*f)+self.ld[:,None]+np.log(s)+.5*np.log(TAU)+np.log(norm/(self.high-self.low))
        posterior=vals+self.logw[:,None]
        return logsumexp(posterior,axis=0),posterior,f,s,a,norm
    def sample(self,vel,cm,rng):
        logz,post,f,s,a,norm=self.solve(vel,cm)
        n=len(logz);idx=np.arange(n)
        sel=np.sum(rng.uniform(size=n)[None,:]>np.cumsum(np.exp(post-logz[None,:]),axis=0),axis=0)
        sel=np.minimum(sel,len(post)-1)
        q=np.clip(a[sel,idx]+rng.uniform(size=n)*norm[sel,idx],1.e-13,1.-1.e-13)
        frac=f[sel,idx]+s[sel,idx]*ndtri(q)
        return logz,frac,self.jitter[sel]
def check():
    rng=np.random.default_rng(20505);rows=[]
    v=orbit(ref,tr)[:,2]
    p,w=leggauss(144);f=.45+.15*p;w=w*.5
    for shared in [0.,300.]:
        q=Pair(shared)
        a=v[None,:]+rng.normal(0.,190.,(4,7))
        b=rng.normal(0.,260.,(4,7))
        ln=q.solve(a,b)[0];ln2=Pair(shared,42).solve(a,b)[0]
        for i in range(len(a)):
            mat=np.array([[rv_ll(a[i],g,j,b[i],shared) for g in f] for j in q.jitter])
            val=logsumexp(mat+np.log(w)[None,:]+q.logw[:,None])
            assert abs(val-ln[i])<5.e-6,(val,ln[i])
            rows.append(dict(shared=shared,i=i,exact=ln[i],direct=val,diff=val-ln[i],finer=ln2[i],jitter_diff=ln2[i]-ln[i]))
    write('pairmath',rows)
    print('max error',max(abs(v['diff']) for v in rows),max(abs(v['jitter_diff']) for v in rows))
if __name__=='__main__':check()
