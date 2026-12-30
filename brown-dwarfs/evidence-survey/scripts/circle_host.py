"""Conditional, pointwise sky bounds in the presence of a physical circular A.
No resampling or relative-amplitude prior. The statistic projects the Gaussian
residual first on B after A and then on A itself. The two terms are independent
at the true period and coefficients in the fixed local linear experiment.

Work in units of Mj for B and fractions of a 13 Mj orbit for the A matrix
(3 coordinates by 2 phase quadratures). All retained upper bounds use outer
ellipsoids. Lower bounds use explicit 3D orbits. Search failure can widen the
gap but cannot improve the stated numerical precision.
"""
import numpy as np
from scipy.optimize import minimize,brentq
from scipy.stats import chi2
from scipy.integrate import quad
from functools import lru_cache
from host_linear import dirs,LEVEL
ETA=.25
def threshold(w):
    def cdf(q):
        return quad(lambda x:chi2.cdf(q-w*x,4)*chi2.pdf(x,6),0.,q/w,epsabs=1.e-12,epsrel=1.e-12)[0]
    c=brentq(lambda v:cdf(v)-.99,LEVEL,25.,xtol=1.e-12)
    # independent convolution in opposite order
    check=quad(lambda x:chi2.cdf((c-x)/w,6)*chi2.pdf(x,4),0.,c,epsabs=1.e-11)[0]
    assert abs(check-.99)<1.e-10
    return c
CUT=threshold(ETA)
def tr(X):
    return X.swapaxes(-1,-2)
def mv(X,v):
    return (X@v[...,None])[...,0]
def dot(u,v):
    return np.einsum('...k,...k->...',u,v)
def axis(u):
    a,b,c,d=np.moveaxis(u,-1,0)
    return .5*(np.hypot(a+d,c-b)+np.hypot(a-d,b+c))
def compress(B,y,A):
    # A has dimensions [number of frequencies, measurements, 6].
    G=tr(A)@A;J=tr(A)@B;g=tr(A)@y
    ginv=np.linalg.inv(G)
    JT=tr(J)@ginv
    F=JT@J
    H=B.T@B-F
    h=B.T@y-mv(JT,g)
    U=np.linalg.inv(H)
    b0=mv(U,h)
    a0=mv(ginv,g-mv(J,b0))
    V=np.linalg.inv(H+ETA*F)
    L=ETA*V@tr(J)
    p=b0+mv(L,a0)
    S=ETA*(G-J@L)
    # Enforce numerical symmetry. All solves are in dimension 6 or less.
    S=(S+tr(S))*.5;V=(V+tr(V))*.5;U=(U+tr(U))*.5
    u=mv(S,a0)
    assert np.linalg.eigvalsh(S).min()>1.e-9
    assert np.linalg.eigvalsh(U).min()>0.
    np.testing.assert_allclose(U,V+L@np.linalg.inv(S)@tr(L),rtol=1.e-7,atol=1.e-7)
    return p,L,V,S,u,a0,b0,U
def value(p,L,V,S,u,a0,b0,U,b,a):
    r=b-p+L@a;s=a-a0
    return r@np.linalg.solve(V,r)+s@S@s
@lru_cache(None)
def axes(n):return dirs(n)
def top(theta,V,n,c=CUT):
    # One ellipsoid or a batch. Used for inexpensive screening.
    D=axes(n)
    Q=(D[:,:,None]*D[:,None,:]).reshape(-1,16)
    v=V.reshape(-1,16)@Q.T
    z=abs(theta@D.T)+np.sqrt(np.maximum(0.,np.asarray(c).reshape(-1,1)*v))
    return z.max(axis=-1)/np.cos(np.pi/(2*n))**2
def strongest(p,V,c,n):
    D=axes(n);w=D@p
    f=abs(w)+np.sqrt(c*dot(D@V,D))
    j=f.argmax();d=D[j]*(-1 if w[j]<0 else 1.)
    return d,p+(V@d)*np.sqrt(c/(d@V@d))
I6=np.eye(6)
Q6=np.stack((I6,np.diag([1.,-1.]*3),I6[[1,0,3,2,5,4]]))
def branch(s):
    # If the projected determinant has sign s, the norm of this
    # two-component residual is the difference of the singular values.
    # Its square is bounded by the squared depth amplitude.
    F=np.array([[1.,0.,0.,-s,0.,0.],[0.,1.,s,0.,0.,0.]])
    return F.T@F-np.diag([0.,0.,0.,0.,1.,1.])
def dual(x,S,u,a0,split=None):
    """Add tr(D A^T A)-tr(D) to T-C. Trace is nonnegative.
    A physical orbit has A^T A = s^2 I, 0 <= s <= 1.
    """
    M=S+x[0]*I6+x[1]*Q6[1]+x[2]*Q6[2]
    if split is not None:M=M+x[3]*split
    try:
        np.linalg.cholesky(M)
    except np.linalg.LinAlgError:return None
    R=np.linalg.inv(M)
    w=R@u
    c=CUT+2*x[0]+u@(w-a0)
    return c,w,R
def physical(a):
    # Stiefel projection after fitting the common scale. Also retain a
    # candidate with exactly the same depth (Doppler quadratures).
    A=a.reshape(3,2)
    U,s,V=np.linalg.svd(A,full_matrices=False)
    yield ((U@V)*min(1.,np.mean(s))).ravel()
    z=A[2]
    norm=np.linalg.norm(z)
    if norm>1.:
        z=z/norm;norm=1.
    g=np.linalg.eigh(np.eye(2)*max(norm**2,min(1.,s.mean())**2)-np.outer(z,z))
    q=(g[1]*np.sqrt(np.maximum(0.,g[0])))@g[1].T
    U,_,V=np.linalg.svd(A[:2]@q)
    yield np.vstack((U@V@q,z)).ravel()
def certify(record,n=36,maxit=9,prune=0.,sign=0,strong=False):
    split=branch(sign) if sign else None
    K=np.concatenate([Q6,split[None]])if sign else Q6
    constraints=[(0.,None),(None,None),(None,None)]+([(0.,None)]if sign else [])
    reward=np.zeros(len(K));reward[0]=2.
    p,L,V,S,u,a0,b0,U=record
    D=axes(n)
    D=np.vstack([D,-D])
    fac=np.cos(np.pi/(2*n))**2
    # Both signs must enter before taking the best dual for each direction.
    upper=D@b0+np.sqrt(CUT*dot(D@U,D))
    loose=max(upper)/fac
    if strong:
        # Support of all scaled orthonormal 3x2 maps is the sum of
        # singular values. Dropping the stellar residual term is safe.
        y=(D@L).reshape(-1,3,2)
        g=tr(y)@y
        nuc=np.sqrt(np.trace(g,axis1=1,axis2=2)+2.*np.linalg.norm(np.cross(y[:,:,0],y[:,:,1]),axis=1))
        upper=np.minimum(upper,D@p+np.sqrt(CUT*dot(D@V,D))+nuc+1.e-7)
    lower=0.;aa=None;bb=None
    def example(a,d):
        nonlocal lower,aa,bb
        r=a-a0
        c=CUT-r@S@r
        if c<0:return
        A=a.reshape(3,2)
        assert np.linalg.norm(A.T@A-np.eye(2)*(a@a)*.5)<1.e-9 and (a@a)<=2.+1.e-9
        b=p-L@a+V@d*np.sqrt(c/(d@V@d))
        lb=axis(b)
        if lb>lower:
            lower=lb;aa=a.copy();bb=b.copy()
    def expose(d,c,w,R):
        v=L.T@d
        a=w-(R@v)*np.sqrt(c/(d@V@d+v@R@v))
        for q in physical(a):example(q,d)
        if strong:
            # With no velocity, complete any admissible sky ellipse by
            # reconstructing both possible depth time series.
            u0,s,v0=np.linalg.svd(a[:4].reshape(2,2))
            s=np.minimum(s,1.)
            sky=((u0*s)@v0).ravel()
            z=v0[1]*np.sqrt(max(0.,s[0]**2-s[1]**2))
            example(np.r_[sky,z],d);example(np.r_[sky,-z],d)
    d=D[int(np.argmax(upper))]
    example(np.zeros(6),d)
    expose(d,CUT,a0,np.linalg.inv(S))
    calls=0
    def choose(d):
        v=L.T@d
        s=d@V@d
        first=d@p
        best=[np.inf,np.zeros(len(K))]
        def ev(x):
            nonlocal calls
            calls+=1
            z=dual(x,S,u,a0,split)
            if z is None:return 1.e10+x@x,2.*x
            c,w,R=z
            if c<=0.:
                best[:]=[-1.e6,x.copy()]
                return -1.e6,np.zeros(len(K))
            var=s+v@R@v
            obj=first-v@w+np.sqrt(c*var)
            if obj<best[0]:best[:]=[obj,x.copy()]
            a=w-(R@v)*np.sqrt(c/var)
            grad=reward-np.einsum('i,kij,j->k',a,K,a)
            return obj,.5*np.sqrt(var/c)*grad
        result=minimize(ev,np.zeros(len(K)),jac=True,method='L-BFGS-B',bounds=constraints,
                  options={'gtol':1.e-8,'ftol':1.e-11,'maxiter':28,'maxls':15})
        if strong and best[0]>max(prune,lower)*1.0004:
            # Include solutions close to the positive-definite boundary.
            # Increasing x[0] shifts every eigenvalue by the same amount.
            # Use the gradient of the active minimum eigenvalue to avoid
            # trial steps that would have an indefinite precision matrix.
            def safeguarded(z):
                Q=S+np.einsum('i,ijk->jk',z[1:],K[1:])
                lam,R=np.linalg.eigh(Q)
                extra=max(0.,1.e-7-lam[0])
                q=z.copy();q[0]+=extra
                f,g=ev(q)
                if extra:g[1:]-=g[0]*np.einsum('i,kij,j->k',R[:,0],K[1:],R[:,0])
                return f,g
            minimize(safeguarded,np.zeros(len(K)),jac=True,method='L-BFGS-B',bounds=constraints,
                     options={'gtol':1.e-8,'ftol':1.e-11,'maxiter':32,'maxls':22})
        return best[1]
    finished=0
    for j in range(maxit):
        peak=upper.max()
        if peak/fac<=prune or peak<=(1.+.0004)*lower:break
        d=D[int(np.argmax(upper))]
        x=choose(d)
        assert x[0]>=0.
        c,w,R=dual(x,S,u,a0,split)
        if c<0.:
            assert sign or not lower
            return dict(upper=0.,lower=lower,free=loose,calls=calls,iter=j+1,empty=1),aa,bb
        expose(d,c,w,R)
        center=p-L@w
        cov=V+L@R@L.T
        more=D@center+np.sqrt(c*dot(D@cov,D))
        upper=np.minimum(upper,more)
        finished=j+1
        if upper.max()>=peak*(1.-2.e-10):break
    high=upper.max()/fac
    assert sign or high>lower-2.e-7*max(1.,lower),(high,lower)
    if lower:assert abs(value(*record,bb,aa)-CUT)<1.e-6
    return dict(upper=high,lower=lower,free=loose,calls=calls,iter=finished,empty=0),aa,bb
def split_bound(record,n=40,maxit=10,prune=0.,strong=False):
    q,u,v=certify(record,n,maxit,prune,0,strong)
    cut=max(prune,q['lower'])
    if q['upper']<=cut*(1.0006/np.cos(np.pi/(2*n))**2):return q,u,v
    a,b,c=certify(record,n,maxit,cut,1,strong)
    d,e,f=certify(record,n,maxit,cut,-1,strong)
    q['upper']=min(q['upper'],max(a['upper'],d['upper']))
    for z,aa,bb in ((a,b,c),(d,e,f)):
        q['calls']+=z['calls'];q['iter']+=z['iter']
        if z['lower']>q['lower']:q['lower']=z['lower'];u=aa;v=bb
    assert q['upper']+1.e-7*max(1.,q['upper'])>=q['lower']
    return q,u,v

def check():
    rng=np.random.default_rng(909061)
    X=rng.normal(size=(80,4))
    A=rng.normal(size=(32,80,6))
    A[:,:,:4]+=3.*X
    a=np.stack([next(physical(v)) for v in rng.normal(size=(32,6))])
    b=rng.normal(size=(32,4))
    err=0.
    for i in range(len(A)):
        y=A[i]@a[i]+X@b[i]+rng.normal(size=len(X))
        w=tuple(k[0]for k in compress(X,y,A[i:i+1]))
        noise=y-A[i]@a[i]-X@b[i]
        za=np.linalg.qr(A[i],mode='reduced')[0]
        xb=np.linalg.qr(X-za@(za.T@X),mode='reduced')[0]
        t=np.linalg.norm(xb.T@noise)**2+ETA*np.linalg.norm(za.T@noise)**2
        err=max(err,abs(t-value(*w,b[i],a[i])))
        side=np.sign(np.linalg.det(a[i,:4].reshape(2,2)))
        assert a[i]@branch(side)@a[i]<1.e-10
        s,c,d=split_bound(w,24,strong=i%2==0)
        if t<=CUT:assert axis(b[i])<=s['upper']*(1.+1.e-8)
        assert s['lower']<=s['upper']+1.e-7 and s['upper']<=s['free']*(1+1.e-9)
    assert err<1.e-8
    print('Orthogonal projection replay, statistic error',err,'threshold',CUT)
if __name__=='__main__':check()
