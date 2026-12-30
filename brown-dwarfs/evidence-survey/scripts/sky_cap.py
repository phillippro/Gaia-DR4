"""Convex fixed-mass screen for a projected circular orbit on B.

4-vector ordering (Ecos, Esin, Ncos, Nsin). The spectral norm is the
sky semimajor axis. Return feasible values AND dual upper bounds on the
maximum chi-square improvement. A finite iteration budget only widens
the reported bounds, including those on the trial counts.
"""
import numpy as np

def norms(x):
    a,b,c,d=x.T
    f=np.hypot(a+d,c-b)*.5
    g=np.hypot(a-d,c+b)*.5
    return f,g
def radius(t):
    x,y=norms(t)
    return x+y
def nuc(t):
    x,y=norms(t)
    return 2.*np.maximum(x,y)
def project(x,cap):
    f,g=norms(x)
    # Decompose a real 2x2 map into its complex linear and antilinear parts.
    # Their lengths add to the spectral norm. Reduce two lengths on a simplex.
    change=(f+g)>cap
    u=np.where(change,np.minimum(np.maximum(.5*(cap+f-g),0.),cap),f)
    v=np.where(change,cap-u,g)
    A=u/np.maximum(f,1.e-300);B=v/np.maximum(g,1.e-300)
    a,b,c,d=x.T
    h=.5*(A+B);k=.5*(A-B)
    return np.column_stack([a*h+d*k,b*h-c*k,c*h-b*k,d*h+a*k])
def dot(a,b):
    return np.einsum('ki,ki->k',a,b)
def product(A,x):
    return np.einsum('nij,nj->ni',A,x)
def support(H,g,L,cap,ordinary,niter=100,eps=1.e-6,threshold=None):
    """Maximize 2 g·x - xᵀ H x. H is PSD. All bounds per trial and frequency."""
    n=len(g);u=np.minimum(ordinary,2.*cap*nuc(g))
    lower=np.zeros(n)
    beta=np.zeros_like(g);initial=np.zeros_like(g)
    x=initial.copy();z=x.copy()
    t=1.;active=np.arange(n)
    for _ in range(niter):
        if threshold is not None:
            lo,hi=threshold
            use=(u[active]>=lo)&(lower[active]<=hi)
        else:use=(u[active]-lower[active]>eps)
        active=active[use]
        if not len(active):break
        i=active
        a=H[i];b=g[i];c=cap[i]
        y=z[i]
        p=project(y+(b-product(a,y))/np.maximum(L[i,None],1.e-30),c)
        grad=b-product(a,p)
        val=dot(p,b+grad)
        # Concavity gives a global tangent upper bound over the spectral
        # ball. Its support function is cap times the nuclear norm.
        hi=val+2.*(c*nuc(grad)-dot(p,grad))
        better=val>lower[i]
        beta[i[better]]=p[better]
        lower[i]=np.maximum(lower[i],val)
        u[i]=np.minimum(u[i],hi)
        nxt=.5*(1.+np.sqrt(1.+4.*t*t))
        z[i]=p+((t-1.)/nxt)*(p-x[i])
        x[i]=p;t=nxt
    assert np.max(lower-u,initial=0.)<5.e-7
    assert np.max(radius(beta)-cap,initial=0.)<1.e-9
    return lower,np.maximum(u,lower),beta
def check():
    rng=np.random.default_rng(46793281)
    n=160
    X=np.concatenate([rng.normal(size=(n-4,4)),np.array([[1.,0.,0.,1.],[0.,0.,0.,0.],[1.,0.,0.,-1.],[1.,0.,0.,0.]])])
    a=np.linspace(.1,2.,n)
    U,s,V=np.linalg.svd(X.reshape(-1,2,2),full_matrices=False)
    np.testing.assert_allclose(radius(X),s[:,0],atol=1.e-12)
    np.testing.assert_allclose(nuc(X),s.sum(1),atol=1.e-12)
    truth=((U*np.minimum(s,a[:,None])[:,None,:])@V).reshape(-1,4)
    np.testing.assert_allclose(project(X,a),truth,atol=1.e-12)
    H=np.broadcast_to(np.eye(4),(n,4,4));L=np.ones(n)
    v=dot(X,X)
    lower,high,w=support(H,X,L,a,v,100)
    np.testing.assert_allclose(w,truth,atol=1.e-11)
    np.testing.assert_allclose(high,v-dot(X-truth,X-truth),atol=1.e-10)
    h=rng.normal(size=(n,11,4));H=h.transpose(0,2,1)@h
    z=rng.normal(size=(n,11));b=np.einsum('nki,nk->ni',h,z)
    c,e,w=support(H,b,np.linalg.eigvalsh(H)[:,-1],a,dot(z,z),400,1.e-9)
    assert np.max(e-c)<2.e-6
    assert np.min(e-(2*dot(b,truth)-dot(truth,product(H,truth))))>=-1.e-7
    print('Verified circular sky constraint and certificates',float(np.max(e-c)))
if __name__=='__main__':check()
