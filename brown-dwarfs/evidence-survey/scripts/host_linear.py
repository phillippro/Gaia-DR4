"""Pointwise silhouette of a circular wobble in a local, fixed-covariance fit.

All sky terms are in mas. Matrices contain XY as rows, cosine and sine
as columns. The largest singular value is the projected semimajor axis.
The sky and velocity coefficients of a nuisance orbit are independent
to admit any circular stellar planet at the specified frequency.
"""
from pathlib import Path
import csv,math
import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import chi2
from functools import lru_cache
Y=365.25
J=1047.35
P=np.array([10.,20.,30.,50.,54.70,60.,87.46,100.,130.,169.45,171.4,277.59,365.25,500.,600.,800.,1000.])
LEVEL=chi2.ppf(.99,4)
R=Path(__file__).resolve().parents[1]/'tables'/'hostlimits'
def emit(name,rows):
    R.mkdir(exist_ok=True,parents=True)
    cols=list(dict.fromkeys(v for r in rows for v in r))
    p=R/(name+'.csv')
    with p.with_suffix('.part').open('w',newline='')as fp:
        w=csv.DictWriter(fp,cols)
        w.writeheader();w.writerows(rows)
    p.with_suffix('.part').replace(p)

def whiten(A,C,y,keep=None):
    idx=np.flatnonzero(keep) if keep is not None else np.arange(len(A))
    L=np.linalg.cholesky(C[np.ix_(idx,idx)])
    W=solve_triangular(L,np.eye(len(idx)),lower=True)
    H=W@A[idx]
    scale=np.linalg.norm(H,axis=0);ok=scale>1.e-12
    U,s,_=np.linalg.svd(H[:,ok]/scale[ok],full_matrices=False)
    U=U[:,s>s[0]*2.e-9]
    V=np.zeros((len(W),len(y)))
    V[:,idx]=W-U@(U.T@W)
    v=V@y
    check=np.linalg.lstsq(H[:,ok]/scale[ok],W@y[idx],rcond=2.e-9)[1]
    if len(check):np.testing.assert_allclose(v@v,check[0],atol=1.e-5,rtol=1.e-6)
    return V,v,dict(obs=len(W),nuisance=U.shape[1],base=v@v)

def orth(X):
    # Normalize nonzero columns before truncation. X is a stack of designs.
    a=np.linalg.norm(X,axis=1)
    Z=X/np.where(a>1.e-12,a,np.inf)[:,None,:]
    U,s,_=np.linalg.svd(Z,full_matrices=False)
    return U*(s>2.e-9)[:,None,:]
def scale(mass,plx,p):
    return (mass/J*(p/Y)**2)**(1./3.)*plx/mass
def trig(t,p,w=0.):
    a=2.*np.pi*(np.atleast_1d(t)[None,:]/np.atleast_1d(p)[:,None])
    z=np.sinc(np.asarray(w)/np.atleast_1d(p)[:,None])
    return np.stack([np.cos(a)*z,np.sin(a)*z],axis=2)
def sky(t,p,u,v,w=0.):
    D=trig(t,p,w)
    return np.concatenate([D*axis[None,:,None] for axis in (u,v)],axis=2)
@lru_cache(None)
def dirs(n):
    # Antipodal pairs suffice because the support uses an absolute value.
    f=np.arange(n)*np.pi/n
    x=np.column_stack((np.cos(f),np.sin(f)))
    return np.einsum('ai,bj->abij',x,x).reshape(-1,4)
def support(theta,V,n=64):
    """Upper and lower brackets and an attained direction in the ellipsoid."""
    D=dirs(n)
    var=np.einsum('ij,ij->i',D@V,D)
    mu=D@theta
    s=np.abs(mu)+np.sqrt(LEVEL*var)
    j=int(np.argmax(s))
    e=D[j]*(-1 if mu[j]<0 else 1)
    edge=theta+np.sqrt(LEVEL/var[j])*(V@e)
    attain=np.linalg.norm(edge.reshape(2,2),ord=2)
    ceiling=s[j]/np.cos(np.pi/(2.*n))**2
    assert s[j]-1.e-8<=attain<=ceiling*(1+1.e-9)
    assert abs((edge-theta)@np.linalg.solve(V,edge-theta)-LEVEL)<1.e-5
    return attain,ceiling,edge

def fixed(B,y,k,other=None):
    # k is the angular scale in mas per Jupiter mass. Both responses have
    # already had the binary and instrument offsets projected out.
    if other is None:
        A=np.zeros((len(B),0));X=B;b=y
    else:
        A=orth(other[None])[0];X=B-A@(A.T@B);b=y-A@(A.T@y)
    u,w,vh=np.linalg.svd(X,full_matrices=False)
    base=np.linalg.svd(B,compute_uv=False)
    # A saturated wide-orbit tangent can leave only round-off even before
    # fitting the other host. A relative test alone would treat this as signal.
    tol=max(1.e-9,1.e-7*base[0])
    rank=int(np.sum(w>tol))
    result=dict(rank=rank,small=w[-1],large=w[0],loss=1.-(w@w)/(base@base)if base[0]>1.e-12 else '',
                shape=4,chi_before=b@b)
    if rank<4:return result,None
    V=(vh.T/w**2)@vh
    theta=vh.T@((u.T@b)/w)
    gain=float((u.T@b)@(u.T@b))
    lower,ceil,edge=support(theta,V)
    chi=b@b-gain
    # Validate against an explicit joint fit before returning an interval.
    xy=np.column_stack([B,A])
    brute=np.linalg.lstsq(xy,y,rcond=1.e-10)[0]
    r=y-xy@brute
    error=abs(r@r-chi)
    if error>1.e-6*max(1.,chi):raise ValueError('Profile mismatch '+str(error))
    unit=np.linalg.norm(theta.reshape(2,2),ord=2)
    result.update(gain=gain,chi_after=chi,p_fixed=chi2.sf(gain,4),ang_mas=unit,
        best_mj=unit/k,mas_low=lower,mas_high=ceil,lower_mj=lower/k,upper_mj=ceil/k,
        max_sigma=1./(w[-1]*k),direct_delta=error,
        **{f'fit{j}':t for j,t in enumerate(theta)},**{f'edge{j}':t for j,t in enumerate(edge)})
    return result,(theta,edge,V)
def bank(M,fn,p,chunk=96):
    # Fit bases after the fixed nuisance projection. Carry the left vectors
    # in blocks so there is no square data matrix at every frequency.
    return np.concatenate([orth(M@fn(p[j:j+chunk]))for j in range(0,len(p),chunk)])
def envelope(B,y,U,grid,k):
    # Compute 4x4 sufficient statistics for every planet period. The upper
    # support bound based on the covariance spectral radius allows exact
    # pruning of entries unable to control the final maximum.
    G=U.transpose(0,2,1)@B
    vv=U.transpose(0,2,1)@y
    info=B.T@B-G.transpose(0,2,1)@G
    b=B.T@y-np.einsum('nki,nk->ni',G,vv)
    eig,Q=np.linalg.eigh(info)
    if eig[:,0].min()<=1.e-12*max(1.e-18,np.linalg.norm(B,2)**2):
        j=np.argmin(eig[:,0])
        return dict(trials=len(grid),resolved=0,worst=grid[j])
    V=(Q/eig[:,None,:])@Q.transpose(0,2,1)
    theta=np.einsum('nij,nj->ni',V,b)
    rough=np.linalg.svd(theta.reshape(-1,2,2),compute_uv=False)[:,0]+np.sqrt(LEVEL/eig[:,0])
    ceiling=low=-np.inf;visited=0
    for j in np.argsort(-rough):
        if rough[j]<low:break
        lo,hi,_=support(theta[j],V[j],n=48)
        visited+=1
        if hi>ceiling:top=j;ceiling=hi
        if lo>low:low=lo
    assert ceiling>=low and ceiling<=low/np.cos(np.pi/96.)**2*(1.+1.e-9)
    return dict(trials=len(grid),resolved=1,worst=grid[top],envelope_mj=ceiling/k,attained=low/k,
                checked=visited,largest_sigma=1./np.sqrt(eig[:,0].min())/k)
def competitor_grid(t,periods):
    T=float(np.ptp(t))
    return np.unique(np.r_[np.linspace(.001,.1,math.ceil(3*T*.099)+1)**(-1.),periods])
