"""Predict disjoint intervals of Königstuhl 1 B. Do not use full-sample
orbital coordinates, parallax, proper motion or a fitted jitter as priors.
The catalogue quantities are numerical pivots for a flat-prior sky model.
"""
from wide import *
from scipy.special import logsumexp
from scipy.linalg import solve_triangular,block_diag
from numpy.polynomial.legendre import leggauss
from pathlib import Path
import hashlib,sys
DEST=W/'k1'
TAGS='full arc curve red slow smooth depth step turn'.split()
BINS=(-690.,0.,555.)
def masks(t):
    g=np.digitize(t,BINS)
    out=[np.ones(len(t),bool)]+[g!=j for j in range(4)]+[t>0,t<0]
    assert (np.sum(np.array(out[1:5]),axis=0)==3).all()
    return out
def data(tag,fold):
    r=[]
    for k in (0,1):
        a=sky('k1',tag if tag not in ('depth','step','turn') else 'full',k)
        if k:
            t=a['t'];keep=masks(t)[fold]
            assert keep.sum()>=15 and len(keep)==35
            u,v,c=a['u'],a['v'],a['pf']
            if tag=='depth':a['d']+=25.*np.outer(c,c)
            if tag in ('step','turn'):
                # A pair of offset terms across the central gap, and an optional PM change.
                D=np.column_stack([u,v])*(t[:,None]>0)
                a['d']+=10.**2*(D@D.T)
                if tag=='turn':
                    S=D*t[:,None]/YEAR
                    a['d']+=5.**2*(S@S.T)
            for key in ('t','u','v','pf','x','y'):a[key]=a[key][keep]
            for key in ('d','g'):a[key]=a[key][np.ix_(keep,keep)]
        r.append(a)
    r.append(velocity('k1','full','B'))
    return r
def integrate(a,k):
    z,w=leggauss(k)
    lo,hi=np.log(a['jitter'])
    j=np.exp(.5*(hi+lo)+.5*z*(hi-lo))
    T,e,off=projector(a['x'],a['d'],a['g'])
    x=T@a['pf'];y=T@a['y']
    eff=1.+np.outer(j*j,e)
    pref=off+np.log(.5*w)-.5*np.sum(np.log(eff),axis=1)
    return pref-.5*(1./eff)@(y*y),(1./eff)@(x*y),(1./eff)@(x*x)
def quad(block,k):
    a,x,g=integrate(block[0],k);b,y,h=integrate(block[1],k)
    d,u,v=integrate(block[2],k);assert np.max(abs(u)+abs(v))==0.
    F=g[:,None]+h
    G=x[:,None]+y
    L=logsumexp(a[:,None]+b+.5*(np.log(TAU/F)+G*G/F))
    return L+logsumexp(d)
def dense(block,params):
    X=block_diag(*(a['x'] for a in block))
    y=np.concatenate([a['y'] for a in block]);B=np.column_stack([X,np.concatenate([a['pf'] for a in block])])
    L=np.linalg.cholesky(block_diag(*[a['d']+a['g']*p**2 for a,p in zip(block,params)]))
    D=solve_triangular(L,B,lower=True);z=solve_triangular(L,y,lower=True)
    q,r=np.linalg.qr(D)
    chi=np.sum((z-q@(q.T@z))**2)
    return -.5*((len(y)-D.shape[1])*np.log(TAU)+chi)-np.log(abs(r.diagonal())).sum()-np.log(L.diagonal()).sum()
def reference(block,j):
    v=[];g=h=0.
    for a,s in zip(block,j):
        T,e,f=projector(a['x'],a['d'],a['g'])
        y=T@a['y'];x=T@a['pf'];u=1.+s*s*e
        v.append(f-.5*(np.sum(np.log(u))+(y/u)@y));g+=(y/u)@x;h+=(x/u)@x
    return sum(v)+.5*(np.log(TAU/h)+g*g/h)
def run():
    out=[];rng=np.random.default_rng(883531)
    for tag in TAGS:
        full=None
        for fold in range(7):
            a=data(tag,fold)
            ll=quad(a,128);err=abs(quad(a,72)-ll)
            diff=[]
            for _ in range(4):
                x=[np.exp(rng.uniform(*np.log(z['jitter']))) for z in a]
                diff.append(abs(reference(a,x)-dense(a,x)))
            assert err<.0002 and max(diff)<.00005,(tag,fold,err,diff)
            if fold==0:full=ll
            n=len(a[1]['y'])
            out.append(dict(tag=tag,fold=fold,kept=n,omitted=35-n,logz=ll,held=full-ll,quad_delta=err,dense_delta=max(diff)))
    for r in out:r['gain']=r['held']-out[r['fold']]['held']
    save(DEST/'folds_linear.csv',out)
    print('verified',len(out),'conditional evidences',max(r['quad_delta'] for r in out),max(r['dense_delta'] for r in out))
if __name__=='__main__':run()

