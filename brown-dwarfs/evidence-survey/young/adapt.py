"""Randomized importance cubature with an independent pilot over error scales.
Each final estimate uses a fresh scrambled net and the full mixture density,
including the full unit cube. Per-hypothesis noise centers are never priors.
"""
from measure import *
from scipy.special import expit,logit
from scipy.stats import norm
def estimate(m,i):
    # Empirical means are used only as proposals, from independent pilot runs.
    vals=[];ws=[]
    for c in range(5):
        p=O/('pilot_base_%03d.npz'%(5*c+i))
        with np.load(p) as a:
            u=(np.log(a['a'])-m.lo)/m.span
            # Map to the surrogate Gaussian on the logit scale.
            vals.append(logit(np.clip(u,.0005,.9995)))
            w=np.exp(a['lw']);ws.append(w/w.sum())
    Y=np.vstack(vals);w=np.concatenate(ws)/5.
    mu=w@Y
    C=(w[:,None]*(Y-mu)).T@(Y-mu)
    C=.78*C+.22*np.diag(np.diag(C))
    return mu,C
def design(m,i,rng,size,typ=1):
    center,C=estimate(Short(keys[i]),i)
    n=m.nnoise
    # Never discard the uniform component. Avoid narrow proposals after
    # a small number of successful pilot nodes.
    z=qmc.Sobol(n+1,scramble=True,seed=rng).random_base2(size)
    U=z[:,:n].copy()
    if typ==0:return np.exp(m.lo+m.span*U),np.zeros(len(U))
    s=np.array([.60,.86,.70,.35,.37][:n])
    components=[(.62,np.linalg.cholesky(1.30*C+np.diag(s*s))),(.22,np.linalg.cholesky(2.3*C+np.diag(2.4*s*s)))]
    e=.16
    for f,L in components:
        g=(z[:,n]>=e)&(z[:,n]<e+f)
        U[g]=expit(center+ndtri(U[g])@L.T);e+=f
    assert np.all((U>0.)&(U<1.))
    assert abs(e-1.)<1.e-14
    ld=np.full(len(U),np.log(.16))
    B=logit(U)-center
    for f,L in components:
        a=solve_triangular(L,B.T,lower=True)
        log=np.log(f)-np.log(np.diag(L)).sum()-.5*np.sum(a*a,axis=0)-n*.5*np.log(TAU)
        ld=np.logaddexp(ld,log-np.log(U*(1.-U)).sum(1))
    return np.exp(m.lo+m.span*U),ld

