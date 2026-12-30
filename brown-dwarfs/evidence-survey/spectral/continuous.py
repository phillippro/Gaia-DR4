"""Continuous visit-level calibration for CD-35 2722.
Marginalize the scatter of each GRAVITY visit in the physical parameter
space. The same sky observations are never duplicated. The projected
Gaia nuisance columns vanish in all images, making the covariance change
a four-coordinate Gaussian density ratio. Match posteriors with a bridge
over all five fits of exactly the same observations. Earlier positions,
B velocities, A velocities and the priors are identical in each group.
"""
from pair_fit import *
from scipy.special import logsumexp,ndtri
from numpy.polynomial.legendre import leggauss
from collections import OrderedDict
names=['first_loose','both_loose','second_loose','paired','both_mid']
def fetch(cat,law,model,rep):
    src='main' if (law in ['locked','broad'] and model<2) or (law=='long' and not model%2) else law
    z=[];l=[];w=[];c=[];study=[]
    for name in names:
        if name not in plan(src):continue
        i=plan(src).index(name)*8+4*rep+model
        filename=F/('two_%s_%s_%03d.npz'%(cat,src,i))
        if not filename.exists():
            if name=='both_mid' and src not in ('main','broad','annual','astro','long'):continue
            raise IOError(filename)
        with np.load(filename) as f:
            assert str(f['case'])==name and str(f['law'])==src and int(f['model'])==model
            a=dict(zip(f['fields'],f['y'].T))
            mat=np.column_stack([a[v] for v in ('dx3','dy3','dx4','dy4','Pb','ms','alphaB','Pa','ma','alphaA','mb')])
            z.append(mat);l.append(float(f['logz']));w.append(f['w']/f['w'].sum())
        d=data(ccases[name],visit_data(cat))
        assert not np.any(d['L'][-4:]) and not np.any(d['C'][-4:,:-4])
        c.append(d['C'][-4:,-4:]);study.append(name)
    assert len(c)>=4
    return np.concatenate(z),np.array(l),w,np.array(c),study
def density(d,C):
    sign,ld=np.linalg.slogdet(C);assert np.all(sign>0.)
    m=np.linalg.inv(C)
    return -.5*(d@m.reshape(-1,16).T+ld+4.*np.log(2.*np.pi))
def nodes(n):
    # Equal integration measure on the Gaussian-scale prior quantile.
    x,w=leggauss(n)
    return .5*(x+1.),np.log(w*.5)
def grids(C,n,prior,pooled):
    x,w=nodes(n)
    if prior=='log':s=.03*200.**x
    if prior=='normal':s=.5*ndtri(.5+.5*x)
    if prior=='cauchy':s=.15*np.tan(x*np.arctan(10./.15))
    if pooled:sc=np.c_[s,s];W=w
    else:
        a,b=np.meshgrid(s,s);sc=np.c_[a.ravel(),b.ravel()]
        W=(w[None]+w[:,None]).ravel()
    c=C[None]+np.array([np.diag(np.repeat(u*u,2)) for u in sc])
    return c,W,sc
def integral(d,c,X,q,n,law,pooled,alt=None):
    cv,logw,sc=grids(c,n,law,pooled)
    score=np.empty(len(d));u=np.full(len(cv),-np.inf)
    for i in range(0,len(d),4096):
        sl=slice(i,i+4096)
        ll=density(d[sl],cv)+logw
        score[sl]=logsumexp(ll,axis=1)+q[sl]
        u=np.logaddexp(u,logsumexp(ll+q[sl,None],axis=0))
    z=logsumexp(score);w=np.exp(score-z)
    probs=np.exp(u-z)
    assert abs(probs.sum()-1.)<1.e-7
    val=dict(Z=z,n=len(w),ess=1./(w@w),maxw=w.max(),
        first_gt1=probs@(sc[:,0]>1.),second_gt1=probs@(sc[:,1]>1.),
        first_larger=probs@(sc[:,0]>sc[:,1]),first_mean=probs@sc[:,0],second_mean=probs@sc[:,1])
    for k,y in zip('Pb ms alphaB Pa ma alphaA mb'.split(),X[:,4:].T):
        for s,a in zip(['16','50','84'],quant(y,w)):val[k+s]=a
    if alt is not None:val.update(direct_delta=logsumexp(score-q+alt)-z)
    val.update(P_focus=w@((X[:,4]>150.)&(X[:,4]<200.)),P_year=w@(abs(X[:,4]-182.625)<2.))
    return val
def evaluate(cat,law,i,n=20):
    j=i%4;r=i//4;t=time.time()
    X,L,w,C,cases=fetch(cat,law,j,r)
    tot=np.log(np.concatenate(w))
    D=(X[:,:4,None]*X[:,None,:4]).reshape(-1,16)
    ll=density(D,C)
    # The sum of the posterior expectations is normalized by the sum
    # of the posterior densities. Fit the relative normalizers from
    # overlapping draws and retain the nested scale of their log mean.
    def update(l):return logsumexp(ll+(tot-logsumexp(ll-l,axis=1))[:,None],axis=0)
    initial=update(L)
    from scipy.optimize import root
    # A disconnected fit with essentially no posterior overlap cannot
    # determine its relative normalizer. Keep the independent estimate
    # for such fits. The central three calibrations provide broad support.
    def solve(beta):
        dev=beta-L
        z=ll-beta;P=np.exp(z-logsumexp(z,axis=1)[:,None])
        h=np.exp(tot)[:,None]*P
        grad=1.-h.sum(0)
        H=np.diag(h.sum(0))-h.T@P
        # A tiny ridge fixes the arbitrary common additive constant and
        # anchors any disconnected directions at their nested estimates.
        return grad+1.e-5*dev,H+1.e-5*np.eye(len(beta))
    res=root(solve,L,jac=True,tol=1.e-10)
    l=res.x;k=res.nfev
    err=max(abs(update(l)-l))
    assert err<.002,(err,l,L)
    l+=logsumexp(L)-logsumexp(l)
    q=tot-logsumexp(ll-l,axis=1)
    alt=tot-logsumexp(ll-L,axis=1)
    rec=dict(input=cat,law=law,model=j,rep=r,iterations=k,error=err,
       max_change=max(abs(l-L)),main_change=max(abs(l[[0,1,2]]-L[[0,1,2]])),
       initial=max(abs(initial-L)),mean_anchored=logsumexp(l))
    # Independent test of the fast update at fixed physical coordinates.
    C0=C[cases.index('paired')]-.10**2*np.eye(4)
    assert np.all(np.linalg.eigvalsh(C0)>0.)
    for s,(name,c) in enumerate(zip(cases,C)):
        if np.isscalar(ccases[name][2]):delta=np.repeat(ccases[name][2],4)
        else:delta=np.repeat(ccases[name][2],2)
        np.testing.assert_allclose(C0+np.diag(delta**2),c)
        target=C0 if not s else C[s-1]
        v=X[::507,:4]
        def pdf(M):
            A=np.linalg.cholesky(M)
            return -.5*(np.linalg.solve(A,v.T)**2).sum(0)-np.log(np.diag(A)).sum()-2.*np.log(2.*np.pi)
        np.testing.assert_allclose(pdf(c),ll[::507,s],atol=1.e-6)
        rec[name+'_delta']=l[s]-L[s]
    out=[]
    for label,pooled in [('log',False),('log',True),('cauchy',False),('normal',False)]:
        target=integral(D,C0,X,q,n,label,pooled,alt)
        ref=integral(D,C0,X,q,n//2,label,pooled)
        out.append(dict(**rec,prior=label,common=int(pooled),steps=n,
            quad_diff=target['Z']-ref['Z'],**target))
    save('scatter_%s_%s_%d.csv'%(cat,law,i),out)
    print(rec,[(d['Z'],d['ess'],d['quad_diff']) for d in out],time.time()-t,flush=True)
if __name__=='__main__':evaluate(sys.argv[1],sys.argv[2],*map(int,sys.argv[3:]))
