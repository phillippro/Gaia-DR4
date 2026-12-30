"""HD 13724. Conditional one-night and grouped RV influence diagnostics.

Integrate the fitted offsets, correlated jitter, activity and yearly nuisance terms
on the *remaining* nights. For correlated data a deleted conditional is not
the single-point residual. Use the precision after projection of the intercept.
The reverse weights give an importance estimate, flagged if poorly supported.
"""
from season137 import *
from scipy.linalg import solve_triangular
from numpy.linalg import cholesky
def base_loglike(C,y):
    # Flat intercept prior, all other nuisance priors are proper Gaussians.
    w=solve_triangular(cholesky(C),np.column_stack((np.ones(len(y)),y-y.mean())),lower=True)
    u,b=w.T;r=b-u*((u@b)/(u@u))
    return -.5*((len(y)-1)*np.log(2*np.pi)+np.linalg.slogdet(C)[1]+np.log(u@u)+r@r)
def projected(C,y):
    # Inputs have leading sample dimension. Projection removes every
    # common velocity zero point exactly, even for Gaia.
    V=np.linalg.inv(C)
    f=V.sum(2)
    P=V-f[:,:,None]*f[:,None,:]/f.sum(1)[:,None,None]
    z=(P@(y-y.mean(1,keepdims=True))[...,None])[...,0]
    p=np.diagonal(P,axis1=1,axis2=2)
    assert np.all(p>0.)
    return P,z,.5*(np.log(p/(2*np.pi))-z*z/p),z/p,np.sqrt(1./p)
def joint(P,z,a):
    iv=P[:,a,:][:,:,a]
    b=z[:,a]
    det,ld=np.linalg.slogdet(iv)
    assert np.min(det)>0.
    chi=np.sum(np.linalg.solve(iv,b[...,None])[...,0]*b,axis=1)
    return .5*(ld-len(a)*np.log(2*np.pi)-chi)
def priors(c,X,w,meta):
    # Eccentricity sensitivity, without using a posterior orbit as prior.
    h=HOSTS[model(c)]
    low=np.ones(len(w));q=np.ones(len(w));cir=np.ones(len(w))
    for i,k in enumerate(h):
        if k!='A':continue
        e=X[:,9+7*i+2]
        low*=.8*3.*(1-e)**2/(1.-.2**3)
        cir*=.8/.35*(e<.35)
    if h.count('A')==2:
        a,b=[orbit_values(X,meta,h,9,k) for k in (0,1)]
        assert np.all(a['a']<b['a'])
        sep=a['a']*(1+a['e'])<b['a']*(1-b['e'])
        q*=sep
    out={}
    for name,p in [('cold',low),('trunc',cir),('separated',q),('cold_sep',low*q)]:
        m=w*p
        out.update({name:sum(m),name+'_ess':ess(m) if m.sum()>0. else 0.})
    return out
def run(s,name,rep,n):
    t0=__import__('time').time();d=make(s,rep%3);m=build(d);a=HOSTS[model(name)];q=m.nw+7*len(a)
    p,c=source(s,name,rep)
    rng=np.random.default_rng(c['seed']+1937)
    with np.load(p) as f:
        X=f['x'];L=f['lw'];M=f['meta'];w=probability(L)
        H=priors(name,X,w,M);ix=resamp(w,n,rng);X=X[ix]
    Y=np.stack([m.predict(x[:q],a)[0][m.rcol] for x in X])
    # Validate against the separate vectorized orbital propagation.
    vel=predict(m,X[:24],a,d['tr'])[1][:,:,2]
    err=max(abs(vel-Y[:24]).ravel())
    assert err<1e-5,err
    R=d['yr'][None,:]-Y
    rows=[];check=[]
    for j,inst in enumerate(d['ins']):
        mask=d['ii']==j;ids=np.flatnonzero(mask);t=d['tr'][mask];e=d['er'][mask]
        A=d['act'][mask,4:]
        k=np.exp(-abs(t[:,None]-t)/10.);nobs=len(t)
        c0=A@A.T+np.diag(e*e)
        eye=np.eye(nobs)
        groups=[]
        for epoch in sorted(set(((t-51544.)/365.25).astype(int))):
            l=np.flatnonzero(((t-51544.)/365.25).astype(int)==epoch)
            if 2<=len(l)<len(t):groups.append((str(epoch+2000),l))
        l=np.flatnonzero(t>=59580.)
        if 1<=len(l)<len(t):groups.append(('2022+',l))
        keep=[];one=[];prediction=[];sig=[]
        for h in range(0,n,256):
            sl=slice(h,h+256);z=X[sl,q:];r=z[:,3,None,None];u=z[:,6+j,None,None]**2
            v=c0+u*((1.-r)*eye+r*k)
            b=R[sl,:][:,mask]
            P,g,y,delta,sd=projected(v,b)
            grp=np.column_stack([joint(P,g,i) for _,i in groups]) if groups else None
            if h==0:
                ll=base_loglike(v[0],b[0])
                ref=m.terms(Y[0],z[0])[j]
                assert abs(ll+.5*(ref.sum()+(nobs-1)*np.log(2*np.pi)))<1.e-5
                for i in [0,nobs//2,nobs-1]:
                    a0=np.arange(nobs)!=i
                    check.append(abs(ll-base_loglike(v[0][a0][:,a0],b[0,a0])-y[0,i]))
                for i,(_,ii) in enumerate(groups):
                    a0=~np.isin(np.arange(nobs),ii)
                    check.append(abs(ll-base_loglike(v[0][a0][:,a0],b[0,a0])-grp[0,i]))
            one.append(y);prediction.append(delta);sig.append(sd)
            if groups:keep.append(grp)
        def summarize(y,epochs):
            lp=-logsumexp(-y,axis=0)+np.log(n)
            W=np.exp(-y-logsumexp(-y,axis=0))
            a=1./(W*W).sum(axis=0);b=W.max(axis=0)
            for i,(tag,I) in enumerate(epochs):
                r=dict(setting=s,name=name,rep=rep,inst=inst,n=len(I),group=tag,mjd=t[I].mean(),
                       end=max(t[I]),first=min(t[I]),lp=lp[i],ess=a[i],largest=b[i],unreliable=int(a[i]<200 or b[i]>.05))
                if tag=='night':
                    z=delta[:,i]
                    u=W[:,i]@z
                    sd2=W[:,i]@(sig0[:,i]**2+(z-u)**2)
                    r.update(id=ids[i],observed=d['yr'][ids[i]],error=e[i],residual=u,predicted=d['yr'][ids[i]]-u,
                             predictive_sd=np.sqrt(sd2),deviation=u/np.sqrt(sd2))
                rows.append(r)
        delta=np.vstack(prediction);sig0=np.vstack(sig)
        summarize(np.vstack(one),[('night',[i]) for i in range(nobs)])
        if keep:summarize(np.vstack(keep),groups)
    assert max(check)<1e-6,max(check)
    key=sid(s)+'_'+name+'_'+str(rep)+'_'+str(n)
    write('ssloo_'+key,rows)
    write('ssprior_'+key,[dict(setting=s,name=name,rep=rep,n=n,conditional=max(check),predict=err,
        seconds=__import__('time').time()-t0,**H)])
    print(key,len(rows),max(check),H,flush=True)
if __name__=='__main__':
    _,task,settings,names,n=sys.argv
    names=names.split(',');settings=settings.split(',')
    i,j=divmod(int(task),len(names));rep,k=divmod(i,len(settings))
    run(settings[k],names[j],rep,int(n))
