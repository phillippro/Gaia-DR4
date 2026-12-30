"""Which empirical deformations can the external spectrum actually see?

Re-evaluate the BT-Settl estimator after adding the local response of a
translated, broadened or asymmetric *empirical* spectrum. The synthetic
model, detector wavelengths, atmosphere, noise, registration procedure
and nuisance model remain those of profile_external. The two estimates
use the same photons. Never multiply their likelihoods.
"""
from profile_external import *
from held_template import surface
from synthetic import VREF
from scipy.stats import ncx2
def source(h):
    g=pixels(h,.90)
    meta,y=solve(g,training=True)
    assert meta['max_dv']<.01
    # Restore the map from a detector sample to the empirical velocity
    # coordinate. No matching by interpolated flux or by trial orbit.
    z=np.load(F/f'pixels_{h:02d}.npz')
    xx=z['x'].astype(float)+C*np.log(z['wl'])+C*np.log1p(z['berv']/C)[:,None]
    orig={};delta=None
    for i,ix in enumerate(g[0]):
        j=list(z['ix']).index(ix)
        a=g[-1][g[-1][:,0]==i]
        q=prepare(np.vstack([z['wl']*np.exp(z['x'][j].astype(float)/C),z['data'][j].astype(float)]),z['berv'][j],.90)
        use=(q[2]>0)&(np.arange(len(q[2]))>=10)&(np.arange(len(q[2]))<len(q[2])-10)
        r=xx[j][use]-VREF
        if delta is None:delta=np.median(a[:,1]-r)
        assert abs(a[:,1]-r-delta).max()<1.e-7
        np.testing.assert_allclose(a[:,2],q[1][use],atol=1.e-10)
        x=a[:,1]+y['shiftgrid']-y['v'][i]
        flux=lambda d:y['amp'][i]*surface(y,x+d)[2]
        d=y['amp'][i]*surface(y,x)[3]
        B=np.column_stack([d]+list(kernels(flux,5.)))
        # Inject in the pre-continuum normalized f/t units used by BT.
        fv=z['data'][j,0].astype(float)[use]/z['data'][j,3].astype(float)[use]
        cont=fv/(1.+a[:,2])
        assert np.min(cont)>.39 and np.max(cont)<2.01
        orig[ix]=r,cont[:,None]*B
    return orig
def test(h,temp,cut,learn=source):
    a=learn(h);other=tpl(1700 if temp>=1800 else 1800);data=[]
    for ix,se,S,s,fold in bt(h,cut,temp):
        t=individual(h,ix,se,S,s,other)
        if t is None:continue
        ledger,m,sigma,_=t
        if ix not in a:continue
        x,photo=a[ix];l=s[:,1]
        idx=np.searchsorted(l,x-.0001)
        ok=idx<len(l);ok[ok]=abs(l[idx[ok]]-x[ok])<.0001
        k=idx[ok];assert len(np.unique(k))==sum(ok)
        nov=np.zeros((len(l),3));nov[k]=photo[ok]
        v,f,d,u,X,iv,res,q,var,amp,sc=model(S,s)
        B=np.column_stack([d]+list(kernels(lambda d:amp*S(v+d),5.)))
        W=X.T*iv
        U=B-X@np.linalg.solve(W@X,W@B)
        L=np.linalg.solve((U.T*iv)@U,U.T*iv)
        contrib=np.diag(L[:,k]@B[k])
        response=np.vstack([q,L])@nov
        audit=np.full_like(response,np.nan)
        for i,eps in enumerate((.20,.35,.35)):
            alt=[]
            for sign in (-1.,1.):
                sp=s.copy();sp[:,2]+=sign*eps*nov[:,i]
                r=individual(h,ix,se,S,sp,other)
                if r is not None:alt.append(np.r_[r[0]['doppler'],r[1]])
            if len(alt)==2:audit[:,i]=(alt[1]-alt[0])/(2.*eps)
        ledger.update(nmatch=len(k),ntotal=len(l),velocity_coverage=contrib[0],odd_coverage=contrib[2])
        for i,p in enumerate(['rigid','v','e','o']):
            for j,r in enumerate(['v','e','o']):
                ledger[p+'_from_'+r]=response[i,j]
                ledger['test_'+p+'_from_'+r]=audit[i,j]
        data.append((ledger,m,sigma,response,audit))
    return data
def run(temp=1800,cut=.90):
    a=[]
    for h in eligible():
        d=test(h,temp,cut);print(h,len(d),flush=True)
        if len(d)>=7:a+=d
    led,y,V,response,audit=zip(*a)
    bg.save(H/'synth_gain_detail.csv',led)
    n=len(a);y=np.array(y).ravel()
    ix=bg.col(led,'ix').astype(int);h=bg.col(led,'h').astype(int);se=bg.col(led,'se')
    T=np.unique(ix);assert len(T)==22
    Q=helmert(len(T));u=len(Q)
    R=bg.groups(h);G=np.eye(len(T))[np.searchsorted(T,ix)]@Q.T
    X=np.column_stack([np.kron(np.eye(3),G),np.kron(np.eye(3),R)])
    W=block_diag(*V)
    W[::3,::3]+=np.diag((se*.55)**2)
    for sd,k in [(.060,3*ix+h%3),(.045,7*ix+h//3)]:
        M=sd*bg.groups(k);W[::3,::3]+=M@M.T
    idx=np.arange(n*3).reshape(n,3).T.ravel()
    y=y[idx];W=W[np.ix_(idx,idx)]
    Z=X.T@inverse(W);J=symmetric(Z@X)
    A=Z[:3*u]-J[:3*u,3*u:]@inverse(J[3*u:,3*u:])@Z[3*u:]
    P=symmetric(A@X[:,:3*u]);cov=inverse(P)
    b=A@y;m=cov@b
    H0=H/'fit_ext_wide.npz'
    if n==len(bg.read(H/'synth_ext_detail.csv')):
        r=np.load(H0);np.testing.assert_allclose(b,r['b'],atol=1.e-5)
    alt=np.load(H/'fit_d50_s075.npz')
    true=alt['v']
    z=2*u
    W0=inverse(cov[z:,z:]);obs=m[z:]
    q=obs@W0@obs
    stats=[];checks=[]
    for key,response in [('linear',np.stack(response)),('perturb',np.stack(audit))]:
        flags=~np.isfinite(response)
        if np.any(flags):
            orig=np.array([t[-2] for t in a])
            response=np.where(flags,orig,response)
        B=np.block([[G*response[:,i,j,None] for j in range(3)] for i in range(1,4)])
        Z=cov@A@B
        p=Z@true
        for i,name in enumerate('veo'):
            for j,term in enumerate('veo'):
                sub=Z[i*u:i*u+u,j*u:j*u+u];t=true[j*u:j*u+u]
                v=sub@t
                stats.append(dict(method=key,output=name,input=term,n=n,segments=R.shape[1],
                        failed_entries=np.sum(flags),rv_coverage=np.median(bg.col(led,'velocity_coverage')),
                        odd_coverage=np.median(bg.col(led,'odd_coverage')),gain=np.trace(sub)/u,
                        rms_gain=np.linalg.norm(sub)/np.sqrt(u),matched_gain=t@v/(t@t),rms=np.linalg.norm(v)/np.sqrt(u+1)))
        for j,k in enumerate(['v','e','o','all']):
            if k=='all':a0=p[z:]
            else:a0=Z[z:,u*j:u*(j+1)]@true[u*j:u*(j+1)]
            nc=a0@W0@a0
            checks.append(dict(method=key,source=k,df=u,obs=q,noise_expected=u,
                  signal_noncentrality=nc,mean=u+nc,sd=np.sqrt(2.*(u+2.*nc)),
                  prob_le_if_fixed=ncx2.cdf(q,u,nc),r=np.corrcoef(a0@Q,obs@Q)[0,1],
                  scale=a0@W0@obs/nc,conditional_se=1./np.sqrt(nc)))
    bg.save(H/'synth_gain_summary.csv',stats)
    bg.save(H/'synth_gain_odd.csv',checks)
    print(checks[-1],flush=True)
if __name__=='__main__':run()
