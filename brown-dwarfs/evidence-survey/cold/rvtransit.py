"""Does the star have a velocity signal at the transit times?

Use the observed-velocity posterior of the outer stellar planet under
no extra short signal, retaining the instrument noise draws. Forward-
predict the stellar velocity given conjunction with a hypothetical
transiting body. An eclipse of another light source has zero such term.
"""
from rvlong import *
from tri_transit import ephemeris
EARTH=317.828
def timing(case,r,n,rg,kind='main'):
    if case in ['65','96']:
        x=np.tile(ephemeris(int(case)),(n,1))
    else:
        with np.load(S/'outputs'/'tri'/f'fit_{kind}_{r%10}.npz')as f:
            a=f['shape']
            x=a[rg.integers(len(a),size=n)]
    x[:,0]+=2457000.
    return x
def addition(t,d,x,eps,phi):
    # Transit of the inner body, positive z away from the observer.
    # At inferior conjunction nu_star+omega_star = pi/2 (edge-on).
    e,w=eps,phi;nu=np.pi*.5-w
    E=np.arctan2(np.sqrt(1.-e*e)*np.sin(nu),e+np.cos(nu))
    tp=x[:,0]-x[:,1]*(E-e*np.sin(E))/T
    p=np.c_[x[:,1],e,tp,w,np.ones(len(x))]
    if np.max(e)==0.:
        return -np.sin(T*(t[None,:]-x[:,0,None])/x[:,1,None])*np.sinc(d[None,:]/x[:,1,None])
    return sum(rv(t+f*d,p)*a for f,a in [(-.38729833462,5/18),(0.,4/9),(.38729833462,5/18)])
def scale(d,mu,jit,phi):
    return d.inner(phi,mu,jit)
def readlong(key,case,rep,tag='orbit'):
    d=dataset(key,case)
    with np.load(STORE/tag/f'{key}_{case}_{rep}.npz')as f:
        x=f['x'];jit=f['jit']
        assert d.sites==list(f['sites'])
    return d,x,jit
def normalized(b,a,sd):
    # Integral on non-negative K with half-normal width sd.
    sig=1./np.sqrt(a+sd**-2);z=b*sig
    v=.5*z*z+np.log(2.*sig/sd)+log_ndtr(z)
    return v,z*sig,sig
def independent(d,z,g,p):
    err=0.
    for k in [0,1,2]:
        # Injection at +1 m/s reduces to Δq=2b-a. Compute in the
        # original covariance instead of the whitened contrast space.
        m=0.
        for i,w in enumerate(d.groups):
            C=w.C+g[k,i]**2*w.R
            u=np.column_stack([np.ones(w.n),z[k,w.sl],p[k,w.sl]])
            q=u.T@np.linalg.solve(C,u);Dq=q[1:,1:]-np.outer(q[1:,0],q[1:,0])/q[0,0]
            m+=Dq[0,1]-.5*Dq[1,1]
        b,a,_=scale(d,z[k:k+1],g[k:k+1],p[k:k+1])
        err=max(err,abs(m-(b-.5*a)[0]))
    assert err<1.e-6
    return err
def details(out,x,rows,d,r,case,tag,q):
    # Summaries at fixed outer draws; the evidences above integrate
    # the full nuisance posterior.
    z=OUT/tag;z.mkdir(exist_ok=True,parents=True)
    fn=f'{d.name}_{case}_{r}'
    save(z/f'per_{fn}.csv',out)
    save(z/f'sig_{fn}.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
    if case=='base':
        folder=STORE/tag;folder.mkdir(exist_ok=True,parents=True)
        np.savez_compressed(folder/f'{fn}.npz',raw=x,**q)
def test(case,r,tag,kind='orbit',key='w14'):
    d,x,jit=readlong(key,case,r,kind);n=len(x)
    seed=nums(f'timeRV_{case}_{r}')
    rg=np.random.default_rng(seed)
    star=np.clip(.75+.06*rg.normal(size=n),.5,1.)
    configs=['main','mild','65','96','sap','wide']if case in ('base','ser','activity','gp','cycle','split','check','check_ser','check_split','check_noESP','check_gp','check_activity','check_hk','check_indicators','clean')else ['main']
    out=[];rows=[];q={}
    for label in configs:
        ts=timing(label,r,n,rg,'sap' if label=='sap' else 'main')
        eps=np.zeros(n);phi=np.zeros(n)
        if label in ('mild','wide'):
            # Orientation and eccentricity conditioned on a transit.
            # omega_star = omega_planet + pi. Conditional uniform
            # angle modified by (1 - e sin omega) / (1 - e^2).
            eps=rg.uniform(0,.2 if label=='mild'else .5,size=n)
            phi=rg.uniform(0,T,size=n)
        prior=(1.-eps*np.sin(phi))/(1.-eps**2)
        v0=np.log(prior/np.mean(prior))
        b=np.empty(n);a=np.empty(n);cross=np.zeros((n,2));phase=np.empty(n)
        m=0.;tests=[]
        for s in chunks(x):
            mu=d.v[None,:]-rv(d.t,x[s])
            sh=addition(d.t,d.exposure,ts[s],eps[s],phi[s])
            b[s],a[s],_=scale(d,mu,jit[s],sh)
            if s.start==0:
                m=independent(d,mu,jit[s],sh)
                assert np.all(a[s]>0.)
            if label=='main':
                quad=-np.cos(T*(d.t[None,:]-ts[s,0,None])/ts[s,1,None])*np.sinc(d.exposure[None,:]/ts[s,1,None])
                cross[s,0],cross[s,1],_=scale(d,mu,jit[s],quad)
                phase[s]=d.inner(quad,sh,jit[s])[0]
                for k,B in enumerate(d.groups):
                    y=mu[:,B.sl]@B.proj;z=sh[:,B.sl]@B.proj
                    v=1./(1.+B.lin[None,:]*jit[s,k,None]**2)
                    if not s.start:tests.append([np.empty(n),np.empty(n)])
                    tests[k][0][s]=np.sum(y*v*z,1)
                    tests[k][1][s]=np.sum(z*v*z,1)
        info=dict(key=key,model=case,rep=r,N=n,nRV=d.n,seed=seed,timing=label,check=m)
        if label=='main':
            assert np.max(abs(sum(t[0]for t in tests)-b))<1.e-7
            flip,_,_=normalized(-b,a,1.)
            inv=cross[:,1]+1.
            det=(a+1.)*inv-phase**2
            qq=.5*(inv*b*b-2.*phase*b*cross[:,0]+(a+1.)*cross[:,0]**2)/det-.5*np.log(det)
            info.update(opposite=logmean(flip),free2=logmean(qq))
            for g,(B,A)in zip(d.groups,tests):
                W,H,G=normalized(B,A,1.)
                out.append(dict(**info,site=g.name,n=g.n,logb=logmean(W),Kscore=np.mean(B)/np.mean(A),
                    curvature=1./np.sqrt(np.mean(A)),fraction=np.mean(A)/np.mean(a),pplus=np.mean(ndtr(B/np.sqrt(A)))))
            q.update(shape=ts,a=a,b=b,jit=jit,star=star)
        # Signed diagnostic under a broad Gaussian of width 5 m/s.
        s=1./np.sqrt(a+1./25.);z=s*b
        w=norm(.5*z*z+np.log(s)+v0)
        info.update(signedP=w@ndtr(z),signedMean=w@(z*s),signedSD=np.sqrt(w@(s*s*(1.+z*z))-(w@(z*s))**2),signedESS=1./(w@w))
        for amp in (.25,.5,1.,2.,3.,5.):
            info['fixed'+str(amp)]=logmean(v0+b*amp-.5*a*amp**2)
        for width in (.3,1.,3.,10.):
            L,mu,s=normalized(b,a,width)
            z=mu/s
            logw=L+v0;w=norm(logw)
            us=np.clip(1.-ndtr(z)*rg.random(n),1.e-12,1.-1.e-13)
            k=np.maximum(0.,mu+s*ndtri(us))
            mass0,a0=mphys(ts[:,1],eps,np.maximum(k,1.e-12),star)
            mass=EARTH*mass0
            f=dict(**info,prior=width,logb=logmean(logw),ess=1./(w@w),peak=max(w),mass1=w@(mass>1.),
                mass3=w@(mass>3.),mass5=w@(mass>5.),mass10=w@(mass>10.))
            for n0,p in [('K',k),('earth',mass),('proxy_uas',1000.*25.19*a0),('Khat',b/a)]:qstats(f,n0,p,w)
            if label=='main' and width==1.:q.update(K=k,logw=logw,mass=mass)
            rows.append(f)
    details(out,x,rows,d,r,case,tag,q)
    y=next(r for r in rows if r['prior']==1. and r['timing']=='main')
    print(case,seed,*[round(y[k],5)for k in ('signedMean','signedSD','signedP','logb','opposite','free2','earth50','earth95','ess','check')])
if __name__=='__main__':
    tag,models=sys.argv[1:3];idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    g=models.split(',');r,j=divmod(idx,len(g));kind=sys.argv[3]if len(sys.argv)>3 else 'orbit'
    test(g[j],r,tag,kind)
