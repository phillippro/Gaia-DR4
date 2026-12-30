"""Independent dense Gaussian normalization, orbit and two-node tests."""
from likelihood import *
from scipy.linalg import solve_triangular
def reference(h,p):
    z=h.data
    t,E,N,y,s,pf,col,host,scale=z.T
    news=p[0]*Y
    m=np.arange(len(t))>=h.ng
    a=(host==0)&~m;b=(host==1)&~m
    X=np.c_[E*~m,N*~m,E*~m*scale*t/Y,N*~m*scale*t/Y,col*a,col*b,pf*scale]
    f=p[3]/(1.+p[3])
    coords=orbit(t,news,p[1],p[2])[0]
    Y0=y.copy()
    for j in h.planets:
        r=p[14+7*j:21+7*j];aa=rotate(r)@orbit(t,*r[:3])[0]
        obs=(E*aa[0]+N*aa[1])*scale
        Y0-=np.where(m,2*j-1,(b if j else a))*obs
    X=np.c_[X,(np.r_[coords*E,coords*N]*(np.where(m,1.,host-f)*scale)).T]
    H=np.zeros((len(z),len(z)))
    H[:h.ng,:h.ng]=np.diag((s**2+p[4+host.astype(int)]**2)[:h.ng])
    S0=H[:h.ng,:h.ng].diagonal().copy()
    H[:h.ng,:h.ng]+=np.diag(h.extra[:,0]**2)
    H[h.ng:,h.ng:]=h.cov
    W=np.linalg.cholesky(H)
    S=solve_triangular(W,X,lower=True);R=solve_triangular(W,Y0,lower=True)
    beta=np.linalg.lstsq(S,R,rcond=None)[0]
    U=np.linalg.qr(S,mode='r')
    U=U*np.sign(U.diagonal())[:,None]
    chi=np.linalg.norm(R-S@beta)**2
    sky=-.5*(chi+(len(z)-len(beta))*np.log(T))-np.log(W.diagonal()).sum()-np.log(U.diagonal()).sum()
    shift=solve_triangular(U,np.r_[p[30:36],p[6:11]])
    draw=beta+shift;pl=draw[6];F=draw[7:].reshape(2,2)
    l,sig,v=np.linalg.svd(F)
    axis=sig[0];ci=np.linalg.det(F)/axis**2
    mt=(axis/pl)**3/p[0]**2;mb=mt*f;ma=mt*(1.-f)
    aa=p[17]/pl*ma**(2/3)*(Y/p[14])**(2/3)*J if 0 in h.planets else 0.
    bb=p[24]/pl*mb**(2/3)*(Y/p[21])**(2/3)*J if 1 in h.planets else 0.
    prior=np.log(3./(50.*np.log(.10/.035)*T**2*axis**4*(1.-ci**2)))+p[28]
    zz=np.sqrt(sig[0]**2-sig[1]**2)*v[1,:]
    shared=0.
    if len(h.rv):
        t,y,s=h.rv.T[1:4]
        vel=(zz@orbit(t,news,p[1],p[2])[1])*(-KV/pl)
        v0=np.zeros(len(t))
        times=[r[5:5+int(r[4])] for r in h.rv]
        for j in h.planets:
            pars=p[14+7*j:21+7*j]
            sp=KV/pl*rotate(pars)[2]@orbit(np.hstack(times),*pars[:3])[1]
            v0+=(1-2*j)*np.array([a.mean() for a in np.split(sp,np.cumsum(list(map(len,times)))[:-1])])
        curves=[]
        for sign in [-1.,1.]:
            err=y-v0-sign*vel
            # Explicitly propagate the common error if the first night is subtracted.
            diff=err[1:]-err[0];C=np.diag(s[1:]**2)+s[0]**2
            score=-.5*(np.linalg.slogdet(C)[1]+len(diff)*np.log(T)+diff@np.linalg.solve(C,diff))
            curves.append(score)
        shared=logsumexp(curves)-np.log(2.)
    corr=0.
    if h.law:
        from scipy.special import gammaln
        diff=(Y0-X@draw)[:h.ng]
        g=H.diagonal()[:h.ng]
        corr=.5*sum(np.log(2*np.pi*g)+diff**2/g)
        if h.law==3:
            cov=S0[:,None]+np.array([0.,25.,14400.])
            vals=-(np.log(2*np.pi*cov)+diff[:,None]**2/cov)*.5
            corr+=logsumexp(vals,axis=1,b=np.array([.969,.028,.003])).sum()
        else:
            for i,part in enumerate(h.extra[:,1].astype(int)):
                j=part-1
                if 0<=j<i:continue
                ix=[i,j] if j>=0 else [i]
                n=len(ix);cov=np.diag(S0[ix]-.04)+.04
                v=diff[ix]
                corr+=gammaln((4+n)/2)-gammaln(2.)-.5*(n*np.log(4*np.pi)+np.linalg.slogdet(cov)[1])
                corr-=.5*(4+n)*np.log1p(v@np.linalg.solve(cov,v)/4)
    return sky+shared+prior+corr,np.r_[chi,sky,axis,ci,ma*J,mb*J,aa,bb,prior,shared,beta,draw]
def jacobian(a,c,i,w):
    v=np.array([a,c,i,w])
    def R(t):return rotate([0.,0.,0.,*t])[:2].ravel()
    J=np.array([(R(v+z)-R(v-z))/(2.*np.max(z)) for z in np.diag([a*2.e-5,1.e-5,1.e-5,1.e-5])])
    return abs(abs(np.linalg.det(J))/(a**3*(1.-c**2))-1.)
def start(h):
    u=np.full(h.dim,.5)
    u[:6]=np.log(26.37/15.)/np.log(4.),.341/.8,.5-.5/26.37,np.log(.829/.45)/np.log(1.5/.45),.44,.48
    return u
def location(c):
    from scipy.optimize import minimize
    h=Likelihood(c)
    s=np.array([.004,.005,.0004,.002,.01,.01]);z=start(h)
    def objective(d):
        z[:6]=start(h)[:6]+d*s
        if min(z)<0 or max(z)>1:return 1.e15
        return -h(z)
    res=minimize(objective,np.zeros(6),method='Nelder-Mead',options=dict(initial_simplex=np.r_[np.zeros((1,6)),np.eye(6)],maxiter=1800,xatol=1.e-7,fatol=1.e-7))
    objective(res.x)
    ll,p,d=h.get(z)
    print(c,round(ll,4),np.round(p[:6],5),np.round(d[[0,2,4,5,9,27]],5),flush=True)
    return z[:6],d
def validate(cases,output='checked.csv',count=24):
    rows=[]
    rng=np.random.default_rng(3054402)
    for c in cases.split(','):
        center,d=location(c)
        for j in range(4):
            h=Likelihood(c,j);errors=[];tests=[];jac=[]
            for k in range(count*20):
                z=rng.random(h.dim);z[:6]=center+rng.normal(size=6)*[.004,.004,.0004,.002,.01,.01]
                if min(z)<0 or max(z)>1:continue
                val,p,d=h.get(z)
                if val<=-1.e80:continue
                expected,o=reference(h,p)
                errors.append(abs(expected-val));tests.append(abs(o-d[:32]).max())
                jac.append(jacobian(d[2],d[3],rng.uniform(0,T),rng.uniform(0,T)))
                if len(errors)==count:break
            assert len(errors)==count and max(errors)<.00002 and max(tests)<.00003 and max(jac)<.000001,(c,j,len(errors),max(errors or [0]),max(tests or [0]),max(jac or [0]))
            rows.append(dict(case=c,j=j,n=count,max_ll=max(errors),max_values=max(tests),max_jac=max(jac)))
    write(P/output,rows)
if __name__=='__main__':
    import sys
    validate(*sys.argv[1:])
