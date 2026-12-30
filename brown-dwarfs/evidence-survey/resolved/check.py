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
    H[h.ng:,h.ng:]=h.cov
    W=np.linalg.cholesky(H)
    S=solve_triangular(W,X,lower=True);R=solve_triangular(W,Y0,lower=True)
    beta=np.linalg.lstsq(S,R,rcond=None)[0]
    U=np.linalg.qr(S,mode='r')
    U=U*np.sign(U.diagonal())[:,None]
    chi=np.linalg.norm(R-S@beta)**2
    sky=-.5*(chi+(len(z)-len(beta))*np.log(T))-np.log(W.diagonal()).sum()-np.log(U.diagonal()).sum()
    shift=solve_triangular(U,np.r_[np.zeros(6),p[6:11]])
    draw=beta+shift;pl=draw[6];F=draw[7:].reshape(2,2)
    l,sig,v=np.linalg.svd(F)
    axis=sig[0];ci=np.linalg.det(F)/axis**2
    mt=(axis/pl)**3/p[0]**2;mb=mt*f;ma=mt*(1.-f)
    aa=p[17]/pl*ma**(2/3)*(Y/p[14])**(2/3)*J if 0 in h.planets else 0.
    bb=p[24]/pl*mb**(2/3)*(Y/p[21])**(2/3)*J if 1 in h.planets else 0.
    prior=np.log(3./(55.*np.log(.225/.08)*T**2*axis**4*(1.-ci**2)))+p[28]
    speed2=(draw[2:4]@draw[2:4])*(149597870.7/31557600./pl)**2
    secular=speed2*pl/(206264806.24709636*KV)
    zz=np.sqrt(sig[0]**2-sig[1]**2)*v[1,:]
    shared=0.
    if len(h.rv):
        t,y,s,r=h.rv.T
        vel=(zz@orbit(t,news,p[1],p[2])[1])*(-f*KV/pl)
        v0=t*secular
        if 0 in h.planets:v0+=KV/pl*rotate(p[14:21])[2]@orbit(t,*p[14:17])[1]
        curves=[]
        for sign in [-1.,1.]:
            err=y-v0-sign*vel
            ix=(r==0)
            # The CRIRES differences share the error of the first epoch.
            d=err[ix][1:]-err[ix][0];C=np.diag(s[ix][1:]**2)+s[ix][0]**2
            score=-.5*(np.linalg.slogdet(C)[1]+len(d)*np.log(T)+d@np.linalg.solve(C,d))
            tm=np.hypot(s[~ix],p[13])
            score+=np.log((1.-p[12])/2000.+p[12]*np.exp(-.5*((err[~ix]-p[11])/tm)**2)/(np.sqrt(T)*tm)).sum()
            curves.append(score)
        shared=logsumexp(curves)-np.log(2.)
    return sky+shared+prior,np.r_[chi,sky,axis,ci,ma*J,mb*J,aa,bb,prior,shared,beta,draw]
def jacobian(a,c,i,w):
    v=np.array([a,c,i,w])
    def R(t):return rotate([0.,0.,0.,*t])[:2].ravel()
    J=np.array([(R(v+z)-R(v-z))/(2.*np.max(z)) for z in np.diag([a*2.e-5,1.e-5,1.e-5,1.e-5])])
    return abs(abs(np.linalg.det(J))/(a**3*(1.-c**2))-1.)
def check(output):
    r=read(D/'scr_binary.csv')[1]
    assert r['variant']=='joint'
    h=Likelihood('sibling')
    z=np.full(h.dim,.5)
    z[:4]=np.log(float(r['period_yr'])/15.)/np.log(220./15.),float(r['ecc'])/.93,(2017.5-float(r['tp']))/float(r['period_yr']),np.log(float(r['q'])*10.)/np.log(12.)
    ll,p,d=h.get(z)
    assert ll>-1.e5
    old=np.array([float(r[k]) for k in ['chi2','plx','axis_mas','mass_A_mj','mass_B_mj']])
    new=d[[0,16,2,4,5]]
    print('replication',new,'absolute error',abs(new-old),flush=True)
    np.testing.assert_allclose(old,new,rtol=2.e-6,atol=1.e-7)
    rng=np.random.default_rng(4421937);summary=[]
    for name in ['main','paired','omit','noRV','rvs','noImages','allpeaks','noERIS','long','high','oldpeak','quoted']:
        for j in range(4):
            h=Likelihood(name,j)
            e=[];ja=[]
            for i in range(2400):
                t=rng.random(h.dim)
                if i%2==0:t[:4]=z[:4]+rng.normal(size=4)*.002
                ll,p,d=h.get(t)
                if ll< -5.e4:continue
                a,q=reference(h,p)
                err=max(abs(ll-a),np.max(abs(q-d[:len(q)])))
                assert err<1.e-4,(name,j,ll,a,err,q-d[:len(q)])
                e.append(err)
                ja.append(jacobian(d[2],d[3],*t[:2]))
                if len(e)==18:break
            assert len(e)==18 and max(ja)<2.e-6
            summary.append(dict(case=name,model=j,n=h.ng,images=h.ni//2,rv=len(h.rv),tests=len(e),
                        maxerr=max(e),jacobian=max(ja),replicated=max(abs(new-old))))
    print('tested',sum(r['tests'] for r in summary),max(r['maxerr'] for r in summary),flush=True)
    write(P/output,summary)
if __name__=='__main__':
    import sys
    check(sys.argv[1] if len(sys.argv)>1 else 'validated.csv')
