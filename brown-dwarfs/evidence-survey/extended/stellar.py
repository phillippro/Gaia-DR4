"""Independent prior insertion for the stellar planet tests.

Use a pole-enhanced proposal for low stellar velocity amplitudes. Draw the
short-period A axis in log length. The lower model contributes a draw of
the linear orbit, wide mean motion and jitter. For a fitted outer scale we
include a defensive draw over the full length proposal. Recompute both
physical masses, both short-orbit fractions and each normalization after
the change. The coordinate space of the lower posterior remains fixed.
"""
from anchors import *
import ctypes as ct
from scipy.stats import qmc
ll.lib=lambda:fn('stellar.so')
out=HERE/'stellar'
def batch(h,p):
    assert not h.law and p.shape==(len(p),len(h.u)) and h.model&1
    p=np.ascontiguousarray(p,np.float64)
    f=h.engine.newstar
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p];f.restype=None
    z=np.empty((len(p),11));f(h.ptr,len(p),p.ctypes.data,h.model,z.ctypes.data)
    return z
def ranges(ma,mb,law):
    # All physical priors uniform in log fraction at given masses.
    # B limits in matched branches expressed in the same coordinate as A.
    r=np.cbrt(mb/ma)
    matched=law in ('common','cap13','commonSmall')
    small=law in ('small','commonSmall')
    if small:
        lo=.03/ma;hi=13./ma
    else:
        lo=.001*np.ones_like(ma);hi=.1*np.ones_like(ma)
    if matched:
        lo=np.maximum(lo,.001*r);hi=np.minimum(hi,.1*r)
    if law in ('cap13','commonSmall'):
        hi=np.minimum(hi,np.minimum(13./ma,13.*r/mb))
    if law=='gsmall':
        lo=np.full_like(ma,.000075);hi=np.full_like(ma,.03)
    assert np.all(hi>lo)
    return lo,hi,matched
def factors(ma,mb,qa,qb,law,B):
    lo,hi,matched=ranges(ma,mb,law)
    span=np.log(hi/lo)
    dw=(np.log(100.)/span*((qb>0.)&(qb*np.cbrt(mb/ma)>=lo)&(qb*np.cbrt(mb/ma)<=hi))
        if B and matched else np.ones_like(ma))
    return dw*((qa>=lo)&(qa<=hi))/span,dw
def interval(h):
    if not h.close:
        f=h.meta[2]**(1/3);ma=h.meta[2]*J
        return np.log([min(.03/ma,.001)*f,max(13./ma,.1)*f])
    low=h.meta[0]/(1.+h.qrange[1]);high=h.meta[1]/(1.+h.qrange[0])
    return np.log([min(.000075,.03/(J*high))*low**(1/3),
                   200.*max(.1,13./(J*low))*high**(1/3)])
def sample(h,ma,par,u,style):
    # Proposal in q_A times cube root of total mass times parallax
    # (or a physical length for wide tracks). Defensive component
    # encompasses every allowed mass, distance and pole.
    L,H=interval(h)
    if h.close:
        d=np.log(par*np.cbrt(ma/J))
        lo=np.maximum(L,d+np.log(np.minimum(.000075,.03/ma))-.32)
        hi=np.minimum(H,d+np.log(np.maximum(.1,13./ma))+.32)
        wide=.08
        x=np.where(u[:,0]<wide,L+(H-L)*u[:,1],lo+(hi-lo)*u[:,1])
        q=wide/(H-L)+(1.-wide)*((x>=lo)&(x<=hi))/(hi-lo)
    else:
        x=L+(H-L)*u[:,1];q=np.full(len(x),1./(H-L))
    # cos(i) symmetric about zero, the absolute value is uniform in
    # the physical prior. Mix the two proposals in the same coordinate.
    a=(.22 if style==0 else .42);floor=3.e-9 if style==0 else 1.e-6
    span=np.log1p(1./floor)
    v=np.where(u[:,2]<a,u[:,3],floor*np.expm1(u[:,3]*span))
    q*=a+(1.-a)/((v+floor)*span)
    cosi=(1.-v)*np.where(u[:,4]>.5,1.,-1.)
    P=10.*30.**u[:,5]
    z=np.c_[P,.80*u[:,6],u[:,7],np.exp(x)*(P/Y)**(2/3),cosi,T*u[:,8],T*u[:,9]]
    return z,np.log(q)
def fill(h,p,z):
    p=p.copy()
    p[:,14:21]=z
    if h.close:
        p[:,9]=1.;p[:,13]=1.e-7
        # p[28] already contains just the Jacobian for the B signal
        # when present. The new A coordinate uses log length directly.
    return p
def laws(h):
    return ['large','small','common','cap13','commonSmall']+(['gsmall'] if h.close else [])
def check0(c,j,n):
    assert j in (0,2)
    h=Anchored(c,j+1);g=Anchored(c,j)
    rng=np.random.default_rng(sr.seed(c,j,7,132346))
    pts=[];llh=[];extra=[];low=[];mu=[];err=0.
    testlaw='large' if 'smallA' not in c else ('gsmall' if h.close else 'small')
    # Draw from the production cube in the high-dimensional model to
    # verify the Jacobian for every accepted sample.
    for trial in range(200000):
        x=rng.uniform(.04,.96,h.dim);i=h.iSig
        z,p,m=h.get(x)
        if z<-1.e75:continue
        Q,p0,m0=g.get(np.r_[x[:i],x[i+7:]])
        f=fill(h,p0[None,:],p[None,14:21])[0]
        pts.append(f);llh.append(z);extra.append(p[28]-p0[28]);mu.append(m)
        if len(pts)==n:break
    assert len(pts)==n
    pts=np.array(pts);m=batch(h,pts);mm=np.array(mu)
    err=max(abs(m[:,0]+extra-llh))
    assert err<1.e-5,(c,j,err)
    np.testing.assert_allclose(m[:,1:],mm[:,[4,5,50,51,36,1,9,8,6,7]]-
       np.eye(1,10,7)*np.array(extra)[:,None],atol=1.e-6,rtol=1.e-12)
    ma,mb,qa,qb=m[:,1:5].T
    f,w=factors(ma,mb,qa,qb,testlaw,bool(j))
    np.testing.assert_allclose(np.log(f*h.bound[0][2]),extra,atol=1.e-10)
    for law in laws(h):
        f,w=factors(ma,mb,qa,qb,law,bool(j))
        if law in ('common','cap13'):
            import host_exchange
            np.testing.assert_allclose(f*np.log(100.),host_exchange.ratio(mm,j+1,0 if law=='common' else 13),atol=1.e-12)
    return dict(case=c,j=j,n=n,testlaw=testlaw,maxerr=err)
def study(c,j,rep,e,tag,guide=None):
    g=Anchored(c,j);h=Anchored(c,j+1)
    assert 'smallA' not in c and 'ground' in c
    k=sr.seed(c,j,rep,742018 if guide is None else 742877);rng=np.random.default_rng(k);N=1<<e
    U=qmc.Sobol(11 if guide is None else 16,scramble=True,seed=k).random_base2(e)
    r=rep%2
    with np.load(sr.root(c,j,r)) as f:
        w=f['w'];p=f['p'];m=f['meta'];l=f['ll'];check=f['U'][:64]
    np.testing.assert_allclose(sr.logvalues(g,check),l[:64],atol=2.e-6,rtol=0.)
    perm=rng.permutation(len(w));cdf=np.cumsum(w[perm]);cdf[-1]=1.
    ix=perm[np.searchsorted(cdf,U[:,-1])]
    style=(rep//2)%2
    if guide is None:z,q=sample(h,m[ix,4],m[ix,36],U,style)
    else:z,q=guide(h,p,m,w,ix,U,style,k)
    outp=np.empty((N,11))
    for start in range(0,N,16384):
        sl=slice(start,start+16384)
        outp[sl]=batch(h,fill(h,p[ix[sl]],z[sl]))
    good=outp[:,0]>-1.e75
    v=outp[good];ma,mb,qa,qb=v[:,1:5].T
    score=v[:,0]-l[ix[good]]-q[good]
    P,ecc,_,x,ci=z[good,:5].T
    speed=1000.*T*KV*x/P*np.sqrt((1-ci*ci)/(1.-ecc*ecc))/(v[:,5] if h.close else 1.)
    tables=[];peaks=[]
    for law in laws(h):
        s,d=factors(ma,mb,qa,qb,law,j)
        upd,norm=factors(m[:,4],m[:,5],m[:,50],m[:,51],law,j)
        lower=w@norm
        a=s>0.;assert a.any() and lower>0.
        y=score[a]+np.log(s[a])
        t=logsumexp(y);wt=np.exp(y-t)
        wh=ix[good][a];idx=np.flatnonzero(good)[a];wp=np.bincount(wh,weights=wt)
        da=logsumexp(y[idx<N//2]);db=logsumexp(y[idx>=N//2])
        ans=dict(case=c,key=h.key,edge='A0' if not j else 'AB_B',tag=tag,rep=rep,src=r,seed=k,N=N,
           law=law,logBF=t-math.log(N*lower),log_low=math.log(lower),log_high=t-math.log(N),
           ess=1./(wt@wt),parent=1./(wp@wp),peak=max(wt),max_parent=max(wp),half=abs(da-db),
           valid=a.sum(),pole=wt@(abs(ci[a])>.99),mass13=wt@(v[a,9]<=13.),
           short=wt@(P[a]<30.),long=wt@(P[a]>100.))
        for col,field in [('K',speed),('mass',v[:,9]),('P',P),('alpha',x if h.close else x*v[:,5]),('e',ecc)]:
            for key,u in zip(('05','16','50','84','95'),sr.quantile(field[a],wt)):ans[col+key]=u
        tables.append(ans);print(c,j,rep,law,ans['logBF'],ans['ess'],ans['peak'],flush=True)
        for k0 in np.argsort(-wt)[:12]:
            ix0=np.where(a)[0][k0]
            peaks.append(dict(case=c,edge=ans['edge'],tag=tag,rep=rep,src=r,law=law,weight=wt[k0],parent=wh[k0],
             draw=idx[k0],P=P[ix0],m=v[ix0,9],K=speed[ix0],e=ecc[ix0],cosi=ci[ix0],mean=z[idx[k0],2],
             node=z[idx[k0],5],omega=z[idx[k0],6],delta_rv=v[ix0,7]-m[wh[k0],9],delta_sky=v[ix0,6]-m[wh[k0],1]))
    out.mkdir(exist_ok=True);name=sr.stamp(c,j,rep)+'_'+tag+'.csv'
    write(out/('int_'+name),tables);write(out/('peaks_'+name),peaks)
if __name__=='__main__':
    act=sys.argv[1];cases=sys.argv[2].split(',')
    if act=='check':
        z=[check0(c,j,int(sys.argv[3])) for c in cases for j in [0,2]]
        write(HERE/sys.argv[4],z);print(len(z),max(row['maxerr'] for row in z))
    else:
        k=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
        rep,a=divmod(k//2,len(cases))
        study(cases[a],2*(k%2),rep+int(sys.argv[5]),int(sys.argv[3]),sys.argv[4])
