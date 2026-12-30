"""Conditional evidence versus mass, by integrating out the shared parallax.

For wide pairs only, all angular and RV priors fixed. q means the dark
satellite fraction of the total mass of the B subsystem. One primitive
profile is exact for every signed physical semimajor axis in AU.
"""
import analysis as a
from analysis import *
from scipy.stats import qmc
from numpy.polynomial.legendre import leggauss
import ctypes as ct
a.ll.lib=lambda:a.fn('profile14.so')
out=HERE/'profiles'
archive=sr.ROOT
def choose(case):
    # Reuse the independent original paired sample as an external check.
    new=case.split('-')[0] in {r['key'] for r in LIST}
    ll.D=ex.D=I if new else ll.P/'input'
    sr.ROOT=archive if new else archive.parent/'duals'
    return new
def batch(h,p):
    assert not h.close and not h.law and p.shape==(len(p),len(h.u))
    p=np.ascontiguousarray(p,np.float64)
    f=h.engine.ps_many
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_void_p];f.restype=None
    z=np.empty((len(p),3))
    f(h.ptr,len(p),p.ctypes.data,h.model,z.ctypes.data)
    assert z[:,0].min()>-1.e80 and z[:,2].min()>0.
    return z.T
def recover(h,p):
    # After eliminating all other columns, A(x) is the squared
    # whitened norm of the parallax column, b(x) its product with y.
    d=.06
    p[:,24]=0.;ll0,m,A=batch(h,p)
    p[:,24]=d;llp,mp,Ap=batch(h,p)
    p[:,24]=-d;lln,mn,An=batch(h,p)
    C=(Ap-An)/(4*d);D=((Ap-A)+(An-A))/(2*d*d);E=(mp*Ap-mn*An)/(2*d)
    assert np.all(D>=-1.e-7)
    assert np.min(D*A-C*C)>-1.e-6*max(1,np.max(A*D))
    state=(m,A,C,D,E)
    err=max(float(np.max(abs(delta(state,y*d)-(v-ll0)))) for y,v in [(1,llp),(-1,lln)])
    assert err<2.e-6,err
    return state,err
def delta(state,x):
    m,A,C,D,E=state
    d=x*(2*C+x*D)
    # Expand about the old fitted parallax, avoiding the cancellation
    # of two large terms b(x)^2/A(x) and b(0)^2/A(0).
    return .5*(2*m*x*(E-m*C)-(m*x)**2*D+(x*E-m*d)**2/(A+d)-np.log1p(d/A))
def proof(case,n=48):
    new=choose(case);results=[]
    for j in [0,1]:
        low,high=Fit(case,j),Fit(case,j+2)
        assert not low.law and not low.close
        rng=np.random.default_rng(sr.seed(case,j,0,30934145))
        U=rng.uniform(.025,.975,(n,high.dim))
        p=np.array([high.vector(x).copy() for x in U])
        s=p[:,24].copy()
        state,err=recover(high,p)
        p[:,24]=s
        pred=delta(state,s)
        direct=np.array([high.direct(v)[0]-low.direct(v)[0] for v in p])
        dense=np.array([independent(high,v)[-1]-independent(low,v)[-1] for v in p])
        d=np.max(abs(pred-direct));r=np.max(abs(pred-dense))
        assert max(d,r)<3.e-6,(case,d,r)
        results.append(dict(case=case,edge=['B0','AB_A'][j],n=n,err_ref=err,err_total=d,err_dense=r,swA=low.meta[5],swB=low.meta[6]))
    return results
def average(state,scale,qmin,qmax,n=10):
    nodes,wt=leggauss(n)
    X=scale*np.sqrt(qmin*qmax)
    out=None
    for q,w in zip((qmax/qmin)**(nodes*.5),wt*.5):
        t=math.log(w)+delta(state,X*q)
        out=t if out is None else np.logaddexp(out,t)
    return out
def sizes(m):
    # Use fixed physical masses only where the full window fits the prior.
    for l,h,name in [(1.,1.8,'one'),(1.5,2.5,'two'),(3.,5.,'threefive'),(4.,5.,'fourfive')]:
        if h<=.10*m+1.e-10:yield name,l/m,h/m
def run(c,r,j,expo,tag,base_rep=None):
    new=choose(c);g=Fit(c,j);h=Fit(c,j+2)
    assert not g.law and not g.close
    rep=r%2 if base_rep is None else base_rep
    key=sr.seed(c,j,r,5760823);rng=np.random.default_rng(key)
    U=qmc.Sobol(7,scramble=True,seed=rng).random_base2(expo)
    with np.load(sr.root(c,j,rep)) as f:
        weight=f['w'];order=rng.permutation(len(weight))
        cdf=np.cumsum(weight[order]);cdf[-1]=1.
        ix=order[np.searchsorted(cdf,U[:,6])]
        p=f['p'][ix]
        ell=f['ll'][ix[:64]]
        ref=f['U'][ix[:64]]
    np.testing.assert_allclose(sr.logvalues(g,ref),ell,rtol=0.,atol=2.e-6)
    assert p.shape[1]==len(h.u)
    P=10.*30.**U[:,0]
    p[:,21:24]=np.c_[P,.8*U[:,1],U[:,2]]
    p[:,25:28]=np.c_[2*U[:,3]-1,T*U[:,4],T*U[:,5]]
    state,err=recover(h,p)
    m0=h.meta[3]*J
    refx=(h.meta[3]*(P/Y)**2)**(1./3)*.0471
    pred=delta(state,refx)
    zz=np.c_[ref,U[:64,:3],np.full(64,math.log(47.1)/math.log(100)),U[:64,3:6]]
    observed=sr.logvalues(h,zz)-ell
    d=np.max(abs(observed-pred[:64]))
    assert d<2.e-6,(d,c,rep,j)
    rows=[];checks=[]
    def save(name,m,lq,hq,f,lo,hi):
        mask=(P>=lo)&(P<hi)
        width=math.log(hi/lo)/math.log(30.)
        count=width*len(f);L=logsumexp(f[mask])
        w=np.exp(f[mask]-L)
        a=np.bincount(ix[mask],weights=w)
        half=[logsumexp(v[t]) for t,v in zip(np.split(mask,2),np.split(f,2))]
        row=dict(case=c,key=h.key,rep=r,source_rep=rep,j=j,edge=('B0','AB_A')[j],seed=key,N=len(P),
                 mass=m,nominal=int(abs(m-m0)<1.e-7),region=name,q0=lq,q1=hq,m0=m*lq,m1=m*hq,p0=lo,p1=hi,
                 prior=width*math.log(hq/lq)/math.log(100),n=mask.sum(),logBF=L-math.log(count),
                 weight_max=w.max(),ess=1/(w@w),parent_max=max(a),parent_ess=1/(a@a),halves=abs(half[0]-half[1]))
        rows.append(row)
        return row
    # Integrate log q at common period/orientation/parent draws. Keep a
    # disjoint partition of the broad prior for a strict closure check.
    for m in sorted({round(m0,7),30.,50.,75.}):
        scale=((m/J)*(P/Y)**2)**(1./3)
        qq=[.001,.01,.03,.05,.08,.10]
        seg=[];cells=[];qerr=0.
        for name,l,u in zip(['small','mid','below','centre','last'],qq,qq[1:]):
            f=average(state,scale,l,u,12)
            ff=average(tuple(b[:512] for b in state),scale[:512],l,u,24)
            qerr=max(qerr,abs(logsumexp(ff)-logsumexp(f[:512])))
            for lo,hi in [(10.,30.),(30.,100.),(100.,300.)]:
                cells.append(save(name,m,l,u,f,lo,hi))
            seg.append(f+math.log(math.log(u/l)))
        for name,k in [('full',0),('large',2),('tail',3)]:
            t=logsumexp(seg[k:],axis=0)-math.log(math.log(.1/qq[k]))
            whole=save(name,m,qq[k],.1,t,10.,300.)
            save(name,m,qq[k],.1,t,100.,300.)
            if k==0:baseline=whole
        for name,l,u in sizes(m):
            f=average(state,scale,l,u,12)
            for lo,hi in [(10.,30.),(30.,100.),(100.,300.),(60.,130.)]:
                save(name,m,l,u,f,lo,hi)
        part=logsumexp([x['logBF']+math.log(x['prior']) for x in cells])
        assert abs(part-baseline['logBF'])<1.e-9
        checks.append(dict(case=c,rep=r,source_rep=rep,j=j,seed=key,mass=m,N=len(P),base=len(weight),
                           err_response=err,err_prior=d,err_quad=qerr,err_sum=abs(part-baseline['logBF'])))
        print(c,r,j,m,baseline['logBF'],qerr,flush=True)
    out.mkdir(exist_ok=True);suffix='%s_%s_%d_%d.csv'%(tag,c,r,j)
    write(out/('cells_'+suffix),rows);write(out/('check_'+suffix),checks)
if __name__=='__main__':
    action=sys.argv[1];cases=sys.argv[2].split(',')
    if action=='check':
        v=sum([proof(c,int(sys.argv[3])) for c in cases],[])
        write(HERE/sys.argv[4],v)
        print(len(v),max(x['err_dense'] for x in v))
    elif action=='run':
        idx=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
        r,i=divmod(idx//2,len(cases))
        run(cases[i],r+int(sys.argv[5]),idx%2,int(sys.argv[3]),sys.argv[4])
    else:raise Exception(action)
