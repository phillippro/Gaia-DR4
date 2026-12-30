"""What distinguishes the star from the companion at identical B-A reflex amplitude?

Every endpoint has the *same* log amplitude distribution, conditional on the wide
masses, truncated to the intersection of the physical A and B mass supports.
We integrate paths between endpoints. Intermediate masks are controlled likelihood
experiments and are not additional physical hypotheses.
"""
from draws import *
from sample import Posterior
from bridge import eff,stratified
from scipy.special import ndtri,ndtr
from itertools import permutations
import sys,time
lib.link_motion.argtypes=[ptr,ct.c_int];lib.link_motion.restype=None
def setlinks(m,mask):lib.link_motion(m.ptr,int(mask))
def scale(X,n):
    a=n-4 if n==16 else n-3
    return np.cbrt((X[:,a]*MJ)**2*X[:,a+1])
def prior(X,n,side):
    u=scale(X,n)
    # Common amplitude expressed as the required stellar planet mass (Jupiter masses).
    lo=np.maximum(.03,.001*u);hi=np.minimum(13.,.1*u)
    mass=np.exp(X[:,n+1])*(1. if side=='A' else u)
    length=np.log(13./.03 if side=='A' else 100.)
    ans=np.zeros(len(u))
    ok=(mass>=lo)&(mass<=hi)&(hi>lo)
    ans[ok]=length/np.log(hi[ok]/lo[ok])
    return ans
def endpoint(k,folder):
    m=Model(k)
    r=dict(hd=k,folder=folder)
    for j,side in [(1,'A'),(2,'B')]:
        X,M,w,z,*_=load(k,j,[folder])
        q=prior(X,m.nw,side)
        r.update({side+'_logz':z,side+'_correction':np.log(w@q),side+'_within':w@(q>0),side+'_ess':ess(w*q)})
    r.update(delta_A_B=r['A_logz']-r['B_logz']+r['A_correction']-r['B_correction'])
    return r
def validate(m,X):
    n=m.nw
    p=X.copy();p[:,n+1]+=np.log(scale(X,n))
    ref=m.batch(p,'A')[0]
    setlinks(m,0);old=m.batch(X,'B')[0]
    setlinks(m,15);full=m.batch(X,'B')[0]
    np.testing.assert_allclose(ref,full,rtol=5.e-11,atol=5.e-7)
    mask=np.r_[np.where(np.repeat(m.d['bb'],2),0,8),np.ones(m.ng),np.full(m.nh,2),np.full(m.nr,4)].astype(int)
    err=0.
    for y,x in zip(p[:4],X[:4]):
        a=m.predict(y[:n+7],'A')[0];setlinks(m,0)
        b=m.predict(x[:n+7],'B')[0]
        for i in range(16):
            setlinks(m,i)
            rel=m.predict(x[:n+7],'B')[0]
            err=max(err,np.max(abs(rel-np.where(mask&i,a,b))))
    setlinks(m,0)
    assert err<1.e-7
    return err,max(abs(ref-full))
class Common:
    def __init__(self,m,chart,sc):
        self.m=m;self.post=Posterior(m,'B',scale=sc,chart=chart)
        self.dim=self.post.dim;self.n=m.nw
    def evaluate(self,U,a,b):
        setlinks(self.m,a);L,X=self.post.batch(U,True)
        q=prior(X,self.n,'B')
        take=np.isfinite(L)&(q>0.)
        setlinks(self.m,b)
        Y=np.full(len(U),-np.inf)
        if take.any():Y[take]=self.m.batch(X[take],'B',False)[0]
        # Share proposal Jacobian and matched support. A direct score has no Jacobian.
        setlinks(self.m,a)
        V=np.full(len(U),-np.inf)
        if take.any():V[take]=self.m.batch(X[take],'B',False)[0]
        u=np.full(len(U),-np.inf);r=u.copy()
        u[take]=L[take]+np.log(q[take])
        r[take]=Y[take]-V[take]
        return u,r
def transit(g,Z,i,j,moves,rng):
    n,d=Z.shape
    L,R=g.evaluate(ndtr(Z),i,j)
    assert np.isfinite(L+R).all()
    pos=g.n
    groups=[np.arange(pos,pos+7),np.arange(d),np.arange(pos),np.arange(pos+7,d)]
    pattern=[0,1,2,3,0,1,0,0,2,3]
    scales=np.ones(4);ids0=np.arange(n)
    beta=0.;gain=0.;step=0
    while beta<1.:
        if eff((1.-beta)*R)>.74:t=1.
        else:
            lo=beta;hi=1.
            for k in range(50):
                mid=(lo+hi)*.5
                if eff((mid-beta)*R)>.74:lo=mid
                else:hi=mid
            t=lo
        assert t>beta and step<150
        dw=(t-beta)*R;gain+=logsumexp(dw)-np.log(n)
        ix=stratified(dw,rng);Z,L,R,ids0=Z[ix],L[ix],R[ix],ids0[ix]
        beta=t;step+=1
        rate=np.zeros((4,2))
        for k in range(moves):
            idx=pattern[k%10];ids=groups[idx]
            N=n//2;p=rng.permutation(n)
            for a,c in [(p[:N],p[N:]),(p[N:],p[:N])]:
                Y=Z[a].copy();q=Y[:,ids];dlog=0.
                if idx==0 and k%10==0:
                    W=rng.normal(size=q.shape)
                elif idx==0 and k%10==7:
                    u=ndtr(q);f=np.exp(-np.log(10.)-np.log(100.)*u[:,0])
                    ft=f+rng.normal(size=N)*rng.choice([.001,.01,.1,1.])/np.ptp(g.m.d['tg'])
                    ft=np.where((ft>=.001)&(ft<=.1),ft,f)
                    u[:,0]=(-np.log(ft)-np.log(10.))/np.log(100.)
                    u[:,4:7]=(u[:,4:7]+rng.normal(size=(N,3))*.006)%1.
                    W=ndtri(np.clip(u,1.e-14,1.-1.e-14));dlog=np.log(f/ft)
                elif (k+step)%4==1:
                    b=min(.92,1.7*scales[idx]/np.sqrt(len(ids)))
                    W=q*np.sqrt(1.-b*b)+rng.normal(size=q.shape)*b
                else:
                    x=rng.integers(N,size=N);y=(x+rng.integers(1,N,size=N))%N
                    dif=Z[np.ix_(c[x],ids)]-Z[np.ix_(c[y],ids)]
                    W=q+2.38/np.sqrt(2.*len(ids))*scales[idx]*rng.uniform(.7,1.1)*dif+1.e-4*rng.normal(size=q.shape)
                    dlog=.5*((q*q).sum(1)-(W*W).sum(1))
                Y[:,ids]=W;A,B=g.evaluate(ndtr(Y),i,j)
                ok=np.log(rng.uniform(size=N))<(A-L[a])+t*(B-R[a])+dlog
                Z[a[ok]]=Y[ok];L[a[ok]]=A[ok];R[a[ok]]=B[ok]
                rate[idx]+=ok.sum(),N
        scales=np.clip(scales*np.exp(.55*(rate[:,0]/np.maximum(1,rate[:,1])-.27)),.2,1.4)
        if hasattr(g,'history'):
            g.history.append((beta,gain,len(np.unique(ids0)),*rate[:,0]/np.maximum(rate[:,1],1)))
    if hasattr(g,'history'):g.parents=ids0
    return Z,gain,step,len(np.unique(ids0))
def run(i,n=3072,moves=20):
    k=IDS[i%6];rep=i//6
    order=list(permutations([1,2,4]))[rep%6]
    if k=='206893':
        # Include the effect on c-A at a series of places in the path.
        which=[3,2,1,3,0,2][rep%6];order=order[:which]+(8,)+order[which:]
    st=time.time();seed=4290700+i;rng=np.random.default_rng(seed)
    folder=['main','slice','main','slice','main','slice'][rep%6]
    path,info=next(list_results(k,2,[folder]))
    m=Model(k)
    with np.load(path) as z:
        w=probability(z['lw']);X=z['x'];q=prior(X,m.nw,'B')
        ii=resamp(w*q,n,rng);g=Common(m,z['chart'],info['scale'])
        U=z['u'][ii];err,dl=validate(m,X[ii[:60]])
        Lq,_=g.evaluate(U,0,0)
        check=g.post.batch(U)
        np.testing.assert_allclose(Lq,check+np.log(q[ii]),rtol=1.e-9,atol=1.e-6)
    Z=ndtri(U);a=0;gain=0.;rows=[]
    for h in order:
        b=a+h
        Z,v,steps,survive=transit(g,Z,a,b,moves,rng)
        gain+=v
        r=dict(hd=k,rep=rep,folder=folder,seed=seed,start=a,end=b,channel=h,n=n,moves=moves,
                steps=steps,increment=v,lnZrel=gain,ancestors=survive,max_error=err,logL_error=dl,elapsed=time.time()-st)
        a=b;rows.append(r)
        print(k,rep,a,round(v,5),round(gain,5),steps,survive,round(r['elapsed'],1),flush=True)
    setlinks(m,0)
    write('links_%02d'%i,rows)
    if rep==0:write('common_'+k,[endpoint(k,f) for f in ['main','slice','bridge']])
if __name__=='__main__':run(*[int(x) for x in sys.argv[1:]])

