"""Close the four-hypothesis calculation in G 239-25.

Add the B coordinates directly to the full prior for the lower model.
For A and AB, use the fresh tempered posteriors. For 0 and B, remove
their RV jitters and reweight by the independent SOPHIE prediction.
Overlap in this test measures the quality of the B edge only.
"""
from marginal_path import *
from scipy.optimize import brentq
from scipy.stats import qmc
from scipy.special import expit
def solve(v,w):
    f=lambda x:expit(v-x).mean()-expit(x-w).mean()
    x=brentq(f,-180.,180.,xtol=1.e-10)
    a,b=expit(v-x),expit(x-w)
    assert abs(a.mean()-b.mean())<1.e-8
    return x,2.*a.mean(),a,b
def pull(model,r,law,rng,n,scheme):
    j=model.j;c=model.c
    if j&1:
        with np.load(M/(name(c,j,r,law,scheme)+'.npz')) as data:
            f=data['F'];U=data['U']
            np.testing.assert_allclose(model(U[:512],law),f[:512],atol=1.e-6,rtol=1.e-10)
            return U,f,data['ids'],float(data['lnBF']),float(data['low_pred']),len(U)
    with np.load(sr.root(c,j,r%3)) as d:
        u=compact(d['U'][resample(d['w'],n,rng)])
    f,p,A,laws,_,corr=reward(model,u,law,96,True)
    assert corr<1.e-5,corr
    w=norm(laws[law]);ids=resample(w,n,rng)
    return u[ids],f[ids],ids,0.,logsumexp(laws[law])-np.log(n),1./(w@w)
def stats_B(U,posterior,k):
    p,m,V=posterior.sky(U)
    q=m[:,11];mass=m[:,4]
    assert abs(q*m[:,2]-mass).max()<1.e-5
    return dict(**{label+tag:y for label,value in [('m',mass),('period',p[:,21]),('q',q),('mb',m[:,2]),('alpha',p[:,24])]
             for tag,y in zip(('05','50','95'),np.quantile(value,[.05,.5,.95]))},
             long=np.mean(p[:,21]>100.),heavy=np.mean(mass>4.),below80=np.mean(m[:,2]<80.))
def runbar(c,j,r,law,n,scheme,trial):
    seed=sr.seed(c+law+scheme,j,r,658311)
    rng=np.random.default_rng(seed)
    h,g=Score(c,j+2),Score(c,j)
    A,a,i,l,u,w=pull(g,r,law,rng,n,scheme)
    B,b,s,k,v,x=pull(h,r,law,rng,n,scheme)
    assert h.dim==g.dim+7 and len(A)==len(B)
    # Stratify the seven unused uniforms in the lower model and pair
    # them randomly with resampled lower states. No new fitted prior.
    if trial:
        take=rng.choice(len(A),512,replace=False)
        A=A[take];B=B[take];a=a[take];b=b[take];i=i[take];s=s[take]
    n=len(A)
    z=qmc.Sobol(7,seed=seed,scramble=True).random_base2(int(np.ceil(np.log2(n))))[:n]
    low=np.c_[A,z[rng.permutation(n)]]
    drop=B[:,:-7].copy()
    np.testing.assert_allclose(g.param(drop)[:,:21],h.param(B)[:,:21],atol=1.e-9)
    f=h(low,law)-a;t=b-g(drop,law)
    assert not np.isnan(f).any() and not np.isnan(t).any()
    y,over,w0,w1=solve(f,t)
    shards=[solve(v0,v1)[0] for v0,v1 in zip(np.array_split(f,8),np.array_split(t,8))]
    fam=[np.bincount(jj,weights=vv/vv.sum()) for jj,vv in [(i,w0),(s,w1)]]
    ref=dict(case=c,edge='AB_A' if j else 'B0',r=r,law=law,n=n,scheme=scheme,seed=seed,ln=y,BF=np.exp(y),
          overlap=over,split=np.std(shards,ddof=1)/np.sqrt(8.),half=max(shards)-min(shards),
          ess=min(1./(q@q)for q in fam),peak=max(q.max()for q in fam),low_ess=w,high_ess=x,
          forward=logsumexp(f)-np.log(n),reverse=np.log(n)-logsumexp(-t),
          admissible=np.isfinite(f).mean(),covered=np.isfinite(t).mean(),lowpred=u,highpred=v,
          lnA0=l,lnAB_B=k,**stats_B(B,h,j))
    print('bridge',c,j,r,law,ref,flush=True)
    write(out/(('edgetest_'if trial else 'edge_')+name(c,j,r,law,scheme)+'.csv'),[ref])
if __name__=='__main__':
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    tag,scheme,start=sys.argv[1:4]
    r,z=divmod(ix,8)
    runbar(hd.bases[z%2],z//2%2,r+int(start),['none','bad200'][z//4],18432,scheme,tag=='test')
