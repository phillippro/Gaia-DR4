"""Require the *same* rotating surface and shift in the two disjoint bands.

Use separate error ellipsoids so we do not have to estimate a 14 by 14
covariance from 22 nights. A single mixing parameter gives a lower bound
on the minimum possible maximum distance. Solving the bounded fits until
the upper and lower bounds agree verifies simultaneous feasibility.
For comparison also fit all 14 outputs with empirical cross-covariance.
Only retrospective stress tests of the chosen line and surface model.
"""
from gradient_limits import np,sp,sg,sys,load_gradient,setup,MODES,K,bg
from scipy.stats import f
from functools import lru_cache
ROOT=sg.ROOT/'together'
MOTIONS={'zero':0.,'published':K,'observed':.22181057637046,'free':None}
@lru_cache(None)
def cutoff(n,p,alpha):
    m=n-2
    return p*m/(m+1-p)*f.isf(alpha,p,m+1-p)
def bands(mode,records,sub):
    part=[]
    for j in (1,2):
        b,V,D,L,R,p,meta=setup(mode,records,j,sub)
        t,g,y,*_=sp.measured(mode,j)
        if j==1:t0=t;g0=g
        else:assert np.all(t==t0)and np.all(g==g0)
        part.append((y[:,1:],b[1:],V[1:,1:],D[1:],L[1:],R[1:]))
    y,b,V,D,L,R=zip(*part)
    n=22-4*int(sub=='no_low')-int(sub.startswith('drop'))
    Y=np.column_stack(y)
    a,B,*_=sp.operators(g,Y,Y,Y[:,:,None],Y[:,:,None],sub)
    assert np.allclose(a,np.r_[b[0],b[1]])
    assert np.allclose(B[:7,:7],V[0]) and np.allclose(B[7:,7:],V[1])
    two=np.zeros_like(B)
    for i in range(2):two[7*i:7*i+7,7*i:7*i+7]=V[i]
    return a,B,two,np.concatenate(D),np.vstack(L),np.vstack(R),p,n
def fit(data,mode,sub,spec,alpha,cap,motion):
    a,B,two,D,L,R,p,n=data
    # spec=pair uses Hotelling threshold in 14 dimensions; spec=max
    # uses Bonferroni for the two seven-dimensional ellipsoids.
    joint=spec=='pair'
    k=MOTIONS[motion];free=k is None;k=0. if free else k
    W=np.linalg.inv(np.linalg.cholesky(B if joint else two))
    crit=cutoff(n,14,.05)if joint else cutoff(n,7,.025)
    M=np.c_[L-alpha*R,L+alpha*R]*.5 if alpha>0 else L
    A=W@M;u=W@D;y=W@(a-D*k)
    bound=cap/p
    # Weighted solves give certificates valid for any value of lambda
    # and any remaining nuisance coefficients and free velocity.
    lo=0.;hi=1.;best=-1.;high=np.inf
    for count in range(1,65):
        w=(lo+hi)*.5
        h=np.repeat(np.sqrt([w,1.-w]),7)
        vec,dk,res,gap=sp.approximate(h[:,None]*A,h*y,bound,h*u if free else None)
        r=y-A@vec-u*dk;d=np.sum(r.reshape(2,-1)**2,axis=1)
        fmax=max(d) if not joint else sum(d)
        low=(res-gap*2)*(2. if joint else 1.)
        if low>best:
            best=low
            dual=W.T@(r if joint else h*h*r)
            best_w=w
        if fmax<high:
            high=fmax;x=vec.copy();v=k+dk;at=w
        if high-best<2.e-6*(1.+high):break
        if d[0]>d[1]:lo=w
        else:hi=w
        if lo==hi or joint:break
    assert -1.e-6<high-best<.00005*(1.+high),(mode,sub,motion,high,best,w,count)
    if alpha==0.:m=x;s=np.zeros_like(m)
    else:m=(x[8:]+x[:8])*.5;s=alpha*(x[8:]-x[:8])*.5
    q=np.concatenate([.5*(r[:4]+r[4:])if j==1 else .5*(r[:4]-r[4:])for r in(m,s)for j in (1,-1)])
    d=a-M@x-D*v
    e=np.linalg.solve(np.linalg.cholesky(two),d)
    red,blue=np.sum(e.reshape(2,-1)**2,axis=1)
    both=d@np.linalg.solve(B,d)
    assert abs((max(red,blue)if not joint else both)-high)<1.e-5*(1.+high)
    return dict(source=mode,subset=sub,n=n,spec=spec,gradient=alpha,cap=cap,model=motion,
        velocity=1000*v,loss=high,lower=best,critical=crit,ratio=high/crit,
        red=red,blue=blue,pair=both,weight=at,steps=count,endpoint=p*max(abs(x)),
        actual=p*max(abs(m)+abs(s)),trend=p*max(abs(s)),pmax=p,
        certificate_weight=best_w,**{'dual'+str(i):v0 for i,v0 in enumerate(dual)},
        **dict(zip([c+str(j)for c in 'gtuv'for j in range(4)],q)))
def run(mode):
    root=ROOT/mode;root.mkdir(exist_ok=True,parents=True)
    c=load_gradient(mode);out=[]
    for sub in ['full','no_low']+(['drop%d'%j for j in range(22)]if mode=='emp'else []):
        data=bands(mode,c,sub)
        main=sub=='full'
        for alpha in ([0.,.1,.25,.5,1.]if main else [.25]):
            for cap in ([.3,.5,.6,.7,.85,.999] if main else [.7,.999]):
                for motion in MOTIONS:
                    for spec in (['max','pair']if main else ['max']):
                        r=fit(data,mode,sub,spec,alpha,cap,motion);out.append(r)
        print(mode,sub,len(out),flush=True)
    fname=root/'split.csv'
    if fname.is_file():
        old=bg.read(fname)
        assert len(old)==len(out)
        for v,r in zip(old,out):
            for k in v:
                if v[k]==str(r[k]):continue
                assert np.isclose(float(v[k]),float(r[k]),rtol=1.e-6,atol=1.e-6)
    bg.save(fname,out)
if __name__=='__main__':run(sys.argv[2].split(',')[int(sys.argv[1])])

