"""Four-model test with the same distribution of reflex displacements on A and B.

At each nuisance draw, intersect the two physically allowed log lengths.
At any common phase an additional rotation of omega by pi transfers the
motion between A and B without changing a single B−A prediction.
Evaluate the direct A↔B bridge, and the four individual evidence corrections
from the original posterior. This does not change the astrometric data.
"""
import sys
import check
from extended import Extended
import search
from likelihood import *
out=P/'equal'
def targets(block):
    keys=[r['key'] for r in read(P/'targets.csv')]
    assert len(keys)==14
    if block=='core':return keys
    if block=='angle':return [k+'-angle' for k in keys if search.root(k+'-angle',3,0).exists()]
    return block.split(',')
def volume(p,m,j):
    # m stores host masses in Jupiter masses. The ratio does not depend
    # on unknown scale or parallax for either wide-orbit parametrization.
    r=np.cbrt(m[:,5]/m[:,4])
    hi=np.minimum(1.,r)*.10
    lo=np.maximum(1.,r)*.001
    assert np.all(hi>lo)
    correction=np.ones(len(p))
    for k in range(2):
        if not j&(1<<k):continue
        f=m[:,50+k]*(r if k==1 else 1.)
        correction*=(np.log(100.)/np.log(hi/lo))*((f>=lo)&(f<=hi))
    return correction
def inspect(c,j,r):
    h=Extended(c,j)
    assert h.Aband==h.period==(10.,300.) and h.u[29]==.10
    a=search.root(c,j,r)
    with np.load(a,allow_pickle=False) as d:
        w=d['w'];p=d['p'];m=d['meta'];z=d['U'];ll=d['ll'];k=float(d['logz']);seed=int(d['seed'])
    assert seed==search.seed(c,j,r) and z.shape==(len(w),h.dim)
    assert abs(w.sum()-1.)<1.e-8
    v=volume(p,m,j)
    if h.close:np.testing.assert_allclose(m[:,5]/m[:,4],p[:,3],rtol=1.e-8)
    else:np.testing.assert_allclose(m[:,5]/m[:,4],h.meta[3]/h.meta[2],rtol=1.e-8)
    w*=v
    f=w.sum()
    assert f>0.
    w/=f
    rec=dict(case=c,rep=r,j=j,n=len(v),ratio=f,ess=1./(w@w),maxw=max(w),logz_old=k,logz_new=k+math.log(f))
    for b in range(2):
        if not j&(1<<b):continue
        b1=14+b*7
        d=p[:,b1+3]*(1. if h.close else m[:,36])
        for key,col in [('alpha',d),('m',m[:,6+b]),('P',p[:,b1])]:
            for suffix,y in zip(['05','16','50','84','95'],search.quantile(col,w)):
                rec[key+'AB'[b]+suffix]=y
    return rec,(h,z,ll,w)
def maprows(a,b,X):
    # Same physical scale. The original log-length proposals include
    # different superset widths in the fitted-mass (close) case.
    k,x,width=a.bound[0];l,y,span=b.bound[0]
    Z=X.copy()
    Z[:,-4]=(np.log(x/y)+width*Z[:,-4])/span
    Z[:,-1]=(Z[:,-1]+.5)%1.
    return Z,np.log(width/span)
def direct(c,r,data,n):
    rng=np.random.default_rng(search.seed(c,1,r,94785))
    v=[];val=dict(case=c,rep=r,n=n)
    for i in [1,2]:
        h,z,logq,w=data[i]
        g=data[3-i][0]
        assert g.dim==h.dim
        ii=rng.choice(len(w),size=n,p=w)
        q=z[ii];t,jac=maprows(h,g,q)
        assert np.all((t>=0.)&(t<=1.))
        inv,undo=maprows(g,h,t)
        np.testing.assert_allclose(inv,q,atol=2.e-14)
        assert abs(undo+jac)<1.e-12
        new=np.full(n,-1.e90);sky=np.full(n,np.nan);rv=sky.copy()
        lo=14 if i==1 else 21
        err=0.
        for k,other in enumerate(t):
            x,p,m=g.get(other)
            if k<64:
                a,f,u=h.get(q[k])
                np.testing.assert_allclose(a,logq[ii[k]],atol=1.e-6,rtol=1.e-11)
                vec=check.matrix(f[lo:lo+7])+check.matrix(p[35-lo:42-lo])
                err=max(err,np.max(abs(vec)))
                assert err<1.e-9 and abs(f[lo]-p[35-lo])<1.e-9
            if x<=-1.e75 or not volume(p[None,:],m[None,:],3-i)[0]:continue
            new[k]=x+jac
            if k<256:
                a,f,u=h.get(q[k])
                rv[k]=m[9]-u[9];sky[k]=new[k]-a-rv[k]
        good=new>-1.e70
        delta=new-logq[ii]
        label='AB'[i-1]
        val['common_'+label]=good.mean()
        val['clone_error_'+label]=err
        for key,y in [('rv',rv),('sky',sky)]:
            y=y[np.isfinite(y)]
            if len(y):val[key+'_'+label]=np.median(y)
        v.append(delta if i==1 else -delta)
    center,o=search.bar(*v)
    d=search.bar(v[0][:n//2],v[1][:n//2])[0]
    e=search.bar(v[0][n//2:],v[1][n//2:])[0]
    val.update(ln_BA=center,overlap=o,half=abs(d-e))
    return val
def run(c,n,limit):
    out.mkdir(exist_ok=True);results=[];pair=[]
    for rep in range(limit):
        if not search.root(c,3,rep).exists():break
        mem={}
        for j in range(4):
            q,d=inspect(c,j,rep)
            results.append(q)
            if j in (1,2):mem[j]=d
        v=direct(c,rep,mem,n);pair.append(v)
        print(c,rep,v['ln_BA'],v['overlap'],flush=True)
    assert results
    write(out/('prior_'+c+'.csv'),results)
    write(out/('cross_'+c+'.csv'),pair)
if __name__=='__main__':
    cases=targets(sys.argv[1])
    if sys.argv[2]=='all':todo=cases
    else:todo=[cases[int(sys.argv[2])]]
    for case in todo:run(case,int(sys.argv[3]),int(sys.argv[4]))

