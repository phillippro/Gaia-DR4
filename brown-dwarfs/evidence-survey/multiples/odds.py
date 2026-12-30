"""Cross-evaluate the posterior ensembles in a common unit cube.
The missing orbital elements have a normalized independent prior there.
"""
from infer import *
from scipy.special import expit
from scipy.optimize import brentq
from scipy.stats import qmc
from functools import lru_cache
def bar(a,b):
    z=brentq(lambda r:np.mean(expit(a-r))-np.mean(expit(r-b)),-100.,100.)
    return z,2*np.mean(expit(a-z))
def task(sys,tag,rep,n=16384):
    seed=354000+NAMES.index(sys)*40000+TAGS.index(tag)*1000+rep*100
    @lru_cache(None)
    def get(j):
        m=Fit(sys,tag,j)
        rng=np.random.default_rng(seed+j)
        with np.load(OUT/(file(sys,tag,j,rep)+'.npz')) as f:
            ix=rng.choice(len(f['w']),n,p=f['w'])
            u=f['u'][ix];ll=f['ll'][ix];z=float(f['logz'])
            for i in (0,n//3,n-1):assert abs(m(m.transform(u[i]))-ll[i])<1.e-6
        return m,u,ll,z
    def val(m,x):
        return np.fromiter((m(m.transform(a)) for a in x),np.float64,len(x))
    out=[];start=time.time()
    for j,k in ([(0,2),(0,1),(1,3),(2,3),(0,4),(0,5)] if tag=='full' else [(0,2),(0,1),(1,3),(2,3)] if tag in ('paired','paired32','standard32') else [(0,2)]):
        p,x,l,z=get(j)
        q,y,r,s=get(k)
        match=[q.names.index(a) for a in p.names]
        extra=[i for i,a in enumerate(q.names) if a not in p.names]
        U=np.empty_like(y);U[:,match]=x
        U[:,extra]=qmc.Sobol(len(extra),scramble=True,seed=seed+j*13+k).random_base2(int(np.log2(n)))
        assert np.max(abs(q.transform(U[0])[match]-p.transform(x[0])))<1.e-9
        f=val(q,U)-l;b=r-val(p,y[:,match])
        z1,ov=bar(f,b)
        a0=bar(f[:n//2],b[:n//2])[0];a1=bar(f[n//2:],b[n//2:])[0]
        row=dict(pair=sys,tag=tag,rep=rep,n=n,small=j,big=k,ln=z1,overlap=ov,half=abs(a0-a1),
               nested=s-z,delta=z1-s+z,seed=seed)
        out.append(row)
        print(row,round(time.time()-start,1),flush=True)
    save(R/('bridge_%s_%s_%d.csv'%(sys,tag,rep)),out)
if __name__=='__main__':
    a,b=[v.split(',') for v in sys.argv[1:3]]
    rep,h=divmod(int(sys.argv[3]),len(a)*len(b))
    task(a[h//len(b)],b[h%len(b)],rep,2**int(sys.argv[4]))
