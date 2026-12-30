"""Astrometric error correlations and uncertain subsystem masses."""
from positions import *
from population import posterior
def correlated(base,sigma):
    # Independent astrometric origin error in each coordinate of a
    # visit group. Consecutive scans less than half a day apart are linked.
    import copy
    obj=copy.copy(base)
    s=np.argsort(base.t);g=np.zeros_like(s)
    g[s]=np.r_[0,np.cumsum(np.diff(base.t[s])>.5)]
    equal=(g[:,None]==g[None,:])
    sky=base.u[:,None]*base.u[None,:]+base.v[:,None]*base.v[None,:]
    K=np.diag(base.lam)+sigma**2*(base.R.T@(equal*sky)@base.R)
    obj.lam,W=np.linalg.eigh(K)
    obj.R=base.R@W;obj.r=base.r@W
    return obj
def simulate(keys=None):
    out=[]
    for k in sorted(keys or META):
        a=Track(k)
        b=correlated(a,.30)
        d=correlated(a,.60)
        for rep in range(4):
            seed=zlib.crc32(('orbital'+k).encode())%100000000+rep
            p=13 if k in ('g210','j0719','j1743','lhs')else 11
            x=qmc.Sobol(7,scramble=True,seed=seed).random_base2(p)
            z=a.motion(x)
            prior=.05*2.**x[:,6]
            mscale=lambda m:(m/a.mb)**(1./3.) if a.mb in (50.,60.)else 1.
            fractions={'control':prior,'mass30':prior*mscale(30.),'mass75':prior*mscale(75.)}
            for label,value in a.ratios(z,fractions):
                out.append(moments(k,label,rep,100,'q05to10',value))
            for name,obj in [('group30',b),('group60',d)]:
                for label,value in obj.ratios(z,{name:prior}):
                    out.append(moments(k,label,rep,100,'q05to10',value))
        print(k,len(out),flush=True)
    return out
def report(rows):
    out=[]
    for method in ['control','mass30','mass75','group30','group60']:
        d=[x for x in rows if x['model']==method]
        assert len(d)==len(META)*4
        arr=np.array([[float(r['BF'])for r in sorted((r for r in d if r['key']==k),key=lambda t:int(t['rep']))]for k in sorted(META)])
        z=posterior(arr.mean(axis=1));vals=[posterior(v)['upper95']for v in arr.T]
        out.append(dict(method=method,**z,low_rep=min(vals),high_rep=max(vals)))
    return out
if __name__=='__main__':
    r=simulate()
    save(O/'robust_draws.csv',r)
    d=report(r)
    save(O/'robust.csv',d)
    for v in d:print(v['method'],v['upper95'],v['low_rep'],v['high_rep'])

