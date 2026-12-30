"""Coordinate-exchange design using the sampling window alone, independent of simulated signals."""
from draws import *
import sys
def choose(k,n,seasons,rng):
    rows=[v for v in csv.DictReader(open(D/'inputs'/'pool.csv')) if v['hd']==k and int(v['season'])<=seasons]
    times=np.array([float(r['mjd']) for r in rows])
    labels=np.array([int(r['season']) for r in rows]);t=times-times[0]
    T=np.ptp(t)
    # Harmonic power of the time window at differences/sums spanning the search band.
    f=np.linspace(1./T,.199,int(np.ceil(.199*T*3.))+1)
    Z=np.exp(2j*np.pi*t[:,None]*f[None,:])/n
    group=np.array([(i%seasons)+1 for i in range(n)])
    def objective(B):
        v=(B.real**2+B.imag**2)
        return (.2*v.max(axis=1)**4+np.mean(v**4,axis=1)*3.+np.mean(v[:,:min(40,len(f))]**3,axis=1)*.06)
    best=np.inf
    for _ in range(5):
        chosen=[]
        for g in group:
            candidates=np.flatnonzero(labels==g)
            if chosen:candidates=candidates[np.min(abs(t[candidates,None]-t[chosen]),axis=1)>=5.]
            chosen.append(rng.choice(candidates))
        x=np.array(chosen)
        for j in range(12):
            move=0
            for ix in rng.permutation(n):
                rest=np.delete(x,ix)
                idx=np.flatnonzero((labels==group[ix])&(np.min(abs(t[:,None]-t[rest]),axis=1)>=5.))
                crit=objective(Z[rest].sum(0)+Z[idx])
                pick=idx[np.argmin(crit)]
                if pick!=x[ix]:move+=1
                x[ix]=pick
            if not move:break
        score=objective(Z[x].sum(0)[None,:])[0]
        if score<best:best=score;sol=np.sort(x)
    v=abs(Z[sol].sum(0))
    return [dict(**rows[ix],mode='w%d_%d'%(n,seasons),index=i+1,score=best,maxwindow=v.max()) for i,ix in enumerate(sol)]
if __name__=='__main__':
    rng=np.random.default_rng(4229);vis=[]
    for k in IDS:
        for n,s in [(6,1),(6,2),(9,2),(12,2),(12,3),(16,3)]:
            r=choose(k,n,s,rng)
            print(k,n,s,r[0]['maxwindow'],flush=True);vis.extend(r)
    with open(D/'inputs'/'planned.csv','w') as f:
        w=csv.DictWriter(f,vis[0].keys());w.writeheader();w.writerows(vis)

