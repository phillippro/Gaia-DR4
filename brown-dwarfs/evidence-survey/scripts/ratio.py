"""Check nested log ratios by Bennett's acceptance-ratio identity on a common cube.
For each edge, augment the smaller model by a fresh draw from the extra prior. Its
likelihood is independent of those seven uniforms. This check uses posterior shapes
rather than the separate estimates of the normalizing constants.
"""
from draws import *
from sample import Posterior
from scipy.optimize import brentq
from scipy.special import expit
import sys,time
EDGES=[(0,1,0),(0,2,0),(1,3,1),(2,3,0),(1,4,1)]
def drop(U,j,n):return np.delete(U,np.arange(n+7*j,n+7*j+7),axis=1)
def insert(U,q,j,n):
    i=n+7*j
    return np.ascontiguousarray(np.c_[U[:,:i],q,U[:,i:]])
def ratio(v,w):
    def f(x):return expit(v-x).mean()-expit(x-w).mean()
    x=brentq(f,-150.,150.,xtol=1.e-9)
    return x,2*expit(v-x).mean()
def run(k,folder='main',key=0,N=4096,L=3):
    start=time.time();pick={};targets={};Z={};ans=[];m=Model(k)
    rng=np.random.default_rng(4910+int(k)+{'main':0,'slice':12000,'bridge':23000,'third':32000,'shortarc':34000}[folder]+key)
    for j,h in enumerate(HOSTS):
        paths=list(list_results(k,j,[folder]));path,d=paths[key]
        with np.load(path) as a:
            sc=d.get('scale',.96)
            targets[j]=Posterior(m,h,scale=sc,chart=a['chart'])
            w=probability(a['lw'])
            sel=resamp(w,N,rng)
            U=a['u'][sel]
            val,x=targets[j].batch(U,True)
            assert np.allclose(x,a['x'][sel],rtol=1.e-9,atol=1.e-7)
            pick[j]=(U,val)
            Z[j]=d['logz']
    for lo,hi,pos in EDGES:
        V,A=pick[lo];U,B=pick[hi]
        pq=[]
        for _ in range(L):
            augmented=insert(V,rng.random((N,7)),pos,m.nw)
            dq=targets[hi].batch(augmented)-A
            pq.append(dq)
        large=drop(U,pos,m.nw)
        # For exchangeable two-star planets average over which one was removed.
        qp=B-targets[lo].batch(large)
        if hi==4:qp=np.r_[qp,B-targets[lo].batch(drop(U,0,m.nw))]
        pq=np.concatenate(pq);x,overlap=ratio(pq,qp)
        runs=np.array([ratio(v,w)[0] for v,w in zip(np.array_split(pq,8),np.array_split(qp,8))])
        ans.append(dict(hd=k,folder=folder,key=key,lo=lo,hi=hi,n=N,L=L,ln_ratio=x,direct=Z[hi]-Z[lo],
            residual=x-Z[hi]+Z[lo],overlap=overlap,split_error=runs.std(ddof=1)/np.sqrt(len(runs))))
    print(k,folder,key,np.round([r['ln_ratio'] for r in ans],3),np.round([r['overlap'] for r in ans],3),round(time.time()-start,2),flush=True)
    return ans
if __name__=='__main__':
    i=int(sys.argv[1]);k=IDS[i%6];table=[]
    mode=sys.argv[2] if len(sys.argv)>2 else 'base'
    for f in (['main','slice','bridge'] if mode=='base' else ['third']):
        table.extend(run(k,f))
    write('ratio_'+mode+'_'+k,table)

