"""Evaluate the same forward and reverse orbit proposals for two Gaia
reductions. The original cube and importance chart are kept. Ratios include
a complete physical reevaluation of Gaia on the new input. Both sides of
the Bennett identity are tilted by their own, normalized likelihood ratios.
Absolute normalizations from distinct data sets are never compared.
"""
import sys,os
os.environ['BD_RAW_COMPARE']=sys.argv[1]
from gaia_alternative import *
from ratio import Posterior,EDGES,drop,insert,expit,brentq
from scipy.stats import qmc
def bar(f,r,s,t):
    s=s/s.sum();t=t/t.sum()
    def fn(x):return s@expit(f-x)-t@expit(x-r)
    z=brentq(fn,-150.,150.)
    a,b=s*expit(f-z),t*expit(z-r)
    return z,2*a.sum(),ess(a),ess(b)
class Tilt:
    def __init__(self,cls,old,new,h,record):
        self.m=old;self.alt=new;self.h=h;fn,info=record
        with np.load(fn) as a:
            self.target=cls(old,h,info.get('scale',.96),chart=a['chart'])
            self.u=a['u'];self.w=probability(a['lw']);self.info=info
            x=a['x'][:10]
            np.testing.assert_allclose(self.target.batch(self.u[:10],True)[1],x,atol=1.e-6,rtol=1.e-11)
    def process(self,u):
        s,x=self.target.batch(u,True)
        ok=np.isfinite(s);d=np.zeros(len(s))
        x=x[ok]
        if len(x):
            a=self.m.batch(x,self.h,False)[0];b=self.alt.batch(x,self.h,False)[0]
            assert min(a)>-1.e80 and min(b)>-1.e80
            d[ok]=b-a
        return np.array([s,s+d])
    def draw(self,rng,n):
        ix=resamp(self.w,n,rng)
        u=self.u[ix]
        L=self.process(u)
        assert np.isfinite(L).all()
        return u,L,probability(L[1]-L[0])
def compare(task,n=8192):
    k,a,b,folders=select(task)
    m=Model(k,data=a);alt=Model(k,data=b)
    ctor=Posterior
    if k=='42581':from additional import Wide as ctor
    if k=='4113':from known4113 import Planet as ctor
    edges=[(1,3,1),(1,4,1)] if k=='4113' else [EDGES[i] for i in [0,1,2]]
    js=sorted(set(e for t in edges for e in t[:2]))
    paths={j:list(list_results(k,j,folders(j))) for j in js}
    rng=np.random.default_rng(629758+task);rows=[]
    for rep in range(len(paths[js[0]])):
        models={j:Tilt(ctor,m,alt,HOSTS[j],paths[j][rep]) for j in js}
        seeds={j:models[j].draw(rng,n) for j in js}
        for lo,hi,pos in edges:
            v,A,s=seeds[lo];u,B,t=seeds[hi]
            q=qmc.Sobol(7,scramble=True,seed=rng).random_base2(int(np.log2(n))+1)
            F=np.column_stack([models[hi].process(insert(v,c,pos,m.nw))-A for c in np.split(q,2)])
            R=B-models[lo].process(drop(u,pos,m.nw))
            o=bar(F[0],R[0],np.ones(2*n),np.ones(n))
            z=bar(F[1],R[1],np.tile(s,2),t)
            def shift(a):return logsumexp(a[1]-a[0])-np.log(n)
            direct=shift(B)-shift(A)
            row=dict(key=keys[task],hd=k,lo=lo,hi=hi,rep=rep,old=o[0],new=z[0],delta=z[0]-o[0],direct=direct,
                old_overlap=o[1],new_overlap=z[1],eff_numerator=z[2],eff_denominator=z[3],ess0=ess(s),ess1=ess(t),
                max0=s.max(),max1=t.max())
            rows.append(row)
            print(keys[task],lo,hi,rep,round(o[0],4),round(z[0],4),round(z[1],3),flush=True)
    write('qcbar_'+keys[task],rows)
if __name__=='__main__':compare(task,*map(int,sys.argv[2:]))
