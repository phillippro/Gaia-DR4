"""Independent annealed SMC integrals on the full GQ Lup prior.
No modes, periods, barycentric orbits or noise values are seeded by a nested
fit. Keep repeated SMC estimates separate; their descendants are correlated.
"""
import nested as nx
from nested import *
sys.path.insert(0,str(D.parent/'scripts'))
from bridge import anneal
import conditional as cond
cases=['base','strict','noRV','noCross','relative400','tight']
nx.cuts=cond.cuts=lambda:cases
nx.O=nx.O/'temper';nx.O.mkdir(exist_ok=True,parents=True)
cond.write=lambda k,rows:write('smc_'+k,rows)
class Target:
    def __init__(self,p):
        self.p=p;self.dim=p.n;self.n=9;self.q=p.n-5
    def batch(self,U):return self.p.batch(U)
def fit(t,rep,n,moves):
    i,j=nx.plan()[t]
    case=cases[i];h=hosts[j]
    seed=415037+rep*100+t
    rng=np.random.default_rng(seed)
    q=Density(case,h)
    start=time.time()
    Z,L,lnz,H,ncall=anneal(Target(q),rng,n,moves)
    U=ndtr(Z)
    z,x,m,a,parts=q.batch(U,True)
    np.testing.assert_allclose(L,z,atol=1.e-8)
    w=np.ones(n)/n
    row=dict(index=t,target='gqlup',case=case,h=h,j=j,rep=rep,seed=seed,live=n,n=q.n,lnZ=lnz,
             err='',ncall=ncall,time=time.time()-start,ess='',maxw=1./n,moves=moves,temperatures=len(H),
             ancestry=int(H[-1,5]),**stats(q.m,h,x,m,a,w))
    np.savez_compressed(nx.path(t,rep),u=U,x=x,m=m,a=a,z=z,w=w,logz=lnz,error=np.nan,temperatures=H)
    write('smc_gq_%02d_%d'%(t,rep),[row])
    print('result',case,j,rep,lnz,H[-1,5],time.time()-start,flush=True)
def ratios(i,rep):
    # Same normalized test as nested.py. The AA comparison is specific
    # to the first case and is reported only with complete input files.
    idx=i
    out=[];contrast=[]
    for j in [0,1]:
        out+=cond.odds(idx,rep,j,16)
        if j==0 or idx==0:contrast+=cond.transfer(idx,rep,j)
    cond.write('conditional_%02d_%d'%(idx,rep),out)
    cond.write('assignment_%02d_%d'%(idx,rep),contrast)
if __name__=='__main__':
    task=int(sys.argv[2])
    if sys.argv[1]=='fit':
        n,m=map(int,sys.argv[3:5])
        fit(task%25,task//25,n,m)
    else:ratios(task%6,task//6)
