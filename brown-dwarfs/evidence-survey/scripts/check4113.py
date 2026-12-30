"""Check the additional-body odds with independently normalized paths.
The 526-day planet is always first. Its prior never changes, so the
two-planet run has no exchangeability factor. The high-eccentricity orbit
makes a subtraction of noisy independent log normalizations unattractive.
"""
from known4113 import *
import switch as sw
from ratio import drop,insert,ratio
from scipy.special import logsumexp
def check_bar(rep,n=8192,reps=6):
    rng=np.random.default_rng(8005100+rep)
    m=Model(K)
    targets={};data={};z={};jobs={}
    for j in (1,3,4):
        fn,info=list(list_results(K,j,['planet4113']))[rep]
        with np.load(fn) as p:
            obj=Planet(m,HOSTS[j],info['scale'],chart=np.array(p['chart']))
            if j==1:chart=p['chart'];scale=info['scale']
            np.testing.assert_allclose(p['chart'],chart)
            assert scale==info['scale']
            ix=resamp(probability(p['lw']),n,rng)
            U=p['u'][ix]
            a,X=obj.batch(U,True)
            np.testing.assert_allclose(X,p['x'][ix],atol=1.e-7)
            data[j]=(U,a)
            z[j]=info['logz'];targets[j]=obj
    out=[]
    for j in (3,4):
        V,A=data[1];U,B=data[j]
        pq=[]
        for i in range(reps):
            aug=insert(V,rng.random((n,7)),1,m.nw)
            pq.append(targets[j].batch(aug)-A)
        qp=B-targets[1].batch(drop(U,1,m.nw))
        pq=np.concatenate(pq)
        ans,overlap=ratio(pq,qp)
        chunks=[ratio(v,w)[0] for v,w in zip(np.array_split(pq,16),np.array_split(qp,16))]
        value=dict(rep=rep,n=n,reps=reps,j=j,independent=z[j]-z[1],adjacent=ans,overlap=overlap,
                   error=np.std(chunks,ddof=1)/4.,ln_forward=logsumexp(pq)-np.log(len(pq)))
        print(value,flush=True);out.append(value)
    write('planet4113_bar_%d'%rep,out)
def run(task,n=4096,moves=24):
    rep,mode=divmod(task,5)
    if mode==0:return check_bar(rep,n*2,6)
    j=[2,4][(mode-1)%2]
    reverse=mode>2
    def inputs(k,model,folder,r,rng):
        fn,info=list(list_results(K,model,['planet4113']))[rep]
        with np.load(fn) as a:
            ix=resamp(probability(a['lw']),r,rng)
            return a['u'][ix],a['chart'],info['scale']
    sw.Posterior=Planet
    sw.particles=inputs
    sw.path(K,j,reverse,n,moves,rep)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
