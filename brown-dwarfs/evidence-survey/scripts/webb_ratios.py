"""Numerical control on the exploratory Gl 758 MIRI and IFU measurements.
Use matched full fits and ratios, avoiding between-run offsets in nested
evidence. Compare the two archive positions once per experiment.
"""
from ratio import *
from archival import jwdata
from sample import run as fit
from scipy.stats import qmc
from region_bridge import one,validate
key='182488';sets=['working','tight','loose']
def folder(case):return 'jw_ex_'+case
def sample(i,live):
    outer,j=divmod(i,4);rep,b=divmod(outer,len(sets));label=sets[b]
    fit(key,j,7300213+i,live,['rwalk','rslice','rwalk'][rep],[1.,.92,1.09][rep],
        'base',None,folder(label),.07,68,data=jwdata(label))
def compare(i,expo):
    rep,b=divmod(i,len(sets));label=sets[b]
    d=jwdata(label);m=Model(key,data=d)
    assert all(sum(d['cams']==n)==1 for n in ['MIRI','NIRSpec'])
    save={};out=[]
    for j in range(4):
        path,info=list(list_results(key,j,[folder(label)]))[rep]
        assert int(info['task'])==4*i+j
        with np.load(path) as t:
            h=Posterior(m,HOSTS[j],scale=info['scale'],chart=t['chart'])
            w=probability(t['lw']);mask=w>1.e-15
            u=t['u'][mask];X=t['x'][mask];w=w[mask];w/=w.sum()
            values,x=h.batch(u,True)
            np.testing.assert_allclose(x,X,rtol=1.e-9,atol=1.e-7)
            kept=t['logwt']-logsumexp(t['logwt'])>-70.
            np.testing.assert_allclose(values,t['logl'][kept][mask],atol=3.e-6,rtol=1.e-10)
            save[j]=h,u,w,values,info['logz']
    for j,k,p in EDGES[:4]:
        a,z,w,v,x=save[j];g,y,q,dv,t=save[k]
        seed=907367+j*100+k*10+i
        gen=np.random.default_rng(seed)
        grid=qmc.Sobol(7,scramble=True,seed=seed).random_base2(expo)
        ix=gen.choice(len(w),len(grid),p=w)
        change=g.batch(insert(z[ix],grid,p,m.nw))-v[ix]
        reverse=dv-a.batch(drop(y,p,m.nw))
        est=one(1.,change,ix,reverse,q,np.ones(len(ix),bool),np.ones(len(dv),bool))
        out.append(dict(case=label,rep=rep,small=j,large=k,seed=seed,n=len(grid),direct=t-x,**est))
    write('webb_ratio_%02d'%i,out)
    print(label,rep,[(q['small'],q['large'],q.get('lnBF')) for q in out],flush=True)
if __name__=='__main__':
    validate()
    if sys.argv[1]=='compare':compare(int(sys.argv[2]),int(sys.argv[3]))
    else:sample(int(sys.argv[2]),int(sys.argv[3]))

