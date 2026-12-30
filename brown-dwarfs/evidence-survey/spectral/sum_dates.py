"""Select the six- or seven-night absolute-position check by a prespecified
criterion. Use only integrations 0,1,2 for the selection. The positions are
simultaneous and independently measured. Form the sum before the test.
"""
from absolute_sum import *
import itertools
from scipy.stats import f as fisher,ncf
def choose_rows():
    seq=range(2,15)
    return [v for n in (5,6,7) for v in itertools.combinations(seq,n)]
def trans(v):
    # Matrix on the full 15 dates, preserving [east,north] order.
    idx,Q=design(list(v),0.,'quadratic')
    return Q@np.eye(30).reshape(15,2,30)[list(v)].reshape(-1,30)
def pack(v):return ' '.join(str(j)for j in v)
def unpack(s):return tuple(map(int,s.split()))
def omit(v,k):return tuple(i for i in v if k!=i)
def source(case,rep):
    W,A,B,p,mc,d,e,mu=repeat(case,rep)
    assert d<2.e-5
    clean=B[:,0];null=W[:,0]*(1-mu[:,None,None])
    # Exact stellar copy for B-minus-A before the addition.
    copy=A[:,0]-(clean-null)
    assert np.max(abs(null-copy-(clean-A[:,0])))<1.e-6
    return [(x-x[:,:1]).reshape(len(x),-1) for x in [clean,null]],p,mc
def scores(X,v,s=30.):
    R=trans(v)
    norm=rms(X@R.T)
    xp,yp,_=probabilities(len(R))
    return np.interp(norm/(np.sqrt(2.)*s),xp,yp)
def train_search(rep):
    assert rep in (0,1,2)
    (X,Z),planet,mc=source('target',rep)
    z=[]
    for v in choose_rows():
        a=scores(X,v)
        z.append(dict(rep=rep,n=len(v),visits=pack(v),mean=a.mean(),A=a[planet].mean(),noA=a[~planet].mean()))
    assert len(z)==4719
    out('choice_train_'+str(rep),z)
    print(rep,len(z),flush=True)
def pick():
    samples=[{unpack(x['visits']):float(x['mean']) for x in table(K/f'choice_train_{i}.csv')} for i in range(3)]
    calendar=choose_rows()
    assert all(set(x)==set(calendar) for x in samples)
    nominal={v:np.mean([x[v] for x in samples]) for v in calendar}
    rows=[];chosen=[]
    for n in (6,7):
        z=[]
        for v in calendar:
            if len(v)!=n:continue
            q=[(nominal[omit(v,k)],k) for k in v]
            z.append(dict(n=n,visits=pack(v),full=nominal[v],low=min(q)[0],lost=min(q)[1],
                high=max(q)[0],mean=np.mean([j for j,k in q])))
        for field,other in [('low','full'),('full','low')]:
            for j,r in enumerate(sorted(z,key=lambda a:(-a[field],-a[other],a['visits'])),1):
                r[field+'_rank']=j
        rows.extend(z)
        previous=next(v['visits'] for v in table(H/'risk'/'programs.csv') if v['program']=='worst'+str(n))
        for label,key in [('protected','low_rank'),('complete','full_rank')]:
            r=next(x for x in z if x[key]==1)
            chosen.append(dict(program=label+str(n),**r))
        r=next(x for x in z if x['visits']==previous)
        chosen.append(dict(program='spectral'+str(n),**r))
    out('choice_ranks',rows);out('choice_fixed',chosen)
    for r in chosen:print(r,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='train':train_search(int(os.environ['SLURM_ARRAY_TASK_ID']))
    if sys.argv[1]=='pick':pick()
