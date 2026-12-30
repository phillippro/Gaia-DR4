"""Choose dates only from training realizations 0 and 2. Approximate utility
is Gaussian Bhattacharyya distance in *contrasts*, including predictive
covariances. Hold the dates fixed in independent mixture evaluations.
"""
from plan_samples import *
import itertools
PAIRS=[('none','B'),('alias','peak')]
TRAIN=[0,2]
TEST=[1,3]
DAYS=read('design_dates');N=len(DAYS)
DATES=[x['date'] for x in DAYS]
def datum(z,h):
    def col(name):return z[name+'_'+h].astype(float)
    R=col('rv');S=col('sky').reshape(len(R),-1)
    V=np.zeros((len(R),N,N));i,j=np.tril_indices(N)
    V[:,i,j]=col('tril')
    return np.c_[R,S],V@V.transpose(0,2,1)
def mix_moments(tag,reps,h):
    p=[];moments=[];K=[]
    for rep in reps:
        with np.load(filename(tag,rep)) as z:
            p.append(float(z['z_'+h]));M,C=datum(z,h)
        a=M.mean(axis=0)
        H=np.cov(M.T,bias=True);H[:N,:N]+=C.mean(axis=0)
        moments.append(a);K.append(H+np.outer(a,a))
    w=np.exp(p-logsumexp(p))
    A=w@np.stack(moments);B=np.einsum('i,ijk->jk',w,K)-np.outer(A,A)
    assert np.linalg.eigvalsh(B).min()>-1.e-6
    return A,B
def posterior(reps=TRAIN):
    return {k:{h:mix_moments(k,reps,h) for h in CLASSES} for k in TAGS}
def relation(R,I):
    """Map the velocity and sky arrays to orthonormal contrasts."""
    R=np.array(R,int);I=np.array(I,int)
    A=np.eye(3*N);rows=[]
    if R.size:rows.append(helmert(len(R))@A[R])
    if I.size:
        pos=N+2*I
        for i in (0,1):rows.append(helmert(len(I))@A[pos+i])
    return np.vstack(rows)
def info(mu,S):
    (x,y),(V,W)=mu,S
    def logdet(K):
        a,b=np.linalg.slogdet(K);assert np.all(a>0.)
        return b
    d=x-y;U=.5*(V+W)
    r=np.linalg.solve(U,d[...,None])[...,0]
    J=(d*r).sum(axis=-1)/8.+.5*logdet(U)-.25*(logdet(V)+logdet(W))
    assert np.all(J>-1.e-8)
    return J
def metric(pack,T,sigma,s):
    A=T.transpose(0,2,1)
    aug=np.diag(np.r_[np.full(N,sigma**2),np.full(2*N,s**2)])
    compare=[]
    for key in TAGS:
        d={h:(T@x,(T@(K+aug))@A) for h,(x,K) in pack[key].items()}
        def distance(a,b):return info([d[a][0],d[b][0]],[d[a][1],d[b][1]])
        compare.append([distance(a,b) for a,b in PAIRS])
    x=np.asarray(compare)
    assert x.shape==(3,2,len(T))
    M=x.min(axis=0)
    return dict(null=M[0],alias=M[1],combined=M.min(axis=0))
def design(R,I):
    return np.stack([relation(r,i) for r,i in zip(R,I)])
def enumerate_rv(pack,sigma,n):
    days=list(itertools.combinations(range(N),n))
    T=design(days,[()]*len(days))
    return days,metric(pack,T,sigma,1.)
def pick(task):
    sigma=[50.,100.,150.][task];pack=posterior()
    choices=[];meta=[]
    def add(tag,r,i=(),s=0.,case='combined',value=None,drop=None):
        if value is None:value=metric(pack,design([r],[i]),sigma,s)[case][0]
        choices.append(dict(sigma=sigma,sky=s,n=len(r),m=len(i),plan=tag,criterion=case,J=value,
            loss=drop,rv=' '.join(map(str,r)),images=' '.join(map(str,i)),
            dates=' '.join(DATES[j] for j in r),image_dates=' '.join(DATES[j] for j in i)))
    selected={};prev={}
    for n in [2,3,4,5,6]:
        days,values=enumerate_rv(pack,sigma,n)
        early=np.array([DATES[r[-1]]<'2027-06' for r in days])
        w=values['combined']
        minimum=np.zeros(len(w)) if n==2 else np.array([min(prev[k] for k in itertools.combinations(r,n-1)) for r in days])
        if n>=3:assert np.all(minimum<=w+1.e-6)
        prev=dict(zip(days,w))
        for case,J in values.items():
            meta.append(dict(sigma=sigma,n=n,criterion=case,count=len(days),best=max(J),
                         p10=np.quantile(J,.1),median=np.median(J),p90=np.quantile(J,.9),best_early=max(J[early])))
        if n==5:continue
        for case in ['combined','null','alias']:
            j=np.argmax(values[case]);add('optimal',days[j],case=case,value=values[case][j],drop=minimum[j])
        j=np.argmax(w*early)
        add('first_season',days[j],drop=minimum[j])
        add('uniform',tuple(np.rint(np.linspace(0,N-1,n)).astype(int)))
        add('typical',days[np.abs(w-np.median(w)).argmin()])
        if n>=3:
            best=np.lexsort((w,minimum))[-1]
            add('resilient',days[best],value=w[best],drop=minimum[best])
            selected[n]=days[best]
            if n in (4,6):
                for missing in range(n):
                    R=days[best][:missing]+days[best][missing+1:]
                    add('lost%dof%d'%(missing+1,n),R)
    for s in [.03,.1,.3]:
        pairs=list(itertools.combinations(range(N),2))
        for n in [0,4,6]:
            r=selected.get(n,())
            stats=metric(pack,design([r]*len(pairs),pairs),sigma,s)
            for case in ['null','combined']:
                v=stats[case];i=pairs[np.argmax(v)]
                add('sky_add' if n else 'sky_only',r,i,s,case,max(v))
            if n:
                filt=np.array([set(i).issubset(r) for i in pairs])
                v=stats['combined'];j=np.argmax(v*filt)
                add('same_night',r,pairs[j],s,'combined',v[j])
    save('design_selected_%d.csv'%task,choices)
    save('design_levels_%d.csv'%task,meta)
    print(task,len(choices),len(meta),choices[-2])
if __name__=='__main__':pick(int(sys.argv[1]))
