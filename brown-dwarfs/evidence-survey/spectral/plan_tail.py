"""Select CD B velocity dates by the low false-positive tail rather than total overlap.
Uses samples from independent posterior realizations 0 and 2 for training only.
For each simulated velocity vector form its quadratic monomials once. Multiply
by the exact Gaussian-score coefficients for all date combinations in batches.
"""
from plan_test import *
def poly(H,m,K):
    # H is (b, n-1, N), with full rank in the measured contrast subspace.
    q=H@m
    V=H@K@H.transpose(0,2,1)
    s,ld=np.linalg.slogdet(V)
    assert (s>0).all()
    D=np.linalg.inv(V)
    W=H.transpose(0,2,1)
    a=W@D@H
    b=(W@D@q[:,:,None])[:,:,0]
    i,j=np.tril_indices(N)
    return np.column_stack([-.5*(ld+b@m),b,-a[:,i,j]*np.where(i==j,.5,1.)])
def basis(x):
    i,j=np.tril_indices(N)
    return np.column_stack([np.ones(len(x)),x,x[:,i]*x[:,j]])
def rank(task,n=12288):
    t,d=divmod(task,3)
    f=[50.,100.,150.][d]
    tag=TAGS[t];rng=np.random.default_rng(6200+t)
    pack=[]
    for h in CLASSES:
        mu,V=mix_moments(tag,TRAIN,h)
        a,_=simulate(tag,TRAIN,h,rng,n)
        Y=a[:,:N]+f*rng.normal(size=(n,N))
        pack.append((mu[:N],V[:N,:N]+np.eye(N)*f*f,Y,basis(Y)))
    result=[]
    for width in [2,3,4,5,6]:
        days=list(itertools.combinations(range(N),width))
        H=design(days,[()]*len(days))[:,:,:N]
        logpoly=[poly(H,x,V) for x,V,_,_ in pack]
        scores=[]
        for a,b in [(0,1),(2,3)]:
            diff=(logpoly[b]-logpoly[a])
            check=int(rng.integers(len(days)));g=H[check]
            m,v,Y,Z=pack[b]
            score_direct=score(*[(g@x,g@K@g.T) for x,K,_,_ in (pack[a],pack[b])])
            assert max(abs(score_direct(Y@g.T)-Z@diff[check]))<1.e-6
            L=[]
            for j in range(0,len(days),128):
                C=diff[j:j+128]
                U=C@pack[a][3].T
                W=C@pack[b][3].T
                k=U.shape[1]-int(.01*U.shape[1])-1
                threshold=np.partition(U,k,axis=1)[:,k,None]
                L.extend(np.mean(W>threshold,axis=1))
            scores.append(L)
        result.append(np.stack(scores))
        print(tag,f,width,len(days),np.max(result[-1],axis=1),flush=True)
    np.savez_compressed(STORE/('rank_%d.npz'%task),**{str(i+2):x for i,x in enumerate(result)})
def choose(d):
    f=[50.,100.,150.][d]
    runs=[]
    for t in range(3):
        with np.load(STORE/('rank_%d.npz'%(3*t+d))) as z:runs.append({int(k):v for k,v in z.items()})
    rows=[];picks=[];baseline=[]
    def savepick(k,r,i=(),s=0.,note=''):
        picks.append(dict(sigma=f,sky=s,n=len(r),m=len(i),plan=k,criterion=note,
            rv=' '.join(map(str,r)),images=' '.join(map(str,i)),dates=' '.join(DATES[j] for j in r),image_dates=' '.join(DATES[j] for j in i)))
    prev={}
    H=posterior()
    reference=read('design_selected_%d'%d)
    for n in range(2,7):
        days=list(itertools.combinations(range(N),n))
        x=np.stack([e[n] for e in runs])
        M=x.min(axis=0);w=M.min(axis=0)
        prior=np.zeros(len(w)) if n==2 else np.array([min(prev[k] for k in itertools.combinations(r,n-1)) for r in days])
        prev=dict(zip(days,w))
        J=metric(H,design(days,[()]*len(days)),f,0.)['combined']
        # Maintain a fixed loss criterion. Secondary sort by a smooth overlap measure
        # provides deterministic tie-breaking on the Monte Carlo grid.
        def atmax(y):return np.lexsort((J,y))[-1]
        optimum=atmax(w);best=atmax(prior)
        for i,arr in enumerate([w,M[0],M[1],prior]):
            rows.append(dict(formal=f,n=n,criterion=['joint','null','alias','drop'][i],count=len(w),min=min(arr),
                      median=np.median(arr),p90=np.quantile(arr,.90),max=max(arr),
                      at_best=arr[optimum],at_loss=arr[best],at_overlap=arr[J.argmax()]))
        if n not in (4,6):continue
        fixed=days[optimum];robust=days[best]
        savepick('tail',fixed,note='min power')
        savepick('tail_loss',robust,note='min power with loss')
        for p in reference:
            if int(p['n'])==n and int(p['m'])==0 and p['criterion']=='combined' and p['plan'] in ('optimal','resilient','uniform'):
                savepick('moment_'+p['plan'],tuple(map(int,p['rv'].split())),note='reference')
        for k,r in [('tail',fixed),('tail_loss',robust)]:
            for j in range(n):savepick(k+'_lost%dof%d'%(j+1,n),r[:j]+r[j+1:],note='loss')
            if n<6:continue
            for s in [.03,.1,.3]:
                pairs=list(itertools.combinations(range(N),2))
                Q=metric(H,design([r]*len(pairs),pairs),f,s)
                for goal in ['combined','null']:
                    v=Q[goal]
                    savepick(k+'_sky',r,pairs[np.argmax(v)],s,goal)
            for s in [.03,.1]:
                pairs=list(itertools.combinations(r,2));v=metric(H,design([r]*len(pairs),pairs),f,s)['combined']
                savepick(k+'_same',r,pairs[np.argmax(v)],s,'combined')
    save('design_lowtail_%d.csv'%d,rows)
    save('design_selected_%d.csv'%(d+3),picks)
    print(len(picks),len(rows))
if __name__=='__main__':
    if sys.argv[1]=='rank':rank(int(sys.argv[2]))
    else:choose(int(sys.argv[2]))

