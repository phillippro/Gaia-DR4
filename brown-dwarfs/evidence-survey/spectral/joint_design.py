"""Choose a six-night programme and validate its predictive discrimination.

Train, calibrate, validate on different orbit samplers of the SAME training
data. Scores are quadratic summaries of predictive contrasts, not evidence.
The shape-calibrated score uses a fixed law even for out-of-law validation.
"""
import csv,sys
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.linalg import block_diag,helmert,solve_triangular
D=Path(__file__).resolve().parent
H=D/'profiles'
P=D.parent/'outputs'/'joint_plan'
T=15
cases=['response','shift','target','coupled','steady']
worlds=['empirical','flat','coherent']
pairs=[('response','shift'),('response','target'),('response','coupled'),('steady','shift'),('response','steady')]
dates=list(csv.DictReader(open(D/'design_dates.csv')))
assert len(dates)==T
def write(tag,rows):
    seq=list(dict.fromkeys(k for r in rows for k in r))
    with (H/f'design_{tag}.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,seq);w.writeheader();w.writerows(rows)
def load(k,j):
    with np.load(P/f'{k}_{j}.npz',allow_pickle=False) as raw:
        a={i:raw[i] for i in raw.files}
    assert max(abs(a['t']-np.array([float(d['bjd']) for d in dates])))<1.e-5
    assert np.isfinite(a['mean']).all()
    assert len(a['even'])==24576
    L=np.zeros((len(a['even']),T,T));i,h=np.tril_indices(T)
    L[:,i,h]=a.pop('L');a['ell']=L
    a['beta']=np.c_[a['even'],a['odd']]
    return a
def errors(C):
    n=len(C)//3
    return np.trace(C.reshape(3,n,3,n),axis1=1,axis2=3)/n
def reference():
    # Remove the average formal uncertainty of each *contrast* from the
    # across-night variance. Affine transform the centred empirical shapes.
    with np.load(H/'fit_d50_s075.npz') as fit:
        s=(fit['v'].reshape(3,-1)@fit['Q']*1000.)[1:].T
        c=np.cov(s.T)
        intrinsic=c-errors(fit['C']*1e6)[1:,1:]
        S=s@np.linalg.solve(np.linalg.cholesky(c).T,np.linalg.cholesky(intrinsic).T)
        S*=np.sqrt(len(s)/(len(s)-1.))
        assert np.max(abs(S.mean(0)))<1.e-6
        np.testing.assert_allclose(S.T@S/len(S),intrinsic,rtol=1.e-9)
    F=errors(np.load(D/'rehearsal'/'covariance.npy'))
    return S,intrinsic,F/F[0,0]
S,U,F=reference()
def disturbance(a,b):
    # Same latent pattern for every generating model, derived using only
    # the training draws. The response model's apparent V follows the
    # shift model's mean in the absence of clipping. No tuning on tests.
    diff=b['mean'].mean(0)-a['mean'].mean(0);diff-=diff.mean()
    v=(a['beta'].mean(0)-b['beta'].mean(0))
    z=U@v
    m=diff[:,None]*z/(v@z)
    d=np.sqrt(((m@np.linalg.inv(U))*m).sum(1))
    return m/np.maximum(1.,d[:,None]/2.5)
def moments(a,kind,h):
    n=len(a['even'])
    x=np.zeros((n,6,T))
    x[:,0]=a['mean']
    x[:,3]=a['east']
    x[:,4]=a['north']
    x[:,5]=a['star']
    if kind=='coherent':
        x[:,1:3]=h.T
        x[:,0]+=a['beta']@h.T
    cov=np.cov(x.reshape(n,-1).T,bias=True)
    cov[:T,:T]+=np.einsum('ijk,ilk->jl',a['ell'],a['ell'])/n
    if kind=='empirical':
        G=np.zeros((3,3))
        G[0,0]=np.mean(np.sum((a['beta']@U)*a['beta'],1))
        G[0,1:]=G[1:,0]=a['beta'].mean(0)@U;G[1:,1:]=U
        cov[:3*T,:3*T]+=np.kron(G,np.eye(T))
    return x.mean(0).ravel(),cov
def camera(err=50.,sky=100.,star=30.):
    return np.kron(block_diag(F*err**2,np.diag([sky**2,sky**2,star**2])),np.eye(T))
def select(v,sky=(),line=3,star=False):
    def base(ids):return helmert(len(ids))@np.eye(T)[list(ids)]
    A=np.zeros((0,T))
    a=base(v) if v else A;b=base(sky) if sky else A
    assert line in (0,1,3)
    B=block_diag(*([a]*line+[A]*(3-line)+[b,b,a if star else A]))
    assert B.shape[1]==6*T
    assert np.max(abs(B@np.kron(np.eye(6),np.ones((T,1)))))<1.e-8
    return B
def measure(m,H,E):
    a,b=m
    D=H@(b+E)@H.T
    return H@a,.5*(D+D.T)
def distance(x,y):
    u,a=x;v,b=y;d=u-v;c=(a+b)/2.
    return float((d@np.linalg.solve(c,d))/8.+.5*np.linalg.slogdet(c)[1]
        -.25*(np.linalg.slogdet(a)[1]+np.linalg.slogdet(b)[1]))
def objective(m,H,E):
    q={k:measure(m[k,'empirical'],H,E) for k in cases[:3]}
    one=distance(q['response'],q['shift']);two=distance(q['response'],q['target'])
    return float(np.sqrt(max(0.,one*two))),one,two
def pack(ids):return ' '.join(str(j) for j in ids)
def ids(x):return tuple(int(i) for i in x.split())
def training(j):
    a={k:load(k,j) for k in cases}
    h=disturbance(a['response'],a['shift'])
    m={(k,w):moments(a[k],w,h) for k in cases for w in worlds}
    return h,m
def choose(j,small=False):
    h,m=training(j);E=camera()
    records=[];ranking=[]
    visits=list(combinations(range(T),6))
    if small:visits=visits[::100]
    for v in visits:
        total,one,two=objective(m,select(v),E)
        ranking.append(dict(rep=j,v=pack(v),objective=total,shift=one,target=two))
    ranking.sort(key=lambda r:-r['objective'])
    for i,r in enumerate(ranking):r['rank']=i+1
    for label,v in [('choice',ids(ranking[0]['v'])),('focus',ids(max(ranking,key=lambda r:r['target'])['v'])),('spread',(0,3,6,7,10,14)),('all',tuple(range(T)))]:
        block=[]
        for sky in combinations(v,2):
            total,one,two=objective(m,select(v,sky),E)
            block.append(dict(rep=j,program=label,v=pack(v),sky=pack(sky),
                             objective=total,shift=one,target=two))
        block.sort(key=lambda r:-r['target' if label=='focus' else 'objective'])
        for i,r in enumerate(block):r['rank']=i+1
        records+=block
        print(label,v,block[0],flush=True)
    for i,d in enumerate(dates):assert i==int(d['i'])
    if not small:
        write('rank_'+str(j),ranking);write('sky_'+str(j),records)
        write('pattern_'+str(j),[dict(d,rep=j,even=h[i,0],odd=h[i,1],
           shift=m['shift','empirical'][0][i],base=m['response','empirical'][0][i],
           response=m['response','coherent'][0][i],target=m['target','empirical'][0][i]) for i,d in enumerate(dates)])
        write('reference_'+str(j),[dict(row=i,u=U[0,i],v=U[1,i],**{'f'+str(k):F[k,i] for k in range(3)})
                for i in range(2)]+[dict(row=2,**{'f'+str(k):F[k,2] for k in range(3)})])
    return records
def draw(a,kind,h,rng,repeats=2):
    n=len(a['mean'])
    idx=np.tile(np.arange(n),repeats);l=len(idx)
    shape=np.zeros((l,T,2))
    if kind=='empirical':shape=S[rng.integers(len(S),size=(l,T))]
    if kind=='coherent':shape[:]=h
    X=np.zeros((l,6,T));X[:,0]=a['mean'][idx]
    X[:,0]+=np.einsum('ik,ijk->ij',a['beta'][idx],shape)
    # Evaluate in chunks to avoid a large replicated covariance tensor.
    for i in range(0,l,n):
        X[i:i+n,0]+=np.einsum('ijk,ik->ij',a['ell'],rng.normal(size=(n,T)))
    X[:,1:3]=shape.transpose(0,2,1)
    for i,k in enumerate(['east','north','star']):X[:,3+i]=a[k][idx]
    Z=rng.normal(size=X.shape)
    Z[:,:3]=np.linalg.cholesky(F)@Z[:,:3]
    return X.reshape(l,-1),Z.reshape(l,-1)
def score(x,A):
    u,c=A;z=np.linalg.cholesky(c)
    y=solve_triangular(z,(x-u).T,lower=True,check_finite=False)
    return -.5*np.einsum('ij,ij->j',y,y)-np.log(np.diag(z)).sum()
def settings():
    # All errors per single visit. Sky per coordinate. Star RV includes
    # any independent stellar jitter, for this prospective instrument.
    yield 'V',1,False,False,50,100,30
    yield 'sky',0,True,False,50,100,30
    yield 'A',0,False,True,50,100,30
    for e in (30,50,100):
        yield 'VEO',3,False,False,e,100,30
        for p in (30,100,250):
            yield 'VEOsky',3,True,False,e,p,30
        for s in (10,30,100):
            yield 'VEOskyA',3,True,True,e,100,s
    for p in (30,250):
        yield 'sky',0,True,False,50,p,30
    yield 'Vsky',1,True,False,50,100,30
def tests(rows,j,m,light):
    allc={}
    for row in rows:
        if int(row['rank'])!=1 or (light and row['program']!='choice'):continue
        v=ids(row['v']);sky=ids(row['sky'])
        for label,b,c,a,e,p,s in settings():
            if light and (e!=50 or p!=100 or s!=30):continue
            if row['program']!='choice' and (e!=50 or s!=30):continue
            H=select(v,sky if c else (),b,a);E=camera(e,p,s)
            key=(row['program'],label,e if b else 0,p if c else 0,s if a else 0)
            info=dict(train=j,program=row['program'],data=label,sigv=key[2],skyerr=key[3],sigA=key[4],v=pack(v) if b else '',sky=pack(sky) if c else '',nV=len(v) if b else 0,nA=len(v) if a else 0)
            laws={k:measure(m[k,'empirical'],H,E) for k in cases}
            assert key not in allc
            scales=np.repeat([e,e,e,p,p,s],T)
            allc[key]=(info,H,(H*scales),laws)
    return allc

def run(j,test=False,part=None):
    if test:
        rows=choose(j,True)
    else:
        rows=list(csv.DictReader(open(H/f'design_sky_{j}.csv')))
        assert len(rows)==150
    h,m=training(j)
    setups=tests(rows,j,m,test)
    chunks=list(setups)
    if part is not None:chunks=chunks[part::4]
    print(j,len(chunks),flush=True)
    scores={};qc=[]
    for r in [(j+1)%3,(j+2)%3]:
        for i,k in enumerate(cases):
            a=load(k,r)
            for g,w in enumerate(worlds):
                rng=np.random.default_rng(961106+1031*r+131*g+23357*i+51761*j)
                X,Z=draw(a,w,h,rng,1 if test else 2)
                if test:
                    B=select(tuple(range(T)),(2,7),3,True)
                    empirical=X@B.T+Z@(B*np.repeat([50,50,50,100,100,30],T)).T
                    u,c=measure(moments(a,w,h),B,camera())
                    W=np.linalg.inv(np.linalg.cholesky(c))
                    cfit=(empirical-u)@W.T
                    e1=np.max(abs(np.mean(cfit,0)))
                    e2=np.max(abs(np.cov(cfit.T)-np.eye(len(u))))
                    assert e1<.065 and e2<.16,(k,w,e1,e2)
                    print(k,w,'%0.4g'%e1,'%0.4g'%e2,flush=True)
                    qc.append(dict(rep=r,training=j,case=k,world=w,n=len(X),mean=e1,cov=e2))
                for key in chunks:
                    info,B,J,laws=setups[key]
                    y=X@B.T+Z@J.T
                    ll={t:score(y,d) for t,d in laws.items()}
                    # Calibration needs null distributions only, validation includes
                    # out-of-pair models to quantify false attribution.
                    for z,l in pairs:
                        if r==(j+1)%3 and k!=z:continue
                        d=ll[l]-ll[z]
                        assert np.isfinite(d).all()
                        scores[key,z,l,r,k,w]=d.astype('f4')
    cal=(j+1)%3;val=(j+2)%3
    rows=[];alt=[]
    for key in chunks:
        info,B,J,laws=setups[key]
        for z,l in pairs:
            c=dict(info,null=z,signal=l,cal=cal,valid=val,
                   bhat=distance(laws[z],laws[l]),n=len(X))
            for f in (.01,.05):
                thresholds=[np.quantile(scores[key,z,l,cal,z,w],1-f,method='higher') for w in worlds]
                h0=thresholds[0]
                for w,t in zip(worlds,thresholds):
                    s=scores[key,z,l,val,z,w];q=scores[key,z,l,val,l,w]
                    d=dict(c,alpha=f,world=w,threshold=h0,worst=max(thresholds),
                           matched=t,fp=np.mean(s>h0),tp=np.mean(q>h0),
                           fp_guard=np.mean(s>max(thresholds)),tp_guard=np.mean(q>max(thresholds)),
                           fp_match=np.mean(s>t),tp_match=np.mean(q>t),
                           auc=np.mean(np.searchsorted(np.sort(s),q))/len(s),
                           median_null=np.median(s),median_signal=np.median(q))
                    rows.append(d)
                    if z=='response' and l in ['shift','target']:
                        for k in cases:
                            a=scores[key,z,l,val,k,w]
                            alt.append(dict(c,alpha=f,world=w,truth=k,
                                pos=np.mean(a>h0),pos_guard=np.mean(a>max(thresholds))))
    prefix='test_' if test else ''
    suffix=str(j)+('' if part is None else '_'+str(part))
    write(prefix+'power_'+suffix,rows);write(prefix+'alternative_'+suffix,alt)
    if qc:write(prefix+'check_'+suffix,qc)
    print(len(rows),len(alt),flush=True)
if __name__=='__main__':
    mode=sys.argv[1];n=int(sys.argv[2])
    if mode=='check':run(n,True)
    elif mode=='choose':choose(n)
    elif mode=='test':run(n//4,False,n%4)
    else:raise ValueError(mode)
