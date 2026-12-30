"""Compress per-segment relative RVs and full template covariance.
The constant velocity is unconstrained in each independent B-spline fit.
Work only in the estimable subspace. The RV orbit code projects out the
remaining single common zero point in both Python and C++.
"""
import numpy as np,csv,sys
from pathlib import Path
from scipy.linalg import helmert,block_diag,solve_triangular
F=Path(__file__).resolve().parent/'basis'
TAGS={'Spline':'joint','SpFine':'fine','SpWide':'wide','Sp97':'tight','Sp80':'dry','SpPlain':'plain',
      'SpNo1':'leave1','SpNo2':'leave2','SpNo3':'leave3','SpL':'joint','SpS':'joint','SpCorr':'joint','SpGray':'joint',
      'SpFree':'joint','SpOffset':'joint'}
def read(f):
    with open(f) as fp:return list(csv.DictReader(fp))
def save(f,a):
    with open(f,'w',newline='') as fp:
        z=csv.DictWriter(fp,list(dict.fromkeys(k for r in a for k in r)));z.writeheader();z.writerows(a)
def col(rows,key):return np.array([float(r[key]) for r in rows])
def groups(a):
    i=np.unique(a,return_inverse=True)[1].ravel()
    return np.eye(i.max()+1)[i]
def combine(tag,held=False,omit=()):
    label=TAGS[tag] if not held else tag
    info=read(F.parent/'epochs.csv')
    dates=range(len(info))
    batches=[];rows=[];pieces=[];nseg=0
    for f in sorted(F.glob('rv_prod_*.csv' if not held else 'test_*_rvs.csv')):
        a=[r for r in read(f) if r['label']==label]
        if not a:continue
        h=int(a[0]['h'])
        if (tag=='SpL' and h>=9) or (tag=='SpS' and h<9):continue
        assert len(set(r['ix'] for r in a))==len(a)
        A=np.column_stack([col(a,'c%02d'%int(r['ix'])) for r in a])*1.e6
        assert max(abs(A.sum(0)))<1.e-5 and np.max(abs(A-A.T))<1.e-6
        if omit:
            use=np.array([(h,int(r['ix'])) not in omit for r in a])
            A=A[np.ix_(use,use)]
            a=[r for r,ok in zip(a,use) if ok]
        batches.append(A)
        if not omit:assert abs(sum(col(a,'shift')))<1.e-5
        pieces.append(helmert(len(a)));rows+=a;nseg+=1
    V=block_diag(*batches);U=block_diag(*pieces)
    ix=col(rows,'ix').astype(int);h=col(rows,'h').astype(int);u=np.unique(ix)
    obs=[info[i] for i in u]
    assert all(int(c['index'])==j for j,c in zip(u,obs)) and min(np.bincount(ix)[u])>=3
    C=col(rows,'cal_se')*1000.
    m=col(rows,'shift')*1000.
    if tag=='SpCorr':
        V+=np.diag((.34*C)**2)
        T=(.55*C)[:,None]*groups(3*ix+h%3)
        V+=T@T.T
    else:
        V+=np.diag((.55*C)**2)
    for scale,keys in [(60.,3*ix+h%3),(45.,7*ix+h//3)]:
        T=groups(keys)*scale*(2 if tag=='SpCorr' else 1.)
        V+=T@T.T
    era=col(obs,'season').astype(int);H=groups(ix)
    if tag=='SpGray':
        z=col(obs,'BERV');z=(z-z.mean())/z.std()
        T=groups(h)*(H@z)[:,None]*200.
        U2=groups((H@era).astype(int)*100+h)*160.
        V+=T@T.T+U2@U2.T
    if tag=='SpFree':
        T=groups((H@era).astype(int))*500.
        V+=T@T.T
    if tag=='SpOffset':
        T=groups(h)
        m=m+T@(np.random.default_rng(874106).normal(size=T.shape[1])*50000.)
    Q=helmert(len(obs))
    # Exact quotient-space likelihood of relative shifts. The final term
    # along the discarded all-ones vector fixes only the numeric scale.
    L=np.linalg.cholesky(U@V@U.T);A=U@H@Q.T
    q=solve_triangular(L,np.column_stack([A,U@m]),lower=True)
    D=q[:,:-1];v=q[:,-1]
    W,T=np.linalg.qr(D);b=np.linalg.solve(T,W.T@v)
    z=np.linalg.inv(T);G=z@z.T
    y=Q.T@b;cov=Q.T@G@Q+np.mean(np.diag(G))/len(obs)
    resid=np.linalg.norm(v-D@b)**2
    assert np.linalg.eigvalsh(cov)[0]>0
    t=col(obs,'bjd')
    def gaussian(y,c):
        z=np.linalg.cholesky(c)
        d=solve_triangular(z,y,lower=True)
        return -.5*(d@d)-np.log(z.diagonal()).sum()
    # Refit an arbitrary correlated process on both sides of the compression.
    base0=gaussian(U@m,U@V@U.T)
    base1=gaussian(b,G)
    err=[]
    for scale,p in [(50.,173.),(180.,53.),(0.,354.)]:
        K=scale**2*np.exp(-abs(t[:,None]-t)/47.)
        w=250.*np.sin((t-t[0])*2*np.pi/p)
        a0=gaussian(U@(m-H@w),U@(V+H@K@H.T)@U.T)-base0
        a1=gaussian(Q@(y-w),Q@(cov+K)@Q.T)-base1
        err.append(abs(a0-a1))
    assert max(err)<1.e-7
    g=dict(tag='seg'+tag,model=label,n=len(obs),segments=nseg,measurements=len(ix),contrasts=len(v),
           ndof=len(v)-len(b),chi=resid,scatter=np.sqrt(resid/(len(v)-len(b))),
           med_sigma=np.median(np.sqrt(cov.diagonal())),rms=np.std(y),maxerr=max(err))
    out=[]
    for i,r in enumerate(obs):
        z=dict(tag='seg'+tag,ix=u[i],date=r['date'],bjd=t[i],velocity=y[i],n=int(sum(ix==u[i])),sd=np.sqrt(cov[i,i]))
        z.update({'c%02d'%j:a for j,a in enumerate(cov[i])})
        out.append(z)
    return g,out
def supplied(tag):
    h=read(F.parent/'epochs.csv')
    table='test_nights.csv' if tag.startswith('segSpTest') or tag.startswith('segSpBlind') else 'spline_nights.csv'
    a=[r for r in read(F/table) if r['tag']==tag]
    if not a:raise ValueError(tag)
    g=[h[int(r['ix'])] for r in a]
    V=np.column_stack([col(a,'c%02d'%i) for i in range(len(a))])
    t=col(a,'bjd')
    assert np.all(np.diff(t)>0.) and min(np.linalg.eigvalsh(V))>0. and np.allclose(t,col(g,'bjd'),rtol=0.,atol=1.e-8)
    return g,t,col(a,'velocity'),V
if __name__=='__main__':
    tab=[];rows=[]
    for tag in TAGS:
        q,r=combine(tag);print(q['tag'],q['n'],q['segments'],q['measurements'],round(q['med_sigma'],2),round(q['scatter'],3),flush=True)
        tab.append(q);rows+=r
    save(F/'spline_nights.csv',rows);save(F/'spline_gls.csv',tab)
    p=supplied('segSpline');k=supplied('segSpOffset')
    assert np.max(abs(p[2]-k[2]))<1e-7 and np.max(abs(p[3]-k[3]))<1e-7
    for key in ['status','inject']:
        save(F/('spline_'+key+'.csv'),[i for f in sorted(F.glob(key+'_prod_*.csv')) for i in read(f)])
