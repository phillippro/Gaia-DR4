"""Check phase persistence of an optical period against time, filter and TESS.

Refit the baseline in every training and validation period. Nearest
frequency tests condition on the full-data period, while the blind
variant reselects the period over the entire scan on training years.
"""
from ground_search import *
from scipy.optimize import minimize_scalar
from itertools import product
CANDIDATES={
 'w30A':dict(ztf30A=.34653693616030057),
 'w33A':dict(rot=1.0302603352086,short33=.26681877991595415),
 'w33B':dict(ztf33B=.545861608711826),
 'w23A':dict(rv1=1.2607845077307545*(1.-1.550519768e-8),rv2=1.7798614280380036*(1.-1.550519768e-8),one23=1.0257409),
 'w23B':dict(r23=.2027654),
 'w30C':dict(r30=.2028480)}
def window(t,key):
    g=[a for a in rd(U/(key+'_bins.csv'))if a['case']=='full']
    bounds=[(int(r['sector']),float(r['first']),float(r['last']))for r in g]
    m=np.full(len(t),-1)
    distance=np.full(len(t),np.inf)
    for s,l,h in bounds:
        d=np.maximum(l-t,t-h)
        m[(d<=0.)]=s
        distance=np.minimum(distance,d)
    return m,distance,bounds
def make(a,keep,small):
    t=a.t[keep];dt=a.dt[keep];y=a.raw[keep];e=a.raw_err[keep]
    X=a.obs[keep]
    if small:
        X=np.column_stack([1.*(a.oid[keep]==k)for k in np.unique(a.oid[keep])])
    Q,R,_=qr(X/np.maximum(np.linalg.norm(X,axis=0),1.e-8),mode='economic',pivoting=True)
    Q=Q[:,abs(R.diagonal())>1.e-6]
    if len(t)<max(12,Q.shape[1]+9):return None
    _,raw,s=robust(Q,y,e)
    if s<.0001:return None
    floor=np.sqrt(max(.005**2,s*s-np.median(e)**2))
    w=1./np.clip(np.hypot(e,floor),.65*s,3.6*s)**2
    z=np.clip(raw,-5.*s,5.*s)
    return SimpleNamespace(key=a.key,site=a.site,s=a.s,t=t,dt=dt,X=Q,w=w,y=z)
def direct(g,f):
    matrices=[];weights=[];res=[];visits=[]
    for a in g:
        z=TWO*(a.t-2500.)*f
        w=np.sqrt(a.w)
        Q=np.linalg.qr(a.X*w[:,None],mode='reduced')[0]
        proj=lambda v:v-Q@(Q.T@v)
        Z=w[:,None]*np.c_[np.cos(z),np.sin(z)]*np.sinc(a.dt[:,None]*f)
        matrices.append(proj(Z));weights.append(w);res.append(proj(w*a.y));visits.append(a.t)
    y=np.concatenate(res);W=np.concatenate(weights);X=np.concatenate(matrices)
    H=X.T@X;B=X.T@y;V=np.linalg.inv(H)
    b=V@B
    # One sign per observing night when measuring phase consistency.
    t=np.concatenate(visits);days,idx=np.unique(np.floor(t+.25),return_inverse=True)
    F=X@(V.T)
    s=(y-X@b)[:,None]*F
    v=np.column_stack([np.bincount(idx,weights=q)for q in s.T])
    cov=v.T@v
    u=b/max(np.linalg.norm(b),1.e-12);orth=np.array([-u[1],u[0]])
    phase=np.arctan2(b[1],b[0])/TWO
    d=dict(freq=f,n=len(t),first=min(t),last=max(t),nights=len(days),power=b@B,amp=np.linalg.norm(b),
           cos=b[0],sin=b[1],phase=phase,err=max(u@V@u,u@cov@u)**.5,
           phase_err=max(orth@V@orth,orth@cov@orth)**.5/(TWO*np.linalg.norm(b)),cos_err=np.sqrt(cov[0,0]),
           sin_err=np.sqrt(cov[1,1]),cov=cov[0,1],sensitivity=np.linalg.eigvalsh(H)[0]*2./sum(W*W),
           rank=np.linalg.cond(H))
    return SimpleNamespace(meta=d,H=H,B=B,b=b,formal=V,cov=cov)
def phase(x):return (x+.5)%1.-.5
def score(q,h):
    z=q.b
    delta=h.b-z
    dv=q.cov+h.cov
    sig=delta@np.linalg.solve(dv,delta)
    p=h.meta['phase_err'];r=q.meta['phase_err']
    return dict(gain=z@(2.*h.B-h.H@z),delta=phase(h.meta['phase']-q.meta['phase']),
                 phase_sigma=np.hypot(p,r),diff=sig)
def trials(g,key,mode):
    h=stack(key,g,mode)
    p=Ground(h)
    df=p.f[1]-p.f[0]
    # Preserve each result as a separate conditional test.
    out=[]
    def best(ii):
        j=ii[int(np.argmax(p.pow[ii]))]
        f=p.f[j];fun=lambda u:-p.explicit(f+u)[0]
        y=minimize_scalar(fun,method='bounded',bounds=(-df,df),options=dict(xatol=1.e-11))
        return f+y.x
    global_f=best(np.arange(len(p.f)))
    for label,P in CANDIDATES[key].items():
        f=1./P;ii=np.flatnonzero(abs(p.f-f)<1.5/np.ptp(p.t))
        assert len(ii)>1
        for kind,x in [('fixed',f),('local',best(ii)),('blind',global_f)]:
            q=direct(g,x)
            err=abs(p.explicit(x)[0]-q.meta['power'])
            assert err<1.e-5,(err,x)
            out.append((label,P,kind,x,q,err))
    return out
def emit(tag,star,mode):
    g=sample(star,mode);t=np.concatenate([a.t for a in g]);years=np.floor((t-1240.)/365.25)
    where,dist,bounds=window(t,star[:3])
    if len(years)>0:years=np.where(years<0,0,years).astype(int)
    splits=[('year',str(i),years==i)for i in np.unique(years)]
    splits+= [('allTESS','exact',where>0),('TESS40','near',dist<=40.),('TESS90','near',dist<=90.)]
    for s,l,h in bounds:
        splits.append(('sector',str(s),(t>=l-40.)&(t<=h+40.)))
    splits.extend([('half',str(i),(t<np.median(t))==(i==0))for i in range(2)])
    baseline=[];out=[];cross=[];details=[]
    for key,per in CANDIDATES[star].items():
        for block in [g]+[[x]for x in g]:
            a=direct(block,1./per)
            lab=dict(star=star,mode=mode,label=key,band='all'if block is g else block[0].s)
            baseline.append(dict(**lab,**a.meta))
    for scheme,part,k in splits:
        if min(sum(k),sum(~k))<12:continue
        size=0;tr=[];te=[];i0=0
        for a in g:
            i1=i0+len(a.t);test=k[i0:i1];i0=i1
            if sum(test)>=12:
                h=make(a,test,scheme in ('sector','allTESS','TESS40','TESS90')or sum(test)<65)
                if h is not None:te.append(h)
            if sum(~test)>50:
                v=make(a,~test,False)
                if v is not None:tr.append(v)
        if not tr or not te:continue
        d=dict(star=star,mode=mode,scheme=scheme,part=part,n0=sum(k),n1=sum(~k))
        for label,period,kind,f,train,err in trials(tr,star,mode):
            test=direct(te,f)
            row=dict(**d,label=label,trial=kind,period=period,tested=1./f,err_score=err,
                     delta_cycles=(f-1./period)*np.ptp(t),**score(train,test))
            row.update({'train_'+a:b for a,b in train.meta.items()})
            row.update({'test_'+a:b for a,b in test.meta.items()})
            out.append(row)
            if kind!='fixed':continue
            for z in te:
                x=direct([z],f)
                cross.append(dict(**d,label=label,period=period,band=z.s,**score(train,x),**x.meta))
    box=U/tag;box.mkdir(exist_ok=True)
    for name,r in [('seasons',out),('colours',cross),('fixed',baseline)]:
        save(box/f'{name}_{star}_{mode}.csv',r)
    print(star,mode,len(out),len(cross),len(baseline),max(q['err_score'] for q in out))
if __name__=='__main__':
    tag,modes=sys.argv[1:3]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    emit(tag,*list(product(CANDIDATES,modes.split(',')))[i])

