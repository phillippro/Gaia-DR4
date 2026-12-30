"""Held TESS clocks on the ZTF catalogue of the J1316 field.

No fit of the period, event centre or duration on the optical data.
Fit brightness (in magnitudes) accounting for the removed baselines.
Rank one sign of the fitted magnitude loss against all phase shifts,
then compare against shifts with similar statistical weight. Keep the
relative phases of both clocks in a second test. Repeated observations
in one transit are deleted together. The catalogue is detection-limited.
"""
from ground_search import sample
from reopen_second import selected
from dip_external import *
from scipy.linalg import block_diag,qr
from types import SimpleNamespace
import os,sys
MODES=['base','moon','field','central','slope','quality','zero','matched']
def data(g):
    y=np.concatenate([-u.raw for u in g])
    t=np.concatenate([u.t for u in g])
    dt=np.concatenate([u.dt for u in g])
    w=np.concatenate([u.w for u in g])
    X=block_diag(*(v.X for v in g))
    bands=np.concatenate([np.repeat(u.s,len(u.t))for u in g])
    assert X.shape[0]==len(w) and len(g)>=1
    return SimpleNamespace(y=y,t=t,dt=dt,w=w,X=X,bands=bands)
def model(v,keep=None):
    if keep is None:keep=np.ones(len(v.t),bool)
    w=v.w[keep]**.5
    X=v.X[keep]*w[:,None]
    Q,R,_=qr(X,mode='economic',pivoting=True)
    Q=Q[:,abs(R.diagonal())>1.e-7]
    Y=v.y[keep]*w
    # No clipping or rejection at predicted conjunctions.
    residual=Y-Q@(Q.T@Y)
    return SimpleNamespace(Q=Q,w=w,z=residual,t=v.t[keep],dt=v.dt[keep],
                        scale=(residual@residual/(len(w)-Q.shape[1]))**.5)
def events(v,p,e,d):
    n=np.rint((v.t-e)/p).astype(int)
    r=v.t-(e+n*p)
    return n,r,response(r,v.dt,d,0.)
def project(q,h):
    a=h*q.w
    u=a-q.Q@(q.Q.T@a)
    val=u@u
    if val<1.e-9:return
    beta=u@q.z/val
    se=val**(-.5)
    return beta,se,u
def uncertainty(q,h,b,se,u):
    err=q.z-u*b
    leverage=np.sum(q.Q*q.Q,axis=1)+(u*se)**2
    assert np.max(leverage)<1.000001
    ct=u*err*se**2/np.maximum(1.-leverage,.01)
    out={}
    for days in (1,7):
        a=[]
        for ph in (0.,.25,.5,.75):
            # Offset the time bins to avoid one favorable split.
            ids=np.unique(np.floor((q.t+.0)/days+ph),return_inverse=True)[1].ravel()
            a.append(np.linalg.norm(np.bincount(ids,ct)))
        out['hc'+str(days)]=max(a)
    out['hc']=np.linalg.norm(ct)
    out['worst']=max(*out.values(),se,se*q.scale)
    return out
def rank(q,p,e,d,observed,n):
    total=[]
    gap=d+.12
    phase=np.linspace(gap,p-gap,n)
    for dates in np.array_split(phase,max(1,len(phase)//150)):
        u=(q.t[:,None]-e-dates[None]+p/2.)%p-p/2.
        h=response(u,q.dt[:,None],d,0.)*q.w[:,None]
        hh=np.sum(h*h,axis=0)
        ss=hh-np.sum((q.Q.T@h)**2,axis=0)
        ok=ss>1.e-8
        z=(q.z@h[:,ok])/np.sqrt(ss[ok])
        total.append(np.c_[z,ss[ok],dates[ok]])
    r=np.concatenate(total)
    b,se,u=observed
    z=b/se
    rule=np.abs(np.log(r[:,1]*se**2))<np.log(1.6)
    res={}
    for label,take in [('any',np.ones(len(r),bool)),('like',rule)]:
        a=r[take,0]
        if not len(a):continue
        res[label+'_n']=len(a)
        res[label+'_tail']=(1.+sum(a>=z))/(1.+len(a))
        res[label+'_two']=(1.+sum(abs(a)>=abs(z)))/(1.+len(a))
        res[label+'_q95']=np.quantile(a,.95)
        res[label+'_sd']=np.std(a)
    return res
def compare(lab,v,q,tag,spec,template,num):
    p,e,d=spec
    if template=='short':d=1.5/24.
    elif template=='inner':d=2./24.
    n,r,h=events(v,p,e,d)
    use=h>0.
    cycles=np.unique(n[use])
    fit=project(q,h)
    if fit is None:return None,[]
    b,se,u=fit
    common=dict(**lab,clock=tag,shape=template,p=p,e=e,width=d*24.)
    err=uncertainty(q,h,b,se,u)
    H=np.c_[v.X,h]*q.w[:,None]
    l=np.linalg.lstsq(H,v.y*q.w,rcond=1.e-10)[0]
    full=abs(l[-1]-b)
    # Verify linear response through the identical nuisance projection.
    inc=.05
    w=q.w*(v.y+inc*h)
    vec=w-q.Q@(q.Q.T@w)
    check=abs(u@vec*se*se-b-inc)
    assert max(full,check)<2.e-6
    row=dict(**common,n=len(n),cols=q.Q.shape[1],scale=q.scale,inside=sum(use),events=len(cycles),
        mag=b,sigma=se,z=b/se,**err,zw=b/err['worst'],power=b*b/(se*se),transfer=check,check=full,
        gain05=(2.*b*inc-inc**2)/se**2)
    row.update(rank(q,p,e,d,fit,num))
    detail=[]
    for k in cycles:
        a=use&(n==k)
        vec=(n!=k)
        rest=None
        if np.any(use&vec):
            # Refit while removing all exposures in this conjunction
            # and then all measurements within one day of its centre.
            take=abs(v.t-e-k*p)>1.
            rest=project(model(v,take),h[take])
        g=project(q,h*a)
        if g is None:continue
        ev=dict(**common,cycle=k,t=e+k*p,inside=sum(a),bands=' '.join(sorted(set(v.bands[a]))),
            first=24.*min(r[a]),last=24.*max(r[a]),magnitude=g[0],sigma=g[1],
            weight=g[1]**(-2)*se**2,share=sum(u[a]**2)*se**2,
            without=rest[0]if rest else '',without_err=rest[1]if rest else '',
            without_z=rest[0]/rest[1]if rest else '')
        detail.append(ev)
    row.update(max_share=max(x['share']for x in detail),signs=sum(x['magnitude']>0. for x in detail))
    a=[x['without']for x in detail if x['without']!='']
    if a:row.update(min_drop=min(a),max_drop=max(a))
    return row,detail
def run(tag,i,num):
    site='ABCD'[i//len(MODES)]
    mode=MODES[i%len(MODES)]
    obs=sample('w33'+site,mode)
    assert obs
    a=[];b=[];joint=[]
    clocks={'restored':selected(),'earlier':(P14,E14,W14)}
    for band,g in [('all',obs)]+[(d.s,[d])for d in obs]:
        lab=dict(site=site,mode=mode,band=band)
        v=data(g);q=model(v)
        for name,z in clocks.items():
            for k in ('nominal','short','inner'):
                r,h=compare(lab,v,q,name,z,k,num)
                if r:a.append(r);b.extend(h)
        M=np.column_stack([events(v,*z)[2]for z in clocks.values()])
        y=M*q.w[:,None];H=y-q.Q@(q.Q.T@y)
        G=H.T@H
        if np.linalg.cond(G)<1.e6:
            D=np.linalg.inv(G);d=D@H.T@q.z
            sigma=D.diagonal()**.5
            joint.append(dict(**lab,overlap=sum(M[:,0]*M[:,1]>0),cor=D[0,1]/np.prod(sigma),
                restored=d[0],earlier=d[1],sd_restored=sigma[0],sd_earlier=sigma[1],
                energy=d@G@d))
    root=U/tag;root.mkdir(exist_ok=True)
    def save0(name,rows):
        if rows:save(root/f'{name}_{i}.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
    save0('fits',a);save0('events',b);save0('joint',joint)
    print(i,site,mode,len(obs),len(a),len(b),len(joint))
if __name__=='__main__':run(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)),int(sys.argv[2]))
