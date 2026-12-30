"""Independent, signed-flux tests at TESS-selected eclipse times.

For each wavelength and extraction refit baselines, then compare
zero depth with a positive flux deficit using the actual fraction
of the exposure in eclipse. Never use detection in the catalogue
to admit an image. Keep uncertainty from sparse, clustered epochs
and selection effects separate from the formal regression error.
"""
import sys,os
import numpy as np
from scipy.linalg import qr
from scipy.special import logsumexp
from itertools import product
from types import SimpleNamespace
from forced_flux import R,rd,save
from forced_times import info
from dip_external import response
def clocks():
    a=rd(R.parent/'dv_ephemeris.csv')[0]
    out={k:info(k)+(0.,)for k in ('p9','p14')}
    out['p69']=tuple(float(a[k])*(1./24. if i>=2 else 1.)for i,k in enumerate(('TPERIOD','TEPOCH','TDUR','INDUR')))
    return out
def ortho(X):
    p=np.maximum(1.e-10,np.linalg.norm(X,axis=0))
    Q,D,k=qr(X/p,mode='economic',pivoting=True)
    return Q[:,np.abs(D.diagonal())>1.e-6]
def noise(Y,S,X):
    # Estimate any remaining constant component of the variance off
    # event, after accounting for linear nuisance leverage.
    def scale(j):
        w=1./np.hypot(S,j)
        G=ortho(X*w[:,None])
        z=Y*w
        h=np.maximum(1.-np.sum(G*G,axis=1),.1)
        y=(z-G@(G.T@z))/np.sqrt(h)
        return np.median(abs(y-np.median(y)))/.67448975
    a=0.;b=max(np.ptp(Y),4.*max(S))
    before=scale(0.)
    if before<=1.:return 0.,before
    for i in range(30):
        v=(a+b)/2.
        if scale(v)>1.:a=v
        else:b=v
    return b,before
def normalize(x):
    mid=np.median(x)
    return (x-mid)/max(np.std(x),1.e-7)
def prepare(src,band,site='B',variant='main',test='default'):
    path=R/src/f'map_{band}.npz'
    pre=f'{variant}_{site}_'
    with np.load(path)as d:
        if pre+'y'not in d:return
        H={k[len(pre):]:d[k]for k in d.files if k.startswith(pre)}
        a={k:d[k]for k in ('ids','t','dt','good','quiet','field','air','sky','moon','color','seeing','night','inside','limb')}
    ok=H['valid'].copy()
    if test!='flagged':ok&=a['good']
    if test=='reference':ok&=(H['anchors']>=1)
    if test=='centre':ok&=(H['edge']>15.)&(H['anchors']>=1)
    if test=='field791':ok&=a['field']==791.
    if test=='narrow':ok&=(a['seeing']<2.7)&(H['edge']>15.)
    clean=ok&a['quiet']
    if sum(clean)<10:return
    ids=a['ids'][ok];time=a['t'][ok];dt=a['dt'][ok]
    field=a['field'][ok];quiet=clean[ok]
    y=H['y'][ok];e=H['s'][ok]
    level=np.median(y[quiet]);night=a['night'][ok]
    if not (level>0. and np.all(e>0.)and np.isfinite(y+e).all()):return
    def col(v):
        f=np.array(v[ok])
        if not np.isfinite(f).all():
            f=np.where(np.isfinite(f),f,np.nanmedian(f))
        return normalize(f)
    F=[np.ones(len(y))]
    # Every different field gets its own zero point. A single
    # observation of a field is then uninformative, as intended.
    for j in np.unique(field)[1:]:F.append((field==j).astype(float))
    if test not in ('constant','raw'):
        F.extend([col(x)for x in (a['air'],a['seeing'],a['color'])])
    if test in ('detector','season'):
        F.extend([col(x)for x in (H['edge'],H['width'],H['centrex'],H['centrey'],a['sky'],a['moon'])])
        for key in ('x','ypos'):
            r=H[key][ok]*2.*np.pi
            F.extend([np.cos(r),np.sin(r)])
    if test in ('season','annual'):
        year=np.floor((time-365.)/365.25)
        for j in np.unique(year)[1:]:
            if sum((year==j)&quiet)>=3:F.append(1.*(year==j))
    X=np.column_stack(F)
    if X.shape[1]+8>=sum(quiet):return
    floor,sc=noise(y[quiet],e[quiet],X[quiet])
    if test=='raw':floor=0.
    s=np.hypot(e,floor)
    w=1./s
    Q=ortho(X*w[:,None])
    z=y*w
    residual=z-Q@(Q.T@z)
    # Scale degrees-of-freedom adjusted scatter only upwards. Use the
    # same value for the whole filter including the timing integral.
    dof=len(y)-Q.shape[1]
    chi=np.sqrt((residual@residual)/dof)
    return SimpleNamespace(site=site,band=band,variant=variant,test=test,ids=ids,t=time,dt=dt,night=night,
             source=src,w=w,level=level,s=s,Q=Q,res=residual,y=y,X=X,quiet=quiet,flags=~a['good'][ok],
             outlier=max(abs(residual)),floor=floor,pre=sc,chi=chi,scale=max(1.,chi),
             n=len(y),med=np.median(e),sn=level/np.median(s),anchors=H['anchors'][ok])
def phase(q,clock):
    p,e,d,r=clock
    k=np.rint((q.t-e)/p)
    x=q.t-e-k*p
    h=response(x,q.dt,d,r)
    return k.astype(int),x,h
def loss(q,h):
    b=h*q.w
    u=b-q.Q@(q.Q.T@b)
    t=u@u
    if t<1.e-8:return
    x=-u@q.res/t
    se=1./np.sqrt(t)
    # Inject a 4% synthetic dimming and compare the projection to an
    # independent least-squares fit in the original basis.
    y=q.y-.04*q.level*h
    direct=np.linalg.lstsq(q.w[:,None]*np.c_[q.X,-h],q.w*y,rcond=1.e-9)[0][-1]
    error0=abs(direct-x-.04*q.level)/max(q.level,1.e-3)
    assert error0<2.e-5,(q.band,q.site,q.test,error0)
    leverage=np.sum(q.Q*q.Q,axis=1)+u*u/t
    v=u*(q.res+u*x)/t/np.maximum(1.-leverage,.01)
    robust=[np.linalg.norm(v)]
    for days in (1.,7.):
        for phi in (.0,.25,.5,.75):
            group=np.unique(np.floor(q.t/days+phi),return_inverse=True)[1].ravel()
            robust.append(np.linalg.norm(np.bincount(group,v)))
    return SimpleNamespace(depth=x,se=se,err=max(se*q.scale,*robust),transfer=error0,hc=max(robust),w=u/t)
def remove(q,keep):
    X=q.X[keep];w=q.w[keep]
    Q=ortho(X*w[:,None])
    v=q.y[keep]*w;res=v-Q@(Q.T@v)
    return SimpleNamespace(**dict(vars(q),X=X,w=w,y=q.y[keep],res=res,Q=Q,t=q.t[keep],n=sum(keep),dt=q.dt[keep]))
def shifted(q,clock,ns,b):
    # The complete i-band and standard r-band fields are appropriate
    # for phase controls. The g-band subset was chosen around events.
    p,e,d,r=clock;T=q.t[:,None];dt=q.dt[:,None]
    S=[];F=[]
    for shifts in np.array_split(np.linspace(d+.08,p-d-.08,ns),max(1,ns//192)):
        delta=(T-e-shifts+p/2.)%p-p/2.
        v=response(delta,dt,d,r)*q.w[:,None]
        h=np.sum(v*v,axis=0)-np.sum((q.Q.T@v)**2,axis=0)
        s=-q.res@v
        k=h>1.e-7
        S.extend(s[k]/np.sqrt(h[k]));F.extend(h[k]*b.se*b.se)
    u=np.array(S);f=np.array(F)
    obs=b.depth/b.se
    z={}
    for key,k in [('flat',np.ones(len(u),bool)),('similar',(f>.5)&(f<2.))]:
        x=u[k]
        if not len(x):continue
        z.update({key+'_n':len(x),key+'_larger':int(sum(x>=obs)),key+'_tail':(1.+sum(x>=obs))/(1.+len(x)),
               key+'_two':(1.+sum(abs(x)>=abs(obs)))/(1.+len(x)),key+'_sd':np.std(x),key+'_median':np.median(x)})
    return z
def one(q,clocks,ns):
    rows=[];details=[]
    for name,clock in clocks.items():
        k,x,h=phase(q,clock)
        use=h>1.e-9
        b=loss(q,h)
        if not b:continue
        cycles=np.unique(k[use])
        lab=dict(site=q.site,band=q.band,variant=q.variant,test=q.test,src=q.source,clock=name)
        stats=dict(**lab,n=q.n,rank=q.Q.shape[1],off=sum(q.quiet),total=sum(use),events=len(cycles),weight=h.sum(),
             flagged=sum(q.flags&use),unanchored=sum(use&(q.anchors==0)),median=q.level,photon=q.med,sn=q.sn,
             pre=q.pre,noise=q.floor,scatter=q.chi,max_resid=q.outlier,
             depth=b.depth,formal=b.se,hc=b.hc,unc=b.err,transfer=b.transfer,
             z=b.depth/b.se,conservative=b.depth/b.err,
             fraction=b.depth/q.level,sigma=b.se/q.level,worst=b.err/q.level)
        if ns and q.band!='zg' and not(q.band=='zr' and q.source=='fiveColors'):
            stats.update(shifted(q,clock,ns,b))
        rows.append(stats)
        for c in cycles:
            mask=(k==c)&use
            keep=k!=c
            loo=loss(remove(q,keep),h[keep])if sum(use&keep)>0 else None
            for i in np.flatnonzero(mask):
                details.append(dict(**lab,n=int(c),pid=q.ids[i],btjd=q.t[i],offset_h=x[i]*24.,
                    dt_s=q.dt[i]*86400.,occulted=h[i],excess=q.res[i]/q.w[i],phot=q.s[i],
                    flux=q.y[i],gain=b.w[i]*q.w[i]*h[i],z=q.res[i],flag=int(q.flags[i]),
                    without=loo.depth/q.level if loo else '',without_err=loo.err/q.level if loo else ''))
    return rows,details
def cases():
    # Disjoint detector choices and baseline sensitivities. Each is
    # a separate use of the same exposures.
    base=[(v,'default')for v in ('main','ap20','ap30','ap45','noA','zero','header','refsilent','reffull','refnone','refmain')]
    base.extend(('main',k)for k in ('constant','field791','detector','annual','season','flagged','reference','centre','narrow','raw'))
    return base
def run(tag,source,site,band,ns):
    tab=[];det=[]
    for v,test in cases():
        q=prepare(source,band,site,v,test)
        if not q:continue
        n=ns if site in 'BN' and test in ('default','constant','annual','flagged')else (ns//4 if test=='default'and v=='main'else 0)
        r,d=one(q,clocks(),n)
        tab+=r;det+=d
    path=R/tag;path.mkdir(exist_ok=True)
    if tab:
        for name,d in [('test',tab),('events',det)]:save(path/f'{name}_{band}_{site}.csv',d,list(dict.fromkeys(k for row in d for k in row)))
    print(site,band,len(tab),len(det),'empty'if not tab else max(r['transfer']for r in tab))
if __name__=='__main__':
    tag,src,sites,bands,ns=sys.argv[1:6]
    j=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    run(tag,src,*list(product(sites,bands.split(',')))[j],int(ns))
