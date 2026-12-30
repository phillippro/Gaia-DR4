"""Test conditional TESS timing modes on held optical measurements.

Given a proposed conjunction, flux ratio and duration, a zero-depth
comparison only needs the score and information of the residualized
template. Average likelihoods over TESS timing draws before taking
logs. A draw may move every exposure outside an eclipse. All such
draws have unit likelihood ratio and stay in the integral.
"""
from forced_signal import *
from scipy.special import log_ndtr
from scipy.stats import norm
def weights(L):
    return np.exp(L-logsumexp(L))
def predict(q,draw,targets=False):
    n=len(draw);d=np.zeros((n,4));tol=0.
    p,e,dur,r,D=draw.T
    a=q.t[:,None];dt=q.dt[:,None]
    V=(q.w*q.level)[:,None]
    hits=np.zeros(q.n);sums=np.zeros(q.n);sum2=np.zeros(q.n)
    # First bound the support across all times, including extrapolation.
    j=np.rint((q.t-np.mean(e))/np.mean(p))
    l=q.t-np.median(e)-j*np.median(p)
    lim=.51*(max(dur)+q.dt)+np.ptp(e)+np.ptp(p)*abs(j)+.01
    include=abs(l)<lim
    assert max(lim)<.45*min(p)
    u=np.flatnonzero(include)
    if not len(u):return d,hits,sums,sum2,tol
    phase=(a[u]-e)-j[u,None]*p
    for ir in (0,len(draw)//2,len(draw)-1):
        s=q.t-e[ir]-j*p[ir]
        assert not np.any(abs(s[~include])<.5*(q.dt[~include]+dur[ir]))
    later=np.any(r>0.)
    for i in range(0,n,512):
        c=slice(i,i+512)
        h=phase[:,c];L=dur[c]*.5
        m=np.clip(h-dt[u]*.5,-L,L);z=np.clip(h+dt[u]*.5,-L,L)
        if later:
            assert min(r)>0.
            def prim(t):
                return .5/r[c]*((t+L)**2-np.maximum(0.,t+L-r[c])**2-np.maximum(0.,t-L+r[c])**2)
            shape=(prim(z)-prim(m))/dt[u]
        else:shape=(z-m)/dt[u]
        assert np.min(shape)>-1.e-6 and np.max(shape)<1.000001
        shape=np.clip(shape,0.,1.)
        x=shape*V[u]
        M=q.Q[u].T@x
        d[c,0]=-q.res[u]@x
        d[c,1]=np.sum(x*x,axis=0)-np.sum(M*M,axis=0)
        d[c,2]=np.sum(shape,axis=0)
        d[c,3]=np.sum(shape>1.e-6,axis=0)
        if targets:
            hits[u]+=np.sum(shape>1.e-6,axis=1)
            sums[u]+=shape.sum(1)
            sum2[u]+=np.sum(shape**2,axis=1)
        if i==0:
            for w in (0,21,37,min(len(draw),512)-1):
                a0,b0,h0=phase_single(q,(p[w],e[w],dur[w],r[w]))
                v=q.w*q.level*h0
                v-=q.Q@(q.Q.T@v)
                tol=max(tol,abs(v@q.res+d[w,0])/max(1.,abs(d[w,0])),
                     abs(v@v-d[w,1])/max(1.,v@v),abs(sum(h0)-d[w,2]))
            assert tol<1.e-5,tol
    assert min(d[:,1])>=-1.e-6
    d[:,1]=np.maximum(d[:,1],0.)
    d[:,:2]/=q.scale**2
    return d,hits/n,sums/n,sum2/n,tol
phase_single=phase
def report(L,out,lab):
    w=weights(L);s=logsumexp(L)-np.log(len(L))
    k=len(L)//2;err=abs(logsumexp(L[:k])-logsumexp(L[k:]))
    out.update({lab:s,lab+'_factor':np.exp(min(s,600.)),lab+'_half':err,lab+'_ess':1./(w@w),
                lab+'_peak':max(w)})
def collapse(t,signal,lab):
    h,k,n,used=t.T
    y=dict(**lab,total=len(h),inside=np.mean(used),one=np.mean(used>=1.),two=np.mean(used>=2.),weight=np.mean(n),
        noinfo=np.mean(k<1.e-6),rms=np.sqrt(np.mean(k)),
        sigma=1./np.sqrt(max(np.mean(k),1.e-9)),early=np.mean(h),
        selected_depth=np.median(signal),predicted_change=np.mean(k*signal*signal),
        nominal=np.mean(h)/max(np.mean(k),1.e-9))
    for s,z in [('one',.01),('three',.03),('four',.04),('six',.06),('ten',.10),('deep',.2),
                ('half',signal*.5),('flux',signal),('twice',signal*2.)]:
        report(z*(h-.5*k*z),y,'ln_'+s)
    # An independent positive optical depth uses a half-normal of
    # width 0.05. A separate diagnostic ties the depth to TESS.
    sig=1./np.sqrt(400.+k);v=h*sig
    L=np.log(40.*sig)+.5*v*v+log_ndtr(v)
    report(L,y,'ln_free')
    w=weights(L)
    # True nonnegative-mean projection in the linear likelihood.
    mean=sig*(v+np.exp(norm.logpdf(v)-log_ndtr(v)))
    y['free_depth']=w@mean
    y['free_informative']=w@(k>1.e-6)
    y['conditional_sd']=np.sqrt(max(0.,w@(sig*sig+sig*v*mean)-y['free_depth']**2))
    return y
def modes():
    return [('main','default'),('ap30','default'),('ap20','default'),('ap45','default'),
      ('main','flagged'),('main','centre'),('main','reference'),('main','constant'),
      ('refsilent','default'),('refnone','default'),('noA','default'),('header','default'),
      ('main','annual'),('main','detector'),('zero','default')]
def run(tag,source,names,site,clock,channel,spec,full):
    lab0=dict(tag=tag,subject=site,clock=clock,channel=channel,shape=spec)
    cases=modes()if full else [modes()[0]]
    out=[];episodes=[]
    pack=R.parent/'tessLocal'/f'{clock}_{channel}_{spec}.npz'
    vals={}
    with np.load(pack)as f:
        for t in ('t100','t125','t150'):vals[t]=f[t].copy()
    for method,test in cases:
        groups={}
        for src,key in zip(source,names):
            q=prepare(src,key,site,method,test)
            if q is not None:groups[key]=q
        if not groups:continue
        for t,data in vals.items():
            if method!='main'or test!='default':
                if t!='t125':continue
            p={};tests=[]
            signal=data[:,-1]/24.
            lab=dict(**lab0,variant=method,test=test,noise=t)
            for name,q in groups.items():
                show=method=='main'and test=='default'and site=='B'
                a,count,r,r2,err=predict(q,data,show)
                tests.append(err)
                if show:
                    k,offset,h=phase(q,clocks()[clock])
                    for i in np.flatnonzero((count>0.)|(h>1.e-9)):
                        episodes.append(dict(**lab,band=name,pid=q.ids[i],cycle=k[i],btjd=q.t[i],exposure=q.dt[i]*86400.,
                            offset_h=offset[i]*24.,fixed=h[i],hit=count[i],mean=r[i],rms=np.sqrt(r2[i]),
                            residual=q.res[i]*q.s[i]/q.level,unc=q.s[i]/q.level,ref=q.anchors[i]))
                p[name]=a
            if len(p)>1:p['joint']=sum(p.values())
            for k,a in p.items():
                out.append(collapse(a,signal,dict(**lab,band=k,check=max(tests))))
    dest=R/tag;dest.mkdir(exist_ok=True)
    name=f'{site}_{clock}_{channel}_{spec}.csv'
    if episodes:save(dest/('coverage_'+name),episodes)
    if out:save(dest/('value_'+name),out)
    print(name,len(out),len(episodes),max((r['check']for r in out),default=0.))
def tasks():
    points=[]
    for c,b in [('p9','B'),('p14','small')]:
        for v in ('B','small','curve','both','Bfree','total'):
            for s in ('box','taper','mix','short','near'):
                points.append(('B',c,v,s,v==b and s in ('box','mix')))
        for site in ('N','A','J','L','M','C'):
            points.append((site,c,b,'mix',site=='N'))
    return points
if __name__=='__main__':
    tag,src,bands=sys.argv[1:4]
    j=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    run(tag,src.split(','),bands.split(','),*tasks()[j])
