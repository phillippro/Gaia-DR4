"""Timing experiment. The search function never receives periods or eccentricities of injected signals."""
from observations import *
from scipy.stats import qmc
import argparse,time
NNULL=96
NPRIMARY=256
NLOW=128
# The grid and criteria are constant for every primary target.
def grid(lo=120,hi=25000,baseline=10700.):
    v=[float(lo)]
    while v[-1]<hi:
        v.append(v[-1]*min(1.025,1+v[-1]/(6*baseline)))
    return np.array(v)

def bank(x,d):
    """Whitened, nuisance-orthogonal sinusoid bases. x is frequency x observation x coefficient."""
    Q,Rmat=np.linalg.qr(x,mode='reduced')
    # Exclude numerically singular components near an alias.
    Q*= (np.abs(np.diagonal(Rmat,axis1=1,axis2=2))>1.e-8)[:,None,:]
    return Q.transpose(0,2,1).reshape(-1,Q.shape[1])@d

def sinusoid(t,p):
    f=(C/p[:,None])*t
    return np.stack([np.cos(f),np.sin(f)],axis=2)

def rvbank(t,s,B,d,p):
    h=sinusoid(t,p)/s[None,:,None]
    h=h-B@(B.T@h)
    u=bank(h,d)
    return np.sum(u.reshape(len(p),2,-1)**2,axis=1)

def skybank(sky,d,p):
    trial=sinusoid(sky.day,p)
    H=np.concatenate((trial*sky.c[None,:,None],trial*sky.s[None,:,None]),axis=2)
    h=H.transpose(1,0,2).reshape(len(sky.day),-1)
    h=sky.response(h)
    u=bank(h.reshape(len(h),-1,4).transpose(1,0,2),d)
    return np.sum(u.reshape(len(p),4,-1)**2,axis=1)

def peaks(p,z):
    i=z.argmax(axis=0)
    col=np.arange(len(i))
    j=np.clip(i,1,len(p)-2)
    a,b,c=z[j-1,col],z[j,col],z[j+1,col]
    frac=.5*(c-a)/np.maximum(1.e-12,2*b-a-c)
    delta=np.clip(np.where(i==j,frac,0.),-.5,.5)
    ref=np.exp(np.log(p[i])+delta*.5*np.log(p[j+1]/p[j-1]))
    return ref,z[i,col]

def find(t,s,off,obs,sky,al,periods):
    """Whitened data. Nuisance projection is identical for data and templates."""
    B=basis(off/s[:,None])
    Y=project(B,obs)
    u=(t-np.mean(t))/YEAR
    trend=basis(project(B,np.column_stack((u,u*u))/s[:,None]))
    # Use QR without pivoting to keep the linear basis nested in the quadratic.
    trend=np.linalg.qr(project(B,np.column_stack((u,u*u))/s[:,None]),mode='reduced')[0]
    gain=((trend.T@Y)**2).cumsum(0)
    best1,best2=gain
    offset=0
    peak=np.full((3,obs.shape[1]),-np.inf)
    pos=np.full_like(peak,np.nan)
    if sky is not None:
        al=project(sky.Q,al)
    for i in range(0,len(periods),768):
        p=periods[i:i+768]
        r=rvbank(t,s,B,Y,p)
        vals=[r]
        if sky is not None:
            a=skybank(sky,al,p)
            vals.extend((a,a+r))
        for j,stat in enumerate(vals):
            pp,mm=peaks(p,stat)
            win=mm>peak[j]
            peak[j,win]=mm[win]
            pos[j,win]=pp[win]
        offset+=len(p)
    peak[~np.isfinite(peak)]=np.nan
    trend_bic=np.maximum(best1-np.log(len(t)),best2-2*np.log(len(t)))
    return dict(rv_p=pos[0],gaia_p=pos[1],joint_p=pos[2],rv_stat=peak[0],gaia_stat=peak[1],joint_stat=peak[2],
         trend=trend_bic,signal=np.maximum(trend_bic,peak[0]-3.*np.log(len(t))))

def qseq(n,i,seed,extra=0):
    gen=qmc.Sobol(8,scramble=True,seed=int(seed+27*i+extra))
    return gen.random_base2(int(np.log2(n))).T

def design(i,m,seed,mode,pilot):
    if mode=='pilot':
        p,e,w,ph,ci,q,m0,node=[arr(pilot,k,0.) for k in ('period_d','e','omega_rel_rad','mean_anomaly_rad','cos_i','mj','msun','node_rad')]
        w+=np.pi
        m=m0[0]
        p[p==0]=1000.
        a=arr(pilot,'a_au',1.)
        group=(q>0).astype(int)
        return np.column_stack((p,e,w,ph,ci,q,node,a,group)),m
    n=NPRIMARY if mode=='primary' else NLOW
    uq,ua,ue,u1,u2,u3,u4,_=qseq(n,i,seed)
    e=.9*ue  # integrals reweight to each stated physical eccentricity distribution
    ci=2*u1-1.
    node=C*u2;w=C*u3;ph=C*u4
    if mode=='primary':
        q=.3*(40/.3)**uq
        a=10.**ua
        p=period(a,m,q)
        z=np.column_stack((p,e,w,ph,ci,q,node,a,np.ones(n)))
    elif mode=='lines':
        # Same angles and standardized noise for each comparison in a block.
        q=.5*4**uq
        e=1-(1-ue*(1-.1**3))**(1/3)
        records=[]
        for j,a in enumerate([2.7*m*10.**(-.225+.15*ua),2.7*m*10.**(-.075+.15*ua),
              2.7*m*10.**(.075+.15*ua),np.full(n,2.7*m),np.full(n,2.45),axis(1400.,m,q),
              10.**ua]):
            p=period(a,m,q)
            records.append(np.column_stack((p,e,w,ph,ci,q,node,a,np.full(n,j+1))))
        z=np.vstack(records)
    else:raise ValueError(mode)
    empty=np.zeros((NNULL,9));empty[:,0]=1000.;empty[:,7]=1.
    return np.vstack((empty,z)),m

def simulate(d,m,t,err,sky,ix,seed,mode,correlated,measured=None):
    p,e,w,phase,ci,q,node,a,group=d.T
    count=len(p)
    key=rng('recovery',seed,ix,'pilot' if mode=='pilot' else 'paired')
    def gauss(n,season=None):
        labels=np.arange(count)
        if mode=='lines':labels[NNULL:]=NNULL+np.arange(count-NNULL)%NLOW
        x=key.standard_normal((n,labels.max()+1))
        if season is not None:
            _,k=np.unique(season,return_inverse=True)
            x=x*np.sqrt(.65)+key.standard_normal((max(k)+1,x.shape[1]))[k]*np.sqrt(.35)
        return x[:,labels]
    # Independent measurement noise in the two channels. One physical orbit in both.
    noise=gauss(len(t),np.floor(t/70) if correlated else None) if measured is None else (measured/err)[:,None]
    rv=orbital(t[:,None],p,e,w,phase)[2]*rv_amp(p,m,q,e,ci)
    A=None
    if sky is not None:
        x,y,_=orbital(sky.day[:,None],p,e,w,phase)
        east=x*np.sin(node)+y*ci*np.cos(node)
        north=x*np.cos(node)-y*ci*np.sin(node)
        z=sky.plx*a*q/(MS*m+q)*(sky.s[:,None]*east+sky.c[:,None]*north)
        signal=sky.whiten(z)
        sky_noise=gauss(len(signal),np.r_[np.floor(sky.day[:sky.n]/2.),[1e5,1e6] if sky.h else []] if correlated else None)
        A=signal+(sky_noise if measured is None else sky.raw[:,None])
    return rv/err[:,None]+noise,A


def experiments(store,i,mode,seed,related,with_hip,pilot,grid_p,real,modes,intact=False):
    r=store.cal[i]
    m=float(r['msun'])
    v=store.rvdata(i)
    t=v['day']
    off,activity=rvdesign(t,v['ch'],v['activity'])
    err=np.hypot(v['err'],float(r['jitter']))
    sky=store.gaia(i,with_hip=with_hip)
    d,m=design(i,m,seed,mode,pilot)
    RV,al=simulate(d,m,t,err,sky,i,seed,mode,related,v['y'] if intact else None)
    # The primary run also searches the data as measured, without injecting.
    if mode=='primary' and not intact:
        raw=v['y'][:,None]
        if real:
            from rvfit import model
            prof=modes[str(i)+'_x']
            basis_rv=model(t-float(real[0]['t0']),prof)[0]
            raw=np.column_stack([raw,raw-(basis_rv.sum(1)[:,None]-basis_rv)])
        RV=np.column_stack([RV,raw/err[:,None]])
        if sky is not None:al=np.column_stack((al,np.repeat(sky.raw[:,None],raw.shape[1],axis=1)))
    out=find(t,err,off,RV,sky,al,grid_p)
    sight=[]
    if mode=='primary' and not intact:
        for j,item in enumerate([None]+real):
            sight.append(dict(star=i,host=r['host'],role=item['role'] if item else 'raw',
                 planet=item['planet'] if item else '',reference=item['seed_p'] if item else '',
                 **{k:z[len(d)+j] for k,z in out.items()}))
    p,e,w,phase,ci,q,node,a,g=d.T
    def compact(z):return np.asarray(z,dtype=np.float32)
    block=dict(star=np.full(len(p),i,np.int16),trial=np.arange(len(p),dtype=np.int16),group=g.astype(np.int8),
      p=compact(p),a=compact(a),q=compact(q),e=compact(e),ci=compact(ci),
      minimum=compact(fromK(p,m,rv_amp(p,m,q,e,ci),e)),
      **{k:compact(z[:len(d)]) for k,z in out.items()})
    if mode=='pilot':block['case_id']=np.asarray([r['case_id'] for r in pilot])
    return block,sight

def run(mode,seed=6281,correlated=False,with_hip=True,part=0,parts=1,outdir=R,intact=False):
    if intact:assert mode in ('primary','lines') and not correlated
    store=Store()
    source=by(read(D/'california.csv'),'name')
    tasks={int(source[k]['star']):v for k,v in groups(read(D/'pilot.tsv'),'name').items()}
    targets=by(read(D/'low_mass_targets.csv'),'host')
    if mode=='pilot':
        todo=sorted(tasks)
        grid_p=grid(8.,115000.)
    else:
        todo=[i for i,r in enumerate(store.rows) if r['main']=='1' and (mode!='lines' or r['host'] in targets)]
        grid_p=grid()
    tag=mode+('_intact' if intact else '')+('_corr' if correlated else '')+('' if with_hip else '_gaia')+('_%dof%d'%(part,parts) if parts>1 else '')
    batches=[]
    audit=[]
    real=groups(read(R/'rv_modes.csv'),'star')
    modes=load(R/'rv_modes.npz')
    start=time.monotonic()
    print('start',tag,'grid',len(grid_p),len(todo),'targets',flush=True)
    for j,i in enumerate(todo[part::parts]):
        block,sight=experiments(store,i,mode,seed,correlated,with_hip,tasks.get(i),grid_p,real[str(i)],modes,intact)
        batches.append(block)
        audit+=sight
        if (j+1)%50==0 or j in [0,5,10] or mode=='pilot':
            print(j+1,'elapsed',round(time.monotonic()-start,2),flush=True)
    outdir.mkdir(exist_ok=True,parents=True)
    if audit:save(outdir/('search_observed_'+tag+'.csv'),audit)
    np.savez_compressed(outdir/('search_'+tag+'.npz'),**{k:np.concatenate([v[k] for v in batches]) for k in batches[0]})
    print('done',tag,len(batches),'elapsed',round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
    c=argparse.ArgumentParser()
    c.add_argument('mode',choices=['primary','lines','pilot'])
    c.add_argument('--seed',type=int,default=6281)
    c.add_argument('--correlated',action='store_true')
    c.add_argument('--intact',action='store_true')
    c.add_argument('--no-hip',action='store_false',dest='with_hip')
    c.add_argument('--part',type=int,default=0);c.add_argument('--parts',type=int,default=1)
    c.add_argument('--outdir',type=Path,default=R)
    run(**vars(c.parse_args()))
