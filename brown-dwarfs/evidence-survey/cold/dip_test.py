"""Check J1316 on native cutouts and matched control windows.

Measure the signed loss with finite exposures and a free local baseline.
Controls are offset in time in *this* sector of the same archive product.
Controls overlap, so report a local rank only, never a search FAP.
"""
from dip_external import *
from types import SimpleNamespace
import os,sys
V=U/'native'
def read(sec,mode,which):
    tag=f'{mode}_{sec}_'
    with np.load(V/f'series_{which}.npz')as z:
        typ=z[tag+'lab'].tolist()
        return SimpleNamespace(t=z[tag+'t'],dt=z[tag+'dt'].astype('f8'),labels=typ,y=z[tag+'y'].astype('f8'))
def jobs():
    L=[]
    for r in rd(V/'events.csv'):
        if int(r['n'])==0:continue
        s=int(r['sector']);mo=r['source'];tag=r['name']
        if (s,mo,tag)not in L:L.append((s,mo,tag))
    return L
def events(s,mo,tag):
    v=[]
    for r in rd(V/'events.csv'):
        if int(r['sector'])==s and r['source']==mo and r['name']==tag and int(r['n']):
            v.append((int(r['cycle']),float(r['btjd'])))
    return v
def testsets(s,mo,tag):
    w,r=trial()[tag][2:]
    bs=[('line',w,r,.52,1),('quadratic',w,r,.64,2),('flat',w,r,.35,0),('outer',w,r,.92,1)]
    if tag=='box':
        for d in (1.,1.5,2.,2.5,3.,3.64491896,4.5,6.):
            bs.append((f'{d:.2f}h',d/24.,.15*d/24.,.55,1))
    return bs
def extract(a,c,w,r,b,k,other=None):
    l,h=np.searchsorted(a.t,[c-b,c+b])
    if h-l<k+5:return
    u=a.t[l:h]-c;dt=a.dt[l:h];y=a.y[l:h]
    dip=response(u,dt,w,r);T=dt/np.median(dt)
    on=dip>1.e-6
    if not np.any(on):return
    ratio=dt@dip/(w-r)
    left=dt[u<-(w+.025)/2.].sum()/b
    right=dt[u>(w+.025)/2.].sum()/b
    X=np.column_stack([(u/b)**j for j in range(k+1)])
    if other is not None:X=np.c_[X,response(u-other[0],dt,*other[1:])]
    # Sign convention throughout is positive for dimming.
    H=np.column_stack((X,-dip))
    G=H.T@(T[:,None]*H)
    if np.linalg.cond(G)>1.e7:return
    cov=np.linalg.inv(G);co=cov@(H.T*T);W=co[-1]
    predicted=co@y
    y0=y-H@predicted
    red=np.std(y0,axis=0)*np.sqrt(cov[-1,-1]*len(u)/(len(u)-len(G)))
    z=SimpleNamespace(loss=predicted[-1],scale=red,rate=ratio,pre=left,post=right,support=1./cov[-1,-1],
        weight=co[-1],n=len(u),ind=on.sum(),off=u,dt=dt,y=y-X@predicted[:-1],wave=dip,dof=len(y)-len(G),
        gain=float(T.sum()),overlap=0. if other is None else cov[-1,-2]/np.sqrt(cov[-2,-2]*cov[-1,-1]),
        norm=np.max(abs(co@H-np.eye(len(G)))))
    # For a one-sided fit include the measurement and report the flag.
    z.clean=bool(ratio>.75 and min(left,right)>.18 and z.support>.6)
    return z
def control(a,c0,tag,s,m,w,r,b,k):
    # One control midpoint per 30 minutes. Exclude both tested windows,
    # including the Sector 15 flare and shared Sector 22 event.
    h=np.arange(a.t.min()+.1,a.t.max()-.1,1./48.)
    ok=np.ones(len(h),bool)
    for label,(period,epoch,_,_) in trial().items():
        delta=(h-epoch+period*.5)%period-period*.5
        ok&=abs(delta)>(b+.098)
    out=[]
    for i in np.flatnonzero(ok):
        q=extract(a,h[i],w,r,b,k)
        if q is None or not q.clean:continue
        out.append((h[i],q.rate,q.loss,q.scale))
    assert len(out)>30,(s,m,tag,w,len(out))
    return np.array([x[0]for x in out]),np.stack([x[2]for x in out]),np.stack([x[3]for x in out])
def run(tag,job):
    s,mo,lab=jobs()[job]
    a=read(s,mo,'cut');c=read(s,mo,'all')
    index=[a.labels.index(k)for k in c.labels]
    source={k:a.labels.index(k)for k in a.labels}
    pg={v:i for i,v in enumerate(c.labels)}
    out=V/tag;out.mkdir(exist_ok=True)
    rows=[];profile=[];twins=[];packs={}
    for code,w,r,b,k in testsets(s,mo,lab):
        tests=events(s,mo,lab)
        t,y,u=control(c,tests,lab,s,mo,w,r,b,k)
        med=np.median(y,axis=0);mad=1.4826*np.median(abs(y-med),axis=0)
        q16,q84=np.percentile(y,[16.,84.],axis=0)
        sigma=np.sqrt(np.mean((y-med)**2,axis=0));white=np.median(u,axis=0)
        assert np.all(mad>0.)
        if code=='line':
            packs=dict(t=t,y=y.astype('f4'),err=u.astype('f4'),labels=c.labels)
        for n,center in tests:
            report=dict(sector=s,source=mo,name=lab,cycle=n,center=center,fit=code,duration=w*24.,ramp=r*24.)
            q=extract(a,center,w,r,b,k)
            if q is None:continue
            if s==22 and n in (3,14):
                other='box'if lab=='tce'else 'tce'
                j,t0=events(s,mo,other)[0 if other=='tce'else 1]
                v=extract(a,center,w,r,b,k,(t0-center,*trial()[other][2:]))
                if v is not None:
                    for j,p in enumerate(a.labels):
                        if p not in ('B','A','H','sap','pdc'):continue
                        twins.append(dict(**report,channel=p,corr=v.overlap,single=q.loss[j],white=q.scale[j],
                                          joint=v.loss[j],joint_white=v.scale[j],test=v.norm))
            for p,j in source.items():
                if code!='line'and p not in ('A','B','C','D','H','Braw','Bstellar','Bfast','sap','pdc','sky','dx','dy','scatter'):continue
                obj=dict(**report,channel=p,used=q.n,in_event=q.ind,support=q.support,coverage=q.rate,left=q.pre,right=q.post,
                         complete=int(q.clean),loss=q.loss[j],white=q.scale[j],test=q.norm)
                if p in pg:
                    h=pg[p];z=q.loss[j]
                    hi=max(q.scale[j],mad[h],(q84[h]-q16[h])*.5,sigma[h])
                    obj.update(refs=len(t),median=med[h],mad=mad[h],sigma=sigma[h],nominal=white[h],q16=q16[h],q84=q84[h],
                         error=hi,shift=z-med[h],snr=(z-med[h])/hi,ge=sum(y[:,h]>=z),fraction=sum(y[:,h]>=z)/len(t),
                         percentile=sum(abs(y[:,h]-med[h])>=abs(z-med[h]))/len(t))
                rows.append(obj)
            if code=='line':
                for j,p in enumerate(a.labels):
                    if p not in ('B','A','C','D','H','Bstellar','Bfast','Braw','pdc','dx','dy','sky','scatter'):continue
                    for u0 in np.arange(-9.,8.99,.5):
                        mask=(q.off*24.>=u0)&(q.off*24.<u0+.5)
                        if sum(mask)==0:continue
                        val=np.average(q.y[mask,j],weights=q.dt[mask])
                        er=q.scale[j]*np.sqrt(q.support*np.median(q.dt)/sum(q.dt[mask]))
                        profile.append(dict(sector=s,source=mo,name=lab,cycle=n,channel=p,lo=u0,offset=np.average(q.off[mask]*24.,weights=q.dt[mask]),
                           coverage=sum(q.dt[mask])*48.,n=sum(mask),loss=-val,white=er,wave=np.mean(q.wave[mask])))
    assert len(rows)>0
    save(out/f'loss_{job:02d}.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
    save(out/f'profiles_{job:02d}.csv',profile)
    if twins:save(out/f'both_{job:02d}.csv',twins)
    np.savez_compressed(out/f'ctrl_{job:02d}.npz',**packs)
    print(job,s,mo,lab,len(rows),len(profile),len(twins),len(t))
if __name__=='__main__':
    if len(sys.argv)<2:print(len(jobs()),jobs())
    else:run(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
