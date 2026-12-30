"""Compact orbit ensemble, projected motion and annual predictions.

The AGIS epochs here set observing times and directions only. No
measured along-scan positions enter any of the relative-orbit fits.
"""
from ao_motion import *
from scipy.special import ndtr
import glob
def pool(which):
    tag='BCmain'if which in ('hold','catalog')else 'BCtest'
    n=8 if tag=='BCmain'else 4
    vals=[]
    for i in range(n):
        f=BASE/f'{tag}_{which}_log_{i}.npz'
        with np.load(f)as a:vals.append({k:a[k]for k in a.files})
    v={k:np.concatenate([x[k]for x in vals])for k in vals[0]}
    v['rep']=np.concatenate([np.full(len(x['w']),j)for j,x in enumerate(vals)])
    return v
def catxy():
    row=rd(P/'input/w02.csv')
    for label in ['standard','agis']:
        r=[q for q in row if q['mode']==label and q['body']=='B']
        t,x,y,f,s=np.array([[float(q[k]) for q in r] for k in ('t','u','v','pf','scaled')])
        t/=Y;s=np.hypot(s,.2)
        D=np.c_[x,y,x*t,y*t,f]/s[:,None]
        yield label,t,x,y,np.linalg.pinv(D)/s
def project(h):
    t=h[:,0]
    x,y=predict(h,np.array([0.]))[:,0].T
    u,v=predict(h,np.array([0.]),True)[:,0].T
    init=np.array([x,y,u,v,np.zeros(len(h))])
    out={}
    for k,t,r,s,W in catxy():
        z=predict(h,t)
        a=(z[:,:,0]*r+z[:,:,1]*s)@W.T
        out[k]=(a.T,a.T-init)
    return out
def build(which,prior,size=32768):
    v=pool(which)
    p,mass,q=v['pars'],v['mass'],v['q']
    if prior=='scale':q=q+np.log(mass)-.5*((mass-150.)/30.)**2
    w=np.exp(q-logsumexp(q))
    seed=zlib.crc32(f'assembly_{which}_{prior}'.encode())
    rng=np.random.default_rng(seed)
    x=(rng.random()+np.arange(size))/size
    u=np.cumsum(w);ix=np.searchsorted(u/u[-1],x);rng.shuffle(ix)
    info=dict(key='w02',mode=which,prior=prior,seed=seed,ess=1./(w@w),peak=max(w),
              samples=size,nuse=len(w),distinct=len(np.unique(ix)))
    A=p[:,3:].reshape(-1,2,2)
    a=np.linalg.svd(A,compute_uv=False)[:,0];c=np.linalg.det(A)/a**2
    r=predict(p,np.array([0.]))[:,0];speed=predict(p,np.array([0.]),True)[:,0]
    pos=np.linalg.norm(r-[float(cat[k])for k in ('E','N')],axis=1)
    dif=np.linalg.norm(speed-[float(cat[k])for k in ('pmE','pmN')],axis=1)
    # Projected angular momentum is invariant between dates. It is
    # independent of the choice of the ascending node and the z-coordinate.
    area=r[:,1]*speed[:,0]-r[:,0]*speed[:,1]
    assert max(abs(area+np.linalg.det(A)*T*np.sqrt(1.-p[:,1]**2)/p[:,0]))<1.e-5
    named=dict(period=p[:,0],mass=mass,e=p[:,1],inclination=np.degrees(np.arccos(-c)),
         sep=np.linalg.norm(r,axis=1),theta=angular(r),east=r[:,0],north=r[:,1],
         pmE=speed[:,0],pmN=speed[:,1],area=area,errPos=pos,errMu=dif,chi=v['chi'],
         pericentre=a/pi*(1.-p[:,1]),alpha=a,semimajor=a/pi)
    area0=float(cat['N'])*float(cat['pmE'])-float(cat['E'])*float(cat['pmN'])
    info.update(areaGaia=area0,pLower=w@(area<area0),pPM2=w@(dif<2.),
            pPos5=w@(pos<5.),pHeavy=w@(mass>160.),pLong=w@(p[:,0]>500.))
    for k,z in named.items():qstats(info,k,z,w)
    H=p[ix];J0=mass[ix]
    # Only a timing proxy. The second environment solution has no
    # public per-CCD sequence to use as its actual weights or times.
    probs=np.full(size,1./size)
    for k,(a,b) in project(H).items():
        for label,s in zip(('E','N','PME','PMN','pi'),b):qstats(info,k+'_bias'+label,s,probs)
        qstats(info,k+'_pmE',a[2],probs);qstats(info,k+'_pmN',a[3],probs)
        j=a[1]*a[2]-a[0]*a[3]
        qstats(info,k+'_area',j,probs)
        info[k+'_pLower']=probs@(j<area0)
    save(OUT/f'check_{which}_{prior}.csv',[info])
    np.savez_compressed(BASE/f'pool_{which}_{prior}.npz',pars=H,mass=J0,origin=v['rep'][ix],row=ix)
    epoch=[]
    for y in (2001.,2002.,2004.,2013.,2014.,2017.5,2024.,2027.,2028.,2029.,2030.,2032.,2035.,2040.):
        E,N=predict(H,np.array([y-2017.5]))[:,0].T
        U,V=predict(H,np.array([y-2017.5]),True)[:,0].T
        a=angular(np.c_[E,N]);centre=np.degrees(np.angle(np.mean(np.exp(1j*np.radians(a)))))%360.
        q=dict(key='w02',mode=which,prior=prior,year=y)
        for k,x in [('E',E),('N',N),('sep',np.hypot(E,N)),('pa',centre+((a-centre+180.)%360.)-180.),
              ('pmE',U),('pmN',V),('speed',np.hypot(U,V))]:qstats(q,k,x,probs)
        epoch.append(q)
    save(OUT/f'forecast_{which}_{prior}.csv',epoch)
    print(which,prior,info['ess'],info['pmE50'],info['areaGaia'],info['area50'],info['agis_biasPME50'],info['agis_pLower'],flush=True)
if __name__=='__main__':
    key=sys.argv[1].split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    for prior in ('log','scale'):build(key,prior)
