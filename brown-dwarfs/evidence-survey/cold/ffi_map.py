"""Independent time contrasts of the J1316 detector images.

The input to this stage is the archived image, not any one component's
reported flux. Fit the phases and two dip templates jointly at every
pixel with common time weights. Compress the residual time-block sums
for source localization. Separate 2-minute and full-frame results.
"""
from ffi_extract import *
from ffi_dv import TP,PER,T0,exposure
from ffi_pack import ephemeris,timing
from astropy.io import fits
from types import SimpleNamespace
NAMES={'rot':1.0302603352086,'fast':.26681877991595415,'ztf':.545861608711826}
PHASE={'rot':-.277,'fast':.329,'ztf':0.}
MAP=OUT/'mapping'
def directory():
    return {(r['key'],int(r['sector'])):r for file in OUT.glob('pixels_w33_*.csv') for r in rd(file)}
def observe(root,sec,mode,eph):
    tag='w33_'+str(sec)
    with np.load(WORK/f'scene_{tag}.npz')as z:
        flux=z['flux'];stars=z['stars'];pos=z['pos'];shape=z['shape'];C=int(z['cidx'])
    with np.load(OUT/'w33_response.npz')as z:prf=z[str(sec)]
    cat=[r for r in rd(OUT/'w33_source_map.csv')if int(r['sector'])==sec and r['role']!='A2'
         and max(abs(float(r[k])-5.)for k in ('x','y'))<7.7]
    assert len(cat)==len(pos)
    D=next(i for i,r in enumerate(cat)if r['source_id']=='1566378769035512064')
    assert all(i in stars for i in (0,1,C,D))
    if mode=='TP':
        meta=directory()['w33',sec]
        with np.load(TP/f'flux_{tag}.npz')as z:
            t=z['t'];dt=float(z['dt']);idx=z['idx'];loc=z['pos'];H=z['H'];sig=z['sigma'];ap=z['ap']
            G=z['profile'];raw=z['f'];live=[i for i in stars if G[:,i].sum()>.085]
            assert len(live)==int(z['nlive'])
            # The saved TP columns end in background, two spatial
            # slopes, x and y pointing changes and residual scatter.
            pars=raw[:,[12,13,9,10,11,14]];posc=raw[:,7:9]
        with fits.open(root/meta['name'])as z:
            h=z[1].data
            assert np.all(t==h['TIME'][idx])
            y=h['FLUX'][idx].reshape(len(idx),121).astype(float)
        s=np.maximum(mad(pars),1.e-8)
        keep=np.isfinite(posc).all(1)&(np.max(abs(pars-np.median(pars,0))/s,axis=1)<9.)
        keep&=np.hypot(pars[:,0],pars[:,1])<.19
        slopes=np.c_[posc,pars[:,:5]]
        assert np.max(abs(y[:,ap].sum(axis=1)-raw[:,4]))<.001
        ref=raw[:,3]
    else:
        tt,dt,_=timing('w33',sec,eph)
        t=tt[:,0]
        with np.load(OUT/f'{tag}.npz')as z:y=z['y'].reshape(len(t),121).astype(float)
        with np.load(WORK/f'flux_{tag}_full.npz')as z:
            keep=z['keep'];pars=z['p'];H=z['H'];sig=z['s'];live=stars
            slopes=pars[:,:5];ref=z['y'][:,0]+z['y'][:,2]
        loc=pos;ap=np.zeros(121,bool)
    # Exclude extremely bright or displaced frames. Avoid clipping
    # negative excursions on B. Exclude the resolved S15 flare.
    high=(ref-np.median(ref[keep]))>7.5*mad(ref[keep])
    quiet=~((t>T0+.037)&(t<T0+.112))
    keep&=(~high)&quiet
    assert np.all(np.isfinite(y[keep])) and np.all(np.isfinite(slopes[keep]))
    assert np.sum(keep)>.5*len(t)
    live=list(live);m=len(live)
    # Some full-frame reference stars can be outside the TP stamp.
    # Candidate D must be inside any stamp on which we test D.
    assert all(i in live for i in (0,1,C,D))
    idx=[live.index(i)for i in (0,1,C,D)]
    others=[i for i in range(m)if i not in idx]
    assert H.shape[1]==m+8
    q=SimpleNamespace(t=t[keep],dt=dt,n=len(t),z=slopes[keep],y=y[keep],sigma=sig,
                      H=H[:,idx+others+list(range(m,m+8))],sources=m,pos=loc[[0,1,C,D]],
                      flux=flux[[0,1,C,D]],ap=ap,prf=prf,shape=shape)
    return q
def model(q,scheme):
    t=q.t;dt=q.dt;n=len(t)
    # Per-sector signal coefficients. The higher harmonics are
    # nuisance terms. All trials have been specified before this fit.
    v=(t-t.min())/np.ptp(t)
    X=[np.ones(n),v,v*v,v**3]
    for j in np.flatnonzero(np.diff(t)>.42):
        if j>24 and j<n-25:X.append((t>t[j]).astype(float))
    if scheme in ('motion','slow','fast'):
        z=q.z;z=(z-np.median(z,0))/np.maximum(1.e-8,mad(z))
        X.extend(z.T)
        X.extend([z[:,0]**2,z[:,1]**2,z[:,0]*z[:,1]])
    if scheme in ('slow','fast'):
        hours=2.4 if scheme=='slow'else 1.35
        X.extend([np.maximum(0.,v-a)**3 for a in np.arange(hours,np.ptp(t)-.4,hours)/np.ptp(t)])
    Z=[];tags=[]
    for name,p in NAMES.items():
        a=2.*np.pi*((t-2500.)/p-PHASE[name])
        for h in range(1,5 if name=='rot'else 2):
            for j,f in enumerate((np.cos,np.sin)):
                y=f(a*h)*np.sinc(dt*h/p)
                if h==1:tags.append(name+str(j));Z.append(y)
                else:X.append(y)
    p=14.32655645580973;day=1721.735486794152;width=.15187162320646355
    phase=lambda p,e:((t-e+p/2.)%p)-p/2.
    u=phase(p,day)
    box=(np.minimum(u+dt/2.,width/2.)-np.maximum(u-dt/2.,-width/2.))/dt
    wave=np.clip(box,0.,1.)
    other=exposure(phase(PER,T0),dt)
    for name,z in [('box',wave),('tce',other)]:
        if (z@z)>1.:tags.append(name);Z.append(-z)
    M=np.column_stack(X)
    Q,R,idx=qr(M/np.maximum(np.linalg.norm(M,axis=0),1.e-10),pivoting=True,mode='economic')
    Q=Q[:,abs(R.diagonal())>2.e-8]
    S=np.column_stack(Z);B=S-Q@(Q.T@S)
    cov=np.linalg.inv(B.T@B);W=cov@B.T
    assert max(abs((W@S-np.eye(len(W))).ravel()))<1.e-5
    Y=q.y-np.median(q.y,axis=0)
    amp=W@Y;res=Y-S@amp;res-=Q@(Q.T@res)
    assert np.max(abs(W@res))<1.e-6
    good=len(q.t)/q.n
    L=np.c_[Q,np.linalg.qr(B,mode='reduced')[0]]
    # HC2 correction to the block scores. The same block multipliers
    # apply to every pixel and both quadratures of a periodic signal.
    leverage=(L*L).sum(1)
    res/=np.sqrt(np.maximum(1.-leverage,.15))[:,None]
    out=dict(amplitude=amp,tcov=cov,labels=np.array(tags),prf=q.prf,H=q.H,sigma=q.sigma,nsource=q.sources,
             position=q.pos,flux=q.flux,shape=q.shape,ap=q.ap)
    for width,group in ((.45,'short'),(2.,'long')):
        bucket=np.floor((t-t.min())/width+.5).astype(int)
        starts=np.flatnonzero(np.diff(bucket,prepend=-1))
        out[group]=np.stack([np.add.reduceat(r[:,None]*res,starts,axis=0)for r in W])
    meta=dict(n=q.n,good=len(t),use=good,columns=Q.shape[1],signals=len(tags),raw=mad(Y).mean(),
          projection=np.max(abs(W@Q)),test=np.max(abs(W@S-np.eye(len(W)))),min_time=t.min(),max_time=t.max(),
          max_leverage=max(leverage),box_steps=sum(wave),tce_steps=sum(other),short=len(out['short'][0]),long=len(out['long'][0]))
    return meta,out
def main(root):
    MAP.mkdir(exist_ok=True)
    eph=ephemeris();u=[]
    for s in [15,22,48,49,75,76]:
        for mode in (['FFI']if s in (48,49)else ['FFI','TP']):
            q=observe(root,s,mode,eph)
            for proc in ('minimal','motion','slow','fast'):
                m,v=model(q,proc)
                np.savez_compressed(MAP/f'contrasts_{s}_{mode}_{proc}.npz',**v)
                u.append(dict(sector=s,source=mode,method=proc,**m))
            print(mode,s,q.n,len(q.t),m['box_steps'],m['tce_steps'],flush=True)
    save(MAP/'models.csv',u)
if __name__=='__main__':main(Path(sys.argv[1]))
