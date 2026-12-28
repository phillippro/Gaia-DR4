"""Two separated-band searches for super-Earth mass companions plus Jupiter analogues."""
from injections import *
import pandas as pd
from functools import partial
from harmonics import harmonic_design
E=317.83
sdir=Path('four/se_cache')
bands=['compact','temperate','gap']
def target(sig,band):
    if sig.status not in ('K','C'):return False
    if 4<=sig.axis_med<8 and sig.mass_med<13:return True
    if sig.mass_med*E>=10:return False
    return ((band=='compact' and 1<=sig.per_med<100) or
        (band=='temperate' and sig.per_med>=100 and sig.axis_med<1) or
        (band=='gap' and 1<=sig.axis_med<4))
# Calibration: first 199 null and first 199 outer-only. Tests disjoint.
truth=np.repeat([0,1,2,3],[349,180,349,180])
def mk(x,band,rng):
    n=len(truth)
    gerr,gq,gz,gy=gaia(x)
    v=noise(x,x.zr,x.tr,rng,n)
    g=noise(x,gz,x.t[:x.ng],rng,n)
    h=noise(x,x.za[x.ng:-4],x.t[x.ng:-4],rng,n)
    y=np.vstack((g*gerr[:,None]/x.err[:x.ng,None],h,rng.normal(size=(4,n))))
    a0,a1={'compact':((x.M*(1/md.yr)**2)**(1/3),(x.M*(100/md.yr)**2)**(1/3)),
           'temperate':((x.M*(100/md.yr)**2)**(1/3),1.),'gap':(1.,4.)}[band]
    l=lambda lo,hi:np.exp(rng.uniform(np.log(lo),np.log(hi),n))
    aa=l(a0,a1);bb=l(4,8);ma=l(2/E,10/E);mb=l(.3,3)
    ea=rng.rayleigh(.08,n);eb=rng.beta(.867,3.03,n)
    for _ in range(100):
        bad=(eb>.75)|((truth==3)&((aa*(1+ea)>=bb*(1-eb))|((bb-aa)<np.sqrt(12)*((ma+mb)/(3*mj*x.M))**(1/3)*(aa+bb)/2)))
        if not bad.any():break
        aa[bad]=l(a0,a1)[bad];bb[bad]=l(4,8)[bad];ea[bad]=rng.rayleigh(.08,bad.sum());eb[bad]=rng.beta(.867,3.03,bad.sum())
        ma[bad]=l(2/E,10/E)[bad];mb[bad]=l(.3,3)[bad]
    assert not bad.any()
    ca=rng.uniform(-1,1,n);om=rng.uniform(0,2*pi,n);sa=np.sqrt(1-ca**2)
    d,phi=rng.rayleigh(np.deg2rad(3),n),rng.uniform(0,2*pi,n)
    cb=ca*np.cos(d)-sa*np.sin(d)*np.cos(phi)
    ob=om+np.arctan2(np.sin(d)*np.sin(phi),sa*np.cos(d)+ca*np.sin(d)*np.cos(phi))
    periods=[]
    for k,el in enumerate([(aa,ma,ea,ca,om),(bb,mb,eb,cb,ob)]):
        ix=np.where((truth&(k+1))>0)[0]
        a,m,e,c,O=[q[ix,None] for q in el];w,ph=rng.uniform(0,2*pi,(2,len(ix),1))
        mass=x.M+m/mj;p=np.sqrt(a**3/mass);alpha=a*(m/mj)/mass
        K=2*pi*AU*alpha*np.sqrt((1-c*c)/(1-e**2))/p
        tp=-p*ph/(2*pi)
        X,Z,_=orbit(x.t[None,:],p,e,w,tp)
        al=(((x.S*np.cos(O)+x.C*np.sin(O))*X+(-x.S*np.sin(O)+x.C*np.cos(O))*Z*c)*x.pl*alpha).T
        y[:,ix]+=al/x.err[:,None];g[:,ix]+=al[:x.ng]/gerr[:,None]
        v[:,ix]+=(K*orbit(x.tr[None,:],p,e,w,tp)[2]/x.er).T
        t=np.full(n+1,np.nan);t[ix+1]=p[:,0];periods.append(t)
    return periods,(gerr,gq),[np.c_[gy,g],np.c_[x.ya,y],np.c_[x.yrv,v]]
def grid(t,w,q,P,f):
    # Vectorized circular GLS via a regularized Gram-Schmidt basis.
    u=2*pi*t[None,:]*f[:,None]
    Z=np.stack([np.cos(u),np.sin(u)],axis=-1)
    D=(Z[:,:,:,None]*(P/w[:,None])[None,:,None,:]).reshape(len(f),len(t),-1)
    D=resid(q,D.transpose(1,0,2).reshape(len(t),-1)).reshape(len(t),len(f),-1).transpose(1,2,0)
    gram=D@D.transpose(0,2,1)
    gram+=np.eye(D.shape[1])[None,:,:]*np.maximum(1,np.max(gram,axis=(1,2)))[:,None,None]*1e-10
    # Modified Gram-Schmidt in low dimension.
    U=np.empty_like(D)
    for j in range(D.shape[1]):
        b=D[:,j].copy()
        for i in range(j):b-=(b*U[:,i]).sum(axis=1,keepdims=True)*U[:,i]
        U[:,j]=b/np.sqrt((b*b).sum(axis=1,keepdims=True)+gram[:,j,j,None]*1e-10)
    return np.ascontiguousarray(U,dtype='f4')
def maxgrid(defs,Y,f):
    best=np.zeros(Y[0].shape[1]);freq=best.copy()
    for fi in np.array_split(f,int(np.ceil(len(f)/384))):
        s=sum(power(grid(*dd,fi),y) for dd,y in zip(defs,Y))
        i=s.argmax(axis=0);p=s.max(axis=0);new=p>best
        best[new]=p[new];freq[new]=fi[i[new]]
    return np.array([1/freq,best])
def runband(x,band,rng):
    T,(ge,gq),Y=mk(x,band,rng)
    sg=np.c_[x.S,x.C]
    defs=[(x.t[:x.ng],ge,gq,sg[:x.ng]),(x.t,x.err,x.qa,sg),(x.tr,x.er,x.qr,np.ones((len(x.tr),1)))]
    f=np.linspace(np.sqrt(x.M/9**3),np.sqrt(x.M/3.6**3),48)
    D=[grid(*dd,f) for dd in defs]
    V=[np.ascontiguousarray(z,dtype='f4') for z in Y]
    P=[power(d,v) for d,v in zip(D,V)]
    null=[harmonic_design(*dd,f) for dd in defs]
    # Refit the first three harmonics before the inner search. The denominator
    # protects against long-period eccentric signals leaking through the window.
    PV=[resid(dd[2],v) for dd,v in zip(defs,V)]
    outer=[];left=[]
    for arm in [(0,),(1,),(0,2),(1,2)]:
        p=sum(P[k] for k in arm);ix=p.argmax(axis=0)
        s=p.max(axis=0);cut=np.partition(s[1:200],-2)[-2]
        outer.append([1/f[ix],s])
        after=[]
        for k in arm:
            H,nu=null[k]
            b=H[ix]
            pred=(b.transpose(0,2,1)@(b@PV[k].T[:,:,None]))[:,:,0].T
            residual=PV[k]-pred*(s>cut)
            dof=np.where(s>cut,nu[ix],len(residual)-defs[k][2].shape[1])
            scale=np.maximum(1,np.sqrt((residual**2).sum(axis=0)/dof))
            after.append((residual/scale).astype('f4'))
        left.append(after)
    if band=='gap':
        ff=np.linspace(np.sqrt(x.M/4**3),np.sqrt(x.M),280)
        inner=[maxgrid([defs[k] for k in arm],y,ff) for arm,y in zip([(0,),(1,),(0,2),(1,2)],left)]
    else:
        # Compact searches use Gaia for the inner signal in astrometry-only arms
        # and RV for the inner signal in RV arms. Both use their own B subtraction.
        lo,hi=((md.yr/100,md.yr) if band=='compact' else (np.sqrt(x.M),md.yr/100))
        inner=[]
        for k,t,groups in [(0,5.5,(0,1)),(2,max(4,np.ptp(x.tr)),(2,3))]:
            ff=np.linspace(lo,hi,1+int(np.ceil(3*(hi-lo)*t)))
            vv=np.concatenate([left[j][-1] if j>=2 else left[j][0][:x.ng]*x.err[:x.ng,None]/ge[:,None] if j==1 else left[j][0] for j in groups],axis=1)
            r=maxgrid([defs[k]],[np.ascontiguousarray(vv,dtype='f4')],ff)
            inner.extend(np.split(r,2,axis=1))
    return np.array(T),np.stack([np.array(inner),np.array(outer)],axis=1)
def worker(name):
    dest=sdir/(name+'.npz')
    if dest.exists():return
    out=[]
    for i,b in enumerate(bands):
        x=md.observations(name,selection=partial(target,band=b))
        out.append(runband(x,b,np.random.default_rng(5198307+10*int(x.row.hip)+i)))
    np.savez_compressed(dest,T=np.array([o[0] for o in out]),p=np.array([o[1] for o in out],dtype='f4'))
if __name__=='__main__':
    sdir.mkdir(exist_ok=True)
    names=md.load()
    start=time.time()
    with get_context('spawn').Pool(int(os.getenv('WORKERS','6')),initializer=init) as pool:
        for i,z in enumerate(pool.imap_unordered(worker,names,chunksize=1),1):
            if i==1 or i%10==0:print(i,round(time.time()-start,1),flush=True)
