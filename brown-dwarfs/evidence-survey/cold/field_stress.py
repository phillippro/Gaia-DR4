"""Independent field checks. No comparison star is selected on astrometry.
For the primary stellar velocity experiment transplant just the angular orbit.
The radial parameters and projected axis are held fixed, leaving an isotropic
orientation. No reference star is fitted with a velocity or Hipparcos point.
"""
from near_fit import *
import rvfield as vf
def nss():
    src=defaultdict(set)
    for tab in ['two_body_orbit','multiple_orbits','acceleration_astro']:
        for r in rd(N/('matches_'+tab+'.csv')):
            src[r['source_id']].add(r['solution_type'])
    return {k:'+'.join(sorted(g))for k,g in src.items()}
def references(key):
    quality=nss()
    tracks={x['source_id']:x for x in rd(N/f'field_{key}.csv')if x['clock']=='main'}
    # A comparison star never contributes its own residual to the correction,
    # even when the reference star is itself the object under test.
    pool=[]
    for r in rd(N/f'innov_{key}.csv'):
        sid=r['source_id']
        if int(r['target']):continue
        v=tracks[sid]
        t,s,err,h=[float(r[x])for x in ['t','s','res0','h0']]
        var=(s**2+max(.015,float(v['plain']))**2)/h
        # Residuals after deleting each visit, evaluated on the omitted visit.
        pool.append((sid,t,err/h,var,sid not in quality))
    return tracks,pool,quality
def correction(pool,sid,t):
    keys=np.array([sid!=a[0]for a in pool])
    times=np.array([x[1]for x in pool]);v=np.array([x[2]for x in pool])
    var=np.array([x[3]for x in pool]);quiet=np.array([x[4]for x in pool])
    words=[]
    for d in t:
        select=keys&(abs(times-d)<240./86400.)
        if select.any():
            assert len(set(r[0]for r,on in zip(pool,select)if on))==select.sum()
        entry={}
        for sub,k in [(select,'all'),(select&quiet,'clean')]:
            r=v[sub];w=1./var[sub];s=np.sqrt(var[sub])
            entry['n_'+k]=len(r)
            if len(r)<2:
                entry['mean_'+k]=0.;entry['se_'+k]=0.;continue
            # Winsorisation at 3 formal predictive standard deviations.
            entry['mean_'+k]=np.clip(r,-3.*s,3.*s)@w/w.sum()
            entry['se_'+k]=1./np.sqrt(w.sum())
        words.append(entry)
    return words
def data_for(g,field):
    t,u,v,y,pf,c,s=np.array([[float(r[k]) for k in 't u v y pf colour scaled'.split()]for r in g]).T
    pi,rv=float(field['perspective_pi']),float(field['rv'])
    d=1.-rv*(t*86400./149597870.7)*(pi/1000.)/206264.806247
    A=np.c_[u,v,u*d*t/Y,v*d*t/Y,c,pf*d]
    y=y-A@np.linalg.lstsq(A,y,rcond=None)[0]
    B=.5*np.c_[u*(t/Y)**2,v*(t/Y)**2]
    return t,u,v,y,d,s,A,B
class Contrast:
    def __init__(self,A,D,y,C):
        U=np.linalg.qr(A,mode='complete')[0][:,A.shape[1]:]
        h,V=np.linalg.eigh(U.T@C@U);assert h.min()>0.
        self.b=h;self.d=V.T@(U.T@D);self.r=(y@U)@V
        self.n=len(h)
    def common(self,sigma):
        # Proper Gaussian coefficients in mas.
        return self.b,np.linalg.eigh(np.diag(self.b)+sigma**2*self.d@self.d.T)
    def direct(self,sigma,floor,steps=128):
        j,lw=grid(steps)
        h,(g,W)=self.common(sigma)
        z=[]
        for e,q in [(h,self.r),(g,self.r@W)]:
            v=e[None,:]+floor**2+j[:,None]
            ell=-.5*(np.log(v)+q[None,:]**2/v).sum(1)
            z.append(logsumexp(lw+ell))
        return z[1]-z[0]
    def fixed(self,coefs,floor,steps):
        tau,weight=grid(steps)
        var=self.b[None,:]+floor**2+tau[:,None]
        base=weight-.5*(np.log(var)+self.r[None,:]**2/var).sum(1)
        sel=slice(None)
        ivar=1./var[sel]
        unit=ivar@(self.r[:,None]*self.d)
        neg=.5*ivar@(self.d[:,:,None]*self.d[:,None,:]).reshape(self.n,-1)
        ell=base[sel]-logsumexp(base)
        sums=[]
        for j in range(0,len(coefs),1024):
            a=coefs[j:j+1024]
            v=a@unit.T-(a[:,:,None]*a[:,None,:]).reshape(len(a),-1)@neg.T
            sums.append(logsumexp(v+ell,axis=1))
        return np.concatenate(sums)
    def check(self,q,floor,n):
        j,w=grid(n);var=self.b[None,:]+floor**2+j[:,None]
        def z(r):return logsumexp(w-.5*(np.log(var)+r[None,:]**2/var).sum(1))
        return max(abs(z(self.r-self.d@a)-z(self.r)-b) for a,b in zip(q,self.fixed(q,floor,n)))
@lru_cache(4)
def points(n,k,w,axis,tiles=False):
    cos,cw=np.polynomial.legendre.leggauss(n)
    if tiles:
        # Composite panels in 1-|cos(i)|. Retain both end caps.
        a,b=np.r_[0.,.8,1.-.2*.3**np.arange(1,10)],np.r_[.8,1.-.2*.3**np.arange(1,10),1.]
        h=.5*(b-a)
        xx=(.5*(a+b)[:,None]+h[:,None]*cos).ravel()
        ww=(h[:,None]*cw).ravel()
        cos=np.r_[-xx[::-1],xx];cw=np.r_[ww[::-1],ww];n=len(cos)
    c=np.repeat(cos,k);phi=T*np.tile((np.arange(k)+.5)/k,n)
    a=axis/np.sqrt(1.-c*c)
    x,y,u,v=np.cos(phi),np.sin(phi),np.cos(w),np.sin(w)
    z=a[:,None]*np.c_[x*u-c*y*v,-x*v-c*y*u,y*u+c*x*v,-y*v+c*x*u]
    assert abs(np.linalg.svd(z[::137].reshape(-1,2,2),compute_uv=False)[:,0]-a[::137]).max()<1.e-8
    return z,c,np.log(np.repeat(cw*.5/k,k))
def rv14(clock):
    import rvlong
    case='check'
    with np.load(vf.STORE/'orbit'/f'w14_{case}_0.npz')as a:
        p,e,t0,w,K=rvlong.Orb(vf.dataset('w14',case)).decode(a['z0'][None,:])[0]
    assert max(abs(float(clock['P'])*(1.-vf.LB)-p),abs(float(clock['e'])-e),abs(vf.tdb(float(clock['T']))-t0))<2.e-7
    # Same apparent size on the sky for every source, using a single
    # fiducial scale representative of the host. No fitted inclinations.
    return w,25.5*K*p*np.sqrt(1.-e*e)/(T*vf.V*1000.),K
def orientation(out,g,rv,floors):
    w,axis,K=rv
    out.update(omega=w,asini=axis,K=K)
    z,c,lw=points(96,192,w,axis)
    z0,c0,w0=points(52,104,w,axis)
    assert abs(logsumexp(lw))<1.e-10
    out['direct_check']=g.check(z[5000:5006],.025,128)
    assert out['direct_check']<2.e-7
    for f,tag in floors:
        a=g.fixed(z,f,128);v=logsumexp(lw+a)
        v0=logsumexp(w0+g.fixed(z0,f,80))
        track=c;wgt=lw;prior=abs(v-v0)
        out['basic'+tag]=v;out['initial'+tag]=prior
        refinements=0
        if prior>1.e-5 or v>5.:
            for steps,angles,jitter in [(18,160,136),(32,256,164),(52,384,196),(80,640,224),(116,960,272)]:
                zr,track,wgt=points(steps,angles,w,axis,True)
                assert abs(logsumexp(wgt))<1.e-9
                a=g.fixed(zr,f,jitter);v0=v;v=logsumexp(wgt+a)
                refinements+=1
                if refinements>=2 and abs(v-v0)<2.e-6:break
        out['levels'+tag]=refinements
        out['physical'+tag]=v;out['change'+tag]=abs(v-v0)
        out['mean_i'+tag]=np.degrees(np.arccos(-track))@np.exp(wgt+a-v)
        out['peak'+tag]=a.max()
def run(key,split=1,part=0):
    tracks,pool,types=references(key)
    clocks=[x for x in rd(N/'clocks.csv')if x['field']==key]
    main,=[x for x in clocks if x['clock']=='main']
    rv=rv14(main)if key=='w14'else None
    groups=defaultdict(list)
    for fn in ['unique','targets']:
        for x in rd(N/(fn+'.csv')):
            if x['field']==key and x['source_id']in tracks:groups[x['source_id']].append(x)
    summary=[];offsets=[]
    for idx,(src,data) in enumerate(sorted(groups.items())):
        if idx%split!=part:continue
        field=tracks[src];target=int(field['target'])
        info=dict(field=key,source_id=src,target=target,n=len(data),nss=types.get(src,''))
        data.sort(key=lambda x:float(x['t']))
        t,u,v,y,d,s,A,B=data_for(data,field)
        estimates=correction(pool,src,t)
        if target:
            offsets.extend([dict(**info,transit_id=q['transit_id'],t=q['t'],**e)for q,e in zip(data,estimates)])
        for c in clocks:
            width=float(c['width'])
            D=roll(t,c,d,u,v)
            H=A
            if c['condition']=='1':H=np.c_[H,roll(t,main,d,u,v)]
            if c['condition']=='2':H=np.c_[H,B]
            for variant in (['raw','all','clean','all_unc','clean_unc'] if target else ['raw','all']):
                off=er=np.zeros(len(t));size=-np.ones(len(t))
                if variant!='raw':
                    k=variant.split('_')[0]
                    off=np.array([x['mean_'+k]for x in estimates]);size=np.array([x['n_'+k]for x in estimates])
                    if variant.endswith('_unc'):er=np.array([x['se_'+k]for x in estimates])
                unc=s*s+er*er
                states=['original']
                if (key=='w14' and c['clock']=='main')or(key=='w13'and c['clock']=='secondary'):
                    states+=['free']
                    if target:states+=['loose','medium']
                for noise in states:
                    C=np.diag(unc);U=H
                    if noise=='free':U=np.c_[U,B]
                    if noise in ('loose','medium'):
                        C+=B@B.T*(.08 if noise=='loose'else .025)**2
                    g=Contrast(U,D,y-off,C)
                    q=dict(**info,clock=c['clock'],reduction=variant,curve=noise,offset_rms=np.sqrt(np.mean(off**2)),
                       pred_rms=np.sqrt(np.mean(er**2)),usable=sum(size>=2),minimum=size.min(),typical=np.median(size),
                       largest=max(abs(off)))
                    floors=[(.025,'025'),(.08,'080'),(.20,'200')]
                    for f,tag in floors:
                        q['Z'+tag]=g.direct(width,f,224)
                        if variant=='raw' and noise=='original':
                            original=field if c['clock']=='main'else next(r for r in rd(N/f'field_{key}.csv')if r['source_id']==src and r['clock']==c['clock'])
                            assert abs(q['Z'+tag]-float(original['Z'+tag]))<2.e-6
                    if rv is not None and c['clock']=='main':orientation(q,g,rv,floors)
                    summary.append(q)
    path=N if split==1 else N/'tiles'
    path.mkdir(exist_ok=True)
    lab=key+(''if split==1 else '_%02d'%part)
    save(path/('stress_'+lab+'.csv'),summary,list(dict.fromkeys(k for q in summary for k in q)))
    if offsets:save(path/('common_'+lab+'.csv'),offsets)
    print(key,len(summary),len(offsets),max(q.get('change025',0.)for q in summary),flush=True)
if __name__=='__main__':
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    n=int(sys.argv[2])if len(sys.argv)>2 else 1
    run(sys.argv[1].split(',')[i//n],n,i%n)
