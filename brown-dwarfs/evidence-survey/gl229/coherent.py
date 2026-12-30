"""Coherent historical images, all A data, true velocities and resolved
closure phases. The osculation epoch of the wide model and any A planet
are unchanged. At T0 we split the point B into two, and optionally add a
third, preserving mass, position and momentum. Integrate the entire system
both ways. Check the image-date approximation, the weak interaction with
A, and a short stability screen, without double counting any observation.
"""
from history import *
from scipy.special import logsumexp
from itertools import product
october=np.array([60584.38254057,60587.34674342])
def phase(p):return np.array([p.x,p.y,p.z,p.vx,p.vy,p.vz])
def compose(m,x,h,t,oo,eps=1.e-9):
    # x contains no extra B object. Attach the full B subsystem once,
    # retaining the actual state of the wide pair and the A subsystem.
    wide,_,_=dy.initialize(m,x,h,eps)
    wide.integrate((T0-m.t0)/YR)
    center=phase(wide.particles['B'])
    total=wide.particles['B'].m*MJ
    b=snapshot(oo,total,m.ref) if oo is not None else np.zeros(6)
    if oo is None:
        assert np.isclose(t[6],total)
        total=t[6]
    sysb=triple(t,total,b,eps)
    s=rebound.Simulation();s.G=TAU**2
    def add(p,v):
        s.add(m=p.m,x=v[0],y=v[1],z=v[2],vx=v[3],vy=v[4],vz=v[5])
    for p in list(sysb.particles):add(p,phase(p)+center)
    k=s.N;assert k==2+int(oo is not None)
    for j,p in enumerate(wide.particles):
        if j!=1:add(p,phase(p))
    assert s.N==k+1+len(h)
    assert abs(sum(p.m for p in s.particles)-sum(p.m for p in wide.particles))<1.e-10
    s.move_to_com();s.integrator='ias15';s.ri_ias15.epsilon=eps
    s.exit_min_distance=.00072;s.exit_max_distance=1000.
    s.dt=.015*t[0]/YR
    init=sum(p.m*phase(p) for p in list(s.particles)[:k])/(total/MJ)
    np.testing.assert_allclose(center,init,atol=2.e-8)
    return s,k
def elements(v,mass):
    r,u=v[:3],v[3:]
    R=np.linalg.norm(r);G=TAU**2*mass
    a=1./(2./R-u@u/G)
    e=np.sqrt(max(0.,(1.-R/a)**2+(r@u)**2/(G*a)))
    return a,e
def limits(s,k,f):
    a,b=s.particles[0],s.particles[1];m=a.m+b.m
    ra=phase(a);rb=phase(b)
    u,e=elements(rb-ra,m)
    if k==2:return u,e,1.,0.
    c=s.particles[2]
    h,y=elements(phase(c)-((1.-f)*ra+f*rb),m+c.m)
    return u,e,h,y
def observe(s,k,plx,f,times,years):
    init=limits(s,k,f)
    a0,e0,b0,w0=init
    note=dict(e0=e0,ai=a0,ac=b0,peri=b0*(1.-w0)/a0 if k==3 else np.nan,
              max_da=0.,max_dc=0.,peak_e=e0,min_peri=a0*(1.-e0),energy=0.,screen='')
    E=s.energy()
    n=len(times);ix=np.argsort(times)
    out=np.full((n,9),np.nan)
    for positive in [False,True]:
        ii=ix[times[ix]>=T0] if positive else ix[times[ix]<T0][::-1]
        g=s.copy();g.dt=abs(g.dt)*(1. if positive else -1.)
        a,b,A=g.particles[0],g.particles[1],g.particles[k]
        tseq=(times[ii]-T0)/YR
        T=years if positive else max(abs(tseq[-1]),.001)
        tests=np.linspace(0.,T,int(np.ceil(T*4.))+1)
        calendar=sorted([(abs(t),int(i)) for i,t in zip(ii,tseq)]+[(e,-1) for e in tests])
        try:
            for tm,j in calendar:
                g.integrate(float(tm if positive else -tm))
                if j>=0:
                    out[j]=[A.x*plx,A.y*plx,A.vz*fac,
                            ((1.-f)*a.x+f*b.x)*plx,((1.-f)*a.y+f*b.y)*plx,((1.-f)*a.vz+f*b.vz)*fac,
                            (b.x-a.x)*plx,(b.y-a.y)*plx,(b.vz-a.vz)*fac]
                    continue
                u,e,h,z=limits(g,k,f)
                note['energy']=max(note['energy'],abs(g.energy()/E-1.))
                note['max_da']=max(note['max_da'],abs(u/a0-1.))
                note['max_dc']=max(note['max_dc'],abs(h/b0-1.))
                note['peak_e']=max(note['peak_e'],e)
                note['min_peri']=min(note['min_peri'],u*(1.-e))
                why=''
                if u<=0. or e>=1. or note['max_da']>.25:why='pair'
                elif k==3 and (h<=0. or z>=1. or note['max_dc']>.50):why='third'
                elif note['min_peri']<.001:why='inner contact'
                if why:
                    note.update(screen=why,until=g.t)
                    return out,note
        except (rebound.Encounter,rebound.Escape) as e:
            note.update(screen=type(e).__name__,until=g.t)
            return out,note
    note['until']=years
    assert np.all(np.isfinite(out))
    return out,note
def runone(m,h,p,ph,d,i,old_img,sat,years,ep=1.e-9):
    x=d['X'][i];t=d['theta'][i];pl=d['plx'][i];f=t[7];total=d['total'][i]
    o=d['sat'][i] if sat else None
    k=m.nw+7*len(h);s,nb=compose(m,x,h,t,o,ep)
    obs=m.d
    # Use contemporaneous UTC/terrestrial dates for the same night. Image
    # date precision is one day; average over a common randomized Sobol net.
    times=[obs['tg'],obs['tr'],ph.date.ravel(),p.allt,october]
    split=np.cumsum(list(map(len,times)))[:-1]
    z,row=observe(s,nb,pl,f,np.concatenate(times),years)
    row.update(inner=t[0],total=total,binary=t[6],mass=total-t[6],f=f,J=t[10])
    if sat:row.update(period=np.exp(o[0]),ecc=o[2],cosi=o[3])
    if row['screen']:return row
    ag,ar,im,allp,oc=np.split(z,split)
    y=m.predict(x[:k],h)[0]
    w,_=m.whiten(x[k:])
    scan=(ag[:,:2]*obs['H'][:,:2]).sum(1)+pl*obs['pf']
    pred=np.r_[y[:20],scan,ar[:,2]]
    dA=w@(pred-y);diffA=-.5*(dA@dA)-dA@(w@(y-m.y))
    assert len(y)==len(pred)
    # Evaluate the coherent image likelihood at the actual observation
    # dates with the same integration over the three unknown flux ratios.
    pol=im.reshape(len(ph.date),10,9)
    C=matrices(ph,x[None],k)
    rel=pol[:,:,3:5]-pol[:,:,:2]
    delta=rel.reshape(len(pol),20)-ph.raw['xy']
    val=integrated(C,delta[None],pol[None,:,:,6:8],t[None])[0]
    variant=val-d['logold'][i]-old_img
    ref=inner(t[None],np.array([pl]),ph.date[None])
    approx=(d['im0'][i]+d['cb'][i]-ph.raw['xy'])[None]
    naive=integrated(C,approx,ref,t[None])[0]
    # A single-photocentre, phase-free likelihood is not reused here.
    xy=allp[:p.nt,6:8];vr=allp[p.nt:,8];vc=allp[p.nt:,5]
    c1,r1=p.components(t,xy,vr,vc)
    a0,v0,g0=observed(p,t,pl,total,snapshot(o,total,m.ref) if sat else None,d['wide'][i])
    np.testing.assert_allclose(v0,d['relative'][i],atol=1.e-4)
    c0,r0=p.components(t,a0,v0,g0)
    dcp=-.5*(c1-c0).sum();drv=r1-r0
    shift=np.max(np.abs(xy-a0))
    # October velocities are predictions, never fitted as precise new data.
    q,sd=velocity(t[None],vr[None],vc[None],p.shared,getattr(p,'retain',None),pred=True)
    row.update(delta_A=diffA,norm_A=np.linalg.norm(dA),dscan=np.max(abs(pred[m.acol]-y[m.acol])),
         maxrv=np.max(abs(pred[m.rcol]-y[m.rcol])),delta_im=variant,im_approx=naive-d['logold'][i]-old_img,
         dimage=np.max(abs(delta-approx)),innerxy=np.max(np.abs(pol[:,:,6:8]-ref[0])),
         delta_cp=dcp,delta_rv=drv,delta_total=diffA+variant+dcp+drv,
         dxy=shift,dv=np.max(abs(vr-v0)),dc=np.max(abs(vc-g0)),
         oct1_rel=oc[0,8],oct4_rel=oc[1,8],oct1_common=oc[0,5]+q[0],oct4_common=oc[1,5]+q[0],
         oct_delta=oc[1,5]-oc[0,5],oct_offset_sigma=np.sqrt(sd[0]))
    return row
def batch(kind,mode,rep,sat,it,n=128,batch=0,years=75):
    start=time.time();tag=name(kind,mode,rep,sat,it)
    ref,d=readpair(tag)
    with np.load(saved/('hist_'+tag+'.npz')) as f:
        orig=f['idx'];main=f['main'];w=dy.probability(main)
    seed=int(ref['seed'])+41035+batch*10000000
    rng=np.random.default_rng(seed);sel=dy.resamp(w,n,rng);index=orig[sel]
    m=dy.Model(K);p=model(kind);ph=Photos(m,seed,5)
    h=dy.HOSTS[int(ref['j'])]
    table=[]
    for l,(r,i) in enumerate(zip(sel,index)):
        old=main[r]-d['primary'][i]+d['info'][i,0]
        row=dict(kind=kind,mode=mode,rep=rep,sat=sat,it=it,tag=tag,batch=batch,seed=seed,idx=i,wide=d['sel'][i],sample=l)
        # Randomly shift the 32-point date quadrature for each draw.
        ph.date=ph.ti+((ph.date-ph.ti+.5+rng.random(10))%1.)-.5
        v=runone(m,h,p,ph,d,i,old,sat,years)
        if l<max(1,n//48):
            z=runone(m,h,p,ph,d,i,old,sat,years,1.e-11)
            row['other']=z['screen'] or 'ok'
            if not (v['screen'] or z['screen']):
                row['dl']=abs(v['delta_total']-z['delta_total'])
                row['oct_error']=abs(v['oct1_rel']-z['oct1_rel'])
        row.update(v);table.append(row)
        if l%16==0:print(tag,l,row.get('delta_total'),time.time()-start,flush=True)
    write('coherent_'+tag+'_'+str(batch),table)
    valid=[r['delta_total'] for r in table if not r['screen']]
    print(tag,len(valid),n,logsumexp(valid)-np.log(n),time.time()-start,flush=True)
if __name__=='__main__':
    batch(sys.argv[1],*map(int,sys.argv[2:]))
