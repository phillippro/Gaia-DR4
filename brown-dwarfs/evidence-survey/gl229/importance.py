"""Marginal evidence update for the resolved inner binary from the raw CP and RV data.
Monte Carlo on joint wide and inner parameters; includes a common zero-point test.
The numerator and denominator share the same conditional Ba-Bb priors. No
external pair mass prior. Divide by the stand-alone phase + RV evidence only
to set a common zero when comparing the different wide models.
"""
from resolve import *
joint=D.parent/'outputs'/'resolved'
plan=[(0,None),(2,None),(1,0),(3,2),(1,1),(3,3),(1,6),(3,8),(1,7),(3,9)]
def setup(j,part,rep,rng,n,p,proposal,photo):
    h=dy.HOSTS[j];sat=h.find('B')
    m=photo.m
    X,M,w,Z=distribution(j,part,rep)
    sel=dy.resamp(w,n,rng)
    x=X[sel].copy();mm=M[sel].copy()
    del X,M
    image=dy.predict(m,x,h,m.d['ti'])[0][:,:,:2].reshape(n,20)
    quick=dy.predict(m,x,h,tr)[2][:,:,2]
    wide=dy.predict(m,x[:,:m.nw],'',tr)[2][:,:,2]
    kepler=quick-wide
    total=mm[:,5];plx=mm[:,7]
    masses=total-(mm[:,9+3*sat] if sat>=0 else 0.)
    k=m.nw+7*len(h)
    if sat<0:
        return sel,x,mm,total,plx,masses,wide,quick,image,None,np.zeros((n,p.dim)),Z
    # One osculating set per wide posterior draw, at an epoch shared by the
    # N-body integrations. Using the wide elements at t_ref is a change of
    # mean anomaly only. Its conditional prior remains uniform.
    orbs=x[:,m.nw+7*sat:m.nw+7*sat+7]
    states=np.stack([snapshot(o,c,m.ref) for o,c in zip(orbs,total)])
    G=guide(p,proposal.center)
    translation=np.zeros((n,p.dim))
    for i,(c,t,v,vel) in enumerate(zip(masses,total,states,wide)):
        theta=proposal.center.copy()
        theta[6]=c
        ref=deterministic(p,theta)
        try:
            change=observed(p,theta,plx[i],t,v,vel)
        except (rebound.Encounter,rebound.Escape):continue
        delta=flatten(theta,change)-ref
        translation[i]=G@delta
    return sel,x,mm,total,plx,masses,wide,quick,image,states,translation,Z
def summary(kind,index,rep,seed,trial,base,Z,ratio,vals,derive=False):
    j,part=plan[index]
    rec=dict(mode=kind,index=index,model=j,partition=-1 if part is None else part,rep=rep,seed=seed,
             trial=trial,Zwide=Z,inner_ref=base,n=len(ratio))
    l=logsumexp(ratio);w=np.exp(ratio-l);a=l-np.log(len(ratio))
    rec.update(update=a,Znew=Z+a,finite=np.isfinite(ratio).sum(),ESS=1./(w@w),maxweight=w.max(),
               top10=np.sort(w)[-10:].sum(),ESS_outer=1./(np.bincount(vals['sel'],w)**2).sum())
    if derive:
        for key,y in vals.items():
            if key in ['sel','X','M','params','prob']:continue
            if not np.isfinite(y[w>0]).all():continue
            d=quant(y,w,[.05,.16,.50,.84,.95])
            for s,v in zip(['05','16','50','84','95'],d):rec[key+s]=v
        for k,low,high in [('period',0.,165.),('period',0.,100.),('m',1.,20.),('m',2.,20.),('qperi',0.,4.)]:
            if k in vals:rec[k+'_%g_%g'%(low,high)]=w@((vals[k]>=low)&(vals[k]<high))
    return rec
def run(kind,index,rep,sim=0,n=3072,repeat=4):
    t0=time.time()
    seed=98880+1000*sim+40000*['base','shared','vary','vary_shared','other','independent'].index(kind)+index*10+rep
    rng=np.random.default_rng(seed)
    p=prep(Phase(kind))
    m=dy.Model(K);photo=Photos(m,seed)
    j,part=plan[index];h=dy.HOSTS[j];sat=h.find('B')
    mix=Mixture(p,rng)
    print('proposal',kind,index,rep,seed,mix.verify(),time.time()-t0,flush=True)
    sel,X,M,tot,plx,mass,wide,quick,image,states,shift,Z=setup(j,part,rep,rng,n,p,mix,photo)
    k=m.nw+7*len(h)
    nd=n*repeat
    sub=np.repeat(np.arange(n),repeat)
    U,logq,component=mix.sample(mass[sub])
    if sat>=0:
        proposal=shift[sub]
        take=rng.random(nd)<.80
        U[take]+=proposal[take]
        logq=np.logaddexp(mix.density(U)+np.log(.20),mix.density(U-proposal)+np.log(.80))
    ok=((U>=0.)&(U<=1.)).all(1)
    print('generated',n,repeat,ok.sum(),'max P shift',np.max(abs(shift[:,0]))*p.scale[0],time.time()-t0,flush=True)
    tags=['primary','point_mass','propagate_phase','uncorrected','extra_scatter','without_cp_orbit_change','coherent_velocity']
    ratios={k:np.full(nd,-np.inf) for k in tags}
    params=np.full_like(U,np.nan)
    vels=np.full((nd,7),np.nan)
    details=np.full((nd,7),np.nan)
    corrections=np.full(nd,np.nan)
    for i in range(n):
        args=photo.base(X[i,k:],image[i])
        large=photo.delta((args[0]+1.5**2*np.eye(20),args[1],args[2]),np.zeros((1,20)))
        s=states[i] if sat>=0 else None
        for l in range(i*repeat,(i+1)*repeat):
            if not ok[l]:continue
            x=p.transform(U[l]);params[l]=x
            assert abs(x[6]-mass[i])<1.e-6
            try:z=observed(p,x,plx[i],tot[i],s,wide[i])
            except (rebound.Encounter,rebound.Escape):continue
            ke=orbit(x,p.allt,plx[i])
            q=(ke[:p.nt,:2],ke[p.nt:,2],quick[i])
            vel=z[2]
            vels[l]=vel
            cp,rv=p.components(x,*z)
            cp=-.5*cp.sum()
            kc,kr=p.components(x,*q)
            kc=-.5*kc.sum()
            cutoff=logq[l]+mix.norm
            random=photo.delta(args,photo.offsets(x,plx[i]))
            # Stress test even for satellites. Historical orbital phases
            # need not follow two-body back-propagation for a triple.
            coherent=photo.delta(args,photo.offsets(x,plx[i],False))
            corrections[l]=random
            ratios['primary'][l]=cp+rv-cutoff+random
            ratios['point_mass'][l]=kc+kr-cutoff+random
            ratios['propagate_phase'][l]=cp+rv-cutoff+coherent
            ratios['uncorrected'][l]=cp+rv-cutoff
            ratios['extra_scatter'][l]=cp+rv-cutoff+large
            ratios['without_cp_orbit_change'][l]=kc+rv-cutoff+random
            ratios['coherent_velocity'][l]=cp+kr-cutoff+random
            details[l]=np.ptp(vel),np.ptp(z[1]-q[1]),np.max(np.abs(z[0]-q[0])),cp-kc,rv-kr,random,coherent
        if i and i%1536==0:print(i,'time',round(time.time()-t0,1),flush=True)
    vals=dict(sel=sel[sub],star_mass=M[sub,4],total=tot[sub],pair=mass[sub],f=params[:,7],Jrv=params[:,10],
              innerP=params[:,0],Kratio=params[:,8],common=details[:,0],dV=details[:,1],dXY=details[:,2],
              dCP=details[:,3],dRV=details[:,4],dphot=details[:,5],dphase=details[:,6])
    if sat>=0:
        period=M[sub,8+sat*3]
        vals.update(m=tot[sub]-mass[sub],period=period,e=X[sub,m.nw+7*sat+2],
                    qperi=(period/params[:,0])**(2./3.)*(tot[sub]/mass[sub])**(1./3.)*(1.-X[sub,m.nw+7*sat+2]))
    rows=[summary(kind,index,rep,seed,t,mix.norm,Z,r,vals,t in ('primary','point_mass')) for t,r in ratios.items()]
    tag='res_%s_%02d_%d_%d'%(kind,index,rep,sim)
    joint.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(joint/(tag+'.npz'),**ratios,X=X,M=M,sel=sel,sub=sub,params=params,vels=vels,
                        details=details,component=component,correction=corrections,lc=logq)
    write(tag,rows)
    print('update',*[round(v['update'],4) for v in rows],'ESS',rows[0]['ESS'],rows[0]['maxweight'],time.time()-t0,flush=True)
def tasklist():
    return [(i,rep) for rep in (0,1,2) for i in range(10 if rep<2 else 2)]
if __name__=='__main__':
    kind=sys.argv[1];task=int(sys.argv[2])
    run(kind,*tasklist()[task],*map(int,sys.argv[3:]))

