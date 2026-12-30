"""Resolve Ba and Bb in addition to any circumbinary object.
These are feasibility tests of representative osculating solutions, not an
extra likelihood from the same spectroscopic orbit. Use the published steady
inner shape and period at the reference epoch, and each sampled binary mass.
"""
from dynamics import *
from gl229_rv import readpair,setup,likelihood
from gl229_forecast import teval
K='42581';pbin=12.1346;f=.470;epoch=60304.17635003472
def phase(p):return np.array([p.x,p.y,p.z,p.vx,p.vy,p.vz])
def split_at_epoch(m,x,h,eps=1.e-9):
    s,_,_=initialize(m,x,h,eps)
    s.integrate((epoch-m.t0)/YR)
    s.t=0.
    original=s.particles['B']
    m=original.m;pos=phase(original)
    a=(m*(pbin/YR)**2)**(1./3.)
    o=np.r_[a,.2317,np.deg2rad([31.8,2.3,211.]),-TAU*.0716]
    diff=state(o,m,1.,0.)[[0,1,4,2,3,5]]
    ba=pos-f*diff;bb=pos+(1.-f)*diff
    original.m=m*(1.-f)
    original.x,original.y,original.z,original.vx,original.vy,original.vz=ba
    s.add(m=m*f,x=bb[0],y=bb[1],z=bb[2],vx=bb[3],vy=bb[4],vz=bb[5],hash='Bb')
    s.move_to_com()
    # Reset the integrator's state after splitting the point mass.
    s.reset_integrator();s.integrator='ias15';s.ri_ias15.epsilon=eps
    assert np.max(abs((1-f)*phase(s.particles['B'])+f*phase(s.particles['Bb'])-pos))<1.e-8
    s.dt=.015*pbin/YR
    return s,m,o
def one(m,x,h,duration,eps=1.e-9):
    single,_,_=initialize(m,x,h,eps)
    s,mb,o=split_at_epoch(m,x,h,eps);energy=s.energy()
    u=s.particles['B'];v=s.particles['Bb'];it=h.find('B')
    child=s.particles['B'+str(it)] if it>=0 else None
    def elements(r,mass):
        R=r[:3];V=r[3:];b=np.linalg.norm(R)
        a=1./(2./b-(V@V)/(TAU*TAU*mass))
        e=(1.-b/a)**2+(R@V)**2/(TAU*TAU*mass*a)
        return a,np.sqrt(max(0,e))
    def orbits():
        a,e=elements(phase(v)-phase(u),mb)
        if child is None:return a,e,np.nan,np.nan
        c,z=elements(phase(child)-((1.-f)*phase(u)+f*phase(v)),child.m+mb)
        return a,e,c,z
    a0,e0,c0,z0=orbits()
    row=dict(a_inner=a0,a_obj=c0,ratio=c0*(1.-z0)/a0,mb_pair=mb*MJ)
    maxa=0.;maxc=0.;peak=e0;mini=a0*(1.-e0);qmin=np.inf
    why='';s.exit_min_distance=.001;s.exit_max_distance=2000.
    checkpoints=np.r_[readpair()[0],teval]
    diff=[];cm=[]
    try:
        for t in np.r_[(checkpoints-epoch)/YR,np.linspace(.95,duration,320)]:
            s.integrate(t)
            a,e,c,z=orbits()
            maxa=max(maxa,abs(a/a0-1.));maxc=max(maxc,abs(c/c0-1.));peak=max(peak,e);mini=min(mini,a*(1.-e))
            if child is not None:qmin=min(qmin,c*(1.-z)/a0)
            if a<=0. or e>=1. or maxa>.25:why='binary';break
            if child is not None and (c<=0. or z>=1. or maxc>.50):why='companion';break
            if mini<.001:why='inner contact';break
            if t<.90:
                fac=AU/(86400.*YR)
                single.integrate(t+(epoch-m.t0)/YR)
                rel=state(o,mb,1.,t*YR)[-1]
                diff.append((v.vz-u.vz-rel)*fac)
                cm.append(((1.-f)*u.vz+f*v.vz-single.particles['B'].vz)*fac)
    except (rebound.Encounter,rebound.Escape) as e:why=type(e).__name__
    row.update(survived=int(not why),event=why,years=s.t,drift_a=maxa,drift_c=maxc,peak_e=peak,
        minperi=mini,obj_peri=qmin,err_energy=abs(s.energy()/energy-1.))
    if len(diff)==len(checkpoints):
        row.update(relative_ptp=np.ptp(diff),common_ptp=np.ptp(cm),short_rel=np.ptp(diff[:7]),
                   short_common=np.ptp(cm[:7]),rel_1=diff[-2],rel_2=diff[-1],com_1=cm[-2],com_2=cm[-1])
    return row
def main(task,n=64,duration=75):
    m=Model(K);rep,idx=divmod(task,6);j=[0,2,2,3,2,3][idx];h=HOSTS[j];seed=313455+task
    rng=np.random.default_rng(seed)
    path,info=list(list_results(K,j,['added']))[rep]
    with np.load(path) as src:
        pp=probability(src['lw'])
        sel=resamp(pp,16384,rng);X=src['x'][sel];M=src['meta'][sel]
    z=setup()
    t=readpair()[0]
    vel=np.vstack([predict(m,X[i:i+640],h,t)[2][:,:,2] for i in range(0,len(X),640)])
    vel-=vel.mean(axis=1,keepdims=True)
    L=np.concatenate([logsumexp(likelihood(a,z),axis=1) for a in np.array_split(vel,64)])-logsumexp(z[5])
    group=['null','baseline','updated','updated','compact','baseline'][idx]
    w=probability(L) if group=='updated' else np.ones(len(L))/len(L)
    if group=='compact':
        a=M[:,8];w*=a<165.
    ix=resamp(w,n,rng)
    rows=[]
    for i,s in enumerate(ix):
        a=one(m,X[s],h,duration)
        r=dict(task=task,model=j,group=group,rep=rep,seed=seed,row=i,index=sel[s],period=M[s,8+3*h.index('B')] if j else '',
            mass=M[s,9+3*h.index('B')] if j else '',ln_gain=L[s],**a)
        if i==0:
            b=one(m,X[s],h,duration,1.e-11)
            r.update(alt_stability=b['survived'],test_rel=abs(b.get('relative_ptp',0.)-a.get('relative_ptp',0.)),
                     test_com=abs(b.get('common_ptp',0.)-a.get('common_ptp',0.)))
            print(r,flush=True)
        rows.append(r)
    write('gl_physical_%02d'%task,rows)
    print(task,len(rows),sum(r['survived'] for r in rows))
if __name__=='__main__':main(*map(int,sys.argv[1:]))

