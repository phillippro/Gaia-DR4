"""Forecast using paired visits. Uses no post-selection on the observed candidate phase."""
from hd import *
def pilot(rr):
    t=times(rr)
    v=(t-np.mean(t))/365.25
    w=v/(v@v)
    out=[]
    for job in jobs:
        y=np.stack([get_pred(x,job,1)[0] for x in t])
        for code,pos,s in [('BA',y[:,:2],60.),('cA',y[:,2:],100.),('Bc',y[:,:2]-y[:,2:],np.hypot(60,100))]:
            de,dn=pos[-1]-pos[0]
            pm=w@pos
            out.append(dict(job=job,series=code,span_days=fmt(np.ptp(t)),delta_e_mas=fmt(de,3),delta_n_mas=fmt(dn,3),
                  arc_mas=fmt(np.hypot(de,dn),3),mu_e=fmt(pm[0],4),mu_n=fmt(pm[1],4),
                  sigma_visit_uas=fmt(s),sigma_slope_masyr=fmt(s*np.linalg.norm(w)/1000.,3)))
    return out
def sample_orbit(rng,n,t,edge,stress):
    # Uniform phase, sky angle and either edge-on or isotropic inclination.
    # Longitude of ascending node drops out for the rotation-invariant noise.
    per=period if stress!='period'else rng.uniform(.90,1.10,(n,1))*period
    m=rng.uniform(-np.pi,np.pi,(n,1))+2.*np.pi*(t-t[0])/per
    ecc=rng.uniform(0.,.6,(n,1))if stress=='ecc'else 0.
    E=m.copy()
    for _ in range(8 if stress=='ecc'else 0):
        E-=(E-ecc*np.sin(E)-m)/(1.-ecc*np.cos(E))
    x=np.cos(E)-ecc
    y=np.sqrt(1-ecc**2)*np.sin(E)
    a=rng.uniform(0.,2.*np.pi,(n,1))
    c=np.cos(a);s=np.sin(a)
    inc=0 if edge else rng.uniform(-1.,1.,(n,1))
    return np.stack([(x*c-y*s)*(per/period)**(2/3),(x*s+y*c)*inc*(per/period)**(2/3)],axis=2)
def simulate(rr,name,orient,stress,model='quad',n=40000):
    t=times(rr)
    rng=np.random.default_rng(62244)
    # Compare three methods for the same observations. The first asks for a
    # periodic B-A residual. The second allows A to carry arbitrary periodic
    # motion, so tests B via B-c. Neither counts the data a second time.
    # The last compares restricted A-only and B-only models with equal
    # parameter counts. This is a likelihood diagnostic, not a Bayes factor.
    _,_,U,_=projector(t,model)
    dof=2*U.shape[1]
    cut=chi2.isf(.01,dof)
    orbit=sample_orbit(rng,n,t,orient=='edge',stress)
    T=(U.T@orbit).reshape(n,-1)*ref_wobble(.4)
    Z1=rng.normal(size=T.shape);Z2=rng.normal(size=T.shape)
    def sq(v):return np.einsum('ij,ij->i',v,v)
    out=[]
    for sb,sc,rho in [(60.,100.,0.),(60.,100.,.4),(60.,100.,-.3),(40.,60.,0.),(100.,150.,0.),(100.,225.,0.)]:
        for scenario in ['0','B','A']:
            if stress!='base'and scenario!='B':continue
            a=sb*Z1+(T if scenario!='0'else 0.)
            b=sc*(rho*Z1+np.sqrt(1-rho*rho)*Z2)+(T if scenario=='A'else 0.)
            d=a-b
            sa=sq(a)/sb**2
            Qbc=sq(d)/(sb**2+sc**2-2*rho*sc*sb)
            # After fitting arbitrary B, remaining c is pure noise under B.
            # After fitting arbitrary A, remaining B-c is pure noise under A.
            DlogL=(Qbc-sq(b)/sc**2)/2.
            p=np.mean(sa>cut);pp=np.mean(Qbc>cut)
            if scenario=='0':assert abs(p-.01)<.003 and abs(pp-.01)<.003
            if scenario=='A':assert abs(pp-.01)<.003
            out.append(dict(plan=name,orientation=orient,orbit=stress,trend=model,N=n,truth=scenario,
                     sigma_B=int(sb),sigma_c=int(sc),shared_rho=rho,BA_p=fmt(p,5),Bc_p=fmt(pp,5),
                     both=fmt(np.mean((sa>cut)&(Qbc>cut)),5),prefer_B=fmt(np.mean(DlogL>0),5),
                     logLR_B_A=fmt(np.median(DlogL),3)))
    return out
def execution(rr,name,n=4096):
    # Calculate expected edge-on recovery across a uniform random date inside
    # each available window, with 0-2 random losses, no refitting of dates.
    dates_map={r['mid_utc'][:10]:float(r['bjd_tdb'])-2400000.5 for r in read(O/'windows.csv')if r['target']=='HD'}
    rng=np.random.default_rng(20261230)
    TT=np.array([rng.choice([dates_map[d] for d in r['valid_mid_dates'].split()],n)for r in rr]).T
    assert np.all(np.diff(TT,axis=1)>0)
    masks=np.argsort(rng.random(TT.shape),axis=1)
    out=[]
    for loss in [0,1,2]:
        t=np.take_along_axis(TT,np.sort(masks[:,loss:],axis=1),axis=1)
        z=t-t.mean(axis=1)[:,None]
        u=z/365.25
        X=np.stack([np.ones_like(u),u,u*u],axis=2)
        X0=X.transpose(0,2,1)
        p=z*2*np.pi/period
        Y=np.stack([np.sin(p),np.cos(p)],axis=2)
        W=Y-X@np.linalg.solve(X0@X,X0@Y)
        a=np.linalg.eigvalsh(W.transpose(0,2,1)@W)
        c=np.cos(np.arange(32)*np.pi/32)**2
        S=a[:,0,None]*c+a[:,1,None]*(1.-c)
        prob=ncx2.sf(chi2.isf(.01,4),4,S*(ref_wobble(.4)/60.)**2).mean(axis=1)
        out.append(dict(plan=name,loss=loss,simulations=n,p05=fmt(np.quantile(prob,.05),4),mean=fmt(prob.mean(),4),p95=fmt(np.quantile(prob,.95),4)))
    return out
if __name__=='__main__':
    rows=read(O/'hd_visits.csv')
    d=pilot(rows[:4])
    save(O/'hd_pilot.csv',d)
    R=[];W=[]
    for name in ['paired','combined']:
        q=rows[4:]if name=='paired'else rows
        W+=execution(q,name)
        for orientation in ['edge','isotropic']:
            for stress in ['base','period','ecc']:
                R+=simulate(q,name,orientation,stress)
    save(O/'hd_mocks.csv',R)
    save(O/'hd_execution.csv',W)
    print(d[2],W[0],W[3])
