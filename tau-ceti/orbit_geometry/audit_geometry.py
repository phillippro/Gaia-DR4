"""Reconstruct sky tracks without the two rotations used by the bound."""
from envelope import *
import os
from scipy.optimize import differential_evolution
def direct(d,P,alpha,inc,Omega,u):
    """Circular sky positions from the two orbital basis vectors, in radians."""
    E,N=d.east.values,d.north.values
    epoch=d.year_offset.values*365.25
    # One AL projection per visit. The major axis points east of north.
    x=np.atleast_1d(Omega)[...,None]
    minor=(E*np.cos(x)-N*np.sin(x))*np.cos(np.atleast_1d(inc))[...,None]
    major=E*np.sin(x)+N*np.cos(x)
    t=np.atleast_1d(u)[...,None]+(2*np.pi/np.atleast_1d(P))[...,None]*epoch
    return alpha*(major*np.cos(t)+minor*np.sin(t))

def objective(d,L,y,a,P,sign):
    def cost(z):
        day=P if P is not None else z[3]
        # Near face-on only the combined longitude is identifiable.
        k,o,longitude=z[:3]
        u=sign*(longitude-o)
        b=np.arcsin(np.clip(day*k*KFACTOR/a,0,1))
        t=direct(d,day,a,b if sign>0 else np.pi-b,o,u)[0]
        return rms(y-L@t)
    return cost

def run():
    d,c=get()
    w=read('witnesses')
    b=read('bounds')
    assert len(w)==len(b)==288
    key=['tag','alpha','K_limit','half_width']
    assert not w.duplicated(key).any() and not b.duplicated(key).any()
    b=b.merge(w,on=key,validate='one_to_one')
    L={name:operator(d,name) for name in c.nuisance.unique()}
    index=c.set_index('tag').nuisance
    out=[]; stats=[]
    rng=np.random.default_rng(2026122603)
    n=192
    for j,r in enumerate(b.itertuples()):
        T=L[index[r.tag]]
        resid=d[r.tag+'_held'].values
        check(rms(resid),r.reference)
        check([r.rms,r.period,r.K],[r.upper,r.day_example,r.K_example])
        check(rms(resid-T@direct(d,r.period,r.alpha,*np.deg2rad([r.i_deg,r.node_deg,r.u_deg]))[0]),r.upper)
        assert r.lower<=r.upper and r.K<=r.K_limit+1e-6
        P=DAYS+rng.uniform(-r.half_width,r.half_width,n)
        peak=2*np.pi*(AU*r.alpha/(PLX*1000.))/(P*86400)
        i=np.arcsin(np.minimum(1,r.K_limit/peak)*rng.uniform(size=n))
        i=np.where(rng.random(n)<.5,i,np.pi-i)
        orb=direct(d,P,r.alpha,i,*rng.uniform(-np.pi,np.pi,(2,n)))
        scores=np.sqrt(((resid-orb@T.T)**2).mean(1))
        assert scores.min()>=r.lower-1e-7
        stats.append(dict(tag=r.tag,alpha=r.alpha,K_limit=r.K_limit,half_width=r.half_width,n=n,
                     low=r.lower,random_min=scores.min(),example=r.upper))
        if not (r.tag in TAGS and r.K_limit==5 and r.half_width in (0.,11.6)):continue
        # Start from an independent random population. Never seed with the example.
        bounds=[(0,5.),(0,2*np.pi),(0,2*np.pi)]
        if r.half_width>0:bounds.append((DAYS-r.half_width,DAYS+r.half_width))
        best=None
        for sign in (1,-1):
            cost=objective(d,T,resid,r.alpha,None if r.half_width else DAYS,sign)
            q=differential_evolution(cost,bounds,popsize=13,maxiter=200,tol=1.e-10,
                                     seed=231226+j*2+sign,polish=True)
            if best is None or q.fun<best.fun:best=q;dr=sign
        day=best.x[-1] if r.half_width else DAYS
        k,o,longitude=best.x[:3]
        u=(dr*(longitude-o))%(2*np.pi)
        i=np.arcsin(k*KFACTOR*day/r.alpha)
        out.append(dict(tag=r.tag,alpha=r.alpha,half_width=r.half_width,lower=r.lower,upper=r.upper,
              numeric=best.fun,days=day,K=k,i_deg=np.rad2deg(i if dr>0 else np.pi-i),
              node_deg=np.rad2deg(o),u_deg=np.rad2deg(u),success=best.success))
        print(r.tag,r.alpha,r.half_width,'numeric',round(best.fun,6),'enclosure',round(r.lower,6),round(r.upper,6))
        assert best.fun>=r.lower-1e-6 and best.fun<=r.upper+.001
    save('random_tests',stats)
    save('optimizer',out)
    print(len(stats)*n,'random tracks,',len(out),'independent minima')
    up=Path(os.environ.get('TAU_STUDY',R.parent/'independent_validation')).resolve()
    def parent(name):return pd.read_csv(up/'output'/(name+'.tsv'),sep='\t')
    rv=read('rv_band')
    a=parent('lick_checks').set_index('case')
    b=rv[rv.days==DAYS].set_index('case').loc[a.index]
    check(a[['K','radius','K95','groups','asini95']],b[['K','radius','K95','groups','a_sin_i_uas']])
    g=parent('face_geometry').query("fit=='base'")
    f=rv[rv.case=='standard'].set_index('days').loc[g.days]
    check(g[['k95','k_fit','a_sini']],f[['K95','K','a_sin_i_uas']])
    assert len(rv)==233*6
    print('RV checks match 6 previous reductions at the central period and the five standard trials.')
if __name__=='__main__':run()
