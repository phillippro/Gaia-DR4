"""Evaluate all three offset choices after fixing their training fractions."""
from offset_training import *
from positive import held
from audit_geometry import direct
from sensitivity import bracket

def mix(a,b,x):
    return a+x*(b-a)
def project(X,w):
    return w-X@np.linalg.lstsq(X,w,rcond=None)[0]

def evaluate_mix(d,r,L,alpha,refine):
    g=eg.Geometry(d,'base',custom=L)
    if refine:
        a=eg.evaluate(g,r,alpha,[5.])[5.]
        j=a.loc[a.upper.idxmin()]
        eg.check(eg.rms(r-L@eg.template(eg.wave(d,j.days)[0],j,alpha)),j.upper)
        return a.low.min(),j.upper,j.days,j.K_example
    q=eg.rms(r)**2
    low,hi=bracket(g,r[None,:],alpha,5.,steps=512)
    return np.sqrt(q+low[0]),np.sqrt(q+hi[0]),np.nan,np.nan

def direct_mixed(s,m,y,X,x):
    result=np.zeros(len(s.g))
    for j,f in enumerate(np.unique(s.g)):
        k=s.g!=f
        v=y+s.fold[j,:,m]-s.y[:,m]
        h=np.column_stack([X,np.ones(len(k))])
        c=np.linalg.lstsq(h[k],v[k],rcond=None)[0][-1]*x
        b=np.linalg.lstsq(X[k],v[k]-c,rcond=None)[0]
        result[~k]=v[~k]-X[~k]@b-c
    return result
def main():
    lock()
    d,_=eg.get()
    s=st.tau_star()
    X=s.X
    A=eg.wave(d,eg.DAYS)[0]
    t=590.*A@eg.projected(48.,60.,311.)
    L0=eg.operator(d,'base')
    L1=eg.operator(d,'freeAL')
    U0=eg.cross_operator(np.c_[X,A],s.g)
    U1=eg.cross_operator(np.c_[X,A,np.ones(len(d))],s.g)
    beta=project(X,t)
    one=project(X,np.ones(len(t)))
    c=(one@beta)/(one@one)
    overlap=c*c*(one@one)/(beta@beta)
    rng=np.random.default_rng(2026122604)
    n=1024
    T=direct(d,eg.DAYS,1.,np.arccos(rng.uniform(-1,1,n)),*rng.uniform(-np.pi,np.pi,(2,n)))
    T=np.vstack([T,-T])
    proj=project(X,T.T)
    direction=one[:,None]*((one@proj)/(one@one))[None,:]
    eg.check(U0@T.T,0.)
    eg.check(U1@T.T,0.)
    draws=eg.read('offset_draws')
    trace=[];tau=[];sim=[];ranges=[]
    F=make(s)
    F9=make(s,A)
    # The same whole-star draws as the main analysis and paired time-group draws.
    z=np.random.default_rng(23122531).integers(s.st.groups,size=(st.BOOT,s.st.groups))
    ind=np.eye(s.st.groups)[s.g-1]
    counts=ind.sum(0)[z].sum(1)
    def draw_rms(e):
        return np.sqrt(np.take_along_axis(e[1:]**2@ind,z,axis=1).sum(1)/counts)
    rt=eg.read('bounds').query('half_width==11.6 and K_limit==5')
    for m,key in enumerate(st.METHODS):
        b=st.coefs(m,'visits')
        y=s.y[:,m]-s.corr(b[0])
        a0,a1=(st.errors(E,s,b,m) for E in F)
        f0,f1=(st.errors(E,s,b,m) for E in F9)
        eg.check(a0[0],d[key+'_visits_held'])
        eg.check(a1[0],d[key+'_visits_freeAL_held'])
        w=draws.query("method==@key").fraction.values
        assert len(w)==len(b)
        # Sensitivity curve for fractions that are not selected from the target.
        for x in np.linspace(0.,1.,21):
            e=mix(a0[0],a1[0],x)
            v=eg.rms(e)
            l=mix(L0,L1,x)
            lo,hi,_,_=evaluate_mix(d,e,l,590.,False)
            trace.append(dict(method=key,fraction=x,no_orbit=v,fixed_reported=eg.rms(e-l@t),
                 free_orbit=eg.rms(mix(f0[0],f1[0],x)),lower=lo,upper=hi,low_change=lo-v,high_change=hi-v))
        for name,weights in [('fixed',np.zeros(len(w))),('partial',w),('free',np.ones(len(w)))]:
            x=weights[0]
            L=mix(L0,L1,x)
            r=mix(a0,a1,weights[:,None])
            u=mix(f0,f1,weights[:,None])
            e,h=r[0],u[0]
            cv5,cv9=eg.rms(e),eg.rms(h)
            gain=draw_rms(r)-draw_rms(u)
            eg.check(e,direct_mixed(s,m,y,X,x))
            eg.check(h,direct_mixed(s,m,y,np.c_[X,A],x))
            eg.check(e-L@t,direct_mixed(s,m,y-t,X,x))
            keep=beta-x*one*c
            tau.append(dict(method=key,rule=name,fraction=x,no_orbit=cv5,free_orbit=cv9,gain=cv5-cv9,
                   gain_lo=np.quantile(gain,.025),gain_hi=np.quantile(gain,.975),reported=eg.rms(e-L@t),
                   power_overlap=overlap,reported_remaining=eg.rms(keep),
                   extra_power_removed=1-(keep@keep)/(beta@beta)))
            for alpha in [590.,350.]:
                lo,hi,day,k=evaluate_mix(d,e,L,alpha,True)
                if name!='partial':
                    tag=key+'_visits'+('_freeAL' if name=='free' else '')
                    row=rt.query("tag==@tag and alpha==@alpha").iloc[0]
                    eg.check([lo,hi],[row.lower,row.upper])
                ranges.append(dict(method=key,rule=name,fraction=x,alpha=alpha,no_orbit=cv5,lower=lo,upper=hi,
                          low_change=lo-cv5,high_change=hi-cv5,day_example=day,K_example=k))
                # Known-period free orbit fits absorb an added wave exactly.
                no=e[None,:]+alpha*(T@L.T)
                eg.check(no[0],direct_mixed(s,m,y+alpha*T[0],X,x))
                eg.check(h,direct_mixed(s,m,y+alpha*T[0],np.c_[X,A],x))
                q=np.sqrt(np.mean(no**2,axis=1))-cv9
                visible=proj-x*direction
                power_loss=1.-np.sum(visible**2,axis=0)/np.sum(proj**2,axis=0)
                sim.append(dict(method=key,rule=name,fraction=x,alpha=alpha,n=len(q),pairs=n,improve=sum(q>0),
                   positive_share=np.mean(q>0),median_gain=np.median(q),p05=np.quantile(q,.05),
                   p95=np.quantile(q,.95),median_extra_power_loss=np.median(power_loss),
                   p95_extra_power_loss=np.quantile(power_loss,.95)))
        print(key,'complete',flush=True)
    for name,rows in [('target',tau),('profile',trace),('injections',sim),('bounds',ranges)]:
        eg.save('offset_'+name,rows)
        if name!='profile':print(pd.DataFrame(rows).round(4).to_string(index=False))
if __name__=='__main__':main()
